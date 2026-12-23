// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC. Produced
// at the Lawrence Livermore National Laboratory. All Rights reserved. See files
// LICENSE and NOTICE for details. LLNL-CODE-806117.
//
// This file is part of the MFEM library. For more information and source code
// availability visit https://mfem.org.
//
// MFEM is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license. We welcome feedback and contributions, see file
// CONTRIBUTING.md for details.
//
//            -----------------------------------------------------
//            vapor pointwise test: thermodynamics and tangents
//            -----------------------------------------------------
//
// Checks of qf_vapor.h, point by point:
//  1. van der Waals functions: nu_loc = d(rho Psi_loc)/d rho,
//     d^2 nu_loc/d rho^2, d^2 H/d theta^2 against finite differences;
//     p = rho nu_loc - rho Psi_loc; rho Psi_loc - theta H = rho iota_loc (101).
//  2. The quadrature rule in rho of (148)/(155): with f = rho Psi_loc(., th),
//     f(r1) - f(r0) - dr [ (nu(r0) + nu(r1))/2 - dr^2/12 nu_rr(r0) ] <= 0
//     (definite sign of the remainder, PLAN.md 4), on random samples.
//  3. The theta rule (149): with theta_{n+1/2} the arithmetic mean and fixed
//     rho its first two terms are the exact jump of theta H, and the cubic
//     term is an O(dtheta^3) perturbation (ratio 8 when dtheta is halved).
//  4. vapor_tangent against central finite differences of vapor_residual in
//     the rate (state moving with dt), all slots, D = 1, 2, 3, with constant
//     and density-dependent transport coefficients, gravity and sources.
//  5. vapor_jvp in a random direction equals the tangent times the direction.
//
// Returns 0 on success, 1 on failure.
//
// Sample run: vapor_qf_test

#include "qf_vapor.h"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <random>
#include <algorithm>

static std::mt19937 gen(4321);
static double uni(double a, double b)
{
   return std::uniform_real_distribution<double>(a, b)(gen);
}

static int failures = 0;
static long checks = 0;

static void check(const char *what, double a, double b, double tol)
{
   checks++;
   const double err = fabs(a - b), scale = 1.0 + fabs(a) + fabs(b);
   if (!(err <= tol*scale))
   {
      failures++;
      if (failures < 50)
      {
         printf("FAIL %s: %.12e vs %.12e, err = %.3e\n", what, a, b, err);
      }
   }
}

static VaporPoint RandomPoint(const VaporParams &prm)
{
   const int D = prm.dim, nf = D + 3;
   VaporPoint p;
   const double r = uni(0.05, 0.9), th = uni(0.6, 1.2);
   p.y[0] = r;
   for (int i = 0; i < D; i++) { p.y[1 + i] = uni(-1.0, 1.0)/th; }
   p.y[D + 1] = -1.0/th;
   p.y[D + 2] = uni(-2.0, 2.0);
   // rates small enough that the levels n, n+1 stay admissible
   for (int f = 0; f < nf; f++)
   {
      p.k[f] = uni(-0.3, 0.3);
      for (int j = 0; j < D; j++)
      {
         p.gy[f][j] = uni(-2.0, 2.0);
         p.gk[f][j] = uni(-2.0, 2.0);
      }
   }
   p.lap = uni(-5.0, 5.0);
   return p;
}

static void Move(const VaporParams &prm, VaporPoint &p, int s, double eps)
{
   const int D = prm.dim, nf = D + 3;
   if (s == nf*(D + 1)) { p.lap += prm.dt*eps; return; }
   const int f = s/(D + 1), c = s % (D + 1);
   if (c == 0) { p.y[f] += prm.dt*eps; p.k[f] += eps; }
   else { p.gy[f][c - 1] += prm.dt*eps; p.gk[f][c - 1] += eps; }
}

static void TestThermo()
{
   const double g = 1.333;
   double max_rem = -1e300;
   for (int n = 0; n < 200000; n++)
   {
      const double r = uni(0.02, 0.98), th = uni(0.6, 1.2);
      if (n < 2000)
      {
         // fourth-order central differences (the derivatives grow like
         // 1/(1-rho)^k near rho = 1)
         const double h = 1e-4;
         const double fd_nu = (-vapor_rhoPsi(r + 2*h, th, g)
                               + 8*vapor_rhoPsi(r + h, th, g)
                               - 8*vapor_rhoPsi(r - h, th, g)
                               + vapor_rhoPsi(r - 2*h, th, g))/(12*h);
         check("nu = d(rho Psi)/d rho", vapor_nu(r, th, g), fd_nu, 1e-8);
         const double h2 = 1e-4;
         const double fd_nurr = (vapor_nu(r + h2, th, g) - 2*vapor_nu(r, th, g)
                                 + vapor_nu(r - h2, th, g))/(h2*h2);
         check("nu_rr", vapor_nu_rr(r, th, g), fd_nurr,
               1e-5*(1.0 + fabs(vapor_nu_rr(r, th, g))));
         const double fd_Htt = (vapor_H(r, th + h2, g) - 2*vapor_H(r, th, g)
                                + vapor_H(r, th - h2, g))/(h2*h2);
         check("H_tt", vapor_H_tt(r, th, g), fd_Htt, 1e-6);
         check("p = rho nu - rho Psi", vapor_p(r, th),
               r*vapor_nu(r, th, g) - vapor_rhoPsi(r, th, g), 1e-13);
         check("rho Psi - theta H = rho iota",
               vapor_rhoPsi(r, th, g) - th*vapor_H(r, th, g),
               r*(-r + 8.0*th/(27.0*(g - 1.0))), 1e-13);
      }
      // 2. quadrature rule in rho
      const double r1 = uni(0.02, 0.98);
      const double dr = r1 - r;
      const double rem = vapor_rhoPsi(r1, th, g) - vapor_rhoPsi(r, th, g)
                         - dr*(0.5*(vapor_nu(r, th, g) + vapor_nu(r1, th, g))
                               - dr*dr/12.0*vapor_nu_rr(r, th, g));
      max_rem = std::max(max_rem, rem);
   }
   printf("rho rule: max remainder over 2e5 samples = %.3e (must be <= 0 up to round-off)\n",
          max_rem);
   checks++;
   if (max_rem > 1e-13) { failures++; printf("FAIL rho rule remainder\n"); }

   // 3. theta rule (149) at fixed rho with the arithmetic mean
   double prev = 0.0;
   const double r = 0.4, t0 = 0.85;
   for (int l = 0; l < 5; l++)
   {
      const double dth = 0.1/(1 << l), t1 = t0 + dth, th = 0.5*(t0 + t1);
      const double two = th*(vapor_H(r, t1, g) - vapor_H(r, t0, g))
                         + 0.5*dth*(vapor_H(r, t1, g) + vapor_H(r, t0, g));
      const double exact = t1*vapor_H(r, t1, g) - t0*vapor_H(r, t0, g);
      check("theta rule, first two terms exact", two, exact, 1e-14);
      const double dev = dth*dth*dth/12.0*vapor_H_tt(r, t1, g);
      if (l > 0)
      {
         printf("theta rule: dtheta = %.4e, cubic term %.4e, ratio %.4f\n",
                dth, dev, prev/dev);
         if (l == 4) { check("theta rule cubic ratio -> 8", prev/dev/8.0, 1.0, 0.01); }
      }
      prev = dev;
   }
}

static void TestTangent(int D, bool rho_dep, bool with_src)
{
   VaporParams prm;
   prm.t = 0.3;
   prm.dim = D;
   prm.pad = 0;
   prm.gamma = 1.333;
   prm.We = uni(1.0, 100.0);
   prm.mu0 = rho_dep ? 0.0 : uni(0.01, 1.0);
   prm.mu1 = rho_dep ? uni(0.01, 1.0) : 0.0;
   prm.k0 = rho_dep ? 0.0 : uni(0.01, 1.0);
   prm.k1 = rho_dep ? uni(0.01, 1.0) : 0.0;
   for (int i = 0; i < VAPOR_MAX_DIM; i++) { prm.b[i] = (i < D) ? uni(-0.1, 0.1) : 0.0; }
   const int nf = D + 3, ns = vapor_ns(D), no = vapor_no(D);
   double src[VAPOR_MAX_NF];
   for (int f = 0; f < nf; f++) { src[f] = uni(-1.0, 1.0); }
   const double *sp = with_src ? src : nullptr;

   double maxerr = 0.0;
   for (int n = 0; n < 50; n++)
   {
      prm.dt = uni(1e-3, 0.1);
      VaporPoint p = RandomPoint(prm);
      double T[VAPOR_MAX_NO*VAPOR_MAX_NS];
      vapor_tangent(&prm, p, sp, T);
      for (int s = 0; s < ns; s++)
      {
         const double eps = 1e-6;
         VaporPoint pp = p, pm = p;
         Move(prm, pp, s, eps);
         Move(prm, pm, s, -eps);
         VaporResidual Rp, Rm;
         vapor_residual(&prm, pp, sp, Rp);
         vapor_residual(&prm, pm, sp, Rm);
         double op[VAPOR_MAX_NO], om[VAPOR_MAX_NO];
         vapor_flatten(D, Rp, op);
         vapor_flatten(D, Rm, om);
         for (int o = 0; o < no; o++)
         {
            const double fd = (op[o] - om[o])/(2*eps);
            char what[128];
            snprintf(what, sizeof(what), "tangent D=%d o=%d s=%d", D, o, s);
            check(what, T[o*ns + s], fd, 1e-6);
            maxerr = std::max(maxerr, fabs(T[o*ns + s] - fd)/(1.0 + fabs(fd)));
         }
      }
      // 5. jvp in a random direction
      double dir[VAPOR_MAX_NS], jv[VAPOR_MAX_NO];
      for (int s = 0; s < ns; s++) { dir[s] = uni(-1.0, 1.0); }
      for (int s = 0; s < ns; s++)
      {
         if (s/(D + 1) == D + 2 && s % (D + 1) != 0) { dir[s] = 0.0; }
      }
      vapor_jvp(&prm, p, sp, dir, jv);
      for (int o = 0; o < no; o++)
      {
         double tv = 0.0;
         for (int s = 0; s < ns; s++) { tv += T[o*ns + s]*dir[s]; }
         check("jvp = T dir", jv[o], tv, 1e-12);
      }
   }
   printf("tangent D=%d %s%s: max rel. err vs FD %.3e\n", D,
          rho_dep ? "(rho-dependent mu, kappa)" : "(constant mu, kappa)",
          with_src ? " with sources" : "", maxerr);
}

int main()
{
   TestThermo();
   for (int D = 1; D <= 3; D++)
   {
      TestTangent(D, false, true);
      TestTangent(D, true, false);
   }
   printf("%ld checks, %d failures\n", checks, failures);
   printf(failures ? "FAILED\n" : "PASSED\n");
   return failures ? 1 : 0;
}
