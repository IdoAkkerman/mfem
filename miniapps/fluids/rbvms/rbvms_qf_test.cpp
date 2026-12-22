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
//            RBVMS pointwise test: tangents vs. finite differences
//            -----------------------------------------------------
//
// Checks the pointwise tangents of qf_rbvms.h against central finite
// differences of the pointwise residuals, point by point, for random states
// in 2D and 3D, with and without the Hessian term:
//  - rbvms_jvp_exact: all outputs, all unit directions and random directions;
//  - rbvms_jvp_legacy: the entries that are exact by design (rv, qv for all
//    directions; all outputs for the pressure-rate direction; qg for the
//    pressure-rate gradient). The other entries are approximations by design,
//    see qf_rbvms.h;
//  - rbvms_outflow_jvp: all directions (inflow and outflow points);
//  - rbvms_weakbc_jvp: rv for the gradient and pressure directions, qv for all.
//
// Returns 0 on success, 1 on failure.
//
// Sample run: rbvms_qf_test

#include "qf_rbvms.h"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <random>

static std::mt19937 gen(1234);
static double rnd() { return std::uniform_real_distribution<double>(-1.0,1.0)(gen); }

static int failures = 0;
static int checks = 0;

static void check(const char *what, double a, double b, double tol)
{
   checks++;
   const double err = fabs(a - b), scale = 1.0 + fabs(a) + fabs(b);
   if (err > tol*scale)
   {
      failures++;
      printf("FAIL %s: jvp = %.12e, fd = %.12e, err = %.3e\n", what, a, b, err);
   }
}

// Flatten the residual outputs
static int Flatten(int dim, const RBVMSResidual &r, double *v)
{
   int n = 0;
   for (int i = 0; i < dim; i++) { v[n++] = r.rv[i]; }
   for (int i = 0; i < dim; i++) for (int j = 0; j < dim; j++) { v[n++] = r.rg[i][j]; }
   v[n++] = r.qv;
   for (int i = 0; i < dim; i++) { v[n++] = r.qg[i]; }
   return n;
}

// Move the state along the rate direction d by eps: k += eps d, x += dt eps d
static RBVMSPoint Move(const RBVMSParams &prm, const RBVMSPoint &s,
                       const RBVMSDirection &d, double eps)
{
   const int dim = prm.dim, nh = (dim*(dim+1))/2;
   RBVMSPoint m = s;
   for (int i = 0; i < dim; i++)
   {
      m.k[i] += eps*d.k[i];
      m.u[i] += prm.dt*eps*d.k[i];
      m.gp[i] += prm.dt*eps*d.gkp[i];
      for (int j = 0; j < dim; j++) { m.gu[i][j] += prm.dt*eps*d.gk[i][j]; }
      for (int h = 0; h < nh; h++) { m.hu[i][h] += prm.dt*eps*d.hk[i][h]; }
   }
   m.p += prm.dt*eps*d.kp;
   return m;
}

static void RandomDirection(int dim, RBVMSDirection &d)
{
   const int nh = (dim*(dim+1))/2;
   for (int i = 0; i < dim; i++)
   {
      d.k[i] = rnd(); d.gkp[i] = rnd();
      for (int j = 0; j < dim; j++) { d.gk[i][j] = rnd(); }
      for (int h = 0; h < nh; h++) { d.hk[i][h] = rnd(); }
   }
   d.kp = rnd();
}

static void UnitDirection(int dim, int n, RBVMSDirection &d)
{
   const int nh = (dim*(dim+1))/2;
   for (int i = 0; i < RBVMS_MAX_DIM; i++)
   {
      d.k[i] = d.gkp[i] = 0.0;
      for (int j = 0; j < RBVMS_MAX_DIM; j++) { d.gk[i][j] = 0.0; }
      for (int h = 0; h < RBVMS_MAX_NH; h++) { d.hk[i][h] = 0.0; }
   }
   d.kp = 0.0;
   if (n < dim) { d.k[n] = 1.0; return; }
   n -= dim;
   if (n < dim*dim) { d.gk[n/dim][n%dim] = 1.0; return; }
   n -= dim*dim;
   if (n < dim*nh) { d.hk[n/nh][n%nh] = 1.0; return; }
   n -= dim*nh;
   if (n == 0) { d.kp = 1.0; return; }
   d.gkp[n-1] = 1.0;
}

static void TestInterior(int dim, int hess, double rho)
{
   const int nh = (dim*(dim+1))/2;
   RBVMSParams prm;
   prm.t = 0.0; prm.dt = 0.05; prm.rho = rho; prm.mu = 0.02;
   prm.dim = dim; prm.hess = hess; prm.jac = 0;
   double G[RBVMS_MAX_DIM][RBVMS_MAX_DIM] = {{0}}, f[RBVMS_MAX_DIM];
   // SPD metric
   double A[RBVMS_MAX_DIM][RBVMS_MAX_DIM];
   for (int i = 0; i < dim; i++) for (int j = 0; j < dim; j++)
      { A[i][j] = (i == j ? 4.0 : 0.0) + 0.5*rnd(); }
   for (int i = 0; i < dim; i++) for (int j = 0; j < dim; j++)
         for (int k = 0; k < dim; k++) { G[i][j] += 10.0*A[k][i]*A[k][j]; }
   RBVMSPoint s;
   for (int i = 0; i < dim; i++)
   {
      f[i] = rnd(); s.u[i] = rnd(); s.k[i] = rnd(); s.gp[i] = rnd();
      for (int j = 0; j < dim; j++) { s.gu[i][j] = rnd(); }
      for (int h = 0; h < nh; h++) { s.hu[i][h] = rnd(); }
   }
   s.p = rnd();

   const int n_in = dim + dim*dim + dim*nh + 1 + dim;
   const int i_kp = dim + dim*dim + dim*nh;
   const double eps = 1e-6;
   char name[128];
   for (int n = -3; n < n_in; n++)
   {
      if (!hess && n >= dim + dim*dim && n < i_kp) { continue; }
      RBVMSDirection d;
      if (n < 0) { RandomDirection(dim, d); }
      else { UnitDirection(dim, n, d); }
      if (!hess) { for (int i = 0; i < dim; i++) for (int h = 0; h < nh; h++) { d.hk[i][h] = 0.0; } }

      RBVMSResidual rp, rm, dex, dleg;
      double cfl2;
      rbvms_residual(&prm, G, f, Move(prm, s, d, eps), rp, cfl2);
      rbvms_residual(&prm, G, f, Move(prm, s, d, -eps), rm, cfl2);
      rbvms_jvp_exact(&prm, G, f, s, d, dex);
      rbvms_jvp_legacy(&prm, G, f, s, d, dleg);

      double vp[64], vm[64], ve[64], vl[64];
      const int no = Flatten(dim, rp, vp);
      Flatten(dim, rm, vm); Flatten(dim, dex, ve); Flatten(dim, dleg, vl);
      for (int o = 0; o < no; o++)
      {
         const double fd = (vp[o] - vm[o])/(2*eps);
         snprintf(name, sizeof(name), "exact dim=%d hess=%d dir=%d out=%d",
                  dim, hess, n, o);
         check(name, ve[o], fd, 1e-6);
         // Legacy entries that are exact by design
         const bool rv = o < dim, qv = (o == dim + dim*dim);
         const bool qg = o > dim + dim*dim;
         const bool kp = (n == i_kp), gkp = (n > i_kp);
         if (rv || qv || kp || (gkp && qg))
         {
            snprintf(name, sizeof(name), "legacy dim=%d hess=%d dir=%d out=%d",
                     dim, hess, n, o);
            check(name, vl[o], fd, 1e-6);
         }
      }
   }
}

static void TestOutflow(int dim, double sign)
{
   RBVMSParams prm;
   prm.dt = 0.05; prm.rho = 1.3; prm.mu = 0.0; prm.dim = dim;
   double u[3], nor[3], tr[3];
   for (int i = 0; i < dim; i++) { nor[i] = rnd(); tr[i] = rnd(); u[i] = rnd(); }
   // Make u.n of the given sign
   double un = 0.0, nn = 0.0;
   for (int i = 0; i < dim; i++) { un += u[i]*nor[i]; nn += nor[i]*nor[i]; }
   for (int i = 0; i < dim; i++) { u[i] += (sign*(0.5 + fabs(un)) - un)*nor[i]/nn; }
   const double eps = 1e-6;
   char name[128];
   for (int c = 0; c < dim; c++)
   {
      double dk[3] = {0,0,0}, up[3], um[3], rp[3], rm[3], drv[3];
      dk[c] = 1.0;
      for (int i = 0; i < dim; i++) { up[i] = u[i] + prm.dt*eps*dk[i]; um[i] = u[i] - prm.dt*eps*dk[i]; }
      rbvms_outflow_residual(&prm, up, nor, tr, rp);
      rbvms_outflow_residual(&prm, um, nor, tr, rm);
      rbvms_outflow_jvp(&prm, u, nor, dk, drv);
      for (int i = 0; i < dim; i++)
      {
         snprintf(name, sizeof(name), "outflow dim=%d sign=%g dir=%d out=%d",
                  dim, sign, c, i);
         check(name, drv[i], (rp[i] - rm[i])/(2*eps), 1e-6);
      }
   }
}

static void TestWeakBC(int dim)
{
   RBVMSParams prm;
   prm.dt = 0.05; prm.rho = 1.3; prm.mu = 0.02; prm.dim = dim;
   double u[3], ug[3], n[3], gu[3][3], p = rnd(), hn = 3.0;
   double nn = 0.0;
   for (int i = 0; i < dim; i++)
   {
      n[i] = rnd(); u[i] = rnd(); ug[i] = rnd(); nn += n[i]*n[i];
      for (int j = 0; j < dim; j++) { gu[i][j] = rnd(); }
   }
   for (int i = 0; i < dim; i++) { n[i] /= sqrt(nn); }
   const int n_in = dim + dim*dim + 1;
   const double eps = 1e-6;
   char name[128];
   for (int m = 0; m < n_in; m++)
   {
      double dk[3] = {0,0,0}, dgk[3][3] = {{0}}, dkp = 0.0;
      if (m < dim) { dk[m] = 1.0; }
      else if (m < dim + dim*dim) { dgk[(m-dim)/dim][(m-dim)%dim] = 1.0; }
      else { dkp = 1.0; }
      double up[3], um[3], gp[3][3], gm[3][3];
      const double h = prm.dt*eps;
      for (int i = 0; i < dim; i++)
      {
         up[i] = u[i] + h*dk[i]; um[i] = u[i] - h*dk[i];
         for (int j = 0; j < dim; j++) { gp[i][j] = gu[i][j] + h*dgk[i][j]; gm[i][j] = gu[i][j] - h*dgk[i][j]; }
      }
      double rvp[3], rgp[3][3], qvp, rvm[3], rgm[3][3], qvm;
      rbvms_weakbc_residual(&prm, hn, up, gp, p + h*dkp, ug, n, rvp, rgp, qvp);
      rbvms_weakbc_residual(&prm, hn, um, gm, p - h*dkp, ug, n, rvm, rgm, qvm);
      double drv[3], drg[3][3], dqv;
      rbvms_weakbc_jvp(&prm, hn, u, n, dk, dgk, dkp, drv, drg, dqv);
      snprintf(name, sizeof(name), "weakbc dim=%d dir=%d qv", dim, m);
      check(name, dqv, (qvp - qvm)/(2*eps), 1e-6);
      if (m >= dim)
      {
         for (int i = 0; i < dim; i++)
         {
            snprintf(name, sizeof(name), "weakbc dim=%d dir=%d rv%d", dim, m, i);
            check(name, drv[i], (rvp[i] - rvm[i])/(2*eps), 1e-6);
         }
      }
   }
}

int main()
{
   for (int dim = 2; dim <= 3; dim++)
   {
      for (int hess = 0; hess <= 1; hess++)
      {
         TestInterior(dim, hess, 1.0);
         TestInterior(dim, hess, 1.7);
      }
      TestOutflow(dim, 1.0);
      TestOutflow(dim, -1.0);
      TestWeakBC(dim);
   }
   printf("rbvms_qf_test: %d checks, %d failures\n", checks, failures);
   return failures ? 1 : 0;
}
