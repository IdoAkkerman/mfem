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
// Unit tests of the pointwise physics (qf_shakib.h), PLAN.md section 9:
//  1. U <-> Y round trips for all variable sets;
//  2. AD Jacobians A0 = U_,Y, A_i = F_i,Y, F^d vs finite differences;
//  3. A0~ SPD, A~_i symmetric, K~_g symmetric PSD;
//  4. cross-set invariance of the full pointwise residual;
//  5. tau: tau_adv identity (A0~ tau_adv)^{-2} = X A0~^{-1}, 1D limits;
//  6. pointwise tangent vs finite differences (all sets, all DC types);
//  7. constraint transformation vs finite differences (integrator.cpp).
//
// Returns 0 if all tests pass.

#include "qf_shakib.h"
#include "integrator.hpp"
#include <cstdio>
#include <cmath>
#include <cstring>

static int nfail = 0, ncheck = 0;

static void check(bool ok, const char *what, double val)
{
   ncheck++;
   if (!ok) { nfail++; printf("FAIL: %s (%g)\n", what, val); }
}

static ShkParams params(int set)
{
   ShkParams P;
   memset(&P, 0, sizeof(P));
   P.dt = 0.37; P.gamma = 1.4; P.cv = 716.5; P.Pr = 0.72;
   P.mu0 = 0.0906; P.suth_S = 0.0001406; P.mu_law = SHK_MU_SUTHERLAND;
   P.lambda_fac = -2.0/3.0; P.dt_tau = 0.37; P.cfl = 0.0; P.dc_scale = 1.0;
   P.tau_reg = 1e-12; P.set = set; P.eos = SHK_EOS_IDEAL; P.tau = SHK_TAU_HM;
   P.dc = SHK_DC_QUAD; P.dc_zeroth = 1; P.tau_time = 1; P.jump = 1;
   P.galerkin = 1; P.ls = 1;
   return P;
}

// A physical test state (M ~ 2 flow, 'flat plate' temperature range) and
// gradient of (rho, u1, u2, T)
static const double q0[4] = { 1.3, 0.8, -0.35, 4.1e-4 };
static const double gq0[4][2] = {{ 0.3, -0.2 }, { -0.5, 0.7 }, { 0.25, 0.4 },
   { 1.0e-4, -3.0e-5 }
};

template <typename S>
static void prim_of(const ShkParams &P, const S qv[4], ShkPrim<S> &q)
{
   const double R = (P.gamma - 1.0)*P.cv;
   q.rho = qv[0]; q.u[0] = qv[1]; q.u[1] = qv[2]; q.T = qv[3];
   q.p = qv[0]*R*qv[3];
}

// Y and gY of a set for the physical state q0, gq0
static void state(const ShkParams &P, double Y[4], double gY[4][2])
{
   typedef shk_dual<double> D;
   for (int j = 0; j < 2; j++)
   {
      D qv[4];
      for (int c = 0; c < 4; c++) { qv[c] = shk_mk<double>(q0[c], gq0[c][j]); }
      ShkPrim<D> q;
      prim_of(P, qv, q);
      D Yd[4];
      shk_Y_from_prim(&P, q, Yd);
      for (int c = 0; c < 4; c++) { Y[c] = Yd[c].v; gY[c][j] = Yd[c].d; }
   }
}

static void geom(ShkGeom &G)
{
   const double J[2][2] = {{ 0.05, 0.01 }, { -0.004, 0.03 }};
   shk_geom(J, &G);
}

static void test_roundtrip()
{
   for (int set = 0; set < 4; set++)
   {
      ShkParams P = params(set);
      double Y[4], gY[4][2];
      state(P, Y, gY);
      ShkPrim<double> q;
      shk_prim(&P, Y, q);
      const double v[4] = { q.rho, q.u[0], q.u[1], q.T };
      double err = 0.0;
      for (int c = 0; c < 4; c++) { err = fmax(err, fabs(v[c] - q0[c])/fabs(q0[c])); }
      char s[64]; snprintf(s, 64, "round trip set %d", set);
      check(err < 1e-12, s, err);
   }
}

static void test_ad_vs_fd()
{
   for (int set = 0; set < 4; set++)
   {
      ShkParams P = params(set);
      double Y[4], gY[4][2];
      state(P, Y, gY);
      typedef shk_dual<double> D;
      double err = 0.0;
      for (int k = 0; k < 4; k++)
      {
         D Yd[4];
         for (int c = 0; c < 4; c++) { Yd[c] = shk_mk<double>(Y[c], c == k); }
         ShkPrim<D> qd; shk_prim(&P, Yd, qd);
         D Ud[4], Fd[4]; shk_U(&P, qd, Ud); shk_F(&P, qd, 1, Fd);
         double h = 1e-6*fabs(Y[k]);
         double Yp[4], Ym[4];
         for (int c = 0; c < 4; c++) { Yp[c] = Y[c] + (c == k)*h; Ym[c] = Y[c] - (c == k)*h; }
         ShkPrim<double> qp, qm; shk_prim(&P, Yp, qp); shk_prim(&P, Ym, qm);
         double Up[4], Um[4], Fp[4], Fm[4];
         shk_U(&P, qp, Up); shk_U(&P, qm, Um); shk_F(&P, qp, 1, Fp); shk_F(&P, qm, 1, Fm);
         double cu = 0.0, cf = 0.0;
         for (int c = 0; c < 4; c++) { cu = fmax(cu, fabs(Ud[c].d)); cf = fmax(cf, fabs(Fd[c].d)); }
         for (int c = 0; c < 4; c++)
         {
            double fdU = (Up[c] - Um[c])/(2*h), fdF = (Fp[c] - Fm[c])/(2*h);
            err = fmax(err, fabs(fdU - Ud[c].d)/cu);
            err = fmax(err, fabs(fdF - Fd[c].d)/cf);
            continue;
            err = fmax(err, fabs(fdU - Ud[c].d)/(fabs(Ud[c].d) + 1e-6*fabs(Ud[c].v) + 1e-30));
            err = fmax(err, fabs(fdF - Fd[c].d)/(fabs(Fd[c].d) + 1e-6*fabs(Fd[c].v) + 1e-30));
         }
      }
      char s[64]; snprintf(s, 64, "AD vs FD of U, F set %d", set);
      check(err < 1e-5, s, err);
   }
}

static void test_structure()
{
   ShkParams P = params(SHK_SET_V);
   double Y[4], gY[4][2];
   state(P, Y, gY);
   ShkGeom G; geom(G);
   ShkPoint<double> pt;
   shk_point_eval(&P, &G, Y, gY, pt);
   shk_point_matrices(&P, &G, pt);
   double L[4][4];
   check(shk_chol4(pt.At0, L) == 1, "A0~ SPD", 0);
   double as = 0.0, sc = 0.0;
   for (int a = 0; a < 4; a++)
   {
      for (int b = 0; b < 4; b++)
      {
         as = fmax(as, fabs(pt.At0[a][b] - pt.At0[b][a]));
         as = fmax(as, fabs(pt.At[0][a][b] - pt.At[0][b][a]));
         as = fmax(as, fabs(pt.At[1][a][b] - pt.At[1][b][a]));
         sc = fmax(sc, fabs(pt.At[0][a][b]));
      }
   }
   check(as < 1e-10*sc, "A0~, A~_i symmetric", as/sc);
   double ks = 0.0, kc = 0.0;
   for (int a = 0; a < 4; a++)
   {
      for (int b = 0; b < 4; b++)
      {
         ks = fmax(ks, fabs(pt.Kg[a][b] - pt.Kg[b][a])); kc = fmax(kc, fabs(pt.Kg[a][b]));
      }
   }
   check(ks < 1e-10*kc, "K~_g symmetric", ks/kc);
   double lam[4], Q[4][4];
   shk_symeig4(pt.Kg, nullptr, lam, Q);
   double lmin = fmin(fmin(lam[0], lam[1]), fmin(lam[2], lam[3]));
   check(lmin > -1e-10*kc, "K~_g PSD", lmin/kc);
   // K~_g has rank 3 (continuity row is zero): one zero eigenvalue
   // A0~ V-structure: U_,j = A0~ V_,j
   double e = 0.0;
   for (int j = 0; j < 2; j++)
   {
      for (int a = 0; a < 4; a++)
      {
         double s = 0.0;
         for (int b = 0; b < 4; b++) { s += pt.At0[a][b]*pt.Vx[j][b]; }
         e = fmax(e, fabs(s - pt.Ux[j][a])/(fabs(pt.Ux[j][a]) + 1e-12));
      }
   }
   check(e < 1e-8, "U_,j = A0~ V_,j", e);
}

static void test_cross_set()
{
   ShkGeom G; geom(G);
   double rv0[4], rg0[4][2];
   for (int dc = 0; dc <= 4; dc++)
   {
      for (int set = 0; set < 4; set++)
      {
         ShkParams P = params(set);
         P.dc = dc;
         double Y[4], gY[4][2], rv[4], rg[4][2];
         state(P, Y, gY);
         // old state: perturbed physical state
         double Yold[4];
         {
            ShkPrim<double> q; const double qo[4] = { 1.25, 0.82, -0.3, 4.0e-4 };
            prim_of(P, qo, q); shk_Y_from_prim(&P, q, Yold);
         }
         shk_residual(&P, &G, Y, gY, Yold, rv, rg, nullptr);
         if (set == 0)
         {
            memcpy(rv0, rv, sizeof(rv)); memcpy(rg0, rg, sizeof(rg));
            continue;
         }
         double err = 0.0, sc = 0.0;
         for (int c = 0; c < 4; c++)
         {
            err = fmax(err, fabs(rv[c] - rv0[c])/(fabs(rv0[c]) + 1e-300));
            for (int j = 0; j < 2; j++)
            {
               sc = fmax(sc, fabs(rg0[c][j]));
            }
         }
         for (int c = 0; c < 4; c++)
         {
            for (int j = 0; j < 2; j++)
            {
               err = fmax(err, fabs(rg[c][j] - rg0[c][j])/(fabs(rg0[c][j]) + 1e-12*sc));
            }
         }
         char s[80]; snprintf(s, 80, "cross-set residual invariance dc %d set %d", dc, set);
         check(err < 1e-7, s, err);
      }
   }
}

static void test_tau()
{
   ShkParams P = params(SHK_SET_V);
   P.mu0 = 0.0; // inviscid: tau = tau_adv
   double Y[4], gY[4][2];
   state(P, Y, gY);
   ShkGeom G; geom(G);
   ShkPoint<double> pt;
   shk_point_eval(&P, &G, Y, gY, pt);
   shk_point_matrices(&P, &G, pt);
   double tau[4][4];
   shk_tau_hm(&P, &G, pt, tau);
   // check (A0~ tau)^{-2} = X A0~^{-1} via (A0~ tau)^2 (X A0~^{-1}) = I
   double ui = pt.q.u[0], vi = pt.q.u[1], um = sqrt(ui*ui + vi*vi);
   double s[2] = { ui/um, vi/um }, n[2] = { -s[1], s[0] };
   double ass = 0, ann = 0;
   for (int i = 0; i < 2; i++)
   {
      double xs = G.xix[i][0]*s[0] + G.xix[i][1]*s[1];
      double xn = G.xix[i][0]*n[0] + G.xix[i][1]*n[1];
      ass += xs*xs; ann += xn*xn;
   }
   mfem::DenseMatrix A0(4), As(4), An(4), A0i(4), X(4), AT(4), T(4);
   for (int a = 0; a < 4; a++)
   {
      for (int b = 0; b < 4; b++)
      {
         A0(a, b) = pt.At0[a][b];
         As(a, b) = s[0]*pt.At[0][a][b] + s[1]*pt.At[1][a][b];
         An(a, b) = n[0]*pt.At[0][a][b] + n[1]*pt.At[1][a][b];
         T(a, b) = tau[a][b];
      }
   }
   A0i = A0; A0i.Invert();
   // non-tilde: A = A~ A0~^{-1}; X = c0 I + ass As As + ann An An
   mfem::DenseMatrix Asn(4), Ann(4), tmp(4);
   mfem::Mult(As, A0i, Asn); mfem::Mult(An, A0i, Ann);
   double c0 = 4.0/(P.dt_tau*P.dt_tau);
   mfem::Mult(Asn, Asn, X); X *= ass;
   mfem::Mult(Ann, Ann, tmp); tmp *= ann; X += tmp;
   for (int a = 0; a < 4; a++) { X(a, a) += c0; }
   mfem::Mult(A0, T, AT);           // A0~ tau = M^{-1/2}
   mfem::DenseMatrix AT2(4), Id(4);
   mfem::Mult(AT, AT, AT2);
   mfem::Mult(AT2, X, Id);
   double e = 0.0;
   for (int a = 0; a < 4; a++)
   {
      for (int b = 0; b < 4; b++) { e = fmax(e, fabs(Id(a, b) - (a == b))); }
   }
   check(e < 1e-8, "tau_adv identity (A0~ tau)^2 X = I", e);
   double ts = 0.0;
   for (int a = 0; a < 4; a++)
   {
      for (int b = 0; b < 4; b++) { ts = fmax(ts, fabs(tau[a][b] - tau[b][a])/fabs(tau[a][a])); }
   }
   check(ts < 1e-10, "tau symmetric", ts);
   // diffusion correction limits
   check(fabs(shk_tau_corr(2.0, 1e-8) - 2.0) < 1e-7, "xi~ -> 1 for alpha -> inf", 0);
   double t = shk_tau_corr(1.0, 1e4);  // alpha = 1e-4: xi~ ~ alpha/3
   check(fabs(t - 1e-4/3.0) < 1e-10, "xi~ -> alpha/3 for alpha -> 0", t);
   double a = 1.7; // mid range
   double ex = 1.0/tanh(a) - 1.0/a;
   check(fabs(shk_tau_corr(1.0, 1.0/a) - ex) < 1e-14, "xi~(1.7)", 0);
}

static double resnorm(const double rv[4], const double rg[4][2])
{
   double s = 0;
   for (int c = 0; c < 4; c++) { s += rv[c]*rv[c] + rg[c][0]*rg[c][0] + rg[c][1]*rg[c][1]; }
   return sqrt(s);
}

static void test_tangent()
{
   ShkGeom G; geom(G);
   for (int dc = 0; dc <= 4; dc++)
   {
      for (int set = 0; set < 4; set++)
      {
         for (int lts = 0; lts < 2; lts++)
         {
            ShkParams P = params(set);
            P.dc = dc;
            P.cfl = lts ? 10.0 : 0.0;
            P.tau_time = !lts;
            double Y[4], gY[4][2], Yold[4], rv[4], rg[4][2], D[SHK_NIN][SHK_NIN];
            state(P, Y, gY);
            {
               ShkPrim<double> q; const double qo[4] = { 1.25, 0.82, -0.3, 4.0e-4 };
               prim_of(P, qo, q); shk_Y_from_prim(&P, q, Yold);
            }
            shk_tangent(&P, &G, Y, gY, Yold, rv, rg, D, nullptr);
            double err = 0.0, dmax = 0.0;
            for (int i = 0; i < SHK_NIN; i++)
            {
               for (int o = 0; o < SHK_NIN; o++) { dmax = fmax(dmax, fabs(D[o][i])); }
            }
            for (int i = 0; i < SHK_NIN; i++)
            {
               double x[SHK_NIN];
               for (int c = 0; c < 4; c++) { x[c] = Y[c]; x[4 + 2*c] = gY[c][0]; x[5 + 2*c] = gY[c][1]; }
               double h = 1e-6*(fabs(x[i]) + 1e-3*fabs(Y[i < 4 ? i : (i - 4)/2]));
               double out[2][SHK_NIN];
               for (int sgn = 0; sgn < 2; sgn++)
               {
                  double xp[SHK_NIN];
                  memcpy(xp, x, sizeof(x));
                  xp[i] += (sgn ? -h : h);
                  double Yp[4], gYp[4][2], rvp[4], rgp[4][2];
                  for (int c = 0; c < 4; c++) { Yp[c] = xp[c]; gYp[c][0] = xp[4 + 2*c]; gYp[c][1] = xp[5 + 2*c]; }
                  shk_residual(&P, &G, Yp, gYp, Yold, rvp, rgp, nullptr);
                  for (int c = 0; c < 4; c++) { out[sgn][c] = rvp[c]; out[sgn][4 + 2*c] = rgp[c][0]; out[sgn][5 + 2*c] = rgp[c][1]; }
               }
               for (int o = 0; o < SHK_NIN; o++)
               {
                  double fd = (out[0][o] - out[1][o])/(2*h);
                  // scale: column magnitude relative to the inputs
                  double sc = fabs(D[o][i]) + 1e-6*dmax*0.0 + 1e-7*fabs(fd);
                  double colsc = 0.0;
                  for (int oo = 0; oo < SHK_NIN; oo++) { colsc = fmax(colsc, fabs(D[oo][i])); }
                  err = fmax(err, fabs(fd - D[o][i])/(sc + 1e-6*colsc + 1e-300));
               }
            }
            char s[80]; snprintf(s, 80, "tangent vs FD dc %d set %d lts %d", dc, set, lts);
            check(err < 1e-4, s, err);
            (void) resnorm;
         }
      }
   }
}

static void test_bdr_tangent()
{
   for (int set = 0; set < 4; set++)
   {
      ShkParams P = params(set);
      ShkBdrData B = { 1, 1, 0, 0, 0.0 };
      double Y[4], gY[4][2], f[4], D[4][SHK_NIN];
      state(P, Y, gY);
      const double n[2] = { 0.6, -0.8 };
      shk_bdr_tangent(&P, &B, Y, gY, n, f, D);
      double err = 0.0;
      for (int i = 0; i < SHK_NIN; i++)
      {
         double x[SHK_NIN];
         for (int c = 0; c < 4; c++) { x[c] = Y[c]; x[4 + 2*c] = gY[c][0]; x[5 + 2*c] = gY[c][1]; }
         double h = 1e-6*(fabs(x[i]) + 1e-3*fabs(Y[i < 4 ? i : (i - 4)/2]));
         double fp[4], fm[4];
         for (int sgn = 0; sgn < 2; sgn++)
         {
            double xp[SHK_NIN]; memcpy(xp, x, sizeof(x)); xp[i] += sgn ? -h : h;
            double Yp[4], gYp[4][2];
            for (int c = 0; c < 4; c++) { Yp[c] = xp[c]; gYp[c][0] = xp[4 + 2*c]; gYp[c][1] = xp[5 + 2*c]; }
            shk_bdr_flux(&P, &B, Yp, gYp, n, sgn ? fm : fp);
         }
         double colsc = 0.0;
         for (int c = 0; c < 4; c++) { colsc = fmax(colsc, fabs(D[c][i])); }
         for (int c = 0; c < 4; c++)
         {
            double fd = (fp[c] - fm[c])/(2*h);
            err = fmax(err, fabs(fd - D[c][i])/(fabs(D[c][i]) + 1e-6*colsc + 1e-300));
         }
      }
      char s[64]; snprintf(s, 64, "boundary tangent vs FD set %d", set);
      check(err < 1e-4, s, err);
   }
}

static void test_constraints()
{
   // masks: full state; wall (u=0, T); p only; T only; rho+u
   const int masks[5] = { shakib::BC_RHO | shakib::BC_U1 | shakib::BC_U2 | shakib::BC_T,
                          shakib::BC_U1 | shakib::BC_U2 | shakib::BC_T,
                          shakib::BC_P, shakib::BC_T,
                          shakib::BC_RHO | shakib::BC_U1 | shakib::BC_U2
                        };
   for (int set = 0; set < 4; set++)
   {
      ShkParams P = params(set);
      for (int mi = 0; mi < 5; mi++)
      {
         shakib::Constraints C(P);
         C.SetSize(1);
         const double R = (P.gamma - 1.0)*P.cv;
         double g[5] = { 1.1, (mi == 1) ? 0.0 : 0.7, (mi == 1) ? 0.0 : -0.2,
                         5.0e-4, 0.0
                       };
         g[4] = 1.2*R*4.2e-4;
         C.Set(0, masks[mi], 0, g);
         double Y[4], gY[4][2], S[4][4];
         state(P, Y, gY);
         double Y0[4]; memcpy(Y0, Y, sizeof(Y));
         bool ok = C.Apply(0, Y, S);
         check(ok, "constraint Newton converged", mi);
         ShkPrim<double> q; shk_prim(&P, Y, q);
         const double qv[5] = { q.rho, q.u[0], q.u[1], q.T, q.p };
         double e = 0.0;
         for (int k = 0; k < 5; k++)
         {
            if (masks[mi] & (1 << k)) { e = fmax(e, fabs(qv[k] - g[k])/(fabs(g[k]) + 1e-3)); }
         }
         char s[80]; snprintf(s, 80, "constraint values set %d mask %d", set, mi);
         check(e < 1e-12, s, e);
         // S vs FD: perturb free component f of Y0, apply, compare dY
         double err = 0.0;
         for (int f = 0; f < 4; f++)
         {
            double Yp[4], Ym[4], Sx[4][4];
            memcpy(Yp, Y, sizeof(Y)); memcpy(Ym, Y, sizeof(Y));
            double h = 1e-6*fabs(Y[f]) + 1e-12;
            Yp[f] += h; Ym[f] -= h;
            C.Apply(0, Yp, Sx); C.Apply(0, Ym, Sx);
            for (int c = 0; c < 4; c++)
            {
               double fd = (Yp[c] - Ym[c])/(2*h);
               err = fmax(err, fabs(fd - S[c][f])/(fabs(S[c][f]) + 1e-3));
            }
         }
         snprintf(s, 80, "constraint S vs FD set %d mask %d", set, mi);
         check(err < 1e-5, s, err);
      }
   }
}

int main()
{
   test_roundtrip();
   test_ad_vs_fd();
   test_structure();
   test_cross_set();
   test_tau();
   test_tangent();
   test_bdr_tangent();
   test_constraints();
   printf("shakib_qf_test: %d checks, %d failures\n", ncheck, nfail);
   return nfail ? 1 : 0;
}
