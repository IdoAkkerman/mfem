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

/** @file qf_vapor.h
    Pointwise physics of the thermal Navier-Stokes-Korteweg reproduction
    (Liu, Landis, Gomez, Hughes, CMAME 297 (2015) 476-553, "vapor").

    This header is the only implementation of the physics (G1). The CPU
    integrator (integrator.cpp) and the libCEED QFunction of the GPU job call
    these functions. Rules: plain C++ that libCEED can JIT-compile, no MFEM
    classes, no allocation, no virtual calls, no exceptions, fixed-size arrays,
    only <math.h>. Parameters come in the plain struct VaporParams.

    Unknowns (eq. (125)), all in the same C^1 space, D = space dimension,
    NF = D + 3 fields:
      field 0       Y1 = rho
      fields 1..D   Y2.. = u/theta
      field D+1     Y5 = -1/theta
      field D+2     V (auxiliary variable)
    Equations (rows of the residual) use the same numbering: 0 mass (152),
    1..D momentum (153), D+1 energy (154), D+2 auxiliary (155).

    Time scheme (Section 3.7.1, eqs. (144)-(164)). The library (MFEM
    ImplicitMidpointSolver + TimeDepNonlinearForm, see PLAN.md 4b) hands the
    integrator the state y = Y_{n+1/2} and the rate k = (Y_{n+1} - Y_n)/Dt,
    with dt = Dt/2 (the integrator's time step). The reconstruction
      Y_n = y - dt k,   Y_{n+1} = y + dt k,   Dt = 2 dt
    is done here (vapor_levels()). The Newton unknown is k: the tangents are
    derivatives with respect to k, the state moving with dt*k.

    Point inputs (VaporPointT): y, grad y, k, grad k of every field, and the
    Laplacian of rho at n+1/2 (Delta rho_{n+1/2} in (161) and in
    div(grad rho/theta)). Not all of them are used (V enters only through its
    value at n+1/2); the layout is uniform to keep the CPU and GPU maps simple.
    The test functions need only values and first derivatives.

    Outputs (VaporResidualT): for equation e, the coefficient rv[e] of the
    test function value and rg[e][j] of its j-th physical derivative, i.e. the
    residual at the point is  w*rv[e] + sum_j dw/dx_j*rg[e][j].

    Sources: src[0] (mass), src[1..D] (momentum), src[D+1] (energy) are added
    as -(w, src). They are used by the manufactured solution (Section 4.1)
    and are evaluated by the caller at (x, t_{n+1/2}). Gravity b enters as in
    (153), (154): -(w, rho b) and -(w5, rho b.u), all at n+1/2.

    Transport coefficients: 1/Re = mu0 + mu1*rho, kappa = k0 + k1*rho, with
    rho = rho_{n+1/2}. Sections 4, 5.1, 5.2: mu1 = k1 = 0. Boiling
    (Section 5.3): mu0 = k0 = 0, mu1 = C_mu, k1 = C_kappa.
    The bulk viscosity follows (92): tau = mu (grad u + grad u^T
    - 2/3 div u I) in every dimension. */

#ifndef MFEM_QF_VAPOR_H
#define MFEM_QF_VAPOR_H

#ifndef CEED_RUNNING_JIT_PASS
#include <math.h>
#endif

#ifndef CEED_QFUNCTION_HELPER
#define CEED_QFUNCTION_HELPER static inline
#endif

#define VAPOR_MAX_DIM 3
#define VAPOR_MAX_NF 6
/// Point input slots per field: value + D gradient components.
#define VAPOR_MAX_NS (VAPOR_MAX_NF*(1 + VAPOR_MAX_DIM) + 1)
#define VAPOR_MAX_NO (VAPOR_MAX_NF*(1 + VAPOR_MAX_DIM))

/// Physical and numerical parameters (plain struct, also the libCEED context).
typedef struct
{
   double t;        ///< time t_{n+1/2} (first two members are set by the library)
   double dt;       ///< half time step, Dt/2 (the integrator's dt)
   double mu0;      ///< 1/Re (constant part of the viscosity)
   double mu1;      ///< C_mu (viscosity = mu0 + mu1*rho)
   double k0;       ///< kappa (constant part of the conductivity)
   double k1;       ///< C_kappa (conductivity = k0 + k1*rho)
   double We;       ///< Weber number
   double gamma;    ///< ratio of specific heats
   double b[VAPOR_MAX_DIM]; ///< body force (gravity)
   int dim;         ///< space dimension
   int pad;
} VaporParams;

CEED_QFUNCTION_HELPER int vapor_nf(int dim) { return dim + 3; }
/// Number of input slots (value and gradient per field, plus Delta rho).
CEED_QFUNCTION_HELPER int vapor_ns(int dim) { return (dim + 3)*(dim + 1) + 1; }
/// Number of outputs (value and gradient coefficient per equation).
CEED_QFUNCTION_HELPER int vapor_no(int dim) { return (dim + 3)*(dim + 1); }

// ---------------------------------------------------------------------------
// Forward-mode dual numbers (exact tangent without a second copy of the
// physics), as in miniapps/fluids/rbvms/qf_rbvms.h.
// ---------------------------------------------------------------------------
typedef struct { double v, d; } vapor_dual;

CEED_QFUNCTION_HELPER double vapor_val(double a) { return a; }
CEED_QFUNCTION_HELPER double vapor_val(vapor_dual a) { return a.v; }
CEED_QFUNCTION_HELPER double vapor_log(double a) { return log(a); }
CEED_QFUNCTION_HELPER vapor_dual vapor_log(vapor_dual a)
{ vapor_dual r; r.v = log(a.v); r.d = a.d/a.v; return r; }
CEED_QFUNCTION_HELPER vapor_dual operator+(vapor_dual a, vapor_dual b)
{ vapor_dual r; r.v = a.v + b.v; r.d = a.d + b.d; return r; }
CEED_QFUNCTION_HELPER vapor_dual operator-(vapor_dual a, vapor_dual b)
{ vapor_dual r; r.v = a.v - b.v; r.d = a.d - b.d; return r; }
CEED_QFUNCTION_HELPER vapor_dual operator-(vapor_dual a)
{ vapor_dual r; r.v = -a.v; r.d = -a.d; return r; }
CEED_QFUNCTION_HELPER vapor_dual operator*(vapor_dual a, vapor_dual b)
{ vapor_dual r; r.v = a.v*b.v; r.d = a.d*b.v + a.v*b.d; return r; }
CEED_QFUNCTION_HELPER vapor_dual operator/(vapor_dual a, vapor_dual b)
{ vapor_dual r; r.v = a.v/b.v; r.d = (a.d - r.v*b.d)/b.v; return r; }
CEED_QFUNCTION_HELPER vapor_dual operator+(vapor_dual a, double b)
{ vapor_dual r; r.v = a.v + b; r.d = a.d; return r; }
CEED_QFUNCTION_HELPER vapor_dual operator+(double b, vapor_dual a)
{ vapor_dual r; r.v = a.v + b; r.d = a.d; return r; }
CEED_QFUNCTION_HELPER vapor_dual operator-(vapor_dual a, double b)
{ vapor_dual r; r.v = a.v - b; r.d = a.d; return r; }
CEED_QFUNCTION_HELPER vapor_dual operator-(double b, vapor_dual a)
{ vapor_dual r; r.v = b - a.v; r.d = -a.d; return r; }
CEED_QFUNCTION_HELPER vapor_dual operator*(vapor_dual a, double b)
{ vapor_dual r; r.v = a.v*b; r.d = a.d*b; return r; }
CEED_QFUNCTION_HELPER vapor_dual operator*(double b, vapor_dual a)
{ vapor_dual r; r.v = a.v*b; r.d = a.d*b; return r; }
CEED_QFUNCTION_HELPER vapor_dual operator/(vapor_dual a, double b)
{ vapor_dual r; r.v = a.v/b; r.d = a.d/b; return r; }
CEED_QFUNCTION_HELPER vapor_dual operator/(double a, vapor_dual b)
{ vapor_dual r; r.v = a/b.v; r.d = -r.v*b.d/b.v; return r; }
CEED_QFUNCTION_HELPER vapor_dual vapor_make_dual(double v, double d)
{ vapor_dual r; r.v = v; r.d = d; return r; }
CEED_QFUNCTION_HELPER void vapor_set(double &a, double v) { a = v; }
CEED_QFUNCTION_HELPER void vapor_set(vapor_dual &a, double v) { a.v = v; a.d = 0.0; }

/** Multi-direction forward-mode dual number (N directions at once), used for
    the full pointwise tangent: one residual evaluation gives all columns, so
    the logarithms are evaluated once. */
template <int N>
struct vapor_mdual { double v; double d[N]; };

#define VAPOR_MD_BINOP(OP, DEXPR)                                          \
template <int N> CEED_QFUNCTION_HELPER                                     \
vapor_mdual<N> operator OP(const vapor_mdual<N> &a, const vapor_mdual<N> &b)\
{ vapor_mdual<N> r; r.v = a.v OP b.v;                                      \
  for (int i = 0; i < N; i++) { r.d[i] = DEXPR; } return r; }
VAPOR_MD_BINOP(+, a.d[i] + b.d[i])
VAPOR_MD_BINOP(-, a.d[i] - b.d[i])
VAPOR_MD_BINOP(*, a.d[i]*b.v + a.v*b.d[i])
#undef VAPOR_MD_BINOP
template <int N> CEED_QFUNCTION_HELPER
vapor_mdual<N> operator/(const vapor_mdual<N> &a, const vapor_mdual<N> &b)
{
   vapor_mdual<N> r; r.v = a.v/b.v; const double ib = 1.0/b.v;
   for (int i = 0; i < N; i++) { r.d[i] = (a.d[i] - r.v*b.d[i])*ib; }
   return r;
}
template <int N> CEED_QFUNCTION_HELPER
vapor_mdual<N> operator-(const vapor_mdual<N> &a)
{
   vapor_mdual<N> r; r.v = -a.v;
   for (int i = 0; i < N; i++) { r.d[i] = -a.d[i]; }
   return r;
}
template <int N> CEED_QFUNCTION_HELPER
vapor_mdual<N> operator+(const vapor_mdual<N> &a, double b)
{ vapor_mdual<N> r = a; r.v += b; return r; }
template <int N> CEED_QFUNCTION_HELPER
vapor_mdual<N> operator+(double b, const vapor_mdual<N> &a)
{ vapor_mdual<N> r = a; r.v += b; return r; }
template <int N> CEED_QFUNCTION_HELPER
vapor_mdual<N> operator-(const vapor_mdual<N> &a, double b)
{ vapor_mdual<N> r = a; r.v -= b; return r; }
template <int N> CEED_QFUNCTION_HELPER
vapor_mdual<N> operator-(double b, const vapor_mdual<N> &a)
{
   vapor_mdual<N> r; r.v = b - a.v;
   for (int i = 0; i < N; i++) { r.d[i] = -a.d[i]; }
   return r;
}
template <int N> CEED_QFUNCTION_HELPER
vapor_mdual<N> operator*(const vapor_mdual<N> &a, double b)
{
   vapor_mdual<N> r; r.v = a.v*b;
   for (int i = 0; i < N; i++) { r.d[i] = a.d[i]*b; }
   return r;
}
template <int N> CEED_QFUNCTION_HELPER
vapor_mdual<N> operator*(double b, const vapor_mdual<N> &a) { return a*b; }
template <int N> CEED_QFUNCTION_HELPER
vapor_mdual<N> operator/(const vapor_mdual<N> &a, double b) { return a*(1.0/b); }
template <int N> CEED_QFUNCTION_HELPER
vapor_mdual<N> operator/(double a, const vapor_mdual<N> &b)
{
   vapor_mdual<N> r; r.v = a/b.v; const double f = -r.v/b.v;
   for (int i = 0; i < N; i++) { r.d[i] = f*b.d[i]; }
   return r;
}
template <int N> CEED_QFUNCTION_HELPER
vapor_mdual<N> vapor_log(const vapor_mdual<N> &a)
{
   vapor_mdual<N> r; r.v = log(a.v); const double f = 1.0/a.v;
   for (int i = 0; i < N; i++) { r.d[i] = f*a.d[i]; }
   return r;
}

// ---------------------------------------------------------------------------
// Van der Waals functions, dimensionless form (91)-(104), b = 1,
// theta_ref = theta_crit. g = gamma.
// ---------------------------------------------------------------------------

/// Mathematical entropy H = -rho s (104).
template <typename T>
CEED_QFUNCTION_HELPER T vapor_H(T r, T th, double g)
{
   return (8.0/27.0)*r*(vapor_log(r/(1.0 - r)) - vapor_log(th)/(g - 1.0));
}

/// d^2 H / d theta^2.
template <typename T>
CEED_QFUNCTION_HELPER T vapor_H_tt(T r, T th, double g)
{
   return (8.0/27.0)*r/((g - 1.0)*th*th);
}

/// rho*Psi_loc(rho, theta), Psi_loc of (99).
template <typename T>
CEED_QFUNCTION_HELPER T vapor_rhoPsi(T r, T th, double g)
{
   const double c = 8.0/(27.0*(g - 1.0));
   return r*(-r + (8.0/27.0)*th*vapor_log(r/(1.0 - r)) - c*th*vapor_log(th)
             + c*th);
}

/// nu_loc(rho, theta) of (102) (= d(rho Psi_loc)/d rho).
template <typename T>
CEED_QFUNCTION_HELPER T vapor_nu(T r, T th, double g)
{
   const double c = 8.0/(27.0*(g - 1.0));
   return -2.0*r + 8.0*th/(27.0*(1.0 - r)) + (8.0/27.0)*th*vapor_log(r/(1.0 - r))
          - c*th*vapor_log(th) + c*th;
}

/// d^2 nu_loc / d rho^2.
template <typename T>
CEED_QFUNCTION_HELPER T vapor_nu_rr(T r, T th, double g)
{
   const T s = 1.0 - r;
   return 16.0*th/(27.0*s*s*s) + (8.0/27.0)*th*(1.0/(s*s) - 1.0/(r*r));
}

/// Thermodynamic pressure (91).
template <typename T>
CEED_QFUNCTION_HELPER T vapor_p(T r, T th)
{
   return 8.0*th*r/(27.0*(1.0 - r)) - r*r;
}

/// Total energy density rho E (142); u2 = |u|^2, g2 = |grad rho|^2.
template <typename T>
CEED_QFUNCTION_HELPER T vapor_rhoE(T r, T u2, T th, T g2, double g, double We)
{
   return vapor_rhoPsi(r, th, g) - th*vapor_H(r, th, g) + 0.5*r*u2
          + g2/(2.0*We);
}

// ---------------------------------------------------------------------------
// Point data and the residual of (152)-(155)
// ---------------------------------------------------------------------------

/// State at one quadrature point (scalar type T).
template <typename T>
struct VaporPointT
{
   T y[VAPOR_MAX_NF];                   ///< Y_{n+1/2}
   T gy[VAPOR_MAX_NF][VAPOR_MAX_DIM];   ///< grad Y_{n+1/2}
   T k[VAPOR_MAX_NF];                   ///< (Y_{n+1} - Y_n)/Dt
   T gk[VAPOR_MAX_NF][VAPOR_MAX_DIM];   ///< grad of k
   T lap;                               ///< Delta rho_{n+1/2}
};
typedef VaporPointT<double> VaporPoint;

/// Residual coefficients at one quadrature point (scalar type T).
template <typename T>
struct VaporResidualT
{
   T rv[VAPOR_MAX_NF];                  ///< coefficient of the test value
   T rg[VAPOR_MAX_NF][VAPOR_MAX_DIM];   ///< coefficient of the test gradient
};
typedef VaporResidualT<double> VaporResidual;

/// Primitive variables from the entropy-type variables Y of one level.
template <typename T>
CEED_QFUNCTION_HELPER void vapor_primitive(int dim, const T *Y, T &r, T *u,
                                           T &th)
{
   r = Y[0];
   th = -1.0/Y[dim + 1];
   for (int i = 0; i < dim; i++) { u[i] = th*Y[1 + i]; }
}

/** Y at the levels n (Y0) and n+1 (Y1) from (y, k) at the point: the
    reconstruction of PLAN.md 4b. Only the first D+2 fields (V is used at
    n+1/2 only). */
template <typename T>
CEED_QFUNCTION_HELPER void vapor_levels(const VaporParams *prm,
                                        const VaporPointT<T> &p, T *Y0, T *Y1)
{
   const int dim = prm->dim;
   for (int f = 0; f < dim + 2; f++)
   {
      Y0[f] = p.y[f] - prm->dt*p.k[f];
      Y1[f] = p.y[f] + prm->dt*p.k[f];
   }
}

/** Pointwise residual of the fully discrete scheme (152)-(155), templated on
    the scalar type (double or vapor_dual). @a src: see the file comment
    (may be NULL). */
template <typename T>
CEED_QFUNCTION_HELPER void vapor_residual_t(const VaporParams *prm,
                                            const VaporPointT<T> &p,
                                            const double *src,
                                            VaporResidualT<T> &R)
{
   const int D = prm->dim, iE = D + 1, iV = D + 2;
   const double g = prm->gamma, We = prm->We;
   const double Dt = 2.0*prm->dt;

   // Levels n, n+1 and their primitive variables
   T Y0[VAPOR_MAX_NF], Y1[VAPOR_MAX_NF];
   vapor_levels(prm, p, Y0, Y1);
   T r0, r1, th0, th1, u0[VAPOR_MAX_DIM], u1[VAPOR_MAX_DIM];
   vapor_primitive(D, Y0, r0, u0, th0);
   vapor_primitive(D, Y1, r1, u1, th1);

   // Midpoint quantities from Y_{n+1/2} (156)-(159)
   T rh, th, uh[VAPOR_MAX_DIM];
   vapor_primitive(D, p.y, rh, uh, th);
   const T Vh = p.y[iV];
   const T Y5 = p.y[iE];
   T grho[VAPOR_MAX_DIM], gth[VAPOR_MAX_DIM], gu[VAPOR_MAX_DIM][VAPOR_MAX_DIM];
   for (int j = 0; j < D; j++)
   {
      grho[j] = p.gy[0][j];
      gth[j] = p.gy[iE][j]/(Y5*Y5);              // theta = -1/Y5
   }
   for (int i = 0; i < D; i++)
      for (int j = 0; j < D; j++)
      {
         gu[i][j] = p.y[1 + i]*gth[j] + th*p.gy[1 + i][j];   // u = theta Y
      }
   T divu = gu[0][0];
   for (int i = 1; i < D; i++) { divu = divu + gu[i][i]; }
   T u2 = uh[0]*uh[0], g2 = grho[0]*grho[0], gg = grho[0]*gth[0];
   for (int i = 1; i < D; i++)
   {
      u2 = u2 + uh[i]*uh[i];
      g2 = g2 + grho[i]*grho[i];
      gg = gg + grho[i]*gth[i];
   }
   // div(grad rho/theta) = Delta rho/theta - grad rho.grad theta/theta^2
   const T Dq = p.lap/th - gg/(th*th);

   const T mu = prm->mu0 + prm->mu1*rh;
   const T kap = prm->k0 + prm->k1*rh;
   const T Hh = vapor_H(rh, th, g);                                  // (164)

   // tau (160) and varsigma (161), both symmetric
   T tau[VAPOR_MAX_DIM][VAPOR_MAX_DIM], sig[VAPOR_MAX_DIM][VAPOR_MAX_DIM];
   const T sdiag = (rh*p.lap + 0.5*g2)/We;
   for (int i = 0; i < D; i++)
      for (int j = 0; j < D; j++)
      {
         tau[i][j] = mu*(gu[i][j] + gu[j][i]);
         sig[i][j] = -grho[i]*grho[j]/We;
         if (i == j)
         {
            tau[i][j] = tau[i][j] - (2.0/3.0)*mu*divu;
            sig[i][j] = sig[i][j] + sdiag;
         }
      }

   // (152) mass: ([[rho]]/Dt, w1) - (grad w1, rho u)
   R.rv[0] = p.k[0];
   if (src) { R.rv[0] = R.rv[0] - src[0]; }
   for (int j = 0; j < D; j++) { R.rg[0][j] = -rh*uh[j]; }

   // (153) momentum
   const T cw = Vh*th + 0.5*u2 + th*Dq/We;          // multiplies grad rho
   const T cd = rh*Vh*th + 0.5*rh*u2 + rh*th*Dq/We; // multiplies div w
   for (int i = 0; i < D; i++)
   {
      R.rv[1 + i] = (r1*u1[i] - r0*u0[i])/Dt - cw*grho[i] - Hh*gth[i]
                    - rh*prm->b[i];
      if (src) { R.rv[1 + i] = R.rv[1 + i] - src[1 + i]; }
      for (int j = 0; j < D; j++)
      {
         R.rg[1 + i][j] = -rh*uh[i]*uh[j] + tau[i][j] + sig[i][j];
      }
      R.rg[1 + i][i] = R.rg[1 + i][i] - cd;
   }

   // (154) energy, with the jump (146) = (148) - (149) + (150) + (151)
   const T dth = th1 - th0;
   const T jPsi = vapor_rhoPsi(rh, th1, g) - vapor_rhoPsi(rh, th0, g)
                  + vapor_rhoPsi(r1, th, g) - vapor_rhoPsi(r0, th, g);
   const T jTH = th*(vapor_H(r1, th1, g) - vapor_H(r0, th0, g))
                 + 0.5*dth*(vapor_H(rh, th1, g) + vapor_H(rh, th0, g))
                 - (dth*dth*dth/12.0)*vapor_H_tt(rh, th1, g);
   T u20 = u0[0]*u0[0], u21 = u1[0]*u1[0], u01 = u0[0]*u1[0];
   T g20, g21;
   {
      const T a0 = grho[0] - prm->dt*p.gk[0][0];
      const T a1 = grho[0] + prm->dt*p.gk[0][0];
      g20 = a0*a0; g21 = a1*a1;
   }
   for (int i = 1; i < D; i++)
   {
      u20 = u20 + u0[i]*u0[i];
      u21 = u21 + u1[i]*u1[i];
      u01 = u01 + u0[i]*u1[i];
      const T a0 = grho[i] - prm->dt*p.gk[0][i];
      const T a1 = grho[i] + prm->dt*p.gk[0][i];
      g20 = g20 + a0*a0;
      g21 = g21 + a1*a1;
   }
   const T jKin = 0.5*(r1*u21 - r0*u20);
   const T jSurf = (g21 - g20)/(2.0*We);
   const T jE = jPsi - jTH + jKin + jSurf;
   T bu = prm->b[0]*uh[0];
   for (int i = 1; i < D; i++) { bu = bu + prm->b[i]*uh[i]; }
   R.rv[iE] = jE/Dt - rh*bu;
   if (src) { R.rv[iE] = R.rv[iE] - src[iE]; }
   const T fs = rh*Vh*th - th*Hh + g2/(2.0*We) + rh*th*Dq/We + rh*u2;
   const T cPi = rh*divu/We;
   for (int j = 0; j < D; j++)
   {
      T tu = tau[j][0]*uh[0] + sig[j][0]*uh[0];
      for (int i = 1; i < D; i++) { tu = tu + (tau[j][i] + sig[j][i])*uh[i]; }
      // -(grad w5, s u) + (grad w5, (tau + sig) u) - (grad w5, q)
      // - (grad w5, Pi), q = -kappa grad theta, Pi = rho div u grad rho/We
      R.rg[iE][j] = -fs*uh[j] + tu + kap*gth[j] - cPi*grho[j];
   }

   // (155) auxiliary variable, quadrature rule in rho
   const T drho = r1 - r0;
   const T nuq = 0.5*(vapor_nu(r0, th, g) + vapor_nu(r1, th, g))
                 - (drho*drho/12.0)*vapor_nu_rr(r0, th, g);
   R.rv[iV] = Vh - nuq/th + u01/(2.0*th);
   for (int j = 0; j < D; j++) { R.rg[iV][j] = -grho[j]/(We*th); }
}

/// Pointwise residual (double).
CEED_QFUNCTION_HELPER void vapor_residual(const VaporParams *prm,
                                          const VaporPoint &p,
                                          const double *src, VaporResidual &R)
{
   vapor_residual_t<double>(prm, p, src, R);
}

/// Flatten the outputs: index e*(D+1) (value) and e*(D+1)+1+j (gradient).
template <typename T>
CEED_QFUNCTION_HELPER void vapor_flatten(int dim, const VaporResidualT<T> &R,
                                         T *o)
{
   const int nf = dim + 3;
   for (int e = 0; e < nf; e++)
   {
      o[e*(dim + 1)] = R.rv[e];
      for (int j = 0; j < dim; j++) { o[e*(dim + 1) + 1 + j] = R.rg[e][j]; }
   }
}

/** Jacobian action at the point: derivative of the outputs in the direction
    of the rate, d = (dk, grad dk per field, Delta dk_rho), i.e. the state
    moves by dt*d and the rate by d. @a dir has the slot layout of
    vapor_tangent() (vapor_ns(dim) entries); @a jv gets vapor_no(dim). */
CEED_QFUNCTION_HELPER void vapor_jvp(const VaporParams *prm, const VaporPoint &p,
                                     const double *src, const double *dir,
                                     double *jv)
{
   const int D = prm->dim, nf = D + 3;
   const double dt = prm->dt;
   VaporPointT<vapor_dual> q;
   for (int f = 0; f < nf; f++)
   {
      const double dv = dir[f*(D + 1)];
      q.y[f] = vapor_make_dual(p.y[f], dt*dv);
      q.k[f] = vapor_make_dual(p.k[f], dv);
      for (int j = 0; j < D; j++)
      {
         const double dg = dir[f*(D + 1) + 1 + j];
         q.gy[f][j] = vapor_make_dual(p.gy[f][j], dt*dg);
         q.gk[f][j] = vapor_make_dual(p.gk[f][j], dg);
      }
   }
   q.lap = vapor_make_dual(p.lap, dt*dir[nf*(D + 1)]);
   VaporResidualT<vapor_dual> R;
   vapor_residual_t<vapor_dual>(prm, q, src, R);
   vapor_dual o[VAPOR_MAX_NO];
   vapor_flatten(D, R, o);
   for (int i = 0; i < nf*(D + 1); i++) { jv[i] = o[i].d; }
}

/// Pointwise tangent with NS (= vapor_ns(dim)) simultaneous directions.
template <int NS>
CEED_QFUNCTION_HELPER void vapor_tangent_n(const VaporParams *prm,
                                           const VaporPoint &p,
                                           const double *src, double *T)
{
   const int D = prm->dim, nf = D + 3, no = vapor_no(D);
   const double dt = prm->dt;
   typedef vapor_mdual<NS> MD;
   VaporPointT<MD> q;
   for (int f = 0; f < nf; f++)
   {
      q.y[f].v = p.y[f];
      q.k[f].v = p.k[f];
      for (int j = 0; j < D; j++) { q.gy[f][j].v = p.gy[f][j]; q.gk[f][j].v = p.gk[f][j]; }
      for (int s = 0; s < NS; s++)
      {
         q.y[f].d[s] = 0.0; q.k[f].d[s] = 0.0;
         for (int j = 0; j < D; j++) { q.gy[f][j].d[s] = 0.0; q.gk[f][j].d[s] = 0.0; }
      }
      // slot f*(D+1): value; f*(D+1)+1+j: gradient. V: value only.
      const int sv = f*(D + 1);
      q.y[f].d[sv] = dt;
      q.k[f].d[sv] = 1.0;
      if (f < D + 2)
      {
         for (int j = 0; j < D; j++)
         {
            q.gy[f][j].d[sv + 1 + j] = dt;
            q.gk[f][j].d[sv + 1 + j] = 1.0;
         }
      }
   }
   q.lap.v = p.lap;
   for (int s = 0; s < NS; s++) { q.lap.d[s] = 0.0; }
   q.lap.d[NS - 1] = dt;
   VaporResidualT<MD> R;
   vapor_residual_t<MD>(prm, q, src, R);
   MD o[VAPOR_MAX_NO];
   vapor_flatten(D, R, o);
   for (int i = 0; i < no; i++)
      for (int s = 0; s < NS; s++) { T[i*NS + s] = o[i].d[s]; }
}

/** Pointwise tangent: T[o*ns + s] = d(output o)/d(slot s) with respect to the
    rate (state moving with dt), ns = vapor_ns(dim), no = vapor_no(dim).
    Slot f*(D+1) is the value of field f, f*(D+1)+1+j its j-th derivative, and
    slot nf*(D+1) the Laplacian of rho. The gradient slots of V are zero (V
    enters through its value only). Row-major. */
CEED_QFUNCTION_HELPER void vapor_tangent(const VaporParams *prm,
                                         const VaporPoint &p, const double *src,
                                         double *T)
{
   if (prm->dim == 1) { vapor_tangent_n<9>(prm, p, src, T); }
   else if (prm->dim == 2) { vapor_tangent_n<16>(prm, p, src, T); }
   else { vapor_tangent_n<25>(prm, p, src, T); }
}

// ---------------------------------------------------------------------------
// Monitor quantities at one time level (not at n+1/2)
// ---------------------------------------------------------------------------

/// Quantities per point of one time level, see vapor_point_monitor().
typedef struct
{
   double rho, theta, H, rhoE, mom[VAPOR_MAX_DIM], u2;
} VaporMonitorPoint;

/** Monitor densities from Y and grad rho of one time level: entropy H (104),
    total energy rho E (142), momentum rho u, rho, theta. */
CEED_QFUNCTION_HELPER void vapor_point_monitor(const VaporParams *prm,
                                               const double *Y,
                                               const double *grho,
                                               VaporMonitorPoint *m)
{
   const int D = prm->dim;
   double r, th, u[VAPOR_MAX_DIM];
   vapor_primitive(D, Y, r, u, th);
   double u2 = 0.0, g2 = 0.0;
   for (int i = 0; i < D; i++)
   {
      u2 += u[i]*u[i];
      g2 += grho[i]*grho[i];
      m->mom[i] = r*u[i];
   }
   m->rho = r;
   m->theta = th;
   m->u2 = u2;
   m->H = vapor_H(r, th, prm->gamma);
   m->rhoE = vapor_rhoE(r, u2, th, g2, prm->gamma, prm->We);
}

#endif
