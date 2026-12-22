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

/** @file qf_rbvms.h
    Pointwise physics of the RBVMS miniapp.

    This header is the only implementation of the RBVMS physics. It is used by
    the CPU integrators (integrator.cpp) and by the libCEED QFunctions
    (qf_rbvms_ceed.h), so it must stay plain C++ that libCEED can JIT-compile
    for the GPU: no MFEM classes, no allocation, no virtual calls, no
    exceptions, fixed-size arrays and only <math.h>.

    Conventions at one quadrature point, with D the space dimension and
    NH = D(D+1)/2:
    - gu[i][j] = d u_i / d x_j (physical gradient);
    - hu[i][h] is the symmetric physical Hessian of u_i in the ordering of
      mfem::FiniteElement::CalcPhysHessian (2D: xx, xy, yy; 3D: xx, xy, xz,
      yy, yz, zz), see rbvms_hidx();
    - the state is x = x0 + dt*k and the rate is k, as in
      mfem::BlockTimeDepNonlinearForm. The Newton unknown is the rate k, so
      the tangents below are derivatives with respect to k (the state moves
      with dt*k);
    - residual outputs are the coefficients of the test functions: for the
      velocity test function w_a = N_a e_i the residual is
      wdetJ*(N_a rv[i] + sum_j dN_a/dx_j rg[i][j]); for the pressure test
      function q_a = N_a it is wdetJ*(N_a qv + sum_j dN_a/dx_j qg[j]).

    Two linearizations are provided:
    - rbvms_jvp_legacy(): the approximate tangent of the original CPU code
      (frozen tau, Picard-type convection, diagonal part of the strong-residual
      derivative only). This is the default for the CPU and the libCEED paths
      and keeps the Newton histories of the miniapp unchanged.
    - rbvms_jvp_exact(): the exact directional derivative, obtained by
      evaluating the residual with forward-mode dual numbers. No second copy
      of the physics is involved. */

#ifndef MFEM_QF_RBVMS_H
#define MFEM_QF_RBVMS_H

#ifndef CEED_RUNNING_JIT_PASS
#include <math.h>
#endif

#ifndef CEED_QFUNCTION_HELPER
#define CEED_QFUNCTION_HELPER static inline
#endif

#define RBVMS_MAX_DIM 3
#define RBVMS_MAX_NH 6

/// Physical and numerical parameters (plain struct, also the libCEED context).
typedef struct
{
   double t;      ///< time (first two members are set by the library)
   double dt;     ///< time step
   double rho;    ///< density
   double mu;     ///< dynamic viscosity
   double f[RBVMS_MAX_DIM]; ///< constant body force (libCEED path)
   int dim;       ///< space dimension
   int hess;      ///< 1: use the Hessian in the strong residual (order >= 2)
   int jac;       ///< 0: legacy tangent, 1: exact tangent
   int pad;
} RBVMSParams;

/// Symmetric Hessian index of (i,j), in the ordering of CalcPhysHessian.
CEED_QFUNCTION_HELPER int rbvms_hidx(int dim, int i, int j)
{
   if (dim == 2) { return i + j; }
   const int a = i < j ? i : j, b = i < j ? j : i;
   return (a == 0) ? b : a + b + 1;
}

/// Minimal forward-mode dual number, used for the exact tangent.
typedef struct { double v, d; } rbvms_dual;

CEED_QFUNCTION_HELPER double rbvms_val(double a) { return a; }
CEED_QFUNCTION_HELPER double rbvms_val(rbvms_dual a) { return a.v; }
CEED_QFUNCTION_HELPER double rbvms_sqrt(double a) { return sqrt(a); }
CEED_QFUNCTION_HELPER rbvms_dual rbvms_sqrt(rbvms_dual a)
{
   rbvms_dual r; r.v = sqrt(a.v); r.d = 0.5*a.d/r.v; return r;
}
CEED_QFUNCTION_HELPER rbvms_dual operator+(rbvms_dual a, rbvms_dual b)
{ rbvms_dual r; r.v = a.v + b.v; r.d = a.d + b.d; return r; }
CEED_QFUNCTION_HELPER rbvms_dual operator-(rbvms_dual a, rbvms_dual b)
{ rbvms_dual r; r.v = a.v - b.v; r.d = a.d - b.d; return r; }
CEED_QFUNCTION_HELPER rbvms_dual operator-(rbvms_dual a)
{ rbvms_dual r; r.v = -a.v; r.d = -a.d; return r; }
CEED_QFUNCTION_HELPER rbvms_dual operator*(rbvms_dual a, rbvms_dual b)
{ rbvms_dual r; r.v = a.v*b.v; r.d = a.d*b.v + a.v*b.d; return r; }
CEED_QFUNCTION_HELPER rbvms_dual operator/(rbvms_dual a, rbvms_dual b)
{
   rbvms_dual r; r.v = a.v/b.v; r.d = (a.d - r.v*b.d)/b.v; return r;
}
CEED_QFUNCTION_HELPER rbvms_dual operator+(rbvms_dual a, double b)
{ rbvms_dual r; r.v = a.v + b; r.d = a.d; return r; }
CEED_QFUNCTION_HELPER rbvms_dual operator+(double b, rbvms_dual a)
{ rbvms_dual r; r.v = a.v + b; r.d = a.d; return r; }
CEED_QFUNCTION_HELPER rbvms_dual operator-(rbvms_dual a, double b)
{ rbvms_dual r; r.v = a.v - b; r.d = a.d; return r; }
CEED_QFUNCTION_HELPER rbvms_dual operator-(double b, rbvms_dual a)
{ rbvms_dual r; r.v = b - a.v; r.d = -a.d; return r; }
CEED_QFUNCTION_HELPER rbvms_dual operator*(rbvms_dual a, double b)
{ rbvms_dual r; r.v = a.v*b; r.d = a.d*b; return r; }
CEED_QFUNCTION_HELPER rbvms_dual operator*(double b, rbvms_dual a)
{ rbvms_dual r; r.v = a.v*b; r.d = a.d*b; return r; }
CEED_QFUNCTION_HELPER rbvms_dual operator/(double a, rbvms_dual b)
{
   rbvms_dual r; r.v = a/b.v; r.d = -r.v*b.d/b.v; return r;
}
CEED_QFUNCTION_HELPER rbvms_dual rbvms_make_dual(double v, double d)
{ rbvms_dual r; r.v = v; r.d = d; return r; }

// ---------------------------------------------------------------------------
// Interior RBVMS integrator
// ---------------------------------------------------------------------------

/// State at one quadrature point of the interior integrator (scalar type T).
template <typename T>
struct RBVMSPointT
{
   T u[RBVMS_MAX_DIM];                    ///< velocity (state)
   T gu[RBVMS_MAX_DIM][RBVMS_MAX_DIM];    ///< velocity gradient
   T hu[RBVMS_MAX_DIM][RBVMS_MAX_NH];     ///< velocity Hessian
   T k[RBVMS_MAX_DIM];                    ///< velocity rate
   T p;                                   ///< pressure (state)
   T gp[RBVMS_MAX_DIM];                   ///< pressure gradient
};
typedef RBVMSPointT<double> RBVMSPoint;

/// Residual coefficients at one quadrature point (scalar type T).
template <typename T>
struct RBVMSResidualT
{
   T rv[RBVMS_MAX_DIM];                   ///< momentum, coefficient of N_a
   T rg[RBVMS_MAX_DIM][RBVMS_MAX_DIM];    ///< momentum, coefficient of dN_a
   T qv;                                  ///< continuity, coefficient of N_a
   T qg[RBVMS_MAX_DIM];                   ///< continuity, coefficient of dN_a
};
typedef RBVMSResidualT<double> RBVMSResidual;

/** Direction in the rate variables (velocity rate and pressure rate) at one
    quadrature point: its value, gradient and Hessian. */
typedef struct
{
   double k[RBVMS_MAX_DIM];
   double gk[RBVMS_MAX_DIM][RBVMS_MAX_DIM];
   double hk[RBVMS_MAX_DIM][RBVMS_MAX_NH];
   double kp;
   double gkp[RBVMS_MAX_DIM];
} RBVMSDirection;

/** Stabilisation parameters tau_m and tau_c of RBVMS. @a G is the metric
    tensor G = J^{-T} J^{-1}. Also returns the squared CFL number. */
template <typename T>
CEED_QFUNCTION_HELPER void rbvms_tau(const RBVMSParams *prm,
                                     const double G[RBVMS_MAX_DIM][RBVMS_MAX_DIM],
                                     const T u[RBVMS_MAX_DIM],
                                     T &tau_m, T &tau_c, double &cfl2)
{
   const int dim = prm->dim;
   const double Cd = 24.0;
   const double Ct = 1.0;
   const double dt = prm->dt, rho = prm->rho, mu = prm->mu;

   // Temporal part
   double tm0 = dt > 0.0 ? Ct/(dt*dt) : 1e-10;

   // Convective part
   T tc = 0.0*u[0];
   for (int j = 0; j < dim; j++)
   {
      for (int i = 0; i < dim; i++)
      {
         tc = tc + G[i][j]*u[i]*u[j];
      }
   }
   cfl2 = rbvms_val(tc)/tm0;
   T tm = (tc + tm0)*(rho*rho);

   // Diffusive part
   const double tmp = Cd*Cd*mu*mu;
   double gg = 0.0, trG = 0.0;
   for (int j = 0; j < dim; j++)
   {
      for (int i = 0; i < dim; i++)
      {
         gg += tmp*G[i][j]*G[i][j];
      }
      trG += G[j][j];
   }
   tm = tm + gg;

   // Momentum and continuity stabilisation parameters
   tau_m = 1.0/rbvms_sqrt(tm);
   tau_c = 1.0/(tau_m*trG);
}

/** Pointwise RBVMS residual (templated on the scalar type for the exact
    tangent). @a f is the body force at the point. */
template <typename T>
CEED_QFUNCTION_HELPER void rbvms_residual_t(const RBVMSParams *prm,
                                            const double G[RBVMS_MAX_DIM][RBVMS_MAX_DIM],
                                            const double f[RBVMS_MAX_DIM],
                                            const RBVMSPointT<T> &s,
                                            RBVMSResidualT<T> &r,
                                            double &cfl2)
{
   const int dim = prm->dim;
   const double rho = prm->rho, mu = prm->mu;

   // Strong momentum residual
   T res_m[RBVMS_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      T c = 0.0*s.u[0];
      for (int j = 0; j < dim; j++) { c = c + s.gu[i][j]*s.u[j]; }
      res_m[i] = (c + s.k[i])*rho + s.gp[i] - f[i];
   }
   if (prm->hess)
   {
      for (int i = 0; i < dim; ++i)
      {
         for (int j = 0; j < dim; ++j)
         {
            res_m[j] = res_m[j] - mu*(s.hu[j][rbvms_hidx(dim,i,i)] +
                                      s.hu[i][rbvms_hidx(dim,j,i)]);
         }
      }
   }
   // Strong continuity residual
   T res_c = 0.0*s.u[0];
   for (int i = 0; i < dim; i++) { res_c = res_c + s.gu[i][i]; }

   // Stabilisation parameters
   T tau_m, tau_c;
   rbvms_tau(prm, G, s.u, tau_m, tau_c, cfl2);

   // Small scale reconstruction
   T up[RBVMS_MAX_DIM], ut[RBVMS_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      up[i] = -tau_m*res_m[i];
      ut[i] = s.u[i] + up[i];
   }
   const T pt = s.p - tau_c*res_c;

   // Momentum: flux = -p I + 2 mu sym(grad u) - rho u u^T, force/acceleration
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++)
      {
         r.rg[i][j] = mu*(s.gu[i][j] + s.gu[j][i]) - rho*ut[i]*ut[j];
      }
      r.rg[i][i] = r.rg[i][i] - pt;
      r.rv[i] = rho*s.k[i] - f[i];
   }

   // Continuity: Galerkin + PSPG
   r.qv = -res_c;
   for (int i = 0; i < dim; i++) { r.qg[i] = up[i]; }
}

/// Pointwise RBVMS residual (double).
CEED_QFUNCTION_HELPER void rbvms_residual(const RBVMSParams *prm,
                                          const double G[RBVMS_MAX_DIM][RBVMS_MAX_DIM],
                                          const double f[RBVMS_MAX_DIM],
                                          const RBVMSPoint &s,
                                          RBVMSResidual &r,
                                          double &cfl2)
{
   rbvms_residual_t<double>(prm, G, f, s, r, cfl2);
}

/** Exact directional derivative of the residual with respect to the rate,
    in the direction @a d (forward-mode dual numbers). */
CEED_QFUNCTION_HELPER void rbvms_jvp_exact(const RBVMSParams *prm,
                                           const double G[RBVMS_MAX_DIM][RBVMS_MAX_DIM],
                                           const double f[RBVMS_MAX_DIM],
                                           const RBVMSPoint &s,
                                           const RBVMSDirection &d,
                                           RBVMSResidual &dr)
{
   const int dim = prm->dim, nh = (dim*(dim+1))/2;
   const double dt = prm->dt;
   RBVMSPointT<rbvms_dual> sd;
   RBVMSResidualT<rbvms_dual> rd;
   for (int i = 0; i < dim; i++)
   {
      sd.u[i] = rbvms_make_dual(s.u[i], dt*d.k[i]);
      sd.k[i] = rbvms_make_dual(s.k[i], d.k[i]);
      sd.gp[i] = rbvms_make_dual(s.gp[i], dt*d.gkp[i]);
      for (int j = 0; j < dim; j++)
      {
         sd.gu[i][j] = rbvms_make_dual(s.gu[i][j], dt*d.gk[i][j]);
      }
      for (int h = 0; h < nh; h++)
      {
         sd.hu[i][h] = rbvms_make_dual(s.hu[i][h], dt*d.hk[i][h]);
      }
   }
   sd.p = rbvms_make_dual(s.p, dt*d.kp);
   double cfl2;
   rbvms_residual_t<rbvms_dual>(prm, G, f, sd, rd, cfl2);
   for (int i = 0; i < dim; i++)
   {
      dr.rv[i] = rd.rv[i].d;
      dr.qg[i] = rd.qg[i].d;
      for (int j = 0; j < dim; j++) { dr.rg[i][j] = rd.rg[i][j].d; }
   }
   dr.qv = rd.qv.d;
}

/** Legacy (approximate) tangent of the original CPU implementation, applied
    to the direction @a d. Approximations: tau_m and tau_c are frozen; the
    convective flux is linearized in its first factor only (Picard); the
    derivative of the small scales keeps only the acceleration, the
    convective u.grad(du) and the Laplacian parts; the transposed viscous term
    is replaced by mu div(du) I; the pressure-gradient part of the small scales
    in the convective flux misses the factor rho. */
CEED_QFUNCTION_HELPER void rbvms_jvp_legacy(const RBVMSParams *prm,
                                            const double G[RBVMS_MAX_DIM][RBVMS_MAX_DIM],
                                            const double f[RBVMS_MAX_DIM],
                                            const RBVMSPoint &s,
                                            const RBVMSDirection &d,
                                            RBVMSResidual &dr)
{
   const int dim = prm->dim;
   const double rho = prm->rho, mu = prm->mu, dt = prm->dt;

   // Strong momentum residual and small scales at the state
   double res_m[RBVMS_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      double c = 0.0;
      for (int j = 0; j < dim; j++) { c += s.gu[i][j]*s.u[j]; }
      res_m[i] = (c + s.k[i])*rho + s.gp[i] - f[i];
   }
   if (prm->hess)
   {
      for (int i = 0; i < dim; ++i)
      {
         for (int j = 0; j < dim; ++j)
         {
            res_m[j] -= mu*(s.hu[j][rbvms_hidx(dim,i,i)] +
                            s.hu[i][rbvms_hidx(dim,j,i)]);
         }
      }
   }
   double tau_m, tau_c, cfl2;
   rbvms_tau(prm, G, s.u, tau_m, tau_c, cfl2);
   double ut[RBVMS_MAX_DIM];
   for (int i = 0; i < dim; i++) { ut[i] = s.u[i] - tau_m*res_m[i]; }

   // Derivative of the small scales (diagonal part only)
   double dup[RBVMS_MAX_DIM];
   double divd = 0.0;
   for (int r = 0; r < dim; r++)
   {
      double ugd = 0.0;
      for (int j = 0; j < dim; j++) { ugd += s.u[j]*d.gk[r][j]; }
      dup[r] = -tau_m*rho*(d.k[r] + dt*ugd);
      if (prm->hess)
      {
         for (int i = 0; i < dim; i++)
         {
            dup[r] += tau_m*dt*mu*d.hk[r][rbvms_hidx(dim,i,i)];
         }
      }
      divd += d.gk[r][r];
   }

   for (int r = 0; r < dim; r++)
   {
      dr.rv[r] = rho*d.k[r];
      for (int k = 0; k < dim; k++)
      {
         dr.rg[r][k] = -dt*rho*ut[k]*d.k[r] - rho*ut[k]*dup[r]
                       + mu*dt*d.gk[r][k] + dt*tau_m*ut[k]*d.gkp[r];
      }
      dr.rg[r][r] += dt*(mu + tau_c)*divd - dt*d.kp;
      dr.qg[r] = -dt*tau_m*d.gkp[r] + dup[r];
   }
   dr.qv = -dt*divd;
}

/// Tangent selected by prm->jac (0: legacy, 1: exact).
CEED_QFUNCTION_HELPER void rbvms_jvp(const RBVMSParams *prm,
                                     const double G[RBVMS_MAX_DIM][RBVMS_MAX_DIM],
                                     const double f[RBVMS_MAX_DIM],
                                     const RBVMSPoint &s,
                                     const RBVMSDirection &d,
                                     RBVMSResidual &dr)
{
   if (prm->jac == 1) { rbvms_jvp_exact(prm, G, f, s, d, dr); }
   else { rbvms_jvp_legacy(prm, G, f, s, d, dr); }
}

// ---------------------------------------------------------------------------
// Outflow boundary integrator
// ---------------------------------------------------------------------------

/** Outflow residual: @a nor is the area-scaled outward normal (n da), so the
    weight is the reference quadrature weight only. Output @a rv is the
    coefficient of N_a for the velocity test functions. */
CEED_QFUNCTION_HELPER void rbvms_outflow_residual(const RBVMSParams *prm,
                                                  const double u[RBVMS_MAX_DIM],
                                                  const double nor[RBVMS_MAX_DIM],
                                                  const double traction[RBVMS_MAX_DIM],
                                                  double rv[RBVMS_MAX_DIM])
{
   const int dim = prm->dim;
   double un = 0.0, nn = 0.0;
   for (int i = 0; i < dim; i++) { un += u[i]*nor[i]; nn += nor[i]*nor[i]; }
   nn = sqrt(nn);
   for (int i = 0; i < dim; i++) { rv[i] = -nn*traction[i]; }
   if (un < 0.0) { return; }
   for (int i = 0; i < dim; i++) { rv[i] += prm->rho*un*u[i]; }
}

/// Outflow tangent (exact, apart from the switch at u.n = 0).
CEED_QFUNCTION_HELPER void rbvms_outflow_jvp(const RBVMSParams *prm,
                                             const double u[RBVMS_MAX_DIM],
                                             const double nor[RBVMS_MAX_DIM],
                                             const double dk[RBVMS_MAX_DIM],
                                             double drv[RBVMS_MAX_DIM])
{
   const int dim = prm->dim;
   double un = 0.0, nd = 0.0;
   for (int i = 0; i < dim; i++) { un += u[i]*nor[i]; nd += nor[i]*dk[i]; }
   for (int i = 0; i < dim; i++) { drv[i] = 0.0; }
   if (un < 0.0) { return; }
   const double c = prm->dt*prm->rho;
   for (int i = 0; i < dim; i++) { drv[i] = c*(un*dk[i] + u[i]*nd); }
}

// ---------------------------------------------------------------------------
// Weak Dirichlet boundary integrator
// ---------------------------------------------------------------------------

/** Penalty parameters of the weak boundary condition. @a hn_norm is
    |J^{-T}... | = |InverseJacobian * n| of the adjacent element. */
CEED_QFUNCTION_HELPER void rbvms_weakbc_tau(const RBVMSParams *prm,
                                            double hn_norm,
                                            double &tau_b, double &tau_n)
{
   const double Cb = 8.0;
   tau_b = Cb*prm->mu*hn_norm;
   tau_n = 100.0;
}

/** Weak Dirichlet residual with the unit normal @a n, the prescribed
    velocity @a ug and the weight wdetJ applied outside. Outputs: @a rv, @a rg
    for the velocity test functions, @a qv for the pressure. */
CEED_QFUNCTION_HELPER void rbvms_weakbc_residual(const RBVMSParams *prm,
                                                 double hn_norm,
                                                 const double u[RBVMS_MAX_DIM],
                                                 const double gu[RBVMS_MAX_DIM][RBVMS_MAX_DIM],
                                                 double p,
                                                 const double ug[RBVMS_MAX_DIM],
                                                 const double n[RBVMS_MAX_DIM],
                                                 double rv[RBVMS_MAX_DIM],
                                                 double rg[RBVMS_MAX_DIM][RBVMS_MAX_DIM],
                                                 double &qv)
{
   const int dim = prm->dim;
   const double mu = prm->mu;
   double tau_b, tau_n;
   rbvms_weakbc_tau(prm, hn_norm, tau_b, tau_n);

   double ud[RBVMS_MAX_DIM], un = 0.0, uun = 0.0;
   for (int i = 0; i < dim; i++)
   {
      ud[i] = u[i] - ug[i];
      un += ud[i]*n[i];
      uun += u[i]*n[i];
   }
   for (int i = 0; i < dim; i++)
   {
      double sn = 0.0;
      for (int j = 0; j < dim; j++) { sn += 0.5*(gu[i][j] + gu[j][i])*n[j]; }
      // Consistency, pressure and penalties
      rv[i] = -2.0*mu*sn + p*n[i] + tau_b*ud[i] + tau_n*un*n[i];
      // Dual consistency
      for (int j = 0; j < dim; j++)
      {
         rg[i][j] = -mu*(n[i]*ud[j] + n[j]*ud[i]);
      }
      // Convection (inflow part)
      if (uun >= 0.0) { rv[i] += prm->rho*uun*ud[i]; }
   }
   qv = un;
}

/** Legacy tangent of the weak Dirichlet condition (as the original CPU code):
    the convective term is linearized as a Picard term and the transposed part
    of the dual-consistency term is replaced by mu (n.dk) I. */
CEED_QFUNCTION_HELPER void rbvms_weakbc_jvp(const RBVMSParams *prm,
                                            double hn_norm,
                                            const double u[RBVMS_MAX_DIM],
                                            const double n[RBVMS_MAX_DIM],
                                            const double dk[RBVMS_MAX_DIM],
                                            const double dgk[RBVMS_MAX_DIM][RBVMS_MAX_DIM],
                                            double dkp,
                                            double drv[RBVMS_MAX_DIM],
                                            double drg[RBVMS_MAX_DIM][RBVMS_MAX_DIM],
                                            double &dqv)
{
   const int dim = prm->dim;
   const double mu = prm->mu, dt = prm->dt;
   double tau_b, tau_n;
   rbvms_weakbc_tau(prm, hn_norm, tau_b, tau_n);
   double nd = 0.0, uun = 0.0;
   for (int i = 0; i < dim; i++) { nd += n[i]*dk[i]; uun += u[i]*n[i]; }
   for (int i = 0; i < dim; i++)
   {
      double a = 0.0;
      for (int j = 0; j < dim; j++) { a += n[j]*(dgk[i][j] + dgk[j][i]); }
      drv[i] = -mu*dt*a + tau_b*dt*dk[i] + tau_n*dt*n[i]*nd + dt*n[i]*dkp;
      if (uun >= 0.0) { drv[i] += prm->rho*dt*uun*dk[i]; }
      for (int j = 0; j < dim; j++) { drg[i][j] = -mu*dt*n[j]*dk[i]; }
      drg[i][i] -= mu*dt*nd;
   }
   dqv = dt*nd;
}

#endif // MFEM_QF_RBVMS_H
