// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

/** @file qf_rbvms_ls.h
    Pointwise physics of rbvms-ls: RBVMS for two-fluid incompressible flow
    coupled to a convected level set.

    This header is the only implementation of the physics of the rbvms-ls
    integrators (integrator.cpp: RBVMSIntegrator and WeakBCIntegrator) and of
    the smoothed Heaviside/Dirac functions (dist_solver.cpp: Heaviside). It is
    used by the CPU integrators and by the libCEED QFunctions
    (qf_rbvms_ls_ceed.h), so it must stay plain C++ that libCEED can
    JIT-compile for the GPU: no MFEM classes, no allocation, no virtual calls,
    no exceptions, fixed-size arrays and only <math.h>.

    Conventions at one quadrature point, D the space dimension:
    - gu[i][j] = d u_i / d x_j (physical gradient);
    - G = J^{-T} J^{-1} is the metric tensor of the element;
    - the state is x = x0 + dt*k and the rate is k, as in
      mfem::BlockTimeDepNonlinearForm. The Newton unknown is the rate k, so the
      tangents are derivatives with respect to k (the state moves with dt*k);
    - residual outputs are the coefficients of the test functions: for the
      velocity test function w_a = N_a e_i the residual is
      wdetJ*(N_a rv[i] + sum_j dN_a/dx_j rg[i][j]); for the pressure test
      function q_a = N_a it is wdetJ*(N_a qv + sum_j dN_a/dx_j qg[j]); for the
      level-set test function v_a = N_a it is wdetJ*(N_a lv + sum_j dN_a/dx_j
      lg[j]).
    - The strong momentum residual has no viscous term (as the original code,
      which had the Hessian switched off), so no second derivatives are used.

    Two linearizations are provided:
    - *_jvp_legacy(): the approximate tangent of the original CPU code. It is
      the default and keeps the Newton histories of rbvms-ls unchanged. Its
      approximations are listed at rbvmsls_jvp_legacy() and
      rbvmsls_weakbc_jvp_legacy(). Some of its level-set/velocity coupling
      terms were assembled with velocity and level-set shape functions
      exchanged; they are reproduced here in the form they take when velocity
      and level set use the same basis (which rbvms-ls requires).
    - *_jvp_exact(): the exact directional derivative, from evaluating the
      residual with forward-mode dual numbers (no second copy of the physics).
*/

#ifndef RBVMS_LS_QF_RBVMS_LS_H
#define RBVMS_LS_QF_RBVMS_LS_H

#ifndef CEED_RUNNING_JIT_PASS
#include <math.h>
#endif

#ifndef CEED_QFUNCTION_HELPER
#define CEED_QFUNCTION_HELPER static inline
#endif

#define RLS_MAX_DIM 3
#define RLS_PI 3.14159265358979323846

/// Physical and numerical parameters (plain struct, also the libCEED context).
typedef struct
{
   double t;      ///< time
   double dt;     ///< time step
   double rho0;   ///< density of fluid 0 (phi < 0)
   double rho1;   ///< density of fluid 1 (phi > 0)
   double mu0;    ///< viscosity of fluid 0
   double mu1;    ///< viscosity of fluid 1
   double Cd;     ///< diffusive constant of tau_m
   double Ct;     ///< temporal constant of tau_m
   double kdc0;   ///< inconsistent discontinuity capturing
   double kdc1;   ///< consistent discontinuity capturing
   double Cb;     ///< weak BC: tangential penalty constant
   double Cn;     ///< weak BC: normal penalty
   double hv_eps; ///< Heaviside: half width of the interface in elements
   double hv_tiny;///< Heaviside: small number against division by zero
   int dim;       ///< space dimension
   int jac;       ///< 0: legacy tangent, 1: exact tangent
} RBVMSLSParams;

// ---------------------------------------------------------------------------
// Scalar types: double and a minimal forward-mode dual number
// ---------------------------------------------------------------------------

typedef struct { double v, d; } rls_dual;

CEED_QFUNCTION_HELPER double rls_val(double a) { return a; }
CEED_QFUNCTION_HELPER double rls_val(rls_dual a) { return a.v; }
CEED_QFUNCTION_HELPER rls_dual rls_make(double v, double d)
{ rls_dual r; r.v = v; r.d = d; return r; }

CEED_QFUNCTION_HELPER rls_dual operator+(rls_dual a, rls_dual b)
{ return rls_make(a.v + b.v, a.d + b.d); }
CEED_QFUNCTION_HELPER rls_dual operator-(rls_dual a, rls_dual b)
{ return rls_make(a.v - b.v, a.d - b.d); }
CEED_QFUNCTION_HELPER rls_dual operator-(rls_dual a)
{ return rls_make(-a.v, -a.d); }
CEED_QFUNCTION_HELPER rls_dual operator*(rls_dual a, rls_dual b)
{ return rls_make(a.v*b.v, a.d*b.v + a.v*b.d); }
CEED_QFUNCTION_HELPER rls_dual operator/(rls_dual a, rls_dual b)
{ const double r = a.v/b.v; return rls_make(r, (a.d - r*b.d)/b.v); }
CEED_QFUNCTION_HELPER rls_dual operator+(rls_dual a, double b)
{ return rls_make(a.v + b, a.d); }
CEED_QFUNCTION_HELPER rls_dual operator+(double b, rls_dual a)
{ return rls_make(a.v + b, a.d); }
CEED_QFUNCTION_HELPER rls_dual operator-(rls_dual a, double b)
{ return rls_make(a.v - b, a.d); }
CEED_QFUNCTION_HELPER rls_dual operator-(double b, rls_dual a)
{ return rls_make(b - a.v, -a.d); }
CEED_QFUNCTION_HELPER rls_dual operator*(rls_dual a, double b)
{ return rls_make(a.v*b, a.d*b); }
CEED_QFUNCTION_HELPER rls_dual operator*(double b, rls_dual a)
{ return rls_make(a.v*b, a.d*b); }
CEED_QFUNCTION_HELPER rls_dual operator/(rls_dual a, double b)
{ return rls_make(a.v/b, a.d/b); }
CEED_QFUNCTION_HELPER rls_dual operator/(double a, rls_dual b)
{ const double r = a/b.v; return rls_make(r, -r*b.d/b.v); }

CEED_QFUNCTION_HELPER double rls_sqrt(double a) { return sqrt(a); }
CEED_QFUNCTION_HELPER rls_dual rls_sqrt(rls_dual a)
{
   const double r = sqrt(a.v);
   return rls_make(r, r > 0.0 ? 0.5*a.d/r : 0.0);
}
CEED_QFUNCTION_HELPER double rls_sin(double a) { return sin(a); }
CEED_QFUNCTION_HELPER rls_dual rls_sin(rls_dual a)
{ return rls_make(sin(a.v), cos(a.v)*a.d); }
/// max(a, b) with a constant @a b
CEED_QFUNCTION_HELPER double rls_fmax(double a, double b) { return fmax(a, b); }
CEED_QFUNCTION_HELPER rls_dual rls_fmax(rls_dual a, double b)
{ return (a.v >= b) ? a : rls_make(b, 0.0); }

/// Zero of the type of @a like.
template <typename T>
CEED_QFUNCTION_HELPER T rls_zero(const T &like) { return 0.0*like; }

// ---------------------------------------------------------------------------
// Smoothed interface functions (Heaviside class of dist_solver)
// ---------------------------------------------------------------------------

/// Element size in the direction of grad(phi): |g| / sqrt(g.G.g).
template <typename T>
CEED_QFUNCTION_HELPER T rls_hv_h(const RBVMSLSParams *prm, int dim,
                                 const T g[RLS_MAX_DIM],
                                 const double G[RLS_MAX_DIM][RLS_MAX_DIM])
{
   T gGg = rls_zero(g[0]), gg = rls_zero(g[0]);
   for (int j = 0; j < dim; j++)
   {
      for (int i = 0; i < dim; i++) { gGg = gGg + G[i][j]*g[i]*g[j]; }
      gg = gg + g[j]*g[j];
   }
   return rls_sqrt(gg)/rls_sqrt(rls_fmax(gGg, prm->hv_tiny));
}

/// Smooth step from 0 to 1 over the relative distance rphi in [-1, 1].
template <typename T>
CEED_QFUNCTION_HELPER T rls_hv_step(T rphi)
{
   if (rls_val(rphi) < -1.0) { return rls_zero(rphi); }
   if (rls_val(rphi) > 1.0) { return rls_zero(rphi) + 1.0; }
   return (1.0 + rls_sin(RLS_PI*rphi/2))/2;
}

/// Smooth Dirac function (derivative of the step with respect to phi).
CEED_QFUNCTION_HELPER double rls_hv_dirac(const RBVMSLSParams *prm,
                                          double rphi, double h)
{
   if (rphi < -1.0 || rphi > 1.0) { return 0.0; }
   return cos(RLS_PI*rphi/2)*RLS_PI/(4*prm->hv_eps*h);
}

/// Heaviside H(phi) with the element size along grad(phi).
template <typename T>
CEED_QFUNCTION_HELPER T rls_heaviside(const RBVMSLSParams *prm, int dim,
                                      const T &phi, const T g[RLS_MAX_DIM],
                                      const double G[RLS_MAX_DIM][RLS_MAX_DIM])
{
   const T h = rls_hv_h(prm, dim, g, G);
   return rls_hv_step(phi/(prm->hv_eps*h));
}

/// Dirac delta(phi) with the element size along grad(phi).
CEED_QFUNCTION_HELPER double rls_dirac(const RBVMSLSParams *prm, int dim,
                                       double phi, const double g[RLS_MAX_DIM],
                                       const double G[RLS_MAX_DIM][RLS_MAX_DIM])
{
   const double h = rls_hv_h(prm, dim, g, G);
   return rls_hv_dirac(prm, phi/(prm->hv_eps*h), h);
}

// ---------------------------------------------------------------------------
// Interior integrator
// ---------------------------------------------------------------------------

/// State at one quadrature point of the interior integrator (scalar type T).
template <typename T>
struct RBVMSLSPointT
{
   T u[RLS_MAX_DIM];                  ///< velocity (state)
   T gu[RLS_MAX_DIM][RLS_MAX_DIM];    ///< velocity gradient
   T k[RLS_MAX_DIM];                  ///< velocity rate
   T p;                               ///< pressure (state)
   T gp[RLS_MAX_DIM];                 ///< pressure gradient
   T phi;                             ///< level set (state)
   T gphi[RLS_MAX_DIM];               ///< level-set gradient
   T kphi;                            ///< level-set rate
};
typedef RBVMSLSPointT<double> RBVMSLSPoint;

/// Residual coefficients at one quadrature point (scalar type T).
template <typename T>
struct RBVMSLSResidualT
{
   T rv[RLS_MAX_DIM];                 ///< momentum, coefficient of N_a
   T rg[RLS_MAX_DIM][RLS_MAX_DIM];    ///< momentum, coefficient of dN_a
   T qv;                              ///< continuity, coefficient of N_a
   T qg[RLS_MAX_DIM];                 ///< continuity, coefficient of dN_a
   T lv;                              ///< level set, coefficient of N_a
   T lg[RLS_MAX_DIM];                 ///< level set, coefficient of dN_a
};
typedef RBVMSLSResidualT<double> RBVMSLSResidual;

/** Direction in the rate variables at one quadrature point: value and
    gradient of the velocity, pressure and level-set rates. */
typedef struct
{
   double k[RLS_MAX_DIM];
   double gk[RLS_MAX_DIM][RLS_MAX_DIM];
   double kp;
   double gkp[RLS_MAX_DIM];
   double kphi;
   double gkphi[RLS_MAX_DIM];
} RBVMSLSDirection;

/** Stabilisation parameters of RBVMS (tau_m, tau_c) and of the level-set
    SUPG (tau_ls), for density @a rho and viscosity @a mu. Also returns the
    squared CFL number. */
template <typename T>
CEED_QFUNCTION_HELPER void rbvmsls_tau(const RBVMSLSParams *prm,
                                       const double G[RLS_MAX_DIM][RLS_MAX_DIM],
                                       const T u[RLS_MAX_DIM],
                                       const T &rho, const T &mu,
                                       T &tau_m, T &tau_c, T &tau_ls,
                                       double &cfl2)
{
   const int dim = prm->dim;
   const double dt = prm->dt;

   // Temporal part
   const double tm0 = prm->Ct/(dt*dt);

   // Convective part
   T tls = rls_zero(u[0]);
   for (int j = 0; j < dim; j++)
   {
      for (int i = 0; i < dim; i++) { tls = tls + G[i][j]*u[i]*u[j]; }
   }
   cfl2 = rls_val(tls)/tm0;
   tls = tls + tm0;
   T tm = rho*rho*tls;

   // Diffusive part
   const T tmp = prm->Cd*prm->Cd*mu*mu;
   double gg = 0.0, trG = 0.0;
   for (int j = 0; j < dim; j++)
   {
      for (int i = 0; i < dim; i++) { gg += G[i][j]*G[i][j]; }
      trG += G[j][j];
   }
   tm = tm + tmp*gg;

   tau_m = 1.0/rls_sqrt(tm);        // momentum
   tau_c = 1.0/(tau_m*trG);         // continuity
   tau_ls = 1.0/tls;                // level set
}

/** Discontinuity capturing viscosity from the strong momentum residual
    @a res and the velocity gradient @a gu. */
template <typename T>
CEED_QFUNCTION_HELPER T rbvmsls_kdc(const RBVMSLSParams *prm,
                                    const double G[RLS_MAX_DIM][RLS_MAX_DIM],
                                    const T res[RLS_MAX_DIM],
                                    const T gu[RLS_MAX_DIM][RLS_MAX_DIM])
{
   const int dim = prm->dim;
   double trG = 0.0;
   for (int j = 0; j < dim; j++) { trG += G[j][j]; }
   const double h = 1.0/sqrt(trG/dim);
   T gn = rls_zero(res[0]), rn = rls_zero(res[0]);
   for (int i = 0; i < dim; i++)
   {
      rn = rn + res[i]*res[i];
      for (int j = 0; j < dim; j++) { gn = gn + gu[i][j]*gu[i][j]; }
   }
   gn = rls_sqrt(gn);
   rn = rls_sqrt(rn);
   return prm->kdc0*h*h*gn + prm->kdc1*h*rn/rls_fmax(gn, prm->hv_tiny);
}

/** Pointwise residual of the interior integrator (templated on the scalar
    type for the exact tangent). @a f is the body force per unit mass. */
template <typename T>
CEED_QFUNCTION_HELPER void rbvmsls_residual_t(const RBVMSLSParams *prm,
                                              const double G[RLS_MAX_DIM][RLS_MAX_DIM],
                                              const double f[RLS_MAX_DIM],
                                              const RBVMSLSPointT<T> &s,
                                              RBVMSLSResidualT<T> &r,
                                              double &cfl2)
{
   const int dim = prm->dim;

   // Two-fluid properties
   const T H = rls_heaviside(prm, dim, s.phi, s.gphi, G);
   const T rho = prm->rho0 + (prm->rho1 - prm->rho0)*H;
   T mu = prm->mu0 + (prm->mu1 - prm->mu0)*H;

   // Strong residuals; acc = u.grad(u) + du/dt - f
   T acc[RLS_MAX_DIM], res_m[RLS_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      T c = rls_zero(s.u[0]);
      for (int j = 0; j < dim; j++) { c = c + s.gu[i][j]*s.u[j]; }
      acc[i] = c + s.k[i] - f[i];
      res_m[i] = acc[i]*rho + s.gp[i];
   }
   T res_c = rls_zero(s.u[0]);
   for (int i = 0; i < dim; i++) { res_c = res_c + s.gu[i][i]; }

   // Stabilisation parameters
   T tau_m, tau_c, tau_ls;
   rbvmsls_tau(prm, G, s.u, rho, mu, tau_m, tau_c, tau_ls, cfl2);

   // Small scales and discontinuity capturing
   T up[RLS_MAX_DIM];
   for (int i = 0; i < dim; i++) { up[i] = -tau_m*res_m[i]; }
   const T pt = s.p - tau_c*res_c;
   mu = mu + rbvmsls_kdc(prm, G, res_m, s.gu);

   // Momentum: rho (u.grad u + du/dt - f) and the flux
   // -p I + 2 mu sym(grad u) - rho u' u^T
   for (int i = 0; i < dim; i++)
   {
      r.rv[i] = rho*acc[i];
      for (int j = 0; j < dim; j++)
      {
         r.rg[i][j] = mu*(s.gu[i][j] + s.gu[j][i]) - rho*up[i]*s.u[j];
      }
      r.rg[i][i] = r.rg[i][i] - pt;
   }

   // Continuity: Galerkin + PSPG
   r.qv = -res_c;
   for (int i = 0; i < dim; i++) { r.qg[i] = up[i]; }

   // Level set: Galerkin + SUPG
   T res_ls = s.kphi;
   for (int i = 0; i < dim; i++) { res_ls = res_ls + s.u[i]*s.gphi[i]; }
   r.lv = res_ls;
   for (int i = 0; i < dim; i++) { r.lg[i] = res_ls*tau_ls*s.u[i]; }
}

/// Pointwise residual of the interior integrator (double).
CEED_QFUNCTION_HELPER void rbvmsls_residual(const RBVMSLSParams *prm,
                                            const double G[RLS_MAX_DIM][RLS_MAX_DIM],
                                            const double f[RLS_MAX_DIM],
                                            const RBVMSLSPoint &s,
                                            RBVMSLSResidual &r,
                                            double &cfl2)
{
   rbvmsls_residual_t<double>(prm, G, f, s, r, cfl2);
}

/** Exact directional derivative of the interior residual with respect to
    the rate, in the direction @a d (forward-mode dual numbers). */
CEED_QFUNCTION_HELPER void rbvmsls_jvp_exact(const RBVMSLSParams *prm,
                                             const double G[RLS_MAX_DIM][RLS_MAX_DIM],
                                             const double f[RLS_MAX_DIM],
                                             const RBVMSLSPoint &s,
                                             const RBVMSLSDirection &d,
                                             RBVMSLSResidual &dr)
{
   const int dim = prm->dim;
   const double dt = prm->dt;
   RBVMSLSPointT<rls_dual> sd;
   RBVMSLSResidualT<rls_dual> rd;
   for (int i = 0; i < dim; i++)
   {
      sd.u[i] = rls_make(s.u[i], dt*d.k[i]);
      sd.k[i] = rls_make(s.k[i], d.k[i]);
      sd.gp[i] = rls_make(s.gp[i], dt*d.gkp[i]);
      sd.gphi[i] = rls_make(s.gphi[i], dt*d.gkphi[i]);
      for (int j = 0; j < dim; j++)
      {
         sd.gu[i][j] = rls_make(s.gu[i][j], dt*d.gk[i][j]);
      }
   }
   sd.p = rls_make(s.p, dt*d.kp);
   sd.phi = rls_make(s.phi, dt*d.kphi);
   sd.kphi = rls_make(s.kphi, d.kphi);
   double cfl2;
   rbvmsls_residual_t<rls_dual>(prm, G, f, sd, rd, cfl2);
   for (int i = 0; i < dim; i++)
   {
      dr.rv[i] = rd.rv[i].d;
      dr.qg[i] = rd.qg[i].d;
      dr.lg[i] = rd.lg[i].d;
      for (int j = 0; j < dim; j++) { dr.rg[i][j] = rd.rg[i][j].d; }
   }
   dr.qv = rd.qv.d;
   dr.lv = rd.lv.d;
}

/** Legacy (approximate) tangent of the original CPU implementation, applied
    to the direction @a d. Approximations, with respect to the exact tangent:
    - rho, mu, tau_m, tau_c, tau_ls and the discontinuity-capturing viscosity
      are frozen, except for the derivative of rho with respect to phi in the
      Galerkin momentum term (the dependence on grad(phi) is dropped);
    - the convective flux -rho u' u^T is linearized in u' only, and the
      derivative of u' keeps only the acceleration and u.grad(du) parts;
    - the transposed viscous term is replaced by mu div(du) I;
    - the pressure-gradient part of u' in the convective flux misses the
      factor rho;
    - the level-set SUPG derivatives with respect to the velocity are tested
      with the value of the level-set test function instead of u.grad(v) and
      grad(v) (shape functions exchanged in the original assembly):
      dt tau_ls grad(phi)_i u.grad(du_i) and dt tau_ls res_ls div(du). */
CEED_QFUNCTION_HELPER void rbvmsls_jvp_legacy(const RBVMSLSParams *prm,
                                              const double G[RLS_MAX_DIM][RLS_MAX_DIM],
                                              const double f[RLS_MAX_DIM],
                                              const RBVMSLSPoint &s,
                                              const RBVMSLSDirection &d,
                                              RBVMSLSResidual &dr)
{
   const int dim = prm->dim;
   const double dt = prm->dt;

   const double H = rls_heaviside(prm, dim, s.phi, s.gphi, G);
   const double rho = prm->rho0 + (prm->rho1 - prm->rho0)*H;
   double mu = prm->mu0 + (prm->mu1 - prm->mu0)*H;
   const double drho = (prm->rho1 - prm->rho0)*
                       rls_dirac(prm, dim, s.phi, s.gphi, G);

   double acc[RLS_MAX_DIM], res_m[RLS_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      double c = 0.0;
      for (int j = 0; j < dim; j++) { c += s.gu[i][j]*s.u[j]; }
      acc[i] = c + s.k[i] - f[i];
      res_m[i] = acc[i]*rho + s.gp[i];
   }
   double tau_m, tau_c, tau_ls, cfl2;
   rbvmsls_tau(prm, G, s.u, rho, mu, tau_m, tau_c, tau_ls, cfl2);
   mu += rbvmsls_kdc(prm, G, res_m, s.gu);

   double res_ls = s.kphi;
   for (int i = 0; i < dim; i++) { res_ls += s.u[i]*s.gphi[i]; }

   // Derivative of the small scales (acceleration and convection only)
   double dup[RLS_MAX_DIM];
   double divd = 0.0, ugphi = 0.0, gpk = 0.0, gpugk = 0.0;
   for (int r = 0; r < dim; r++)
   {
      double ugd = 0.0;
      for (int j = 0; j < dim; j++) { ugd += s.u[j]*d.gk[r][j]; }
      dup[r] = -tau_m*rho*(d.k[r] + dt*ugd);
      divd += d.gk[r][r];
      ugphi += s.u[r]*d.gkphi[r];
      gpk += s.gphi[r]*d.k[r];
      gpugk += s.gphi[r]*ugd;
   }

   for (int r = 0; r < dim; r++)
   {
      double ugd = 0.0;
      for (int j = 0; j < dim; j++) { ugd += s.u[j]*d.gk[r][j]; }
      dr.rv[r] = rho*d.k[r] + dt*rho*ugd + dt*drho*acc[r]*d.kphi;
      for (int k = 0; k < dim; k++)
      {
         dr.rg[r][k] = -rho*s.u[k]*dup[r] + mu*dt*d.gk[r][k]
                       + dt*tau_m*s.u[k]*d.gkp[r];
      }
      dr.rg[r][r] += dt*(mu + tau_c)*divd - dt*d.kp;
      dr.qg[r] = -dt*tau_m*d.gkp[r] + dup[r];
      dr.lg[r] = tau_ls*s.u[r]*(d.kphi + dt*ugphi);
   }
   dr.qv = -dt*divd;
   dr.lv = d.kphi + dt*ugphi + dt*gpk + dt*tau_ls*gpugk + dt*tau_ls*res_ls*divd;
}

/// Tangent of the interior integrator selected by prm->jac.
CEED_QFUNCTION_HELPER void rbvmsls_jvp(const RBVMSLSParams *prm,
                                       const double G[RLS_MAX_DIM][RLS_MAX_DIM],
                                       const double f[RLS_MAX_DIM],
                                       const RBVMSLSPoint &s,
                                       const RBVMSLSDirection &d,
                                       RBVMSLSResidual &dr)
{
   if (prm->jac == 1) { rbvmsls_jvp_exact(prm, G, f, s, d, dr); }
   else { rbvmsls_jvp_legacy(prm, G, f, s, d, dr); }
}

// ---------------------------------------------------------------------------
// Weak (normal) Dirichlet boundary integrator
// ---------------------------------------------------------------------------

/// State at one boundary quadrature point (scalar type T).
template <typename T>
struct RBVMSLSBdrPointT
{
   T u[RLS_MAX_DIM];                  ///< velocity (state)
   T gu[RLS_MAX_DIM][RLS_MAX_DIM];    ///< velocity gradient
   T p;                               ///< pressure (state)
   T phi;                             ///< level set (state)
   T gphi[RLS_MAX_DIM];               ///< level-set gradient
};
typedef RBVMSLSBdrPointT<double> RBVMSLSBdrPoint;

/// Prescribed data and geometry at one boundary quadrature point.
typedef struct
{
   double ug[RLS_MAX_DIM];            ///< prescribed velocity
   double phig;                       ///< prescribed (inflow) level set
   double n[RLS_MAX_DIM];             ///< unit outward normal
   double G[RLS_MAX_DIM][RLS_MAX_DIM];///< metric of the adjacent element
} RBVMSLSBdrData;

/// Boundary residual: momentum rv, rg; continuity qv; level set lv.
template <typename T>
struct RBVMSLSBdrResidualT
{
   T rv[RLS_MAX_DIM];
   T rg[RLS_MAX_DIM][RLS_MAX_DIM];
   T qv;
   T lv;
};
typedef RBVMSLSBdrResidualT<double> RBVMSLSBdrResidual;

/// Direction (rates) at a boundary point.
typedef struct
{
   double k[RLS_MAX_DIM];
   double gk[RLS_MAX_DIM][RLS_MAX_DIM];
   double kp;
   double kphi;
   double gkphi[RLS_MAX_DIM];
} RBVMSLSBdrDirection;

/// Penalty parameters of the weak boundary condition for viscosity @a mu.
template <typename T>
CEED_QFUNCTION_HELPER void rbvmsls_weakbc_tau(const RBVMSLSParams *prm,
                                              const RBVMSLSBdrData &b,
                                              const T &mu, T &tau_b,
                                              double &tau_n)
{
   const int dim = prm->dim;
   double nGn = 0.0;
   for (int j = 0; j < dim; j++)
   {
      for (int i = 0; i < dim; i++) { nGn += b.G[i][j]*b.n[i]*b.n[j]; }
   }
   tau_b = prm->Cb*mu*sqrt(nGn);
   tau_n = prm->Cn;
}

/** Weak Dirichlet residual (consistency, pressure, penalties, dual
    consistency, inflow convection of momentum and level set). The weight
    w*|J_face| is applied outside. */
template <typename T>
CEED_QFUNCTION_HELPER void rbvmsls_weakbc_residual_t(const RBVMSLSParams *prm,
                                                     const RBVMSLSBdrData &b,
                                                     const RBVMSLSBdrPointT<T> &s,
                                                     RBVMSLSBdrResidualT<T> &r)
{
   const int dim = prm->dim;
   const T H = rls_heaviside(prm, dim, s.phi, s.gphi, b.G);
   const T rho = prm->rho0 + (prm->rho1 - prm->rho0)*H;
   const T mu = prm->mu0 + (prm->mu1 - prm->mu0)*H;
   T tau_b;
   double tau_n;
   rbvmsls_weakbc_tau(prm, b, mu, tau_b, tau_n);

   T ud[RLS_MAX_DIM], un = rls_zero(s.p), uun = rls_zero(s.p);
   for (int i = 0; i < dim; i++)
   {
      ud[i] = s.u[i] - b.ug[i];
      un = un + ud[i]*b.n[i];
      uun = uun + s.u[i]*b.n[i];
   }
   const bool inflow = !(rls_val(uun) > 0.0);
   for (int i = 0; i < dim; i++)
   {
      T sn = rls_zero(s.p);
      for (int j = 0; j < dim; j++) { sn = sn + (s.gu[i][j] + s.gu[j][i])*b.n[j]; }
      // Consistency, pressure and penalties
      r.rv[i] = -mu*sn + s.p*b.n[i] + tau_b*ud[i] + tau_n*un*b.n[i];
      // Dual consistency
      for (int j = 0; j < dim; j++)
      {
         r.rg[i][j] = -mu*(b.n[i]*ud[j] + b.n[j]*ud[i]);
      }
      // Convection (inflow part)
      if (inflow) { r.rv[i] = r.rv[i] - rho*uun*ud[i]; }
   }
   r.qv = un;
   r.lv = inflow ? uun*(b.phig - s.phi) : rls_zero(s.p);
}

/// Weak Dirichlet residual (double).
CEED_QFUNCTION_HELPER void rbvmsls_weakbc_residual(const RBVMSLSParams *prm,
                                                   const RBVMSLSBdrData &b,
                                                   const RBVMSLSBdrPoint &s,
                                                   RBVMSLSBdrResidual &r)
{
   rbvmsls_weakbc_residual_t<double>(prm, b, s, r);
}

/// Exact tangent of the weak Dirichlet residual (dual numbers).
CEED_QFUNCTION_HELPER void rbvmsls_weakbc_jvp_exact(const RBVMSLSParams *prm,
                                                    const RBVMSLSBdrData &b,
                                                    const RBVMSLSBdrPoint &s,
                                                    const RBVMSLSBdrDirection &d,
                                                    RBVMSLSBdrResidual &dr)
{
   const int dim = prm->dim;
   const double dt = prm->dt;
   RBVMSLSBdrPointT<rls_dual> sd;
   RBVMSLSBdrResidualT<rls_dual> rd;
   for (int i = 0; i < dim; i++)
   {
      sd.u[i] = rls_make(s.u[i], dt*d.k[i]);
      sd.gphi[i] = rls_make(s.gphi[i], dt*d.gkphi[i]);
      for (int j = 0; j < dim; j++)
      {
         sd.gu[i][j] = rls_make(s.gu[i][j], dt*d.gk[i][j]);
      }
   }
   sd.p = rls_make(s.p, dt*d.kp);
   sd.phi = rls_make(s.phi, dt*d.kphi);
   rbvmsls_weakbc_residual_t<rls_dual>(prm, b, sd, rd);
   for (int i = 0; i < dim; i++)
   {
      dr.rv[i] = rd.rv[i].d;
      for (int j = 0; j < dim; j++) { dr.rg[i][j] = rd.rg[i][j].d; }
   }
   dr.qv = rd.qv.d;
   dr.lv = rd.lv.d;
}

/** Legacy tangent of the weak Dirichlet condition (as the original CPU code):
    rho, mu and tau_b are frozen; the convective terms are linearized as Picard
    terms (u.n frozen); the transposed part of the dual-consistency term is
    replaced by mu (n.dk) I. */
CEED_QFUNCTION_HELPER void rbvmsls_weakbc_jvp_legacy(const RBVMSLSParams *prm,
                                                     const RBVMSLSBdrData &b,
                                                     const RBVMSLSBdrPoint &s,
                                                     const RBVMSLSBdrDirection &d,
                                                     RBVMSLSBdrResidual &dr)
{
   const int dim = prm->dim;
   const double dt = prm->dt;
   const double H = rls_heaviside(prm, dim, s.phi, s.gphi, b.G);
   const double rho = prm->rho0 + (prm->rho1 - prm->rho0)*H;
   const double mu = prm->mu0 + (prm->mu1 - prm->mu0)*H;
   double tau_b, tau_n;
   rbvmsls_weakbc_tau(prm, b, mu, tau_b, tau_n);

   double nd = 0.0, uun = 0.0;
   for (int i = 0; i < dim; i++) { nd += b.n[i]*d.k[i]; uun += s.u[i]*b.n[i]; }
   const bool inflow = !(uun > 0.0);
   for (int i = 0; i < dim; i++)
   {
      double a = 0.0;
      for (int j = 0; j < dim; j++) { a += b.n[j]*(d.gk[i][j] + d.gk[j][i]); }
      dr.rv[i] = -mu*dt*a + tau_b*dt*d.k[i] + tau_n*dt*b.n[i]*nd
                 + dt*b.n[i]*d.kp;
      if (inflow) { dr.rv[i] -= rho*uun*dt*d.k[i]; }
      for (int j = 0; j < dim; j++) { dr.rg[i][j] = -mu*dt*b.n[j]*d.k[i]; }
      dr.rg[i][i] -= mu*dt*nd;
   }
   dr.qv = dt*nd;
   dr.lv = inflow ? -uun*dt*d.kphi : 0.0;
}

/// Tangent of the weak Dirichlet condition selected by prm->jac.
CEED_QFUNCTION_HELPER void rbvmsls_weakbc_jvp(const RBVMSLSParams *prm,
                                              const RBVMSLSBdrData &b,
                                              const RBVMSLSBdrPoint &s,
                                              const RBVMSLSBdrDirection &d,
                                              RBVMSLSBdrResidual &dr)
{
   if (prm->jac == 1) { rbvmsls_weakbc_jvp_exact(prm, b, s, d, dr); }
   else { rbvmsls_weakbc_jvp_legacy(prm, b, s, d, dr); }
}

#endif // RBVMS_LS_QF_RBVMS_LS_H
