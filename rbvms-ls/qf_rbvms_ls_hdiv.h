// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

/** @file qf_rbvms_ls_hdiv.h
    Pointwise physics of rbvms-ls-hdiv, rbvms-ls-hdiv-split and
    rbvms-ls-hdiv-sharp: RBVMS for two-fluid incompressible flow with an H(div)
    velocity (no PSPG, Galerkin continuity), coupled to a convected level set
    with SUPG, and the weak (Nitsche) tangential velocity condition.

    This header is the only implementation of the physics of the integrators
    in integrator_hdiv.cpp (RBVMSIntegrator, WeakBCIntegrator,
    FluidProperties) and integrator_hdiv_sharp.cpp (their sharp versions). It
    is used by the CPU integrators and by the libCEED QFunctions
    (qf_rbvms_ls_hdiv_ceed.h), so it must stay plain C++ that libCEED can
    JIT-compile for the GPU: no MFEM classes, no allocation, no virtual calls,
    no exceptions, fixed-size arrays and only <math.h>. The smoothed Heaviside
    and Dirac functions and the dual numbers come from qf_rbvms_ls.h (the
    same functions as the Heaviside class of dist_solver).

    Conventions at one quadrature point, D the space dimension:
    - gu[i][j] = d u_i / d x_j (physical gradient); divu is the divergence of
      the velocity, given separately (the CPU uses CalcPhysDivShape, libCEED
      the trace of the gradient; both are the same up to round-off);
    - G = J^{-T} J^{-1} is the metric tensor of the element;
    - the state is x = x0 + dt*k and the rate is k, as in
      mfem::BlockTimeDepNonlinearForm. The Newton unknown is the rate k, so the
      tangents are derivatives with respect to k (the state moves with dt*k);
    - residual outputs are the coefficients of the test functions: for a
      velocity test function w (vector valued, H(div)) the residual is
      wdetJ*(w_i rv[i] + dw_i/dx_j rg[i][j] + div(w) rdiv); for a pressure
      test function q it is wdetJ*q*qv; for a level-set test function v it is
      wdetJ*(v lv + dv/dx_j lg[j]);
    - the strong momentum residual has no viscous term, so no second
      derivatives are used.

    The residual is split in two parts, selected with a bit mask, because the
    sharp-interface integrator integrates them with different rules:
    LSH_FLOW (momentum and continuity) and LSH_LS (level set).

    Two linearizations are provided:
    - lsh_jvp_legacy(): the approximate tangent of the original CPU code, the
      default (it keeps the Newton histories unchanged). Its approximations
      are listed there.
    - lsh_jvp_exact(): the exact directional derivative, from evaluating the
      residual with forward-mode dual numbers (no second copy of the physics).
*/

#ifndef RBVMS_LS_QF_RBVMS_LS_HDIV_H
#define RBVMS_LS_QF_RBVMS_LS_HDIV_H

#include "qf_rbvms_ls.h"

#define LSH_MAX_DIM 3
#define LSH_FLOW 1
#define LSH_LS 2

/// Physical and numerical parameters (plain struct, also the libCEED context).
typedef struct
{
   double dt;     ///< time step
   double rho0;   ///< density of fluid 0 (phi < 0)
   double rho1;   ///< density of fluid 1 (phi >= 0)
   double mu0;    ///< viscosity of fluid 0
   double mu1;    ///< viscosity of fluid 1
   double Cd;     ///< diffusive constant of tau_m
   double Ct;     ///< temporal constant of tau_m
   double kdc0;   ///< inconsistent discontinuity capturing
   double kdc1;   ///< consistent discontinuity capturing
   double Cb;     ///< weak BC: penalty constant
   double hv_eps; ///< Heaviside: half width of the interface in elements
   double hv_tiny;///< Heaviside: small number against division by zero
   int dim;       ///< space dimension
   int sharp;     ///< 1: properties from the sign of phi (no smoothing)
   int jac;       ///< 0: legacy tangent, 1: exact tangent
   int pad;
} LSHParams;

/// Parameters of the Heaviside functions of qf_rbvms_ls.h.
CEED_QFUNCTION_HELPER RBVMSLSParams lsh_hv_params(const LSHParams *prm)
{
   RBVMSLSParams hv;
   hv.hv_eps = prm->hv_eps;
   hv.hv_tiny = prm->hv_tiny;
   hv.dim = prm->dim;
   return hv;
}

/** Density and viscosity for the level set @a phi with gradient @a gphi:
    blended with the smoothed Heaviside, or by the sign of phi if prm->sharp
    (zero counts as positive). */
template <typename T>
CEED_QFUNCTION_HELPER void lsh_props(const LSHParams *prm,
                                     const double G[LSH_MAX_DIM][LSH_MAX_DIM],
                                     const T &phi, const T gphi[LSH_MAX_DIM],
                                     T &rho, T &mu)
{
   if (prm->sharp)
   {
      const bool pos = rls_val(phi) >= 0.0;
      rho = rls_zero(phi) + (pos ? prm->rho1 : prm->rho0);
      mu = rls_zero(phi) + (pos ? prm->mu1 : prm->mu0);
      return;
   }
   const RBVMSLSParams hv = lsh_hv_params(prm);
   const T H = rls_heaviside(&hv, prm->dim, phi, gphi, G);
   rho = prm->rho0 + (prm->rho1 - prm->rho0)*H;
   mu = prm->mu0 + (prm->mu1 - prm->mu0)*H;
}

/** Derivative of the density with respect to the level set value (smoothed
    Dirac; zero if prm->sharp). */
CEED_QFUNCTION_HELPER double lsh_rho_deriv(const LSHParams *prm,
                                           const double G[LSH_MAX_DIM][LSH_MAX_DIM],
                                           double phi,
                                           const double gphi[LSH_MAX_DIM])
{
   if (prm->sharp) { return 0.0; }
   const RBVMSLSParams hv = lsh_hv_params(prm);
   return (prm->rho1 - prm->rho0)*rls_dirac(&hv, prm->dim, phi, gphi, G);
}

// ---------------------------------------------------------------------------
// Interior integrator
// ---------------------------------------------------------------------------

/// State at one quadrature point of the interior integrator (scalar type T).
template <typename T>
struct LSHPointT
{
   T u[LSH_MAX_DIM];                  ///< velocity (state)
   T gu[LSH_MAX_DIM][LSH_MAX_DIM];    ///< velocity gradient
   T divu;                            ///< velocity divergence
   T k[LSH_MAX_DIM];                  ///< velocity rate
   T p;                               ///< pressure (state)
   T gp[LSH_MAX_DIM];                 ///< pressure gradient
   T phi;                             ///< level set (state)
   T gphi[LSH_MAX_DIM];               ///< level-set gradient
   T kphi;                            ///< level-set rate
};
typedef LSHPointT<double> LSHPoint;

/// Residual coefficients at one quadrature point (scalar type T).
template <typename T>
struct LSHResidualT
{
   T rv[LSH_MAX_DIM];                 ///< momentum, coefficient of w
   T rg[LSH_MAX_DIM][LSH_MAX_DIM];    ///< momentum, coefficient of grad w
   T rdiv;                            ///< momentum, coefficient of div w
   T qv;                              ///< continuity, coefficient of q
   T lv;                              ///< level set, coefficient of v
   T lg[LSH_MAX_DIM];                 ///< level set, coefficient of grad v
};
typedef LSHResidualT<double> LSHResidual;

/** Direction in the rate variables at one quadrature point: value, gradient
    and divergence of the velocity rate; value and gradient of the pressure and
    level-set rates. */
typedef struct
{
   double k[LSH_MAX_DIM];
   double gk[LSH_MAX_DIM][LSH_MAX_DIM];
   double divk;
   double kp;
   double gkp[LSH_MAX_DIM];
   double kphi;
   double gkphi[LSH_MAX_DIM];
} LSHDirection;

/// Set all outputs of @a r to zero.
template <typename T>
CEED_QFUNCTION_HELPER void lsh_zero_residual(int dim, const T &like,
                                             LSHResidualT<T> &r)
{
   for (int i = 0; i < dim; i++)
   {
      r.rv[i] = rls_zero(like);
      r.lg[i] = rls_zero(like);
      for (int j = 0; j < dim; j++) { r.rg[i][j] = rls_zero(like); }
   }
   r.rdiv = rls_zero(like);
   r.qv = rls_zero(like);
   r.lv = rls_zero(like);
}

/** Inverse of the level-set stabilisation parameter: the temporal and
    convective part Ct/dt^2 + u.G.u of the stabilisation parameters. */
template <typename T>
CEED_QFUNCTION_HELPER T lsh_inv_tau_ls(const LSHParams *prm,
                                       const double G[LSH_MAX_DIM][LSH_MAX_DIM],
                                       const T u[LSH_MAX_DIM])
{
   const int dim = prm->dim;
   T tau_u = rls_zero(u[0]);
   for (int j = 0; j < dim; j++)
   {
      for (int i = 0; i < dim; i++) { tau_u = tau_u + G[i][j]*u[i]*u[j]; }
   }
   return prm->Ct/(prm->dt*prm->dt) + tau_u;
}

/** Stabilisation parameters of the momentum equation, tau_m (with the
    diffusive part) and the grad-div parameter tau_c, for the density @a rho
    and the viscosity @a mu. */
template <typename T>
CEED_QFUNCTION_HELPER void lsh_tau(const LSHParams *prm,
                                   const double G[LSH_MAX_DIM][LSH_MAX_DIM],
                                   const T u[LSH_MAX_DIM], const T &rho,
                                   const T &mu, T &tau_m, T &tau_c)
{
   const int dim = prm->dim;
   T tau_m2 = rho*rho*lsh_inv_tau_ls(prm, G, u);
   const T tmp = prm->Cd*prm->Cd*mu*mu;
   double gg = 0.0, trG = 0.0;
   for (int j = 0; j < dim; j++)
   {
      for (int i = 0; i < dim; i++) { gg += G[i][j]*G[i][j]; }
      trG += G[j][j];
   }
   tau_m2 = tau_m2 + tmp*gg;
   tau_m = 1.0/rls_sqrt(tau_m2);
   tau_c = 1.0/(tau_m*trG);
}

/** Discontinuity capturing viscosity from the strong momentum residual
    @a res and the velocity gradient @a gu:
    kdc0 h^2 |grad u| + kdc1 h |res| / max(|grad u|, tiny), h = (tr(G)/D)^-1/2. */
template <typename T>
CEED_QFUNCTION_HELPER T lsh_kdc(const LSHParams *prm,
                                const double G[LSH_MAX_DIM][LSH_MAX_DIM],
                                const T res[LSH_MAX_DIM],
                                const T gu[LSH_MAX_DIM][LSH_MAX_DIM])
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

/** Momentum residual (rv, rg, rdiv) for the density @a rho and the viscosity
    @a mu:
    - rho (du/dt + u.grad u - f), tested with w;
    - the flux 2 (mu + kdc) sym(grad u) - rho u' u^T, tested with grad w,
      with the small-scale velocity u' = -tau_m (rho (du/dt + u.grad u - f)
      + grad p) (SUPG);
    - -(p - tau_c div u), tested with div w (pressure and grad-div).
    The sharp-interface Jacobian also calls this with the properties of one
    fluid. */
template <typename T>
CEED_QFUNCTION_HELPER void lsh_momentum(const LSHParams *prm,
                                        const double G[LSH_MAX_DIM][LSH_MAX_DIM],
                                        const double f[LSH_MAX_DIM],
                                        const LSHPointT<T> &s, const T &rho,
                                        const T &mu, LSHResidualT<T> &r)
{
   const int dim = prm->dim;

   // Acceleration, convection and force; strong residual (no viscous term)
   T acc[LSH_MAX_DIM], res_m[LSH_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      T c = rls_zero(s.u[0]);
      for (int j = 0; j < dim; j++) { c = c + s.gu[i][j]*s.u[j]; }
      acc[i] = c + s.k[i] - f[i];
      res_m[i] = rho*acc[i] + s.gp[i];
   }

   // Stabilisation parameters, small scales and discontinuity capturing
   T tau_m, tau_c;
   lsh_tau(prm, G, s.u, rho, mu, tau_m, tau_c);
   T up[LSH_MAX_DIM];
   for (int i = 0; i < dim; i++) { up[i] = -tau_m*res_m[i]; }
   const T pt = s.p - tau_c*s.divu;
   const T mue = mu + lsh_kdc(prm, G, res_m, s.gu);

   for (int i = 0; i < dim; i++)
   {
      r.rv[i] = rho*acc[i];
      for (int j = 0; j < dim; j++)
      {
         r.rg[i][j] = mue*(s.gu[i][j] + s.gu[j][i]) - rho*up[i]*s.u[j];
      }
   }
   r.rdiv = -pt;
}

/** Level-set residual (lv, lg): Galerkin and SUPG,
    res_ls = dphi/dt + u.grad phi, tested with v + tau_ls u.grad v. */
template <typename T>
CEED_QFUNCTION_HELPER void lsh_level_set(const LSHParams *prm,
                                         const double G[LSH_MAX_DIM][LSH_MAX_DIM],
                                         const LSHPointT<T> &s,
                                         LSHResidualT<T> &r)
{
   const int dim = prm->dim;
   const T tau_ls = 1.0/lsh_inv_tau_ls(prm, G, s.u);
   T res_ls = s.kphi;
   for (int i = 0; i < dim; i++) { res_ls = res_ls + s.u[i]*s.gphi[i]; }
   r.lv = res_ls;
   for (int j = 0; j < dim; j++) { r.lg[j] = res_ls*tau_ls*s.u[j]; }
}

/** Pointwise residual of the interior integrator (templated on the scalar
    type for the exact tangent), for the parts @a parts (LSH_FLOW and/or
    LSH_LS); the outputs of the other part are zero. @a f is the body force
    per unit mass. Continuity: Galerkin only (no PSPG), qv = -div u. */
template <typename T>
CEED_QFUNCTION_HELPER void lsh_residual_t(const LSHParams *prm,
                                          const double G[LSH_MAX_DIM][LSH_MAX_DIM],
                                          const double f[LSH_MAX_DIM],
                                          const LSHPointT<T> &s, int parts,
                                          LSHResidualT<T> &r)
{
   lsh_zero_residual(prm->dim, s.p, r);
   if (parts & LSH_FLOW)
   {
      T rho, mu;
      lsh_props(prm, G, s.phi, s.gphi, rho, mu);
      lsh_momentum(prm, G, f, s, rho, mu, r);
      r.qv = -s.divu;
   }
   if (parts & LSH_LS) { lsh_level_set(prm, G, s, r); }
}

/// Pointwise residual of the interior integrator (double).
CEED_QFUNCTION_HELPER void lsh_residual(const LSHParams *prm,
                                        const double G[LSH_MAX_DIM][LSH_MAX_DIM],
                                        const double f[LSH_MAX_DIM],
                                        const LSHPoint &s, int parts,
                                        LSHResidual &r)
{
   lsh_residual_t<double>(prm, G, f, s, parts, r);
}

/** Exact directional derivative of the interior residual with respect to
    the rate, in the direction @a d (forward-mode dual numbers). With
    prm->sharp the properties are piecewise constant, so their derivative is
    zero here; the interface term is added by the sharp integrator. */
CEED_QFUNCTION_HELPER void lsh_jvp_exact(const LSHParams *prm,
                                         const double G[LSH_MAX_DIM][LSH_MAX_DIM],
                                         const double f[LSH_MAX_DIM],
                                         const LSHPoint &s,
                                         const LSHDirection &d, int parts,
                                         LSHResidual &dr)
{
   const int dim = prm->dim;
   const double dt = prm->dt;
   LSHPointT<rls_dual> sd;
   LSHResidualT<rls_dual> rd;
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
   sd.divu = rls_make(s.divu, dt*d.divk);
   sd.p = rls_make(s.p, dt*d.kp);
   sd.phi = rls_make(s.phi, dt*d.kphi);
   sd.kphi = rls_make(s.kphi, d.kphi);
   lsh_residual_t<rls_dual>(prm, G, f, sd, parts, rd);
   for (int i = 0; i < dim; i++)
   {
      dr.rv[i] = rd.rv[i].d;
      dr.lg[i] = rd.lg[i].d;
      for (int j = 0; j < dim; j++) { dr.rg[i][j] = rd.rg[i][j].d; }
   }
   dr.rdiv = rd.rdiv.d;
   dr.qv = rd.qv.d;
   dr.lv = rd.lv.d;
}

/** Legacy (approximate) tangent of the original CPU implementation, applied
    to the direction @a d. Approximations, with respect to the exact tangent:
    - rho, mu, tau_m, tau_c, tau_ls and the discontinuity-capturing viscosity
      are frozen, except for the derivative of rho with respect to phi in the
      Galerkin momentum term rho (du/dt + u.grad u - f) (the dependence of the
      Heaviside on grad(phi) is dropped);
    - the convection u.grad u is linearized as a Picard term (u.grad du);
    - the SUPG flux -rho u' u^T is linearized in u' only, and the derivative
      of u' keeps the acceleration, the Picard convection and the pressure
      gradient;
    - the level-set SUPG test function u.grad v is frozen in u, except in the
      term tau_ls res_ls du.grad v. */
CEED_QFUNCTION_HELPER void lsh_jvp_legacy(const LSHParams *prm,
                                          const double G[LSH_MAX_DIM][LSH_MAX_DIM],
                                          const double f[LSH_MAX_DIM],
                                          const LSHPoint &s,
                                          const LSHDirection &d, int parts,
                                          LSHResidual &dr)
{
   const int dim = prm->dim;
   const double dt = prm->dt;
   lsh_zero_residual(dim, s.p, dr);

   if (parts & LSH_FLOW)
   {
      double rho, mu;
      lsh_props(prm, G, s.phi, s.gphi, rho, mu);
      const double drho = lsh_rho_deriv(prm, G, s.phi, s.gphi);

      double acc[LSH_MAX_DIM], res_m[LSH_MAX_DIM];
      for (int i = 0; i < dim; i++)
      {
         double c = 0.0;
         for (int j = 0; j < dim; j++) { c += s.gu[i][j]*s.u[j]; }
         acc[i] = c + s.k[i] - f[i];
         res_m[i] = rho*acc[i] + s.gp[i];
      }
      double tau_m, tau_c;
      lsh_tau(prm, G, s.u, rho, mu, tau_m, tau_c);
      const double mue = mu + lsh_kdc(prm, G, res_m, s.gu);

      for (int i = 0; i < dim; i++)
      {
         double ugk = 0.0;
         for (int j = 0; j < dim; j++) { ugk += d.gk[i][j]*s.u[j]; }
         // Acceleration, Picard convection and density variation
         dr.rv[i] = rho*d.k[i] + dt*rho*ugk + dt*drho*acc[i]*d.kphi;
         // SUPG (velocity and pressure) and viscous stress
         const double sup = tau_m*rho*(rho*(d.k[i] + dt*ugk) + dt*d.gkp[i]);
         for (int j = 0; j < dim; j++)
         {
            dr.rg[i][j] = sup*s.u[j] + dt*mue*(d.gk[i][j] + d.gk[j][i]);
         }
      }
      // Grad-div stabilisation and pressure; continuity
      dr.rdiv = dt*tau_c*d.divk - dt*d.kp;
      dr.qv = -dt*d.divk;
   }

   if (parts & LSH_LS)
   {
      const double tau_ls = 1.0/lsh_inv_tau_ls(prm, G, s.u);
      double res_ls = s.kphi, a = d.kphi;
      for (int i = 0; i < dim; i++)
      {
         res_ls += s.u[i]*s.gphi[i];
         a += dt*(s.u[i]*d.gkphi[i] + s.gphi[i]*d.k[i]);
      }
      dr.lv = a;
      for (int j = 0; j < dim; j++)
      {
         dr.lg[j] = tau_ls*(s.u[j]*a + dt*res_ls*d.k[j]);
      }
   }
}

/// Tangent of the interior integrator selected by prm->jac.
CEED_QFUNCTION_HELPER void lsh_jvp(const LSHParams *prm,
                                   const double G[LSH_MAX_DIM][LSH_MAX_DIM],
                                   const double f[LSH_MAX_DIM],
                                   const LSHPoint &s, const LSHDirection &d,
                                   int parts, LSHResidual &dr)
{
   if (prm->jac == 1) { lsh_jvp_exact(prm, G, f, s, d, parts, dr); }
   else { lsh_jvp_legacy(prm, G, f, s, d, parts, dr); }
}

// ---------------------------------------------------------------------------
// Weak (Nitsche) tangential velocity condition
// ---------------------------------------------------------------------------

/// State at one boundary quadrature point (scalar type T).
template <typename T>
struct LSHBdrPointT
{
   T u[LSH_MAX_DIM];                  ///< velocity (state)
   T gu[LSH_MAX_DIM][LSH_MAX_DIM];    ///< velocity gradient
   T phi;                             ///< level set (state)
   T gphi[LSH_MAX_DIM];               ///< level-set gradient
};
typedef LSHBdrPointT<double> LSHBdrPoint;

/// Prescribed data and geometry at one boundary quadrature point.
typedef struct
{
   double g[LSH_MAX_DIM];                ///< prescribed velocity
   double n[LSH_MAX_DIM];                ///< unit outward normal
   double G[LSH_MAX_DIM][LSH_MAX_DIM];   ///< metric of the adjacent element
} LSHBdrData;

/// Boundary residual: coefficients of w (rv) and of grad w (rg).
template <typename T>
struct LSHBdrResidualT
{
   T rv[LSH_MAX_DIM];
   T rg[LSH_MAX_DIM][LSH_MAX_DIM];
};
typedef LSHBdrResidualT<double> LSHBdrResidual;

/// Direction (rates) at a boundary point.
typedef struct
{
   double k[LSH_MAX_DIM];
   double gk[LSH_MAX_DIM][LSH_MAX_DIM];
   double kphi;
   double gkphi[LSH_MAX_DIM];
} LSHBdrDirection;

/** Weak BC residual for the viscosity @a mu (it is linear in mu): the
    consistency term -2 mu eps(u) n and the penalty Cb mu / h_n (u - g),
    tested with w, and the symmetric term -2 mu eps(w) n . (u - g), with
    h_n = (n.G.n)^-1/2 the element size normal to the face. */
template <typename T>
CEED_QFUNCTION_HELPER void lsh_weakbc_mu(const LSHParams *prm,
                                         const LSHBdrData &b,
                                         const LSHBdrPointT<T> &s, const T &mu,
                                         LSHBdrResidualT<T> &r)
{
   const int dim = prm->dim;
   double nGn = 0.0;
   for (int j = 0; j < dim; j++)
   {
      for (int i = 0; i < dim; i++) { nGn += b.G[i][j]*b.n[i]*b.n[j]; }
   }
   const T pen = prm->Cb*mu*sqrt(nGn);
   T ud[LSH_MAX_DIM];
   for (int i = 0; i < dim; i++) { ud[i] = s.u[i] - b.g[i]; }
   for (int i = 0; i < dim; i++)
   {
      T en = rls_zero(mu);
      for (int j = 0; j < dim; j++) { en = en + 0.5*(s.gu[i][j] + s.gu[j][i])*b.n[j]; }
      r.rv[i] = -2.0*mu*en + pen*ud[i];
      for (int j = 0; j < dim; j++)
      {
         r.rg[i][j] = -mu*(ud[i]*b.n[j] + ud[j]*b.n[i]);
      }
   }
}

/// Weak BC residual, with the viscosity from the level set.
template <typename T>
CEED_QFUNCTION_HELPER void lsh_weakbc_residual_t(const LSHParams *prm,
                                                 const LSHBdrData &b,
                                                 const LSHBdrPointT<T> &s,
                                                 LSHBdrResidualT<T> &r)
{
   T rho, mu;
   lsh_props(prm, b.G, s.phi, s.gphi, rho, mu);
   lsh_weakbc_mu(prm, b, s, mu, r);
}

/// Weak BC residual (double).
CEED_QFUNCTION_HELPER void lsh_weakbc_residual(const LSHParams *prm,
                                               const LSHBdrData &b,
                                               const LSHBdrPoint &s,
                                               LSHBdrResidual &r)
{
   lsh_weakbc_residual_t<double>(prm, b, s, r);
}

/// Exact tangent of the weak BC residual (dual numbers).
CEED_QFUNCTION_HELPER void lsh_weakbc_jvp_exact(const LSHParams *prm,
                                                const LSHBdrData &b,
                                                const LSHBdrPoint &s,
                                                const LSHBdrDirection &d,
                                                LSHBdrResidual &dr)
{
   const int dim = prm->dim;
   const double dt = prm->dt;
   LSHBdrPointT<rls_dual> sd;
   LSHBdrResidualT<rls_dual> rd;
   for (int i = 0; i < dim; i++)
   {
      sd.u[i] = rls_make(s.u[i], dt*d.k[i]);
      sd.gphi[i] = rls_make(s.gphi[i], dt*d.gkphi[i]);
      for (int j = 0; j < dim; j++)
      {
         sd.gu[i][j] = rls_make(s.gu[i][j], dt*d.gk[i][j]);
      }
   }
   sd.phi = rls_make(s.phi, dt*d.kphi);
   lsh_weakbc_residual_t<rls_dual>(prm, b, sd, rd);
   for (int i = 0; i < dim; i++)
   {
      dr.rv[i] = rd.rv[i].d;
      for (int j = 0; j < dim; j++) { dr.rg[i][j] = rd.rg[i][j].d; }
   }
}

/** Legacy tangent of the weak BC (as the original CPU code): exact in the
    velocity, with the viscosity frozen (no derivative with respect to the
    level set). */
CEED_QFUNCTION_HELPER void lsh_weakbc_jvp_legacy(const LSHParams *prm,
                                                 const LSHBdrData &b,
                                                 const LSHBdrPoint &s,
                                                 const LSHBdrDirection &d,
                                                 LSHBdrResidual &dr)
{
   const int dim = prm->dim;
   const double dt = prm->dt;
   double rho, mu;
   lsh_props(prm, b.G, s.phi, s.gphi, rho, mu);
   LSHBdrPoint sk;
   LSHBdrData b0 = b;
   for (int i = 0; i < dim; i++)
   {
      sk.u[i] = dt*d.k[i];
      b0.g[i] = 0.0;
      for (int j = 0; j < dim; j++) { sk.gu[i][j] = dt*d.gk[i][j]; }
   }
   // The residual is affine in (u, grad u): apply its linear part
   lsh_weakbc_mu(prm, b0, sk, mu, dr);
}

/// Tangent of the weak BC selected by prm->jac.
CEED_QFUNCTION_HELPER void lsh_weakbc_jvp(const LSHParams *prm,
                                          const LSHBdrData &b,
                                          const LSHBdrPoint &s,
                                          const LSHBdrDirection &d,
                                          LSHBdrResidual &dr)
{
   if (prm->jac == 1) { lsh_weakbc_jvp_exact(prm, b, s, d, dr); }
   else { lsh_weakbc_jvp_legacy(prm, b, s, d, dr); }
}

#endif // RBVMS_LS_QF_RBVMS_LS_HDIV_H
