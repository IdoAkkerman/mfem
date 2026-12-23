// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

/** @file qf_rbvms_hdiv.h
    Pointwise physics of rbvms-hdiv: RBVMS for incompressible flow with an
    H(div) velocity and a compatible pressure (no PSPG).

    This header is the only implementation of the physics. It is used by the
    CPU integrators (integrator.cpp) and by the libCEED QFunctions
    (qf_rbvms_hdiv_ceed.h), so it must stay plain C++ that libCEED can
    JIT-compile for the GPU: no MFEM classes, no allocation, no virtual calls,
    no exceptions, fixed-size arrays and only <math.h>.

    Conventions at one quadrature point, with D the space dimension and
    NH = D(D+1)/2:
    - gu[i][j] = d u_i / d x_j (physical gradient);
    - hu[i][h] is the symmetric physical Hessian of u_i in the ordering of
      mfem::FiniteElement::CalcPhysVHessian (2D: xx, xy, yy; 3D: xx, xy, xz,
      yy, yz, zz), see hdiv_hidx();
    - the state is x = x0 + dt*k and the rate is k, as in
      mfem::BlockTimeDepNonlinearForm. The Newton unknown is the rate k, so
      the tangent is the derivative with respect to k (the state moves with
      dt*k);
    - residual outputs are the coefficients of the test functions: for a
      vector velocity test function w with physical gradient grad w the
      residual is wdetJ*(w.rv + grad w : rg) (grad w : rg = sum_ij
      dw_i/dx_j rg[i][j]); for the pressure test function q it is
      wdetJ*q*qv. There is no PSPG, so q is tested with its value only.

    The tangent is exact: the residual is evaluated with forward-mode dual
    numbers (hdiv_jvp()). No second copy of the physics is involved. */

#ifndef RBVMS_QF_RBVMS_HDIV_H
#define RBVMS_QF_RBVMS_HDIV_H

#ifndef CEED_RUNNING_JIT_PASS
#include <math.h>
#endif

#ifndef CEED_QFUNCTION_HELPER
#define CEED_QFUNCTION_HELPER static inline
#endif

#define HDIV_MAX_DIM 3
#define HDIV_MAX_NH 6

/// Physical and numerical parameters (plain struct, part of the libCEED context).
typedef struct
{
   double dt;    ///< time step
   double rho;   ///< density
   double mu;    ///< dynamic viscosity
   double Cd;    ///< diffusive constant of tau_m (rbvms: 24)
   double Ct;    ///< temporal constant of tau_m (rbvms: 1)
   double Cb;    ///< penalty constant of the weak boundary condition (rbvms: 8)
   int dim;      ///< space dimension
   int hess;     ///< 1: viscous term (velocity Hessian) in the strong residual
   int form;     ///< 0: RBVMS of miniapps/fluids/rbvms, 1: SUPG form of rbvms-ls-hdiv
   int pad;
} HdivParams;

/// Symmetric Hessian index of (i,j), in the ordering of CalcPhysVHessian.
CEED_QFUNCTION_HELPER int hdiv_hidx(int dim, int i, int j)
{
   if (dim == 2) { return i + j; }
   const int a = i < j ? i : j, b = i < j ? j : i;
   return (a == 0) ? b : a + b + 1;
}

/// Minimal forward-mode dual number, used for the exact tangent.
typedef struct { double v, d; } hdiv_dual;

CEED_QFUNCTION_HELPER double hdiv_val(double a) { return a; }
CEED_QFUNCTION_HELPER double hdiv_val(hdiv_dual a) { return a.v; }
CEED_QFUNCTION_HELPER double hdiv_sqrt(double a) { return sqrt(a); }
CEED_QFUNCTION_HELPER hdiv_dual hdiv_sqrt(hdiv_dual a)
{
   hdiv_dual r; r.v = sqrt(a.v); r.d = 0.5*a.d/r.v; return r;
}
CEED_QFUNCTION_HELPER hdiv_dual operator+(hdiv_dual a, hdiv_dual b)
{ hdiv_dual r; r.v = a.v + b.v; r.d = a.d + b.d; return r; }
CEED_QFUNCTION_HELPER hdiv_dual operator-(hdiv_dual a, hdiv_dual b)
{ hdiv_dual r; r.v = a.v - b.v; r.d = a.d - b.d; return r; }
CEED_QFUNCTION_HELPER hdiv_dual operator-(hdiv_dual a)
{ hdiv_dual r; r.v = -a.v; r.d = -a.d; return r; }
CEED_QFUNCTION_HELPER hdiv_dual operator*(hdiv_dual a, hdiv_dual b)
{ hdiv_dual r; r.v = a.v*b.v; r.d = a.d*b.v + a.v*b.d; return r; }
CEED_QFUNCTION_HELPER hdiv_dual operator/(hdiv_dual a, hdiv_dual b)
{
   hdiv_dual r; r.v = a.v/b.v; r.d = (a.d - r.v*b.d)/b.v; return r;
}
CEED_QFUNCTION_HELPER hdiv_dual operator+(hdiv_dual a, double b)
{ hdiv_dual r; r.v = a.v + b; r.d = a.d; return r; }
CEED_QFUNCTION_HELPER hdiv_dual operator+(double b, hdiv_dual a)
{ hdiv_dual r; r.v = a.v + b; r.d = a.d; return r; }
CEED_QFUNCTION_HELPER hdiv_dual operator-(hdiv_dual a, double b)
{ hdiv_dual r; r.v = a.v - b; r.d = a.d; return r; }
CEED_QFUNCTION_HELPER hdiv_dual operator-(double b, hdiv_dual a)
{ hdiv_dual r; r.v = b - a.v; r.d = -a.d; return r; }
CEED_QFUNCTION_HELPER hdiv_dual operator*(hdiv_dual a, double b)
{ hdiv_dual r; r.v = a.v*b; r.d = a.d*b; return r; }
CEED_QFUNCTION_HELPER hdiv_dual operator*(double b, hdiv_dual a)
{ hdiv_dual r; r.v = a.v*b; r.d = a.d*b; return r; }
CEED_QFUNCTION_HELPER hdiv_dual operator/(double a, hdiv_dual b)
{
   hdiv_dual r; r.v = a/b.v; r.d = -r.v*b.d/b.v; return r;
}
CEED_QFUNCTION_HELPER hdiv_dual hdiv_make_dual(double v, double d)
{ hdiv_dual r; r.v = v; r.d = d; return r; }

// ---------------------------------------------------------------------------
// Interior integrator
// ---------------------------------------------------------------------------

/// State at one quadrature point (scalar type T).
template <typename T>
struct HdivPointT
{
   T u[HDIV_MAX_DIM];                  ///< velocity (state)
   T gu[HDIV_MAX_DIM][HDIV_MAX_DIM];   ///< velocity gradient
   T hu[HDIV_MAX_DIM][HDIV_MAX_NH];    ///< velocity Hessian
   T k[HDIV_MAX_DIM];                  ///< velocity rate
   T p;                                ///< pressure (state)
   T gp[HDIV_MAX_DIM];                 ///< pressure gradient
};
typedef HdivPointT<double> HdivPoint;

/// Residual coefficients at one quadrature point (scalar type T).
template <typename T>
struct HdivResidualT
{
   T rv[HDIV_MAX_DIM];                 ///< momentum, coefficient of w
   T rg[HDIV_MAX_DIM][HDIV_MAX_DIM];   ///< momentum, coefficient of grad w
   T qv;                               ///< continuity, coefficient of q
};
typedef HdivResidualT<double> HdivResidual;

/** Direction in the rate variables (velocity rate and pressure rate) at one
    quadrature point: its value, gradient and Hessian. */
typedef struct
{
   double k[HDIV_MAX_DIM];
   double gk[HDIV_MAX_DIM][HDIV_MAX_DIM];
   double hk[HDIV_MAX_DIM][HDIV_MAX_NH];
   double kp;
   double gkp[HDIV_MAX_DIM];
} HdivDirection;

/** Stabilisation parameters tau_m and tau_c. @a G is the metric tensor
    G = J^{-T} J^{-1}. Also returns the squared CFL number. */
template <typename T>
CEED_QFUNCTION_HELPER void hdiv_tau(const HdivParams *prm,
                                    const double G[HDIV_MAX_DIM][HDIV_MAX_DIM],
                                    const T u[HDIV_MAX_DIM],
                                    T &tau_m, T &tau_c, double &cfl2)
{
   const int dim = prm->dim;
   const double dt = prm->dt, rho = prm->rho, mu = prm->mu;

   // Temporal part
   const double tm0 = dt > 0.0 ? prm->Ct/(dt*dt) : 1e-10;

   // Convective part
   T tc = 0.0*u[0];
   for (int j = 0; j < dim; j++)
   {
      for (int i = 0; i < dim; i++)
      {
         tc = tc + G[i][j]*u[i]*u[j];
      }
   }
   cfl2 = hdiv_val(tc)/tm0;
   T tm = (tc + tm0)*(rho*rho);

   // Diffusive part
   const double tmp = prm->Cd*prm->Cd*mu*mu;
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

   // Momentum and continuity (grad-div) stabilisation parameters
   tau_m = 1.0/hdiv_sqrt(tm);
   tau_c = 1.0/(tau_m*trG);
}

/** Pointwise residual (templated on the scalar type for the exact tangent).
    @a f is the body force (per unit volume) at the point. */
template <typename T>
CEED_QFUNCTION_HELPER void hdiv_residual_t(const HdivParams *prm,
                                           const double G[HDIV_MAX_DIM][HDIV_MAX_DIM],
                                           const double f[HDIV_MAX_DIM],
                                           const HdivPointT<T> &s,
                                           HdivResidualT<T> &r,
                                           double &cfl2)
{
   const int dim = prm->dim;
   const double rho = prm->rho, mu = prm->mu;

   // Convective acceleration
   T c[HDIV_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      c[i] = 0.0*s.u[0];
      for (int j = 0; j < dim; j++) { c[i] = c[i] + s.gu[i][j]*s.u[j]; }
   }

   // Strong momentum residual
   T res_m[HDIV_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      res_m[i] = (c[i] + s.k[i])*rho + s.gp[i] - f[i];
   }
   if (prm->hess)
   {
      // -mu (lap u + grad div u), as in miniapps/fluids/rbvms
      for (int i = 0; i < dim; ++i)
      {
         for (int j = 0; j < dim; ++j)
         {
            res_m[j] = res_m[j] - mu*(s.hu[j][hdiv_hidx(dim,i,i)] +
                                      s.hu[i][hdiv_hidx(dim,j,i)]);
         }
      }
   }
   // Strong continuity residual
   T res_c = 0.0*s.u[0];
   for (int i = 0; i < dim; i++) { res_c = res_c + s.gu[i][i]; }

   // Stabilisation parameters
   T tau_m, tau_c;
   hdiv_tau(prm, G, s.u, tau_m, tau_c, cfl2);

   // Small scales
   T up[HDIV_MAX_DIM];
   for (int i = 0; i < dim; i++) { up[i] = -tau_m*res_m[i]; }
   const T pt = s.p - tau_c*res_c;

   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++)
      {
         r.rg[i][j] = mu*(s.gu[i][j] + s.gu[j][i]);
         if (prm->form == 0)
         {
            // RBVMS: -rho (u + u') (x) (u + u')
            r.rg[i][j] = r.rg[i][j] - rho*(s.u[i] + up[i])*(s.u[j] + up[j]);
         }
         else
         {
            // SUPG: -rho u' (x) u
            r.rg[i][j] = r.rg[i][j] - rho*up[i]*s.u[j];
         }
      }
      r.rg[i][i] = r.rg[i][i] - pt;
      r.rv[i] = rho*s.k[i] - f[i];
      if (prm->form != 0) { r.rv[i] = r.rv[i] + rho*c[i]; }
   }

   // Continuity: Galerkin only
   r.qv = -res_c;
}

/// Pointwise residual (double).
CEED_QFUNCTION_HELPER void hdiv_residual(const HdivParams *prm,
                                         const double G[HDIV_MAX_DIM][HDIV_MAX_DIM],
                                         const double f[HDIV_MAX_DIM],
                                         const HdivPoint &s,
                                         HdivResidual &r,
                                         double &cfl2)
{
   hdiv_residual_t<double>(prm, G, f, s, r, cfl2);
}

/** Exact directional derivative of the residual with respect to the rate, in
    the direction @a d (forward-mode dual numbers). */
CEED_QFUNCTION_HELPER void hdiv_jvp(const HdivParams *prm,
                                    const double G[HDIV_MAX_DIM][HDIV_MAX_DIM],
                                    const double f[HDIV_MAX_DIM],
                                    const HdivPoint &s,
                                    const HdivDirection &d,
                                    HdivResidual &dr)
{
   const int dim = prm->dim, nh = (dim*(dim+1))/2;
   const double dt = prm->dt;
   HdivPointT<hdiv_dual> sd;
   HdivResidualT<hdiv_dual> rd;
   for (int i = 0; i < dim; i++)
   {
      sd.u[i] = hdiv_make_dual(s.u[i], dt*d.k[i]);
      sd.k[i] = hdiv_make_dual(s.k[i], d.k[i]);
      sd.gp[i] = hdiv_make_dual(s.gp[i], dt*d.gkp[i]);
      for (int j = 0; j < dim; j++)
      {
         sd.gu[i][j] = hdiv_make_dual(s.gu[i][j], dt*d.gk[i][j]);
      }
      for (int h = 0; h < nh; h++)
      {
         sd.hu[i][h] = hdiv_make_dual(s.hu[i][h], dt*d.hk[i][h]);
      }
   }
   sd.p = hdiv_make_dual(s.p, dt*d.kp);
   double cfl2;
   hdiv_residual_t<hdiv_dual>(prm, G, f, sd, rd, cfl2);
   for (int i = 0; i < dim; i++)
   {
      dr.rv[i] = rd.rv[i].d;
      for (int j = 0; j < dim; j++) { dr.rg[i][j] = rd.rg[i][j].d; }
   }
   dr.qv = rd.qv.d;
}

// ---------------------------------------------------------------------------
// Weak (Nitsche) boundary condition for the tangential velocity
// ---------------------------------------------------------------------------

/** Weak boundary residual of miniapps/fluids/rbvms for an H(div) velocity:
    the normal velocity is strong, so the test functions have no normal
    component on the boundary and the pressure, the normal penalty and the
    pressure test terms of rbvms vanish; they are left out. @a n is the unit
    normal, @a hn_norm = |J^{-1} n| of the adjacent element and @a ug the
    prescribed velocity. Outputs: @a rv and @a rg, the coefficients of w and
    grad w (the weight w da is applied outside). */
template <typename T>
CEED_QFUNCTION_HELPER void hdiv_weakbc_residual_t(const HdivParams *prm,
                                                  double hn_norm,
                                                  const T u[HDIV_MAX_DIM],
                                                  const T gu[HDIV_MAX_DIM][HDIV_MAX_DIM],
                                                  const double ug[HDIV_MAX_DIM],
                                                  const double n[HDIV_MAX_DIM],
                                                  T rv[HDIV_MAX_DIM],
                                                  T rg[HDIV_MAX_DIM][HDIV_MAX_DIM])
{
   const int dim = prm->dim;
   const double mu = prm->mu;
   const double tau_b = prm->Cb*mu*hn_norm;

   T ud[HDIV_MAX_DIM];
   T uun = 0.0*u[0];
   for (int i = 0; i < dim; i++)
   {
      ud[i] = u[i] - ug[i];
      uun = uun + u[i]*n[i];
   }
   for (int i = 0; i < dim; i++)
   {
      T sn = 0.0*u[0];
      for (int j = 0; j < dim; j++) { sn = sn + 0.5*(gu[i][j] + gu[j][i])*n[j]; }
      // Consistency and penalty
      rv[i] = -2.0*mu*sn + tau_b*ud[i];
      // Dual consistency
      for (int j = 0; j < dim; j++)
      {
         rg[i][j] = -mu*(n[i]*ud[j] + n[j]*ud[i]);
      }
      // Convection. Form 0 (conservative, -rho u (x) u in rg): the boundary
      // flux rho (u.n) u~ with the upwind value u~ = u on outflow and the
      // prescribed u_g on inflow, so that the form is consistent also where
      // u.n != 0. Form 1 (advective): rho (u.n)(u - u_g) on outflow, as in
      // miniapps/fluids/rbvms.
      if (prm->form == 0)
      {
         rv[i] = rv[i] + prm->rho*uun*((hdiv_val(uun) >= 0.0) ? u[i] :
                                       ug[i] + 0.0*u[0]);
      }
      else if (hdiv_val(uun) >= 0.0) { rv[i] = rv[i] + prm->rho*uun*ud[i]; }
   }
}

/// Weak boundary residual (double).
CEED_QFUNCTION_HELPER void hdiv_weakbc_residual(const HdivParams *prm,
                                                double hn_norm,
                                                const double u[HDIV_MAX_DIM],
                                                const double gu[HDIV_MAX_DIM][HDIV_MAX_DIM],
                                                const double ug[HDIV_MAX_DIM],
                                                const double n[HDIV_MAX_DIM],
                                                double rv[HDIV_MAX_DIM],
                                                double rg[HDIV_MAX_DIM][HDIV_MAX_DIM])
{
   hdiv_weakbc_residual_t<double>(prm, hn_norm, u, gu, ug, n, rv, rg);
}

/** Exact tangent of the weak boundary residual in the rate direction
    (@a dk, @a dgk), apart from the switch of the convection term at u.n = 0. */
CEED_QFUNCTION_HELPER void hdiv_weakbc_jvp(const HdivParams *prm,
                                           double hn_norm,
                                           const double u[HDIV_MAX_DIM],
                                           const double gu[HDIV_MAX_DIM][HDIV_MAX_DIM],
                                           const double ug[HDIV_MAX_DIM],
                                           const double n[HDIV_MAX_DIM],
                                           const double dk[HDIV_MAX_DIM],
                                           const double dgk[HDIV_MAX_DIM][HDIV_MAX_DIM],
                                           double drv[HDIV_MAX_DIM],
                                           double drg[HDIV_MAX_DIM][HDIV_MAX_DIM])
{
   const int dim = prm->dim;
   const double dt = prm->dt;
   hdiv_dual ud[HDIV_MAX_DIM], gud[HDIV_MAX_DIM][HDIV_MAX_DIM];
   hdiv_dual rv[HDIV_MAX_DIM], rg[HDIV_MAX_DIM][HDIV_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      ud[i] = hdiv_make_dual(u[i], dt*dk[i]);
      for (int j = 0; j < dim; j++)
      {
         gud[i][j] = hdiv_make_dual(gu[i][j], dt*dgk[i][j]);
      }
   }
   hdiv_weakbc_residual_t<hdiv_dual>(prm, hn_norm, ud, gud, ug, n, rv, rg);
   for (int i = 0; i < dim; i++)
   {
      drv[i] = rv[i].d;
      for (int j = 0; j < dim; j++) { drg[i][j] = rg[i][j].d; }
   }
}

#endif // RBVMS_QF_RBVMS_HDIV_H
