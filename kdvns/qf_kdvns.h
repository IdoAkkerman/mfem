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

/** @file qf_kdvns.h
    Pointwise physics of the isothermal Navier-Stokes-Korteweg reproduction
    (Gomez, Hughes, Nogueira, Calo, CMAME 199 (2010) 1828-1840).

    This header is the only implementation of the NSK physics. It is used by
    the CPU integrator (integrator.cpp), by the monitor (free energy, pressure)
    and later by the libCEED QFunctions of the GPU job. It must stay plain C++
    that libCEED can JIT-compile for the GPU: no MFEM classes, no allocation,
    no virtual calls, no exceptions, fixed-size arrays and only <math.h>.

    Dimensionless model (34), Stokes hypothesis (33):
      rho_t + div(rho u) = 0,
      (rho u)_t + div(rho u x u + p I) - (1/Re) div tau - Ca^2 rho grad(lap rho) = 0,
      p = 8 theta rho/(27 (1 - rho)) - rho^2,
      tau = grad u + grad u^T - (2/3) div u I.
    Weak form (19), dimensionless, for all W = {q, w}:
        (q, rho_t) + (w, u rho_t) + (w, rho u_t)
      - (grad q, rho u) - (grad w, rho u x u) - (div w, p) + (1/Re)(grad w, tau)
      - Ca^2 [ (grad div w, rho grad rho) + (div w, |grad rho|^2)
               + (grad(grad rho . w), grad rho) ] = 0,
    with grad(grad rho . w) = Hess(rho) w + (grad w)^T grad rho.

    Conventions at one quadrature point (dimension D <= 3). The slots are laid
    out for D = 3; for D < 3 the unused slots are zero (inputs) and are set to
    zero (outputs).
    - inputs (KD_NIN = 26 slots): [0] rho, [1..3] grad rho, [4..9] Hess rho in
      the ordering of mfem::FiniteElement::CalcPhysHessian (2D: xx, xy, yy in
      slots 4..6; 3D: xx, xy, xz, yy, yz, zz), see kd_hidx(); [10..12] u,
      [13..21] grad u with d u_i/d x_j in slot 13 + 3i + j, [22] rho_t,
      [23..25] u_t.
    - outputs (KD_NOUT = 19 slots), the coefficients of the test functions:
      [0] of q, [1..3] of grad q, [4..6] of w_i, [7..15] of d w_i/d x_j in
      slot 7 + 3i + j, [16..18] of grad(div w). The residual of the test
      function q = N_a is
        wdetJ*( N_a r[0] + sum_j dN_a/dx_j r[1+j] ),
      and of w = N_a e_i
        wdetJ*( N_a r[4+i] + sum_j dN_a/dx_j r[7+3i+j]
                + sum_k d^2 N_a/dx_k dx_i r[16+k] ).
    - the tangent T[o][i] = d(output o)/d(input i), row major. For the Newton
      unknown of mfem::TimeDepNonlinearForm (the rate k, with the state
      x = x0 + dt k) the derivative in a direction with point data d (the same
      slots, the rate slots unused) is sum_i T[o][i] (dt d_i for the state
      slots, d_rho or d_u for the rate slots), see kdvns_jvp_rate().
    The tangent is computed by forward-mode dual numbers on the same residual
    function, so there is no second copy of the physics. */

#ifndef MFEM_QF_KDVNS_H
#define MFEM_QF_KDVNS_H

#ifndef CEED_RUNNING_JIT_PASS
#include <math.h>
#endif
#ifndef NAN
#define NAN (nan(""))   // the libCEED CUDA JIT (NVRTC) has no NAN
#endif

#ifndef CEED_QFUNCTION_HELPER
#define CEED_QFUNCTION_HELPER static inline
#endif

#define KD_MAX_DIM 3
#define KD_NH 6

/// Input slots.
#define KD_IN_R 0
#define KD_IN_GR 1
#define KD_IN_HR 4
#define KD_IN_U 10
#define KD_IN_GU 13
#define KD_IN_RT 22
#define KD_IN_UT 23
#define KD_NIN 26
/// Number of state slots (the slots before the rates).
#define KD_NSTATE 22

/// Output slots.
#define KD_OUT_Q 0
#define KD_OUT_GQ 1
#define KD_OUT_W 4
#define KD_OUT_GW 7
#define KD_OUT_DDW 16
#define KD_NOUT 19

/// Parameters (plain struct, also the libCEED context).
typedef struct
{
   double t;      ///< time (first two members are set by the library)
   double dt;     ///< time step (state = state0 + dt*rate)
   double Ca;     ///< capillarity number (35)
   double Re;     ///< Reynolds number (35)
   double theta;  ///< temperature theta/theta_c (0.85 in the paper)
   int dim;       ///< space dimension
   int pad;
} KDParams;

/// Symmetric Hessian index of (i,j), in the ordering of CalcPhysHessian.
CEED_QFUNCTION_HELPER int kd_hidx(int dim, int i, int j)
{
   if (dim == 2) { return i + j; }
   if (dim == 1) { return 0; }
   const int a = i < j ? i : j, b = i < j ? j : i;
   return (a == 0) ? b : a + b + 1;
}

/// Number of Hessian entries in dimension @a dim.
CEED_QFUNCTION_HELPER int kd_nh(int dim) { return dim*(dim + 1)/2; }

/// Minimal forward-mode dual number, used for the tangent.
typedef struct { double v, d; } kd_dual;

CEED_QFUNCTION_HELPER kd_dual kd_make(double v, double d)
{ kd_dual r; r.v = v; r.d = d; return r; }
CEED_QFUNCTION_HELPER kd_dual operator+(kd_dual a, kd_dual b)
{ return kd_make(a.v + b.v, a.d + b.d); }
CEED_QFUNCTION_HELPER kd_dual operator-(kd_dual a, kd_dual b)
{ return kd_make(a.v - b.v, a.d - b.d); }
CEED_QFUNCTION_HELPER kd_dual operator-(kd_dual a)
{ return kd_make(-a.v, -a.d); }
CEED_QFUNCTION_HELPER kd_dual operator*(kd_dual a, kd_dual b)
{ return kd_make(a.v*b.v, a.d*b.v + a.v*b.d); }
CEED_QFUNCTION_HELPER kd_dual operator/(kd_dual a, kd_dual b)
{ const double q = a.v/b.v; return kd_make(q, (a.d - q*b.d)/b.v); }
CEED_QFUNCTION_HELPER kd_dual operator+(kd_dual a, double b)
{ return kd_make(a.v + b, a.d); }
CEED_QFUNCTION_HELPER kd_dual operator+(double b, kd_dual a)
{ return kd_make(a.v + b, a.d); }
CEED_QFUNCTION_HELPER kd_dual operator-(kd_dual a, double b)
{ return kd_make(a.v - b, a.d); }
CEED_QFUNCTION_HELPER kd_dual operator-(double b, kd_dual a)
{ return kd_make(b - a.v, -a.d); }
CEED_QFUNCTION_HELPER kd_dual operator*(kd_dual a, double b)
{ return kd_make(a.v*b, a.d*b); }
CEED_QFUNCTION_HELPER kd_dual operator*(double b, kd_dual a)
{ return kd_make(a.v*b, a.d*b); }

/// Zero of the scalar type (double or kd_dual).
CEED_QFUNCTION_HELPER void kd_zero(double &a) { a = 0.0; }
CEED_QFUNCTION_HELPER void kd_zero(kd_dual &a) { a.v = 0.0; a.d = 0.0; }

/** Van der Waals pressure (34.3): p = 8 theta rho/(27 (1 - rho)) - rho^2.
    Scalar type T is double or kd_dual. */
template <typename T>
CEED_QFUNCTION_HELPER T kdvns_pressure_t(double theta, T rho)
{
   return (8.0*theta/27.0)*rho/(1.0 - rho) - rho*rho;
}

CEED_QFUNCTION_HELPER double kdvns_pressure(const KDParams *p, double rho)
{
   return kdvns_pressure_t<double>(p->theta, rho);
}

/** Bulk free energy W(rho) of (37): (8/27) theta rho log(rho/(1-rho)) - rho^2.
    Returns NaN for rho outside (0,1), where it is undefined. */
CEED_QFUNCTION_HELPER double kdvns_W(const KDParams *p, double rho)
{
   if (!(rho > 0.0 && rho < 1.0)) { return NAN; }
   return (8.0/27.0)*p->theta*rho*log(rho/(1.0 - rho)) - rho*rho;
}

/** Free energy density of (36): W(rho) + Ca^2/2 |grad rho|^2 + 1/2 rho |u|^2.
    @a gr is grad rho, @a u the velocity (D entries each). NaN outside (0,1). */
CEED_QFUNCTION_HELPER double kdvns_energy_density(const KDParams *p, double rho,
                                                  const double *gr,
                                                  const double *u)
{
   double g2 = 0.0, u2 = 0.0;
   for (int i = 0; i < p->dim; i++) { g2 += gr[i]*gr[i]; u2 += u[i]*u[i]; }
   return kdvns_W(p, rho) + 0.5*p->Ca*p->Ca*g2 + 0.5*rho*u2;
}

/** Residual coefficients of (19) at one point. @a in has KD_NIN slots,
    @a out gets KD_NOUT slots (see the file comment). Scalar type T is double
    or kd_dual. */
template <typename T>
CEED_QFUNCTION_HELPER void kdvns_residual_t(const KDParams *p, const T *in,
                                            T *out)
{
   const int dim = p->dim;
   const double Ca2 = p->Ca*p->Ca, iRe = 1.0/p->Re;
   const T rho = in[KD_IN_R], rt = in[KD_IN_RT];

   for (int o = 0; o < KD_NOUT; o++) { kd_zero(out[o]); }

   const T pr = kdvns_pressure_t<T>(p->theta, rho);
   T g2, dv;
   kd_zero(g2);
   kd_zero(dv);
   for (int i = 0; i < dim; i++)
   {
      g2 = g2 + in[KD_IN_GR + i]*in[KD_IN_GR + i];
      dv = dv + in[KD_IN_GU + 3*i + i];
   }

   // Continuity: (q, rho_t) - (grad q, rho u)
   out[KD_OUT_Q] = rt;
   for (int j = 0; j < dim; j++)
   {
      out[KD_OUT_GQ + j] = -(rho*in[KD_IN_U + j]);
   }

   for (int i = 0; i < dim; i++)
   {
      const T ui = in[KD_IN_U + i], gri = in[KD_IN_GR + i];
      // (w, u rho_t) + (w, rho u_t) - Ca^2 (w, Hess(rho) grad rho)
      T hg;
      kd_zero(hg);
      for (int j = 0; j < dim; j++)
      {
         hg = hg + in[KD_IN_HR + kd_hidx(dim, i, j)]*in[KD_IN_GR + j];
      }
      out[KD_OUT_W + i] = ui*rt + rho*in[KD_IN_UT + i] - Ca2*hg;

      // grad w terms: - rho u_i u_j - p delta_ij + (1/Re) tau_ij
      //               - Ca^2 (|grad rho|^2 delta_ij + d_i rho d_j rho)
      for (int j = 0; j < dim; j++)
      {
         const T tau = in[KD_IN_GU + 3*i + j] + in[KD_IN_GU + 3*j + i];
         T c = iRe*tau - rho*ui*in[KD_IN_U + j] - Ca2*(gri*in[KD_IN_GR + j]);
         if (i == j) { c = c - pr - (2.0/3.0)*iRe*dv - Ca2*g2; }
         out[KD_OUT_GW + 3*i + j] = c;
      }

      // grad(div w) . (rho grad rho), times -Ca^2
      out[KD_OUT_DDW + i] = -Ca2*(rho*gri);
   }
}

/// Residual coefficients of (19) at one point (double version).
CEED_QFUNCTION_HELPER void kdvns_residual(const KDParams *p, const double *in,
                                          double *out)
{
   kdvns_residual_t<double>(p, in, out);
}

/** Directional derivative of the residual coefficients in the direction
    @a din (KD_NIN slots, all inputs including the rates), by one forward-mode
    pass. */
CEED_QFUNCTION_HELPER void kdvns_jvp(const KDParams *p, const double *in,
                                     const double *din, double *dout)
{
   kd_dual x[KD_NIN], y[KD_NOUT];
   for (int i = 0; i < KD_NIN; i++) { x[i] = kd_make(in[i], din[i]); }
   kdvns_residual_t<kd_dual>(p, x, y);
   for (int o = 0; o < KD_NOUT; o++) { dout[o] = y[o].d; }
}

/** Derivative of the residual coefficients with respect to the rate in the
    direction @a d (KD_NIN slots; the state slots hold the point data of the
    direction, the rate slots are ignored): the state moves with dt*d and the
    rate with d. Used for the Jacobian action (GPU). */
CEED_QFUNCTION_HELPER void kdvns_jvp_rate(const KDParams *p, const double *in,
                                          const double *d, double *dout)
{
   double u[KD_NIN];
   for (int i = 0; i < KD_NSTATE; i++) { u[i] = p->dt*d[i]; }
   u[KD_IN_RT] = d[KD_IN_R];
   for (int i = 0; i < KD_MAX_DIM; i++) { u[KD_IN_UT + i] = d[KD_IN_U + i]; }
   kdvns_jvp(p, in, u, dout);
}

/** Pointwise tangent T[o][i] = d out[o] / d in[i] of kdvns_residual(), stored
    row-major in @a T (KD_NOUT x KD_NIN). One forward-mode pass per input. */
CEED_QFUNCTION_HELPER void kdvns_tangent(const KDParams *p, const double *in,
                                         double *T)
{
   kd_dual x[KD_NIN], y[KD_NOUT];
   for (int i = 0; i < KD_NIN; i++) { x[i] = kd_make(in[i], 0.0); }
   for (int i = 0; i < KD_NIN; i++)
   {
      x[i].d = 1.0;
      kdvns_residual_t<kd_dual>(p, x, y);
      for (int o = 0; o < KD_NOUT; o++) { T[o*KD_NIN + i] = y[o].d; }
      x[i].d = 0.0;
   }
}

#endif // MFEM_QF_KDVNS_H
