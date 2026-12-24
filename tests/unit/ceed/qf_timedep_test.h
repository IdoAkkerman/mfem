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

/** @file qf_timedep_test.h
    Pointwise physics and QFunctions of the time-dependent test integrator of
    test_ceed_timedep.cpp. Two fields: a vector field u (dim components) and a
    scalar field p. The residual uses values, gradients and Hessians of the
    state, values of the rates, the gradient of the rate of p, and two
    pointwise coefficients. The tangent is exact (forward-mode dual numbers).
    The same functions are used by the CPU integrator and the QFunctions. */

#ifndef MFEM_QF_TIMEDEP_TEST_H
#define MFEM_QF_TIMEDEP_TEST_H

#include <ceed/types.h>
#include "../../../fem/ceed/interface/timedep_qf.h"

/// Context: library header followed by the parameters.
typedef struct
{
   CeedTDHeader hdr;
   double a, b, c;
   int hess;     ///< 1: use the Hessians
   int pad;
} TDTestContext;

typedef struct { double v, d; } tdt_dual;

CEED_QFUNCTION_HELPER tdt_dual operator+(tdt_dual a, tdt_dual b)
{ tdt_dual r; r.v = a.v + b.v; r.d = a.d + b.d; return r; }
CEED_QFUNCTION_HELPER tdt_dual operator*(tdt_dual a, tdt_dual b)
{ tdt_dual r; r.v = a.v*b.v; r.d = a.d*b.v + a.v*b.d; return r; }
CEED_QFUNCTION_HELPER tdt_dual operator*(double a, tdt_dual b)
{ tdt_dual r; r.v = a*b.v; r.d = a*b.d; return r; }
CEED_QFUNCTION_HELPER tdt_dual operator+(double a, tdt_dual b)
{ tdt_dual r; r.v = a + b.v; r.d = b.d; return r; }

/// Field quantities at a point (scalar type T): u, grad u, hess u, rate.
template <typename T>
struct TDTestPoint
{
   T u[3], gu[3][3], hu[3][6], ku[3];
   T p, gp[3], hp[6], kp, gkp[3];
};

/// Residual coefficients at a point.
template <typename T>
struct TDTestResidual
{
   T rvu[3], rgu[3][3], rvp, rgp[3];
};

/// Pointwise residual; q0, q1 are the pointwise coefficients.
template <typename T>
CEED_QFUNCTION_HELPER void tdtest_residual(const TDTestContext *ctx, int dim,
                                           double q0, double q1,
                                           const TDTestPoint<T> &s,
                                           TDTestResidual<T> &r)
{
   const double a = ctx->a, b = ctx->b, c = ctx->c;
   T uu = 0.0*s.p, div = 0.0*s.p, ugp = 0.0*s.p, lap_u = 0.0*s.p;
   for (int i = 0; i < dim; i++)
   {
      uu = uu + s.u[i]*s.u[i];
      div = div + s.gu[i][i];
      ugp = ugp + s.u[i]*s.gp[i];
   }
   for (int i = 0; i < dim; i++)
   {
      T lap = 0.0*s.p;
      if (ctx->hess)
      {
         for (int d = 0; d < dim; d++)
         {
            int h = (dim == 2) ? 2*d : (d == 0 ? 0 : (d == 1 ? 3 : 5));
            lap = lap + s.hu[i][h];
         }
      }
      lap_u = lap_u + lap;
      r.rvu[i] = s.ku[i] + s.u[i]*uu + s.p*s.u[i] + c*lap + q0*s.u[i];
      for (int j = 0; j < dim; j++)
      {
         r.rgu[i][j] = a*(1.0 + s.u[i]*s.u[i])*s.gu[i][j] + 0.1*(s.ku[i]*s.u[j]);
      }
      r.rgu[i][i] = r.rgu[i][i] + s.p;
   }
   T hxy = ctx->hess ? s.hp[1] : 0.0*s.p;
   r.rvp = q1*s.kp + ugp + s.p*s.p + 0.3*div + c*hxy + 0.2*lap_u;
   for (int j = 0; j < dim; j++)
   {
      r.rgp[j] = (1.0 + s.p*s.p)*s.gp[j] + 0.05*s.gkp[j] + b*(s.u[j]*s.p);
   }
}

/// Exact directional derivative w.r.t. the rates in direction d.
CEED_QFUNCTION_HELPER void tdtest_jvp(const TDTestContext *ctx, int dim,
                                      double q0, double q1,
                                      const TDTestPoint<double> &s,
                                      const TDTestPoint<double> &d,
                                      TDTestResidual<double> &dr)
{
   const double dt = ctx->hdr.dt;
   const int nh = (dim*(dim+1))/2;
   TDTestPoint<tdt_dual> sd;
   TDTestResidual<tdt_dual> rd;
   for (int i = 0; i < dim; i++)
   {
      sd.u[i].v = s.u[i]; sd.u[i].d = dt*d.ku[i];
      sd.ku[i].v = s.ku[i]; sd.ku[i].d = d.ku[i];
      sd.gp[i].v = s.gp[i]; sd.gp[i].d = dt*d.gkp[i];
      sd.gkp[i].v = s.gkp[i]; sd.gkp[i].d = d.gkp[i];
      for (int j = 0; j < dim; j++)
      {
         sd.gu[i][j].v = s.gu[i][j]; sd.gu[i][j].d = dt*d.gu[i][j];
      }
      for (int h = 0; h < nh; h++)
      {
         sd.hu[i][h].v = s.hu[i][h]; sd.hu[i][h].d = dt*d.hu[i][h];
      }
   }
   for (int h = 0; h < nh; h++)
   {
      sd.hp[h].v = s.hp[h]; sd.hp[h].d = dt*d.hp[h];
   }
   sd.p.v = s.p; sd.p.d = dt*d.kp;
   sd.kp.v = s.kp; sd.kp.d = d.kp;
   tdtest_residual<tdt_dual>(ctx, dim, q0, q1, sd, rd);
   for (int i = 0; i < dim; i++)
   {
      dr.rvu[i] = rd.rvu[i].d;
      dr.rgp[i] = rd.rgp[i].d;
      for (int j = 0; j < dim; j++) { dr.rgu[i][j] = rd.rgu[i][j].d; }
   }
   dr.rvp = rd.rvp.d;
}

// ---------------------------------------------------------------------------
// QFunctions. Inputs (see timedep_qf.h): geo, qc (2 values), the stacked
// field of u and the stacked field of p (value, grad, and the Hessian parts
// if ctx->hess). Outputs: test value and gradient of u and of p.
// ---------------------------------------------------------------------------

/// Read the state (and the direction if @a jac) at point q.
CEED_QFUNCTION_HELPER void tdtest_read(const TDTestContext *ctx, int Q, int q,
                                       const CeedScalar *const *in, int jac,
                                       CeedTDGeo *G, double qc[2],
                                       TDTestPoint<double> &s,
                                       TDTestPoint<double> &d,
                                       CeedTDField *fu, CeedTDField *fp,
                                       int *ratu, int *ratp)
{
   const int dim = ctx->hdr.dim, hess = ctx->hess;
   const int nh = (dim*(dim+1))/2;
   CeedTDCursor c; c.in = in; c.i = 0;
   const CeedScalar *geo = in[c.i++];
   const CeedScalar *qcp = in[c.i++];
   ceedtd_geo(dim, ctx->hdr.hess_geo, geo, Q, q, G);
   qc[0] = qcp[q]; qc[1] = qcp[Q + q];
   *ratu = ctx->hdr.rational & 1;
   *ratp = (ctx->hdr.rational >> 1) & 1;
   ceedtd_take_field(&c, ceedtd_ncomp(dim, jac, *ratu), hess, fu);
   ceedtd_take_field(&c, ceedtd_ncomp(1, jac, *ratp), hess, fp);
   CeedTDValues v;
   ceedtd_eval(dim, fu, CEEDTD_X(dim), dim, *ratu, Q, q, G, &v);
   for (int i = 0; i < dim; i++)
   {
      s.u[i] = v.v[i];
      for (int j = 0; j < dim; j++) { s.gu[i][j] = v.g[i][j]; }
      for (int h = 0; h < nh; h++) { s.hu[i][h] = v.h[i][h]; }
   }
   ceedtd_eval(dim, fu, CEEDTD_K(dim), dim, *ratu, Q, q, G, &v);
   for (int i = 0; i < dim; i++) { s.ku[i] = v.v[i]; }
   ceedtd_eval(dim, fp, CEEDTD_X(1), 1, *ratp, Q, q, G, &v);
   s.p = v.v[0];
   for (int j = 0; j < dim; j++) { s.gp[j] = v.g[0][j]; }
   for (int h = 0; h < nh; h++) { s.hp[h] = v.h[0][h]; }
   ceedtd_eval(dim, fp, CEEDTD_K(1), 1, *ratp, Q, q, G, &v);
   s.kp = v.v[0];
   for (int j = 0; j < dim; j++) { s.gkp[j] = v.g[0][j]; }
   if (!jac) { return; }
   ceedtd_eval(dim, fu, CEEDTD_D(dim), dim, *ratu, Q, q, G, &v);
   for (int i = 0; i < dim; i++)
   {
      d.ku[i] = v.v[i];
      for (int j = 0; j < dim; j++) { d.gu[i][j] = v.g[i][j]; }
      for (int h = 0; h < nh; h++) { d.hu[i][h] = v.h[i][h]; }
   }
   ceedtd_eval(dim, fp, CEEDTD_D(1), 1, *ratp, Q, q, G, &v);
   d.kp = v.v[0];
   for (int j = 0; j < dim; j++) { d.gkp[j] = v.g[0][j]; }
   for (int h = 0; h < nh; h++) { d.hp[h] = v.h[0][h]; }
}

CEED_QFUNCTION_HELPER void tdtest_write(int dim, int Q, int q,
                                        CeedScalar *const *out,
                                        const CeedTDGeo *G,
                                        const CeedTDField *fu,
                                        const CeedTDField *fp,
                                        int ratu, int ratp,
                                        const TDTestResidual<double> &r)
{
   int o = 0;
   double *ov, *og;
   ceedtd_take_test(out, &o, 1, 1, ratu, &ov, &og);
   ceedtd_write_test(dim, dim, Q, q, G, fu, ratu, r.rvu, r.rgu, ov, og);
   ceedtd_take_test(out, &o, 1, 1, ratp, &ov, &og);
   double rgp[1][CEEDTD_MAX_DIM];
   for (int j = 0; j < dim; j++) { rgp[0][j] = r.rgp[j]; }
   ceedtd_write_test(dim, 1, Q, q, G, fp, ratp, &r.rvp, rgp, ov, og);
}

CEED_QFUNCTION(tdtest_res_qf)(void *ctx_, const CeedInt Q,
                              const CeedScalar *const *in,
                              CeedScalar *const *out)
{
   const TDTestContext *ctx = (const TDTestContext *) ctx_;
   const int dim = ctx->hdr.dim;
   for (CeedInt q = 0; q < Q; q++)
   {
      CeedTDGeo G;
      double qc[2];
      TDTestPoint<double> s, d;
      CeedTDField fu, fp;
      int ratu, ratp;
      tdtest_read(ctx, Q, q, in, 0, &G, qc, s, d, &fu, &fp, &ratu, &ratp);
      TDTestResidual<double> r;
      tdtest_residual<double>(ctx, dim, qc[0], qc[1], s, r);
      tdtest_write(dim, Q, q, out, &G, &fu, &fp, ratu, ratp, r);
   }
   return 0;
}

CEED_QFUNCTION(tdtest_jac_qf)(void *ctx_, const CeedInt Q,
                              const CeedScalar *const *in,
                              CeedScalar *const *out)
{
   const TDTestContext *ctx = (const TDTestContext *) ctx_;
   const int dim = ctx->hdr.dim;
   for (CeedInt q = 0; q < Q; q++)
   {
      CeedTDGeo G;
      double qc[2];
      TDTestPoint<double> s, d;
      CeedTDField fu, fp;
      int ratu, ratp;
      tdtest_read(ctx, Q, q, in, 1, &G, qc, s, d, &fu, &fp, &ratu, &ratp);
      TDTestResidual<double> r;
      tdtest_jvp(ctx, dim, qc[0], qc[1], s, d, r);
      tdtest_write(dim, Q, q, out, &G, &fu, &fp, ratu, ratp, r);
   }
   return 0;
}

// ---------------------------------------------------------------------------
// Single-field (scalar) variant, for TimeDepNonlinearForm. Inputs: geo, qc (2
// values), the stacked field of u. Outputs: test value and gradient.
// ---------------------------------------------------------------------------

template <typename T>
struct TDScalarPoint { T u, gu[3], hu[6], k, gk[3]; };

template <typename T>
struct TDScalarResidual { T rv, rg[3]; };

template <typename T>
CEED_QFUNCTION_HELPER void tdscalar_residual(const TDTestContext *ctx, int dim,
                                             double q0, double q1,
                                             const TDScalarPoint<T> &s,
                                             TDScalarResidual<T> &r)
{
   const double a = ctx->a, b = ctx->b, c = ctx->c;
   T lap = 0.0*s.u, gg = 0.0*s.u;
   if (ctx->hess)
   {
      for (int d = 0; d < dim; d++)
      {
         int h = (dim == 2) ? 2*d : (d == 0 ? 0 : (d == 1 ? 3 : 5));
         lap = lap + s.hu[h];
      }
   }
   for (int d = 0; d < dim; d++) { gg = gg + s.gu[d]*s.gu[d]; }
   r.rv = q1*s.k + s.u*s.u*s.u + q0*s.u + c*lap*s.u + 0.2*gg;
   for (int j = 0; j < dim; j++)
   {
      r.rg[j] = a*(1.0 + s.u*s.u)*s.gu[j] + 0.05*s.gk[j] + b*(s.k*s.u);
   }
}

CEED_QFUNCTION_HELPER void tdscalar_jvp(const TDTestContext *ctx, int dim,
                                        double q0, double q1,
                                        const TDScalarPoint<double> &s,
                                        const TDScalarPoint<double> &d,
                                        TDScalarResidual<double> &dr)
{
   const double dt = ctx->hdr.dt;
   const int nh = (dim*(dim+1))/2;
   TDScalarPoint<tdt_dual> sd;
   TDScalarResidual<tdt_dual> rd;
   sd.u.v = s.u; sd.u.d = dt*d.k;
   sd.k.v = s.k; sd.k.d = d.k;
   for (int j = 0; j < dim; j++)
   {
      sd.gu[j].v = s.gu[j]; sd.gu[j].d = dt*d.gk[j];
      sd.gk[j].v = s.gk[j]; sd.gk[j].d = d.gk[j];
   }
   for (int h = 0; h < nh; h++) { sd.hu[h].v = s.hu[h]; sd.hu[h].d = dt*d.hu[h]; }
   tdscalar_residual<tdt_dual>(ctx, dim, q0, q1, sd, rd);
   dr.rv = rd.rv.d;
   for (int j = 0; j < dim; j++) { dr.rg[j] = rd.rg[j].d; }
}

CEED_QFUNCTION_HELPER void tdscalar_point(const TDTestContext *ctx, int Q,
                                          int q, const CeedScalar *const *in,
                                          CeedScalar *const *out, int jac)
{
   const int dim = ctx->hdr.dim, nh = (dim*(dim+1))/2;
   CeedTDCursor c; c.in = in; c.i = 0;
   const CeedScalar *geo = in[c.i++];
   const CeedScalar *qcp = in[c.i++];
   CeedTDGeo G;
   ceedtd_geo(dim, ctx->hdr.hess_geo, geo, Q, q, &G);
   const double q0 = qcp[q], q1 = qcp[Q + q];
   const int rat = ctx->hdr.rational & 1;
   CeedTDField fu;
   ceedtd_take_field(&c, ceedtd_ncomp(1, jac, rat), ctx->hess, &fu);
   CeedTDValues v;
   TDScalarPoint<double> s, d;
   ceedtd_eval(dim, &fu, CEEDTD_X(1), 1, rat, Q, q, &G, &v);
   s.u = v.v[0];
   for (int j = 0; j < dim; j++) { s.gu[j] = v.g[0][j]; }
   for (int h = 0; h < nh; h++) { s.hu[h] = v.h[0][h]; }
   ceedtd_eval(dim, &fu, CEEDTD_K(1), 1, rat, Q, q, &G, &v);
   s.k = v.v[0];
   for (int j = 0; j < dim; j++) { s.gk[j] = v.g[0][j]; }
   TDScalarResidual<double> r;
   if (jac)
   {
      ceedtd_eval(dim, &fu, CEEDTD_D(1), 1, rat, Q, q, &G, &v);
      d.k = v.v[0];
      for (int j = 0; j < dim; j++) { d.gk[j] = v.g[0][j]; }
      for (int h = 0; h < nh; h++) { d.hu[h] = v.h[0][h]; }
      tdscalar_jvp(ctx, dim, q0, q1, s, d, r);
   }
   else { tdscalar_residual<double>(ctx, dim, q0, q1, s, r); }
   int o = 0;
   double *ov, *og;
   ceedtd_take_test(out, &o, 1, 1, rat, &ov, &og);
   double rg[1][CEEDTD_MAX_DIM];
   for (int j = 0; j < dim; j++) { rg[0][j] = r.rg[j]; }
   ceedtd_write_test(dim, 1, Q, q, &G, &fu, rat, &r.rv, rg, ov, og);
}

CEED_QFUNCTION(tdscalar_res_qf)(void *ctx_, const CeedInt Q,
                                const CeedScalar *const *in,
                                CeedScalar *const *out)
{
   const TDTestContext *ctx = (const TDTestContext *) ctx_;
   for (CeedInt q = 0; q < Q; q++) { tdscalar_point(ctx, Q, q, in, out, 0); }
   return 0;
}

CEED_QFUNCTION(tdscalar_jac_qf)(void *ctx_, const CeedInt Q,
                                const CeedScalar *const *in,
                                CeedScalar *const *out)
{
   const TDTestContext *ctx = (const TDTestContext *) ctx_;
   for (CeedInt q = 0; q < Q; q++) { tdscalar_point(ctx, Q, q, in, out, 1); }
   return 0;
}

// ---------------------------------------------------------------------------
// Stored linearization (TimeDepIntegratorInfo::n_qdata) for the scalar
// variant: the linearization QFunction stores the state quantities at the
// point (u, grad u, hess u, k, grad k: 14 values); the Jacobian QFunction
// reads them from "qd" instead of the stacked state.
// ---------------------------------------------------------------------------

#define TDSCALAR_NQD 14

CEED_QFUNCTION_HELPER void tdscalar_state(const TDTestContext *ctx, int Q,
                                          int q, const CeedScalar *const *in,
                                          CeedTDGeo *G, CeedTDField *fu,
                                          double *q0, double *q1,
                                          TDScalarPoint<double> *s,
                                          TDScalarPoint<double> *d)
{
   const int dim = ctx->hdr.dim, nh = (dim*(dim+1))/2;
   CeedTDCursor c; c.in = in; c.i = 0;
   const CeedScalar *geo = in[c.i++];
   const CeedScalar *qcp = in[c.i++];
   ceedtd_geo(dim, ctx->hdr.hess_geo, geo, Q, q, G);
   *q0 = qcp[q]; *q1 = qcp[Q + q];
   const int rat = ctx->hdr.rational & 1;
   ceedtd_take_field(&c, ceedtd_ncomp(1, 1, rat), ctx->hess, fu);
   CeedTDValues v;
   ceedtd_eval(dim, fu, CEEDTD_X(1), 1, rat, Q, q, G, &v);
   s->u = v.v[0];
   for (int j = 0; j < 3; j++) { s->gu[j] = (j < dim) ? v.g[0][j] : 0.0; }
   for (int h = 0; h < 6; h++) { s->hu[h] = (h < nh) ? v.h[0][h] : 0.0; }
   ceedtd_eval(dim, fu, CEEDTD_K(1), 1, rat, Q, q, G, &v);
   s->k = v.v[0];
   for (int j = 0; j < 3; j++) { s->gk[j] = (j < dim) ? v.g[0][j] : 0.0; }
   ceedtd_eval(dim, fu, CEEDTD_D(1), 1, rat, Q, q, G, &v);
   d->k = v.v[0];
   for (int j = 0; j < dim; j++) { d->gk[j] = v.g[0][j]; }
   for (int h = 0; h < nh; h++) { d->hu[h] = v.h[0][h]; }
}

CEED_QFUNCTION(tdscalar_lin_qf)(void *ctx_, const CeedInt Q,
                                const CeedScalar *const *in,
                                CeedScalar *const *out)
{
   const TDTestContext *ctx = (const TDTestContext *) ctx_;
   for (CeedInt q = 0; q < Q; q++)
   {
      CeedTDGeo G; CeedTDField fu; double q0, q1;
      TDScalarPoint<double> s, d;
      tdscalar_state(ctx, Q, q, in, &G, &fu, &q0, &q1, &s, &d);
      double *qd = out[0];
      qd[0*Q + q] = s.u;
      for (int j = 0; j < 3; j++) { qd[(1 + j)*Q + q] = s.gu[j]; }
      for (int h = 0; h < 6; h++) { qd[(4 + h)*Q + q] = s.hu[h]; }
      qd[10*Q + q] = s.k;
      for (int j = 0; j < 3; j++) { qd[(11 + j)*Q + q] = s.gk[j]; }
   }
   return 0;
}

CEED_QFUNCTION(tdscalar_jacq_qf)(void *ctx_, const CeedInt Q,
                                 const CeedScalar *const *in,
                                 CeedScalar *const *out)
{
   const TDTestContext *ctx = (const TDTestContext *) ctx_;
   const int dim = ctx->hdr.dim;
   const int rat = ctx->hdr.rational & 1;
   // "qd" follows geo, qc and the field inputs (2, or 4 with Hessians)
   const CeedScalar *qd = in[2 + (ctx->hess ? 4 : 2)];
   for (CeedInt q = 0; q < Q; q++)
   {
      CeedTDGeo G; CeedTDField fu; double q0, q1;
      TDScalarPoint<double> s, d;
      tdscalar_state(ctx, Q, q, in, &G, &fu, &q0, &q1, &s, &d);
      // the state from the stored linearization
      s.u = qd[0*Q + q];
      for (int j = 0; j < 3; j++) { s.gu[j] = qd[(1 + j)*Q + q]; }
      for (int h = 0; h < 6; h++) { s.hu[h] = qd[(4 + h)*Q + q]; }
      s.k = qd[10*Q + q];
      for (int j = 0; j < 3; j++) { s.gk[j] = qd[(11 + j)*Q + q]; }
      TDScalarResidual<double> r;
      tdscalar_jvp(ctx, dim, q0, q1, s, d, r);
      int o = 0;
      double *ov, *og;
      ceedtd_take_test(out, &o, 1, 1, rat, &ov, &og);
      double rg[1][CEEDTD_MAX_DIM];
      for (int j = 0; j < dim; j++) { rg[0][j] = r.rg[j]; }
      ceedtd_write_test(dim, 1, Q, q, &G, &fu, rat, &r.rv, rg, ov, og);
   }
   return 0;
}

#endif // MFEM_QF_TIMEDEP_TEST_H
