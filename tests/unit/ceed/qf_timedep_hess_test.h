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

// Pointwise residual and QFunctions of a scalar test integrator that is tested
// with the Hessian of the test functions (TimeDepIntegratorInfo::test_hess),
// see test_ceed_timedep.cpp. With state u, rate k:
//   rv    = k + a u^2,
//   rg_j  = b u (grad u)_j,
//   rh_h  = c (1 + u^2) (hess u)_h + e u (lap u) [h diagonal],
// tested as rv v + rg . grad v + sum_h rh_h (hess v)_h.

#ifndef MFEM_QF_TIMEDEP_HESS_TEST_H
#define MFEM_QF_TIMEDEP_HESS_TEST_H

#include <ceed/types.h>
#include "../../../fem/ceed/interface/timedep_qf.h"

typedef struct
{
   CeedTDHeader hdr;
   double a, b, c, e;
} TDHessContext;

typedef struct
{
   double u, k, g[3], h[6];
} TDHessPoint;

typedef struct
{
   double rv, rg[3], rh[6];
} TDHessResidual;

CEED_QFUNCTION_HELPER int tdhess_isdiag(int dim, int h)
{
   return (dim == 1) ? 1 : (dim == 2) ? (h != 1) : (h == 0 || h == 3 || h == 5);
}

CEED_QFUNCTION_HELPER double tdhess_lap(int dim, const double *h)
{
   const int nh = (dim*(dim+1))/2;
   double l = 0.0;
   for (int i = 0; i < nh; i++) { if (tdhess_isdiag(dim, i)) { l += h[i]; } }
   return l;
}

CEED_QFUNCTION_HELPER void tdhess_residual(const TDHessContext *p, int dim,
                                           const TDHessPoint *s,
                                           TDHessResidual *r)
{
   const int nh = (dim*(dim+1))/2;
   const double u = s->u, lu = tdhess_lap(dim, s->h);
   r->rv = s->k + p->a*u*u;
   for (int j = 0; j < dim; j++) { r->rg[j] = p->b*u*s->g[j]; }
   for (int h = 0; h < nh; h++)
   {
      r->rh[h] = p->c*(1.0 + u*u)*s->h[h]
                 + (tdhess_isdiag(dim, h) ? p->e*u*lu : 0.0);
   }
}

/// Derivative in the rate direction @a d (d->u, d->g, d->h: the direction's
/// value, gradient, Hessian; the state moves with dt*d, the rate with d).
CEED_QFUNCTION_HELPER void tdhess_jvp(const TDHessContext *p, int dim,
                                      const TDHessPoint *s,
                                      const TDHessPoint *d, TDHessResidual *r)
{
   const int nh = (dim*(dim+1))/2;
   const double dt = p->hdr.dt;
   const double u = s->u, lu = tdhess_lap(dim, s->h);
   const double du = dt*d->u, dlu = dt*tdhess_lap(dim, d->h);
   r->rv = d->u + 2.0*p->a*u*du;
   for (int j = 0; j < dim; j++)
   {
      r->rg[j] = p->b*(du*s->g[j] + u*dt*d->g[j]);
   }
   for (int h = 0; h < nh; h++)
   {
      r->rh[h] = p->c*(2.0*u*du*s->h[h] + (1.0 + u*u)*dt*d->h[h])
                 + (tdhess_isdiag(dim, h) ? p->e*(du*lu + u*dlu) : 0.0);
   }
}

CEED_QFUNCTION_HELPER void tdhess_point(const TDHessContext *ctx, int Q, int q,
                                        const CeedScalar *const *in,
                                        CeedScalar *const *out, int jac)
{
   const int dim = ctx->hdr.dim, nh = (dim*(dim+1))/2;
   const int rat = ctx->hdr.rational & 1;
   CeedTDCursor c; c.in = in; c.i = 0;
   const CeedScalar *geo = in[c.i++];
   CeedTDGeo G;
   ceedtd_geo(dim, ctx->hdr.hess_geo, geo, Q, q, &G);
   CeedTDField f;
   ceedtd_take_field(&c, ceedtd_ncomp(1, jac, rat), 1, &f);
   CeedTDValues v;
   TDHessPoint s, d;
   ceedtd_eval(dim, &f, CEEDTD_X(1), 1, rat, Q, q, &G, &v);
   s.u = v.v[0];
   for (int j = 0; j < dim; j++) { s.g[j] = v.g[0][j]; }
   for (int h = 0; h < nh; h++) { s.h[h] = v.h[0][h]; }
   ceedtd_eval(dim, &f, CEEDTD_K(1), 1, rat, Q, q, &G, &v);
   s.k = v.v[0];
   TDHessResidual r;
   if (jac)
   {
      ceedtd_eval(dim, &f, CEEDTD_D(1), 1, rat, Q, q, &G, &v);
      d.u = v.v[0];
      for (int j = 0; j < dim; j++) { d.g[j] = v.g[0][j]; }
      for (int h = 0; h < nh; h++) { d.h[h] = v.h[0][h]; }
      tdhess_jvp(ctx, dim, &s, &d, &r);
   }
   else { tdhess_residual(ctx, dim, &s, &r); }
   int o = 0;
   double *ov, *og, *oha, *ohb;
   ceedtd_take_test_hess(out, &o, 1, 1, 1, rat, &ov, &og, &oha, &ohb);
   double rg[1][CEEDTD_MAX_DIM], rh[1][CEEDTD_MAX_NH];
   for (int j = 0; j < dim; j++) { rg[0][j] = r.rg[j]; }
   for (int h = 0; h < nh; h++) { rh[0][h] = r.rh[h]; }
   ceedtd_write_test_hess(dim, 1, Q, q, &G, &f, rat, &r.rv, rg, rh, ov, og,
                          oha, ohb);
}

CEED_QFUNCTION(tdhess_res_qf)(void *ctx, const CeedInt Q,
                              const CeedScalar *const *in,
                              CeedScalar *const *out)
{
   const TDHessContext *c = (const TDHessContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { tdhess_point(c, Q, q, in, out, 0); }
   return 0;
}

CEED_QFUNCTION(tdhess_jac_qf)(void *ctx, const CeedInt Q,
                              const CeedScalar *const *in,
                              CeedScalar *const *out)
{
   const TDHessContext *c = (const TDHessContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { tdhess_point(c, Q, q, in, out, 1); }
   return 0;
}

#endif // MFEM_QF_TIMEDEP_HESS_TEST_H
