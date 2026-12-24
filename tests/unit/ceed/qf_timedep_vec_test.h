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

// Pointwise residual and QFunctions of a vector test integrator with up to
// CEEDTD_MAX_COMP (4) coupled components in one field, read with value,
// gradient and Hessian and tested with value, gradient and Hessian, see
// test_ceed_timedep.cpp. With state u_c, rate k_c and cp = (c+1) mod nc:
//   rv_c   = k_c + a u_c u_cp,
//   rg_cj  = b u_cp (grad u_c)_j,
//   rh_ch  = c (1 + u_c u_cp) (hess u_c)_h + e u_c (hess u_cp)_h,
// tested as rv_c v + rg_c . grad v + sum_h rh_ch (hess v)_h.

#ifndef MFEM_QF_TIMEDEP_VEC_TEST_H
#define MFEM_QF_TIMEDEP_VEC_TEST_H

#include <ceed/types.h>
#include "../../../fem/ceed/interface/timedep_qf.h"

typedef struct
{
   CeedTDHeader hdr;
   double a, b, c, e;
   int nc;     ///< number of components (vdim)
   int pad;
} TDVecContext;

typedef struct
{
   double u[4], k[4], g[4][3], h[4][6];
} TDVecPoint;

typedef struct
{
   double rv[4], rg[4][3], rh[4][6];
} TDVecResidual;

CEED_QFUNCTION_HELPER void tdvec_residual(const TDVecContext *p, int dim,
                                          const TDVecPoint *s,
                                          TDVecResidual *r)
{
   const int nh = (dim*(dim+1))/2, nc = p->nc;
   for (int c = 0; c < nc; c++)
   {
      const int cp = (c + 1) % nc;
      const double u = s->u[c], up = s->u[cp];
      r->rv[c] = s->k[c] + p->a*u*up;
      for (int j = 0; j < dim; j++) { r->rg[c][j] = p->b*up*s->g[c][j]; }
      for (int h = 0; h < nh; h++)
      {
         r->rh[c][h] = p->c*(1.0 + u*up)*s->h[c][h] + p->e*u*s->h[cp][h];
      }
   }
}

/// Derivative in the rate direction @a d (the state moves with dt*d, the
/// rate with d).
CEED_QFUNCTION_HELPER void tdvec_jvp(const TDVecContext *p, int dim,
                                     const TDVecPoint *s, const TDVecPoint *d,
                                     TDVecResidual *r)
{
   const int nh = (dim*(dim+1))/2, nc = p->nc;
   const double dt = p->hdr.dt;
   for (int c = 0; c < nc; c++)
   {
      const int cp = (c + 1) % nc;
      const double u = s->u[c], up = s->u[cp];
      const double du = dt*d->u[c], dup = dt*d->u[cp];
      const double duup = du*up + u*dup;
      r->rv[c] = d->u[c] + p->a*duup;
      for (int j = 0; j < dim; j++)
      {
         r->rg[c][j] = p->b*(dup*s->g[c][j] + up*dt*d->g[c][j]);
      }
      for (int h = 0; h < nh; h++)
      {
         r->rh[c][h] = p->c*(duup*s->h[c][h] + (1.0 + u*up)*dt*d->h[c][h])
                       + p->e*(du*s->h[cp][h] + u*dt*d->h[cp][h]);
      }
   }
}

CEED_QFUNCTION_HELPER void tdvec_copy(int dim, int nc, const CeedTDValues *v,
                                      TDVecPoint *s)
{
   const int nh = (dim*(dim+1))/2;
   for (int c = 0; c < nc; c++)
   {
      s->u[c] = v->v[c];
      for (int j = 0; j < dim; j++) { s->g[c][j] = v->g[c][j]; }
      for (int h = 0; h < nh; h++) { s->h[c][h] = v->h[c][h]; }
   }
}

CEED_QFUNCTION_HELPER void tdvec_point(const TDVecContext *ctx, int Q, int q,
                                       const CeedScalar *const *in,
                                       CeedScalar *const *out, int jac)
{
   const int dim = ctx->hdr.dim, nh = (dim*(dim+1))/2, nc = ctx->nc;
   const int rat = ctx->hdr.rational & 1;
   CeedTDCursor c; c.in = in; c.i = 0;
   const CeedScalar *geo = in[c.i++];
   CeedTDGeo G;
   ceedtd_geo(dim, ctx->hdr.hess_geo, geo, Q, q, &G);
   CeedTDField f;
   ceedtd_take_field(&c, ceedtd_ncomp(nc, jac, rat), 1, &f);
   CeedTDValues v;
   TDVecPoint s, d;
   ceedtd_eval(dim, &f, CEEDTD_X(nc), nc, rat, Q, q, &G, &v);
   tdvec_copy(dim, nc, &v, &s);
   ceedtd_eval(dim, &f, CEEDTD_K(nc), nc, rat, Q, q, &G, &v);
   for (int i = 0; i < nc; i++) { s.k[i] = v.v[i]; }
   TDVecResidual r;
   if (jac)
   {
      ceedtd_eval(dim, &f, CEEDTD_D(nc), nc, rat, Q, q, &G, &v);
      tdvec_copy(dim, nc, &v, &d);
      tdvec_jvp(ctx, dim, &s, &d, &r);
   }
   else { tdvec_residual(ctx, dim, &s, &r); }
   int o = 0;
   double *ov, *og, *oha, *ohb;
   ceedtd_take_test_hess(out, &o, 1, 1, 1, rat, &ov, &og, &oha, &ohb);
   double rg[CEEDTD_MAX_COMP][CEEDTD_MAX_DIM], rh[CEEDTD_MAX_COMP][CEEDTD_MAX_NH];
   for (int i = 0; i < nc; i++)
   {
      for (int j = 0; j < dim; j++) { rg[i][j] = r.rg[i][j]; }
      for (int h = 0; h < nh; h++) { rh[i][h] = r.rh[i][h]; }
   }
   ceedtd_write_test_hess(dim, nc, Q, q, &G, &f, rat, r.rv, rg, rh, ov, og,
                          oha, ohb);
}

CEED_QFUNCTION(tdvec_res_qf)(void *ctx, const CeedInt Q,
                             const CeedScalar *const *in,
                             CeedScalar *const *out)
{
   const TDVecContext *c = (const TDVecContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { tdvec_point(c, Q, q, in, out, 0); }
   return 0;
}

CEED_QFUNCTION(tdvec_jac_qf)(void *ctx, const CeedInt Q,
                             const CeedScalar *const *in,
                             CeedScalar *const *out)
{
   const TDVecContext *c = (const TDVecContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { tdvec_point(c, Q, q, in, out, 1); }
   return 0;
}

#endif // MFEM_QF_TIMEDEP_VEC_TEST_H
