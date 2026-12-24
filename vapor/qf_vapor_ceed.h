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

/** @file qf_vapor_ceed.h
    libCEED QFunctions of the vapor integrator (residual and Jacobian action),
    see VaporIntegrator::GetCeedInfo(). They hold no physics: they map the
    stacked field data of fem/ceed/interface/timedep_qf.h to the point inputs
    of qf_vapor.h (VaporPoint: y, grad y, k, grad k of every field and the
    Laplacian of rho at n+1/2), call vapor_residual() or vapor_jvp() -- the
    same functions as the CPU integrator -- and write the coefficients of the
    test value and test gradient of every equation.

    Inputs, in this order: geo; qc (the source terms src[0..nf-1] at the
    point, only if ctx->nqc > 0); the D+3 stacked scalar fields (state, rate
    and, for the Jacobian, the direction). Field 0 (rho) also has the two
    Hessian inputs (its Laplacian). Outputs: test value and test gradient of
    every field, in field order. */

#ifndef MFEM_QF_VAPOR_CEED_H
#define MFEM_QF_VAPOR_CEED_H

#include <ceed/types.h>
#include "qf_vapor.h"
#include "../fem/ceed/interface/timedep_qf.h"

/// QFunction context: library header followed by the vapor parameters.
typedef struct
{
   CeedTDHeader hdr;
   VaporParams prm;   ///< t, dt and dim are taken from hdr
   int nqc;           ///< number of source components in "qc" (0: none)
   int pad;
} VaporCeedContext;

/// Laplacian (trace of the symmetric physical Hessian of component 0).
CEED_QFUNCTION_HELPER double vapor_ceed_lap(int dim, const CeedTDValues *v)
{
   if (dim == 1) { return v->h[0][0]; }
   if (dim == 2) { return v->h[0][0] + v->h[0][2]; }
   return v->h[0][0] + v->h[0][3] + v->h[0][5];
}

/// Evaluate the residual (jac = 0) or the Jacobian action (jac = 1) at q.
CEED_QFUNCTION_HELPER void vapor_ceed_point(const VaporCeedContext *ctx,
                                            int Q, int q,
                                            const CeedScalar *const *in,
                                            CeedScalar *const *out, int jac)
{
   const int dim = ctx->hdr.dim, nf = dim + 3;
   VaporParams prm = ctx->prm;
   prm.t = ctx->hdr.t;
   prm.dt = ctx->hdr.dt;
   prm.dim = dim;

   CeedTDCursor c; c.in = in; c.i = 0;
   const CeedScalar *geo = in[c.i++];
   const CeedScalar *qc = (ctx->nqc > 0) ? in[c.i++] : 0;
   CeedTDGeo G;
   ceedtd_geo(dim, ctx->hdr.hess_geo, geo, Q, q, &G);

   double src[VAPOR_MAX_NF];
   for (int f = 0; f < nf; f++) { src[f] = (f < ctx->nqc) ? qc[f*Q + q] : 0.0; }

   CeedTDField fld[VAPOR_MAX_NF];
   int rat[VAPOR_MAX_NF];
   for (int f = 0; f < nf; f++)
   {
      rat[f] = (ctx->hdr.rational >> f) & 1;
      ceedtd_take_field(&c, ceedtd_ncomp(1, jac, rat[f]), f == 0, &fld[f]);
   }

   // Point inputs of qf_vapor.h
   VaporPoint p;
   double dir[VAPOR_MAX_NS];
   CeedTDValues v;
   for (int f = 0; f < nf; f++)
   {
      ceedtd_eval(dim, &fld[f], CEEDTD_X(1), 1, rat[f], Q, q, &G, &v);
      p.y[f] = v.v[0];
      for (int j = 0; j < dim; j++) { p.gy[f][j] = v.g[0][j]; }
      if (f == 0) { p.lap = vapor_ceed_lap(dim, &v); }
      ceedtd_eval(dim, &fld[f], CEEDTD_K(1), 1, rat[f], Q, q, &G, &v);
      p.k[f] = v.v[0];
      for (int j = 0; j < dim; j++) { p.gk[f][j] = v.g[0][j]; }
      if (jac)
      {
         ceedtd_eval(dim, &fld[f], CEEDTD_D(1), 1, rat[f], Q, q, &G, &v);
         dir[f*(dim + 1)] = v.v[0];
         for (int j = 0; j < dim; j++) { dir[f*(dim + 1) + 1 + j] = v.g[0][j]; }
         if (f == 0) { dir[nf*(dim + 1)] = vapor_ceed_lap(dim, &v); }
      }
   }
   const double *s = (ctx->nqc > 0) ? src : 0;

   double o[VAPOR_MAX_NO];
   if (jac)
   {
      vapor_jvp(&prm, p, s, dir, o);
   }
   else
   {
      VaporResidual R;
      vapor_residual(&prm, p, s, R);
      vapor_flatten(dim, R, o);
   }

   // Test: value and gradient of every equation (flattened layout of
   // vapor_flatten(): e*(dim+1) value, e*(dim+1)+1+j gradient)
   int oi = 0;
   for (int e = 0; e < nf; e++)
   {
      double *ov, *og;
      ceedtd_take_test(out, &oi, 1, 1, rat[e], &ov, &og);
      double rv[1], rg[1][CEEDTD_MAX_DIM];
      rv[0] = o[e*(dim + 1)];
      for (int j = 0; j < dim; j++) { rg[0][j] = o[e*(dim + 1) + 1 + j]; }
      ceedtd_write_test(dim, 1, Q, q, &G, &fld[e], rat[e], rv, rg, ov, og);
   }
}

CEED_QFUNCTION(vapor_res_qf)(void *ctx, const CeedInt Q,
                             const CeedScalar *const *in,
                             CeedScalar *const *out)
{
   const VaporCeedContext *c = (const VaporCeedContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { vapor_ceed_point(c, Q, q, in, out, 0); }
   return 0;
}

CEED_QFUNCTION(vapor_jac_qf)(void *ctx, const CeedInt Q,
                             const CeedScalar *const *in,
                             CeedScalar *const *out)
{
   const VaporCeedContext *c = (const VaporCeedContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { vapor_ceed_point(c, Q, q, in, out, 1); }
   return 0;
}

#endif // MFEM_QF_VAPOR_CEED_H
