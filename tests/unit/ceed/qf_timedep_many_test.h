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

/** @file qf_timedep_many_test.h
    Pointwise residual and QFunctions of a time-dependent block test
    integrator with TDM_NF scalar fields (test_ceed_timedep.cpp). Every field
    reads its value and gradient and is tested with value and gradient, so the
    libCEED operator has 1 + 2 TDM_NF inputs and 2 TDM_NF outputs (more than
    CEED_FIELD_MAX = 16 in total). With y = x0 + dt k and e1 = (e+1) mod NF:
      rv[e]    = k_e + a y_e y_e1
      rg[e][j] = b (1 + y_e1^2) dy_e/dx_j + c dk_e/dx_j */

#ifndef MFEM_QF_TIMEDEP_MANY_TEST_H
#define MFEM_QF_TIMEDEP_MANY_TEST_H

#include <ceed/types.h>
#include "../../../fem/ceed/interface/timedep_qf.h"

#define TDM_NF 6

/// Context: library header followed by the parameters.
typedef struct
{
   CeedTDHeader hdr;
   double a, b, c;
} TDManyContext;

/** Residual (jac = 0) or Jacobian action (jac = 1) coefficients at a point:
    y, gy (state), k, gk (rate), d, gd (direction, a rate). */
CEED_QFUNCTION_HELPER void tdm_point(const TDManyContext *ctx, int dim,
                                     const double *y, const double gy[][3],
                                     const double *k, const double gk[][3],
                                     const double *d, const double gd[][3],
                                     int jac, double *rv, double rg[][3])
{
   const double a = ctx->a, b = ctx->b, c = ctx->c, dt = ctx->hdr.dt;
   for (int e = 0; e < TDM_NF; e++)
   {
      const int e1 = (e + 1) % TDM_NF;
      if (!jac)
      {
         rv[e] = k[e] + a*y[e]*y[e1];
         for (int j = 0; j < dim; j++)
         {
            rg[e][j] = b*(1.0 + y[e1]*y[e1])*gy[e][j] + c*gk[e][j];
         }
      }
      else
      {
         rv[e] = d[e] + a*dt*(d[e]*y[e1] + y[e]*d[e1]);
         for (int j = 0; j < dim; j++)
         {
            rg[e][j] = 2.0*b*y[e1]*dt*d[e1]*gy[e][j]
                       + b*(1.0 + y[e1]*y[e1])*dt*gd[e][j] + c*gd[e][j];
         }
      }
   }
}

CEED_QFUNCTION_HELPER void tdm_ceed_point(const TDManyContext *ctx, int Q,
                                          int q, const CeedScalar *const *in,
                                          CeedScalar *const *out, int jac)
{
   const int dim = ctx->hdr.dim;
   CeedTDCursor cur; cur.in = in; cur.i = 0;
   CeedTDGeo G;
   ceedtd_geo(dim, ctx->hdr.hess_geo, in[cur.i++], Q, q, &G);
   CeedTDField f[TDM_NF];
   int rat[TDM_NF];
   double y[TDM_NF], k[TDM_NF], d[TDM_NF], gy[TDM_NF][3], gk[TDM_NF][3],
          gd[TDM_NF][3];
   for (int s = 0; s < TDM_NF; s++)
   {
      rat[s] = (ctx->hdr.rational >> s) & 1;
      ceedtd_take_field(&cur, ceedtd_ncomp(1, jac, rat[s]), 0, &f[s]);
      CeedTDValues v;
      ceedtd_eval(dim, &f[s], CEEDTD_X(1), 1, rat[s], Q, q, &G, &v);
      y[s] = v.v[0];
      for (int j = 0; j < dim; j++) { gy[s][j] = v.g[0][j]; }
      ceedtd_eval(dim, &f[s], CEEDTD_K(1), 1, rat[s], Q, q, &G, &v);
      k[s] = v.v[0];
      for (int j = 0; j < dim; j++) { gk[s][j] = v.g[0][j]; }
      d[s] = 0.0;
      for (int j = 0; j < 3; j++) { gd[s][j] = 0.0; }
      if (jac)
      {
         ceedtd_eval(dim, &f[s], CEEDTD_D(1), 1, rat[s], Q, q, &G, &v);
         d[s] = v.v[0];
         for (int j = 0; j < dim; j++) { gd[s][j] = v.g[0][j]; }
      }
   }
   double rv[TDM_NF], rg[TDM_NF][3];
   tdm_point(ctx, dim, y, gy, k, gk, d, gd, jac, rv, rg);
   int o = 0;
   for (int s = 0; s < TDM_NF; s++)
   {
      double *ov, *og;
      ceedtd_take_test(out, &o, 1, 1, rat[s], &ov, &og);
      double g1[1][CEEDTD_MAX_DIM];
      for (int j = 0; j < dim; j++) { g1[0][j] = rg[s][j]; }
      ceedtd_write_test(dim, 1, Q, q, &G, &f[s], rat[s], &rv[s], g1, ov, og);
   }
}

CEED_QFUNCTION(tdm_res_qf)(void *ctx, const CeedInt Q,
                           const CeedScalar *const *in, CeedScalar *const *out)
{
   const TDManyContext *c = (const TDManyContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { tdm_ceed_point(c, Q, q, in, out, 0); }
   return 0;
}

CEED_QFUNCTION(tdm_jac_qf)(void *ctx, const CeedInt Q,
                           const CeedScalar *const *in, CeedScalar *const *out)
{
   const TDManyContext *c = (const TDManyContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { tdm_ceed_point(c, Q, q, in, out, 1); }
   return 0;
}

#endif // MFEM_QF_TIMEDEP_MANY_TEST_H
