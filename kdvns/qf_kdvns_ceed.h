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

/** @file qf_kdvns_ceed.h
    libCEED QFunctions of the NSK integrator (residual and Jacobian action),
    see KdvnsIntegrator::GetCeedInfo(). They hold no physics: they map the
    stacked field data of fem/ceed/interface/timedep_qf.h to the input slots
    of qf_kdvns.h, call kdvns_residual() or kdvns_jvp_rate() -- the same
    functions as the CPU integrator -- and write the coefficients of the test
    value, gradient and Hessian.

    One field {rho, u_1, .., u_dim} with vdim = dim + 1 (component 0 is rho).
    Inputs: geo, the stacked field (state, rate and, for the Jacobian, the
    direction; value, gradient and Hessian parts). Outputs: test value,
    gradient and Hessian parts. The grad(div w) test of the momentum equation
    is the Hessian test of the velocity components: the coefficient r[16+k]
    multiplies d^2 w_i/dx_k dx_i, i.e. the symmetric Hessian component (k,i)
    of component 1+i. */

#ifndef MFEM_QF_KDVNS_CEED_H
#define MFEM_QF_KDVNS_CEED_H

#include <ceed/types.h>
#include "qf_kdvns.h"
#include "../fem/ceed/interface/timedep_qf.h"

/// QFunction context: library header followed by the NSK parameters.
typedef struct
{
   CeedTDHeader hdr;
   KDParams prm;   ///< Ca, Re, theta are used; t, dt and dim from hdr
} KDCeedContext;

/// Physical quantities of the field (state or direction) into the state
/// slots of qf_kdvns.h (rate slots zero).
CEED_QFUNCTION_HELPER void kd_ceed_slots(int dim, const CeedTDValues *v,
                                         double *in)
{
   const int nh = (dim*(dim+1))/2;
   for (int i = 0; i < KD_NIN; i++) { in[i] = 0.0; }
   in[KD_IN_R] = v->v[0];
   for (int j = 0; j < dim; j++) { in[KD_IN_GR + j] = v->g[0][j]; }
   for (int h = 0; h < nh; h++) { in[KD_IN_HR + h] = v->h[0][h]; }
   for (int c = 0; c < dim; c++)
   {
      in[KD_IN_U + c] = v->v[1 + c];
      for (int j = 0; j < dim; j++) { in[KD_IN_GU + 3*c + j] = v->g[1 + c][j]; }
   }
}

/// Evaluate the residual (jac = 0) or the Jacobian action (jac = 1) at q.
CEED_QFUNCTION_HELPER void kd_ceed_point(const KDCeedContext *ctx, int Q,
                                         int q, const CeedScalar *const *in,
                                         CeedScalar *const *out, int jac)
{
   const int dim = ctx->hdr.dim, nc = dim + 1;
   const int rat = ctx->hdr.rational & 1;
   KDParams prm = ctx->prm;
   prm.t = ctx->hdr.t;
   prm.dt = ctx->hdr.dt;
   prm.dim = dim;

   CeedTDCursor c; c.in = in; c.i = 0;
   const CeedScalar *geo = in[c.i++];
   CeedTDGeo G;
   ceedtd_geo(dim, ctx->hdr.hess_geo, geo, Q, q, &G);
   CeedTDField f;
   ceedtd_take_field(&c, ceedtd_ncomp(nc, jac, rat), 1, &f);

   CeedTDValues v;
   double pin[KD_NIN], r[KD_NOUT];
   ceedtd_eval(dim, &f, CEEDTD_X(nc), nc, rat, Q, q, &G, &v);
   kd_ceed_slots(dim, &v, pin);
   ceedtd_eval(dim, &f, CEEDTD_K(nc), nc, rat, Q, q, &G, &v);
   pin[KD_IN_RT] = v.v[0];
   for (int i = 0; i < dim; i++) { pin[KD_IN_UT + i] = v.v[1 + i]; }
   if (jac)
   {
      double d[KD_NIN];
      ceedtd_eval(dim, &f, CEEDTD_D(nc), nc, rat, Q, q, &G, &v);
      kd_ceed_slots(dim, &v, d);
      kdvns_jvp_rate(&prm, pin, d, r);
   }
   else
   {
      kdvns_residual(&prm, pin, r);
   }

   double rv[CEEDTD_MAX_COMP], rg[CEEDTD_MAX_COMP][CEEDTD_MAX_DIM],
          rh[CEEDTD_MAX_COMP][CEEDTD_MAX_NH];
   for (int i = 0; i < nc; i++)
   {
      for (int j = 0; j < CEEDTD_MAX_DIM; j++) { rg[i][j] = 0.0; }
      for (int h = 0; h < CEEDTD_MAX_NH; h++) { rh[i][h] = 0.0; }
   }
   rv[0] = r[KD_OUT_Q];
   for (int j = 0; j < dim; j++) { rg[0][j] = r[KD_OUT_GQ + j]; }
   for (int i = 0; i < dim; i++)
   {
      rv[1 + i] = r[KD_OUT_W + i];
      for (int j = 0; j < dim; j++)
      {
         rg[1 + i][j] = r[KD_OUT_GW + 3*i + j];
         rh[1 + i][kd_hidx(dim, j, i)] = r[KD_OUT_DDW + j];
      }
   }
   int o = 0;
   double *ov, *og, *oha, *ohb;
   ceedtd_take_test_hess(out, &o, 1, 1, 1, rat, &ov, &og, &oha, &ohb);
   ceedtd_write_test_hess(dim, nc, Q, q, &G, &f, rat, rv, rg, rh,
                          ov, og, oha, ohb);
}

CEED_QFUNCTION(kd_res_qf)(void *ctx, const CeedInt Q,
                          const CeedScalar *const *in,
                          CeedScalar *const *out)
{
   const KDCeedContext *c = (const KDCeedContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { kd_ceed_point(c, Q, q, in, out, 0); }
   return 0;
}

CEED_QFUNCTION(kd_jac_qf)(void *ctx, const CeedInt Q,
                          const CeedScalar *const *in,
                          CeedScalar *const *out)
{
   const KDCeedContext *c = (const KDCeedContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { kd_ceed_point(c, Q, q, in, out, 1); }
   return 0;
}

#endif // MFEM_QF_KDVNS_CEED_H
