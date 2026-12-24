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

/** @file qf_cahn_hilliard_ceed.h
    libCEED QFunctions of the Cahn-Hilliard integrator (residual and Jacobian
    action), see CahnHilliardIntegrator::GetCeedInfo(). They hold no physics:
    they map the stacked field data of fem/ceed/interface/timedep_qf.h to the
    point inputs of qf_cahn_hilliard.h (c, grad c, lap c, c_t), call
    ch_residual() or ch_jvp_rate() -- the same functions as the CPU
    integrator -- and write the coefficients of w, grad w and lap w (the
    Laplacian test as a Hessian test with the coefficient on the diagonal).

    Inputs: geo, the stacked field c (state, rate and, for the Jacobian, the
    direction; value, gradient and Hessian parts). Outputs: test value,
    gradient and Hessian parts of c. */

#ifndef MFEM_QF_CAHN_HILLIARD_CEED_H
#define MFEM_QF_CAHN_HILLIARD_CEED_H

#include <ceed/types.h>
#include "qf_cahn_hilliard.h"
#include "../fem/ceed/interface/timedep_qf.h"

/// QFunction context: library header followed by the CH parameters.
typedef struct
{
   CeedTDHeader hdr;
   CHParams prm;   ///< alpha and theta are used; t, dt and dim from hdr
} CHCeedContext;

/// True if symmetric Hessian component @a h is on the diagonal.
CEED_QFUNCTION_HELPER int ch_ceed_diag(int dim, int h)
{
   return (dim == 1) ? 1 : (dim == 2) ? (h != 1) : (h == 0 || h == 3 || h == 5);
}

/// Value, gradient and Laplacian of a field into CH input slots 0..4.
CEED_QFUNCTION_HELPER void ch_ceed_slots(int dim, const CeedTDValues *v,
                                         double *in)
{
   const int nh = (dim*(dim+1))/2;
   in[CH_IN_C] = v->v[0];
   for (int i = 0; i < CH_MAX_DIM; i++)
   {
      in[CH_IN_G + i] = (i < dim) ? v->g[0][i] : 0.0;
   }
   double l = 0.0;
   for (int h = 0; h < nh; h++) { if (ch_ceed_diag(dim, h)) { l += v->h[0][h]; } }
   in[CH_IN_L] = l;
}

/// Evaluate the residual (jac = 0) or the Jacobian action (jac = 1) at q.
CEED_QFUNCTION_HELPER void ch_ceed_point(const CHCeedContext *ctx, int Q,
                                         int q, const CeedScalar *const *in,
                                         CeedScalar *const *out, int jac)
{
   const int dim = ctx->hdr.dim, nh = (dim*(dim+1))/2;
   const int rat = ctx->hdr.rational & 1;
   CHParams prm = ctx->prm;
   prm.t = ctx->hdr.t;
   prm.dt = ctx->hdr.dt;
   prm.dim = dim;

   CeedTDCursor c; c.in = in; c.i = 0;
   const CeedScalar *geo = in[c.i++];
   CeedTDGeo G;
   ceedtd_geo(dim, ctx->hdr.hess_geo, geo, Q, q, &G);
   CeedTDField f;
   ceedtd_take_field(&c, ceedtd_ncomp(1, jac, rat), 1, &f);

   CeedTDValues v;
   double pin[CH_NIN], r[CH_NOUT];
   ceedtd_eval(dim, &f, CEEDTD_X(1), 1, rat, Q, q, &G, &v);
   ch_ceed_slots(dim, &v, pin);
   ceedtd_eval(dim, &f, CEEDTD_K(1), 1, rat, Q, q, &G, &v);
   pin[CH_IN_T] = v.v[0];
   if (jac)
   {
      double d[CH_NIN];
      ceedtd_eval(dim, &f, CEEDTD_D(1), 1, rat, Q, q, &G, &v);
      ch_ceed_slots(dim, &v, d);
      d[CH_IN_T] = 0.0;
      ch_jvp_rate(&prm, pin, d, r);
   }
   else
   {
      ch_residual(&prm, pin, r);
   }

   double rg[1][CEEDTD_MAX_DIM], rh[1][CEEDTD_MAX_NH];
   for (int i = 0; i < dim; i++) { rg[0][i] = r[CH_OUT_G + i]; }
   for (int h = 0; h < nh; h++)
   {
      rh[0][h] = ch_ceed_diag(dim, h) ? r[CH_OUT_L] : 0.0;
   }
   int o = 0;
   double *ov, *og, *oha, *ohb;
   ceedtd_take_test_hess(out, &o, 1, 1, 1, rat, &ov, &og, &oha, &ohb);
   ceedtd_write_test_hess(dim, 1, Q, q, &G, &f, rat, &r[CH_OUT_V], rg, rh,
                          ov, og, oha, ohb);
}

CEED_QFUNCTION(ch_res_qf)(void *ctx, const CeedInt Q,
                          const CeedScalar *const *in,
                          CeedScalar *const *out)
{
   const CHCeedContext *c = (const CHCeedContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { ch_ceed_point(c, Q, q, in, out, 0); }
   return 0;
}

CEED_QFUNCTION(ch_jac_qf)(void *ctx, const CeedInt Q,
                          const CeedScalar *const *in,
                          CeedScalar *const *out)
{
   const CHCeedContext *c = (const CHCeedContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { ch_ceed_point(c, Q, q, in, out, 1); }
   return 0;
}

#endif // MFEM_QF_CAHN_HILLIARD_CEED_H
