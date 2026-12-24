// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

/** @file qf_rbvms_ls_ceed.h
    libCEED QFunctions of the interior rbvms-ls integrator (residual and
    Jacobian action), see RBVMSIntegrator::GetCeedInfo(). They only map the
    stacked field data of fem/ceed/interface/timedep_qf.h to the pointwise
    functions of qf_rbvms_ls.h, which hold the physics (shared with the CPU
    integrator).

    Inputs: geo, qc (force[dim]), the stacked velocity, pressure and level-set
    fields (state, rate and, for the Jacobian, direction; values and
    gradients). Outputs: test value and gradient of the velocity, pressure and
    level set. */

#ifndef RBVMS_LS_QF_RBVMS_LS_CEED_H
#define RBVMS_LS_QF_RBVMS_LS_CEED_H

#include <ceed/types.h>
#include "qf_rbvms_ls.h"
#include "../fem/ceed/interface/timedep_qf.h"

/// QFunction context: library header followed by the rbvms-ls parameters.
typedef struct
{
   CeedTDHeader hdr;
   RBVMSLSParams prm;   ///< t, dt and dim are taken from hdr
} RBVMSLSCeedContext;

/// Evaluate the residual (jac = 0) or the Jacobian action (jac = 1) at q.
CEED_QFUNCTION_HELPER void rbvmsls_ceed_point(const RBVMSLSCeedContext *ctx,
                                              int Q, int q,
                                              const CeedScalar *const *in,
                                              CeedScalar *const *out, int jac)
{
   const int dim = ctx->hdr.dim;
   RBVMSLSParams prm = ctx->prm;
   prm.t = ctx->hdr.t;
   prm.dt = ctx->hdr.dt;
   prm.dim = dim;

   CeedTDCursor c; c.in = in; c.i = 0;
   const CeedScalar *geo = in[c.i++];
   const CeedScalar *qc = in[c.i++];
   CeedTDGeo G;
   ceedtd_geo(dim, ctx->hdr.hess_geo, geo, Q, q, &G);
   double f[RLS_MAX_DIM];
   for (int i = 0; i < dim; i++) { f[i] = qc[i*Q + q]; }

   const int rat = ctx->hdr.rational;
   const int ru = rat & 1, rp = (rat >> 1) & 1, rl = (rat >> 2) & 1;
   CeedTDField fu, fp, fl;
   ceedtd_take_field(&c, ceedtd_ncomp(dim, jac, ru), 0, &fu);
   ceedtd_take_field(&c, ceedtd_ncomp(1, jac, rp), 0, &fp);
   ceedtd_take_field(&c, ceedtd_ncomp(1, jac, rl), 0, &fl);

   // State
   RBVMSLSPoint s;
   CeedTDValues v;
   ceedtd_eval(dim, &fu, CEEDTD_X(dim), dim, ru, Q, q, &G, &v);
   for (int i = 0; i < dim; i++)
   {
      s.u[i] = v.v[i];
      for (int j = 0; j < dim; j++) { s.gu[i][j] = v.g[i][j]; }
   }
   ceedtd_eval(dim, &fu, CEEDTD_K(dim), dim, ru, Q, q, &G, &v);
   for (int i = 0; i < dim; i++) { s.k[i] = v.v[i]; }
   ceedtd_eval(dim, &fp, CEEDTD_X(1), 1, rp, Q, q, &G, &v);
   s.p = v.v[0];
   for (int j = 0; j < dim; j++) { s.gp[j] = v.g[0][j]; }
   ceedtd_eval(dim, &fl, CEEDTD_X(1), 1, rl, Q, q, &G, &v);
   s.phi = v.v[0];
   for (int j = 0; j < dim; j++) { s.gphi[j] = v.g[0][j]; }
   ceedtd_eval(dim, &fl, CEEDTD_K(1), 1, rl, Q, q, &G, &v);
   s.kphi = v.v[0];

   // Metric G = J^{-T} J^{-1}, as in the CPU integrator
   double Gm[RLS_MAX_DIM][RLS_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++)
      {
         Gm[i][j] = 0.0;
         for (int k = 0; k < dim; k++) { Gm[i][j] += G.invJ[k][i]*G.invJ[k][j]; }
      }
   }

   RBVMSLSResidual r;
   if (jac)
   {
      RBVMSLSDirection d;
      ceedtd_eval(dim, &fu, CEEDTD_D(dim), dim, ru, Q, q, &G, &v);
      for (int i = 0; i < dim; i++)
      {
         d.k[i] = v.v[i];
         for (int j = 0; j < dim; j++) { d.gk[i][j] = v.g[i][j]; }
      }
      ceedtd_eval(dim, &fp, CEEDTD_D(1), 1, rp, Q, q, &G, &v);
      d.kp = v.v[0];
      for (int j = 0; j < dim; j++) { d.gkp[j] = v.g[0][j]; }
      ceedtd_eval(dim, &fl, CEEDTD_D(1), 1, rl, Q, q, &G, &v);
      d.kphi = v.v[0];
      for (int j = 0; j < dim; j++) { d.gkphi[j] = v.g[0][j]; }
      rbvmsls_jvp(&prm, Gm, f, s, d, r);
   }
   else
   {
      double cfl2;
      rbvmsls_residual(&prm, Gm, f, s, r, cfl2);
   }

   // Test
   int o = 0;
   double *ov, *og;
   double g1[1][CEEDTD_MAX_DIM];
   ceedtd_take_test(out, &o, 1, 1, ru, &ov, &og);
   ceedtd_write_test(dim, dim, Q, q, &G, &fu, ru, r.rv, r.rg, ov, og);
   ceedtd_take_test(out, &o, 1, 1, rp, &ov, &og);
   for (int j = 0; j < dim; j++) { g1[0][j] = r.qg[j]; }
   ceedtd_write_test(dim, 1, Q, q, &G, &fp, rp, &r.qv, g1, ov, og);
   ceedtd_take_test(out, &o, 1, 1, rl, &ov, &og);
   for (int j = 0; j < dim; j++) { g1[0][j] = r.lg[j]; }
   ceedtd_write_test(dim, 1, Q, q, &G, &fl, rl, &r.lv, g1, ov, og);
}

CEED_QFUNCTION(rbvmsls_res_qf)(void *ctx, const CeedInt Q,
                               const CeedScalar *const *in,
                               CeedScalar *const *out)
{
   const RBVMSLSCeedContext *c = (const RBVMSLSCeedContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { rbvmsls_ceed_point(c, Q, q, in, out, 0); }
   return 0;
}

CEED_QFUNCTION(rbvmsls_jac_qf)(void *ctx, const CeedInt Q,
                               const CeedScalar *const *in,
                               CeedScalar *const *out)
{
   const RBVMSLSCeedContext *c = (const RBVMSLSCeedContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { rbvmsls_ceed_point(c, Q, q, in, out, 1); }
   return 0;
}

#endif // RBVMS_LS_QF_RBVMS_LS_CEED_H
