// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

/** @file qf_rbvms_ls_hdiv_ceed.h
    libCEED QFunctions of the interior rbvms-ls-hdiv integrator (residual and
    Jacobian action), see RBVMS_HDiv::RBVMSIntegrator::GetCeedInfo(). They
    only map the stacked field data of fem/ceed/interface/timedep_qf.h (H(div)
    velocity with the contravariant Piola map, NURBS pressure and level set)
    to the pointwise functions of qf_rbvms_ls_hdiv.h, which hold the physics
    (shared with the CPU integrator).

    Inputs: geo (with the Piola data), qc (force, dim values), the stacked
    H(div) velocity field (packed: value and reference derivatives), the
    stacked pressure and level-set fields (value, gradient). Outputs: packed
    test value and gradient of the velocity, test value of the pressure, test
    value and gradient of the level set. In 2D these are 9 inputs and 6
    outputs; in 3D 10 and 7, above the 16 fields of libCEED 1.1.2. */

#ifndef RBVMS_LS_QF_RBVMS_LS_HDIV_CEED_H
#define RBVMS_LS_QF_RBVMS_LS_HDIV_CEED_H

#include <ceed/types.h>
#include "qf_rbvms_ls_hdiv.h"
#include "../fem/ceed/interface/timedep_qf.h"

/// QFunction context: library header followed by the parameters.
typedef struct
{
   CeedTDHeader hdr;
   LSHParams prm;   ///< dt and dim are taken from hdr
} LSHCeedContext;

/// Evaluate the residual (jac = 0) or the Jacobian action (jac = 1) at q.
CEED_QFUNCTION_HELPER void lsh_ceed_point(const LSHCeedContext *ctx,
                                          int Q, int q,
                                          const CeedScalar *const *in,
                                          CeedScalar *const *out, int jac)
{
   const int dim = ctx->hdr.dim;
   LSHParams prm = ctx->prm;
   prm.dt = ctx->hdr.dt;
   prm.dim = dim;

   CeedTDCursor c; c.in = in; c.i = 0;
   const CeedScalar *geo = in[c.i++];
   const CeedScalar *qc = in[c.i++];
   CeedTDGeo G;
   ceedtd_geo(dim, ctx->hdr.hess_geo, geo, Q, q, &G);
   CeedTDPiola P;
   ceedtd_piola(dim, (ctx->hdr.piola >> 1) & 1, geo,
                CEEDTD_GEO_SIZE(dim, ctx->hdr.hess_geo), Q, q, &G, &P);
   double f[LSH_MAX_DIM];
   for (int i = 0; i < dim; i++) { f[i] = qc[i*Q + q]; }

   const int ratp = (ctx->hdr.rational >> 1) & 1;
   const int ratl = (ctx->hdr.rational >> 2) & 1;
   CeedTDHdivField fu;
   CeedTDField fp, fl;
   ceedtd_take_hdiv_field(&c, dim, ceedtd_ncomp(1, jac, 0), 0, &fu);
   ceedtd_take_field(&c, ceedtd_ncomp(1, jac, ratp), 0, &fp);
   ceedtd_take_field(&c, ceedtd_ncomp(1, jac, ratl), 0, &fl);

   // State; the divergence is the trace of the gradient
   LSHPoint s;
   CeedTDValues v;
   ceedtd_eval_hdiv(dim, &fu, CEEDTD_X(1), Q, q, &G, &P, &v);
   s.divu = 0.0;
   for (int i = 0; i < dim; i++)
   {
      s.u[i] = v.v[i];
      for (int j = 0; j < dim; j++) { s.gu[i][j] = v.g[i][j]; }
      s.divu += v.g[i][i];
   }
   ceedtd_eval_hdiv(dim, &fu, CEEDTD_K(1), Q, q, &G, &P, &v);
   for (int i = 0; i < dim; i++) { s.k[i] = v.v[i]; }
   ceedtd_eval(dim, &fp, CEEDTD_X(1), 1, ratp, Q, q, &G, &v);
   s.p = v.v[0];
   for (int j = 0; j < dim; j++) { s.gp[j] = v.g[0][j]; }
   ceedtd_eval(dim, &fl, CEEDTD_X(1), 1, ratl, Q, q, &G, &v);
   s.phi = v.v[0];
   for (int j = 0; j < dim; j++) { s.gphi[j] = v.g[0][j]; }
   ceedtd_eval(dim, &fl, CEEDTD_K(1), 1, ratl, Q, q, &G, &v);
   s.kphi = v.v[0];

   // Metric G = J^{-T} J^{-1}, as in the CPU integrator
   double Gm[LSH_MAX_DIM][LSH_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++)
      {
         Gm[i][j] = 0.0;
         for (int k = 0; k < dim; k++) { Gm[i][j] += G.invJ[k][i]*G.invJ[k][j]; }
      }
   }

   LSHResidual r;
   if (jac)
   {
      LSHDirection d;
      ceedtd_eval_hdiv(dim, &fu, CEEDTD_D(1), Q, q, &G, &P, &v);
      d.divk = 0.0;
      for (int i = 0; i < dim; i++)
      {
         d.k[i] = v.v[i];
         for (int j = 0; j < dim; j++) { d.gk[i][j] = v.g[i][j]; }
         d.divk += v.g[i][i];
      }
      ceedtd_eval(dim, &fp, CEEDTD_D(1), 1, ratp, Q, q, &G, &v);
      d.kp = v.v[0];
      for (int j = 0; j < dim; j++) { d.gkp[j] = v.g[0][j]; }
      ceedtd_eval(dim, &fl, CEEDTD_D(1), 1, ratl, Q, q, &G, &v);
      d.kphi = v.v[0];
      for (int j = 0; j < dim; j++) { d.gkphi[j] = v.g[0][j]; }
      lsh_jvp(&prm, Gm, f, s, d, LSH_FLOW | LSH_LS, r);
   }
   else
   {
      lsh_residual(&prm, Gm, f, s, LSH_FLOW | LSH_LS, r);
   }

   // Test; the coefficient of div w goes to the diagonal of the gradient
   double rg[LSH_MAX_DIM][CEEDTD_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++) { rg[i][j] = r.rg[i][j]; }
      rg[i][i] += r.rdiv;
   }
   int o = 0;
   double *ov, *og[CEEDTD_MAX_DIM];
   ceedtd_take_hdiv_test(out, &o, dim, 1, 1, &ov, og);
   ceedtd_write_test_hdiv(dim, Q, q, &G, &P, r.rv, rg, ov, og);
   double *pv, *pg;
   ceedtd_take_test(out, &o, 1, 0, ratp, &pv, &pg);
   ceedtd_write_test(dim, 1, Q, q, &G, &fp, ratp, &r.qv, 0, pv, pg);
   double *lv, *lg;
   double g1[1][CEEDTD_MAX_DIM];
   for (int j = 0; j < dim; j++) { g1[0][j] = r.lg[j]; }
   ceedtd_take_test(out, &o, 1, 1, ratl, &lv, &lg);
   ceedtd_write_test(dim, 1, Q, q, &G, &fl, ratl, &r.lv, g1, lv, lg);
}

CEED_QFUNCTION(lsh_res_qf)(void *ctx, const CeedInt Q,
                           const CeedScalar *const *in,
                           CeedScalar *const *out)
{
   const LSHCeedContext *c = (const LSHCeedContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { lsh_ceed_point(c, Q, q, in, out, 0); }
   return 0;
}

CEED_QFUNCTION(lsh_jac_qf)(void *ctx, const CeedInt Q,
                           const CeedScalar *const *in,
                           CeedScalar *const *out)
{
   const LSHCeedContext *c = (const LSHCeedContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { lsh_ceed_point(c, Q, q, in, out, 1); }
   return 0;
}

#endif // RBVMS_LS_QF_RBVMS_LS_HDIV_CEED_H
