// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

/** @file qf_rbvms_hdiv_ceed.h
    libCEED QFunctions of the interior rbvms-hdiv integrator (residual and
    Jacobian action), see RBVMSIntegrator::GetCeedInfo(). They only map the
    stacked field data of fem/ceed/interface/timedep_qf.h (H(div) velocity
    with the contravariant Piola map, NURBS pressure) to the pointwise
    functions of qf_rbvms_hdiv.h, which hold the physics (shared with the CPU
    integrator).

    Inputs: geo (with the Piola data), qc (force, dim values), the stacked
    H(div) velocity field (packed: value, reference derivatives and, if
    prm.hess, second derivatives) and the stacked pressure field (value,
    gradient). Outputs: packed test value and gradient of the velocity and
    test value of the pressure. */

#ifndef RBVMS_QF_RBVMS_HDIV_CEED_H
#define RBVMS_QF_RBVMS_HDIV_CEED_H

#include <ceed/types.h>
#include "qf_rbvms_hdiv.h"
#include "../fem/ceed/interface/timedep_qf.h"

/// QFunction context: library header followed by the parameters.
typedef struct
{
   CeedTDHeader hdr;
   HdivParams prm;   ///< dt and dim are taken from hdr
} HdivCeedContext;

/// Evaluate the residual (jac = 0) or the Jacobian action (jac = 1) at q.
CEED_QFUNCTION_HELPER void hdiv_ceed_point(const HdivCeedContext *ctx,
                                           int Q, int q,
                                           const CeedScalar *const *in,
                                           CeedScalar *const *out, int jac)
{
   const int dim = ctx->hdr.dim, nh = (dim*(dim+1))/2;
   HdivParams prm = ctx->prm;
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
   double f[HDIV_MAX_DIM];
   for (int i = 0; i < dim; i++) { f[i] = qc[i*Q + q]; }

   const int ratp = (ctx->hdr.rational >> 1) & 1;
   CeedTDHdivField fu;
   CeedTDField fp;
   ceedtd_take_hdiv_field(&c, dim, ceedtd_ncomp(1, jac, 0), prm.hess, &fu);
   ceedtd_take_field(&c, ceedtd_ncomp(1, jac, ratp), 0, &fp);

   // State
   HdivPoint s;
   CeedTDValues v;
   ceedtd_eval_hdiv(dim, &fu, CEEDTD_X(1), Q, q, &G, &P, &v);
   for (int i = 0; i < dim; i++)
   {
      s.u[i] = v.v[i];
      for (int j = 0; j < dim; j++) { s.gu[i][j] = v.g[i][j]; }
      for (int h = 0; h < nh; h++) { s.hu[i][h] = prm.hess ? v.h[i][h] : 0.0; }
   }
   ceedtd_eval_hdiv(dim, &fu, CEEDTD_K(1), Q, q, &G, &P, &v);
   for (int i = 0; i < dim; i++) { s.k[i] = v.v[i]; }
   ceedtd_eval(dim, &fp, CEEDTD_X(1), 1, ratp, Q, q, &G, &v);
   s.p = v.v[0];
   for (int j = 0; j < dim; j++) { s.gp[j] = v.g[0][j]; }

   // Metric G = J^{-T} J^{-1}, as in the CPU integrator
   double Gm[HDIV_MAX_DIM][HDIV_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++)
      {
         Gm[i][j] = 0.0;
         for (int k = 0; k < dim; k++) { Gm[i][j] += G.invJ[k][i]*G.invJ[k][j]; }
      }
   }

   HdivResidual r;
   if (jac)
   {
      HdivDirection d;
      ceedtd_eval_hdiv(dim, &fu, CEEDTD_D(1), Q, q, &G, &P, &v);
      for (int i = 0; i < dim; i++)
      {
         d.k[i] = v.v[i];
         for (int j = 0; j < dim; j++) { d.gk[i][j] = v.g[i][j]; }
         for (int h = 0; h < nh; h++) { d.hk[i][h] = prm.hess ? v.h[i][h] : 0.0; }
      }
      ceedtd_eval(dim, &fp, CEEDTD_D(1), 1, ratp, Q, q, &G, &v);
      d.kp = v.v[0];
      for (int j = 0; j < dim; j++) { d.gkp[j] = v.g[0][j]; }
      hdiv_jvp(&prm, Gm, f, s, d, r);
   }
   else
   {
      double cfl2;
      hdiv_residual(&prm, Gm, f, s, r, cfl2);
   }

   // Test
   int o = 0;
   double *ov, *og[CEEDTD_MAX_DIM];
   ceedtd_take_hdiv_test(out, &o, dim, 1, 1, &ov, og);
   ceedtd_write_test_hdiv(dim, Q, q, &G, &P, r.rv, r.rg, ov, og);
   double *pv, *pg;
   ceedtd_take_test(out, &o, 1, 0, ratp, &pv, &pg);
   ceedtd_write_test(dim, 1, Q, q, &G, &fp, ratp, &r.qv, 0, pv, pg);
}

CEED_QFUNCTION(hdiv_res_qf)(void *ctx, const CeedInt Q,
                            const CeedScalar *const *in,
                            CeedScalar *const *out)
{
   const HdivCeedContext *c = (const HdivCeedContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { hdiv_ceed_point(c, Q, q, in, out, 0); }
   return 0;
}

CEED_QFUNCTION(hdiv_jac_qf)(void *ctx, const CeedInt Q,
                            const CeedScalar *const *in,
                            CeedScalar *const *out)
{
   const HdivCeedContext *c = (const HdivCeedContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { hdiv_ceed_point(c, Q, q, in, out, 1); }
   return 0;
}

#endif // RBVMS_QF_RBVMS_HDIV_CEED_H
