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

/** @file qf_rbvms_ceed.h
    libCEED QFunctions of the interior RBVMS integrator (residual and Jacobian
    action), see RBVMSIntegrator::GetCeedInfo(). They only map the stacked
    field data of fem/ceed/interface/timedep_qf.h to the pointwise functions
    of qf_rbvms.h, which hold the physics (shared with the CPU integrator).

    Inputs: geo, qc (rho, mu, force[dim]), the stacked velocity field (state,
    rate and, for the Jacobian, direction; Hessian inputs if ctx->prm.hess)
    and the stacked pressure field. Outputs: test value and gradient of the
    velocity and of the pressure. */

#ifndef MFEM_QF_RBVMS_CEED_H
#define MFEM_QF_RBVMS_CEED_H

#include <ceed/types.h>
#include "qf_rbvms.h"
#include "../../../fem/ceed/interface/timedep_qf.h"

/// QFunction context: library header followed by the RBVMS parameters.
typedef struct
{
   CeedTDHeader hdr;
   RBVMSParams prm;   ///< dim, hess and jac are used; t, dt from hdr
} RBVMSCeedContext;

/// Evaluate the residual (jac = 0) or the Jacobian action (jac = 1) at q.
CEED_QFUNCTION_HELPER void rbvms_ceed_point(const RBVMSCeedContext *ctx,
                                            int Q, int q,
                                            const CeedScalar *const *in,
                                            CeedScalar *const *out, int jac)
{
   const int dim = ctx->hdr.dim, nh = (dim*(dim+1))/2;
   const int hess = ctx->prm.hess;
   RBVMSParams prm = ctx->prm;
   prm.t = ctx->hdr.t;
   prm.dt = ctx->hdr.dt;
   prm.dim = dim;

   CeedTDCursor c; c.in = in; c.i = 0;
   const CeedScalar *geo = in[c.i++];
   const CeedScalar *qc = in[c.i++];
   CeedTDGeo G;
   ceedtd_geo(dim, ctx->hdr.hess_geo, geo, Q, q, &G);
   prm.rho = qc[q];
   prm.mu = qc[Q + q];
   double f[RBVMS_MAX_DIM];
   for (int i = 0; i < dim; i++) { f[i] = qc[(2 + i)*Q + q]; }

   const int ratu = ctx->hdr.rational & 1, ratp = (ctx->hdr.rational >> 1) & 1;
   CeedTDField fu, fp;
   ceedtd_take_field(&c, ceedtd_ncomp(dim, jac, ratu), hess, &fu);
   ceedtd_take_field(&c, ceedtd_ncomp(1, jac, ratp), 0, &fp);

   // State
   RBVMSPoint s;
   CeedTDValues v;
   ceedtd_eval(dim, &fu, CEEDTD_X(dim), dim, ratu, Q, q, &G, &v);
   for (int i = 0; i < dim; i++)
   {
      s.u[i] = v.v[i];
      for (int j = 0; j < dim; j++) { s.gu[i][j] = v.g[i][j]; }
      for (int h = 0; h < nh; h++) { s.hu[i][h] = hess ? v.h[i][h] : 0.0; }
   }
   ceedtd_eval(dim, &fu, CEEDTD_K(dim), dim, ratu, Q, q, &G, &v);
   for (int i = 0; i < dim; i++) { s.k[i] = v.v[i]; }
   ceedtd_eval(dim, &fp, CEEDTD_X(1), 1, ratp, Q, q, &G, &v);
   s.p = v.v[0];
   for (int j = 0; j < dim; j++) { s.gp[j] = v.g[0][j]; }

   // Metric G = J^{-T} J^{-1}, as in the CPU integrator
   double Gm[RBVMS_MAX_DIM][RBVMS_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++)
      {
         Gm[i][j] = 0.0;
         for (int k = 0; k < dim; k++) { Gm[i][j] += G.invJ[k][i]*G.invJ[k][j]; }
      }
   }

   RBVMSResidual r;
   if (jac)
   {
      RBVMSDirection d;
      ceedtd_eval(dim, &fu, CEEDTD_D(dim), dim, ratu, Q, q, &G, &v);
      for (int i = 0; i < dim; i++)
      {
         d.k[i] = v.v[i];
         for (int j = 0; j < dim; j++) { d.gk[i][j] = v.g[i][j]; }
         for (int h = 0; h < nh; h++) { d.hk[i][h] = hess ? v.h[i][h] : 0.0; }
      }
      ceedtd_eval(dim, &fp, CEEDTD_D(1), 1, ratp, Q, q, &G, &v);
      d.kp = v.v[0];
      for (int j = 0; j < dim; j++) { d.gkp[j] = v.g[0][j]; }
      rbvms_jvp(&prm, Gm, f, s, d, r);
   }
   else
   {
      double cfl2;
      rbvms_residual(&prm, Gm, f, s, r, cfl2);
   }

   // Test
   int o = 0;
   double *ov, *og;
   ceedtd_take_test(out, &o, 1, 1, ratu, &ov, &og);
   ceedtd_write_test(dim, dim, Q, q, &G, &fu, ratu, r.rv, r.rg, ov, og);
   ceedtd_take_test(out, &o, 1, 1, ratp, &ov, &og);
   double qg[1][CEEDTD_MAX_DIM];
   for (int j = 0; j < dim; j++) { qg[0][j] = r.qg[j]; }
   ceedtd_write_test(dim, 1, Q, q, &G, &fp, ratp, &r.qv, qg, ov, og);
}

CEED_QFUNCTION(rbvms_res_qf)(void *ctx, const CeedInt Q,
                             const CeedScalar *const *in,
                             CeedScalar *const *out)
{
   const RBVMSCeedContext *c = (const RBVMSCeedContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { rbvms_ceed_point(c, Q, q, in, out, 0); }
   return 0;
}

CEED_QFUNCTION(rbvms_jac_qf)(void *ctx, const CeedInt Q,
                             const CeedScalar *const *in,
                             CeedScalar *const *out)
{
   const RBVMSCeedContext *c = (const RBVMSCeedContext *) ctx;
   for (CeedInt q = 0; q < Q; q++) { rbvms_ceed_point(c, Q, q, in, out, 1); }
   return 0;
}

#endif // MFEM_QF_RBVMS_CEED_H
