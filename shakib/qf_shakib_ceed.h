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

/** @file qf_shakib_ceed.h
    libCEED QFunctions of the constant-in-time slab (SlabConstIntegrator):
    residual and Jacobian action. They hold no physics: they map the stacked
    field data of fem/ceed/interface/timedep_qf.h to the point inputs of
    qf_shakib.h (Y, grad Y, Y_old), call shk_residual() -- the function of the
    CPU integrator -- and write the coefficients of the test value and test
    gradient of the four equations.

    Layout (SlabConstIntegrator::GetCeedInfo()):
    - inputs: geo; qc = the 4 entries J(i,k) (index 2i+k) of the element
      Jacobian dx/dxi at the point, evaluated on the host with
      ElementTransformation::Jacobian() exactly as the CPU integrator does;
      the stacked fields 0 (Y_1), 1 (Y_2, Y_3; vdim 2), 2 (Y_4), each with
      value and gradient.
    - the "state" of the stacked fields is the constrained state Y (the
      dependent components at constrained nodes replaced by phi), the "rate"
      is the old state Y_old = x - dt k at the nodes: both are produced by the
      integrator's L-vector map (TimeDepIntegratorInfo::map_state), as the CPU
      integrator's Gather() does at the element nodes.
    - the Jacobian: at SetLinearizationPoint() the linearization QFunction
      stores dt D per point (TimeDepIntegratorInfo::n_qdata = 144), with D =
      d(rv, rg)/d(Y, grad Y) the 12 x 12 tangent of shk_tangent() -- the CPU
      integrator's tangent; the Jacobian QFunction applies it to the
      direction S d (map_dir). Recomputing D in every Jacobian action (12
      dual passes per point) costs ~1600 assembled-matrix products.
    - outputs: test value and test gradient of fields 0, 1, 2. */

#ifndef MFEM_QF_SHAKIB_CEED_H
#define MFEM_QF_SHAKIB_CEED_H

#include <ceed/types.h>
#include "qf_shakib.h"
#include "../fem/ceed/interface/timedep_qf.h"

/// QFunction context: library header followed by the Shakib parameters.
typedef struct
{
   CeedTDHeader hdr;
   ShkParams prm;    ///< dt is taken from hdr (as Pl.dt = dt on the CPU)
} ShkCeedContext;

/// Number of stored values per point: the tangent dt*D (12 x 12).
#define SHK_CEED_NQD (SHK_NIN*SHK_NIN)

/** Read the point inputs: geometry, state Y and grad Y, old state, and (if
    @a jac) the direction (value, gradient). @a lin: inputs of the
    linearization/Jacobian QFunctions (stacked with the direction). */
CEED_QFUNCTION_HELPER void shk_ceed_inputs(const ShkCeedContext *ctx, int Q,
                                           int q, const CeedScalar *const *in,
                                           int lin, int jac, CeedTDGeo *Gc,
                                           ShkGeom *G, CeedTDField fld[3],
                                           double Y[4], double gY[4][2],
                                           double Yold[4], double din[SHK_NIN])
{
   const int dim = 2;
   CeedTDCursor c; c.in = in; c.i = 0;
   const CeedScalar *geo = in[c.i++];
   const CeedScalar *qc = in[c.i++];
   ceedtd_geo(dim, 0, geo, Q, q, Gc);
   double J[2][2];
   for (int i = 0; i < 2; i++)
   {
      for (int k = 0; k < 2; k++) { J[i][k] = qc[(2*i + k)*Q + q]; }
   }
   shk_geom(J, G);
   const int vd[3] = {1, 2, 1}, c0[3] = {0, 1, 3};
   for (int f = 0; f < 3; f++)
   {
      ceedtd_take_field(&c, ceedtd_ncomp(vd[f], lin, 0), 0, &fld[f]);
   }
   for (int f = 0; f < 3; f++)
   {
      CeedTDValues v;
      ceedtd_eval(dim, &fld[f], CEEDTD_X(vd[f]), vd[f], 0, Q, q, Gc, &v);
      for (int m = 0; m < vd[f]; m++)
      {
         Y[c0[f] + m] = v.v[m];
         gY[c0[f] + m][0] = v.g[m][0];
         gY[c0[f] + m][1] = v.g[m][1];
      }
      // the "rate" holds the old state (map_state)
      ceedtd_read(dim, &fld[f], CEEDTD_K(vd[f]), vd[f], Q, q, &v);
      for (int m = 0; m < vd[f]; m++) { Yold[c0[f] + m] = v.v[m]; }
      if (jac)
      {
         ceedtd_eval(dim, &fld[f], CEEDTD_D(vd[f]), vd[f], 0, Q, q, Gc, &v);
         for (int m = 0; m < vd[f]; m++)
         {
            // input order of the tangent: Y_c (c), then grad Y_c (4 + 2c + j)
            din[c0[f] + m] = v.v[m];
            din[4 + 2*(c0[f] + m)] = v.g[m][0];
            din[4 + 2*(c0[f] + m) + 1] = v.g[m][1];
         }
      }
   }
}

/// Write the test coefficients (rv, rg) of the three fields at point q.
CEED_QFUNCTION_HELPER void shk_ceed_write(int Q, int q, const CeedTDGeo *Gc,
                                          const CeedTDField fld[3],
                                          const double rv[4],
                                          const double rg[4][2],
                                          CeedScalar *const *out)
{
   const int vd[3] = {1, 2, 1}, c0[3] = {0, 1, 3};
   int oi = 0;
   for (int f = 0; f < 3; f++)
   {
      double *ov, *og;
      ceedtd_take_test(out, &oi, 1, 1, 0, &ov, &og);
      double tv[2], tg[2][CEEDTD_MAX_DIM];
      for (int m = 0; m < vd[f]; m++)
      {
         tv[m] = rv[c0[f] + m];
         tg[m][0] = rg[c0[f] + m][0];
         tg[m][1] = rg[c0[f] + m][1];
         tg[m][2] = 0.0;
      }
      ceedtd_write_test(2, vd[f], Q, q, Gc, &fld[f], 0, tv, tg, ov, og);
   }
}

/// Residual of the slab at every point.
CEED_QFUNCTION(shakib_res_qf)(void *ctx, const CeedInt Q,
                              const CeedScalar *const *in,
                              CeedScalar *const *out)
{
   const ShkCeedContext *c = (const ShkCeedContext *) ctx;
   ShkParams prm = c->prm;
   prm.dt = c->hdr.dt;
   for (CeedInt q = 0; q < Q; q++)
   {
      CeedTDGeo Gc; ShkGeom G; CeedTDField fld[3];
      double Y[4], gY[4][2], Yold[4], din[SHK_NIN], rv[4], rg[4][2];
      shk_ceed_inputs(c, Q, q, in, 0, 0, &Gc, &G, fld, Y, gY, Yold, din);
      if (!shk_residual(&prm, &G, Y, gY, Yold, rv, rg, (ShkDiag *) 0))
      {
         // as the CPU integrator: a non-finite residual (Newton reports it)
         const double nan = sqrt(-1.0);
         for (int k = 0; k < 4; k++) { rv[k] = rg[k][0] = rg[k][1] = nan; }
      }
      shk_ceed_write(Q, q, &Gc, fld, rv, rg, out);
   }
   return 0;
}

/** Linearization: the tangent dt*D, D = d(rv, rg)/d(Y, grad Y) of
    shk_tangent() -- the CPU integrator's tangent, one forward-mode pass per
    input -- stored per point (output "qd", entry 12 i + k at [(12 i + k) Q +
    q]); zero where shk_tangent() fails, as on the CPU. dR/dk = dt dR/dY:
    the state moves with dt*k. */
CEED_QFUNCTION(shakib_lin_qf)(void *ctx, const CeedInt Q,
                              const CeedScalar *const *in,
                              CeedScalar *const *out)
{
   const ShkCeedContext *c = (const ShkCeedContext *) ctx;
   ShkParams prm = c->prm;
   prm.dt = c->hdr.dt;
   double *qd = out[0];
   for (CeedInt q = 0; q < Q; q++)
   {
      CeedTDGeo Gc; ShkGeom G; CeedTDField fld[3];
      double Y[4], gY[4][2], Yold[4], din[SHK_NIN], rv[4], rg[4][2];
      double D[SHK_NIN][SHK_NIN];
      shk_ceed_inputs(c, Q, q, in, 1, 0, &Gc, &G, fld, Y, gY, Yold, din);
      const int ok = shk_tangent(&prm, &G, Y, gY, Yold, rv, rg, D,
                                 (ShkDiag *) 0);
      for (int i = 0; i < SHK_NIN; i++)
      {
         for (int k = 0; k < SHK_NIN; k++)
         {
            qd[(SHK_NIN*i + k)*Q + q] = ok ? prm.dt*D[i][k] : 0.0;
         }
      }
   }
   return 0;
}

/// Jacobian action: the stored tangent applied to the direction.
CEED_QFUNCTION(shakib_jac_qf)(void *ctx, const CeedInt Q,
                              const CeedScalar *const *in,
                              CeedScalar *const *out)
{
   const ShkCeedContext *c = (const ShkCeedContext *) ctx;
   // "qd" follows geo, qc and the 3 x 2 field inputs
   const CeedScalar *qd = in[8];
   for (CeedInt q = 0; q < Q; q++)
   {
      CeedTDGeo Gc; ShkGeom G; CeedTDField fld[3];
      double Y[4], gY[4][2], Yold[4], din[SHK_NIN], o[SHK_NIN];
      shk_ceed_inputs(c, Q, q, in, 1, 1, &Gc, &G, fld, Y, gY, Yold, din);
      for (int i = 0; i < SHK_NIN; i++)
      {
         o[i] = 0.0;
         for (int k = 0; k < SHK_NIN; k++) { o[i] += qd[(SHK_NIN*i + k)*Q + q]*din[k]; }
      }
      double rv[4], rg[4][2];
      for (int k = 0; k < 4; k++)
      {
         rv[k] = o[k];
         rg[k][0] = o[4 + 2*k];
         rg[k][1] = o[4 + 2*k + 1];
      }
      shk_ceed_write(Q, q, &Gc, fld, rv, rg, out);
   }
   return 0;
}

#endif // MFEM_QF_SHAKIB_CEED_H
