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

/** @file timedep_qf.h
    QFunction helpers for the libCEED path of the time-dependent nonlinear
    forms, see ceed::TimeDepOperator (timedep.hpp).

    These functions are JIT-compiled by libCEED for GPU backends: plain C++,
    fixed-size arrays, only <math.h>.

    QFunction inputs, in this order (see ceed::TimeDepOperator):
    - "geo": geometry at the point, CEEDTD_GEO_SIZE(dim, hess) values:
      w*det(J); J^{-1} (dim x dim, row = reference direction); and if any
      Hessian is used: the map's second derivatives T_H (dim x nh, as
      ElementTransformation::Hessian(), zero where its Frobenius norm squared
      is <= 1e-10, as in FiniteElement::CalcPhysHessian), and the nh x nh
      matrix L that maps reference to physical Hessians.
    - "qc": the pointwise coefficients (if the integrator has any).
    - for every field s, in field order, the "stacked" field z_s with
      ceedtd_ncomp(vdim, jac, rational) components: the state x (vdim
      components), the rate k (vdim), in the Jacobian QFunction the direction
      d (vdim), and for a rational (NURBS) field the weight function W (1).
      Its inputs are: the value (EVAL_INTERP), the reference gradient
      (EVAL_GRAD, layout [direction][component][point]) and, if the field uses
      Hessians, the two Hessian parts hessA and hessB (see below).
    Outputs: for every field, the test value and/or test gradient (see
    ceedtd_take_test()); for a field tested with Hessians also the two
    Hessian parts (see ceedtd_take_test_hess() and ceedtd_write_test_hess()).

    The reference Hessian is delivered through two "Hessian bases" in
    EVAL_GRAD mode: hessA holds the symmetric components 0..dim-1, hessB the
    components dim..nh-1 (and zeros), in the ordering of
    FiniteElement::CalcHessian (2D: xx, xy, yy; 3D: xx, xy, xz, yy, yz, zz).

    Rational (NURBS) fields are interpolated with the polynomial B-spline
    basis from the weighted dofs w_a u_a; the quotient rule is applied here, in
    reference coordinates, before the map to physical coordinates. The library
    scales the dofs by w_a before and after the operator. */

#ifndef MFEM_CEED_TIMEDEP_QF_H
#define MFEM_CEED_TIMEDEP_QF_H

#ifndef CEED_RUNNING_JIT_PASS
#include <math.h>
#endif

#ifndef CEED_QFUNCTION_HELPER
#define CEED_QFUNCTION_HELPER static inline
#endif

#define CEEDTD_MAX_DIM 3
#define CEEDTD_MAX_NH 6
#define CEEDTD_MAX_COMP 4

/// Number of geometry values per point.
#define CEEDTD_GEO_SIZE(dim, hess) \
   (1 + (dim)*(dim) + ((hess) ? (dim)*((dim)*((dim)+1)/2) + \
                       ((dim)*((dim)+1)/2)*((dim)*((dim)+1)/2) : 0))

/** Header of every QFunction context of a time-dependent integrator. The
    library sets these members before each operator application. */
typedef struct
{
   double t;        ///< time
   double dt;       ///< time step
   int dim;         ///< space dimension
   int rational;    ///< bit s set: field s is rational (NURBS)
   int hess_geo;    ///< 1: geometry holds the Hessian map data
   int pad;
} CeedTDHeader;

/// Geometry at one point.
typedef struct
{
   double wdetJ;
   double invJ[CEEDTD_MAX_DIM][CEEDTD_MAX_DIM];
   double TH[CEEDTD_MAX_DIM][CEEDTD_MAX_NH];
   double L[CEEDTD_MAX_NH][CEEDTD_MAX_NH];
} CeedTDGeo;

/// Quantities of one field at one point (physical after ceedtd_eval_field).
typedef struct
{
   double v[CEEDTD_MAX_COMP];
   double g[CEEDTD_MAX_COMP][CEEDTD_MAX_DIM];
   double h[CEEDTD_MAX_COMP][CEEDTD_MAX_NH];
} CeedTDValues;

/// Inputs of one stacked field (see the file documentation).
typedef struct
{
   const double *v, *g, *ha, *hb;
   int nct;   ///< total number of stacked components
} CeedTDField;

/// Cursor over the QFunction inputs.
typedef struct
{
   const double *const *in;
   int i;
} CeedTDCursor;

/// Number of stacked components of a field with @a vdim components.
CEED_QFUNCTION_HELPER int ceedtd_ncomp(int vdim, int jac, int rational)
{
   return (jac ? 3 : 2)*vdim + (rational ? 1 : 0);
}

/// Component offsets of the stacked field: state, rate, direction.
#define CEEDTD_X(vdim) 0
#define CEEDTD_K(vdim) (vdim)
#define CEEDTD_D(vdim) (2*(vdim))

/// Take the inputs of the next stacked field.
CEED_QFUNCTION_HELPER void ceedtd_take_field(CeedTDCursor *c, int nct,
                                             int hess, CeedTDField *f)
{
   f->nct = nct;
   f->v = c->in[c->i++];
   f->g = c->in[c->i++];
   f->ha = hess ? c->in[c->i++] : 0;
   f->hb = hess ? c->in[c->i++] : 0;
}

/** Take the next test outputs of a field: the value output exists if
    @a value is set, or if the field is @a rational and @a grad is set. */
CEED_QFUNCTION_HELPER void ceedtd_take_test(double *const *out, int *o,
                                            int value, int grad, int rational,
                                            double **ov, double **og)
{
   *ov = (value || (rational && grad)) ? out[(*o)++] : 0;
   *og = grad ? out[(*o)++] : 0;
}

/// Index pair (i,j) of the symmetric Hessian component h.
CEED_QFUNCTION_HELPER void ceedtd_hpair(int dim, int h, int *i, int *j)
{
   if (dim == 2)
   {
      const int I[3] = {0, 0, 1}, J[3] = {0, 1, 1};
      *i = I[h]; *j = J[h];
   }
   else
   {
      const int I[6] = {0, 0, 0, 1, 1, 2}, J[6] = {0, 1, 2, 1, 2, 2};
      *i = I[h]; *j = J[h];
   }
}

/// Read the geometry at point q.
CEED_QFUNCTION_HELPER void ceedtd_geo(int dim, int hess, const double *geo,
                                      int Q, int q, CeedTDGeo *G)
{
   const int nh = (dim*(dim+1))/2;
   int o = 0;
   G->wdetJ = geo[(o++)*Q + q];
   for (int r = 0; r < dim; r++)
   {
      for (int c = 0; c < dim; c++) { G->invJ[r][c] = geo[(o++)*Q + q]; }
   }
   if (!hess) { return; }
   for (int d = 0; d < dim; d++)
   {
      for (int h = 0; h < nh; h++) { G->TH[d][h] = geo[(o++)*Q + q]; }
   }
   for (int r = 0; r < nh; r++)
   {
      for (int s = 0; s < nh; s++) { G->L[r][s] = geo[(o++)*Q + q]; }
   }
}

/** Read the reference quantities of components c0..c0+nc-1 of a stacked
    field at point q. */
CEED_QFUNCTION_HELPER void ceedtd_read(int dim, const CeedTDField *f, int c0,
                                       int nc, int Q, int q, CeedTDValues *u)
{
   const int nh = (dim*(dim+1))/2, nct = f->nct;
   for (int c = 0; c < nc; c++)
   {
      const int cc = c0 + c;
      u->v[c] = f->v[cc*Q + q];
      for (int r = 0; r < dim; r++)
      {
         u->g[c][r] = f->g[(r*nct + cc)*Q + q];
      }
      for (int h = 0; h < nh; h++)
      {
         if (!f->ha) { u->h[c][h] = 0.0; continue; }
         u->h[c][h] = (h < dim) ? f->ha[(h*nct + cc)*Q + q]
                      : f->hb[((h - dim)*nct + cc)*Q + q];
      }
   }
}

/** Quotient rule u = U/W in reference coordinates, for value, gradient and
    (if @a hess) Hessian, given the weight function quantities @a W. */
CEED_QFUNCTION_HELPER void ceedtd_rational(int dim, int nc, int hess,
                                           const CeedTDValues *W,
                                           CeedTDValues *u)
{
   const int nh = (dim*(dim+1))/2;
   const double w = W->v[0];
   for (int c = 0; c < nc; c++)
   {
      u->v[c] /= w;
      for (int r = 0; r < dim; r++)
      {
         u->g[c][r] = (u->g[c][r] - u->v[c]*W->g[0][r])/w;
      }
      if (!hess) { continue; }
      for (int h = 0; h < nh; h++)
      {
         int i, j;
         ceedtd_hpair(dim, h, &i, &j);
         u->h[c][h] = (u->h[c][h] - u->g[c][i]*W->g[0][j]
                       - u->g[c][j]*W->g[0][i] - u->v[c]*W->h[0][h])/w;
      }
   }
}

/** Map reference gradients and Hessians to physical coordinates, as
    FiniteElement::CalcPhysDShape and CalcPhysHessian. */
CEED_QFUNCTION_HELPER void ceedtd_to_physical(int dim, int nc, int hess,
                                              const CeedTDGeo *G,
                                              CeedTDValues *u)
{
   const int nh = (dim*(dim+1))/2;
   for (int c = 0; c < nc; c++)
   {
      double g[CEEDTD_MAX_DIM];
      for (int d = 0; d < dim; d++)
      {
         g[d] = 0.0;
         for (int r = 0; r < dim; r++) { g[d] += u->g[c][r]*G->invJ[r][d]; }
      }
      for (int d = 0; d < dim; d++) { u->g[c][d] = g[d]; }
      if (!hess) { continue; }
      double h[CEEDTD_MAX_NH];
      for (int r = 0; r < nh; r++)
      {
         h[r] = u->h[c][r];
         for (int d = 0; d < dim; d++) { h[r] -= g[d]*G->TH[d][r]; }
      }
      for (int s = 0; s < nh; s++)
      {
         double v = 0.0;
         for (int r = 0; r < nh; r++) { v += h[r]*G->L[r][s]; }
         u->h[c][s] = v;
      }
   }
}

/** Evaluate the physical value, gradient and Hessian of components
    c0..c0+nc-1 of a stacked field at point q. If @a rational, the last
    stacked component is the weight function W. */
CEED_QFUNCTION_HELPER void ceedtd_eval(int dim, const CeedTDField *f, int c0,
                                       int nc, int rational, int Q, int q,
                                       const CeedTDGeo *G, CeedTDValues *u)
{
   const int hess = (f->ha != 0);
   ceedtd_read(dim, f, c0, nc, Q, q, u);
   if (rational)
   {
      CeedTDValues w;
      ceedtd_read(dim, f, f->nct - 1, 1, Q, q, &w);
      ceedtd_rational(dim, nc, hess, &w, u);
   }
   ceedtd_to_physical(dim, nc, hess, G, u);
}

/** Write the test coefficients of a field at point q: @a rv multiplies the
    test function, @a rg its physical gradient (either may be null). @a f is
    the stacked input of the field (for the weight W of a rational field). The
    weight w*det(J) is applied here. @a ov and @a og are the outputs, see
    ceedtd_take_test(); for a rational field with a gradient test the value
    output is always present. */
CEED_QFUNCTION_HELPER void ceedtd_write_test(int dim, int nc, int Q, int q,
                                             const CeedTDGeo *G,
                                             const CeedTDField *f,
                                             int rational,
                                             const double *rv,
                                             const double rg[][CEEDTD_MAX_DIM],
                                             double *ov, double *og)
{
   CeedTDValues w;
   const CeedTDField *W = rational ? f : 0;
   if (W) { ceedtd_read(dim, f, f->nct - 1, 1, Q, q, &w); }
   for (int c = 0; c < nc; c++)
   {
      double gr[CEEDTD_MAX_DIM];
      for (int r = 0; r < dim; r++)
      {
         gr[r] = 0.0;
         if (rg) { for (int d = 0; d < dim; d++) { gr[r] += G->invJ[r][d]*rg[c][d]; } }
      }
      double v = rv ? rv[c] : 0.0;
      if (W)
      {
         const double iw = 1.0/w.v[0];
         for (int r = 0; r < dim; r++)
         {
            v -= gr[r]*w.g[0][r]*iw;
            gr[r] *= iw;
         }
         v *= iw;
         // v = rv/W - (gr.gradW)/W^2, written as (rv - gr.gradW/W)/W
      }
      if (ov) { ov[c*Q + q] = G->wdetJ*v; }
      if (og)
      {
         for (int r = 0; r < dim; r++) { og[(r*nc + c)*Q + q] = G->wdetJ*gr[r]; }
      }
   }
}

/** Take the next test outputs of a field that may be tested with Hessians
    (TimeDepIntegratorInfo::test_hess): value (if @a value, or if the field is
    @a rational and has a gradient output), gradient (if @a grad or @a hess),
    and the Hessian parts A and B (if @a hess). Without @a hess this is
    ceedtd_take_test(). */
CEED_QFUNCTION_HELPER void ceedtd_take_test_hess(double *const *out, int *o,
                                                 int value, int grad,
                                                 int hess, int rational,
                                                 double **ov, double **og,
                                                 double **oha, double **ohb)
{
   const int g = grad || hess;
   *ov = (value || (rational && g)) ? out[(*o)++] : 0;
   *og = g ? out[(*o)++] : 0;
   *oha = hess ? out[(*o)++] : 0;
   *ohb = hess ? out[(*o)++] : 0;
}

/** Write the test coefficients of a field at point q, including a Hessian
    test: @a rv multiplies the test function, @a rg its physical gradient and
    @a rh its physical Hessian, in the symmetric ordering of
    FiniteElement::CalcPhysHessian (e.g. a Laplacian test has rh = r on the
    diagonal components and 0 elsewhere); any of them may be null. This is
    the transpose of ceedtd_eval(): the map from reference to physical
    Hessians (including the geometry term T_H) and, for a @a rational field,
    the quotient rule. The weight w*det(J) is applied here. The outputs come
    from ceedtd_take_test_hess() (@a og must exist if @a rh is given, and
    @a ov for a rational field). */
CEED_QFUNCTION_HELPER void ceedtd_write_test_hess(
   int dim, int nc, int Q, int q, const CeedTDGeo *G, const CeedTDField *f,
   int rational, const double *rv, const double rg[][CEEDTD_MAX_DIM],
   const double rh[][CEEDTD_MAX_NH], double *ov, double *og, double *oha,
   double *ohb)
{
   const int nh = (dim*(dim+1))/2;
   CeedTDValues w;
   if (rational) { ceedtd_read(dim, f, f->nct - 1, 1, Q, q, &w); }
   for (int c = 0; c < nc; c++)
   {
      // Coefficients of the reference Hessian (a) and of the physical
      // gradient (gp) of the (rational) test function
      double a[CEEDTD_MAX_NH], gp[CEEDTD_MAX_DIM];
      for (int r = 0; r < nh; r++)
      {
         a[r] = 0.0;
         if (rh) { for (int s = 0; s < nh; s++) { a[r] += G->L[r][s]*rh[c][s]; } }
      }
      for (int d = 0; d < dim; d++)
      {
         gp[d] = rg ? rg[c][d] : 0.0;
         for (int r = 0; r < nh; r++) { gp[d] -= a[r]*G->TH[d][r]; }
      }
      // Coefficient of the reference gradient
      double gr[CEEDTD_MAX_DIM];
      for (int r = 0; r < dim; r++)
      {
         gr[r] = 0.0;
         for (int d = 0; d < dim; d++) { gr[r] += G->invJ[r][d]*gp[d]; }
      }
      double v = rv ? rv[c] : 0.0;
      if (rational)
      {
         // Transpose of the quotient rule of ceedtd_rational()
         const double iw = 1.0/w.v[0];
         for (int h = 0; h < nh; h++)
         {
            int i, j;
            ceedtd_hpair(dim, h, &i, &j);
            gr[i] -= a[h]*w.g[0][j]*iw;
            gr[j] -= a[h]*w.g[0][i]*iw;
            v -= a[h]*w.h[0][h]*iw;
            a[h] *= iw;
         }
         for (int r = 0; r < dim; r++)
         {
            v -= gr[r]*w.g[0][r]*iw;
            gr[r] *= iw;
         }
         v *= iw;
      }
      if (ov) { ov[c*Q + q] = G->wdetJ*v; }
      if (og)
      {
         for (int r = 0; r < dim; r++) { og[(r*nc + c)*Q + q] = G->wdetJ*gr[r]; }
      }
      if (oha && ohb)
      {
         for (int r = 0; r < dim; r++)
         {
            oha[(r*nc + c)*Q + q] = G->wdetJ*a[r];
            ohb[(r*nc + c)*Q + q] = (dim + r < nh) ? G->wdetJ*a[dim + r] : 0.0;
         }
      }
   }
}

#endif // MFEM_CEED_TIMEDEP_QF_H
