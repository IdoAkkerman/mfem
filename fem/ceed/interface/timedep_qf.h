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
    ceedtd_take_test()).

    H(div) fields (vector finite elements with the contravariant Piola map,
    e.g. NURBS_HDivFECollection) are stacked like scalar fields (the state,
    rate and direction coefficients), but their inputs are "packed": every
    input is in EVAL_GRAD mode with layout [reference component a][stacked
    component][point], i.e. it delivers all dim reference components of one
    quantity: the value v (input 0), the reference derivatives dv/dxi_b
    (inputs 1..dim) and, with Hessians, the second derivatives (inputs
    dim+1..dim+nh, in the ordering of FiniteElement::CalcHessian). Their
    outputs are packed the same way (layout [a][point]): the test value
    (output 0, present if the value or the gradient is tested) and, if the
    gradient is tested, the coefficients of dv/dxi_b (outputs 1..dim); see
    ceedtd_take_hdiv_field() and ceedtd_take_hdiv_test(). An H(div) field so
    costs 1 + dim (+ nh) inputs and up to 1 + dim outputs (libCEED 1.1.2
    allows 16 fields in total). The map u = J v / det(J) and its first and
    second derivatives, including the derivatives of J, are applied in the
    QFunction with the "Piola" geometry data that follows the geometry above
    (CEEDTD_PIOLA_SIZE values, present if CeedTDHeader::piola is set): 1/det(J);
    J (dim x dim, row = physical direction); the map's second derivatives
    (dim x nh, as ElementTransformation::Hessian(), not thresholded); and, if
    an H(div) field uses Hessians, the third derivatives (dim x n3, as
    ElementTransformation::ThirdDerivative()). This follows
    VectorFiniteElement::CalcPhysDVShape_RT() and CalcPhysVHessian_RT().

    The reference Hessian of a scalar field is delivered through two "Hessian
    bases" in EVAL_GRAD mode: hessA holds the symmetric components 0..dim-1, hessB the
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
#define CEEDTD_MAX_COMP 3

/// Number of geometry values per point.
#define CEEDTD_GEO_SIZE(dim, hess) \
   (1 + (dim)*(dim) + ((hess) ? (dim)*((dim)*((dim)+1)/2) + \
                       ((dim)*((dim)+1)/2)*((dim)*((dim)+1)/2) : 0))

/// Number of packed third derivatives (sorted triples) in dimension @a dim.
#define CEEDTD_N3(dim) (((dim)*((dim)+1)*((dim)+2))/6)

/** Number of Piola geometry values per point (after CEEDTD_GEO_SIZE), with
    @a second set if the third derivatives of the map are included. */
#define CEEDTD_PIOLA_SIZE(dim, second) \
   (1 + (dim)*(dim) + (dim)*((dim)*((dim)+1)/2) + \
    ((second) ? (dim)*CEEDTD_N3(dim) : 0))

/** Header of every QFunction context of a time-dependent integrator. The
    library sets these members before each operator application. */
typedef struct
{
   double t;        ///< time
   double dt;       ///< time step
   int dim;         ///< space dimension
   int rational;    ///< bit s set: field s is rational (NURBS)
   int hess_geo;    ///< 1: geometry holds the Hessian map data
   int piola;       ///< bit 0: Piola geometry data, bit 1: with third derivatives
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

// ---------------------------------------------------------------------------
// H(div) fields: contravariant Piola map
// ---------------------------------------------------------------------------

/// Piola geometry data at one point, and derived factors.
typedef struct
{
   double s;                                      ///< 1/det(J)
   double J[CEEDTD_MAX_DIM][CEEDTD_MAX_DIM];      ///< dx_i/dxi_a
   double dJ[CEEDTD_MAX_DIM][CEEDTD_MAX_DIM][CEEDTD_MAX_DIM]; ///< d2x_i/dxi_a dxi_b
   double g[CEEDTD_MAX_DIM];                      ///< d(ln det J)/dxi_b
   int second;                                    ///< 1: the data below is set
   double d3[CEEDTD_MAX_DIM][10];                 ///< packed d3x_i
   double dg[CEEDTD_MAX_DIM][CEEDTD_MAX_DIM];     ///< dg_b/dxi_c
   double C[CEEDTD_MAX_NH][CEEDTD_MAX_NH];        ///< reference to physical Hessian
   double Gam[CEEDTD_MAX_DIM][CEEDTD_MAX_NH];     ///< J^{-1} d2x
} CeedTDPiola;

/// Packed inputs of one stacked H(div) field (see the file documentation).
typedef struct
{
   const double *v;                    ///< values
   const double *g[CEEDTD_MAX_DIM];    ///< d/dxi_b
   const double *h[CEEDTD_MAX_NH];     ///< second derivatives
   int nct;   ///< number of stacked components
   int hess;  ///< 1: Hessian inputs present
} CeedTDHdivField;

/// Packed index of the symmetric pair (a,b), see ceedtd_hpair().
CEED_QFUNCTION_HELPER int ceedtd_sym2(int dim, int a, int b)
{
   if (a > b) { const int t = a; a = b; b = t; }
   return a*dim - (a*(a-1))/2 + (b - a);
}

/// Packed index of the sorted triple (a,b,c), as ThirdDerivative().
CEED_QFUNCTION_HELPER int ceedtd_sym3(int dim, int a, int b, int c)
{
   int t;
   if (a > b) { t = a; a = b; b = t; }
   if (b > c) { t = b; b = c; c = t; }
   if (a > b) { t = a; a = b; b = t; }
   int q = 0;
   for (int i = 0; i < dim; i++)
      for (int j = i; j < dim; j++)
         for (int k = j; k < dim; k++, q++)
         {
            if (i == a && j == b && k == c) { return q; }
         }
   return -1;
}

/** Read the Piola geometry data at point q (offset @a o into "geo", see
    CEEDTD_PIOLA_SIZE) and compute the derived factors, as PiolaFactors and
    PhysHessianFactors in fem/fe/fe_base.cpp. @a G must hold J^{-1}. */
CEED_QFUNCTION_HELPER void ceedtd_piola(int dim, int second,
                                        const double *geo, int o, int Q,
                                        int q, const CeedTDGeo *G,
                                        CeedTDPiola *P)
{
   const int nh = (dim*(dim+1))/2, n3 = CEEDTD_N3(dim);
   P->s = geo[(o++)*Q + q];
   for (int i = 0; i < dim; i++)
   {
      for (int a = 0; a < dim; a++) { P->J[i][a] = geo[(o++)*Q + q]; }
   }
   double d2x[CEEDTD_MAX_DIM][CEEDTD_MAX_NH];
   for (int i = 0; i < dim; i++)
   {
      for (int h = 0; h < nh; h++) { d2x[i][h] = geo[(o++)*Q + q]; }
      for (int a = 0; a < dim; a++)
      {
         for (int b = 0; b < dim; b++)
         {
            P->dJ[i][a][b] = d2x[i][ceedtd_sym2(dim, a, b)];
         }
      }
   }
   for (int b = 0; b < dim; b++)
   {
      P->g[b] = 0.0;
      for (int a = 0; a < dim; a++)
      {
         for (int i = 0; i < dim; i++) { P->g[b] += G->invJ[a][i]*P->dJ[i][a][b]; }
      }
   }
   P->second = second;
   if (!second) { return; }
   for (int i = 0; i < dim; i++)
   {
      for (int t = 0; t < n3; t++) { P->d3[i][t] = geo[(o++)*Q + q]; }
   }
   // dg_b/dxi_c = Jinv_ai d3x_iabc - tr(M_c M_b), M_c = Jinv dJ_c
   double M[CEEDTD_MAX_DIM][CEEDTD_MAX_DIM][CEEDTD_MAX_DIM];
   for (int c = 0; c < dim; c++)
      for (int a = 0; a < dim; a++)
         for (int f = 0; f < dim; f++)
         {
            double m = 0.0;
            for (int e = 0; e < dim; e++) { m += G->invJ[a][e]*P->dJ[e][f][c]; }
            M[c][a][f] = m;
         }
   for (int b = 0; b < dim; b++)
      for (int c = 0; c < dim; c++)
      {
         double v = 0.0;
         for (int a = 0; a < dim; a++)
            for (int i = 0; i < dim; i++)
            {
               v += G->invJ[a][i]*P->d3[i][ceedtd_sym3(dim, a, b, c)];
            }
         for (int a = 0; a < dim; a++)
            for (int f = 0; f < dim; f++) { v -= M[c][a][f]*M[b][f][a]; }
         P->dg[b][c] = v;
      }
   // Chain rule of second derivatives (PhysHessianFactors)
   for (int kl = 0; kl < nh; kl++)
   {
      int k, l;
      ceedtd_hpair(dim, kl, &k, &l);
      for (int ab = 0; ab < nh; ab++)
      {
         int a, b;
         ceedtd_hpair(dim, ab, &a, &b);
         double c = G->invJ[a][k]*G->invJ[b][l];
         if (a != b) { c += G->invJ[b][k]*G->invJ[a][l]; }
         P->C[kl][ab] = c;
      }
   }
   for (int c = 0; c < dim; c++)
   {
      for (int ab = 0; ab < nh; ab++)
      {
         double v = 0.0;
         for (int i = 0; i < dim; i++) { v += G->invJ[c][i]*d2x[i][ab]; }
         P->Gam[c][ab] = v;
      }
   }
}

/// Take the inputs of the next stacked H(div) field.
CEED_QFUNCTION_HELPER void ceedtd_take_hdiv_field(CeedTDCursor *c, int dim,
                                                  int nct, int hess,
                                                  CeedTDHdivField *f)
{
   const int nh = (dim*(dim+1))/2;
   f->nct = nct;
   f->hess = hess;
   f->v = c->in[c->i++];
   for (int b = 0; b < dim; b++) { f->g[b] = c->in[c->i++]; }
   for (int h = 0; h < nh; h++) { f->h[h] = hess ? c->in[c->i++] : 0; }
}

/** Take the packed test outputs of an H(div) field: the value output @a ov
    exists if @a value or @a grad is set (the Piola map mixes them), the
    outputs @a og[b] of the coefficients of dv/dxi_b if @a grad is set. */
CEED_QFUNCTION_HELPER void ceedtd_take_hdiv_test(double *const *out, int *o,
                                                 int dim, int value, int grad,
                                                 double **ov,
                                                 double *og[CEEDTD_MAX_DIM])
{
   *ov = (value || grad) ? out[(*o)++] : 0;
   for (int b = 0; b < dim; b++) { og[b] = grad ? out[(*o)++] : 0; }
}

/** Evaluate the physical value u (dim components), gradient and (if the
    field has Hessian inputs and @a P holds the second derivatives) Hessian of
    stacked component @a c0 of an H(div) field at point q, as
    CalcPhysVShape, CalcPhysDVShape and CalcPhysVHessian. */
CEED_QFUNCTION_HELPER void ceedtd_eval_hdiv(int dim, const CeedTDHdivField *f,
                                            int c0, int Q, int q,
                                            const CeedTDGeo *G,
                                            const CeedTDPiola *P,
                                            CeedTDValues *u)
{
   const int nh = (dim*(dim+1))/2, nct = f->nct;
   const int hess = f->hess && P->second;
   double v[CEEDTD_MAX_DIM], dv[CEEDTD_MAX_DIM][CEEDTD_MAX_DIM];
   double d2v[CEEDTD_MAX_DIM][CEEDTD_MAX_NH];
   for (int a = 0; a < dim; a++)
   {
      const int i = (a*nct + c0)*Q + q;
      v[a] = f->v[i];
      for (int b = 0; b < dim; b++) { dv[a][b] = f->g[b][i]; }
      for (int h = 0; h < nh; h++) { d2v[a][h] = hess ? f->h[h][i] : 0.0; }
   }
   const double s = P->s;
   for (int i = 0; i < dim; i++)
   {
      // P_i = J_ia v_a and its reference derivatives
      double Pi = 0.0, dP[CEEDTD_MAX_DIM], du[CEEDTD_MAX_DIM];
      for (int a = 0; a < dim; a++) { Pi += P->J[i][a]*v[a]; }
      for (int b = 0; b < dim; b++)
      {
         dP[b] = 0.0;
         for (int a = 0; a < dim; a++)
         {
            dP[b] += P->dJ[i][a][b]*v[a] + P->J[i][a]*dv[a][b];
         }
         du[b] = s*(dP[b] - P->g[b]*Pi);
      }
      u->v[i] = s*Pi;
      for (int k = 0; k < dim; k++)
      {
         double gk = 0.0;
         for (int b = 0; b < dim; b++) { gk += du[b]*G->invJ[b][k]; }
         u->g[i][k] = gk;
      }
      for (int h = 0; h < nh; h++) { u->h[i][h] = 0.0; }
      if (!hess) { continue; }
      double h2[CEEDTD_MAX_NH];
      for (int bc = 0; bc < nh; bc++)
      {
         int b, c;
         ceedtd_hpair(dim, bc, &b, &c);
         double d2P = 0.0;
         for (int a = 0; a < dim; a++)
         {
            d2P += P->d3[i][ceedtd_sym3(dim, a, b, c)]*v[a]
                   + P->dJ[i][a][b]*dv[a][c] + P->dJ[i][a][c]*dv[a][b]
                   + P->J[i][a]*d2v[a][bc];
         }
         h2[bc] = s*(d2P - P->g[b]*dP[c] - P->g[c]*dP[b]
                     + (P->g[b]*P->g[c] - P->dg[b][c])*Pi);
         for (int e = 0; e < dim; e++) { h2[bc] -= du[e]*P->Gam[e][bc]; }
      }
      for (int kl = 0; kl < nh; kl++)
      {
         double hv = 0.0;
         for (int ab = 0; ab < nh; ab++) { hv += P->C[kl][ab]*h2[ab]; }
         u->h[i][kl] = hv;
      }
   }
}

/** Write the test coefficients of an H(div) field at point q: @a rv
    multiplies the physical test function w (dim components), @a rg its
    physical gradient (either may be null). The weight w*det(J) is applied
    here. @a ov, @a og are the outputs from ceedtd_take_hdiv_test(). With
    w = s J v and R_ib = rg_ik Jinv_bk, the coefficient of v_a is
    s (J_ia rv_i + R_ib (dJ_iab - g_b J_ia)) and that of dv_a/dxi_b is
    s J_ia R_ib. */
CEED_QFUNCTION_HELPER void ceedtd_write_test_hdiv(int dim, int Q, int q,
                                                  const CeedTDGeo *G,
                                                  const CeedTDPiola *P,
                                                  const double *rv,
                                                  const double rg[][CEEDTD_MAX_DIM],
                                                  double *ov,
                                                  double *og[CEEDTD_MAX_DIM])
{
   double R[CEEDTD_MAX_DIM][CEEDTD_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      for (int b = 0; b < dim; b++)
      {
         R[i][b] = 0.0;
         if (rg) { for (int k = 0; k < dim; k++) { R[i][b] += rg[i][k]*G->invJ[b][k]; } }
      }
   }
   const double ws = G->wdetJ*P->s;
   for (int a = 0; a < dim; a++)
   {
      double cv = 0.0;
      for (int i = 0; i < dim; i++)
      {
         if (rv) { cv += P->J[i][a]*rv[i]; }
         for (int b = 0; b < dim; b++)
         {
            cv += R[i][b]*(P->dJ[i][a][b] - P->g[b]*P->J[i][a]);
         }
      }
      if (ov) { ov[a*Q + q] = ws*cv; }
      for (int b = 0; b < dim; b++)
      {
         if (!og[b]) { continue; }
         double cg = 0.0;
         for (int i = 0; i < dim; i++) { cg += P->J[i][a]*R[i][b]; }
         og[b][a*Q + q] = ws*cg;
      }
   }
}

#endif // MFEM_CEED_TIMEDEP_QF_H
