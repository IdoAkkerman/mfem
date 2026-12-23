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

#include "elements.hpp"
#include "../coefficient.hpp"
#include "../eltrans.hpp"

#include <cmath>

namespace mfem
{

namespace nurbs
{

static Knots PaddedWindow(int p, const Vector &w)
{
   // knots: w[0], w[0..2p-1], w[2p-1]; the span [t_p, t_{p+1}] = [0, 1]
   Vector t(2*p + 2);
   if (p == 0)
   {
      t(0) = 0.0;
      t(1) = 1.0;
      return Knots(0, t);
   }
   t(0) = w(0);
   for (int k = 0; k < 2*p; k++) { t(k + 1) = w(k); }
   t(2*p + 1) = w(2*p - 1);
   return Knots(p, t);
}

Group1D::Group1D(int degree, const Vector &normalized_window,
                 const Vector &scale_)
   : p(degree), window(normalized_window), local(PaddedWindow(p, window)),
     scale(scale_)
{
   MFEM_VERIFY(window.Size() == 2*p, "Group1D: window of 2p knots expected");
   MFEM_VERIFY(scale.Size() == 0 || scale.Size() == p + 1,
               "Group1D: p + 1 scale factors expected");
   MFEM_VERIFY(p <= max_degree, "Group1D: degree " << p << " > "
               << max_degree);
}

static bool SameValues(const Vector &a, const Vector &b)
{
   if (a.Size() != b.Size()) { return false; }
   for (int k = 0; k < a.Size(); k++)
   {
      if (std::abs(a(k) - b(k)) > 1e-12*std::max(real_t(1), std::abs(a(k))))
      {
         return false;
      }
   }
   return true;
}

bool Group1D::Matches(int degree, const Vector &w, const Vector &sc) const
{
   return degree == p && SameValues(w, window) && SameValues(sc, scale);
}

void Group1D::Eval(real_t xi, int nd, DenseMatrix &ders) const
{
   local.EvalDerivs(p, xi, nd, ders);
   if (IsScaled())
   {
      for (int k = 0; k < ders.Height(); k++)
      {
         for (int j = 0; j <= p; j++) { ders(k, j) *= scale(j); }
      }
   }
}

void Group1D::Eval(real_t xi, int nd, real_t *ders) const
{
   // Piegl and Tiller, The NURBS Book, 2nd ed., algorithm A2.3, on the
   // padded window (span s = p), with fixed-size work arrays.
   MFEM_ASSERT(p <= max_degree, "degree too high");
   constexpr int M = max_degree + 1;
   const real_t *t = local.Values().GetData();
   const int s = p, n1 = p + 1;
   real_t ndu[M][M], a[2][M], left[M], right[M];
   for (int k = 0; k <= nd; k++)
   {
      for (int j = 0; j <= p; j++) { ders[k*n1 + j] = 0.0; }
   }
   ndu[0][0] = 1.0;
   for (int j = 1; j <= p; j++)
   {
      left[j] = xi - t[s + 1 - j];
      right[j] = t[s + j] - xi;
      real_t saved = 0.0;
      for (int r = 0; r < j; r++)
      {
         ndu[j][r] = right[r + 1] + left[j - r];
         const real_t temp = ndu[r][j - 1]/ndu[j][r];
         ndu[r][j] = saved + right[r + 1]*temp;
         saved = left[j - r]*temp;
      }
      ndu[j][j] = saved;
   }
   for (int j = 0; j <= p; j++) { ders[j] = ndu[j][p]; }

   const int n = std::min(nd, p);
   for (int r = 0; r <= p; r++)
   {
      int s1 = 0, s2 = 1;
      a[0][0] = 1.0;
      for (int k = 1; k <= n; k++)
      {
         real_t d = 0.0;
         const int rk = r - k, pk = p - k;
         if (r >= k)
         {
            a[s2][0] = a[s1][0]/ndu[pk + 1][rk];
            d = a[s2][0]*ndu[rk][pk];
         }
         const int j1 = (rk >= -1) ? 1 : -rk;
         const int j2 = (r - 1 <= pk) ? k - 1 : p - r;
         for (int j = j1; j <= j2; j++)
         {
            a[s2][j] = (a[s1][j] - a[s1][j - 1])/ndu[pk + 1][rk + j];
            d += a[s2][j]*ndu[rk + j][pk];
         }
         if (r <= pk)
         {
            a[s2][k] = -a[s1][k - 1]/ndu[pk + 1][r];
            d += a[s2][k]*ndu[r][pk];
         }
         ders[k*n1 + r] = d;
         std::swap(s1, s2);
      }
   }
   int r = p;
   for (int k = 1; k <= n; k++)
   {
      for (int j = 0; j <= p; j++) { ders[k*n1 + j] *= r; }
      r *= (p - k);
   }
   if (IsScaled())
   {
      for (int k = 0; k <= nd; k++)
      {
         for (int j = 0; j <= p; j++) { ders[k*n1 + j] *= scale(j); }
      }
   }
}

real_t Group1D::Greville(int j) const
{
   if (p == 0) { return 0.5; }
   real_t g = 0.0;
   for (int m = 0; m < p; m++) { g += window(j + m); }
   return g/p;
}

void Group1D::SpanWindow(const Knots &k, int s, Vector &w)
{
   const int p = k.Degree();
   const real_t a = k[s], h = k[s + 1] - k[s];
   w.SetSize(2*p);
   for (int j = 0; j < 2*p; j++) { w(j) = (k[s - p + 1 + j] - a)/h; }
}

void Group1D::SpanScale(const Knots &k, int s, Vector &scale)
{
   const int p = k.Degree();
   const real_t h = k[s + 1] - k[s];
   scale.SetSize(p + 1);
   for (int j = 0; j <= p; j++)
   {
      const int i = s - p + j;
      scale(j) = (p + 1)*h/(k[i + p + 1] - k[i]);
   }
}

int GroupTable::FindOrAdd(const Knots &k, int s, bool scaled)
{
   Vector w, sc;
   Group1D::SpanWindow(k, s, w);
   if (scaled) { Group1D::SpanScale(k, s, sc); }
   for (int g = 0; g < Size(); g++)
   {
      if (groups[g]->Matches(k.Degree(), w, sc)) { return g; }
   }
   groups.emplace_back(new Group1D(k.Degree(), w, sc));
   return Size() - 1;
}

static Geometry::Type TensorGeometry(int dim)
{
   switch (dim)
   {
      case 1: return Geometry::SEGMENT;
      case 2: return Geometry::SQUARE;
      case 3: return Geometry::CUBE;
   }
   MFEM_ABORT("invalid dimension " << dim);
   return Geometry::INVALID;
}

static int TensorDofs(int dim, const Group1D *const *groups)
{
   int n = 1;
   for (int d = 0; d < dim; d++) { n *= groups[d]->Degree() + 1; }
   return n;
}

static int MaxDegree(int dim, const Group1D *const *groups)
{
   int p = 0;
   for (int d = 0; d < dim; d++) { p = std::max(p, groups[d]->Degree()); }
   return p;
}

H1TensorElement::H1TensorElement(int dim, const Group1D *const *groups,
                                 int map_type_)
   : ScalarFiniteElement(dim, TensorGeometry(dim), TensorDofs(dim, groups),
                         MaxDegree(dim, groups), FunctionSpace::Qk)
{
   MFEM_VERIFY(map_type_ == VALUE || map_type_ == RATIONAL_VALUE ||
               map_type_ == INTEGRAL, "H1TensorElement: invalid map type");
   map_type = map_type_;
   g[0] = g[1] = g[2] = nullptr;
   for (int d = 0; d < dim; d++)
   {
      g[d] = groups[d];
      orders[d] = groups[d]->Degree();
   }
}

void H1TensorElement::Eval1D(const IntegrationPoint &ip, int nd,
                             real_t B[3][3*max_n]) const
{
   const real_t x[3] = {ip.x, ip.y, ip.z};
   for (int d = 0; d < dim; d++) { g[d]->Eval(x[d], nd, B[d]); }
}

void H1TensorElement::CalcShape(const IntegrationPoint &ip,
                                Vector &shape) const
{
   real_t B[3][3*max_n];
   Eval1D(ip, 0, B);
   const real_t *b0 = B[0], *b1 = B[1], *b2 = B[2];
   if (dim == 1)
   {
      for (int i = 0; i <= orders[0]; i++) { shape(i) = b0[i]; }
   }
   else if (dim == 2)
   {
      for (int j = 0, o = 0; j <= orders[1]; j++)
      {
         for (int i = 0; i <= orders[0]; i++, o++)
         {
            shape(o) = b0[i]*b1[j];
         }
      }
   }
   else
   {
      for (int k = 0, o = 0; k <= orders[2]; k++)
      {
         for (int j = 0; j <= orders[1]; j++)
         {
            const real_t bjk = b1[j]*b2[k];
            for (int i = 0; i <= orders[0]; i++, o++)
            {
               shape(o) = b0[i]*bjk;
            }
         }
      }
   }
}

void H1TensorElement::CalcDShape(const IntegrationPoint &ip,
                                 DenseMatrix &dshape) const
{
   real_t B[3][3*max_n];
   Eval1D(ip, 1, B);
   const int n0 = orders[0] + 1;
   const int n1 = (dim > 1) ? orders[1] + 1 : 1;
   const int n2 = (dim > 2) ? orders[2] + 1 : 1;
   // values and first derivatives of each direction
   const real_t *v0 = B[0], *d0 = B[0] + n0;
   const real_t *v1 = B[1], *d1 = B[1] + n1;
   const real_t *v2 = B[2], *d2 = B[2] + n2;
   if (dim == 1)
   {
      for (int i = 0; i < n0; i++) { dshape(i, 0) = d0[i]; }
   }
   else if (dim == 2)
   {
      for (int j = 0, o = 0; j < n1; j++)
      {
         for (int i = 0; i < n0; i++, o++)
         {
            dshape(o, 0) = d0[i]*v1[j];
            dshape(o, 1) = v0[i]*d1[j];
         }
      }
   }
   else
   {
      for (int k = 0, o = 0; k < n2; k++)
      {
         for (int j = 0; j < n1; j++)
         {
            const real_t vv = v1[j]*v2[k], dv = d1[j]*v2[k], vd = v1[j]*d2[k];
            for (int i = 0; i < n0; i++, o++)
            {
               dshape(o, 0) = d0[i]*vv;
               dshape(o, 1) = v0[i]*dv;
               dshape(o, 2) = v0[i]*vd;
            }
         }
      }
   }
}

void H1TensorElement::CalcMappedRefDShape(ElementTransformation &Trans,
                                          DenseMatrix &dshape) const
{
   if (map_type != RATIONAL_VALUE)
   {
      CalcDShape(Trans.GetIntPoint(), dshape);
      return;
   }
   // R = N/W: R_a = (N_a - R W_a)/W
   real_t B[3][3*max_n];
   Eval1D(Trans.GetIntPoint(), 1, B);
   const real_t W = Trans.RationalWeight();
   Vector dWv;
   Trans.RationalWeightDerivs(dWv);
   const real_t iW = 1.0/W;
   real_t dW[3] = {0.0, 0.0, 0.0};
   for (int a = 0; a < dim; a++) { dW[a] = dWv(a)*iW; }
   const int n0 = orders[0] + 1;
   const int n1 = (dim > 1) ? orders[1] + 1 : 1;
   const int n2 = (dim > 2) ? orders[2] + 1 : 1;
   const real_t *v0 = B[0], *d0 = B[0] + n0;
   const real_t *v1 = B[1], *d1 = B[1] + n1;
   const real_t *v2 = B[2], *d2 = B[2] + n2;
   if (dim == 1)
   {
      for (int i = 0; i < n0; i++)
      {
         dshape(i, 0) = (d0[i] - v0[i]*dW[0])*iW;
      }
   }
   else if (dim == 2)
   {
      for (int j = 0, o = 0; j < n1; j++)
      {
         for (int i = 0; i < n0; i++, o++)
         {
            const real_t N = v0[i]*v1[j];
            dshape(o, 0) = (d0[i]*v1[j] - N*dW[0])*iW;
            dshape(o, 1) = (v0[i]*d1[j] - N*dW[1])*iW;
         }
      }
   }
   else
   {
      for (int k = 0, o = 0; k < n2; k++)
      {
         for (int j = 0; j < n1; j++)
         {
            const real_t vv = v1[j]*v2[k], dv = d1[j]*v2[k], vd = v1[j]*d2[k];
            for (int i = 0; i < n0; i++, o++)
            {
               const real_t N = v0[i]*vv;
               dshape(o, 0) = (d0[i]*vv - N*dW[0])*iW;
               dshape(o, 1) = (v0[i]*dv - N*dW[1])*iW;
               dshape(o, 2) = (v0[i]*vd - N*dW[2])*iW;
            }
         }
      }
   }
}

void H1TensorElement::CalcHessian(const IntegrationPoint &ip,
                                  DenseMatrix &hessian) const
{
   // Packed upper triangle, row-major: {00, 01, 11} or {00, 01, 02, 11, 12,
   // 22}, as for the other MFEM elements.
   real_t B[3][3*max_n];
   Eval1D(ip, 2, B);
   const int nn[3] = {orders[0] + 1, (dim > 1) ? orders[1] + 1 : 1,
                      (dim > 2) ? orders[2] + 1 : 1
                     };
   // derivative k of function i in direction dir (rows above the degree are
   // zero)
   auto d = [&](int dir, int k, int i) { return B[dir][k*nn[dir] + i]; };
   if (dim == 1)
   {
      for (int i = 0; i <= orders[0]; i++) { hessian(i, 0) = d(0, 2, i); }
   }
   else if (dim == 2)
   {
      for (int j = 0, o = 0; j <= orders[1]; j++)
      {
         for (int i = 0; i <= orders[0]; i++, o++)
         {
            hessian(o, 0) = d(0, 2, i)*d(1, 0, j);
            hessian(o, 1) = d(0, 1, i)*d(1, 1, j);
            hessian(o, 2) = d(0, 0, i)*d(1, 2, j);
         }
      }
   }
   else
   {
      for (int k = 0, o = 0; k <= orders[2]; k++)
      {
         for (int j = 0; j <= orders[1]; j++)
         {
            for (int i = 0; i <= orders[0]; i++, o++)
            {
               hessian(o, 0) = d(0, 2, i)*d(1, 0, j)*d(2, 0, k);
               hessian(o, 1) = d(0, 1, i)*d(1, 1, j)*d(2, 0, k);
               hessian(o, 2) = d(0, 1, i)*d(1, 0, j)*d(2, 1, k);
               hessian(o, 3) = d(0, 0, i)*d(1, 2, j)*d(2, 0, k);
               hessian(o, 4) = d(0, 0, i)*d(1, 1, j)*d(2, 1, k);
               hessian(o, 5) = d(0, 0, i)*d(1, 0, j)*d(2, 2, k);
            }
         }
      }
   }
}

void H1TensorElement::Project(Coefficient &coeff, ElementTransformation &Trans,
                              Vector &dofs) const
{
   IntegrationPoint ip;
   const int n0 = orders[0] + 1;
   const int n1 = (dim > 1) ? orders[1] + 1 : 1;
   const int n2 = (dim > 2) ? orders[2] + 1 : 1;
   for (int k = 0; k < n2; k++)
   {
      const real_t z = (dim > 2) ? g[2]->Greville(k) : 0.0;
      if (z < 0.0 || z > 1.0) { continue; }
      for (int j = 0; j < n1; j++)
      {
         const real_t y = (dim > 1) ? g[1]->Greville(j) : 0.0;
         if (y < 0.0 || y > 1.0) { continue; }
         for (int i = 0; i < n0; i++)
         {
            const real_t x = g[0]->Greville(i);
            if (x < 0.0 || x > 1.0) { continue; }
            ip.Set3(x, y, z);
            Trans.SetIntPoint(&ip);
            real_t v = coeff.Eval(Trans, ip);
            if (map_type == RATIONAL_VALUE) { v *= Trans.RationalWeight(); }
            if (map_type == INTEGRAL) { v *= Trans.Weight(); }
            dofs(i + n0*(j + n1*k)) = v;
         }
      }
   }
}

void H1TensorElement::Project(VectorCoefficient &vc,
                              ElementTransformation &Trans, Vector &dofs) const
{
   MFEM_ASSERT(dofs.Size() == vc.GetVDim()*dof, "");
   Vector val(vc.GetVDim());
   IntegrationPoint ip;
   const int n0 = orders[0] + 1;
   const int n1 = (dim > 1) ? orders[1] + 1 : 1;
   const int n2 = (dim > 2) ? orders[2] + 1 : 1;
   for (int k = 0; k < n2; k++)
   {
      const real_t z = (dim > 2) ? g[2]->Greville(k) : 0.0;
      if (z < 0.0 || z > 1.0) { continue; }
      for (int j = 0; j < n1; j++)
      {
         const real_t y = (dim > 1) ? g[1]->Greville(j) : 0.0;
         if (y < 0.0 || y > 1.0) { continue; }
         for (int i = 0; i < n0; i++)
         {
            const real_t x = g[0]->Greville(i);
            if (x < 0.0 || x > 1.0) { continue; }
            ip.Set3(x, y, z);
            Trans.SetIntPoint(&ip);
            vc.Eval(val, Trans, ip);
            if (map_type == RATIONAL_VALUE) { val *= Trans.RationalWeight(); }
            if (map_type == INTEGRAL) { val *= Trans.Weight(); }
            const int o = i + n0*(j + n1*k);
            for (int l = 0; l < val.Size(); l++) { dofs(dof*l + o) = val(l); }
         }
      }
   }
}

VectorTensorElement::VectorTensorElement(int dim_, int map_type_,
                                         const Group1D *const groups[3][3])
   : VectorFiniteElement(dim_, TensorGeometry(dim_),
                         VectorDofs(dim_, groups),
                         VectorMaxDegree(dim_, groups), map_type_,
                         FunctionSpace::Qk)
{
   MFEM_VERIFY(dim_ >= 2, "VectorTensorElement: dimension 2 or 3");
   MFEM_VERIFY(map_type_ == H_DIV || map_type_ == H_CURL,
               "VectorTensorElement: map type H_DIV or H_CURL");
   int off = 0;
   for (int c = 0; c < 3; c++)
   {
      for (int d = 0; d < 3; d++)
      {
         g[c][d] = (c < dim && d < dim) ? groups[c][d] : nullptr;
         n[c][d] = (c < dim && d < dim) ? groups[c][d]->Degree() + 1 : 1;
      }
      offset[c] = off;
      if (c < dim) { off += n[c][0]*n[c][1]*n[c][2]; }
   }
   offset[3] = off;
   for (int d = 0; d < dim; d++) { orders[d] = order; }
}

int VectorTensorElement::VectorDofs(int dim, const Group1D *const groups[3][3])
{
   int total = 0;
   for (int c = 0; c < dim; c++)
   {
      int m = 1;
      for (int d = 0; d < dim; d++) { m *= groups[c][d]->Degree() + 1; }
      total += m;
   }
   return total;
}

int VectorTensorElement::VectorMaxDegree(int dim,
                                         const Group1D *const groups[3][3])
{
   int p = 0;
   for (int c = 0; c < dim; c++)
   {
      for (int d = 0; d < dim; d++) { p = std::max(p, groups[c][d]->Degree()); }
   }
   return p;
}

void VectorTensorElement::Eval1D(const IntegrationPoint &ip, int c,
                                 real_t B[3][2*max_n]) const
{
   const real_t x[3] = {ip.x, ip.y, ip.z};
   for (int d = 0; d < dim; d++) { g[c][d]->Eval(x[d], 1, B[d]); }
}

void VectorTensorElement::CalcVShape(const IntegrationPoint &ip,
                                     DenseMatrix &shape) const
{
   MFEM_ASSERT(shape.Height() == dof && shape.Width() >= dim, "");
   shape = 0.0;
   real_t B[3][2*max_n];
   for (int c = 0; c < dim; c++)
   {
      Eval1D(ip, c, B);
      const int n0 = n[c][0], n1 = n[c][1], n2 = n[c][2];
      int o = offset[c];
      if (dim == 2)
      {
         for (int j = 0; j < n1; j++)
         {
            for (int i = 0; i < n0; i++, o++)
            {
               shape(o, c) = B[0][i]*B[1][j];
            }
         }
      }
      else
      {
         for (int k = 0; k < n2; k++)
         {
            for (int j = 0; j < n1; j++)
            {
               for (int i = 0; i < n0; i++, o++)
               {
                  shape(o, c) = B[0][i]*B[1][j]*B[2][k];
               }
            }
         }
      }
   }
}

void VectorTensorElement::CalcVShape(ElementTransformation &Trans,
                                     DenseMatrix &shape) const
{
   if (map_type == H_DIV) { CalcVShape_RT(Trans, shape); }
   else { CalcVShape_ND(Trans, shape); }
}

void VectorTensorElement::CalcDivShape(const IntegrationPoint &ip,
                                       Vector &divshape) const
{
   MFEM_VERIFY(map_type == H_DIV, "CalcDivShape: not an H(div) element");
   real_t B[3][2*max_n];
   for (int c = 0; c < dim; c++)
   {
      Eval1D(ip, c, B);
      // derivative in direction c: row 1 of the 1D table of direction c
      const real_t *v[3], *dv = B[c] + n[c][c];
      for (int d = 0; d < dim; d++) { v[d] = B[d]; }
      const int n0 = n[c][0], n1 = n[c][1], n2 = n[c][2];
      int o = offset[c];
      if (dim == 2)
      {
         for (int j = 0; j < n1; j++)
         {
            for (int i = 0; i < n0; i++, o++)
            {
               divshape(o) = (c == 0) ? dv[i]*v[1][j] : v[0][i]*dv[j];
            }
         }
      }
      else
      {
         for (int k = 0; k < n2; k++)
         {
            for (int j = 0; j < n1; j++)
            {
               for (int i = 0; i < n0; i++, o++)
               {
                  const real_t a = (c == 0) ? dv[i] : v[0][i];
                  const real_t b = (c == 1) ? dv[j] : v[1][j];
                  const real_t e = (c == 2) ? dv[k] : v[2][k];
                  divshape(o) = a*b*e;
               }
            }
         }
      }
   }
}

void VectorTensorElement::CalcCurlShape(const IntegrationPoint &ip,
                                        DenseMatrix &curl_shape) const
{
   MFEM_VERIFY(map_type == H_CURL, "CalcCurlShape: not an H(curl) element");
   real_t B[3][2*max_n];
   curl_shape = 0.0;
   for (int c = 0; c < dim; c++)
   {
      Eval1D(ip, c, B);
      const int n0 = n[c][0], n1 = n[c][1], n2 = n[c][2];
      const real_t *v0 = B[0], *v1 = B[1], *v2 = B[2];
      const real_t *d0 = B[0] + n0, *d1 = B[1] + n1, *d2 = B[2] + n2;
      int o = offset[c];
      if (dim == 2)
      {
         // curl (F_x, F_y) = d_x F_y - d_y F_x
         for (int j = 0; j < n1; j++)
         {
            for (int i = 0; i < n0; i++, o++)
            {
               curl_shape(o, 0) = (c == 0) ? -v0[i]*d1[j] : d0[i]*v1[j];
            }
         }
         continue;
      }
      for (int k = 0; k < n2; k++)
      {
         for (int j = 0; j < n1; j++)
         {
            for (int i = 0; i < n0; i++, o++)
            {
               // gradient of the scalar factor N
               const real_t gx = d0[i]*v1[j]*v2[k];
               const real_t gy = v0[i]*d1[j]*v2[k];
               const real_t gz = v0[i]*v1[j]*d2[k];
               // curl(e_c N) = grad N x e_c
               if (c == 0)
               {
                  curl_shape(o, 1) = gz;
                  curl_shape(o, 2) = -gy;
               }
               else if (c == 1)
               {
                  curl_shape(o, 0) = -gz;
                  curl_shape(o, 2) = gx;
               }
               else
               {
                  curl_shape(o, 0) = gy;
                  curl_shape(o, 1) = -gx;
               }
            }
         }
      }
   }
}

} // namespace nurbs

} // namespace mfem
