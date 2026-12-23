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

#include "integrator.hpp"

namespace mfem
{
namespace vapor
{

const IntegrationRule &GaussRule(Geometry::Type geom, int nq)
{
   // Gauss-Legendre on tensor elements; nq points are exact up to 2 nq - 1.
   return IntRules.Get(geom, 2*nq - 1);
}

VaporIntegrator::VaporIntegrator(const VaporParams &prm, int nq_)
   : par(prm), nq(nq_)
{
   MFEM_VERIFY(par.dim >= 1 && par.dim <= VAPOR_MAX_DIM, "invalid dimension");
}

const IntegrationRule &VaporIntegrator::GetRule(const FiniteElement &el) const
{
   const int n = (nq > 0) ? nq : el.GetOrder() + 1;
   return GaussRule(el.GetGeomType(), n);
}

const real_t *VaporIntegrator::ShapeData(const FiniteElement &el,
                                         ElementTransformation &Tr,
                                         const IntegrationRule &ir)
{
   const int nd = el.GetDof(), dim = par.dim, nqp = ir.GetNPoints();
   const int stride = Stride(nd);
   const int e = Tr.ElementNo;
   if (use_cache)
   {
      if ((int) cache.size() <= e) { cache.resize(e + 1); }
      if ((int) cache[e].size() == stride*nqp) { return cache[e].data(); }
   }
   std::vector<real_t> &buf = use_cache ? cache[e] : work;
   buf.resize(stride*nqp);
   Vector sh(nd), lp(nd), x(dim);
   DenseMatrix ds(nd, dim);
   for (int q = 0; q < nqp; q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetIntPoint(&ip);
      Tr.Transform(ip, x);
      el.CalcPhysShape(Tr, sh);
      el.CalcPhysDShape(Tr, ds);
      el.CalcPhysLaplacian(Tr, lp);
      real_t *d = buf.data() + q*stride;
      d[0] = ip.weight*Tr.Weight();
      for (int i = 0; i < dim; i++) { d[1 + i] = x(i); }
      d += 1 + dim;
      for (int a = 0; a < nd; a++) { d[a] = sh(a); }
      for (int k = 0; k < nd*dim; k++) { d[nd + k] = ds.GetData()[k]; }
      for (int a = 0; a < nd; a++) { d[nd*(dim + 1) + a] = lp(a); }
   }
   return buf.data();
}

void VaporIntegrator::EvalPoint(int nd, const real_t *sd,
                                const Array<const Vector *> &elfun,
                                const Array<const Vector *> &elrate,
                                VaporPoint &p, double *src) const
{
   const int dim = par.dim, nf = dim + 3;
   const real_t *sh = sd + 1 + dim, *ds = sh + nd, *lp = ds + nd*dim;
   for (int f = 0; f < nf; f++)
   {
      const real_t *y = elfun[f]->GetData(), *k = elrate[f]->GetData();
      real_t vy = 0.0, vk = 0.0;
      for (int a = 0; a < nd; a++) { vy += sh[a]*y[a]; vk += sh[a]*k[a]; }
      p.y[f] = vy;
      p.k[f] = vk;
      for (int j = 0; j < dim; j++)
      {
         const real_t *dj = ds + j*nd;
         real_t gy = 0.0, gk = 0.0;
         for (int a = 0; a < nd; a++) { gy += dj[a]*y[a]; gk += dj[a]*k[a]; }
         p.gy[f][j] = gy;
         p.gk[f][j] = gk;
      }
   }
   real_t l = 0.0;
   const real_t *y0 = elfun[0]->GetData();
   for (int a = 0; a < nd; a++) { l += lp[a]*y0[a]; }
   p.lap = l;
   for (int f = 0; f < nf; f++) { src[f] = 0.0; }
   if (source)
   {
      Vector x(const_cast<real_t*>(sd + 1), dim);
      source(x, par.t, src);
   }
}

void VaporIntegrator::AssembleElementVector(
   const Array<const FiniteElement *> &el, ElementTransformation &Tr,
   const Array<const Vector *> &elfun, const Array<const Vector *> &elrate,
   const Array<Vector *> &elvec)
{
   const int dim = par.dim, nf = dim + 3;
   MFEM_VERIFY(el.Size() == nf, "VaporIntegrator: expected " << nf
               << " fields");
   const int nd = el[0]->GetDof();
   for (int f = 0; f < nf; f++)
   {
      elvec[f]->SetSize(nd);
      *elvec[f] = 0.0;
   }
   par.dt = dt;

   const IntegrationRule &ir = GetRule(*el[0]);
   const real_t *sd = ShapeData(*el[0], Tr, ir);
   const int stride = Stride(nd);
   VaporPoint p;
   VaporResidual R;
   double src[VAPOR_MAX_NF];
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const real_t *d = sd + q*stride;
      EvalPoint(nd, d, elfun, elrate, p, src);
      vapor_residual(&par, p, source ? src : nullptr, R);
      const real_t w = d[0];
      const real_t *sh = d + 1 + dim, *ds = sh + nd;
      for (int e = 0; e < nf; e++)
      {
         real_t *ev = elvec[e]->GetData();
         for (int a = 0; a < nd; a++)
         {
            real_t r = sh[a]*R.rv[e];
            for (int j = 0; j < dim; j++) { r += ds[j*nd + a]*R.rg[e][j]; }
            ev[a] += w*r;
         }
      }
   }
}

void VaporIntegrator::AssembleElementGrad(
   const Array<const FiniteElement*> &el, ElementTransformation &Tr,
   const Array<const Vector *> &elfun, const Array<const Vector *> &elrate,
   const Array2D<DenseMatrix *> &elmats)
{
   const int dim = par.dim, nf = dim + 3, nc = dim + 1;
   const int ns = vapor_ns(dim), no = vapor_no(dim);
   const int nd = el[0]->GetDof();
   for (int e = 0; e < nf; e++)
      for (int f = 0; f < nf; f++)
      {
         elmats(e, f)->SetSize(nd, nd);
         *elmats(e, f) = 0.0;
      }
   par.dt = dt;

   const IntegrationRule &ir = GetRule(*el[0]);
   const real_t *sd = ShapeData(*el[0], Tr, ir);
   const int stride = Stride(nd);
   VaporPoint p;
   double src[VAPOR_MAX_NF];
   std::vector<double> T(no*ns);
   // tmp(oc, b) = sum_sc T(e oc, f sc) B_f(sc, b), sc over the trial slots
   std::vector<real_t> tmp(nc*nd);
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const real_t *d = sd + q*stride;
      EvalPoint(nd, d, elfun, elrate, p, src);
      vapor_tangent(&par, p, source ? src : nullptr, T.data());
      const real_t w = d[0];
      const real_t *sh = d + 1 + dim, *ds = sh + nd, *lp = ds + nd*dim;
      for (int f = 0; f < nf; f++)
      {
         for (int e = 0; e < nf; e++)
         {
            // trial side
            bool nz = false;
            for (int oc = 0; oc < nc; oc++)
            {
               const double *Trow = T.data() + (e*nc + oc)*ns + f*nc;
               real_t *t = tmp.data() + oc*nd;
               for (int b = 0; b < nd; b++)
               {
                  real_t s = Trow[0]*sh[b];
                  for (int j = 0; j < dim; j++) { s += Trow[1 + j]*ds[j*nd + b]; }
                  if (f == 0) { s += T[(e*nc + oc)*ns + nf*nc]*lp[b]; }
                  t[b] = s;
                  nz = nz || (s != 0.0);
               }
            }
            if (!nz) { continue; }
            // test side
            DenseMatrix &M = *elmats(e, f);
            for (int b = 0; b < nd; b++)
            {
               for (int a = 0; a < nd; a++)
               {
                  real_t s = sh[a]*tmp[b];
                  for (int j = 0; j < dim; j++)
                  {
                     s += ds[j*nd + a]*tmp[(1 + j)*nd + b];
                  }
                  M(a, b) += w*s;
               }
            }
         }
      }
   }
}

} // namespace vapor
} // namespace mfem
