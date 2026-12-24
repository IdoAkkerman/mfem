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
#ifdef MFEM_USE_CEED
#include "qf_vapor_ceed.h"
#endif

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
   const int ns = vapor_ns(dim);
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
   double T[VAPOR_MAX_NO*VAPOR_MAX_NS];
   // G(a, s) = w sum_oc phi_oc(a) T(e oc, s) for one test equation e
   std::vector<real_t> G(nd*ns);
   // element matrix, column-major per block (e, f)
   std::vector<real_t> M(nf*nf*nd*nd, 0.0);
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const real_t *d = sd + q*stride;
      EvalPoint(nd, d, elfun, elrate, p, src);
      vapor_tangent(&par, p, source ? src : nullptr, T);
      const real_t w = d[0];
      // phi_c(a): c = 0 value, c = 1..dim gradient components
      const real_t *sh = d + 1 + dim, *lp = sh + nd*(dim + 1);
      for (int e = 0; e < nf; e++)
      {
         // test side
         for (int s = 0; s < ns; s++)
         {
            real_t *g = G.data() + s*nd;
            for (int a = 0; a < nd; a++) { g[a] = 0.0; }
            for (int oc = 0; oc < nc; oc++)
            {
               const real_t t = w*T[(e*nc + oc)*ns + s];
               if (t == 0.0) { continue; }
               const real_t *ph = sh + oc*nd;
               for (int a = 0; a < nd; a++) { g[a] += t*ph[a]; }
            }
         }
         // trial side: M(e,f)(a,b) += sum_c G(a, f*nc + c) phi_c(b)
         for (int f = 0; f < nf; f++)
         {
            real_t *Mef = M.data() + (e*nf + f)*nd*nd;
            const int ncf = (f == nf - 1) ? 1 : nc;   // V: value only
            for (int c = 0; c < ncf; c++)
            {
               const real_t *g = G.data() + (f*nc + c)*nd;
               const real_t *ph = sh + c*nd;
               for (int b = 0; b < nd; b++)
               {
                  const real_t pb = ph[b];
                  if (pb == 0.0) { continue; }
                  real_t *col = Mef + b*nd;
                  for (int a = 0; a < nd; a++) { col[a] += g[a]*pb; }
               }
            }
            if (f == 0)
            {
               const real_t *g = G.data() + (ns - 1)*nd;
               for (int b = 0; b < nd; b++)
               {
                  real_t *col = Mef + b*nd;
                  for (int a = 0; a < nd; a++) { col[a] += g[a]*lp[b]; }
               }
            }
         }
      }
   }
   for (int e = 0; e < nf; e++)
      for (int f = 0; f < nf; f++)
      {
         const real_t *Mef = M.data() + (e*nf + f)*nd*nd;
         real_t *out = elmats(e, f)->GetData();   // column-major nd x nd
         for (int i = 0; i < nd*nd; i++) { out[i] = Mef[i]; }
      }
}

bool VaporIntegrator::GetCeedInfo(const Array<FiniteElementSpace *> &fes,
                                  ceed::TimeDepIntegratorInfo &info)
{
#ifdef MFEM_USE_CEED
   const int dim = par.dim, nf = dim + 3;
   MFEM_VERIFY(fes.Size() == nf, "VaporIntegrator: expected " << nf
               << " fields");
   for (int f = 0; f < nf; f++)
   {
      MFEM_VERIFY(fes[f]->GetVDim() == 1, "scalar spaces expected");
   }
   ceed_ctx.assign(sizeof(VaporCeedContext), 0);
   VaporCeedContext &c = *reinterpret_cast<VaporCeedContext *>(ceed_ctx.data());
   c.prm = par;
   c.nqc = source ? nf : 0;

   info.residual_loc = vapor_res_qf_loc;
   info.jacobian_loc = vapor_jac_qf_loc;
   info.residual_qf = vapor_res_qf;
   info.jacobian_qf = vapor_jac_qf;
   info.state.resize(nf); info.rate.resize(nf); info.dir.resize(nf);
   for (int f = 0; f < nf; f++)
   {
      // Values and gradients of y, k and the direction; the Laplacian of
      // rho (state and direction, field 0)
      info.state[f].value = info.state[f].grad = true;
      info.rate[f].value = info.rate[f].grad = true;
      info.state[f].hess = (f == 0);
      info.dir[f] = info.state[f];
   }
   info.test_value.assign(nf, true);
   info.test_grad.assign(nf, true);
   info.ctx = ceed_ctx.data();
   info.ctx_size = ceed_ctx.size();
   if (source)
   {
      // The sources at (x, t), as EvalPoint(): src[0..nf-1], zero first
      info.n_qcoeff = nf;
      info.qcoeff = [this, nf](ElementTransformation &T,
                               const IntegrationPoint &ip, real_t *out)
      {
         Vector x(par.dim);
         T.Transform(ip, x);
         double src[VAPOR_MAX_NF];
         for (int f = 0; f < nf; f++) { src[f] = 0.0; }
         source(x, par.t, src);
         for (int f = 0; f < nf; f++) { out[f] = src[f]; }
      };
      info.qcoeff_time_dependent = true;
      // par.dt is read by the source of -srcq 1 (the CPU path sets it in
      // AssembleElementVector, which the libCEED path does not call)
      info.qcoeff_set_time = [this](real_t t_) { par.t = t_; par.dt = dt; };
   }
   info.rule = [this](const Array<const FiniteElement *> &fe,
                      ElementTransformation &) -> const IntegrationRule &
   {
      return GetRule(*fe[0]);
   };
   return true;
#else
   MFEM_CONTRACT_VAR(fes);
   MFEM_CONTRACT_VAR(info);
   return false;
#endif
}

} // namespace vapor
} // namespace mfem
