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
#include "qf_cahn_hilliard_ceed.h"
#endif

namespace mfem
{
namespace cahnhilliard
{

const IntegrationRule &GaussRule(Geometry::Type geom, int nq)
{
   // IntRules gives Gauss-Legendre on tensor elements; nq points are exact
   // up to order 2 nq - 1.
   return IntRules.Get(geom, 2*nq - 1);
}

CahnHilliardIntegrator::CahnHilliardIntegrator(real_t alpha, real_t theta,
                                               int dim, int nq_)
   : nq(nq_)
{
   MFEM_VERIFY(dim >= 1 && dim <= CH_MAX_DIM, "invalid dimension");
   par.t = 0.0;
   par.dt = 0.0;
   par.alpha = alpha;
   par.theta = theta;
   par.dim = dim;
   par.pad = 0;
   in.SetSize(CH_NIN);
   out.SetSize(CH_NOUT);
   T.SetSize(CH_NOUT, CH_NIN);
}

const IntegrationRule &
CahnHilliardIntegrator::GetRule(const FiniteElement &el,
                                ElementTransformation &Tr) const
{
   if (IntRule) { return *IntRule; }
   const int n = (nq > 0) ? nq : el.GetOrder() + 1;
   return GaussRule(el.GetGeomType(), n);
}

const real_t *CahnHilliardIntegrator::ShapeData(const FiniteElement &el,
                                               ElementTransformation &Tr,
                                               const IntegrationRule &ir)
{
   const int nd = el.GetDof(), dim = par.dim, nq_ = ir.GetNPoints();
   const int stride = 1 + nd*(dim + 2);
   const int e = Tr.ElementNo;
   if (use_cache)
   {
      if ((int) cache.size() <= e) { cache.resize(e + 1); }
      if ((int) cache[e].size() == stride*nq_) { return cache[e].data(); }
   }
   std::vector<real_t> &buf = use_cache ? cache[e] : work;
   buf.resize(stride*nq_);
   // Own buffers: shape, dshape and lap are views of shape data elsewhere.
   Vector sh(nd), lp(nd);
   DenseMatrix ds(nd, dim);
   for (int q = 0; q < nq_; q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetIntPoint(&ip);
      el.CalcPhysShape(Tr, sh);
      el.CalcPhysDShape(Tr, ds);
      el.CalcPhysLaplacian(Tr, lp);
      real_t *d = buf.data() + q*stride;
      d[0] = ip.weight*Tr.Weight();
      for (int a = 0; a < nd; a++) { d[1 + a] = sh(a); }
      for (int k = 0; k < nd*dim; k++) { d[1 + nd + k] = ds.GetData()[k]; }
      for (int a = 0; a < nd; a++) { d[1 + nd*(dim + 1) + a] = lp(a); }
   }
   return buf.data();
}

void CahnHilliardIntegrator::EvalPoint(int nd, const real_t *sd,
                                       const Vector &elfun,
                                       const Vector &elrate)
{
   const int dim = par.dim;
   shape.SetDataAndSize(const_cast<real_t*>(sd + 1), nd);
   dshape.UseExternalData(const_cast<real_t*>(sd + 1 + nd), nd, dim);
   lap.SetDataAndSize(const_cast<real_t*>(sd + 1 + nd*(dim + 1)), nd);

   // B: rows are the input slots (value, gradient, Laplacian) of each shape
   // function; the rate slot is filled in AssembleElementGrad.
   B.SetSize(CH_NIN, nd);
   B = 0.0;
   for (int a = 0; a < nd; a++)
   {
      B(CH_IN_C, a) = shape(a);
      for (int i = 0; i < dim; i++) { B(CH_IN_G + i, a) = dshape(a, i); }
      B(CH_IN_L, a) = lap(a);
   }
   B.Mult(elfun, in);
   in(CH_IN_T) = shape*elrate;
}

void CahnHilliardIntegrator::AssembleElementVector(const FiniteElement &el,
                                                   ElementTransformation &Tr,
                                                   const Vector &elfun,
                                                   const Vector &elrate,
                                                   Vector &elvect)
{
   const int nd = el.GetDof();
   elvect.SetSize(nd);
   elvect = 0.0;
   par.dt = dt;

   const IntegrationRule &ir = GetRule(el, Tr);
   const real_t *sd = ShapeData(el, Tr, ir);
   const int stride = 1 + nd*(par.dim + 2);
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      EvalPoint(nd, sd + q*stride, elfun, elrate);
      ch_residual(&par, in.GetData(), out.GetData());
      const real_t w = sd[q*stride];
      for (int a = 0; a < nd; a++)
      {
         real_t r = shape(a)*out(CH_OUT_V) + lap(a)*out(CH_OUT_L);
         for (int i = 0; i < par.dim; i++) { r += dshape(a, i)*out(CH_OUT_G + i); }
         elvect(a) += w*r;
      }
   }
}

void CahnHilliardIntegrator::AssembleElementGrad(const FiniteElement &el,
                                                 ElementTransformation &Tr,
                                                 const Vector &elfun,
                                                 const Vector &elrate,
                                                 DenseMatrix &elmat)
{
   const int nd = el.GetDof();
   elmat.SetSize(nd);
   elmat = 0.0;
   par.dt = dt;

   DenseMatrix Bk(CH_NIN, nd), Bout(CH_NOUT, nd), Tm(CH_NOUT, CH_NIN);
   const IntegrationRule &ir = GetRule(el, Tr);
   const real_t *sd = ShapeData(el, Tr, ir);
   const int stride = 1 + nd*(par.dim + 2);
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      EvalPoint(nd, sd + q*stride, elfun, elrate);
      ch_tangent(&par, in.GetData(), T.GetData());
      // T is stored row-major in the header, DenseMatrix is column-major.
      for (int o = 0; o < CH_NOUT; o++)
         for (int i = 0; i < CH_NIN; i++)
         {
            Tm(o, i) = T.GetData()[o*CH_NIN + i];
         }

      // Derivative of the inputs w.r.t. the rate dofs: dt * (value, grad,
      // lap) for the state slots and the value for the rate slot.
      const real_t w = sd[q*stride];
      for (int a = 0; a < nd; a++)
      {
         for (int i = 0; i < CH_NIN - 1; i++) { Bk(i, a) = dt*B(i, a); }
         Bk(CH_IN_T, a) = shape(a);
      }
      // Test-function matrix (CH_NOUT x nd), scaled by the weight.
      Bout = 0.0;
      for (int a = 0; a < nd; a++)
      {
         Bout(CH_OUT_V, a) = w*shape(a);
         for (int i = 0; i < par.dim; i++) { Bout(CH_OUT_G + i, a) = w*dshape(a, i); }
         Bout(CH_OUT_L, a) = w*lap(a);
      }
      TB.SetSize(CH_NOUT, nd);
      Mult(Tm, Bk, TB);
      AddMultAtB(Bout, TB, elmat);
   }
}

bool CahnHilliardIntegrator::GetCeedInfo(const FiniteElementSpace &fes,
                                         ceed::TimeDepIntegratorInfo &info)
{
#ifdef MFEM_USE_CEED
   MFEM_VERIFY(fes.GetVDim() == 1, "scalar space expected");
   ceed_ctx.assign(sizeof(CHCeedContext), 0);
   CHCeedContext &c = *reinterpret_cast<CHCeedContext *>(ceed_ctx.data());
   c.prm = par;
   info.residual_loc = ch_res_qf_loc;
   info.jacobian_loc = ch_jac_qf_loc;
   info.residual_qf = ch_res_qf;
   info.jacobian_qf = ch_jac_qf;
   info.state.resize(1); info.rate.resize(1); info.dir.resize(1);
   info.state[0].value = info.state[0].grad = info.state[0].hess = true;
   info.rate[0].value = true;
   info.dir[0] = info.state[0];
   info.test_value.assign(1, true);
   info.test_grad.assign(1, true);
   info.test_hess.assign(1, true);
   info.ctx = ceed_ctx.data();
   info.ctx_size = ceed_ctx.size();
   info.rule = [this](const Array<const FiniteElement *> &fe,
                      ElementTransformation &T) -> const IntegrationRule &
   {
      return GetRule(*fe[0], T);
   };
   return true;
#else
   return false;
#endif
}

} // namespace cahnhilliard
} // namespace mfem
