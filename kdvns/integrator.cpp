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
#include "qf_kdvns_ceed.h"
#endif

namespace mfem
{
namespace kdvns
{

const IntegrationRule &GaussRule(Geometry::Type geom, int nq)
{
   // IntRules gives Gauss-Legendre on tensor elements; nq points are exact
   // up to order 2 nq - 1.
   return IntRules.Get(geom, 2*nq - 1);
}

KdvnsIntegrator::KdvnsIntegrator(real_t Ca, real_t Re, real_t theta, int dim,
                                 int nq_)
   : nq(nq_)
{
   MFEM_VERIFY(dim >= 2 && dim <= KD_MAX_DIM, "invalid dimension");
   par.t = 0.0;
   par.dt = 0.0;
   par.Ca = Ca;
   par.Re = Re;
   par.theta = theta;
   par.dim = dim;
   par.pad = 0;
   nh = kd_nh(dim);
   SetupSlots();
}

// Meaning of the input and output slots of qf_kdvns.h in this dimension.
// Fields: 0 = rho, 1 + c = u_c. Kinds: 0 value, 1 gradient (comp j),
// 2 Hessian (comp h), 3 grad(div w) (comp k, all velocity fields).
void KdvnsIntegrator::SetupSlots()
{
   const int dim = par.dim;
   in_field.assign(KD_NIN, -2);
   in_kind.assign(KD_NIN, 0);
   in_comp.assign(KD_NIN, 0);
   in_rate.assign(KD_NIN, false);
   out_field.assign(KD_NOUT, -2);
   out_kind.assign(KD_NOUT, 0);
   out_comp.assign(KD_NOUT, 0);
   auto set_in = [&](int s, int f, int k, int c, bool r)
   {
      in_field[s] = f; in_kind[s] = k; in_comp[s] = c; in_rate[s] = r;
      in_act.push_back(s);
   };
   auto set_out = [&](int o, int f, int k, int c)
   {
      out_field[o] = f; out_kind[o] = k; out_comp[o] = c;
      out_act.push_back(o);
   };
   set_in(KD_IN_R, 0, 0, 0, false);
   for (int j = 0; j < dim; j++) { set_in(KD_IN_GR + j, 0, 1, j, false); }
   for (int h = 0; h < nh; h++) { set_in(KD_IN_HR + h, 0, 2, h, false); }
   for (int c = 0; c < dim; c++) { set_in(KD_IN_U + c, 1 + c, 0, 0, false); }
   for (int c = 0; c < dim; c++)
      for (int j = 0; j < dim; j++)
      {
         set_in(KD_IN_GU + 3*c + j, 1 + c, 1, j, false);
      }
   set_in(KD_IN_RT, 0, 0, 0, true);
   for (int c = 0; c < dim; c++) { set_in(KD_IN_UT + c, 1 + c, 0, 0, true); }

   set_out(KD_OUT_Q, 0, 0, 0);
   for (int j = 0; j < dim; j++) { set_out(KD_OUT_GQ + j, 0, 1, j); }
   for (int c = 0; c < dim; c++) { set_out(KD_OUT_W + c, 1 + c, 0, 0); }
   for (int c = 0; c < dim; c++)
      for (int j = 0; j < dim; j++)
      {
         set_out(KD_OUT_GW + 3*c + j, 1 + c, 1, j);
      }
   for (int k = 0; k < dim; k++) { set_out(KD_OUT_DDW + k, -1, 3, k); }
}

const IntegrationRule &KdvnsIntegrator::GetRule(const FiniteElement &el) const
{
   if (IntRule) { return *IntRule; }
   const int n = (nq > 0) ? nq : el.GetOrder() + 1;
   return GaussRule(el.GetGeomType(), n);
}

const real_t *KdvnsIntegrator::ShapeData(const FiniteElement &el,
                                         ElementTransformation &Tr,
                                         const IntegrationRule &ir)
{
   const int nd = el.GetDof(), dim = par.dim, np = ir.GetNPoints();
   const int stride = Stride(nd);
   const int e = Tr.ElementNo;
   if (use_cache)
   {
      if ((int) cache.size() <= e) { cache.resize(e + 1); }
      if ((int) cache[e].size() == stride*np) { return cache[e].data(); }
   }
   std::vector<real_t> &buf = use_cache ? cache[e] : work;
   buf.resize(stride*np);
   Vector sh(nd);
   DenseMatrix ds(nd, dim), hs(nd, nh);
   for (int q = 0; q < np; q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetIntPoint(&ip);
      el.CalcPhysShape(Tr, sh);
      el.CalcPhysDShape(Tr, ds);
      el.CalcPhysHessian(Tr, hs);
      real_t *d = buf.data() + q*stride;
      d[0] = ip.weight*Tr.Weight();
      for (int a = 0; a < nd; a++) { d[1 + a] = sh(a); }
      for (int k = 0; k < nd*dim; k++) { d[1 + nd + k] = ds.GetData()[k]; }
      for (int k = 0; k < nd*nh; k++) { d[1 + nd*(1 + dim) + k] = hs.GetData()[k]; }
   }
   return buf.data();
}

void KdvnsIntegrator::EvalPoint(int nd, const real_t *sd, const Vector &elfun,
                                const Vector &elrate)
{
   const int dim = par.dim;
   const real_t *N = sd + 1, *dN = sd + 1 + nd, *H = sd + 1 + nd*(1 + dim);
   for (int i = 0; i < KD_NIN; i++) { in[i] = 0.0; }
   const real_t *r = elfun.GetData(), *kr = elrate.GetData();
   for (int a = 0; a < nd; a++)
   {
      in[KD_IN_R] += N[a]*r[a];
      in[KD_IN_RT] += N[a]*kr[a];
      for (int j = 0; j < dim; j++) { in[KD_IN_GR + j] += dN[j*nd + a]*r[a]; }
      for (int h = 0; h < nh; h++) { in[KD_IN_HR + h] += H[h*nd + a]*r[a]; }
   }
   for (int c = 0; c < dim; c++)
   {
      const real_t *u = r + (1 + c)*nd, *ku = kr + (1 + c)*nd;
      for (int a = 0; a < nd; a++)
      {
         in[KD_IN_U + c] += N[a]*u[a];
         in[KD_IN_UT + c] += N[a]*ku[a];
         for (int j = 0; j < dim; j++)
         {
            in[KD_IN_GU + 3*c + j] += dN[j*nd + a]*u[a];
         }
      }
   }
}

real_t KdvnsIntegrator::InCoef(int s, int f, int a, int nd,
                               const real_t *sd) const
{
   if (in_field[s] != f) { return 0.0; }
   const int dim = par.dim, c = in_comp[s];
   real_t v = 0.0;
   switch (in_kind[s])
   {
      case 0: v = sd[1 + a]; break;
      case 1: v = sd[1 + nd + c*nd + a]; break;
      case 2: v = sd[1 + nd*(1 + dim) + c*nd + a]; break;
   }
   return in_rate[s] ? v : dt*v;
}

real_t KdvnsIntegrator::OutCoef(int o, int f, int a, int nd,
                                const real_t *sd) const
{
   const int dim = par.dim, c = out_comp[o];
   switch (out_kind[o])
   {
      case 0: return (out_field[o] == f) ? sd[1 + a] : 0.0;
      case 1: return (out_field[o] == f) ? sd[1 + nd + c*nd + a] : 0.0;
      case 3:
         if (f == 0) { return 0.0; }
         // d^2 N_a / dx_k dx_{f-1}
         return sd[1 + nd*(1 + dim) + kd_hidx(dim, c, f - 1)*nd + a];
   }
   return 0.0;
}

void KdvnsIntegrator::AssembleElementVector(const FiniteElement &el,
                                            ElementTransformation &Tr,
                                            const Vector &elfun,
                                            const Vector &elrate,
                                            Vector &elvect)
{
   const int nd = el.GetDof(), dim = par.dim, nf = dim + 1;
   elvect.SetSize(nd*nf);
   elvect = 0.0;
   par.dt = dt;

   const IntegrationRule &ir = GetRule(el);
   const real_t *sd0 = ShapeData(el, Tr, ir);
   const int stride = Stride(nd);
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const real_t *sd = sd0 + q*stride;
      EvalPoint(nd, sd, elfun, elrate);
      kdvns_residual(&par, in, out);
      const real_t w = sd[0];
      const real_t *N = sd + 1, *dN = sd + 1 + nd, *H = sd + 1 + nd*(1 + dim);
      for (int a = 0; a < nd; a++)
      {
         real_t rq = N[a]*out[KD_OUT_Q];
         for (int j = 0; j < dim; j++) { rq += dN[j*nd + a]*out[KD_OUT_GQ + j]; }
         elvect(a) += w*rq;
         for (int c = 0; c < dim; c++)
         {
            real_t rw = N[a]*out[KD_OUT_W + c];
            for (int j = 0; j < dim; j++)
            {
               rw += dN[j*nd + a]*out[KD_OUT_GW + 3*c + j];
               rw += H[kd_hidx(dim, j, c)*nd + a]*out[KD_OUT_DDW + j];
            }
            elvect((1 + c)*nd + a) += w*rw;
         }
      }
   }
}

void KdvnsIntegrator::AssembleElementGrad(const FiniteElement &el,
                                          ElementTransformation &Tr,
                                          const Vector &elfun,
                                          const Vector &elrate,
                                          DenseMatrix &elmat)
{
   const int nd = el.GetDof(), nf = par.dim + 1, ndt = nd*nf;
   const int ni = (int) in_act.size(), no = (int) out_act.size();
   elmat.SetSize(ndt);
   elmat = 0.0;
   par.dt = dt;

   DenseMatrix Bk(ni, ndt), Bout(no, ndt), Tc(no, ni), TB(no, ndt);
   const IntegrationRule &ir = GetRule(el);
   const real_t *sd0 = ShapeData(el, Tr, ir);
   const int stride = Stride(nd);
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const real_t *sd = sd0 + q*stride;
      EvalPoint(nd, sd, elfun, elrate);
      kdvns_tangent(&par, in, T);
      for (int o = 0; o < no; o++)
         for (int i = 0; i < ni; i++)
         {
            Tc(o, i) = T[out_act[o]*KD_NIN + in_act[i]];
         }
      const real_t w = sd[0];
      for (int f = 0; f < nf; f++)
         for (int a = 0; a < nd; a++)
         {
            const int col = f*nd + a;
            for (int i = 0; i < ni; i++) { Bk(i, col) = InCoef(in_act[i], f, a, nd, sd); }
            for (int o = 0; o < no; o++)
            {
               Bout(o, col) = w*OutCoef(out_act[o], f, a, nd, sd);
            }
         }
      Mult(Tc, Bk, TB);
      AddMultAtB(Bout, TB, elmat);
   }
}

bool KdvnsIntegrator::GetCeedInfo(const FiniteElementSpace &fes,
                                  ceed::TimeDepIntegratorInfo &info)
{
#ifdef MFEM_USE_CEED
   MFEM_VERIFY(fes.GetVDim() == par.dim + 1, "space with vdim = dim + 1 "
               "expected");
   ceed_ctx.assign(sizeof(KDCeedContext), 0);
   KDCeedContext &c = *reinterpret_cast<KDCeedContext *>(ceed_ctx.data());
   c.prm = par;
   info.residual_loc = kd_res_qf_loc;
   info.jacobian_loc = kd_jac_qf_loc;
   info.residual_qf = kd_res_qf;
   info.jacobian_qf = kd_jac_qf;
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
                      ElementTransformation &) -> const IntegrationRule &
   {
      return GetRule(*fe[0]);
   };
   return true;
#else
   return false;
#endif
}

} // namespace kdvns
} // namespace mfem
