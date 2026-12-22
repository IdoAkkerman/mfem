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

// Time-dependent block test integrator with a CPU path and a libCEED path,
// both built on the pointwise functions of qf_timedep_test.h. Used by
// test_ceed_timedep.cpp (serial) and ptest_ceed_timedep.cpp (parallel).

#ifndef MFEM_TEST_TIMEDEP_INTEGRATOR_HPP
#define MFEM_TEST_TIMEDEP_INTEGRATOR_HPP

#include "mfem.hpp"
#include "qf_timedep_test.h"
#include <cmath>
#include <functional>

namespace timedep_test
{

using namespace mfem;

inline real_t q0_fun(const Vector &x, real_t t) { return 1.0 + x(0)*x(0) + 0.5*t; }
inline real_t q1_fun(const Vector &x, real_t t) { return 2.0 + sin(t)*x(1); }

class TDTestIntegrator : public BlockTimeDepNonlinearFormIntegrator
{
   TDTestContext ctx;
   FunctionCoefficient q0, q1;
   Vector shu, shp;
   DenseMatrix dshu, dshp, hshu, hshp;

   static const IntegrationRule &Rule(const FiniteElement &fe)
   {
      return IntRules.Get(fe.GetGeomType(), 2*fe.GetOrder() + 1);
   }

   // State at the integration point of T
   void EvalState(const Array<const FiniteElement *> &el,
                  ElementTransformation &T,
                  const Array<const Vector *> &elx,
                  const Array<const Vector *> &elk,
                  TDTestPoint<double> &s)
   {
      const int dim = T.GetSpaceDim(), nh = (dim*(dim+1))/2;
      const int nu = el[0]->GetDof(), np = el[1]->GetDof();
      shu.SetSize(nu); dshu.SetSize(nu, dim); hshu.SetSize(nu, nh);
      shp.SetSize(np); dshp.SetSize(np, dim); hshp.SetSize(np, nh);
      el[0]->CalcPhysShape(T, shu);
      el[0]->CalcPhysDShape(T, dshu);
      el[1]->CalcPhysShape(T, shp);
      el[1]->CalcPhysDShape(T, dshp);
      if (ctx.hess)
      {
         el[0]->CalcPhysHessian(T, hshu);
         el[1]->CalcPhysHessian(T, hshp);
      }
      else { hshu = 0.0; hshp = 0.0; }
      const Vector &xu = *elx[0], &ku = *elk[0], &xp = *elx[1], &kp = *elk[1];
      for (int i = 0; i < dim; i++)
      {
         s.u[i] = s.ku[i] = 0.0;
         for (int j = 0; j < dim; j++) { s.gu[i][j] = 0.0; }
         for (int h = 0; h < nh; h++) { s.hu[i][h] = 0.0; }
         for (int a = 0; a < nu; a++)
         {
            s.u[i] += shu(a)*xu(a + i*nu);
            s.ku[i] += shu(a)*ku(a + i*nu);
            for (int j = 0; j < dim; j++) { s.gu[i][j] += dshu(a,j)*xu(a + i*nu); }
            for (int h = 0; h < nh; h++) { s.hu[i][h] += hshu(a,h)*xu(a + i*nu); }
         }
      }
      s.p = shp*xp;
      s.kp = shp*kp;
      for (int j = 0; j < dim; j++)
      {
         s.gp[j] = s.gkp[j] = 0.0;
         for (int a = 0; a < np; a++)
         {
            s.gp[j] += dshp(a,j)*xp(a);
            s.gkp[j] += dshp(a,j)*kp(a);
         }
      }
      for (int h = 0; h < nh; h++)
      {
         s.hp[h] = 0.0;
         for (int a = 0; a < np; a++) { s.hp[h] += hshp(a,h)*xp(a); }
      }
   }

   // Add w * (test functions . r) to the element vectors / matrix columns
   void Test(int dim, real_t w, const TDTestResidual<double> &r,
             real_t *yu, real_t *yp)
   {
      const int nu = shu.Size(), np = shp.Size();
      for (int i = 0; i < dim; i++)
      {
         for (int a = 0; a < nu; a++)
         {
            real_t v = shu(a)*r.rvu[i];
            for (int j = 0; j < dim; j++) { v += dshu(a,j)*r.rgu[i][j]; }
            yu[a + i*nu] += w*v;
         }
      }
      for (int a = 0; a < np; a++)
      {
         real_t v = shp(a)*r.rvp;
         for (int j = 0; j < dim; j++) { v += dshp(a,j)*r.rgp[j]; }
         yp[a] += w*v;
      }
   }

public:
   TDTestIntegrator(bool hess)
      : q0(q0_fun), q1(q1_fun)
   {
      ctx.hdr.t = 0.0; ctx.hdr.dt = 0.0; ctx.hdr.dim = 0;
      ctx.hdr.rational = 0; ctx.hdr.hess_geo = 0; ctx.hdr.pad = 0;
      ctx.a = 0.7; ctx.b = 0.4; ctx.c = 0.3;
      ctx.hess = hess ? 1 : 0; ctx.pad = 0;
   }

   void SetTime(const real_t &t) override
   {
      ctx.hdr.t = t; q0.SetTime(t); q1.SetTime(t);
   }

   void AssembleElementVector(const Array<const FiniteElement *> &el,
                              ElementTransformation &T,
                              const Array<const Vector *> &elx,
                              const Array<const Vector *> &elk,
                              const Array<Vector *> &ely) override
   {
      const int dim = T.GetSpaceDim();
      const int nu = el[0]->GetDof(), np = el[1]->GetDof();
      ely[0]->SetSize(nu*dim); *ely[0] = 0.0;
      ely[1]->SetSize(np); *ely[1] = 0.0;
      ctx.hdr.dt = dt;
      const IntegrationRule &ir = Rule(*el[0]);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         T.SetIntPoint(&ip);
         TDTestPoint<double> s;
         EvalState(el, T, elx, elk, s);
         TDTestResidual<double> r;
         tdtest_residual<double>(&ctx, dim, q0.Eval(T, ip), q1.Eval(T, ip),
                                 s, r);
         Test(dim, ip.weight*T.Weight(), r, ely[0]->GetData(),
              ely[1]->GetData());
      }
   }

   void AssembleElementGrad(const Array<const FiniteElement *> &el,
                            ElementTransformation &T,
                            const Array<const Vector *> &elx,
                            const Array<const Vector *> &elk,
                            const Array2D<DenseMatrix *> &elmats) override
   {
      const int dim = T.GetSpaceDim(), nh = (dim*(dim+1))/2;
      const int nu = el[0]->GetDof(), np = el[1]->GetDof();
      const int n[2] = {nu*dim, np};
      for (int i = 0; i < 2; i++)
         for (int j = 0; j < 2; j++)
         {
            elmats(i,j)->SetSize(n[i], n[j]);
            *elmats(i,j) = 0.0;
         }
      ctx.hdr.dt = dt;
      Vector cu(nu*dim), cp(np);
      const IntegrationRule &ir = Rule(*el[0]);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         T.SetIntPoint(&ip);
         TDTestPoint<double> s;
         EvalState(el, T, elx, elk, s);
         const real_t a0 = q0.Eval(T, ip), a1 = q1.Eval(T, ip);
         const real_t w = ip.weight*T.Weight();
         for (int f = 0; f < 2; f++)
         {
            for (int b = 0; b < n[f]; b++)
            {
               TDTestPoint<double> d;
               for (int i = 0; i < 3; i++)
               {
                  d.ku[i] = d.gkp[i] = 0.0;
                  for (int j = 0; j < 3; j++) { d.gu[i][j] = 0.0; }
                  for (int h = 0; h < 6; h++) { d.hu[i][h] = 0.0; }
               }
               for (int h = 0; h < 6; h++) { d.hp[h] = 0.0; }
               d.kp = 0.0;
               if (f == 0)
               {
                  const int a = b % nu, c = b / nu;
                  d.ku[c] = shu(a);
                  for (int j = 0; j < dim; j++) { d.gu[c][j] = dshu(a,j); }
                  for (int h = 0; h < nh; h++) { d.hu[c][h] = hshu(a,h); }
               }
               else
               {
                  d.kp = shp(b);
                  for (int j = 0; j < dim; j++) { d.gkp[j] = dshp(b,j); }
                  for (int h = 0; h < nh; h++) { d.hp[h] = hshp(b,h); }
               }
               TDTestResidual<double> r;
               tdtest_jvp(&ctx, dim, a0, a1, s, d, r);
               cu = 0.0; cp = 0.0;
               Test(dim, w, r, cu.GetData(), cp.GetData());
               for (int i = 0; i < n[0]; i++) { (*elmats(0,f))(i,b) += cu(i); }
               for (int i = 0; i < n[1]; i++) { (*elmats(1,f))(i,b) += cp(i); }
            }
         }
      }
   }

   bool GetCeedInfo(const Array<FiniteElementSpace *> &fes,
                    ceed::TimeDepIntegratorInfo &info) override
   {
#ifdef MFEM_USE_CEED
      info.residual_loc = tdtest_res_qf_loc;
      info.jacobian_loc = tdtest_jac_qf_loc;
      info.residual_qf = tdtest_res_qf;
      info.jacobian_qf = tdtest_jac_qf;
      const bool h = ctx.hess;
      info.state.resize(2); info.rate.resize(2); info.dir.resize(2);
      for (int s = 0; s < 2; s++)
      {
         info.state[s].value = info.state[s].grad = true;
         info.state[s].hess = h;
         info.dir[s] = info.state[s];
      }
      info.rate[0].value = true;
      info.rate[1].value = info.rate[1].grad = true;
      info.test_value.assign(2, true);
      info.test_grad.assign(2, true);
      info.ctx = &ctx;
      info.ctx_size = sizeof(ctx);
      info.n_qcoeff = 2;
      info.qcoeff = [this](ElementTransformation &T, const IntegrationPoint &ip,
                           real_t *out)
      {
         out[0] = q0.Eval(T, ip);
         out[1] = q1.Eval(T, ip);
      };
      info.qcoeff_set_time = [this](real_t t) { q0.SetTime(t); q1.SetTime(t); };
      info.rule = [](const Array<const FiniteElement *> &fe,
                     ElementTransformation &)
                  -> const IntegrationRule & { return Rule(*fe[0]); };
      return true;
#else
      return false;
#endif
   }
};

/// Relative max-norm difference.
inline real_t RelDiff(const Vector &a, const Vector &b)
{
   Vector d(a);
   d -= b;
   const real_t na = a.Normlinf();
   return d.Normlinf()/(na > 0.0 ? na : 1.0);
}

} // namespace timedep_test

#endif
