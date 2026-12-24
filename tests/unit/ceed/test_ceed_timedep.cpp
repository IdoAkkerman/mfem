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

// libCEED path of BlockTimeDepNonlinearForm (UseCeed): the residual and the
// Jacobian action must equal the CPU form's Mult() and GetGradient() action
// to round-off, on H1 and NURBS meshes.

#include "mfem.hpp"
#include <cstring>
#include "unit_tests.hpp"
#include "timedep_test_integrator.hpp"
#ifdef MFEM_USE_CEED
#include "qf_timedep_hess_test.h"
#include "qf_timedep_vec_test.h"
#endif

using namespace mfem;
using namespace timedep_test;

namespace
{

// libCEED's /gpu/*/gen backends fail to launch the kernels of the large 3D
// non-tensor bases used here for order >= 2 (CUDA_ERROR_INVALID_VALUE in
// libCEED 1.1.2); these cases are skipped on those backends.
bool SkipOnGen(int dim, int order)
{
#ifdef MFEM_USE_CEED
   const char *res = nullptr;
   CeedGetResource(internal::ceed, &res);
   if (dim == 3 && order >= 2 && res && std::strstr(res, "/gen"))
   {
      WARN("skipped on " << res << ": 3D, order " << order);
      return true;
   }
#endif
   return false;
}

// Compare the CPU and the libCEED form on @a mesh with order @a order.
// Returns the number of element groups of the libCEED operator.
int CompareForms(Mesh &mesh, int order, bool hess, bool ess,
                 bool mixed = false)
{
   const int dim = mesh.Dimension();
   if (SkipOnGen(dim, order)) { return -1; }
   FiniteElementCollection *fec;
   if (mesh.IsNURBS()) { fec = new NURBSFECollection(order); }
   else { fec = new H1_FECollection(order, dim); }
   FiniteElementSpace fes_u(&mesh, fec, dim, Ordering::byNODES);
   FiniteElementSpace fes_p(&mesh, fec);
   Array<FiniteElementSpace *> spaces({&fes_u, &fes_p});
   Array<int> toff({0, fes_u.GetTrueVSize(), fes_p.GetTrueVSize()});
   toff.PartialSum();

   BlockTimeDepNonlinearForm cpu(spaces), gpu(spaces);
   cpu.AddTimeDepDomainIntegrator(new TDTestIntegrator(hess));
   gpu.AddTimeDepDomainIntegrator(new TDTestIntegrator(hess));
   if (mixed)
   {
      // A second integrator without a libCEED path stays on the CPU
      cpu.AddTimeDepDomainIntegrator(new TDTestIntegrator(hess, false, 0.5));
      gpu.AddTimeDepDomainIntegrator(new TDTestIntegrator(hess, false, 0.5));
   }
   gpu.UseCeed();
   if (ess)
   {
      Array<int> m_u(mesh.bdr_attributes.Max()), m_p(mesh.bdr_attributes.Max());
      m_u = 0; m_u[0] = 1; m_p = 0;
      Array<Array<int> *> markers({&m_u, &m_p});
      Array<Vector *> rhs({nullptr, nullptr});
      cpu.SetEssentialBC(markers, rhs);
      gpu.SetEssentialBC(markers, rhs);
   }

   const real_t t = 0.3, dt = 0.1;
   Vector x0(toff.Last()), k(toff.Last()), d(toff.Last());
   x0.Randomize(1); k.Randomize(2); d.Randomize(3);
   x0 -= 0.5; k -= 0.5; d -= 0.5;
   for (BlockTimeDepNonlinearForm *f : {&cpu, &gpu})
   {
      f->SetTimeAndStep(t, dt);
      f->SetInitialSolution(x0);
   }

   Vector y_cpu(toff.Last()), y_gpu(toff.Last());
   cpu.Mult(k, y_cpu);
   gpu.Mult(k, y_gpu);
   const real_t res_err = RelDiff(y_cpu, y_gpu);

   Operator &J_cpu = cpu.GetGradient(k);
   Operator &J_gpu = gpu.GetGradient(k);
   J_cpu.Mult(d, y_cpu);
   J_gpu.Mult(d, y_gpu);
   const real_t jac_err = RelDiff(y_cpu, y_gpu);

   if (mixed) { REQUIRE(gpu.GetCeedOperator(1) == nullptr); }
   const int ngroups = gpu.GetCeedOperator(0)->GetNumGroups();
   mfem::out << "  NE = " << mesh.GetNE() << ", order = " << order
             << ", groups = " << ngroups << ", residual diff = " << res_err
             << ", Jacobian diff = " << jac_err << '\n';
   REQUIRE(res_err < 1e-11);
   REQUIRE(jac_err < 1e-11);
   delete fec;
   return ngroups;
}

// Same comparison for the single-field TimeDepNonlinearForm. With @a mixed, a
// second integrator without a libCEED path stays on the CPU.
void CompareScalarForms(Mesh &mesh, int order, bool hess, bool ess, bool mixed)
{
   const int dim = mesh.Dimension();
   if (SkipOnGen(dim, order)) { return; }
   FiniteElementCollection *fec;
   if (mesh.IsNURBS()) { fec = new NURBSFECollection(order); }
   else { fec = new H1_FECollection(order, dim); }
   FiniteElementSpace fes(&mesh, fec);
   const int n = fes.GetTrueVSize();

   TimeDepNonlinearForm cpu(&fes), gpu(&fes);
   cpu.AddTimeDepDomainIntegrator(new TDScalarIntegrator(hess));
   gpu.AddTimeDepDomainIntegrator(new TDScalarIntegrator(hess));
   if (mixed)
   {
      cpu.AddTimeDepDomainIntegrator(new TDScalarIntegrator(hess, false, 0.5));
      gpu.AddTimeDepDomainIntegrator(new TDScalarIntegrator(hess, false, 0.5));
   }
   gpu.UseCeed();
   if (ess)
   {
      Array<int> marker(mesh.bdr_attributes.Max());
      marker = 0; marker[0] = 1;
      Array<int> ess_tdofs;
      fes.GetEssentialTrueDofs(marker, ess_tdofs);
      cpu.SetEssentialTrueDofs(ess_tdofs);
      gpu.SetEssentialTrueDofs(ess_tdofs);
   }

   const real_t t = 0.3, dt = 0.1;
   Vector x0(n), k(n), d(n);
   x0.Randomize(1); k.Randomize(2); d.Randomize(3);
   x0 -= 0.5; k -= 0.5; d -= 0.5;
   for (TimeDepNonlinearForm *f : {&cpu, &gpu})
   {
      f->SetTimeAndStep(t, dt);
      f->SetInitialSolution(x0);
   }

   Vector y_cpu(n), y_gpu(n);
   cpu.Mult(k, y_cpu);
   gpu.Mult(k, y_gpu);
   const real_t res_err = RelDiff(y_cpu, y_gpu);

   Operator &J_cpu = cpu.GetGradient(k);
   Operator &J_gpu = gpu.GetGradient(k);
   J_cpu.Mult(d, y_cpu);
   J_gpu.Mult(d, y_gpu);
   const real_t jac_err = RelDiff(y_cpu, y_gpu);

   REQUIRE(gpu.GetCeedOperator(0) != nullptr);
   if (mixed) { REQUIRE(gpu.GetCeedOperator(1) == nullptr); }
   mfem::out << "  scalar: NE = " << mesh.GetNE() << ", order = " << order
             << ", mixed = " << mixed << ", groups = "
             << gpu.GetCeedOperator(0)->GetNumGroups()
             << ", residual diff = " << res_err
             << ", Jacobian diff = " << jac_err << '\n';
   REQUIRE(res_err < 1e-11);
   REQUIRE(jac_err < 1e-11);
   delete fec;
}

// Check the number of element groups (-1: case skipped)
void CheckGroups(int groups, int expected)
{
   if (groups >= 0) { REQUIRE(groups == expected); }
}

// Curve a mesh: order-2 nodes, moved smoothly
void Curve(Mesh &mesh)
{
   mesh.SetCurvature(2);
   GridFunction &nodes = *mesh.GetNodes();
   const int dim = mesh.SpaceDimension();
   const int nd = nodes.FESpace()->GetNDofs();
   for (int i = 0; i < nd; i++)
   {
      Vector x(dim);
      for (int d = 0; d < dim; d++) { x(d) = nodes(nodes.FESpace()->DofToVDof(i, d)); }
      for (int d = 0; d < dim; d++)
      {
         nodes(nodes.FESpace()->DofToVDof(i, d)) +=
            0.05*sin(3.0*x((d + 1) % dim))*x(d)*(1.0 - x(d));
      }
   }
}

#ifdef MFEM_USE_CEED
/** Scalar integrator tested with the Hessian of the test functions
    (TimeDepIntegratorInfo::test_hess), see qf_timedep_hess_test.h. The CPU
    path tests with CalcPhysShape, CalcPhysDShape and CalcPhysHessian. */
class TDHessIntegrator : public TimeDepNonlinearFormIntegrator
{
   TDHessContext ctx;
   Vector sh;
   DenseMatrix dsh, hsh;

   static const IntegrationRule &Rule(const FiniteElement &fe)
   {
      return IntRules.Get(fe.GetGeomType(), 2*fe.GetOrder() + 1);
   }

   void Shapes(const FiniteElement &el, ElementTransformation &T)
   {
      const int dim = T.GetSpaceDim(), nd = el.GetDof();
      sh.SetSize(nd); dsh.SetSize(nd, dim); hsh.SetSize(nd, (dim*(dim+1))/2);
      el.CalcPhysShape(T, sh);
      el.CalcPhysDShape(T, dsh);
      el.CalcPhysHessian(T, hsh);
   }

   // Point quantities of the dof vectors x (value, gradient, Hessian) and k
   void Eval(int dim, const Vector &x, const Vector &k, TDHessPoint &s)
   {
      const int nh = (dim*(dim+1))/2;
      s.u = sh*x;
      s.k = sh*k;
      for (int j = 0; j < dim; j++)
      {
         s.g[j] = 0.0;
         for (int a = 0; a < sh.Size(); a++) { s.g[j] += dsh(a,j)*x(a); }
      }
      for (int h = 0; h < nh; h++)
      {
         s.h[h] = 0.0;
         for (int a = 0; a < sh.Size(); a++) { s.h[h] += hsh(a,h)*x(a); }
      }
   }

   real_t Test(int dim, int a, const TDHessResidual &r)
   {
      real_t v = sh(a)*r.rv;
      for (int j = 0; j < dim; j++) { v += dsh(a,j)*r.rg[j]; }
      for (int h = 0; h < (dim*(dim+1))/2; h++) { v += hsh(a,h)*r.rh[h]; }
      return v;
   }

public:
   TDHessIntegrator()
   {
      std::memset(&ctx, 0, sizeof(ctx));
      ctx.a = 0.7; ctx.b = 0.4; ctx.c = 0.3; ctx.e = 0.2;
   }

   void AssembleElementVector(const FiniteElement &el,
                              ElementTransformation &T, const Vector &x,
                              const Vector &k, Vector &y) override
   {
      const int dim = T.GetSpaceDim(), nd = el.GetDof();
      y.SetSize(nd); y = 0.0;
      const IntegrationRule &ir = Rule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         T.SetIntPoint(&ip);
         Shapes(el, T);
         TDHessPoint s;
         Eval(dim, x, k, s);
         TDHessResidual r;
         tdhess_residual(&ctx, dim, &s, &r);
         const real_t w = ip.weight*T.Weight();
         for (int a = 0; a < nd; a++) { y(a) += w*Test(dim, a, r); }
      }
   }

   void AssembleElementGrad(const FiniteElement &el,
                            ElementTransformation &T, const Vector &x,
                            const Vector &k, DenseMatrix &elmat) override
   {
      const int dim = T.GetSpaceDim(), nd = el.GetDof();
      const int nh = (dim*(dim+1))/2;
      elmat.SetSize(nd); elmat = 0.0;
      ctx.hdr.dt = dt;
      const IntegrationRule &ir = Rule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         T.SetIntPoint(&ip);
         Shapes(el, T);
         TDHessPoint s;
         Eval(dim, x, k, s);
         const real_t w = ip.weight*T.Weight();
         for (int b = 0; b < nd; b++)
         {
            TDHessPoint d;
            d.u = sh(b); d.k = 0.0;
            for (int j = 0; j < dim; j++) { d.g[j] = dsh(b,j); }
            for (int h = 0; h < nh; h++) { d.h[h] = hsh(b,h); }
            TDHessResidual r;
            tdhess_jvp(&ctx, dim, &s, &d, &r);
            for (int a = 0; a < nd; a++) { elmat(a,b) += w*Test(dim, a, r); }
         }
      }
   }

   bool GetCeedInfo(const FiniteElementSpace &,
                    ceed::TimeDepIntegratorInfo &info) override
   {
      info.residual_loc = tdhess_res_qf_loc;
      info.jacobian_loc = tdhess_jac_qf_loc;
      info.residual_qf = tdhess_res_qf;
      info.jacobian_qf = tdhess_jac_qf;
      info.state.resize(1); info.rate.resize(1); info.dir.resize(1);
      info.state[0].value = info.state[0].grad = info.state[0].hess = true;
      info.rate[0].value = true;
      info.dir[0] = info.state[0];
      info.test_value.assign(1, true);
      info.test_grad.assign(1, false);   // implied by test_hess
      info.test_hess.assign(1, true);
      info.ctx = &ctx;
      info.ctx_size = sizeof(ctx);
      info.rule = [](const Array<const FiniteElement *> &fe,
                     ElementTransformation &)
                  -> const IntegrationRule & { return Rule(*fe[0]); };
      return true;
   }
};

// CPU vs libCEED for TDHessIntegrator (Hessian test functions).
void CompareHessForms(Mesh &mesh, int order, bool ess)
{
   const int dim = mesh.Dimension();
   if (SkipOnGen(dim, order)) { return; }
   FiniteElementCollection *fec;
   if (mesh.IsNURBS()) { fec = new NURBSFECollection(order); }
   else { fec = new H1_FECollection(order, dim); }
   FiniteElementSpace fes(&mesh, fec);
   const int n = fes.GetTrueVSize();

   TimeDepNonlinearForm cpu(&fes), gpu(&fes);
   cpu.AddTimeDepDomainIntegrator(new TDHessIntegrator);
   gpu.AddTimeDepDomainIntegrator(new TDHessIntegrator);
   gpu.UseCeed();
   if (ess)
   {
      Array<int> marker(mesh.bdr_attributes.Max());
      marker = 0; marker[0] = 1;
      Array<int> ess_tdofs;
      fes.GetEssentialTrueDofs(marker, ess_tdofs);
      cpu.SetEssentialTrueDofs(ess_tdofs);
      gpu.SetEssentialTrueDofs(ess_tdofs);
   }

   const real_t t = 0.3, dt = 0.1;
   Vector x0(n), k(n), d(n);
   x0.Randomize(1); k.Randomize(2); d.Randomize(3);
   x0 -= 0.5; k -= 0.5; d -= 0.5;
   for (TimeDepNonlinearForm *f : {&cpu, &gpu})
   {
      f->SetTimeAndStep(t, dt);
      f->SetInitialSolution(x0);
   }
   Vector y_cpu(n), y_gpu(n);
   cpu.Mult(k, y_cpu);
   gpu.Mult(k, y_gpu);
   const real_t res_err = RelDiff(y_cpu, y_gpu);
   Operator &J_cpu = cpu.GetGradient(k);
   Operator &J_gpu = gpu.GetGradient(k);
   J_cpu.Mult(d, y_cpu);
   J_gpu.Mult(d, y_gpu);
   const real_t jac_err = RelDiff(y_cpu, y_gpu);
   REQUIRE(gpu.GetCeedOperator(0) != nullptr);
   mfem::out << "  Hessian test: NE = " << mesh.GetNE() << ", order = "
             << order << ", groups = " << gpu.GetCeedOperator(0)->GetNumGroups()
             << ", residual diff = " << res_err
             << ", Jacobian diff = " << jac_err << '\n';
   REQUIRE(res_err < 1e-11);
   REQUIRE(jac_err < 1e-11);
   delete fec;
}
/** Vector integrator with up to 4 coupled components in one field (vdim,
    ordered by nodes or by vdim), read and tested with value, gradient and
    Hessian, see qf_timedep_vec_test.h. */
class TDVecIntegrator : public TimeDepNonlinearFormIntegrator
{
   TDVecContext ctx;
   Vector sh;
   DenseMatrix dsh, hsh;

   static const IntegrationRule &Rule(const FiniteElement &fe)
   {
      return IntRules.Get(fe.GetGeomType(), 2*fe.GetOrder() + 1);
   }

   void Shapes(const FiniteElement &el, ElementTransformation &T)
   {
      const int dim = T.GetSpaceDim(), nd = el.GetDof();
      sh.SetSize(nd); dsh.SetSize(nd, dim); hsh.SetSize(nd, (dim*(dim+1))/2);
      el.CalcPhysShape(T, sh);
      el.CalcPhysDShape(T, dsh);
      el.CalcPhysHessian(T, hsh);
   }

   // Point quantities of the element vectors x and k (component c at c*nd)
   void Eval(int dim, const Vector &x, const Vector &k, TDVecPoint &s)
   {
      const int nh = (dim*(dim+1))/2, nd = sh.Size();
      for (int c = 0; c < ctx.nc; c++)
      {
         s.u[c] = s.k[c] = 0.0;
         for (int j = 0; j < dim; j++) { s.g[c][j] = 0.0; }
         for (int h = 0; h < nh; h++) { s.h[c][h] = 0.0; }
         for (int a = 0; a < nd; a++)
         {
            const real_t xa = x(c*nd + a);
            s.u[c] += sh(a)*xa;
            s.k[c] += sh(a)*k(c*nd + a);
            for (int j = 0; j < dim; j++) { s.g[c][j] += dsh(a,j)*xa; }
            for (int h = 0; h < nh; h++) { s.h[c][h] += hsh(a,h)*xa; }
         }
      }
   }

   // Element vector entry of component c, dof a
   real_t Test(int dim, int c, int a, const TDVecResidual &r)
   {
      real_t v = sh(a)*r.rv[c];
      for (int j = 0; j < dim; j++) { v += dsh(a,j)*r.rg[c][j]; }
      for (int h = 0; h < (dim*(dim+1))/2; h++) { v += hsh(a,h)*r.rh[c][h]; }
      return v;
   }

public:
   TDVecIntegrator(int nc)
   {
      std::memset(&ctx, 0, sizeof(ctx));
      ctx.a = 0.7; ctx.b = 0.4; ctx.c = 0.3; ctx.e = 0.2; ctx.nc = nc;
   }

   void AssembleElementVector(const FiniteElement &el,
                              ElementTransformation &T, const Vector &x,
                              const Vector &k, Vector &y) override
   {
      const int dim = T.GetSpaceDim(), nd = el.GetDof(), nc = ctx.nc;
      y.SetSize(nd*nc); y = 0.0;
      const IntegrationRule &ir = Rule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         T.SetIntPoint(&ip);
         Shapes(el, T);
         TDVecPoint s;
         Eval(dim, x, k, s);
         TDVecResidual r;
         tdvec_residual(&ctx, dim, &s, &r);
         const real_t w = ip.weight*T.Weight();
         for (int c = 0; c < nc; c++)
            for (int a = 0; a < nd; a++) { y(c*nd + a) += w*Test(dim, c, a, r); }
      }
   }

   void AssembleElementGrad(const FiniteElement &el,
                            ElementTransformation &T, const Vector &x,
                            const Vector &k, DenseMatrix &elmat) override
   {
      const int dim = T.GetSpaceDim(), nd = el.GetDof(), nc = ctx.nc;
      const int nh = (dim*(dim+1))/2;
      elmat.SetSize(nd*nc); elmat = 0.0;
      ctx.hdr.dt = dt;
      const IntegrationRule &ir = Rule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         T.SetIntPoint(&ip);
         Shapes(el, T);
         TDVecPoint s;
         Eval(dim, x, k, s);
         const real_t w = ip.weight*T.Weight();
         for (int e = 0; e < nc; e++)
            for (int b = 0; b < nd; b++)
            {
               TDVecPoint d;
               std::memset(&d, 0, sizeof(d));
               d.u[e] = sh(b);
               for (int j = 0; j < dim; j++) { d.g[e][j] = dsh(b,j); }
               for (int h = 0; h < nh; h++) { d.h[e][h] = hsh(b,h); }
               TDVecResidual r;
               tdvec_jvp(&ctx, dim, &s, &d, &r);
               for (int c = 0; c < nc; c++)
                  for (int a = 0; a < nd; a++)
                  {
                     elmat(c*nd + a, e*nd + b) += w*Test(dim, c, a, r);
                  }
            }
      }
   }

   bool GetCeedInfo(const FiniteElementSpace &fes,
                    ceed::TimeDepIntegratorInfo &info) override
   {
      MFEM_VERIFY(fes.GetVDim() == ctx.nc, "wrong vdim");
      info.residual_loc = tdvec_res_qf_loc;
      info.jacobian_loc = tdvec_jac_qf_loc;
      info.residual_qf = tdvec_res_qf;
      info.jacobian_qf = tdvec_jac_qf;
      info.state.resize(1); info.rate.resize(1); info.dir.resize(1);
      info.state[0].value = info.state[0].grad = info.state[0].hess = true;
      info.rate[0].value = true;
      info.dir[0] = info.state[0];
      info.test_value.assign(1, true);
      info.test_grad.assign(1, true);
      info.test_hess.assign(1, true);
      info.ctx = &ctx;
      info.ctx_size = sizeof(ctx);
      info.rule = [](const Array<const FiniteElement *> &fe,
                     ElementTransformation &)
                  -> const IntegrationRule & { return Rule(*fe[0]); };
      return true;
   }
};

// CPU vs libCEED for TDVecIntegrator (vdim nc, ordering ord).
void CompareVecForms(Mesh &mesh, int order, int nc, Ordering::Type ord,
                     bool ess)
{
   const int dim = mesh.Dimension();
   if (SkipOnGen(dim, order)) { return; }
   FiniteElementCollection *fec;
   if (mesh.IsNURBS()) { fec = new NURBSFECollection(order); }
   else { fec = new H1_FECollection(order, dim); }
   FiniteElementSpace fes(&mesh, fec, nc, ord);
   const int n = fes.GetTrueVSize();

   TimeDepNonlinearForm cpu(&fes), gpu(&fes);
   cpu.AddTimeDepDomainIntegrator(new TDVecIntegrator(nc));
   gpu.AddTimeDepDomainIntegrator(new TDVecIntegrator(nc));
   gpu.UseCeed();
   if (ess)
   {
      Array<int> marker(mesh.bdr_attributes.Max());
      marker = 0; marker[0] = 1;
      Array<int> ess_tdofs;
      fes.GetEssentialTrueDofs(marker, ess_tdofs);
      cpu.SetEssentialTrueDofs(ess_tdofs);
      gpu.SetEssentialTrueDofs(ess_tdofs);
   }

   const real_t t = 0.3, dt = 0.1;
   Vector x0(n), k(n), d(n);
   x0.Randomize(1); k.Randomize(2); d.Randomize(3);
   x0 -= 0.5; k -= 0.5; d -= 0.5;
   for (TimeDepNonlinearForm *f : {&cpu, &gpu})
   {
      f->SetTimeAndStep(t, dt);
      f->SetInitialSolution(x0);
   }
   Vector y_cpu(n), y_gpu(n);
   cpu.Mult(k, y_cpu);
   gpu.Mult(k, y_gpu);
   const real_t res_err = RelDiff(y_cpu, y_gpu);
   Operator &J_cpu = cpu.GetGradient(k);
   Operator &J_gpu = gpu.GetGradient(k);
   J_cpu.Mult(d, y_cpu);
   J_gpu.Mult(d, y_gpu);
   const real_t jac_err = RelDiff(y_cpu, y_gpu);
   REQUIRE(gpu.GetCeedOperator(0) != nullptr);
   mfem::out << "  vector test: vdim = " << nc << ", ordering = " << ord
             << ", NE = " << mesh.GetNE() << ", order = " << order
             << ", groups = " << gpu.GetCeedOperator(0)->GetNumGroups()
             << ", residual diff = " << res_err
             << ", Jacobian diff = " << jac_err << '\n';
   REQUIRE(res_err < 1e-11);
   REQUIRE(jac_err < 1e-11);
   delete fec;
}
#endif

} // anonymous namespace

TEST_CASE("CEED time-dependent block form, H1", "[CEED][CeedTimeDep]")
{
   const bool hess = GENERATE(false, true);
   const int order = GENERATE(1, 2);
   SECTION("quads")
   {
      Mesh mesh = Mesh::MakeCartesian2D(3, 2, Element::QUADRILATERAL, true,
                                        1.0, 0.8);
      CheckGroups(CompareForms(mesh, order, hess, false), 1);
   }
   SECTION("curved quads, essential bc")
   {
      Mesh mesh = Mesh::MakeCartesian2D(3, 3, Element::QUADRILATERAL, true);
      Curve(mesh);
      CheckGroups(CompareForms(mesh, order, hess, true), 1);
   }
   SECTION("hexes")
   {
      Mesh mesh = Mesh::MakeCartesian3D(2, 2, 2, Element::HEXAHEDRON,
                                        1.0, 0.9, 1.1);
      CheckGroups(CompareForms(mesh, order, hess, false), 1);
   }
   SECTION("curved hexes")
   {
      Mesh mesh = Mesh::MakeCartesian3D(2, 2, 2, Element::HEXAHEDRON);
      Curve(mesh);
      CheckGroups(CompareForms(mesh, order, hess, true), 1);
   }
   SECTION("curved quads, essential bc, CPU integrator added")
   {
      Mesh mesh = Mesh::MakeCartesian2D(3, 3, Element::QUADRILATERAL, true);
      Curve(mesh);
      CheckGroups(CompareForms(mesh, order, hess, true, true), 1);
   }
   SECTION("triangles")
   {
      Mesh mesh = Mesh::MakeCartesian2D(2, 2, Element::TRIANGLE, true);
      CheckGroups(CompareForms(mesh, order, hess, false), 1);
   }
}

TEST_CASE("CEED time-dependent block form, NURBS", "[CEED][CeedTimeDep]")
{
   const bool hess = GENERATE(false, true);
   SECTION("square-nurbs, uniform knots")
   {
      Mesh mesh("../../data/square-nurbs.mesh", 1, 1);
      mesh.DegreeElevate(1);
      mesh.UniformRefinement();
      mesh.UniformRefinement();
      CheckGroups(CompareForms(mesh, 2, hess, true), 9);
   }
   SECTION("square-nurbs, non-uniform knots")
   {
      Mesh mesh("../../data/square-nurbs.mesh", 1, 1);
      mesh.DegreeElevate(1);
      Array<Vector *> kv(mesh.NURBSExt()->GetNKV());
      for (int i = 0; i < kv.Size(); i++)
      {
         kv[i] = new Vector({0.05, 0.15, 0.2, 0.6 + 0.1*i});
      }
      mesh.KnotInsert(kv);
      for (Vector *v : kv) { delete v; }
      CompareForms(mesh, 3, hess, false);
   }
   SECTION("disc-nurbs (rational, curved)")
   {
      Mesh mesh("../../data/disc-nurbs.mesh", 1, 1);
      mesh.UniformRefinement();
      CompareForms(mesh, 2, hess, true);
   }
   SECTION("cube-nurbs (3D)")
   {
      Mesh mesh("../../data/cube-nurbs.mesh", 1, 1);
      mesh.DegreeElevate(1);
      mesh.UniformRefinement();
      CheckGroups(CompareForms(mesh, 2, hess, true), 8);
   }
   SECTION("pipe-nurbs (3D, rational)")
   {
      Mesh mesh("../../data/pipe-nurbs.mesh", 1, 1);
      CompareForms(mesh, 2, hess, false);
   }
}

TEST_CASE("CEED time-dependent form, single field", "[CEED][CeedTimeDep]")
{
   const bool hess = GENERATE(false, true);
   const bool mixed = GENERATE(false, true);
   SECTION("curved quads, essential bc")
   {
      Mesh mesh = Mesh::MakeCartesian2D(3, 3, Element::QUADRILATERAL, true);
      Curve(mesh);
      CompareScalarForms(mesh, 2, hess, true, mixed);
   }
   SECTION("hexes")
   {
      Mesh mesh = Mesh::MakeCartesian3D(2, 2, 2, Element::HEXAHEDRON,
                                        1.0, 0.9, 1.1);
      CompareScalarForms(mesh, 2, hess, true, mixed);
   }
   SECTION("disc-nurbs")
   {
      Mesh mesh("../../data/disc-nurbs.mesh", 1, 1);
      mesh.UniformRefinement();
      CompareScalarForms(mesh, 2, hess, true, mixed);
   }
}

#ifdef MFEM_USE_CEED
TEST_CASE("CEED time-dependent form, Hessian test functions",
          "[CEED][CeedTimeDep]")
{
   SECTION("quads")
   {
      const int order = GENERATE(2, 3);
      Mesh mesh = Mesh::MakeCartesian2D(3, 2, Element::QUADRILATERAL, true,
                                        1.0, 0.8);
      CompareHessForms(mesh, order, false);
   }
   SECTION("curved quads, essential bc")
   {
      const int order = GENERATE(2, 3);
      Mesh mesh = Mesh::MakeCartesian2D(3, 3, Element::QUADRILATERAL, true);
      Curve(mesh);
      CompareHessForms(mesh, order, true);
   }
   SECTION("triangles")
   {
      Mesh mesh = Mesh::MakeCartesian2D(2, 2, Element::TRIANGLE, true);
      CompareHessForms(mesh, 2, false);
   }
   SECTION("curved hexes")
   {
      Mesh mesh = Mesh::MakeCartesian3D(2, 2, 2, Element::HEXAHEDRON);
      Curve(mesh);
      CompareHessForms(mesh, 2, true);
   }
   SECTION("square-nurbs")
   {
      Mesh mesh("../../data/square-nurbs.mesh", 1, 1);
      mesh.DegreeElevate(1);
      mesh.UniformRefinement();
      CompareHessForms(mesh, 2, false);
   }
   SECTION("disc-nurbs (rational, curved)")
   {
      Mesh mesh("../../data/disc-nurbs.mesh", 1, 1);
      mesh.UniformRefinement();
      CompareHessForms(mesh, 2, true);
   }
   SECTION("cube-nurbs (3D)")
   {
      Mesh mesh("../../data/cube-nurbs.mesh", 1, 1);
      mesh.DegreeElevate(1);
      CompareHessForms(mesh, 2, false);
   }
}
#endif

#ifdef MFEM_USE_CEED
TEST_CASE("CEED time-dependent form, vector field with 4 components",
          "[CEED][CeedTimeDep]")
{
   const int nc = GENERATE(3, 4);
   SECTION("quads, by nodes")
   {
      Mesh mesh = Mesh::MakeCartesian2D(3, 2, Element::QUADRILATERAL, true,
                                        1.0, 0.8);
      CompareVecForms(mesh, 2, nc, Ordering::byNODES, false);
   }
   SECTION("curved quads, by vdim, essential bc")
   {
      Mesh mesh = Mesh::MakeCartesian2D(3, 3, Element::QUADRILATERAL, true);
      Curve(mesh);
      CompareVecForms(mesh, 2, nc, Ordering::byVDIM, true);
   }
   SECTION("curved hexes")
   {
      Mesh mesh = Mesh::MakeCartesian3D(2, 2, 2, Element::HEXAHEDRON);
      Curve(mesh);
      CompareVecForms(mesh, 2, nc, Ordering::byNODES, true);
   }
   SECTION("square-nurbs")
   {
      Mesh mesh("../../data/square-nurbs.mesh", 1, 1);
      mesh.DegreeElevate(1);
      mesh.UniformRefinement();
      CompareVecForms(mesh, 2, nc, Ordering::byNODES, false);
   }
   SECTION("disc-nurbs (rational, curved)")
   {
      Mesh mesh("../../data/disc-nurbs.mesh", 1, 1);
      mesh.UniformRefinement();
      CompareVecForms(mesh, 2, nc, Ordering::byVDIM, true);
   }
   SECTION("cube-nurbs (3D)")
   {
      Mesh mesh("../../data/cube-nurbs.mesh", 1, 1);
      mesh.DegreeElevate(1);
      CompareVecForms(mesh, 2, nc, Ordering::byNODES, false);
   }
}
#endif
