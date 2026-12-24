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
#include "qf_timedep_many_test.h"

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

namespace
{

// Block test integrator with TDM_NF scalar fields (qf_timedep_many_test.h):
// more than CEED_FIELD_MAX = 16 QFunction fields (inputs and outputs). CPU
// residual only; the libCEED Jacobian is checked against finite differences.
class TDManyIntegrator : public BlockTimeDepNonlinearFormIntegrator
{
   TDManyContext ctx;
   static const IntegrationRule &Rule(const FiniteElement &fe)
   {
      return IntRules.Get(fe.GetGeomType(), 2*fe.GetOrder() + 1);
   }
public:
   TDManyIntegrator()
   {
      std::memset(&ctx, 0, sizeof(ctx));
      ctx.a = 0.7; ctx.b = 0.4; ctx.c = 0.3;
   }

   void AssembleElementVector(const Array<const FiniteElement *> &el,
                              ElementTransformation &T,
                              const Array<const Vector *> &elx,
                              const Array<const Vector *> &elk,
                              const Array<Vector *> &ely) override
   {
      const int dim = T.GetSpaceDim(), nd = el[0]->GetDof();
      ctx.hdr.dt = dt;
      Vector sh(nd);
      DenseMatrix ds(nd, dim);
      for (int s = 0; s < TDM_NF; s++) { ely[s]->SetSize(nd); *ely[s] = 0.0; }
      const IntegrationRule &ir = Rule(*el[0]);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         T.SetIntPoint(&ip);
         el[0]->CalcPhysShape(T, sh);
         el[0]->CalcPhysDShape(T, ds);
         double y[TDM_NF], k[TDM_NF], gy[TDM_NF][3], gk[TDM_NF][3];
         for (int s = 0; s < TDM_NF; s++)
         {
            y[s] = sh*(*elx[s]);
            k[s] = sh*(*elk[s]);
            for (int j = 0; j < dim; j++)
            {
               gy[s][j] = gk[s][j] = 0.0;
               for (int a = 0; a < nd; a++)
               {
                  gy[s][j] += ds(a,j)*(*elx[s])(a);
                  gk[s][j] += ds(a,j)*(*elk[s])(a);
               }
            }
         }
         double rv[TDM_NF], rg[TDM_NF][3];
         tdm_point(&ctx, dim, y, gy, k, gk, nullptr, nullptr, 0, rv, rg);
         const real_t w = ip.weight*T.Weight();
         for (int s = 0; s < TDM_NF; s++)
         {
            for (int a = 0; a < nd; a++)
            {
               real_t v = sh(a)*rv[s];
               for (int j = 0; j < dim; j++) { v += ds(a,j)*rg[s][j]; }
               (*ely[s])(a) += w*v;
            }
         }
      }
   }

   bool GetCeedInfo(const Array<FiniteElementSpace *> &fes,
                    ceed::TimeDepIntegratorInfo &info) override
   {
#ifdef MFEM_USE_CEED
      info.residual_loc = tdm_res_qf_loc;
      info.jacobian_loc = tdm_jac_qf_loc;
      info.residual_qf = tdm_res_qf;
      info.jacobian_qf = tdm_jac_qf;
      info.state.resize(TDM_NF); info.rate.resize(TDM_NF);
      info.dir.resize(TDM_NF);
      for (int s = 0; s < TDM_NF; s++)
      {
         info.state[s].value = info.state[s].grad = true;
         info.rate[s] = info.dir[s] = info.state[s];
      }
      info.test_value.assign(TDM_NF, true);
      info.test_grad.assign(TDM_NF, true);
      info.ctx = &ctx;
      info.ctx_size = sizeof(ctx);
      info.rule = [](const Array<const FiniteElement *> &fe,
                     ElementTransformation &)
                  -> const IntegrationRule & { return Rule(*fe[0]); };
      return true;
#else
      return false;
#endif
   }
};

// CPU vs libCEED residual, libCEED Jacobian vs finite differences of the CPU
// residual, for TDM_NF scalar fields on @a mesh. The libCEED form is built
// and destroyed @a reps times (CeedOperatorDestroy with > 16 fields).
void CompareManyForms(Mesh &mesh, int order, int reps = 3)
{
   FiniteElementCollection *fec;
   if (mesh.IsNURBS()) { fec = new NURBSFECollection(order); }
   else { fec = new H1_FECollection(order, mesh.Dimension()); }
   FiniteElementSpace fes(&mesh, fec);
   Array<FiniteElementSpace *> spaces(TDM_NF);
   spaces = &fes;
   const int n = fes.GetTrueVSize(), N = TDM_NF*n;

   BlockTimeDepNonlinearForm cpu(spaces);
   cpu.AddTimeDepDomainIntegrator(new TDManyIntegrator);
   const real_t t = 0.3, dt = 0.1, eps = 1e-5;
   Vector x0(N), k(N), d(N), y_cpu(N), y_gpu(N), j_gpu(N), kp(N), km(N),
          fd(N);
   x0.Randomize(1); k.Randomize(2); d.Randomize(3);
   x0 -= 0.5; k -= 0.5; d -= 0.5;
   cpu.SetTimeAndStep(t, dt);
   cpu.SetInitialSolution(x0);
   cpu.Mult(k, y_cpu);
   add(k, eps, d, kp);
   add(k, -eps, d, km);
   cpu.Mult(kp, fd);
   cpu.Mult(km, j_gpu);
   fd -= j_gpu;
   fd /= 2*eps;

   for (int r = 0; r < reps; r++)
   {
      BlockTimeDepNonlinearForm gpu(spaces);
      gpu.AddTimeDepDomainIntegrator(new TDManyIntegrator);
      gpu.UseCeed();
      gpu.SetTimeAndStep(t, dt);
      gpu.SetInitialSolution(x0);
      gpu.Mult(k, y_gpu);
      gpu.GetGradient(k).Mult(d, j_gpu);
      const real_t res_err = RelDiff(y_cpu, y_gpu);
      const real_t jac_err = RelDiff(fd, j_gpu);
      if (r == 0)
      {
         mfem::out << "  " << TDM_NF << " fields: NE = " << mesh.GetNE()
                   << ", order = " << order << ", groups = "
                   << gpu.GetCeedOperator(0)->GetNumGroups()
                   << ", residual diff = " << res_err
                   << ", Jacobian vs FD = " << jac_err << '\n';
      }
      REQUIRE(res_err < 1e-11);
      REQUIRE(jac_err < 1e-7);
   }
   delete fec;
}

} // anonymous namespace

TEST_CASE("CEED time-dependent block form, many fields", "[CEED][CeedTimeDep]")
{
   // 6 scalar fields: 13 QFunction inputs and 12 outputs (> CEED_FIELD_MAX)
   SECTION("segments (1D)")
   {
      Mesh mesh = Mesh::MakeCartesian1D(6);
      CompareManyForms(mesh, 2);
   }
   SECTION("quads")
   {
      Mesh mesh = Mesh::MakeCartesian2D(3, 3, Element::QUADRILATERAL);
      CompareManyForms(mesh, 2);
   }
   SECTION("square-nurbs")
   {
      Mesh mesh("../../data/square-nurbs.mesh");
      mesh.UniformRefinement();
      CompareManyForms(mesh, 2);
   }
}
