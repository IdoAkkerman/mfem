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

// Optional L-vector maps of TimeDepIntegratorInfo (map_state, map_dir,
// map_out): the mapped operator must equal the plain operator applied to the
// mapped vectors, and its output must be mapped before it is added to y.
TEST_CASE("CEED time-dependent operator, L-vector maps", "[CEED][CeedTimeDep]")
{
#ifdef MFEM_USE_CEED
   const bool hess = GENERATE(false, true);
   Mesh mesh = Mesh::MakeCartesian2D(3, 2, Element::QUADRILATERAL, true);
   Curve(mesh);
   H1_FECollection fec(2, 2);
   FiniteElementSpace fes_u(&mesh, &fec, 2, Ordering::byNODES);
   FiniteElementSpace fes_p(&mesh, &fec);
   Array<FiniteElementSpace *> spaces({&fes_u, &fes_p});
   Array<int> off({0, fes_u.GetVSize(), fes_p.GetVSize()});
   off.PartialSum();
   const int n = off.Last();

   TDTestIntegrator integ(hess);
   ceed::TimeDepIntegratorInfo info;
   REQUIRE(integ.GetCeedInfo(spaces, info));
   ceed::TimeDepOperator plain(spaces, off, info);

   // Nonlinear state map, linear direction and output maps
   int calls[4] = {0, 0, 0, 0};
   auto fx = [](real_t v) { return v + 0.3*v*v; };
   info.map_state = [&](bool jac, real_t, real_t dt, const Vector &x,
                        const Vector &k, Vector &xm, Vector &km)
   {
      calls[jac ? 1 : 0]++;
      const real_t *xh = x.HostRead(), *kh = k.HostRead();
      real_t *xmh = xm.HostWrite(), *kmh = km.HostWrite();
      for (int i = 0; i < x.Size(); i++)
      {
         xmh[i] = fx(xh[i]);
         kmh[i] = xh[i] - dt*kh[i];
      }
   };
   info.map_dir = [&](const Vector &d, Vector &dm)
   {
      calls[2]++;
      const real_t *dh = d.HostRead();
      real_t *dmh = dm.HostWrite();
      for (int i = 0; i < d.Size(); i++) { dmh[i] = (1.0 + (i % 3))*dh[i]; }
   };
   info.map_out = [&](bool jac, Vector &r)
   {
      calls[3]++;
      real_t *rh = r.HostReadWrite();
      for (int i = 0; i < r.Size(); i++) { rh[i] *= jac ? -0.5 : 2.0 + (i % 2); }
   };
   ceed::TimeDepOperator mapped(spaces, off, info);

   const real_t t = 0.3, dt = 0.1;
   Vector x(n), k(n), d(n), y0(n), y1(n);
   x.Randomize(1); k.Randomize(2); d.Randomize(3);
   x -= 0.5; k -= 0.5; d -= 0.5;
   // the mapped vectors
   Vector xm(n), km(n), dm(n);
   for (int i = 0; i < n; i++)
   {
      xm(i) = fx(x(i));
      km(i) = x(i) - dt*k(i);
      dm(i) = (1.0 + (i % 3))*d(i);
   }

   // Residual; y holds a nonzero value to check the addition
   y0 = 1.0; y1 = 1.0;
   Vector r(n);
   r = 0.0;
   plain.AddMult(t, dt, xm, km, r);
   r.HostRead();   // r may have been written on the device
   y0.HostReadWrite();
   for (int i = 0; i < n; i++) { y0(i) += (2.0 + (i % 2))*r(i); }
   mapped.AddMult(t, dt, x, k, y1);
   const real_t res_err = RelDiff(y0, y1);
   Vector ym(y1);

   // Jacobian action
   plain.SetLinearizationPoint(t, dt, xm, km);
   mapped.SetLinearizationPoint(t, dt, x, k);
   r = 0.0;
   plain.AddMultJacobian(dm, r);
   y0 = 1.0; y1 = 1.0;
   y0.Add(-0.5, r);
   mapped.AddMultJacobian(d, y1);
   const real_t jac_err = RelDiff(y0, y1);

   mfem::out << "  maps: residual diff = " << res_err << ", Jacobian diff = "
             << jac_err << '\n';
   REQUIRE(res_err < 1e-13);
   REQUIRE(jac_err < 1e-13);
   REQUIRE(calls[0] == 1);
   REQUIRE(calls[1] == 1);
   REQUIRE(calls[2] == 1);
   REQUIRE(calls[3] == 2);
   // the maps change the result (the test is not trivial)
   y0 = 1.0;
   plain.AddMult(t, dt, x, k, y0);
   REQUIRE(RelDiff(y0, ym) > 1e-3);
#endif
}

// Stored linearization (TimeDepIntegratorInfo::n_qdata): a Jacobian that
// reads the linearization state from quadrature-point data written at
// SetLinearizationPoint() equals the recomputing Jacobian, also after the
// linearization point has changed.
TEST_CASE("CEED time-dependent operator, stored linearization",
          "[CEED][CeedTimeDep]")
{
#ifdef MFEM_USE_CEED
   const bool hess = GENERATE(false, true);
   const bool nurbs = GENERATE(false, true);
   Mesh mesh = nurbs ? Mesh("../../data/disc-nurbs.mesh", 1, 1) :
               Mesh::MakeCartesian2D(3, 2, Element::QUADRILATERAL, true);
   if (!nurbs) { Curve(mesh); }
   FiniteElementCollection *fec = nurbs ?
                                  (FiniteElementCollection *) new NURBSFECollection(2) :
                                  (FiniteElementCollection *) new H1_FECollection(2, 2);
   FiniteElementSpace fes(&mesh, fec);
   Array<FiniteElementSpace *> spaces({&fes});
   Array<int> off({0, fes.GetVSize()});
   const int n = off.Last();

   TDScalarIntegrator integ(hess);
   ceed::TimeDepIntegratorInfo info;
   REQUIRE(integ.GetCeedInfo(fes, info));
   ceed::TimeDepOperator plain(spaces, off, info);
   info.n_qdata = TDSCALAR_NQD;
   info.linearize_qf = tdscalar_lin_qf;
   info.linearize_loc = tdscalar_lin_qf_loc;
   info.jacobian_qf = tdscalar_jacq_qf;
   info.jacobian_loc = tdscalar_jacq_qf_loc;
   ceed::TimeDepOperator stored(spaces, off, info);

   const real_t t = 0.3, dt = 0.1;
   Vector x(n), k(n), d(n), y0(n), y1(n);
   real_t err = 0.0;
   for (int pass = 0; pass < 2; pass++)
   {
      x.Randomize(1 + pass); k.Randomize(3 + pass); d.Randomize(5 + pass);
      x -= 0.5; k -= 0.5; d -= 0.5;
      plain.SetLinearizationPoint(t, dt, x, k);
      stored.SetLinearizationPoint(t, dt, x, k);
      // a residual evaluation in between must not affect the Jacobian
      y0 = 0.0;
      stored.AddMult(t, dt, k, x, y0);
      for (int rep = 0; rep < 2; rep++)
      {
         d.Randomize(7 + rep);
         y0 = 0.0; y1 = 0.0;
         plain.AddMultJacobian(d, y0);
         stored.AddMultJacobian(d, y1);
         err = std::max(err, RelDiff(y0, y1));
      }
   }
   mfem::out << "  stored linearization: Jacobian diff = " << err << '\n';
   REQUIRE(err < 1e-14);
   delete fec;
#endif
}
