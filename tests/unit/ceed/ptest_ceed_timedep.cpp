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

// libCEED path of ParBlockTimeDepNonlinearForm and ParTimeDepNonlinearForm
// (UseCeed): the residual and the Jacobian action must equal the CPU forms
// to round-off. Run by pceed_tests (tag [Parallel]); ceed_tests skips them.

#include "mfem.hpp"
#include <cstring>
#include "unit_tests.hpp"
#include "timedep_test_integrator.hpp"

#ifdef MFEM_USE_MPI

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

real_t ParRelDiff(const Vector &a, const Vector &b)
{
   Vector d(a);
   d -= b;
   real_t loc[2] = {d.Normlinf(), a.Normlinf()}, glob[2];
   MPI_Allreduce(loc, glob, 2, MPITypeMap<real_t>::mpi_type, MPI_MAX,
                 MPI_COMM_WORLD);
   return glob[0]/(glob[1] > 0.0 ? glob[1] : 1.0);
}

// Random true-dof vector, different on each rank
void Random(Vector &v, int seed)
{
   v.Randomize(seed + 17*Mpi::WorldRank());
   v -= 0.5;
}

void CompareParBlockForms(ParMesh &pmesh, int order, bool hess, bool mixed)
{
   const int dim = pmesh.Dimension();
   if (SkipOnGen(dim, order)) { return; }
   FiniteElementCollection *fec;
   if (pmesh.IsNURBS()) { fec = new NURBSFECollection(order); }
   else { fec = new H1_FECollection(order, dim); }
   ParFiniteElementSpace fes_u(&pmesh, fec, dim, Ordering::byNODES);
   ParFiniteElementSpace fes_p(&pmesh, fec);
   Array<ParFiniteElementSpace *> spaces({&fes_u, &fes_p});
   Array<int> toff({0, fes_u.GetTrueVSize(), fes_p.GetTrueVSize()});
   toff.PartialSum();

   ParBlockTimeDepNonlinearForm cpu(spaces), gpu(spaces);
   cpu.AddTimeDepDomainIntegrator(new TDTestIntegrator(hess));
   gpu.AddTimeDepDomainIntegrator(new TDTestIntegrator(hess));
   if (mixed)
   {
      cpu.AddTimeDepDomainIntegrator(new TDTestIntegrator(hess, false, 0.5));
      gpu.AddTimeDepDomainIntegrator(new TDTestIntegrator(hess, false, 0.5));
   }
   gpu.UseCeed();
   Array<int> m_u(pmesh.bdr_attributes.Max()), m_p(pmesh.bdr_attributes.Max());
   m_u = 0; m_u[0] = 1; m_p = 0;
   Array<Array<int> *> markers({&m_u, &m_p});
   Array<Vector *> rhs({nullptr, nullptr});
   cpu.SetEssentialBC(markers, rhs);
   gpu.SetEssentialBC(markers, rhs);

   const real_t t = 0.3, dt = 0.1;
   Vector x0(toff.Last()), k(toff.Last()), d(toff.Last());
   Random(x0, 1); Random(k, 2); Random(d, 3);
   for (ParBlockTimeDepNonlinearForm *f : {&cpu, &gpu})
   {
      f->SetTimeAndStep(t, dt);
      f->SetInitialSolution(x0);
   }

   Vector y_cpu(toff.Last()), y_gpu(toff.Last());
   cpu.Mult(k, y_cpu);
   gpu.Mult(k, y_gpu);
   const real_t res_err = ParRelDiff(y_cpu, y_gpu);

   Operator &J_cpu = cpu.GetGradient(k);
   Operator &J_gpu = gpu.GetGradient(k);
   J_cpu.Mult(d, y_cpu);
   J_gpu.Mult(d, y_gpu);
   const real_t jac_err = ParRelDiff(y_cpu, y_gpu);

   const long long ne = pmesh.GetGlobalNE(); // collective
   if (Mpi::Root())
   {
      mfem::out << "  block: NE = " << ne << ", order = "
                << order << ", hess = " << hess << ", mixed = " << mixed
                << ", residual diff = " << res_err
                << ", Jacobian diff = " << jac_err << '\n';
   }
   REQUIRE(res_err < 1e-11);
   REQUIRE(jac_err < 1e-11);
   delete fec;
}

void CompareParScalarForms(ParMesh &pmesh, int order, bool hess, bool mixed)
{
   const int dim = pmesh.Dimension();
   if (SkipOnGen(dim, order)) { return; }
   FiniteElementCollection *fec;
   if (pmesh.IsNURBS()) { fec = new NURBSFECollection(order); }
   else { fec = new H1_FECollection(order, dim); }
   ParFiniteElementSpace fes(&pmesh, fec);
   const int n = fes.GetTrueVSize();

   ParTimeDepNonlinearForm cpu(&fes), gpu(&fes);
   cpu.AddTimeDepDomainIntegrator(new TDScalarIntegrator(hess));
   gpu.AddTimeDepDomainIntegrator(new TDScalarIntegrator(hess));
   if (mixed)
   {
      cpu.AddTimeDepDomainIntegrator(new TDScalarIntegrator(hess, false, 0.5));
      gpu.AddTimeDepDomainIntegrator(new TDScalarIntegrator(hess, false, 0.5));
   }
   gpu.UseCeed();
   Array<int> marker(pmesh.bdr_attributes.Max());
   marker = 0; marker[0] = 1;
   Array<int> ess_tdofs;
   fes.GetEssentialTrueDofs(marker, ess_tdofs);
   cpu.SetEssentialTrueDofs(ess_tdofs);
   gpu.SetEssentialTrueDofs(ess_tdofs);

   const real_t t = 0.3, dt = 0.1;
   Vector x0(n), k(n), d(n);
   Random(x0, 1); Random(k, 2); Random(d, 3);
   for (ParTimeDepNonlinearForm *f : {&cpu, &gpu})
   {
      f->SetTimeAndStep(t, dt);
      f->SetInitialSolution(x0);
   }

   Vector y_cpu(n), y_gpu(n);
   cpu.Mult(k, y_cpu);
   gpu.Mult(k, y_gpu);
   const real_t res_err = ParRelDiff(y_cpu, y_gpu);

   Operator &J_cpu = cpu.GetGradient(k);
   Operator &J_gpu = gpu.GetGradient(k);
   J_cpu.Mult(d, y_cpu);
   J_gpu.Mult(d, y_gpu);
   const real_t jac_err = ParRelDiff(y_cpu, y_gpu);

   const long long ne = pmesh.GetGlobalNE(); // collective
   if (Mpi::Root())
   {
      mfem::out << "  scalar: NE = " << ne << ", order = "
                << order << ", hess = " << hess << ", mixed = " << mixed
                << ", residual diff = " << res_err
                << ", Jacobian diff = " << jac_err << '\n';
   }
   REQUIRE(res_err < 1e-11);
   REQUIRE(jac_err < 1e-11);
   delete fec;
}

} // anonymous namespace

TEST_CASE("CEED time-dependent forms in parallel",
          "[CEED][CeedTimeDep][Parallel]")
{
   const bool hess = GENERATE(false, true);
   const bool mixed = GENERATE(false, true);
   SECTION("quads")
   {
      Mesh mesh = Mesh::MakeCartesian2D(4, 4, Element::QUADRILATERAL, true);
      ParMesh pmesh(MPI_COMM_WORLD, mesh);
      CompareParBlockForms(pmesh, 2, hess, mixed);
      CompareParScalarForms(pmesh, 2, hess, mixed);
   }
   SECTION("hexes")
   {
      Mesh mesh = Mesh::MakeCartesian3D(2, 2, 2, Element::HEXAHEDRON,
                                        1.0, 0.9, 1.1);
      ParMesh pmesh(MPI_COMM_WORLD, mesh);
      CompareParBlockForms(pmesh, 2, hess, mixed);
      CompareParScalarForms(pmesh, 1, hess, mixed);
   }
   SECTION("square-nurbs")
   {
      Mesh mesh("../../data/square-nurbs.mesh", 1, 1);
      mesh.DegreeElevate(1);
      mesh.UniformRefinement();
      mesh.UniformRefinement();
      ParMesh pmesh(MPI_COMM_WORLD, mesh);
      CompareParBlockForms(pmesh, 2, hess, mixed);
      CompareParScalarForms(pmesh, 2, hess, mixed);
   }
}

#endif // MFEM_USE_MPI
