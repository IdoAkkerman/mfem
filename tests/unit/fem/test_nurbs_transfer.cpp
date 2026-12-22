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

// Tests of NURBSGridTransfer: high-order NURBS to linear NURBS, serial and
// parallel.

#include "mfem.hpp"
#include "unit_tests.hpp"
#include "../mesh/nurbs_interp_test_utils.hpp"

using namespace mfem;
using namespace nurbs_interp_test;

namespace
{

using Method = NURBSGridTransfer::Method;

/// Coefficients of the linear function f(x) = 1.5 + a.x in an isoparametric
/// NURBS space (the space of the mesh nodes), which contains f exactly.
void SetLinear(const GridFunction &nodes, GridFunction &x)
{
   const FiniteElementSpace &nfes = *nodes.FESpace();
   const int sdim = nfes.GetVDim();
   for (int i = 0; i < x.Size(); i++)
   {
      real_t v = 1.5;
      for (int c = 0; c < sdim; c++)
      {
         v += (0.3 + 0.7*c)*nodes(nfes.DofToVDof(i, c));
      }
      x(i) = v;
   }
}

real_t LinearFunction(const Vector &x)
{
   real_t v = 1.5;
   for (int c = 0; c < x.Size(); c++) { v += (0.3 + 0.7*c)*x(c); }
   return v;
}

real_t SmoothFunction(const Vector &x)
{
   real_t v = 0.0;
   for (int c = 0; c < x.Size(); c++) { v += std::sin(1.3*x(c) + 0.2*c); }
   return 1.0 + v;
}

/// L2 projection of @a f onto @a fes (serial).
void ProjectL2(FiniteElementSpace &fes, Coefficient &f, GridFunction &x)
{
   BilinearForm m(&fes);
   m.AddDomainIntegrator(new MassIntegrator);
   m.Assemble();
   m.Finalize();
   LinearForm b(&fes);
   b.AddDomainIntegrator(new DomainLFIntegrator(f));
   b.Assemble();
   DSmoother prec(m.SpMat());
   x = 0.0;
   PCG(m.SpMat(), prec, b, x, 0, 2000, 1e-28, 0.0);
}

/** L2 error on the (linear) mesh of @a lo_x between @a lo_x and the
    high-order field @a ho_x evaluated at the same patch parameters. */
real_t ParameterL2Error(const GridFunction &ho_x, const GridFunction &lo_x)
{
   const NURBSPatchEvaluator ho_eval(*ho_x.FESpace()->GetNURBSext());
   const FiniteElementSpace &lo_fes = *lo_x.FESpace();
   Mesh &lo_mesh = *lo_fes.GetMesh();
   real_t err2 = 0.0;
   Array<int> dofs;
   Vector shape;
   for (int e = 0; e < lo_mesh.GetNE(); e++)
   {
      const IntegrationRule &ir =
         IntRules.Get(lo_mesh.GetElementGeometry(e), 16);
      ElementTransformation *T = lo_mesh.GetElementTransformation(e);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         T->SetIntPoint(&ip);
         int p;
         real_t u[3];
         ElementToPatchParameter(*lo_fes.GetNURBSext(), e, ip, p, u);
         ho_eval.CalcShape(p, u, dofs, shape);
         real_t ho_val = 0.0;
         for (int i = 0; i < dofs.Size(); i++) { ho_val += shape(i)*ho_x(dofs[i]); }
         const real_t diff = lo_x.GetValue(e, ip) - ho_val;
         err2 += ip.weight*T->Weight()*diff*diff;
      }
   }
   return std::sqrt(err2);
}

/// Serial high-order mesh of order @a order and space with its NURBS nodes.
struct SerialSetup
{
   Mesh mesh;
   NURBSFECollection fec;
   FiniteElementSpace fes;
   Mesh lo_mesh;
   NURBSFECollection lo_fec;
   FiniteElementSpace lo_fes;

   SerialSetup(const std::string &fname, int order, NURBSPointSet pset,
               int ref = 0, int vdim = 1)
      : mesh(Refined(fname, order, ref)), fec(order),
        fes(&mesh, &fec, vdim),
        lo_mesh(mesh.GetLinearNURBSMesh(*fes.GetNURBSext(), pset)),
        lo_fec(1), lo_fes(&lo_mesh, &lo_fec, vdim) { }

   static Mesh Refined(const std::string &fname, int order, int ref)
   {
      Mesh m = LoadRefinedNURBSMesh(fname, order);
      for (int r = 0; r < ref; r++) { m.NURBSUniformRefinement(); }
      return m;
   }
};

} // anonymous namespace

TEST_CASE("NURBS transfer linear fields", "[NURBS][NURBSTransfer]")
{
   auto mesh_fname = GENERATE(nurbs_test_meshes());
   const int order = GENERATE(2, 3);
   auto pset = GENERATE(NURBSPointSet::DEMKO, NURBSPointSet::GREVILLE);
   CAPTURE(mesh_fname, order, int(pset));

   SerialSetup s(mesh_fname, order, pset);
   GridFunction ho_x(&s.fes), lo_x(&s.lo_fes);
   SetLinear(*s.mesh.GetNodes(), ho_x);
   FunctionCoefficient lin(LinearFunction);
   REQUIRE(ho_x.ComputeMaxError(lin) == MFEM_Approx(0.0, 1e-12));

   // Interpolation reproduces linear fields on any geometry.
   NURBSGridTransfer interp(s.fes, s.lo_fes, Method::INTERPOLATION);
   interp.ForwardOperator().Mult(ho_x, lo_x);
   REQUIRE(lo_x.ComputeMaxError(lin) == MFEM_Approx(0.0, 1e-11));

   // The L2 projection reproduces fields that are in the linear space, as
   // functions of the patch parameters. A linear field is such a field if the
   // geometry is linear in the parameters, as for these (non-rational,
   // uniformly parameterized) meshes.
   const bool affine = mesh_fname.find("segment-nurbs") != std::string::npos ||
                       mesh_fname.find("/square-nurbs") != std::string::npos ||
                       mesh_fname.find("/cube-nurbs") != std::string::npos ||
                       mesh_fname.find("beam-hex-nurbs") != std::string::npos;
   if (affine)
   {
      NURBSGridTransfer l2(s.fes, s.lo_fes, Method::L2_PROJECTION);
      l2.ForwardOperator().Mult(ho_x, lo_x);
      REQUIRE(lo_x.ComputeMaxError(lin) == MFEM_Approx(0.0, 1e-10));
   }
}

TEST_CASE("NURBS transfer left inverse", "[NURBS][NURBSTransfer]")
{
   auto mesh_fname = GENERATE(nurbs_test_meshes());
   const int order = GENERATE(2, 3);
   auto method = GENERATE(Method::INTERPOLATION, Method::L2_PROJECTION);
   const int vdim = GENERATE(1, 2);
   CAPTURE(mesh_fname, order, int(method), vdim);

   SerialSetup s(mesh_fname, order, NURBSPointSet::DEMKO, 0, vdim);
   NURBSGridTransfer t(s.fes, s.lo_fes, method);
   GridFunction ho_x(&s.fes), lo_x(&s.lo_fes), ho_y(&s.fes);
   ho_x.Randomize(7);
   t.ForwardOperator().Mult(ho_x, lo_x);
   t.BackwardOperator().Mult(lo_x, ho_y);
   ho_y -= ho_x;
   REQUIRE(ho_y.Normlinf() == MFEM_Approx(0.0, 1e-8));

   // The true-DOF operators are the same as the local ones in serial.
   Vector lo_y(lo_x.Size());
   t.TrueForwardOperator().Mult(ho_x, lo_y);
   lo_y -= lo_x;
   REQUIRE(lo_y.Normlinf() == MFEM_Approx(0.0, 1e-12));
}

TEST_CASE("NURBS transfer best approximation", "[NURBS][NURBSTransfer]")
{
   auto mesh_fname = GENERATE(nurbs_test_meshes());
   const int order = GENERATE(2, 3);
   CAPTURE(mesh_fname, order);

   SerialSetup s(mesh_fname, order, NURBSPointSet::DEMKO);
   FunctionCoefficient f(SmoothFunction);
   GridFunction ho_x(&s.fes), lo_i(&s.lo_fes), lo_l2(&s.lo_fes);
   ProjectL2(s.fes, f, ho_x);

   NURBSGridTransfer interp(s.fes, s.lo_fes, Method::INTERPOLATION);
   NURBSGridTransfer l2(s.fes, s.lo_fes, Method::L2_PROJECTION);
   interp.ForwardOperator().Mult(ho_x, lo_i);
   l2.ForwardOperator().Mult(ho_x, lo_l2);

   // The L2 projection is the best approximation in the linear space of the
   // high-order field (as a function of the parameters) on the linear mesh.
   const real_t err_i = ParameterL2Error(ho_x, lo_i);
   const real_t err_l2 = ParameterL2Error(ho_x, lo_l2);
   CAPTURE(err_i, err_l2);
   REQUIRE(err_l2 > 0.0);
   REQUIRE(err_l2 <= err_i*(1.0 + 1e-10));

   // Perturbations of the L2 projection increase the error. (The error is
   // integrated with a different quadrature than the projection, hence the
   // perturbation is not taken too small.)
   GridFunction lo_p(lo_l2);
   lo_p.Randomize(3);
   lo_p -= 0.5;
   lo_p *= 0.5*err_l2;
   lo_p += lo_l2;
   REQUIRE(ParameterL2Error(ho_x, lo_p) > err_l2);
}

TEST_CASE("NURBS transfer convergence", "[NURBS][NURBSTransfer]")
{
   auto mesh_fname = GENERATE("../../data/square-disc-nurbs.mesh",
                              "../../miniapps/nurbs/meshes/two-squares-nurbs-rot.mesh",
                              "../../miniapps/nurbs/meshes/cube-nurbs-deformed.mesh");
   auto method = GENERATE(Method::INTERPOLATION, Method::L2_PROJECTION);
   const int order = 3;
   CAPTURE(mesh_fname, int(method));

   // The linear mesh has (number of control points - 1) elements per patch
   // direction, so its mesh size is not halved by a refinement of the
   // high-order mesh; the rates are computed with the size of the linear mesh.
   const bool is3D = std::string(mesh_fname).find("cube") != std::string::npos;
   const int nref = is3D ? 2 : 3;
   FunctionCoefficient f(SmoothFunction);
   std::vector<real_t> err, h;
   for (int r = 0; r < nref; r++)
   {
      Mesh mesh(mesh_fname, 1, 1);
      mesh.DegreeElevate(order, order);
      for (int k = 0; k < r + (is3D ? 0 : 2); k++) { mesh.NURBSUniformRefinement(); }
      NURBSFECollection fec(order), lo_fec(1);
      FiniteElementSpace fes(&mesh, &fec);
      Mesh lo_mesh = mesh.GetLinearNURBSMesh(*fes.GetNURBSext(),
                                             NURBSPointSet::DEMKO);
      FiniteElementSpace lo_fes(&lo_mesh, &lo_fec);
      GridFunction ho_x(&fes), lo_x(&lo_fes);
      ProjectL2(fes, f, ho_x);
      NURBSGridTransfer t(fes, lo_fes, method);
      t.ForwardOperator().Mult(ho_x, lo_x);
      err.push_back(lo_x.ComputeL2Error(f));
      h.push_back(std::pow(real_t(lo_mesh.GetNE()), -1.0/lo_mesh.Dimension()));
   }
   for (size_t r = 1; r < err.size(); r++)
   {
      const real_t rate = std::log(err[r-1]/err[r])/std::log(h[r-1]/h[r]);
      CAPTURE(r, err[r-1], err[r], rate);
      REQUIRE(rate > 1.8);
   }
}

#ifdef MFEM_USE_MPI

TEST_CASE("NURBS transfer parallel", "[NURBS][NURBSTransfer][Parallel]")
{
   auto mesh_fname = GENERATE("../../data/square-disc-nurbs.mesh",
                              "../../miniapps/nurbs/meshes/two-squares-nurbs-rot.mesh",
                              "../../data/beam-hex-nurbs.mesh",
                              "../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh");
   const int order = GENERATE(2, 3);
   auto method = GENERATE(Method::INTERPOLATION, Method::L2_PROJECTION);
   // Partition the linear mesh compatibly with the high-order DOFs, or
   // independently.
   const bool compatible = GENERATE(true, false);
   const int vdim = GENERATE(1, 2);
   CAPTURE(mesh_fname, order, int(method), compatible, vdim);

   MPI_Comm comm = MPI_COMM_WORLD;
   int nranks;
   MPI_Comm_size(comm, &nranks);

   // Serial reference. The mesh has order 2; for order 3 the space has its
   // own NURBSExtension.
   Mesh mesh = LoadRefinedNURBSMesh(mesh_fname, 2);
   NURBSFECollection fec(order), lo_fec(1);
   NURBSExtension *ext = (mesh.NURBSExt()->GetOrder() == order) ? nullptr
                         : new NURBSExtension(mesh.NURBSExt(), order);
   FiniteElementSpace fes(&mesh, ext, &fec, vdim);
   Mesh lo_mesh = mesh.GetLinearNURBSMesh(*fes.GetNURBSext(),
                                          NURBSPointSet::DEMKO);
   FiniteElementSpace lo_fes(&lo_mesh, &lo_fec, vdim);

   GridFunction ho_x(&fes), lo_x(&lo_fes), ho_y(&fes);
   for (int i = 0; i < ho_x.Size(); i++) { ho_x(i) = std::sin(0.37*i + 0.1); }
   NURBSGridTransfer t(fes, lo_fes, method);
   t.ForwardOperator().Mult(ho_x, lo_x);
   t.BackwardOperator().Mult(lo_x, ho_y);

   // Parallel. A serial NURBS mesh can be partitioned only once, hence the
   // copies.
   Mesh mesh_copy(mesh), lo_mesh_copy(lo_mesh);
   std::unique_ptr<int[]> part(mesh_copy.GeneratePartitioning(nranks));
   ParMesh pmesh(comm, mesh_copy, part.get());
   ParGridFunction ho_px(&pmesh, &ho_x, part.get());
   ParFiniteElementSpace &pfes = *ho_px.ParFESpace();

   Array<int> lo_part;
   if (compatible)
   {
      lo_part = ParMesh::GetDofCompatiblePartitioning(pfes, lo_mesh_copy);
   }
   else
   {
      std::unique_ptr<int[]> p(lo_mesh_copy.GeneratePartitioning(nranks));
      lo_part.SetSize(lo_mesh_copy.GetNE());
      for (int e = 0; e < lo_part.Size(); e++) { lo_part[e] = p[e]; }
   }
   ParMesh lo_pmesh(comm, lo_mesh_copy, lo_part.GetData());
   ParGridFunction lo_ref(&lo_pmesh, &lo_x, lo_part.GetData());
   ParGridFunction ho_ref(&pmesh, &ho_y, part.get());
   ParFiniteElementSpace &lo_pfes = *lo_ref.ParFESpace();
   if (compatible)
   {
      REQUIRE(lo_pfes.GetTrueVSize() == pfes.GetTrueVSize());
      REQUIRE(lo_pfes.GetMyTDofOffset() == pfes.GetMyTDofOffset());
   }

   NURBSGridTransfer pt(pfes, lo_pfes, method);
   ParGridFunction lo_px(&lo_pfes), ho_py(&pfes);
   pt.ForwardOperator().Mult(ho_px, lo_px);
   lo_px -= lo_ref;
   const real_t scale = lo_ref.Normlinf();
   REQUIRE(lo_px.Normlinf() <= 1e-10*scale);

   // True-DOF operators.
   Vector ho_tx, lo_tx, lo_ty;
   ho_px.GetTrueDofs(ho_tx);
   lo_ref.GetTrueDofs(lo_ty);
   lo_tx.SetSize(lo_pfes.GetTrueVSize());
   pt.TrueForwardOperator().Mult(ho_tx, lo_tx);
   lo_tx -= lo_ty;
   REQUIRE(lo_tx.Normlinf() <= 1e-10*scale);

   // Backward operator.
   lo_ref.GetTrueDofs(lo_ty);
   Vector ho_ty(pfes.GetTrueVSize());
   pt.TrueBackwardOperator().Mult(lo_ty, ho_ty);
   ho_py.SetFromTrueDofs(ho_ty);
   ho_py -= ho_ref;
   REQUIRE(ho_py.Normlinf() <= 1e-8*ho_ref.Normlinf());
}

#endif // MFEM_USE_MPI
