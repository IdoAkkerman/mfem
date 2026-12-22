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

// Tests of NURBSPatchEvaluator and Mesh::GetLinearNURBSMesh.

#include "mfem.hpp"
#include "unit_tests.hpp"
#include "nurbs_interp_test_utils.hpp"

using namespace mfem;
using namespace nurbs_interp_test;

TEST_CASE("NURBS point sets", "[NURBS][NURBSInterp]")
{
   const int order = GENERATE(1, 2, 3, 4);
   KnotVector kv(order, Vector({0.0, 0.1, 0.5, 0.6, 1.0}));
   CAPTURE(order);
   for (auto pset :
        {
           NURBSPointSet::GREVILLE, NURBSPointSet::BOTELLA,
           NURBSPointSet::DEMKO, NURBSPointSet::DEFAULT
        })
   {
      Vector xi;
      kv.GetPoints(xi, pset);
      REQUIRE(xi.Size() == kv.GetNCP());
      REQUIRE(xi(0) == MFEM_Approx(0.0));
      REQUIRE(xi(xi.Size() - 1) == MFEM_Approx(1.0));
      for (int i = 1; i < xi.Size(); i++) { REQUIRE(xi(i) > xi(i-1)); }
   }
   Vector g, d, p;
   kv.GetGreville(g);
   kv.GetPoints(p, NURBSPointSet::GREVILLE);
   p -= g;
   REQUIRE(p.Normlinf() == 0.0);
   kv.GetDemko(d);
   kv.GetPoints(p, NURBSPointSet::DEFAULT);
   p -= d;
   REQUIRE(p.Normlinf() == 0.0);
}

TEST_CASE("NURBS patch evaluation", "[NURBS][NURBSInterp]")
{
   auto mesh_fname = GENERATE(nurbs_test_meshes());
   const int order = GENERATE(1, 2, 3);
   const bool elevate_mesh = GENERATE(false, true);
   CAPTURE(mesh_fname, order, elevate_mesh);

   Mesh mesh = LoadRefinedNURBSMesh(mesh_fname, elevate_mesh ? order : 0);
   const int dim = mesh.Dimension();

   NURBSFECollection fec(order);
   NURBSExtension *ext = (mesh.NURBSExt()->GetOrder() == order) ? nullptr
                         : new NURBSExtension(mesh.NURBSExt(), order);
   FiniteElementSpace fes(&mesh, ext, &fec);
   GridFunction x(&fes);
   x.Randomize(1);

   const NURBSPatchEvaluator eval(*fes.GetNURBSext());
   REQUIRE(eval.GetNP() == mesh.NURBSExt()->GetNP());
   REQUIRE(eval.GetNTotalDof() == fes.GetNDofs());

   IntegrationRules irs(0, Quadrature1D::ClosedUniform);
   Array<int> dofs;
   Vector shape;
   real_t max_err = 0.0, max_sum_err = 0.0;
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      const IntegrationRule &ir = irs.Get(mesh.GetElementGeometry(e), 4);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         int p;
         real_t u[3];
         ElementToPatchParameter(*fes.GetNURBSext(), e, ip, p, u);
         eval.CalcShape(p, u, dofs, shape);
         real_t val = 0.0;
         for (int i = 0; i < dofs.Size(); i++) { val += shape(i)*x(dofs[i]); }
         max_err = std::max(max_err, std::abs(val - x.GetValue(e, ip)));
         max_sum_err = std::max(max_sum_err, std::abs(shape.Sum() - 1.0));
      }
   }
   REQUIRE(max_err == MFEM_Approx(0.0, 1e-12));
   REQUIRE(max_sum_err == MFEM_Approx(0.0, 1e-12));
   REQUIRE(dim == eval.Dimension());
}

TEST_CASE("NURBS linear interpolation mesh", "[NURBS][NURBSInterp]")
{
   auto mesh_fname = GENERATE(nurbs_test_meshes());
   const int order = GENERATE(2, 3);
   auto pset = GENERATE(NURBSPointSet::DEMKO, NURBSPointSet::GREVILLE,
                        NURBSPointSet::BOTELLA);
   CAPTURE(mesh_fname, order, int(pset));

   Mesh mesh = LoadRefinedNURBSMesh(mesh_fname, 0);
   const int dim = mesh.Dimension();
   const int sdim = mesh.SpaceDimension();

   NURBSFECollection fec(order);
   NURBSExtension *ext = (mesh.NURBSExt()->GetOrder() == order) ? nullptr
                         : new NURBSExtension(mesh.NURBSExt(), order);
   FiniteElementSpace fes(&mesh, ext, &fec);

   Mesh lo_mesh = mesh.GetLinearNURBSMesh(*fes.GetNURBSext(), pset);
   REQUIRE(lo_mesh.NURBSExt());
   REQUIRE(lo_mesh.NURBSExt()->GetOrder() == 1);
   REQUIRE(lo_mesh.Dimension() == dim);
   REQUIRE(lo_mesh.SpaceDimension() == sdim);
   REQUIRE(lo_mesh.NURBSExt()->GetNP() == mesh.NURBSExt()->GetNP());
   REQUIRE(lo_mesh.GetNBE() > 0);
   REQUIRE(lo_mesh.bdr_attributes.Max() == mesh.bdr_attributes.Max());
   REQUIRE(lo_mesh.attributes.Max() == mesh.attributes.Max());

   // Same global DOFs as the high-order space.
   NURBSFECollection lo_fec(1);
   FiniteElementSpace lo_fes(&lo_mesh, &lo_fec);
   REQUIRE(lo_fes.GetNDofs() == fes.GetNDofs());
   for (int p = 0; p < mesh.NURBSExt()->GetNP(); p++)
   {
      Array<int> ho_pdofs, lo_pdofs;
      fes.GetNURBSext()->GetPatchDofs(p, ho_pdofs);
      lo_fes.GetNURBSext()->GetPatchDofs(p, lo_pdofs);
      REQUIRE(ho_pdofs.Size() == lo_pdofs.Size());
      for (int i = 0; i < ho_pdofs.Size(); i++)
      {
         REQUIRE(ho_pdofs[i] == lo_pdofs[i]);
      }
   }

   // The nodes of the linear mesh are the points of the high-order mesh at
   // the point set, and the weights are the weight function there.
   const NURBSPatchEvaluator geom(*mesh.GetNodes()->FESpace()->GetNURBSext());
   const NURBSPatchEvaluator lo_eval(*lo_fes.GetNURBSext());
   const GridFunction &lo_nodes = *lo_mesh.GetNodes();
   const FiniteElementSpace &lo_nfes = *lo_nodes.FESpace();
   real_t max_err = 0.0;
   Array<int> dofs;
   Vector shape;
   for (int p = 0; p < geom.GetNP(); p++)
   {
      const Array<int> &lo_pdofs = lo_eval.GetPatchDofs(p);
      int n[3] = {1, 1, 1};
      for (int d = 0; d < dim; d++) { n[d] = lo_eval.GetKnotVector(p, d).GetNCP(); }
      for (int l = 0; l < lo_pdofs.Size(); l++)
      {
         const int ijk[3] = {l % n[0], (l / n[0]) % n[1], l / (n[0]*n[1])};
         real_t u[3];
         for (int d = 0; d < dim; d++)
         {
            u[d] = lo_eval.GetKnotVector(p, d).GetGreville(ijk[d]);
         }
         real_t W;
         geom.CalcShape(p, u, dofs, shape, &W);
         for (int c = 0; c < sdim; c++)
         {
            real_t x = 0.0;
            for (int i = 0; i < dofs.Size(); i++)
            {
               x += shape(i)*(*mesh.GetNodes())(
                       mesh.GetNodes()->FESpace()->DofToVDof(dofs[i], c));
            }
            const real_t x_lo = lo_nodes(lo_nfes.DofToVDof(lo_pdofs[l], c));
            max_err = std::max(max_err, std::abs(x - x_lo));
         }
         max_err = std::max(max_err, std::abs(
                               W - lo_eval.GetWeights()(lo_pdofs[l])));
      }
   }
   REQUIRE(max_err == MFEM_Approx(0.0, 1e-12));

   // Linear fields: the interpolant of a linear function at the nodes is
   // exact on the linear mesh.
   Vector a(sdim);
   for (int c = 0; c < sdim; c++) { a(c) = 0.3 + 0.7*c; }
   auto lin = [&](const Vector &xx) { return 1.5 + (a * xx); };
   FunctionCoefficient lin_coeff(lin);
   GridFunction lo_x(&lo_fes);
   for (int i = 0; i < lo_fes.GetNDofs(); i++)
   {
      Vector xx(sdim);
      for (int c = 0; c < sdim; c++) { xx(c) = lo_nodes(lo_nfes.DofToVDof(i, c)); }
      lo_x(i) = lin(xx);
   }
   REQUIRE(lo_x.ComputeMaxError(lin_coeff) == MFEM_Approx(0.0, 1e-12));
}
