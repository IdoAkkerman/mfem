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

#include "mfem.hpp"
#include "unit_tests.hpp"

using namespace mfem;

namespace nurbs_quadrature
{

// Knot vector of degree p on [0,1] with ne elements of geometrically graded
// size and maximal continuity.
KnotVector MakeKnotVector(int p, int ne, real_t grade)
{
   Vector h(ne);
   real_t sum = 0.0;
   for (int e = 0; e < ne; ++e) { h(e) = std::pow(grade, e); sum += h(e); }
   h /= sum;
   Array<int> c(ne + 1);
   c = p - 1;
   c[0] = c[ne] = -1;
   return KnotVector(p, h, c);
}

bool SameSpace(const SplineSpace1D &A, const SplineSpace1D &B)
{
   return A.IsSubspaceOf(B) && B.IsSubspaceOf(A);
}

} // namespace nurbs_quadrature

TEST_CASE("SplineSpace1D algebra", "[NURBS]")
{
   using namespace nurbs_quadrature;

   const int p = GENERATE(1, 2, 3, 4);
   const int ne = 5;
   const KnotVector kv = MakeKnotVector(p, ne, 1.3);
   const SplineSpace1D V(kv);

   SECTION("Dimensions")
   {
      REQUIRE(V.Dimension() == kv.GetNCP());
      REQUIRE(V.GetNE() == ne);

      // Mass integrands: degree 2p, continuity p-1.
      const SplineSpace1D M = V.Product(V);
      REQUIRE(M.Degree() == 2 * p);
      REQUIRE(M.Dimension() == (p + 1) * ne + p);

      // Stiffness integrands: degree 2p-2, continuity p-2.
      const SplineSpace1D K = V.Derivative().Product(V.Derivative());
      REQUIRE(K.Degree() == 2 * p - 2);
      REQUIRE(K.Dimension() == (2 * p - 1) + (ne - 1) * p);

      // Refinement with the continuity of V doubles the elements.
      REQUIRE(V.UniformRefinement(2, p - 1).Dimension() ==
              (2 * ne) + p);
   }

   SECTION("Semiring structure")
   {
      const SplineSpace1D one = SplineSpace1D::Polynomials(0, 0.0, 1.0);
      const SplineSpace1D A = V;
      const SplineSpace1D B = SplineSpace1D(MakeKnotVector(p + 1, 3, 1.0));
      const SplineSpace1D C = V.Derivative();

      REQUIRE(SameSpace(A.Product(one), A));
      REQUIRE(SameSpace(A.Union(one), A));
      REQUIRE(SameSpace(A.Union(A), A));
      REQUIRE(SameSpace(A.Product(B), B.Product(A)));
      REQUIRE(SameSpace(A.Union(B), B.Union(A)));
      REQUIRE(SameSpace(A.Product(B.Union(C)),
                        A.Product(B).Union(A.Product(C))));

      // Product rule: (AB)' = A'B + AB'.
      REQUIRE(SameSpace(A.Product(B).Derivative(),
                        A.Derivative().Product(B).Union(
                           A.Product(B.Derivative()))));

      // Inclusion: both integrand spaces lie in their union, and for p >= 2
      // the stiffness space is not contained in the mass space.
      const SplineSpace1D M = V.Product(V);
      const SplineSpace1D K = C.Product(C);
      REQUIRE(M.IsSubspaceOf(M.Union(K)));
      REQUIRE(K.IsSubspaceOf(M.Union(K)));
      if (p >= 2) { REQUIRE(!K.IsSubspaceOf(M)); }
      REQUIRE(V.IsSubspaceOf(V.UniformRefinement(3)));
      REQUIRE(V.IsSubspaceOf(V.DegreeElevate(1)));
   }

   SECTION("Basis functions and integrals")
   {
      // Compare with KnotVector and with Gauss quadrature on each element.
      const SplineSpace1D M = V.Product(V);
      const IntegrationRule &ir = IntRules.Get(Geometry::SEGMENT,
                                               M.Degree() + 1);
      Vector exact, quad(M.Dimension()), shape, dshape, shape_kv(p + 1);
      M.GetBasisIntegrals(exact);
      quad = 0.0;
      const Vector &b = M.Breakpoints();
      for (int e = 0; e < M.GetNE(); ++e)
      {
         const real_t h = b(e + 1) - b(e);
         for (int q = 0; q < ir.GetNPoints(); ++q)
         {
            int first;
            const real_t x = b(e) + h * ir[q].x;
            M.CalcShape(x, first, shape, &dshape);
            REQUIRE(shape.Sum() == MFEM_Approx(1.0));
            REQUIRE(dshape.Sum() == MFEM_Approx(0.0, 1e-10));
            for (int k = 0; k < shape.Size(); ++k)
            {
               quad(first + k) += h * ir[q].weight * shape(k);
            }

            // Same values as KnotVector for the space V itself.
            V.CalcShape(x, first, shape);
            kv.CalcShape(shape_kv, first, ir[q].x);
            shape -= shape_kv;
            REQUIRE(shape.Normlinf() == MFEM_Approx(0.0));
         }
      }
      quad -= exact;
      REQUIRE(quad.Normlinf() == MFEM_Approx(0.0));
   }
}

TEST_CASE("NURBSPatchRule1D", "[NURBS]")
{
   using namespace nurbs_quadrature;
   using Type = NURBSPatchRule1D::Type;

   // On strongly graded knot vectors (e.g. grade 1.25 for p = 4), the free
   // rule with the minimal number of points can require points outside their
   // elements or negative weights, so only mild grading is tested here.
   const int p = GENERATE(2, 3, 4);
   const real_t grade = GENERATE(1.0, 1.1);
   CAPTURE(p, grade);
   const KnotVector kv = MakeKnotVector(p, 8, grade);

   SECTION("Gauss rule matches ApplyToKnotIntervals")
   {
      NURBSPatchRule1D rule(kv, Type::GAUSS, p + 1);
      REQUIRE(rule.ErrorS() == MFEM_Approx(0.0));

      std::unique_ptr<IntegrationRule> ir(rule.NewPatchRule());
      const IntegrationRule &g = IntRules.Get(Geometry::SEGMENT, 2 * p + 1);
      std::unique_ptr<IntegrationRule> ref(g.ApplyToKnotIntervals(kv));
      REQUIRE(ir->GetNPoints() == ref->GetNPoints());
      for (int i = 0; i < ir->GetNPoints(); ++i)
      {
         REQUIRE((*ir)[i].x == MFEM_Approx((*ref)[i].x));
         REQUIRE((*ir)[i].weight == MFEM_Approx((*ref)[i].weight));
      }
   }

   SECTION("Free rule with the minimal number of points")
   {
      // Exact on the mass integrands with p/2 + 1 points for even p, and
      // (p + 3)/2 points for odd p.
      const int Q = (p % 2 == 0) ? p / 2 + 1 : (p + 3) / 2;
      NURBSPatchRule1D rule(kv, Type::FREE, Q);
      REQUIRE(rule.ErrorS() == MFEM_Approx(0.0, 1e-11));
      REQUIRE(rule.ExactOnS());

      // One point fewer is not enough.
      NURBSPatchRule1D fewer(kv, Type::FREE, Q - 1);
      REQUIRE(fewer.ErrorS() > 1e-3);
   }

   SECTION("Extra space keeps exactness on S")
   {
      const int Q = (p % 2 == 0) ? p / 2 + 1 : (p + 3) / 2;
      NURBSPatchRule1D rule(kv, Type::FREE, Q);
      const SplineSpace1D V(kv);
      const SplineSpace1D Vref = V.UniformRefinement(2, p - 1);
      rule.SetExtraSpace(Vref.Product(Vref));
      REQUIRE(rule.ErrorS() == MFEM_Approx(0.0, 1e-11));
      REQUIRE(rule.ErrorT() > 0.0);
   }

   SECTION("Target space given directly")
   {
      // S(2p, p-1) on the breakpoints of kv is the product space V.V.
      const SplineSpace1D V(kv);
      const SplineSpace1D S =
         SplineSpace1D::FromBreakpoints(2 * p, V.Breakpoints(), p - 1);
      REQUIRE(S.Dimension() == V.Product(V).Dimension());
      REQUIRE(S.IsSubspaceOf(V.Product(V)));

      const int Q = (p % 2 == 0) ? p / 2 + 1 : (p + 3) / 2;
      NURBSPatchRule1D rule(S, Type::FREE, Q);
      REQUIRE(rule.GetNE() == 8);
      REQUIRE(rule.ErrorS() == MFEM_Approx(0.0, 1e-11));
   }

   SECTION("Shared points and weights with Gauss points are exact")
   {
      // With Q = p + 1 the starting Gauss rule is already exact, for all
      // types.
      for (Type t :
           {
              Type::FREE, Type::SHARED_POINTS,
              Type::SHARED_POINTS_WEIGHTS
           })
      {
         NURBSPatchRule1D rule(kv, t, p + 1);
         REQUIRE(rule.ErrorS() == MFEM_Approx(0.0));
      }
   }
}

TEST_CASE("NURBSPatchRule1D in patch-wise and element-wise assembly",
          "[NURBS]")
{
   using Type = NURBSPatchRule1D::Type;

   // Cubic, straight single-patch mesh with 4 elements per direction. With a
   // constant coefficient, the stiffness matrix integrands are products of
   // mass and stiffness integrands in each direction, so a rule that is exact
   // on the union of both spaces gives the exact matrix.
   Mesh mesh("../../data/cube-nurbs.mesh", 1, 1);
   mesh.DegreeElevate(2);
   mesh.UniformRefinement();
   mesh.UniformRefinement();
   const int dim = mesh.Dimension();
   FiniteElementSpace fes(&mesh, mesh.GetNodes()->OwnFEC());

   NURBSMeshRules rules(mesh.NURBSext->GetNP(), dim);
   for (int p = 0; p < mesh.NURBSext->GetNP(); ++p)
   {
      Array<const KnotVector*> kv(dim);
      mesh.NURBSext->GetPatchKnotVectors(p, kv);
      std::vector<const IntegrationRule*> ir(dim);
      for (int d = 0; d < dim; ++d)
      {
         const SplineSpace1D V(*kv[d]);
         const SplineSpace1D dV = V.Derivative();
         NURBSPatchRule1D rule(*kv[d], Type::FREE, 3);
         rule.SetTargetSpace(V.Product(V).Union(dV.Product(dV)));
         REQUIRE(rule.ErrorS() == MFEM_Approx(0.0, 1e-11));
         ir[d] = rule.NewPatchRule();
      }
      rules.SetPatchRules1D(p, ir);
   }
   rules.Finalize(mesh);

   // Reference: element-wise assembly with Gauss rules, exact here.
   BilinearForm a_ref(&fes);
   a_ref.AddDomainIntegrator(
      new DiffusionIntegrator(&IntRules.Get(Geometry::CUBE, 7)));
   a_ref.Assemble();
   a_ref.Finalize();

   Vector x(fes.GetVSize()), y_ref(x.Size()), y(x.Size());
   x.Randomize(1);
   a_ref.Mult(x, y_ref);
   const real_t scale = y_ref.Normlinf();

   SECTION("Patch-wise assembly")
   {
      BilinearForm a(&fes);
      auto *di = new DiffusionIntegrator;
      di->SetIntegrationMode(NonlinearFormIntegrator::Mode::PATCHWISE);
      di->SetNURBSPatchIntRule(&rules);
      a.AddDomainIntegrator(di);
      a.Assemble();
      a.Finalize();
      a.Mult(x, y);
      y -= y_ref;
      REQUIRE(y.Normlinf() / scale == MFEM_Approx(0.0, 1e-11));
   }

   SECTION("Element-wise assembly")
   {
      // Without patch-wise mode, the rules are restricted to the elements.
      BilinearForm a(&fes);
      auto *di = new DiffusionIntegrator;
      di->SetNURBSPatchIntRule(&rules);
      a.AddDomainIntegrator(di);
      a.Assemble();
      a.Finalize();
      a.Mult(x, y);
      y -= y_ref;
      REQUIRE(y.Normlinf() / scale == MFEM_Approx(0.0, 1e-11));
   }
}
