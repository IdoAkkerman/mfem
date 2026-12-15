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
#include "make_permuted_mesh.hpp"

#include <memory>
#include <random>

using namespace mfem;

namespace split_elements
{

// The six split elements: split segment, quad, hex, then reduced segment,
// quad, hex.
std::unique_ptr<FiniteElement> MakeSplitElement(int i)
{
   switch (i)
   {
      case 0: return std::unique_ptr<FiniteElement>(new H1Split_SegmentElement);
      case 1:
         return std::unique_ptr<FiniteElement>(new H1Split_QuadrilateralElement);
      case 2:
         return std::unique_ptr<FiniteElement>(new H1Split_HexahedronElement);
      case 3:
         return std::unique_ptr<FiniteElement>(
                   new H1SplitReduced_SegmentElement);
      case 4:
         return std::unique_ptr<FiniteElement>(
                   new H1SplitReduced_QuadrilateralElement);
      default:
         return std::unique_ptr<FiniteElement>(
                   new H1SplitReduced_HexahedronElement);
   }
}

// Random points in the reference segment, square or cube, followed by the
// points of a split rule.
IntegrationRule TestPoints(Geometry::Type geom)
{
   const int dim = Geometry::Dimension[geom];
   std::mt19937 gen(1234);
   std::uniform_real_distribution<real_t> dist(0.0, 1.0);
   const IntegrationRule &split_ir = IntRules.GetSplitRule(geom, 2);
   const int n = 100;
   IntegrationRule pts(n + split_ir.GetNPoints());
   for (int i = 0; i < n; i++)
   {
      real_t x[3];
      for (int d = 0; d < dim; d++) { x[d] = dist(gen); }
      pts.IntPoint(i).Set(x, dim);
   }
   for (int i = 0; i < split_ir.GetNPoints(); i++)
   {
      pts.IntPoint(n + i) = split_ir.IntPoint(i);
   }
   return pts;
}

// Points on the boundaries between sub-simplices: two coordinates equal, or
// a coordinate equal to 1/2.
IntegrationRule KinkPoints(Geometry::Type geom)
{
   const int dim = Geometry::Dimension[geom];
   std::mt19937 gen(4321);
   std::uniform_real_distribution<real_t> dist(0.0, 1.0);
   const int n = 50;
   IntegrationRule pts(n);
   for (int i = 0; i < n; i++)
   {
      real_t x[3];
      for (int d = 0; d < dim; d++) { x[d] = dist(gen); }
      if (dim == 1 || i % 2) { x[i % dim] = 0.5; }
      else { x[i % dim] = x[(i + 1) % dim]; }
      pts.IntPoint(i).Set(x, dim);
   }
   return pts;
}

// A linear function and its gradient.
real_t LinearFunc(const real_t *x, int dim)
{
   static const real_t c[3] = {2.0, -3.0, 0.5};
   real_t f = 1.0;
   for (int d = 0; d < dim; d++) { f += c[d] * x[d]; }
   return f;
}

real_t LinearGrad(int d)
{
   static const real_t c[3] = {2.0, -3.0, 0.5};
   return c[d];
}

// The center of the reference segment, square or cube.
IntegrationPoint Center(int dim)
{
   IntegrationPoint ip;
   ip.Init(0);
   const real_t x[3] = {0.5, 0.5, 0.5};
   ip.Set(x, dim);
   return ip;
}

// The center of face f of the reference cube.
IntegrationPoint CubeFaceCenter(int f)
{
   const IntegrationRule &ref_vert = *Geometries.GetVertices(Geometry::CUBE);
   using cube = Geometry::Constants<Geometry::CUBE>;
   IntegrationPoint ip;
   ip.Init(0);
   for (int j = 0; j < 4; j++)
   {
      const IntegrationPoint &v = ref_vert[cube::FaceVert[f][j]];
      ip.x += 0.25 * v.x;
      ip.y += 0.25 * v.y;
      ip.z += 0.25 * v.z;
   }
   return ip;
}

real_t Distance(const IntegrationPoint &a, const IntegrationPoint &b)
{
   return std::sqrt((a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y) +
                    (a.z - b.z) * (a.z - b.z));
}

// Mass and stiffness matrices of fe on the reference element with the split
// rules of the given orders.
void ReferenceMatrices(const FiniteElement &fe, int mass_order,
                       int stiff_order, DenseMatrix &mass, DenseMatrix &stiff)
{
   const int dof = fe.GetDof(), dim = fe.GetDim();
   const Geometry::Type geom = fe.GetGeomType();
   Vector shape(dof);
   DenseMatrix dshape(dof, dim);
   mass.SetSize(dof);
   stiff.SetSize(dof);
   mass = 0.0;
   stiff = 0.0;
   const IntegrationRule &mass_ir = IntRules.GetSplitRule(geom, mass_order);
   for (int q = 0; q < mass_ir.GetNPoints(); q++)
   {
      const IntegrationPoint &ip = mass_ir.IntPoint(q);
      fe.CalcShape(ip, shape);
      AddMult_a_VVt(ip.weight, shape, mass);
   }
   const IntegrationRule &stiff_ir = IntRules.GetSplitRule(geom, stiff_order);
   for (int q = 0; q < stiff_ir.GetNPoints(); q++)
   {
      const IntegrationPoint &ip = stiff_ir.IntPoint(q);
      fe.CalcDShape(ip, dshape);
      AddMult_a_AAt(ip.weight, dshape, stiff);
   }
}

// Exact solution of the Poisson problem, its gradient and the right hand side.
real_t PoissonSolution(const Vector &x)
{
   real_t u = 1.0;
   for (int d = 0; d < x.Size(); d++) { u *= std::sin(M_PI * x(d)); }
   return u;
}

void PoissonGradient(const Vector &x, Vector &grad)
{
   grad.SetSize(x.Size());
   for (int d = 0; d < x.Size(); d++)
   {
      grad(d) = M_PI * std::cos(M_PI * x(d));
      for (int e = 0; e < x.Size(); e++)
      {
         if (e != d) { grad(d) *= std::sin(M_PI * x(e)); }
      }
   }
}

real_t PoissonRhs(const Vector &x)
{
   return x.Size() * M_PI * M_PI * PoissonSolution(x);
}

// A mesh of n^dim segments, quads or hexes of the unit domain.
Mesh MakeMesh(int dim, int n)
{
   switch (dim)
   {
      case 1: return Mesh::MakeCartesian1D(n);
      case 2: return Mesh::MakeCartesian2D(n, n, Element::QUADRILATERAL);
      default: return Mesh::MakeCartesian3D(n, n, n, Element::HEXAHEDRON);
   }
}

// Number of dofs of the split space on MakeMesh(dim, n).
int SplitDofs(int dim, int n, bool reduced)
{
   int ndofs = 1, nel = 1;
   for (int d = 0; d < dim; d++) { ndofs *= n + 1; nel *= n; }
   if (reduced) { return ndofs; }
   const int nfaces = (dim == 3) ? 3 * n * n * (n + 1) : 0;
   return ndofs + nfaces + nel;
}

// Integration rules for the error computations.
void SplitRules(int order, const IntegrationRule *irs[])
{
   for (int g = 0; g < Geometry::NumGeom; g++) { irs[g] = nullptr; }
   irs[Geometry::SEGMENT] = &IntRules.GetSplitRule(Geometry::SEGMENT, order);
   irs[Geometry::SQUARE] = &IntRules.GetSplitRule(Geometry::SQUARE, order);
   irs[Geometry::CUBE] = &IntRules.GetSplitRule(Geometry::CUBE, order);
}

// Solves the Poisson problem with homogeneous Dirichlet conditions on the
// space fes and returns the L2 and H1-seminorm errors.
void SolvePoisson(FiniteElementSpace &fes, real_t &l2_err, real_t &h1_err)
{
   Mesh &mesh = *fes.GetMesh();
   const Geometry::Type geom = mesh.GetTypicalElementGeometry();
   FunctionCoefficient u(PoissonSolution), f(PoissonRhs);
   VectorFunctionCoefficient grad_u(mesh.Dimension(), PoissonGradient);

   Array<int> ess_tdofs;
   fes.GetBoundaryTrueDofs(ess_tdofs);

   // The gradients are constant on each sub-simplex of an affine element, so
   // order 0 is exact.
   BilinearForm a(&fes);
   DiffusionIntegrator *diff = new DiffusionIntegrator;
   diff->SetIntRule(&IntRules.GetSplitRule(geom, 0));
   a.AddDomainIntegrator(diff);
   a.Assemble();

   LinearForm b(&fes);
   DomainLFIntegrator *rhs = new DomainLFIntegrator(f);
   rhs->SetIntRule(&IntRules.GetSplitRule(geom, 4));
   b.AddDomainIntegrator(rhs);
   b.Assemble();

   GridFunction x(&fes);
   x = 0.0;
   OperatorPtr A;
   Vector B, X;
   a.FormLinearSystem(ess_tdofs, x, b, A, X, B);
   GSSmoother M(*A.As<SparseMatrix>());
   PCG(*A, M, B, X, 0, 2000, 1e-24, 0.0);
   a.RecoverFEMSolution(X, b, x);

   const IntegrationRule *irs[Geometry::NumGeom];
   SplitRules(4, irs);
   l2_err = x.ComputeL2Error(u, irs);
   h1_err = x.ComputeGradError(&grad_u, irs);
}

// Checks that the function gf is continuous across the interior faces of its
// mesh, and that the boundary elements of its space give the traces of the
// elements.
void CheckConformity(const GridFunction &gf)
{
   const FiniteElementSpace &fes = *gf.FESpace();
   Mesh &mesh = *fes.GetMesh();
   for (int f = 0; f < mesh.GetNumFaces(); f++)
   {
      FaceElementTransformations *ft = mesh.GetFaceElementTransformations(f);
      if (ft->Elem2No < 0) { continue; }
      const Geometry::Type face_geom = mesh.GetFaceGeometry(f);
      // Points inside and on the boundaries of the sub-simplices of the face.
      for (const IntegrationRule *ir :
           {
              &IntRules.Get(face_geom, 5), &IntRules.GetSplitRule(face_geom, 3),
              Geometries.GetVertices(face_geom)
           })
      {
         for (int q = 0; q < ir->GetNPoints(); q++)
         {
            IntegrationPoint eip1, eip2;
            ft->Loc1.Transform(ir->IntPoint(q), eip1);
            ft->Loc2.Transform(ir->IntPoint(q), eip2);
            const real_t v1 = gf.GetValue(ft->Elem1No, eip1);
            const real_t v2 = gf.GetValue(ft->Elem2No, eip2);
            REQUIRE(v1 == MFEM_Approx(v2));
         }
      }
   }

   // Boundary traces.
   Array<int> dofs;
   Vector dof_vals, shape;
   for (int be = 0; be < mesh.GetNBE(); be++)
   {
      const FiniteElement &bfe = *fes.GetBE(be);
      fes.GetBdrElementDofs(be, dofs);
      gf.GetSubVector(dofs, dof_vals);
      shape.SetSize(bfe.GetDof());
      // The boundary element and the face may be oriented differently, so
      // map the points through physical space.
      ElementTransformation &btr = *mesh.GetBdrElementTransformation(be);
      FaceElementTransformations *ft = mesh.GetBdrFaceTransformations(be);
      const IntegrationRule &ir =
         IntRules.GetSplitRule(bfe.GetGeomType(), 3);
      Vector phys;
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         bfe.CalcShape(ir.IntPoint(q), shape);
         btr.Transform(ir.IntPoint(q), phys);
         IntegrationPoint eip;
         REQUIRE(ft->Elem1->TransformBack(phys, eip) ==
                 InverseElementTransformation::Inside);
         REQUIRE(dof_vals * shape ==
                 MFEM_Approx(gf.GetValue(ft->Elem1No, eip)));
      }
   }
}

} // namespace split_elements

using namespace split_elements;

TEST_CASE("Split elements: shape functions", "[SplitElements]")
{
   const int i = GENERATE(range(0, 6));
   const std::unique_ptr<FiniteElement> fe = MakeSplitElement(i);
   const int dof = fe->GetDof(), dim = fe->GetDim();
   const Geometry::Type geom = fe->GetGeomType();
   const bool reduced = (i >= 3);
   CAPTURE(i);

   static const int split_dofs[3] = {3, 5, 15};
   REQUIRE(dof == (reduced ? Geometry::NumVerts[geom] : split_dofs[dim - 1]));
   REQUIRE(fe->GetOrder() == 1);
   REQUIRE(fe->GetMapType() == FiniteElement::VALUE);

   const IntegrationRule &nodes = fe->GetNodes();
   Vector shape(dof);
   DenseMatrix dshape(dof, dim);
   real_t x[3];

   SECTION("Nodes: vertices, then face centers, then the center")
   {
      const IntegrationRule &ref_vert = *Geometries.GetVertices(geom);
      const int nv = Geometry::NumVerts[geom];
      for (int j = 0; j < nv; j++)
      {
         REQUIRE(Distance(nodes[j], ref_vert[j]) == MFEM_Approx(0.0));
      }
      if (!reduced)
      {
         for (int f = 0; dim == 3 && f < 6; f++)
         {
            REQUIRE(Distance(nodes[nv + f], CubeFaceCenter(f)) ==
                    MFEM_Approx(0.0));
         }
         REQUIRE(Distance(nodes[dof - 1], Center(dim)) == MFEM_Approx(0.0));
      }
   }

   SECTION("Nodal basis")
   {
      for (int j = 0; j < dof; j++)
      {
         fe->CalcShape(nodes[j], shape);
         for (int k = 0; k < dof; k++)
         {
            REQUIRE(shape(k) == MFEM_Approx(k == j ? 1.0 : 0.0));
         }
      }
   }

   SECTION("Partition of unity, positivity and linear reproduction")
   {
      Vector f_nodes(dof);
      for (int j = 0; j < dof; j++)
      {
         nodes[j].Get(x, dim);
         f_nodes(j) = LinearFunc(x, dim);
      }
      Vector grad(dim);
      for (const IntegrationRule &pts : {TestPoints(geom), KinkPoints(geom)})
      {
         for (int q = 0; q < pts.GetNPoints(); q++)
         {
            const IntegrationPoint &ip = pts.IntPoint(q);
            fe->CalcShape(ip, shape);
            fe->CalcDShape(ip, dshape);
            REQUIRE(shape.Sum() == MFEM_Approx(1.0));
            REQUIRE(shape.Min() >= -1e-12);
            ip.Get(x, dim);
            REQUIRE(shape * f_nodes == MFEM_Approx(LinearFunc(x, dim)));
            dshape.MultTranspose(f_nodes, grad);
            for (int d = 0; d < dim; d++)
            {
               REQUIRE(grad(d) == MFEM_Approx(LinearGrad(d)));
            }
         }
      }
   }

   SECTION("Gradients match finite differences")
   {
      const real_t h = 1e-6;
      const IntegrationRule pts = TestPoints(geom);
      Vector shape_p(dof), shape_m(dof);
      for (int q = 0; q < pts.GetNPoints(); q++)
      {
         fe->CalcDShape(pts.IntPoint(q), dshape);
         for (int d = 0; d < dim; d++)
         {
            pts.IntPoint(q).Get(x, dim);
            IntegrationPoint ip;
            x[d] += h;
            ip.Set(x, dim);
            fe->CalcShape(ip, shape_p);
            x[d] -= 2.0 * h;
            ip.Set(x, dim);
            fe->CalcShape(ip, shape_m);
            for (int j = 0; j < dof; j++)
            {
               const real_t fd = (shape_p(j) - shape_m(j)) / (2.0 * h);
               REQUIRE(fd == MFEM_Approx(dshape(j, d), 1e-6, 1e-6));
            }
         }
      }
   }

   SECTION("Continuity across the sub-simplex boundaries")
   {
      const real_t h = 1e-8;
      const IntegrationRule pts = KinkPoints(geom);
      Vector shape_p(dof);
      for (int q = 0; q < pts.GetNPoints(); q++)
      {
         fe->CalcShape(pts.IntPoint(q), shape);
         for (int d = 0; d < dim; d++)
         {
            for (const real_t step : {-h, h})
            {
               pts.IntPoint(q).Get(x, dim);
               x[d] += step;
               IntegrationPoint ip;
               ip.Set(x, dim);
               fe->CalcShape(ip, shape_p);
               shape_p -= shape;
               REQUIRE(shape_p.Normlinf() <= 10.0 * h);
            }
         }
      }
   }
}

TEST_CASE("Split elements: reduced averages", "[SplitElements]")
{
   const int i = GENERATE(3, 4, 5);
   const std::unique_ptr<FiniteElement> fe = MakeSplitElement(i);
   const std::unique_ptr<FiniteElement> split_fe = MakeSplitElement(i - 3);
   const int dof = fe->GetDof(), dim = fe->GetDim();
   CAPTURE(i);
   Vector shape(dof);

   // The center: the average of all vertices.
   fe->CalcShape(Center(dim), shape);
   for (int j = 0; j < dof; j++)
   {
      REQUIRE(shape(j) == MFEM_Approx(1.0 / dof));
   }

   // The face centers of the cube: the average of the face vertices.
   using cube = Geometry::Constants<Geometry::CUBE>;
   for (int f = 0; dim == 3 && f < cube::NumFaces; f++)
   {
      fe->CalcShape(CubeFaceCenter(f), shape);
      for (int j = 0; j < dof; j++)
      {
         const int *fv = cube::FaceVert[f];
         const bool in_face = std::find(fv, fv + 4, j) != fv + 4;
         REQUIRE(shape(j) == MFEM_Approx(in_face ? 0.25 : 0.0));
      }
   }

   // The reduced element is the split element with the averaged values at the
   // added vertices.
   const int split_dof = split_fe->GetDof();
   DenseMatrix avg(split_dof, dof);
   Vector split_shape(split_dof);
   for (int j = 0; j < split_dof; j++)
   {
      fe->CalcShape(split_fe->GetNodes()[j], shape);
      avg.SetRow(j, shape);
   }
   const IntegrationRule pts = TestPoints(fe->GetGeomType());
   Vector avg_shape(dof);
   for (int q = 0; q < pts.GetNPoints(); q++)
   {
      fe->CalcShape(pts.IntPoint(q), shape);
      split_fe->CalcShape(pts.IntPoint(q), split_shape);
      avg.MultTranspose(split_shape, avg_shape);
      avg_shape -= shape;
      REQUIRE(avg_shape.Normlinf() == MFEM_Approx(0.0));
   }
}

TEST_CASE("Split elements: exact integration with GetSplitRule",
          "[SplitElements]")
{
   const int i = GENERATE(range(0, 6));
   const std::unique_ptr<FiniteElement> fe = MakeSplitElement(i);
   const int dof = fe->GetDof(), dim = fe->GetDim();
   CAPTURE(i);

   // Order 2 for the mass and order 0 for the stiffness matrix are exact, so
   // higher orders give the same matrices.
   DenseMatrix mass, stiff, mass_ref, stiff_ref;
   ReferenceMatrices(*fe, 2, 0, mass, stiff);
   ReferenceMatrices(*fe, 8, 6, mass_ref, stiff_ref);
   mass -= mass_ref;
   stiff -= stiff_ref;
   REQUIRE(mass.MaxMaxNorm() == MFEM_Approx(0.0));
   REQUIRE(stiff.MaxMaxNorm() == MFEM_Approx(0.0));

   // Analytic values: on a simplex T of dimension d, the integral of a
   // barycentric coordinate is |T|/(d+1), and of its square 2|T|/((d+1)(d+2)).
   // The sub-simplices have volume 1/2, 1/4 and 1/24, and each contains the
   // center.
   static const int num_sub[3] = {2, 4, 24};
   const real_t vol = 1.0 / num_sub[dim - 1];
   Vector integrals(dof);
   mass_ref.GetRowSums(integrals);
   if (i < 3)
   {
      // The vertices are in 1, 2 and 6 sub-simplices, the face centers in 4.
      static const int vert_sub[3] = {1, 2, 6};
      const int nv = 1 << dim;
      for (int j = 0; j < nv; j++)
      {
         REQUIRE(integrals(j) == MFEM_Approx(vert_sub[dim - 1] * vol /
                                             (dim + 1)));
      }
      for (int j = nv; j < dof - 1; j++)
      {
         REQUIRE(integrals(j) == MFEM_Approx(4 * vol / (dim + 1)));
      }
      REQUIRE(integrals(dof - 1) == MFEM_Approx(1.0 / (dim + 1)));
      REQUIRE(mass_ref(dof - 1, dof - 1) ==
              MFEM_Approx(2.0 / ((dim + 1) * (dim + 2))));
   }
   else
   {
      // By symmetry, all vertex shape functions have the same integral.
      for (int j = 0; j < dof; j++)
      {
         REQUIRE(integrals(j) == MFEM_Approx(1.0 / dof));
      }
   }
}

TEST_CASE("Split elements: conformity", "[SplitElements]")
{
   const int dim = GENERATE(2, 3);
   const bool reduced = GENERATE(false, true);
   const int num_orient = (dim == 2) ? 4 : 24;
   std::unique_ptr<FiniteElementCollection> fec;
   if (reduced) { fec.reset(new H1SplitReduced_FECollection); }
   else { fec.reset(new H1Split_FECollection(dim)); }

   for (int o1 = 0; o1 < num_orient; o1++)
   {
      for (int o2 = 0; o2 < num_orient; o2++)
      {
         CAPTURE(dim, reduced, o1, o2);
         Mesh mesh = MeshOrientation(dim, o1, o2);
         FiniteElementSpace fes(&mesh, fec.get());
         GridFunction gf(&fes);
         gf.Randomize(o1 * num_orient + o2);
         CheckConformity(gf);
      }
   }

   // Boundary elements on a mesh with several elements.
   Mesh mesh = MakeMesh(dim, 2);
   FiniteElementSpace fes(&mesh, fec.get());
   GridFunction gf(&fes);
   gf.Randomize(1);
   CheckConformity(gf);
}

TEST_CASE("Split elements: collections", "[SplitElements]")
{
   const int dim = GENERATE(1, 2, 3);
   H1Split_FECollection split_fec(dim);
   H1SplitReduced_FECollection reduced_fec;

   for (const FiniteElementCollection *fec :
        {
           (FiniteElementCollection *) &split_fec,
           (FiniteElementCollection *) &reduced_fec
        })
   {
      const std::unique_ptr<FiniteElementCollection> fec_new(
         FiniteElementCollection::New(fec->Name()));
      REQUIRE(std::string(fec_new->Name()) == fec->Name());
      for (Geometry::Type g :
           {
              Geometry::POINT, Geometry::SEGMENT,
              Geometry::SQUARE, Geometry::CUBE
           })
      {
         REQUIRE(fec_new->DofForGeometry(g) == fec->DofForGeometry(g));
      }
      REQUIRE(fec->FiniteElementForDim(dim) != nullptr);
   }

   REQUIRE(split_fec.DofForGeometry(Geometry::SEGMENT) == (dim == 1 ? 1 : 0));
   REQUIRE(split_fec.FiniteElementForGeometry(Geometry::SEGMENT)->GetDof() ==
           (dim == 1 ? 3 : 2));

#ifdef MFEM_USE_EXCEPTIONS
   // Simplex meshes are rejected.
   if (dim > 1)
   {
      Mesh mesh = (dim == 2) ?
                  Mesh::MakeCartesian2D(2, 2, Element::TRIANGLE) :
                  Mesh::MakeCartesian3D(2, 2, 2, Element::TETRAHEDRON);
      REQUIRE_THROWS(FiniteElementSpace(&mesh, &split_fec));
      REQUIRE_THROWS(FiniteElementSpace(&mesh, &reduced_fec));
   }
#endif
}

TEST_CASE("Split spaces", "[SplitElements]")
{
   const int dim = GENERATE(1, 2, 3);
   const bool reduced = GENERATE(false, true);
   CAPTURE(dim, reduced);
   std::unique_ptr<FiniteElementCollection> fec;
   if (reduced) { fec.reset(new H1SplitReduced_FECollection); }
   else { fec.reset(new H1Split_FECollection(dim)); }

   const IntegrationRule *irs[Geometry::NumGeom];
   SplitRules(2, irs);

   SECTION("Dofs and projection of a linear function")
   {
      const int n = 3;
      Mesh mesh = MakeMesh(dim, n);
      FiniteElementSpace fes(&mesh, fec.get());
      REQUIRE(fes.GetTrueVSize() == SplitDofs(dim, n, reduced));

      FunctionCoefficient f([dim](const Vector &x)
      {
         return LinearFunc(x.GetData(), dim);
      });
      GridFunction gf(&fes);
      gf.ProjectCoefficient(f);
      REQUIRE(gf.ComputeL2Error(f, irs) == MFEM_Approx(0.0));
   }

   SECTION("Poisson convergence")
   {
      const int n0 = (dim == 3) ? 4 : 8;
      real_t l2_err[2], h1_err[2];
      for (int r = 0; r < 2; r++)
      {
         Mesh mesh = MakeMesh(dim, n0 << r);
         FiniteElementSpace fes(&mesh, fec.get());
         SolvePoisson(fes, l2_err[r], h1_err[r]);
      }
      const real_t l2_rate = std::log2(l2_err[0] / l2_err[1]);
      const real_t h1_rate = std::log2(h1_err[0] / h1_err[1]);
      CAPTURE(l2_err[1], h1_err[1], l2_rate, h1_rate);
      REQUIRE(h1_rate > 0.9);
      REQUIRE(h1_rate < 1.2);
      REQUIRE(l2_rate > 1.8);
   }
}

#ifdef MFEM_USE_MPI

TEST_CASE("Split spaces in parallel", "[SplitElements][Parallel]")
{
   const int dim = GENERATE(2, 3);
   const bool reduced = GENERATE(false, true);
   CAPTURE(dim, reduced);
   std::unique_ptr<FiniteElementCollection> fec;
   if (reduced) { fec.reset(new H1SplitReduced_FECollection); }
   else { fec.reset(new H1Split_FECollection(dim)); }

   const int n = 4;
   Mesh mesh = MakeMesh(dim, n);
   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   ParFiniteElementSpace pfes(&pmesh, fec.get());
   REQUIRE(pfes.GlobalTrueVSize() == SplitDofs(dim, n, reduced));

   const IntegrationRule *irs[Geometry::NumGeom];
   SplitRules(4, irs);

   // Projection of a linear function.
   FunctionCoefficient f([dim](const Vector &x)
   {
      return LinearFunc(x.GetData(), dim);
   });
   ParGridFunction pgf(&pfes);
   pgf.ProjectCoefficient(f);
   REQUIRE(pgf.ComputeL2Error(f, irs) == MFEM_Approx(0.0));

   // Poisson problem: the errors equal those of the serial solve.
   FunctionCoefficient u(PoissonSolution), rhs(PoissonRhs);
   VectorFunctionCoefficient grad_u(dim, PoissonGradient);
   const Geometry::Type geom = mesh.GetTypicalElementGeometry();

   Array<int> ess_tdofs;
   pfes.GetBoundaryTrueDofs(ess_tdofs);
   ParBilinearForm a(&pfes);
   DiffusionIntegrator *diff = new DiffusionIntegrator;
   diff->SetIntRule(&IntRules.GetSplitRule(geom, 0));
   a.AddDomainIntegrator(diff);
   a.Assemble();
   ParLinearForm b(&pfes);
   DomainLFIntegrator *rhs_integ = new DomainLFIntegrator(rhs);
   rhs_integ->SetIntRule(&IntRules.GetSplitRule(geom, 4));
   b.AddDomainIntegrator(rhs_integ);
   b.Assemble();

   ParGridFunction x(&pfes);
   x = 0.0;
   OperatorPtr A;
   Vector B, X;
   a.FormLinearSystem(ess_tdofs, x, b, A, X, B);
   HypreBoomerAMG amg(*A.As<HypreParMatrix>());
   amg.SetPrintLevel(0);
   CGSolver cg(MPI_COMM_WORLD);
   cg.SetRelTol(1e-12);
   cg.SetMaxIter(500);
   cg.SetOperator(*A);
   cg.SetPreconditioner(amg);
   cg.Mult(B, X);
   a.RecoverFEMSolution(X, b, x);
   const real_t l2_err = x.ComputeL2Error(u, irs);
   const real_t h1_err = x.ComputeGradError(&grad_u, irs);

   FiniteElementSpace fes(&mesh, fec.get());
   real_t l2_serial, h1_serial;
   SolvePoisson(fes, l2_serial, h1_serial);
   REQUIRE(l2_err == MFEM_Approx(l2_serial, 1e-8, 1e-8));
   REQUIRE(h1_err == MFEM_Approx(h1_serial, 1e-8, 1e-8));
}

#endif // MFEM_USE_MPI
