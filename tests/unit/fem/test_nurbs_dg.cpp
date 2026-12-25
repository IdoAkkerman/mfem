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

// Tests of the DG coupling of NURBS patches on the new core
// (nurbs-dg/IMPLEMENTATION.md): detached interfaces (entity copies, split
// knot classes), face transformations of the new core, interface cells on
// matching and nonmatching interfaces, and interior penalty (SIPG) Poisson
// in the L2-per-patch mode and the mixed H1 mode.

#include "mfem.hpp"
#include "unit_tests.hpp"

#include <cmath>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

using namespace mfem;

namespace
{

const std::string data = "../../data/";
const std::string nmeshes = "../../miniapps/nurbs/meshes/";

// A square split into 2 x 2 linear patches: the center vertex 4 is interior.
const char *four_squares =
   R"(MFEM NURBS mesh v1.0

dimension
2

elements
4
1 3 0 1 4 3
1 3 1 2 5 4
1 3 3 4 7 6
1 3 4 5 8 7

boundary
8
1 1 0 1
1 1 1 2
1 1 2 5
1 1 5 8
1 1 8 7
1 1 7 6
1 1 6 3
1 1 3 0

edges
12
0 0 1
0 3 4
0 6 7
1 1 2
1 4 5
1 7 8
2 0 3
2 1 4
2 2 5
3 3 6
3 4 7
3 5 8

vertices
9

patches

knotvectors
2
1 2 0 0 1 1
1 2 0 0 1 1

dimension
2

controlpoints
0 0 1
0.5 0 1
0 0.5 1
0.5 0.5 1

knotvectors
2
1 2 0 0 1 1
1 2 0 0 1 1

dimension
2

controlpoints
0.5 0 1
1 0 1
0.5 0.5 1
1 0.5 1

knotvectors
2
1 2 0 0 1 1
1 2 0 0 1 1

dimension
2

controlpoints
0 0.5 1
0.5 0.5 1
0 1 1
0.5 1 1

knotvectors
2
1 2 0 0 1 1
1 2 0 0 1 1

dimension
2

controlpoints
0.5 0.5 1
1 0.5 1
0.5 1 1
1 1 1
)";

Mesh ReadFourSquares()
{
   std::istringstream is(four_squares);
   return Mesh(is, 1, 1);
}

/// The topology face shared by patches @a a and @a b (-1 if none).
int SharedFace(const Mesh &mesh, int a, int b)
{
   const Mesh &topo = mesh.GetNURBSCore()->Topology();
   for (int f = 0; f < topo.GetNumFaces(); f++)
   {
      int e1, e2;
      topo.GetFaceElements(f, &e1, &e2);
      if ((e1 == a && e2 == b) || (e1 == b && e2 == a)) { return f; }
   }
   return -1;
}

/// Insert @a n - 1 equally spaced breakpoints into every span of the knot
/// classes of patch @a p.
void RefinePatchClasses(Mesh &mesh, int p, int n)
{
   const nurbs::MeshExtension &mext = *mesh.GetNURBSCore();
   Array<int> cls;
   for (int d = 0; d < mesh.Dimension(); d++)
   {
      cls.Append(mext.PatchDirection(p, d).kclass);
   }
   cls.Sort();
   cls.Unique();
   for (int c : cls)
   {
      const Vector v = mesh.GetNURBSCore()->GetBreakpoints(c).values;
      Vector add((v.Size() - 1)*(n - 1));
      for (int i = 0, k = 0; i < v.Size() - 1; i++)
      {
         for (int j = 1; j < n; j++)
         {
            add(k++) = v(i) + (v(i + 1) - v(i))*j/n;
         }
      }
      mesh.InsertNURBSBreakpoints(c, add);
   }
}

/** Largest error of a face transformation at interior points: Face vs
    Elem1 o Loc1 vs Elem2 o Loc2 (points), and the face Jacobian vs the
    Jacobian of Elem1 o Loc1. @a outward: the normal points out of Elem1. */
real_t FaceConsistency(FaceElementTransformations &T, bool &outward)
{
   const int sdim = T.GetSpaceDim();
   const IntegrationRule &ir = IntRules.Get(T.GetGeometryType(), 7);
   Vector xf(sdim), x1(sdim), x2(sdim), nor(sdim);
   real_t err = 0.0;
   outward = true;
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);
      T.SetAllIntPoints(&ip);
      T.Transform(ip, xf);
      T.Elem1->Transform(T.GetElement1IntPoint(), x1);
      x1 -= xf;
      err = std::max(err, x1.Normlinf());
      if (T.Elem2No >= 0)
      {
         T.Elem2->Transform(T.GetElement2IntPoint(), x2);
         x2 -= xf;
         err = std::max(err, x2.Normlinf());
      }
      if (sdim > 1)
      {
         // J_face = J1 dLoc1
         DenseMatrix J(sdim, sdim - 1);
         T.Loc1.Transf.SetIntPoint(&ip);
         Mult(T.Elem1->Jacobian(), T.Loc1.Transf.Jacobian(), J);
         J -= T.Jacobian();
         err = std::max(err, J.MaxMaxNorm());
         // outward: the push-forward of a reference direction into element
         // 1 (normal part only matters) has a negative normal component
         CalcOrtho(T.Jacobian(), nor);
         const IntegrationPoint &e1 = T.GetElement1IntPoint();
         Vector din(sdim), dphys(sdim);
         din(0) = 0.5 - e1.x;
         if (sdim > 1) { din(1) = 0.5 - e1.y; }
         if (sdim > 2) { din(2) = 0.5 - e1.z; }
         T.Elem1->Jacobian().Mult(din, dphys);
         if (nor*dphys >= 0.0) { outward = false; }
      }
   }
   return err;
}

/// Max distance between the element maps of two meshes with the same
/// element numbering, at Gauss points.
real_t GeometryDifference(Mesh &m1, Mesh &m2)
{
   REQUIRE(m1.GetNE() == m2.GetNE());
   real_t d = 0.0;
   Vector x1, x2;
   for (int e = 0; e < m1.GetNE(); e++)
   {
      const IntegrationRule &ir = IntRules.Get(m1.GetElementGeometry(e), 5);
      ElementTransformation *T1 = m1.GetElementTransformation(e);
      for (int i = 0; i < ir.GetNPoints(); i++)
      {
         T1->Transform(ir.IntPoint(i), x1);
         m2.GetElementTransformation(e)->Transform(ir.IntPoint(i), x2);
         x1 -= x2;
         d = std::max(d, x1.Normlinf());
      }
   }
   return d;
}

// Exact solutions: smooth, and linear (in the space: patch test).
real_t SmoothU(const Vector &x)
{
   real_t u = sin(M_PI*x(0) + 0.3);
   if (x.Size() > 1) { u *= cos(0.8*M_PI*x(1)); }
   if (x.Size() > 2) { u *= 1.0 + 0.5*x(2); }
   return u;
}

void SmoothGrad(const Vector &x, Vector &g)
{
   const int d = x.Size();
   g.SetSize(d);
   const real_t sx = sin(M_PI*x(0) + 0.3), cx = cos(M_PI*x(0) + 0.3);
   const real_t cy = (d > 1) ? cos(0.8*M_PI*x(1)) : 1.0;
   const real_t sy = (d > 1) ? sin(0.8*M_PI*x(1)) : 0.0;
   const real_t fz = (d > 2) ? 1.0 + 0.5*x(2) : 1.0;
   g(0) = M_PI*cx*cy*fz;
   if (d > 1) { g(1) = -0.8*M_PI*sx*sy*fz; }
   if (d > 2) { g(2) = 0.5*sx*cy; }
}

real_t SmoothF(const Vector &x)
{
   return ((x.Size() > 1) ? 1.64*M_PI*M_PI : M_PI*M_PI)*SmoothU(x);
}

real_t LinearU(const Vector &x)
{
   real_t u = 1.0 + 2.0*x(0);
   if (x.Size() > 1) { u -= 3.0*x(1); }
   if (x.Size() > 2) { u += 0.5*x(2); }
   return u;
}

void LinearGrad(const Vector &x, Vector &g)
{
   g.SetSize(x.Size());
   g(0) = 2.0;
   if (x.Size() > 1) { g(1) = -3.0; }
   if (x.Size() > 2) { g(2) = 0.5; }
}

real_t ZeroF(const Vector &) { return 0.0; }

struct SIPGResult
{
   real_t l2 = 0.0, h1 = 0.0;
   int ndofs = 0;
   Vector x;
};

enum class FaceTerms { Interface, Interior, None };

/** SIPG Poisson (Nitsche on the boundary) on @a mesh with the natural NURBS
    space of degree @a p (@a p0o in the classes of patch 0 if > 0). */
SIPGResult SolveSIPG(Mesh &mesh, int p, bool linear,
                     FaceTerms terms = FaceTerms::Interface, int p0o = -1,
                     int qorder = -1)
{
   const int dim = mesh.Dimension();
   const nurbs::MeshExtension &mext = *mesh.GetNURBSCore();
   Array<int> degrees(mext.NumClasses());
   degrees = p;
   if (p0o > 0)
   {
      for (int d = 0; d < dim; d++)
      {
         degrees[mext.PatchDirection(0, d).kclass] = p0o;
      }
   }
   const int pmax = degrees.Max();
   auto *sext = new nurbs::SpaceExtension(
      mext, nurbs::SpaceExtension::GeometryRespectingSpec(
         mext, mesh.GetNURBSGeometrySpec(), degrees), true);
   NURBSFECollection fec(pmax);
   FiniteElementSpace fes(&mesh, sext, &fec);

   FunctionCoefficient u(linear ? LinearU : SmoothU);
   FunctionCoefficient f(linear ? ZeroF : SmoothF);
   VectorFunctionCoefficient grad(dim, linear ? LinearGrad : SmoothGrad);
   ConstantCoefficient one(1.0);
   const real_t sigma = -1.0, kappa = (pmax + 1.0)*(pmax + 1.0);

   // optional quadrature of order qorder everywhere
   const IntegrationRule *eir = nullptr, *fir = nullptr;
   if (qorder > 0)
   {
      eir = &IntRules.Get(mesh.GetElementGeometry(0), qorder);
      fir = &IntRules.Get(dim == 2 ? Geometry::SEGMENT : Geometry::SQUARE,
                          qorder);
   }
   auto Rule = [](NonlinearFormIntegrator *i, const IntegrationRule *ir)
   {
      if (ir) { i->SetIntRule(ir); }
      return i;
   };
   auto LRule = [](LinearFormIntegrator *i, const IntegrationRule *ir)
   {
      if (ir) { i->SetIntRule(ir); }
      return i;
   };

   LinearForm b(&fes);
   b.AddDomainIntegrator(LRule(new DomainLFIntegrator(f), eir));
   b.AddBdrFaceIntegrator(LRule(new DGDirichletLFIntegrator(u, one, sigma,
                                                            kappa), fir));
   b.Assemble();

   auto DG = [&]()
   {
      return static_cast<BilinearFormIntegrator*>(
                Rule(new DGDiffusionIntegrator(one, sigma, kappa), fir));
   };
   BilinearForm a(&fes);
   a.AddDomainIntegrator(static_cast<BilinearFormIntegrator*>(
                            Rule(new DiffusionIntegrator(one), eir)));
   if (terms == FaceTerms::Interface) { a.AddInterfaceFaceIntegrator(DG()); }
   else if (terms == FaceTerms::Interior) { a.AddInteriorFaceIntegrator(DG()); }
   a.AddBdrFaceIntegrator(DG());
   a.Assemble();
   a.Finalize();

   GridFunction x(&fes);
   x = 0.0;
   GSSmoother M(a.SpMat());
   CGSolver cg;
   cg.SetOperator(a.SpMat());
   cg.SetPreconditioner(M);
   cg.SetRelTol(1e-14);
   cg.SetAbsTol(0.0);
   cg.SetMaxIter(20000);
   cg.SetPrintLevel(0);
   cg.Mult(b, x);

   SIPGResult r;
   r.l2 = x.ComputeL2Error(u);
   r.h1 = x.ComputeGradError(&grad);
   r.ndofs = fes.GetVSize();
   r.x = x;
   return r;
}

/** Observed rates of the L2 and broken H1 errors over @a levels uniform
    refinements, at the finest pair. */
void Rates(Mesh &mesh, int p, int levels, real_t &rl2, real_t &rh1,
           int p0o = -1)
{
   real_t l2_prev = 0.0, h1_prev = 0.0;
   for (int l = 0; l < levels; l++)
   {
      if (l > 0) { mesh.UniformRefinement(); }
      SIPGResult r = SolveSIPG(mesh, p, false, FaceTerms::Interface, p0o);
      if (l > 0)
      {
         rl2 = std::log2(l2_prev/r.l2);
         rh1 = std::log2(h1_prev/r.h1);
      }
      l2_prev = r.l2;
      h1_prev = r.h1;
   }
}

} // namespace

TEST_CASE("NURBS DG entity copies", "[NURBSDG]")
{
   SECTION("nothing detached: the same mesh")
   {
      Mesh m1(data + "square-disc-nurbs.mesh", 1, 1);
      Mesh m2(data + "square-disc-nurbs.mesh", 1, 1);
      Array<int> none;
      m2.DetachNURBSInterfaces(none);
      REQUIRE(m1.GetNV() == m2.GetNV());
      REQUIRE(m1.GetNURBSCore()->NumClasses() ==
              m2.GetNURBSCore()->NumClasses());
      for (int e = 0; e < m1.GetNE(); e++)
      {
         Array<int> v1, v2;
         m1.GetElementVertices(e, v1);
         m2.GetElementVertices(e, v2);
         for (int k = 0; k < v1.Size(); k++) { REQUIRE(v1[k] == v2[k]); }
      }
      REQUIRE(GeometryDifference(m1, m2) == MFEM_Approx(0.0));
      REQUIRE(m2.GetNumNURBSInterfaceFaces() == 0);
   }

   SECTION("interior edge with an interior vertex")
   {
      // Detach the edge between patches 0 and 1 (vertex 1 on the boundary,
      // vertex 4 interior). Around vertex 4 the patches stay connected
      // through the other three edges, so it is not split; vertex 1 is.
      Mesh mesh = ReadFourSquares();
      REQUIRE(mesh.HasNURBSCore());
      REQUIRE(mesh.GetNURBSCore()->NumClasses() == 4);
      REQUIRE(mesh.GetNV() == 9);
      const int f = SharedFace(mesh, 0, 1);
      REQUIRE(f >= 0);
      Mesh orig(mesh);
      Array<int> faces({f});
      mesh.DetachNURBSInterfaces(faces);
      const nurbs::MeshExtension &mext = *mesh.GetNURBSCore();
      REQUIRE(mext.NumClasses() == 5);
      REQUIRE(mesh.GetNV() == 10);
      REQUIRE(mext.Copies().NumEdges() == 13);
      REQUIRE(mext.Copies().NumVertices() == 10);
      REQUIRE(GeometryDifference(orig, mesh) == MFEM_Approx(0.0));
      mesh.UniformRefinement();
      orig.UniformRefinement();
      // the detached edge has 3 points: vertex 1 and the midpoint split
      REQUIRE(mesh.GetNV() == 27);
      REQUIRE(GeometryDifference(orig, mesh) == MFEM_Approx(0.0, 1e-14));
      REQUIRE(mesh.GetNumNURBSInterfaceFaces() == 2);
      // the H1 space is split on the detached edge only
      NURBSFECollection fec(2);
      FiniteElementSpace fes(&mesh, &fec);
      FiniteElementSpace ofes(&orig, &fec);
      // 4 x 4 + ... : the detached edge has 4 DOFs in degree 2 (3 spans
      // after... ) of which all but the interior vertex are doubled
      const int nedge = 2 + 2 - 1; // degree 2, 2 spans: 4 DOFs, minus vertex 4
      REQUIRE(fes.GetNDofs() == ofes.GetNDofs() + nedge);
   }

   SECTION("detaching keeps the geometry")
   {
      for (std::string file : {data + "square-disc-nurbs.mesh",
                               data + "beam-hex-nurbs.mesh",
                               data + "ball-nurbs.mesh",
                               data + "pipe-nurbs.mesh",
                               nmeshes + "two-squares-nurbs-rot.mesh",
                               nmeshes + "two-cubes-nurbs-rot.mesh"
                              })
      {
         CAPTURE(file);
         Mesh orig(file, 1, 1);
         orig.UniformRefinement();
         Mesh mesh(orig);
         mesh.DetachNURBSInterfaces();
         REQUIRE(mesh.GetNBE() == orig.GetNBE());
         REQUIRE(GeometryDifference(orig, mesh) == MFEM_Approx(0.0, 1e-14));
         REQUIRE(mesh.NURBSInterfaceGap() == MFEM_Approx(0.0, 1e-14));
         // the elements of different patches share no vertex
         const nurbs::MeshExtension &mext = *mesh.GetNURBSCore();
         std::vector<int> vpatch(mesh.GetNV(), -1);
         for (int e = 0; e < mesh.GetNE(); e++)
         {
            int ijk[3];
            const int p = mext.GetElementPatch(e, ijk);
            Array<int> v;
            mesh.GetElementVertices(e, v);
            for (int k : v)
            {
               REQUIRE((vpatch[k] < 0 || vpatch[k] == p));
               vpatch[k] = p;
            }
         }
      }
   }
}

TEST_CASE("NURBS DG face transformations", "[NURBSDG]")
{
   SECTION("interior faces of the new core")
   {
      for (std::string file : {data + "square-disc-nurbs.mesh",
                               data + "disc-nurbs.mesh",
                               data + "pipe-nurbs.mesh",
                               nmeshes + "two-squares-nurbs-rot.mesh",
                               nmeshes + "two-cubes-nurbs-rot.mesh"
                              })
      {
         CAPTURE(file);
         Mesh mesh(file, 1, 1);
         mesh.UniformRefinement();
         int nint = 0;
         for (int f = 0; f < mesh.GetNumFaces(); f++)
         {
            FaceElementTransformations *T =
               mesh.GetInteriorFaceTransformations(f);
            if (!T) { continue; }
            nint++;
            bool outward;
            REQUIRE(FaceConsistency(*T, outward) == MFEM_Approx(0.0, 1e-12));
            REQUIRE(outward);
         }
         REQUIRE(nint > 0);
      }
   }

   SECTION("interface cells, matching and nonmatching")
   {
      struct Case { std::string file; int p0r; int ncells; };
      for (Case c : std::vector<Case>
   {
      {data + "beam-quad-nurbs.mesh", 1, 2},
         {data + "beam-quad-nurbs.mesh", 3, 6},
         {nmeshes + "two-squares-nurbs-rot.mesh", 1, 2},
         {nmeshes + "two-squares-nurbs-rot.mesh", 3, 6},
         {data + "square-disc-nurbs.mesh", 2, 12},
         {data + "beam-hex-nurbs.mesh", 1, 4},
         {data + "beam-hex-nurbs.mesh", 3, 36},
         {nmeshes + "two-cubes-nurbs-rot.mesh", 1, 4},
         {nmeshes + "two-cubes-nurbs-rot.mesh", 3, 36},
         {data + "ball-nurbs.mesh", 2, 0}
      })
      {
         CAPTURE(c.file, c.p0r);
         Mesh mesh(c.file, 1, 1);
         mesh.UniformRefinement();
         mesh.DetachNURBSInterfaces();
         if (c.p0r > 1) { RefinePatchClasses(mesh, 0, c.p0r); }
         const int n = mesh.GetNumNURBSInterfaceFaces();
         if (c.ncells > 0) { REQUIRE(n == c.ncells); }
         REQUIRE(n > 0);
         REQUIRE(mesh.NURBSInterfaceGap() == MFEM_Approx(0.0, 1e-13));
         real_t area = 0.0;
         for (int i = 0; i < n; i++)
         {
            FaceElementTransformations *T =
               mesh.GetNURBSInterfaceFaceTransformations(i);
            bool outward;
            REQUIRE(FaceConsistency(*T, outward) == MFEM_Approx(0.0, 1e-12));
            REQUIRE(outward);
            const IntegrationRule &ir = IntRules.Get(T->GetGeometryType(), 8);
            for (int j = 0; j < ir.GetNPoints(); j++)
            {
               T->SetIntPoint(&ir.IntPoint(j));
               area += ir.IntPoint(j).weight*T->Weight();
            }
         }
         // the same interface area as before the refinement of patch 0
         Mesh ref(c.file, 1, 1);
         ref.UniformRefinement();
         ref.DetachNURBSInterfaces();
         real_t area_ref = 0.0;
         for (int i = 0; i < ref.GetNumNURBSInterfaceFaces(); i++)
         {
            FaceElementTransformations *T =
               ref.GetNURBSInterfaceFaceTransformations(i);
            const IntegrationRule &ir = IntRules.Get(T->GetGeometryType(), 8);
            for (int j = 0; j < ir.GetNPoints(); j++)
            {
               T->SetIntPoint(&ir.IntPoint(j));
               area_ref += ir.IntPoint(j).weight*T->Weight();
            }
         }
         REQUIRE(area == MFEM_Approx(area_ref, 1e-12));
      }
   }
}

TEST_CASE("NURBS DG SIPG convergence, matching", "[NURBSDG]")
{
   // L2 per patch: every interface detached. Optimal rates: p + 1 in L2, p
   // in the broken H1 seminorm.
   struct Case { std::string file; int p; int ref; int levels; };
   for (Case c : std::vector<Case>
{
   {data + "beam-quad-nurbs.mesh", 2, 1, 3},
      {data + "beam-quad-nurbs.mesh", 3, 1, 3},
      {data + "beam-quad-nurbs.mesh", 4, 1, 3},
      {data + "square-disc-nurbs.mesh", 2, 1, 3},
      {data + "square-disc-nurbs.mesh", 3, 2, 3},
      {data + "square-disc-nurbs.mesh", 4, 2, 3},
      {nmeshes + "two-squares-nurbs-rot.mesh", 2, 2, 3},
      {nmeshes + "two-squares-nurbs-rot.mesh", 3, 2, 3},
      {nmeshes + "two-squares-nurbs-rot.mesh", 4, 2, 3},
      {data + "beam-hex-nurbs.mesh", 2, 1, 3},
      {nmeshes + "two-cubes-nurbs-rot.mesh", 2, 1, 3},
      {nmeshes + "two-cubes-nurbs-rot.mesh", 3, 2, 2}
   })
   {
      CAPTURE(c.file, c.p);
      Mesh mesh(c.file, 1, 1);
      for (int l = 0; l < c.ref; l++) { mesh.UniformRefinement(); }
      mesh.DetachNURBSInterfaces();
      real_t rl2 = 0.0, rh1 = 0.0;
      Rates(mesh, c.p, c.levels, rl2, rh1);
      CAPTURE(rl2, rh1);
      REQUIRE(rl2 > c.p + 1 - 0.3);
      REQUIRE(rh1 > c.p - 0.3);
   }
}

namespace
{

/// Raise the geometry degree of the knot classes of patch @a p to @a q.
void ElevatePatchGeometry(Mesh &mesh, int p, int q)
{
   const nurbs::MeshExtension &mext = *mesh.GetNURBSCore();
   Array<int> degrees(mext.NumClasses());
   for (int c = 0; c < degrees.Size(); c++)
   {
      degrees[c] = mesh.GetNURBSGeometrySpec().cls[c].degree;
   }
   for (int d = 0; d < mesh.Dimension(); d++)
   {
      const int c = mext.PatchDirection(p, d).kclass;
      degrees[c] = std::max(degrees[c], q);
   }
   mesh.ElevateNURBSGeometry(degrees);
}

struct NonmatchingCase
{
   std::string file;
   int ref;   // uniform refinements before detaching
   int p0r;   // split factor of the spans of the classes of patch 0
   int p0g;   // geometry degree of the classes of patch 0 (-1: unchanged)
   int p;     // degree
   int p0o;   // degree of the classes of patch 0
   int levels;
};

/// A mesh with every interface detached and patch 0 nonmatching.
void MakeNonmatching(Mesh &mesh, const NonmatchingCase &c)
{
   for (int l = 0; l < c.ref; l++) { mesh.UniformRefinement(); }
   mesh.DetachNURBSInterfaces();
   if (c.p0g > 0) { ElevatePatchGeometry(mesh, 0, c.p0g); }
   if (c.p0r > 1) { RefinePatchClasses(mesh, 0, c.p0r); }
}

} // namespace

TEST_CASE("NURBS DG nonmatching interfaces", "[NURBSDG]")
{
   SECTION("geometry elevation is exact")
   {
      Mesh orig(data + "square-disc-nurbs.mesh", 1, 1);
      orig.UniformRefinement();
      Mesh mesh(orig);
      mesh.DetachNURBSInterfaces();
      ElevatePatchGeometry(mesh, 0, 4);
      REQUIRE(GeometryDifference(orig, mesh) == MFEM_Approx(0.0, 1e-13));
      REQUIRE(mesh.NURBSInterfaceGap() == MFEM_Approx(0.0, 1e-13));
      // the weights of the two sides differ: degree 4 on patch 0
      const nurbs::MeshExtension &mext = *mesh.GetNURBSCore();
      REQUIRE(mesh.GetNURBSGeometrySpec().cls[mext.PatchDirection(0, 0).kclass]
              .degree == 4);
      REQUIRE(mesh.GetNURBSGeometrySpec().cls[mext.PatchDirection(1, 0).kclass]
              .degree == 2);
   }

   // Different breakpoints, span counts, degrees and (geometry) weights on
   // the two sides of the interfaces of patch 0.
   const std::vector<NonmatchingCase> cases =
   {
      {data + "beam-quad-nurbs.mesh", 1, 3, -1, 2, 3, 3},
      {data + "square-disc-nurbs.mesh", 1, 2, 3, 2, 4, 3},
      {data + "square-disc-nurbs.mesh", 2, 3, 4, 3, 4, 2},
      {nmeshes + "two-squares-nurbs-rot.mesh", 1, 3, 2, 3, 2, 3},
      {data + "beam-hex-nurbs.mesh", 1, 2, 3, 2, 3, 2},
      {nmeshes + "two-cubes-nurbs-rot.mesh", 1, 2, 2, 2, 3, 2}
   };

   SECTION("patch test: a linear solution is exact")
   {
      // Polynomial geometry (weights 1): the linear solution is in the space
      // and every integral is exact, so SIPG reproduces it to round-off.
      const std::vector<NonmatchingCase> poly =
      {
         {data + "beam-quad-nurbs.mesh", 1, 3, 3, 2, 3, 0},
         {nmeshes + "two-squares-nurbs-rot.mesh", 1, 3, 2, 3, 2, 0},
         {data + "beam-hex-nurbs.mesh", 1, 2, 3, 2, 3, 0},
         {nmeshes + "two-cubes-nurbs-rot.mesh", 1, 2, 2, 2, 3, 0}
      };
      for (const NonmatchingCase &c : poly)
      {
         CAPTURE(c.file, c.p, c.p0o);
         Mesh mesh(c.file, 1, 1);
         MakeNonmatching(mesh, c);
         REQUIRE(mesh.NURBSInterfaceGap() == MFEM_Approx(0.0, 1e-13));
         SIPGResult r = SolveSIPG(mesh, c.p, true, FaceTerms::Interface, c.p0o);
         CAPTURE(r.l2, r.h1);
         REQUIRE(r.l2 < 1e-10);
         REQUIRE(r.h1 < 1e-9);
      }
      // Rational geometry: the linear solution is in the space, but Gauss
      // quadrature of the rational integrands is not exact, so the error is
      // the quadrature error; it falls quickly with the quadrature order.
      const NonmatchingCase c = cases[1];
      Mesh mesh(c.file, 1, 1);
      MakeNonmatching(mesh, c);
      SIPGResult r0 = SolveSIPG(mesh, c.p, true, FaceTerms::Interface,
                                c.p0o);
      SIPGResult r16 = SolveSIPG(mesh, c.p, true, FaceTerms::Interface,
                                 c.p0o, 16);
      CAPTURE(r0.l2, r16.l2);
      REQUIRE(r0.l2 < 1e-4);
      REQUIRE(r16.l2 < 1e-10);
      REQUIRE(r16.h1 < 1e-9);
   }

   SECTION("optimal convergence")
   {
      for (const NonmatchingCase &c : cases)
      {
         CAPTURE(c.file, c.p, c.p0o);
         Mesh mesh(c.file, 1, 1);
         MakeNonmatching(mesh, c);
         real_t rl2 = 0.0, rh1 = 0.0;
         Rates(mesh, c.p, c.levels, rl2, rh1, c.p0o);
         const int pmin = std::min(c.p, c.p0o);
         CAPTURE(rl2, rh1);
         REQUIRE(rl2 > pmin + 1 - 0.3);
         REQUIRE(rh1 > pmin - 0.3);
      }
   }
}

TEST_CASE("NURBS DG mixed H1 and DG interfaces", "[NURBSDG]")
{
   SECTION("every interface marked: the L2-per-patch result")
   {
      for (std::string file : {data + "square-disc-nurbs.mesh",
                               nmeshes + "two-cubes-nurbs-rot.mesh"
                              })
      {
         CAPTURE(file);
         Mesh m1(file, 1, 1), m2(file, 1, 1);
         m1.UniformRefinement();
         m2.UniformRefinement();
         m1.DetachNURBSInterfaces();
         // the same faces given as a list (the mixed-mode call)
         const Mesh &topo = m2.GetNURBSCore()->Topology();
         Array<int> all;
         for (int f = 0; f < topo.GetNumFaces(); f++)
         {
            int e1, e2;
            topo.GetFaceElements(f, &e1, &e2);
            if (e2 >= 0) { all.Append(f); }
         }
         m2.DetachNURBSInterfaces(all);
         SIPGResult r1 = SolveSIPG(m1, 2, false);
         SIPGResult r2 = SolveSIPG(m2, 2, false);
         REQUIRE(r1.ndofs == r2.ndofs);
         r1.x -= r2.x;
         REQUIRE(r1.x.Normlinf() == MFEM_Approx(0.0, 1e-12));
         // all interior faces (the face terms vanish inside the patches)
         SIPGResult r3 = SolveSIPG(m1, 2, false, FaceTerms::Interior);
         r3.x -= r2.x;
         REQUIRE(r3.x.Normlinf() < 1e-9*r2.x.Normlinf());
      }
   }

   SECTION("no interface marked: the ordinary H1 result")
   {
      for (std::string file : {data + "square-disc-nurbs.mesh",
                               nmeshes + "two-squares-nurbs-rot.mesh",
                               nmeshes + "two-cubes-nurbs-rot.mesh"
                              })
      {
         CAPTURE(file);
         Mesh m1(file, 1, 1), m2(file, 1, 1);
         m1.UniformRefinement();
         m2.UniformRefinement();
         Array<int> none;
         m2.DetachNURBSInterfaces(none);
         SIPGResult h1 = SolveSIPG(m1, 2, false, FaceTerms::None);
         SIPGResult r2 = SolveSIPG(m2, 2, false, FaceTerms::Interface);
         REQUIRE(h1.ndofs == r2.ndofs);
         Vector d(h1.x);
         d -= r2.x;
         REQUIRE(d.Normlinf() == MFEM_Approx(0.0, 1e-12));
         // interior penalty on every interior face of the H1 space: the
         // jumps vanish, the same solution up to round-off
         SIPGResult r3 = SolveSIPG(m1, 2, false, FaceTerms::Interior);
         d = h1.x;
         d -= r3.x;
         REQUIRE(d.Normlinf() < 1e-9*h1.x.Normlinf());
      }
   }

   SECTION("some interfaces marked")
   {
      // square-disc: two of the four interfaces DG, also nonmatching (the
      // classes of patch 0 refined, degree 3 there)
      for (int nm = 0; nm < 2; nm++)
      {
         CAPTURE(nm);
         Mesh mesh(data + "square-disc-nurbs.mesh", 1, 1);
         mesh.UniformRefinement();
         Array<int> faces;
         const Mesh &topo = mesh.GetNURBSCore()->Topology();
         for (int f = 0; f < topo.GetNumFaces(); f++)
         {
            int e1, e2;
            topo.GetFaceElements(f, &e1, &e2);
            if (e2 >= 0 && (e1 == 0 || e2 == 0)) { faces.Append(f); }
         }
         REQUIRE(faces.Size() == 2);
         mesh.DetachNURBSInterfaces(faces);
         if (nm) { RefinePatchClasses(mesh, 0, 2); }
         REQUIRE(mesh.GetNumNURBSInterfaceFaces() > 0);
         real_t rl2 = 0.0, rh1 = 0.0;
         Rates(mesh, 2, 3, rl2, rh1, nm ? 3 : -1);
         CAPTURE(rl2, rh1);
         REQUIRE(rl2 > 3 - 0.3);
         REQUIRE(rh1 > 2 - 0.3);
      }
      // ball: the six faces of the central patch DG, the rest conforming;
      // the errors stay close to those of the H1 space
      Mesh h1(data + "ball-nurbs.mesh", 1, 1), mixed(data + "ball-nurbs.mesh",
                                                     1, 1);
      h1.UniformRefinement();
      mixed.UniformRefinement();
      const Mesh &topo = mixed.GetNURBSCore()->Topology();
      int center = -1;
      for (int p = 0; p < topo.GetNE() && center < 0; p++)
      {
         Array<int> faces, ori;
         topo.GetElementFaces(p, faces, ori);
         bool interior = true;
         for (int f : faces)
         {
            int e1, e2;
            topo.GetFaceElements(f, &e1, &e2);
            interior = interior && (e2 >= 0);
         }
         if (interior) { center = p; }
      }
      REQUIRE(center >= 0);
      Array<int> faces, ori;
      topo.GetElementFaces(center, faces, ori);
      mixed.DetachNURBSInterfaces(faces);
      REQUIRE(mixed.GetNumNURBSInterfaceFaces() == 6*4);
      SIPGResult rh = SolveSIPG(h1, 2, false, FaceTerms::None);
      SIPGResult rm = SolveSIPG(mixed, 2, false);
      CAPTURE(rh.l2, rm.l2, rh.h1, rm.h1);
      REQUIRE(rm.l2 < 1.5*rh.l2);
      REQUIRE(rm.h1 < 1.5*rh.h1);
   }
}

#ifdef MFEM_USE_MPI

namespace
{

/** What the parallel and the serial SIPG solves must share: the energy
    x^T A x and b(x) of the test vector x_g = sin(1 + 0.37 g) (g the DOF of
    the space extension, the same numbering in serial and parallel), the
    errors of the solution and the number of true DOFs. */
struct DGCheck
{
   real_t energy = 0.0, rhs = 0.0, l2 = 0.0, h1 = 0.0;
   HYPRE_BigInt tsize = 0;
};

real_t TestValue(int g) { return std::sin(1.0 + 0.37*g); }

Array<int> SpaceDegrees(const nurbs::MeshExtension &mext, int p, int p0o)
{
   Array<int> degrees(mext.NumClasses());
   degrees = p;
   if (p0o > 0)
   {
      for (int d = 0; d < mext.Dimension(); d++)
      {
         degrees[mext.PatchDirection(0, d).kclass] = p0o;
      }
   }
   return degrees;
}

/// Add the SIPG terms of SolveSIPG() to @a a and @a b.
void AddSIPG(BilinearForm &a, LinearForm &b, FaceTerms terms, int pmax,
             Coefficient &u, Coefficient &f, Coefficient &one)
{
   const real_t sigma = -1.0, kappa = (pmax + 1.0)*(pmax + 1.0);
   b.AddDomainIntegrator(new DomainLFIntegrator(f));
   b.AddBdrFaceIntegrator(new DGDirichletLFIntegrator(u, one, sigma, kappa));
   a.AddDomainIntegrator(new DiffusionIntegrator(one));
   if (terms == FaceTerms::Interface)
   {
      a.AddInterfaceFaceIntegrator(new DGDiffusionIntegrator(one, sigma,
                                                             kappa));
   }
   else if (terms == FaceTerms::Interior)
   {
      a.AddInteriorFaceIntegrator(new DGDiffusionIntegrator(one, sigma,
                                                            kappa));
   }
   a.AddBdrFaceIntegrator(new DGDiffusionIntegrator(one, sigma, kappa));
}

DGCheck SerialCheck(Mesh &mesh, int p, int p0o, FaceTerms terms)
{
   const nurbs::MeshExtension &mext = *mesh.GetNURBSCore();
   const Array<int> degrees = SpaceDegrees(mext, p, p0o);
   auto *sext = new nurbs::SpaceExtension(
      mext, nurbs::SpaceExtension::GeometryRespectingSpec(
         mext, mesh.GetNURBSGeometrySpec(), degrees), true);
   NURBSFECollection fec(degrees.Max());
   FiniteElementSpace fes(&mesh, sext, &fec);
   FunctionCoefficient u(SmoothU), f(SmoothF);
   ConstantCoefficient one(1.0);
   BilinearForm a(&fes);
   LinearForm b(&fes);
   AddSIPG(a, b, terms, degrees.Max(), u, f, one);
   a.Assemble();
   a.Finalize();
   b.Assemble();
   Vector x(fes.GetVSize());
   for (int g = 0; g < x.Size(); g++) { x(g) = TestValue(g); }
   DGCheck c;
   c.energy = a.SpMat().InnerProduct(x, x);
   c.rhs = b*x;
   c.tsize = fes.GetTrueVSize();
   const SIPGResult r = SolveSIPG(mesh, p, false, terms, p0o);
   c.l2 = r.l2;
   c.h1 = r.h1;
   return c;
}

DGCheck ParallelCheck(ParMesh &pmesh, int p, int p0o, FaceTerms terms)
{
   const nurbs::MeshExtension &mext = *pmesh.GetNURBSCore();
   const Array<int> degrees = SpaceDegrees(mext, p, p0o);
   auto *sext = new nurbs::SpaceExtension(
      mext, nurbs::SpaceExtension::GeometryRespectingSpec(
         mext, pmesh.GetNURBSGeometrySpec(), degrees), true);
   NURBSFECollection fec(degrees.Max());
   ParFiniteElementSpace fes(&pmesh, sext, &fec);
   FunctionCoefficient u(SmoothU), f(SmoothF);
   VectorFunctionCoefficient grad(pmesh.Dimension(), SmoothGrad);
   ConstantCoefficient one(1.0);
   ParBilinearForm a(&fes);
   ParLinearForm b(&fes);
   AddSIPG(a, b, terms, degrees.Max(), u, f, one);
   a.Assemble();
   a.Finalize();
   b.Assemble();
   std::unique_ptr<HypreParMatrix> A(a.ParallelAssemble());
   std::unique_ptr<HypreParVector> B(b.ParallelAssemble());

   DGCheck c;
   {
      const Array<int> &l2g = fes.GetNURBSCoreGlobalDofs();
      Vector xl(fes.GetVSize()), X(fes.GetTrueVSize()), AX(X.Size());
      for (int l = 0; l < xl.Size(); l++) { xl(l) = TestValue(l2g[l]); }
      fes.GetRestrictionMatrix()->Mult(xl, X);
      A->Mult(X, AX);
      c.energy = InnerProduct(fes.GetComm(), AX, X);
      c.rhs = InnerProduct(fes.GetComm(), *B, X);
   }
   c.tsize = fes.GlobalTrueVSize();

   Vector X(fes.GetTrueVSize());
   X = 0.0;
   HypreSmoother M(*A, HypreSmoother::Jacobi);
   CGSolver cg(fes.GetComm());
   cg.SetRelTol(1e-14);
   cg.SetAbsTol(0.0);
   cg.SetMaxIter(20000);
   cg.SetPrintLevel(-1);
   cg.SetOperator(*A);
   cg.SetPreconditioner(M);
   cg.Mult(*B, X);
   ParGridFunction x(&fes);
   x.Distribute(X);
   c.l2 = x.ComputeL2Error(u);
   c.h1 = x.ComputeGradError(&grad);
   return c;
}

/// The partitionings: whole patches, round robin (patches split), METIS.
std::vector<Array<int>> Partitionings(const Mesh &mesh, int np)
{
   std::vector<Array<int>> parts(3);
   const nurbs::MeshExtension &mext = *mesh.GetNURBSCore();
   parts[0].SetSize(mesh.GetNE());
   parts[1].SetSize(mesh.GetNE());
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      int ijk[3];
      const int p = mext.GetElementPatch(e, ijk);
      parts[0][e] = (int) ((long long) p*np/mext.NumPatches());
      parts[1][e] = e % np;
   }
   return parts; // parts[2] empty: the default partitioning
}

void CompareChecks(const DGCheck &s, const DGCheck &p)
{
   REQUIRE(p.tsize == s.tsize);
   REQUIRE(std::abs(p.energy - s.energy) <= 1e-11*std::abs(s.energy));
   REQUIRE(std::abs(p.rhs - s.rhs) <= 1e-11*std::abs(s.rhs));
   REQUIRE(std::abs(p.l2 - s.l2) <= 1e-7*s.l2);
   REQUIRE(std::abs(p.h1 - s.h1) <= 1e-7*s.h1);
}

struct ParDGCase
{
   std::string name, file;
   int ref;            // uniform refinements before detaching
   std::string detach; // "all", or the topology faces
   int p0r, p0g, p, p0o;
   FaceTerms terms;
};

} // namespace

TEST_CASE("NURBS DG parallel SIPG", "[NURBSDG][Parallel]")
{
   const int np = Mpi::WorldSize();
   const std::vector<ParDGCase> cases =
   {
      {"matching 2D", data + "square-disc-nurbs.mesh", 1, "all", 1, -1, 2, -1, FaceTerms::Interface},
      {"matching 2D, interior faces", data + "square-disc-nurbs.mesh", 1, "all", 1, -1, 2, -1, FaceTerms::Interior},
      {"rotated 2D", nmeshes + "two-squares-nurbs-rot.mesh", 1, "all", 1, -1, 3, -1, FaceTerms::Interface},
      {"nonmatching 2D", data + "square-disc-nurbs.mesh", 0, "all", 2, 3, 2, 3, FaceTerms::Interface},
      {"mixed 2D", data + "square-disc-nurbs.mesh", 1, "8 10", 1, -1, 2, -1, FaceTerms::Interface},
      {"nonmatching 3D", nmeshes + "two-cubes-nurbs-rot.mesh", 0, "all", 2, 2, 2, 3, FaceTerms::Interface}
   };
   for (const ParDGCase &c : cases)
   {
      auto Prepare = [&c](Mesh &mesh)
      {
         for (int l = 0; l < c.ref; l++) { mesh.UniformRefinement(); }
         if (c.detach == "all") { mesh.DetachNURBSInterfaces(); }
         else
         {
            Array<int> faces;
            std::istringstream is(c.detach);
            int f;
            while (is >> f) { faces.Append(f); }
            mesh.DetachNURBSInterfaces(faces);
         }
         if (c.p0g > 0) { ElevatePatchGeometry(mesh, 0, c.p0g); }
         if (c.p0r > 1) { RefinePatchClasses(mesh, 0, c.p0r); }
      };
      Mesh mesh(c.file, 1, 1);
      Prepare(mesh);

      // the serial reference (on every rank), then one refinement of the
      // serial and the parallel mesh
      Mesh smesh(c.file, 1, 1);
      Prepare(smesh);
      smesh.UniformRefinement();
      const DGCheck s = SerialCheck(smesh, c.p, c.p0o, c.terms);

      std::vector<Array<int>> parts = Partitionings(mesh, np);
      int nshared = 0;
      for (int k = 0; k < (int) parts.size(); k++)
      {
         // interior face integrators: whole patches only (the face-neighbor
         // data does not support faces shared inside a patch)
         if (c.terms == FaceTerms::Interior && k > 0) { continue; }
         // (no SECTION: it would redo the serial references per section)
         INFO(c.name << ", partitioning " << k);
         {
            ParMesh pmesh(MPI_COMM_WORLD, mesh,
                          parts[k].Size() ? parts[k].GetData() : nullptr);
            pmesh.UniformRefinement();
            REQUIRE(pmesh.GlobalNURBSInterfaceGap() < 1e-12);
            const DGCheck p = ParallelCheck(pmesh, c.p, c.p0o, c.terms);
            CompareChecks(s, p);
            int ns = pmesh.GetNSharedNURBSInterfaceFaces(), gs;
            MPI_Allreduce(&ns, &gs, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
            nshared += gs;
         }
      }
      // some interface cells were on a rank boundary
      INFO(c.name);
      REQUIRE((np == 1 || nshared > 0));
   }
}

#endif // MFEM_USE_MPI
