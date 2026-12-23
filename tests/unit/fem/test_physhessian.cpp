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

// Tests of the physical-space derivatives of shape functions
// (CalcPhysDShape, CalcPhysHessian, CalcPhysLaplacian for scalar elements and
// CalcPhysDVShape for NURBS H(div) and H(curl) elements) against finite
// differences in physical coordinates. The physical point is perturbed and
// mapped back to the reference element with InverseElementTransformation; a
// fourth order central difference stencil is used.
//
// Meshes: affine, bilinear/trilinear distorted, curved high-order H1, curved
// polynomial NURBS and curved rational NURBS, in 2D and 3D. Every mesh is also
// tested after scaling by 1e-4 and 1e4: the relative errors must not depend on
// the scale and the scaled derivatives must agree with the unscaled ones.

#include "mfem.hpp"
#include "unit_tests.hpp"

#include <functional>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>

using namespace mfem;

namespace physhess
{

enum class MeshKind { Affine, Distorted, CurvedH1, NURBSPoly, NURBSRational };

static const char *KindName(MeshKind k)
{
   switch (k)
   {
      case MeshKind::Affine: return "affine";
      case MeshKind::Distorted: return "distorted";
      case MeshKind::CurvedH1: return "curved-H1";
      case MeshKind::NURBSPoly: return "curved-NURBS";
      case MeshKind::NURBSRational: return "rational-NURBS";
   }
   return "";
}

static bool IsNURBS(MeshKind k)
{
   return k == MeshKind::NURBSPoly || k == MeshKind::NURBSRational;
}

/// Apply @a f to every node (control point) of the mesh.
static void MapNodes(Mesh &mesh, std::function<void(Vector &)> f)
{
   GridFunction *nodes = mesh.GetNodes();
   MFEM_VERIFY(nodes, "mesh has no nodes");
   const FiniteElementSpace *fes = nodes->FESpace();
   const int sdim = mesh.SpaceDimension();
   Vector x(sdim);
   for (int i = 0; i < fes->GetNDofs(); i++)
   {
      for (int c = 0; c < sdim; c++) { x(c) = (*nodes)(fes->DofToVDof(i, c)); }
      f(x);
      for (int c = 0; c < sdim; c++) { (*nodes)(fes->DofToVDof(i, c)) = x(c); }
   }
   mesh.NodesUpdated();
}

/// Smooth curving map (identity plus a smooth perturbation).
static void Curve(Vector &x, real_t a)
{
   const int d = x.Size();
   Vector y(x);
   x(0) += a*sin(M_PI*y(1) + 0.3)*(1.0 + 0.5*y(0));
   x(1) += a*sin(M_PI*y(0) + 0.1)*(1.0 - 0.3*y(1));
   if (d == 3)
   {
      x(0) += 0.5*a*sin(M_PI*y(2));
      x(2) += a*sin(M_PI*(y(0) + y(1)) + 0.2);
   }
}

/// Deterministic node perturbation (used for the distorted multilinear meshes).
static void Wobble(Vector &x, real_t a)
{
   const int d = x.Size();
   Vector y(x);
   x(0) += a*sin(13.1*y(0) + 7.3*y(1) + (d == 3 ? 5.7*y(2) : 0.0));
   x(1) += a*cos(11.3*y(0) - 9.1*y(1) + (d == 3 ? 3.1*y(2) : 0.0));
   if (d == 3) { x(2) += a*sin(5.1*y(0) + 4.3*y(1) - 12.7*y(2)); }
}

/// An affine, non-diagonal map.
static void Affine(Vector &x)
{
   const int d = x.Size();
   Vector y(x);
   if (d == 2)
   {
      x(0) = 1.0*y(0) + 0.3*y(1) + 0.1;
      x(1) = -0.2*y(0) + 0.8*y(1) - 0.2;
   }
   else
   {
      x(0) = 1.0*y(0) + 0.3*y(1) - 0.1*y(2) + 0.1;
      x(1) = -0.2*y(0) + 0.8*y(1) + 0.2*y(2) - 0.2;
      x(2) = 0.1*y(0) - 0.25*y(1) + 0.9*y(2) + 0.3;
   }
}

/** Build a test mesh. @a simplex selects triangles/tetrahedra for the H1
    meshes (ignored for NURBS meshes). @a single_patch selects single-patch
    rational NURBS meshes (needed by the NURBS H(div) spaces). */
static Mesh MakeMesh(int dim, MeshKind kind, bool simplex = false,
                     bool single_patch = false)
{
   if (IsNURBS(kind))
   {
      if (kind == MeshKind::NURBSRational && single_patch)
      {
         Mesh mesh(dim == 2 ? "../../data/disc-nurbs-single-patch.mesh"
                   : "../../data/ball-nurbs-single-patch.mesh", 1, 1);
         mesh.NURBSUniformRefinement();
         return mesh;
      }
      if (kind == MeshKind::NURBSRational)
      {
         Mesh mesh(dim == 2 ? "../../data/square-disc-nurbs.mesh"
                   : "../../data/pipe-nurbs.mesh", 1, 1);
         return mesh;
      }
      Mesh mesh(dim == 2 ? "../../data/square-nurbs.mesh"
                : "../../data/cube-nurbs.mesh", 1, 1);
      mesh.DegreeElevate(dim == 2 ? 2 : 1);
      mesh.NURBSUniformRefinement();
      MapNodes(mesh, [](Vector &x) { Curve(x, 0.1); });
      return mesh;
   }

   Element::Type type;
   if (dim == 2) { type = simplex ? Element::TRIANGLE : Element::QUADRILATERAL; }
   else { type = simplex ? Element::TETRAHEDRON : Element::HEXAHEDRON; }
   Mesh mesh = (dim == 2) ? Mesh::MakeCartesian2D(2, 2, type, true)
               : Mesh::MakeCartesian3D(2, 2, 2, type);
   switch (kind)
   {
      case MeshKind::Affine:
         mesh.SetCurvature(1);
         MapNodes(mesh, Affine);
         break;
      case MeshKind::Distorted:
         mesh.SetCurvature(1);
         MapNodes(mesh, [](Vector &x) { Wobble(x, 0.06); });
         break;
      case MeshKind::CurvedH1:
         mesh.SetCurvature(3);
         MapNodes(mesh, [](Vector &x) { Curve(x, 0.1); });
         break;
      default: break;
   }
   return mesh;
}

static void ScaleMesh(Mesh &mesh, real_t s)
{
   MapNodes(mesh, [s](Vector &x) { x *= s; });
}

/// Interior test points (valid for all reference geometries).
static const real_t test_pts[3][3] =
{
   {0.2, 0.3, 0.15}, {0.45, 0.2, 0.2}, {0.15, 0.25, 0.4}
};

static IntegrationPoint TestPoint(int i)
{
   IntegrationPoint ip;
   ip.Set3(test_pts[i][0], test_pts[i][1], test_pts[i][2]);
   return ip;
}

/// Evaluates a quantity at the point currently set in the transformation.
using EvalFn = std::function<void(ElementTransformation &, Vector &)>;

/** Fourth-order central difference of @a f in physical coordinates at the
    reference point @a ip0. On return column k of @a df holds d f / d x_k. The
    step is 1e-3 times the smallest singular value of J (the shortest local
    length scale of the element). */
static void PhysFD(ElementTransformation &T, const IntegrationPoint &ip0,
                   const EvalFn &f, int n, DenseMatrix &df)
{
   T.SetIntPoint(&ip0);
   const int dim = T.GetDimension(), sdim = T.GetSpaceDim();
   const real_t h = 1e-3*T.Jacobian().CalcSingularvalue(dim-1);
   Vector x0;
   T.Transform(ip0, x0);

   InverseElementTransformation inv(&T);
   inv.SetSolverType(InverseElementTransformation::Newton);
   inv.SetPhysicalRelTol(1e-14);
   inv.SetMaxIter(50);

   const real_t steps[4] = {-2.0, -1.0, 1.0, 2.0};
   const real_t wts[4] = {1.0/12, -8.0/12, 8.0/12, -1.0/12};
   df.SetSize(n, sdim);
   df = 0.0;
   Vector x(sdim), val(n);
   IntegrationPoint ip;
   for (int k = 0; k < sdim; k++)
   {
      for (int s = 0; s < 4; s++)
      {
         x = x0;
         x(k) += steps[s]*h;
         inv.SetInitialGuess(ip0);
         const int res = inv.Transform(x, ip);
         REQUIRE(res != InverseElementTransformation::Unknown);
         T.SetIntPoint(&ip);
         f(T, val);
         for (int i = 0; i < n; i++) { df(i, k) += wts[s]*val(i)/h; }
      }
   }
   T.SetIntPoint(&ip0);
}

/// Index of the packed symmetric pair (i,j) for dimension @a dim.
static int Packed(int i, int j, int dim)
{
   if (i > j) { std::swap(i, j); }
   // rows of the upper triangle: offset(i) = i*dim - i*(i-1)/2
   return i*dim - (i*(i-1))/2 + (j - i);
}

/// Index of the sorted triple (a,b,c) in the packed third-derivative layout.
static int Packed3(int a, int b, int c, int dim)
{
   int t[3] = {a, b, c};
   std::sort(t, t + 3);
   int q = 0;
   for (int i = 0; i < dim; i++)
   {
      for (int j = i; j < dim; j++)
      {
         for (int k = j; k < dim; k++, q++)
         {
            if (i == t[0] && j == t[1] && k == t[2]) { return q; }
         }
      }
   }
   MFEM_ABORT("invalid triple");
   return -1;
}

/// Evaluates a quantity at a reference point.
using RefEvalFn = std::function<void(const IntegrationPoint &, Vector &)>;

/** Fourth-order central difference of @a f in reference coordinates at
    @a ip0, step 1e-3. Column k of @a df holds d f / d xi_k. */
static void RefFD(int dim, const IntegrationPoint &ip0, const RefEvalFn &f,
                  int n, DenseMatrix &df)
{
   const real_t h = 1e-3;
   const real_t steps[4] = {-2.0, -1.0, 1.0, 2.0};
   const real_t wts[4] = {1.0/12, -8.0/12, 8.0/12, -1.0/12};
   df.SetSize(n, dim);
   df = 0.0;
   Vector val(n);
   for (int k = 0; k < dim; k++)
   {
      for (int s = 0; s < 4; s++)
      {
         IntegrationPoint ip = ip0;
         real_t *x[3] = {&ip.x, &ip.y, &ip.z};
         *x[k] += steps[s]*h;
         f(ip, val);
         for (int i = 0; i < n; i++) { df(i, k) += wts[s]*val(i)/h; }
      }
   }
}

/// max |a - b| / max |b|
static real_t RelErr(const Vector &a, const Vector &b)
{
   Vector d(a);
   d -= b;
   const real_t nb = b.Normlinf();
   return (nb > 0.0) ? d.Normlinf()/nb : d.Normlinf();
}

/// Accumulates the largest error seen for a quantity.
struct ErrorLog
{
   real_t max_err = 0.0;
   void Add(real_t e) { max_err = std::max(max_err, e); }
};

/// Errors of the scalar quantities on one mesh.
struct ScalarErrors
{
   ErrorLog grad, hess, lapl;
};

/** Compare CalcPhysDShape, CalcPhysHessian and CalcPhysLaplacian with finite
    differences of the lower order physical quantity. The analytic values at
    each point are appended to @a vals (used for the scaling test). */
static ScalarErrors CheckScalar(Mesh &mesh, const FiniteElementSpace &fes,
                                Vector &vals)
{
   ScalarErrors errs;
   const int dim = mesh.Dimension();
   const int hsize = (dim*(dim+1))/2;
   const int ne = std::min(mesh.GetNE(), 4);
   std::vector<real_t> all;
   for (int e = 0; e < ne; e++)
   {
      const FiniteElement *fe = fes.GetFE(e);
      ElementTransformation *T = mesh.GetElementTransformation(e);
      const int dof = fe->GetDof();
      Vector shape(dof), lap(dof), lap_fd(dof);
      DenseMatrix dshape(dof, dim), hess(dof, hsize), df;

      for (int p = 0; p < 3; p++)
      {
         const IntegrationPoint ip = TestPoint(p);
         T->SetIntPoint(&ip);
         fe->CalcPhysDShape(*T, dshape);
         fe->CalcPhysHessian(*T, hess);
         fe->CalcPhysLaplacian(*T, lap);
         for (int i = 0; i < dshape.Height()*dshape.Width(); i++)
         { all.push_back(dshape.GetData()[i]); }
         for (int i = 0; i < hess.Height()*hess.Width(); i++)
         { all.push_back(hess.GetData()[i]); }
         for (int i = 0; i < dof; i++) { all.push_back(lap(i)); }

         // gradient vs FD of the values
         PhysFD(*T, ip, [&](ElementTransformation &Tr, Vector &v)
         {
            v.SetSize(dof);
            fe->CalcPhysShape(Tr, v);
         }, dof, df);
         {
            Vector a(dshape.GetData(), dof*dim), b(df.GetData(), dof*dim);
            errs.grad.Add(RelErr(a, b));
         }

         // Hessian vs FD of the gradient
         PhysFD(*T, ip, [&](ElementTransformation &Tr, Vector &v)
         {
            DenseMatrix g(dof, dim);
            fe->CalcPhysDShape(Tr, g);
            v.SetSize(dof*dim);
            std::copy(g.GetData(), g.GetData() + dof*dim, v.GetData());
         }, dof*dim, df);
         Vector a(dof*dim*dim), b(dof*dim*dim);
         lap_fd = 0.0;
         for (int k = 0; k < dim; k++)
         {
            for (int l = 0; l < dim; l++)
            {
               for (int i = 0; i < dof; i++)
               {
                  const int o = i + dof*(k + dim*l);
                  a(o) = hess(i, Packed(k, l, dim));
                  b(o) = df(i + dof*k, l);
                  if (k == l) { lap_fd(i) += df(i + dof*k, l); }
               }
            }
         }
         errs.hess.Add(RelErr(a, b));
         errs.lapl.Add(RelErr(lap, lap_fd));
      }
   }
   vals.SetSize((int)all.size());
   for (int i = 0; i < vals.Size(); i++) { vals(i) = all[i]; }
   return errs;
}

/// Errors of the vector (H(div) or H(curl)) quantities on one mesh.
struct VectorErrors
{
   ErrorLog grad;
};

/** Compare CalcPhysDVShape with finite differences of CalcPhysVShape. Works
    for any vector element (H(div) or H(curl) Piola map). */
static VectorErrors CheckVectorGrad(Mesh &mesh, const FiniteElementSpace &fes,
                                    Vector &vals)
{
   VectorErrors errs;
   const int dim = mesh.Dimension();
   const int ne = std::min(mesh.GetNE(), 4);
   std::vector<real_t> all;
   for (int e = 0; e < ne; e++)
   {
      const FiniteElement *fe = fes.GetFE(e);
      ElementTransformation *T = mesh.GetElementTransformation(e);
      const int dof = fe->GetDof();
      DenseTensor dvshape(dof, dim, dim);
      DenseMatrix df;

      for (int p = 0; p < 3; p++)
      {
         const IntegrationPoint ip = TestPoint(p);
         T->SetIntPoint(&ip);
         fe->CalcPhysDVShape(*T, dvshape);
         for (int i = 0; i < dvshape.TotalSize(); i++)
         { all.push_back(dvshape.Data()[i]); }

         PhysFD(*T, ip, [&](ElementTransformation &Tr, Vector &v)
         {
            DenseMatrix s(dof, dim);
            fe->CalcPhysVShape(Tr, s);
            v.SetSize(dof*dim);
            std::copy(s.GetData(), s.GetData() + dof*dim, v.GetData());
         }, dof*dim, df);
         Vector a(dof*dim*dim), b(dof*dim*dim);
         for (int c = 0; c < dim; c++)
         {
            for (int k = 0; k < dim; k++)
            {
               for (int i = 0; i < dof; i++)
               {
                  const int o = i + dof*(c + dim*k);
                  a(o) = dvshape(i, c, k);
                  b(o) = df(i + dof*c, k);
               }
            }
         }
         errs.grad.Add(RelErr(a, b));
      }
   }
   vals.SetSize((int)all.size());
   for (int i = 0; i < vals.Size(); i++) { vals(i) = all[i]; }
   return errs;
}

/** Undo the length scaling of the stored derivative values: values of
    derivatives of order k scale as s^(-k) (H(div) values add another s^(1-dim)
    from the Piola map, which is the same for all entries and is removed by
    @a extra). */
static void Unscale(Vector &v, const Array<int> &orders, real_t s, real_t extra)
{
   MFEM_VERIFY(v.Size() == orders.Size(), "");
   for (int i = 0; i < v.Size(); i++) { v(i) *= pow(s, orders[i])*extra; }
}

// Tolerance on the relative FD error. The fourth-order stencil with h =
// 1e-3*sigma_min(J) gives errors of 1e-12..1e-8; a missing geometric term
// gives O(1e-2).
static const real_t fd_tol = 1e-6;
// Tolerance on the agreement of the unscaled derivatives across scales.
static const real_t scale_tol = 1e-9;

} // namespace physhess

using namespace physhess;

TEST_CASE("Physical scalar derivatives vs finite differences",
          "[PhysHessian]")
{
   const int dim = GENERATE(2, 3);
   const MeshKind kind = GENERATE(MeshKind::Affine, MeshKind::Distorted,
                                  MeshKind::CurvedH1, MeshKind::NURBSPoly,
                                  MeshKind::NURBSRational);
   const bool simplex = GENERATE(false, true);
   if (simplex && (IsNURBS(kind) || kind == MeshKind::Distorted)) { return; }

   const real_t scales[3] = {1.0, 1e-4, 1e4};
   Vector ref_vals;
   Array<int> orders;
   for (int si = 0; si < 3; si++)
   {
      const real_t s = scales[si];
      Mesh mesh = MakeMesh(dim, kind, simplex);
      if (s != 1.0) { ScaleMesh(mesh, s); }

      std::unique_ptr<FiniteElementCollection> fec;
      std::unique_ptr<FiniteElementSpace> fes;
      if (IsNURBS(kind))
      {
         fec.reset(new NURBSFECollection(3));
         fes.reset(new FiniteElementSpace(
                      &mesh, new NURBSExtension(mesh.NURBSExt(), 3), fec.get()));
      }
      else
      {
         fec.reset(new H1_FECollection(3, dim));
         fes.reset(new FiniteElementSpace(&mesh, fec.get()));
      }

      Vector vals;
      ScalarErrors errs = CheckScalar(mesh, *fes, vals);
      std::cout << "scalar " << dim << "D " << std::setw(15) << KindName(kind)
                << (simplex ? " simplex" : "        ") << " scale "
                << std::setw(6) << s << std::scientific << std::setprecision(2)
                << "  grad " << errs.grad.max_err
                << "  hess " << errs.hess.max_err
                << "  lapl " << errs.lapl.max_err
                << std::defaultfloat << std::endl;

      CAPTURE(dim, KindName(kind), simplex, s);
      CHECK(errs.grad.max_err < fd_tol);
      CHECK(errs.hess.max_err < fd_tol);
      CHECK(errs.lapl.max_err < fd_tol);

      // Scale consistency of the analytic values themselves.
      if (si == 0)
      {
         ref_vals = vals;
         // derivative orders of the stored entries, per point
         const int ne = std::min(mesh.GetNE(), 4);
         const int hsize = (dim*(dim+1))/2;
         for (int e = 0; e < ne; e++)
         {
            const int dof = fes->GetFE(e)->GetDof();
            for (int p = 0; p < 3; p++)
            {
               for (int i = 0; i < dof*dim; i++) { orders.Append(1); }
               for (int i = 0; i < dof*hsize; i++) { orders.Append(2); }
               for (int i = 0; i < dof; i++) { orders.Append(2); }
            }
         }
      }
      else
      {
         Unscale(vals, orders, s, 1.0);
         const real_t err = RelErr(vals, ref_vals);
         CAPTURE(err);
         CHECK(err < scale_tol);
      }
   }
}

TEST_CASE("Physical NURBS H(div) gradients vs finite differences",
          "[PhysHessian][NURBS]")
{
   const int dim = GENERATE(2, 3);
   const MeshKind kind = GENERATE(MeshKind::Affine, MeshKind::NURBSPoly,
                                  MeshKind::NURBSRational);
   const int order = 2;

   const real_t scales[3] = {1.0, 1e-4, 1e4};
   Vector ref_vals;
   for (int si = 0; si < 3; si++)
   {
      const real_t s = scales[si];
      Mesh mesh = (kind == MeshKind::Affine) ?
                  Mesh(dim == 2 ? "../../data/square-nurbs.mesh"
                       : "../../data/cube-nurbs.mesh", 1, 1)
                  : MakeMesh(dim, kind, false, true);
      if (kind == MeshKind::Affine)
      {
         mesh.DegreeElevate(1);
         mesh.NURBSUniformRefinement();
         MapNodes(mesh, Affine);
      }
      if (s != 1.0) { ScaleMesh(mesh, s); }

      NURBS_HDivFECollection fec(order, dim);
      FiniteElementSpace fes(&mesh, new NURBSExtension(mesh.NURBSExt(), order),
                             &fec);

      Vector vals;
      VectorErrors errs = CheckVectorGrad(mesh, fes, vals);
      std::cout << "hdiv   " << dim << "D " << std::setw(15)
                << (kind == MeshKind::Affine ? "affine-NURBS" : KindName(kind))
                << " scale " << std::setw(6) << s
                << std::scientific << std::setprecision(2)
                << "  dvshape " << errs.grad.max_err
                << std::defaultfloat << std::endl;

      CAPTURE(dim, KindName(kind), s);
      CHECK(errs.grad.max_err < fd_tol);

      if (si == 0) { ref_vals = vals; }
      else
      {
         // grad v ~ s^(-1) * s^(1-dim) (Piola)
         Array<int> orders(vals.Size());
         orders = 1;
         Unscale(vals, orders, s, pow(s, dim-1));
         const real_t err = RelErr(vals, ref_vals);
         CAPTURE(err);
         CHECK(err < scale_tol);
      }
   }
}

/** NURBS mesh for the H(curl) tests. NURBS H(curl) spaces need single-patch
    meshes, so all kinds are built from the single-patch square/cube (or the
    single-patch disc/ball for the rational case):
    - Affine: refined square/cube mapped by an affine map,
    - Distorted: piecewise multilinear map (degree 1, refined, control points
      perturbed),
    - NURBSPoly: degree elevated, refined and smoothly curved,
    - NURBSRational: the single-patch disc/ball. */
static Mesh MakeSinglePatchMesh(int dim, MeshKind kind)
{
   if (kind == MeshKind::NURBSRational) { return MakeMesh(dim, kind, false, true); }
   Mesh mesh(dim == 2 ? "../../data/square-nurbs.mesh"
             : "../../data/cube-nurbs.mesh", 1, 1);
   switch (kind)
   {
      case MeshKind::Affine:
         mesh.DegreeElevate(1);
         mesh.NURBSUniformRefinement();
         MapNodes(mesh, Affine);
         break;
      case MeshKind::Distorted:
         mesh.NURBSUniformRefinement();
         mesh.NURBSUniformRefinement();
         MapNodes(mesh, [](Vector &x) { Wobble(x, 0.04); });
         break;
      case MeshKind::NURBSPoly:
         mesh.DegreeElevate(dim == 2 ? 2 : 1);
         mesh.NURBSUniformRefinement();
         MapNodes(mesh, [](Vector &x) { Curve(x, 0.1); });
         break;
      default:
         MFEM_ABORT("unsupported mesh kind");
   }
   return mesh;
}

TEST_CASE("Physical NURBS H(curl) gradients vs finite differences",
          "[PhysHessian][NURBS]")
{
   const int dim = GENERATE(2, 3);
   const MeshKind kind = GENERATE(MeshKind::Affine, MeshKind::Distorted,
                                  MeshKind::NURBSPoly,
                                  MeshKind::NURBSRational);
   const int order = 2;

   const real_t scales[3] = {1.0, 1e-4, 1e4};
   Vector ref_vals;
   for (int si = 0; si < 3; si++)
   {
      const real_t s = scales[si];
      Mesh mesh = MakeSinglePatchMesh(dim, kind);
      if (s != 1.0) { ScaleMesh(mesh, s); }

      NURBS_HCurlFECollection fec(order, dim);
      FiniteElementSpace fes(&mesh, new NURBSExtension(mesh.NURBSExt(), order),
                             &fec);

      Vector vals;
      VectorErrors errs = CheckVectorGrad(mesh, fes, vals);
      std::cout << "hcurl  " << dim << "D " << std::setw(15)
                << (kind == MeshKind::Affine ? "affine-NURBS" :
                    kind == MeshKind::Distorted ? "distorted-NURBS" :
                    KindName(kind))
                << " scale " << std::setw(6) << s
                << std::scientific << std::setprecision(2)
                << "  dvshape " << errs.grad.max_err
                << std::defaultfloat << std::endl;

      CAPTURE(dim, KindName(kind), s);
      CHECK(errs.grad.max_err < fd_tol);

      if (si == 0) { ref_vals = vals; }
      else
      {
         // grad v ~ s^(-1) * s^(-1) (covariant Piola map J^-T)
         Array<int> orders(vals.Size());
         orders = 1;
         Unscale(vals, orders, s, s);
         const real_t err = RelErr(vals, ref_vals);
         CAPTURE(err);
         CHECK(err < scale_tol);
      }
   }
}

/** Compare packed third derivatives @a d3 (n x size3) with the reference FD
    @a df (n*size2 x dim) of the packed second derivatives. */
static real_t CompareD3(int dim, int n, const DenseMatrix &d3,
                        const DenseMatrix &df)
{
   const int hsize = (dim*(dim+1))/2;
   Vector a(n*hsize*dim), b(n*hsize*dim);
   int o = 0;
   for (int x = 0; x < dim; x++)
   {
      for (int y = x; y < dim; y++)
      {
         for (int z = 0; z < dim; z++)
         {
            for (int i = 0; i < n; i++, o++)
            {
               a(o) = d3(i, Packed3(x, y, z, dim));
               b(o) = df(i + n*Packed(x, y, dim), z);
            }
         }
      }
   }
   return RelErr(a, b);
}

TEST_CASE("NURBS third derivatives vs finite differences",
          "[PhysHessian][NURBS]")
{
   const int dim = GENERATE(1, 2, 3);
   const MeshKind kind = GENERATE(MeshKind::NURBSPoly, MeshKind::NURBSRational);
   if (dim == 1 && kind == MeshKind::NURBSRational) { return; }

   Mesh mesh = (dim == 1) ? Mesh("../../data/segment-nurbs.mesh", 1, 1)
               : MakeMesh(dim, kind);
   if (dim == 1)
   {
      mesh.DegreeElevate(2);
      mesh.NURBSUniformRefinement();
      MapNodes(mesh, [](Vector &x) { x(0) += 0.1*sin(M_PI*x(0) + 0.3); });
   }
   const int hsize = (dim*(dim+1))/2;
   const int tsize = (dim*(dim+1)*(dim+2))/6;
   const int sdim = mesh.SpaceDimension();

   // Shape functions: a NURBS space of order 4 (rational on rational meshes)
   NURBSFECollection fec(4);
   FiniteElementSpace fes(&mesh, new NURBSExtension(mesh.NURBSExt(), 4), &fec);

   real_t err_shape = 0.0, err_trans = 0.0;
   const int ne = std::min(mesh.GetNE(), 4);
   for (int e = 0; e < ne; e++)
   {
      const FiniteElement *fe = fes.GetFE(e);
      ElementTransformation *T = mesh.GetElementTransformation(e);
      const int dof = fe->GetDof();
      DenseMatrix d3(dof, tsize), df;
      for (int p = 0; p < 3; p++)
      {
         const IntegrationPoint ip = TestPoint(p);
         fe->CalcD3Shape(ip, d3);
         RefFD(dim, ip, [&](const IntegrationPoint &q, Vector &v)
         {
            DenseMatrix h(dof, hsize);
            fe->CalcHessian(q, h);
            v.SetSize(dof*hsize);
            std::copy(h.GetData(), h.GetData() + dof*hsize, v.GetData());
         }, dof*hsize, df);
         err_shape = std::max(err_shape, CompareD3(dim, dof, d3, df));

         T->SetIntPoint(&ip);
         DenseMatrix d3x = T->ThirdDerivative();
         // Cached value is returned on the second call
         REQUIRE(T->ThirdDerivative().GetData() == T->ThirdDerivative().GetData());
         RefFD(dim, ip, [&](const IntegrationPoint &q, Vector &v)
         {
            T->SetIntPoint(&q);
            const DenseMatrix &h = T->Hessian();
            v.SetSize(sdim*hsize);
            std::copy(h.GetData(), h.GetData() + sdim*hsize, v.GetData());
         }, sdim*hsize, df);
         err_trans = std::max(err_trans, CompareD3(dim, sdim, d3x, df));
      }
   }
   std::cout << "d3     " << dim << "D " << std::setw(15) << KindName(kind)
             << std::scientific << std::setprecision(2)
             << "  CalcD3Shape " << err_shape
             << "  ThirdDerivative " << err_trans
             << std::defaultfloat << std::endl;
   CAPTURE(dim, KindName(kind));
   CHECK(err_shape < fd_tol);
   CHECK(err_trans < fd_tol);
}

TEST_CASE("NURBS H(div) reference Hessians vs finite differences",
          "[PhysHessian][NURBS]")
{
   const int dim = GENERATE(2, 3);
   // NURBSExtension(parent, order) does not lower the order below the mesh
   // order (3 in 2D, 2 in 3D), so use orders >= 3.
   const int order = GENERATE(3, 4);
   const int hsize = (dim*(dim+1))/2;

   Mesh mesh = MakeMesh(dim, MeshKind::NURBSPoly);
   NURBS_HDivFECollection fec(order, dim);
   FiniteElementSpace fes(&mesh, new NURBSExtension(mesh.NURBSExt(), order),
                          &fec);

   real_t err = 0.0;
   const int ne = std::min(mesh.GetNE(), 4);
   for (int e = 0; e < ne; e++)
   {
      const FiniteElement *fe = fes.GetFE(e);
      const int dof = fe->GetDof();
      DenseTensor vh(dof, dim, hsize);
      DenseMatrix df;
      for (int p = 0; p < 3; p++)
      {
         const IntegrationPoint ip = TestPoint(p);
         fe->CalcVHessian(ip, vh);
         RefFD(dim, ip, [&](const IntegrationPoint &q, Vector &v)
         {
            DenseTensor t(dof, dim, dim);
            fe->CalcDVShape(q, t);
            v.SetSize(dof*dim*dim);
            std::copy(t.Data(), t.Data() + dof*dim*dim, v.GetData());
         }, dof*dim*dim, df);
         Vector a(dof*dim*dim*dim), b(dof*dim*dim*dim);
         int o = 0;
         for (int c = 0; c < dim; c++)
         {
            for (int k = 0; k < dim; k++)
            {
               for (int l = 0; l < dim; l++)
               {
                  for (int i = 0; i < dof; i++, o++)
                  {
                     a(o) = vh(i, c, Packed(k, l, dim));
                     b(o) = df(i + dof*(c + dim*k), l);
                  }
               }
            }
         }
         err = std::max(err, RelErr(a, b));
      }
   }
   std::cout << "vhess  " << dim << "D order " << order
             << std::scientific << std::setprecision(2)
             << "  CalcVHessian " << err << std::defaultfloat << std::endl;
   CAPTURE(dim, order);
   CHECK(err < fd_tol);
}

/** Max relative errors of CalcPhysVHessian vs FD of CalcPhysDVShape and, on
    affine meshes, vs the simple formula (1/det J) J_ia Jinv_bk Jinv_cl
    d2v_a/dxi_b dxi_c. */
static void CheckPhysVHessian(Mesh &mesh, const FiniteElementSpace &fes,
                              bool affine, real_t &err_fd, real_t &err_simple,
                              Vector &vals)
{
   const int dim = mesh.Dimension();
   const int hsize = (dim*(dim+1))/2;
   const int ne = std::min(mesh.GetNE(), 4);
   err_fd = err_simple = 0.0;
   std::vector<real_t> all;
   for (int e = 0; e < ne; e++)
   {
      const FiniteElement *fe = fes.GetFE(e);
      ElementTransformation *T = mesh.GetElementTransformation(e);
      const int dof = fe->GetDof();
      DenseTensor vh(dof, dim, hsize), vh_ref(dof, dim, hsize);
      DenseMatrix df;
      for (int p = 0; p < 3; p++)
      {
         const IntegrationPoint ip = TestPoint(p);
         T->SetIntPoint(&ip);
         fe->CalcPhysVHessian(*T, vh);
         for (int i = 0; i < vh.TotalSize(); i++)
         { all.push_back(vh.Data()[i]); }

         PhysFD(*T, ip, [&](ElementTransformation &Tr, Vector &v)
         {
            DenseTensor t(dof, dim, dim);
            fe->CalcPhysDVShape(Tr, t);
            v.SetSize(dof*dim*dim);
            std::copy(t.Data(), t.Data() + dof*dim*dim, v.GetData());
         }, dof*dim*dim, df);
         Vector a(dof*dim*dim*dim), b(dof*dim*dim*dim);
         int o = 0;
         for (int c = 0; c < dim; c++)
         {
            for (int k = 0; k < dim; k++)
            {
               for (int l = 0; l < dim; l++)
               {
                  for (int i = 0; i < dof; i++, o++)
                  {
                     a(o) = vh(i, c, Packed(k, l, dim));
                     b(o) = df(i + dof*(c + dim*k), l);
                  }
               }
            }
         }
         err_fd = std::max(err_fd, RelErr(a, b));

         if (affine)
         {
            T->SetIntPoint(&ip);
            fe->CalcVHessian(ip, vh_ref);
            const DenseMatrix &J = T->Jacobian();
            const DenseMatrix &Ji = T->InverseJacobian();
            const real_t s = 1.0/T->Weight();
            Vector x(vh.TotalSize()), y(vh.TotalSize());
            o = 0;
            for (int c = 0; c < dim; c++)
            {
               for (int kl = 0; kl < hsize; kl++)
               {
                  int k = 0, l = 0;
                  for (int kk = 0; kk < dim; kk++)
                  {
                     for (int ll = kk; ll < dim; ll++)
                     {
                        if (Packed(kk, ll, dim) == kl) { k = kk; l = ll; }
                     }
                  }
                  for (int i = 0; i < dof; i++, o++)
                  {
                     real_t v = 0.0;
                     for (int aa = 0; aa < dim; aa++)
                     {
                        for (int bb = 0; bb < dim; bb++)
                        {
                           for (int cc = 0; cc < dim; cc++)
                           {
                              v += s*J(c,aa)*Ji(bb,k)*Ji(cc,l)*
                                   vh_ref(i, aa, Packed(bb, cc, dim));
                           }
                        }
                     }
                     x(o) = vh(i, c, kl);
                     y(o) = v;
                  }
               }
            }
            err_simple = std::max(err_simple, RelErr(x, y));
         }
      }
   }
   vals.SetSize((int)all.size());
   for (int i = 0; i < vals.Size(); i++) { vals(i) = all[i]; }
}

TEST_CASE("Physical NURBS H(div) Hessians vs finite differences",
          "[PhysHessian][NURBS]")
{
   const int dim = GENERATE(2, 3);
   const MeshKind kind = GENERATE(MeshKind::Affine, MeshKind::NURBSPoly,
                                  MeshKind::NURBSRational);
   const int order = 3;

   const real_t scales[3] = {1.0, 1e-4, 1e4};
   Vector ref_vals;
   for (int si = 0; si < 3; si++)
   {
      const real_t s = scales[si];
      Mesh mesh = (kind == MeshKind::Affine) ?
                  Mesh(dim == 2 ? "../../data/square-nurbs.mesh"
                       : "../../data/cube-nurbs.mesh", 1, 1)
                  : MakeMesh(dim, kind, false, true);
      if (kind == MeshKind::Affine)
      {
         mesh.DegreeElevate(1);
         mesh.NURBSUniformRefinement();
         MapNodes(mesh, Affine);
      }
      if (s != 1.0) { ScaleMesh(mesh, s); }

      NURBS_HDivFECollection fec(order, dim);
      FiniteElementSpace fes(&mesh, new NURBSExtension(mesh.NURBSExt(), order),
                             &fec);

      real_t err_fd, err_simple;
      Vector vals;
      CheckPhysVHessian(mesh, fes, kind == MeshKind::Affine, err_fd,
                        err_simple, vals);
      std::cout << "vhess  " << dim << "D " << std::setw(15)
                << (kind == MeshKind::Affine ? "affine-NURBS" : KindName(kind))
                << " scale " << std::setw(6) << s
                << std::scientific << std::setprecision(2)
                << "  CalcPhysVHessian " << err_fd;
      if (kind == MeshKind::Affine)
      {
         std::cout << "  vs affine formula " << err_simple;
      }
      std::cout << std::defaultfloat << std::endl;

      CAPTURE(dim, KindName(kind), s);
      CHECK(err_fd < fd_tol);
      CHECK(err_simple < 1e-12);

      if (si == 0) { ref_vals = vals; }
      else
      {
         // Hess v ~ s^(-2) * s^(1-dim) (Piola)
         Array<int> orders(vals.Size());
         orders = 2;
         Unscale(vals, orders, s, pow(s, dim-1));
         const real_t err = RelErr(vals, ref_vals);
         CAPTURE(err);
         CHECK(err < scale_tol);
      }
   }
}
