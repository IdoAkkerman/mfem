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

// Helpers shared by the NURBS interpolation, transfer and submesh tests.

#ifndef MFEM_TEST_NURBS_INTERP_UTILS
#define MFEM_TEST_NURBS_INTERP_UTILS

#include "mfem.hpp"
#include "catch.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace nurbs_interp_test
{

/// NURBS meshes used by the tests: single and multiple patches, 1D, 2D and 3D,
/// with and without weights, with flipped patch orientations.
inline Catch::Generators::GeneratorWrapper<std::string> nurbs_test_meshes()
{
   return Catch::Generators::values<std::string>(
   {
      "../../data/segment-nurbs.mesh",
      "../../data/square-nurbs.mesh",
      "../../data/square-disc-nurbs.mesh",
      "../../miniapps/nurbs/meshes/two-squares-nurbs-rot.mesh",
      "../../data/cube-nurbs.mesh",
      "../../data/beam-hex-nurbs.mesh",
      "../../data/pipe-nurbs.mesh",
      "../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh"
   });
}

/// Load a NURBS mesh, refine it a little and, if @a order > 0, elevate it to
/// @a order.
inline mfem::Mesh LoadRefinedNURBSMesh(const std::string &fname, int order)
{
   mfem::Mesh mesh(fname.c_str(), 1, 1);
   const int dim = mesh.Dimension();
   mesh.NURBSUniformRefinement(dim == 3 ? 1 : (dim == 2 ? 2 : 4));
   if (order > 0) { mesh.DegreeElevate(order, order); }
   return mesh;
}

/** Map the reference point @a ip of element @a e of the NURBS space with
    extension @a ext to its patch @a p and the parameter point @a u. */
inline void ElementToPatchParameter(const mfem::NURBSExtension &ext, int e,
                                    const mfem::IntegrationPoint &ip, int &p,
                                    mfem::real_t u[3])
{
   p = ext.GetElementPatch(e);
   // In 1D, the element IJK table has two columns.
   mfem::Array<int> ijk(std::max(2, ext.Dimension()));
   ext.GetElementIJK(e, ijk);
   mfem::Array<const mfem::KnotVector*> kv;
   ext.GetPatchKnotVectors(p, kv);
   const mfem::real_t x[3] = {ip.x, ip.y, ip.z};
   for (int d = 0; d < ext.Dimension(); d++)
   {
      u[d] = kv[d]->GetKnotLocation(x[d], ijk[d] + kv[d]->GetOrder());
   }
}

/// Rate of convergence from errors @a e0, @a e1 at mesh sizes h, h/2.
inline mfem::real_t Rate(mfem::real_t e0, mfem::real_t e1)
{
   return std::log2(e0/e1);
}

/// A point x with field values, used to compare fields on different meshes.
struct SamplePoint
{
   mfem::Vector x, val;
};

/// The tensor points {0.2, 0.5, 0.8}^dim: invariant under all symmetries of
/// the reference segment, square and cube, i.e. under changes of orientation.
inline mfem::IntegrationRule OrbitPoints(int dim)
{
   const mfem::real_t t[3] = {0.2, 0.5, 0.8};
   const int n = (dim == 1) ? 3 : (dim == 2 ? 9 : 27);
   mfem::IntegrationRule ir(n);
   for (int k = 0; k < n; k++)
   {
      mfem::IntegrationPoint &ip = ir.IntPoint(k);
      ip.Init(0);
      ip.x = t[k % 3];
      if (dim > 1) { ip.y = t[(k / 3) % 3]; }
      if (dim > 2) { ip.z = t[k / 9]; }
   }
   return ir;
}

/** Sample the GridFunction @a u at the points OrbitPoints() of element @a e
    or, if @a bdr, of boundary element @a e, of the mesh of @a u. For a
    boundary element, the values are those of the trace of @a u, computed with
    the boundary finite element of the space. */
inline std::vector<SamplePoint> SampleElement(const mfem::GridFunction &u,
                                              int e, bool bdr)
{
   using namespace mfem;
   const FiniteElementSpace &fes = *u.FESpace();
   Mesh &mesh = *fes.GetMesh();
   const int vdim = fes.GetVDim();
   const int edim = bdr ? mesh.Dimension() - 1 : mesh.Dimension();
   const IntegrationRule ir = OrbitPoints(edim);
   std::vector<SamplePoint> pts(ir.GetNPoints());
   Array<int> vdofs;
   Vector shape, ue;
   const FiniteElement *fe = nullptr;
   if (bdr)
   {
      fe = fes.GetBE(e);
      fes.GetBdrElementVDofs(e, vdofs);
      u.GetSubVector(vdofs, ue);
      shape.SetSize(fe->GetDof());
   }
   for (int k = 0; k < ir.GetNPoints(); k++)
   {
      const IntegrationPoint &ip = ir.IntPoint(k);
      ElementTransformation *T = bdr ? mesh.GetBdrElementTransformation(e)
                                 : mesh.GetElementTransformation(e);
      T->SetIntPoint(&ip);
      T->Transform(ip, pts[k].x);
      pts[k].val.SetSize(vdim);
      if (bdr)
      {
         fe = fes.GetBE(e);
         fe->CalcShape(ip, shape);
         const int nd = fe->GetDof();
         for (int c = 0; c < vdim; c++)
         {
            real_t s = 0.0;
            for (int i = 0; i < nd; i++) { s += shape(i)*ue(i + c*nd); }
            pts[k].val(c) = s;
         }
      }
      else
      {
         u.GetVectorValue(*T, ip, pts[k].val);
      }
   }
   return pts;
}

/** Return the maximum difference between the values of @a a and @a b at the
    same points, matching the points by position; @a dist returns the maximum
    distance of the matched points. */
inline mfem::real_t CompareSamples(const std::vector<SamplePoint> &a,
                                   const std::vector<SamplePoint> &b,
                                   mfem::real_t &dist)
{
   mfem::real_t diff = 0.0;
   dist = 0.0;
   for (const SamplePoint &pa : a)
   {
      mfem::real_t dmin = mfem::infinity();
      const SamplePoint *pb_min = nullptr;
      for (const SamplePoint &pb : b)
      {
         const mfem::real_t d = pa.x.DistanceTo(pb.x);
         if (d < dmin) { dmin = d; pb_min = &pb; }
      }
      dist = std::max(dist, dmin);
      for (int c = 0; c < pa.val.Size(); c++)
      {
         diff = std::max(diff, std::abs(pa.val(c) - pb_min->val(c)));
      }
   }
   return diff;
}

/// Return the physical center of element @a e (boundary element if @a bdr).
inline mfem::Vector ElementCenter(mfem::Mesh &mesh, int e, bool bdr)
{
   using namespace mfem;
   ElementTransformation *T = bdr ? mesh.GetBdrElementTransformation(e)
                              : mesh.GetElementTransformation(e);
   const Geometry::Type geom = T->GetGeometryType();
   const IntegrationPoint &c = Geometries.GetCenter(geom);
   Vector x;
   T->Transform(c, x);
   return x;
}

} // namespace nurbs_interp_test

#endif
