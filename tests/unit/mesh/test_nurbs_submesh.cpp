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

// Tests of NURBSSubMesh and ParNURBSSubMesh: NURBS submeshes made of whole
// patches or whole boundary patches, and the transfer of NURBS GridFunctions.

#include "mfem.hpp"
#include "unit_tests.hpp"
#include "nurbs_interp_test_utils.hpp"

#include <memory>

using namespace mfem;
using namespace nurbs_interp_test;

namespace
{

/// A test case: a mesh and the attributes of a submesh.
struct SubMeshCase
{
   std::string mesh;
   bool bdr;
   std::vector<int> attr;
};

/// Domain and boundary submeshes of meshes with several patches, boundary
/// attributes and patch orientations.
std::vector<SubMeshCase> SubMeshCases()
{
   return
   {
      {"../../data/square-disc-nurbs.mesh", true, {1}},
      {"../../data/square-disc-nurbs.mesh", false, {1}},
      {"../../data/cube-nurbs.mesh", true, {1}},
      {"../../data/beam-hex-nurbs.mesh", true, {1}},
      {"../../data/beam-hex-nurbs.mesh", true, {2}},
      {"../../data/beam-hex-nurbs.mesh", true, {3}},
      {"../../data/beam-hex-nurbs.mesh", true, {1, 2, 3}},
      {"../../data/beam-hex-nurbs.mesh", false, {1}},
      {"../../data/beam-hex-nurbs.mesh", false, {2}},
      {"../../data/pipe-nurbs.mesh", false, {2}},
      {"../../data/pipe-nurbs.mesh", false, {1, 3}},
      {"../../miniapps/nurbs/meshes/two-squares-nurbs-rot.mesh", false, {1}},
      {"../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh", false, {1}}
   };
}

Array<int> ToArray(const std::vector<int> &v)
{
   Array<int> a((int)v.size());
   for (int i = 0; i < a.Size(); i++) { a[i] = v[i]; }
   return a;
}

/// A NURBS space of order @a order on @a mesh; elevated if needed.
std::unique_ptr<FiniteElementSpace> MakeSpace(Mesh &mesh,
                                              NURBSFECollection &fec,
                                              int order, int vdim)
{
   NURBSExtension *ext = (mesh.NURBSExt()->GetOrder() == order) ? nullptr
                         : new NURBSExtension(mesh.NURBSExt(), order);
   return std::unique_ptr<FiniteElementSpace>(
             new FiniteElementSpace(&mesh, ext, &fec, vdim));
}

/// A smooth, non-polynomial set of DOF values.
void SetValues(GridFunction &u, real_t a)
{
   for (int i = 0; i < u.Size(); i++) { u(i) = std::sin(a*i + 0.1); }
}

/** Compare @a us on the submesh with @a u on the parent: for each submesh
    element, the parent (boundary) element with the same center, sampled at
    the same points. Return the maximum difference; @a dist returns the
    maximum distance of matched points. */
real_t CompareWithParent(const GridFunction &u, const GridFunction &us,
                         bool bdr, real_t &dist)
{
   Mesh &mesh = *u.FESpace()->GetMesh();
   Mesh &sub = *us.FESpace()->GetMesh();
   const int npe = bdr ? mesh.GetNBE() : mesh.GetNE();
   std::vector<Vector> centers(npe);
   for (int e = 0; e < npe; e++) { centers[e] = ElementCenter(mesh, e, bdr); }
   real_t diff = 0.0;
   dist = 0.0;
   for (int k = 0; k < sub.GetNE(); k++)
   {
      const Vector c = ElementCenter(sub, k, false);
      int emin = -1;
      real_t dmin = infinity();
      for (int e = 0; e < npe; e++)
      {
         const real_t d = c.DistanceTo(centers[e]);
         if (d < dmin) { dmin = d; emin = e; }
      }
      real_t d;
      diff = std::max(diff, CompareSamples(SampleElement(us, k, false),
                                           SampleElement(u, emin, bdr), d));
      dist = std::max(dist, d);
   }
   return diff;
}

} // anonymous namespace

TEST_CASE("NURBS submesh", "[NURBS][NURBSSubMesh]")
{
   const auto cases = SubMeshCases();
   const int ci = GENERATE_COPY(range(0, (int)cases.size()));
   const SubMeshCase &sc = cases[ci];
   // Order 2 is the order of the mesh, order 3 is an elevated space.
   const int order = GENERATE(2, 3);
   const int vdim = GENERATE(1, 2);
   CAPTURE(sc.mesh, sc.bdr, order, vdim);

   Mesh mesh = LoadRefinedNURBSMesh(sc.mesh, 2);
   const Array<int> attr = ToArray(sc.attr);
   NURBSSubMesh sub = sc.bdr ? NURBSSubMesh::CreateFromBoundary(mesh, attr)
                      : NURBSSubMesh::CreateFromDomain(mesh, attr);

   // The submesh consists of the selected (boundary) elements.
   int nsel = 0;
   const int npe = sc.bdr ? mesh.GetNBE() : mesh.GetNE();
   for (int e = 0; e < npe; e++)
   {
      const int a = sc.bdr ? mesh.GetBdrAttribute(e) : mesh.GetAttribute(e);
      if (attr.Find(a) >= 0) { nsel++; }
   }
   REQUIRE(sub.GetNE() == nsel);
   REQUIRE(sub.Dimension() == mesh.Dimension() - (sc.bdr ? 1 : 0));
   REQUIRE(sub.SpaceDimension() == mesh.SpaceDimension());
   REQUIRE(sub.GetParent() == &mesh);
   REQUIRE(sub.NURBSExt() != nullptr);

   // Separate collections: a NURBS finite element caches the knot vectors of
   // the last patch it was loaded on, by patch number, so sharing it between
   // the parent and the submesh spaces gives wrong shape functions.
   NURBSFECollection fec(order), sfec(order);
   auto fes = MakeSpace(mesh, fec, order, vdim);
   auto sfes = MakeSpace(sub, sfec, order, vdim);
   GridFunction u(fes.get()), us(sfes.get());
   SetValues(u, 0.37);
   us = 0.0;

   // Parent to submesh: the trace (restriction) of u.
   NURBSSubMesh::Transfer(u, us);
   real_t dist;
   const real_t diff = CompareWithParent(u, us, sc.bdr, dist);
   REQUIRE(dist <= 1e-10);
   REQUIRE(diff <= 1e-12);

   // The geometry of the submesh is that of the parent.
   {
      GridFunction xs(sub.GetNodes()->FESpace());
      NURBSSubMesh::Transfer(*mesh.GetNodes(), xs);
      xs -= *sub.GetNodes();
      REQUIRE(xs.Normlinf() <= 1e-12);
   }

   // Submesh to parent: sets the DOFs on the submesh, keeps the others.
   GridFunction u2(u);
   NURBSSubMesh::Transfer(us, u2);
   u2 -= u;
   REQUIRE(u2.Normlinf() == 0.0);

   GridFunction vs(sfes.get()), vs2(sfes.get()), u3(u);
   SetValues(vs, 0.71);
   NURBSSubMesh::Transfer(vs, u3);
   NURBSSubMesh::Transfer(u3, vs2);
   vs2 -= vs;
   REQUIRE(vs2.Normlinf() == 0.0);
   // u3 differs from u only at parent DOFs of the submesh.
   Array<int> sub_to_parent;
   NURBSSubMesh::GetDofMap(*fes->GetNURBSext(), *sfes->GetNURBSext(),
                           sub.GetFrom(), sub.GetParentPatchIDMap(),
                           sub_to_parent);
   Array<bool> on_sub(fes->GetNDofs());
   on_sub = false;
   for (int g : sub_to_parent)
   {
      on_sub[fes->GetNURBSext()->GetActiveDof(g) - 1] = true;
   }
   int nchanged_off_sub = 0;
   for (int i = 0; i < u3.Size(); i++)
   {
      if (u3(i) != u(i) && !on_sub[fes->VDofToDof(i)]) { nchanged_off_sub++; }
   }
   REQUIRE(nchanged_off_sub == 0);
}

TEST_CASE("NURBS submesh linear fields", "[NURBS][NURBSSubMesh]")
{
   // The trace of a linear field, represented exactly in the isoparametric
   // space, is the same linear field on the submesh.
   const auto cases = SubMeshCases();
   const int ci = GENERATE_COPY(range(0, (int)cases.size()));
   const SubMeshCase &sc = cases[ci];
   CAPTURE(sc.mesh, sc.bdr);

   Mesh mesh = LoadRefinedNURBSMesh(sc.mesh, 2);
   NURBSSubMesh sub = sc.bdr ?
                      NURBSSubMesh::CreateFromBoundary(mesh, ToArray(sc.attr)) :
                      NURBSSubMesh::CreateFromDomain(mesh, ToArray(sc.attr));
   const int sdim = mesh.SpaceDimension();
   Vector a(sdim);
   for (int i = 0; i < sdim; i++) { a(i) = 0.3 + 0.2*i; }

   FiniteElementSpace sfes(&sub, nullptr, sub.GetNodes()->FESpace()->FEColl());
   FiniteElementSpace fes(&mesh, nullptr, mesh.GetNodes()->FESpace()->FEColl());
   // f = 1.5 + a.x, from the coefficients of the nodes (byNODES or byVDIM).
   auto linear = [&](const GridFunction &nodes, GridFunction &f)
   {
      const FiniteElementSpace &nfes = *nodes.FESpace();
      for (int i = 0; i < nfes.GetNDofs(); i++)
      {
         f(i) = 1.5;
         for (int c = 0; c < sdim; c++)
         {
            f(i) += a(c)*nodes(nfes.DofToVDof(i, c));
         }
      }
   };
   GridFunction u(&fes), us(&sfes);
   linear(*mesh.GetNodes(), u);
   NURBSSubMesh::Transfer(u, us);

   FunctionCoefficient fc([&](const Vector &x)
   {
      real_t f = 1.5;
      for (int c = 0; c < sdim; c++) { f += a(c)*x(c); }
      return f;
   });
   const real_t err = us.ComputeMaxError(fc);
   REQUIRE(err <= 1e-12);
}

#ifdef MFEM_USE_MPI

TEST_CASE("NURBS submesh parallel", "[NURBS][NURBSSubMesh][Parallel]")
{
   const auto cases = SubMeshCases();
   const int ci = GENERATE_COPY(range(0, (int)cases.size()));
   const SubMeshCase &sc = cases[ci];
   const int vdim = GENERATE(1, 2);
   CAPTURE(sc.mesh, sc.bdr, vdim);

   MPI_Comm comm = MPI_COMM_WORLD;
   int nranks;
   MPI_Comm_size(comm, &nranks);
   const Array<int> attr = ToArray(sc.attr);
   const SubMesh::From from = sc.bdr ? SubMesh::From::Boundary :
                              SubMesh::From::Domain;

   // Serial reference.
   Mesh mesh = LoadRefinedNURBSMesh(sc.mesh, 2);
   NURBSSubMesh sub = sc.bdr ? NURBSSubMesh::CreateFromBoundary(mesh, attr)
                      : NURBSSubMesh::CreateFromDomain(mesh, attr);
   NURBSFECollection fec(2), sfec(2);
   FiniteElementSpace fes(&mesh, nullptr, &fec, vdim);
   FiniteElementSpace sfes(&sub, nullptr, &sfec, vdim);
   GridFunction u(&fes), us(&sfes), vs(&sfes), v(&fes);
   SetValues(u, 0.37);
   SetValues(vs, 0.71);
   NURBSSubMesh::Transfer(u, us);
   v = u;
   NURBSSubMesh::Transfer(vs, v);
   Vector g_us, g_v;
   GetGlobalNURBSValues(us, g_us);
   GetGlobalNURBSValues(v, g_v);

   // Parallel. A serial NURBS mesh can be partitioned only once, hence the
   // copy.
   Mesh mesh_copy(mesh);
   std::unique_ptr<int[]> part(mesh_copy.GeneratePartitioning(nranks));
   ParMesh pmesh(comm, mesh_copy, part.get());
   ParGridFunction pu(&pmesh, &u, part.get());
   ParFiniteElementSpace &pfes = *pu.ParFESpace();

   ParNURBSSubMesh psub(pmesh, from, attr);
   REQUIRE(psub.GetParent() == &pmesh);
   REQUIRE(psub.GetGlobalNE() == sub.GetNE());
   REQUIRE(psub.GetSerialMesh().GetNE() == sub.GetNE());
   ParFiniteElementSpace psfes(&psub, nullptr, &sfec, vdim);
   REQUIRE(psfes.GlobalTrueVSize() == sfes.GetTrueVSize());

   // Parent to submesh.
   ParGridFunction pus(&psfes);
   pus = 0.0;
   ParNURBSSubMesh::Transfer(pu, pus);
   Vector g;
   GetGlobalNURBSValues(pus, g);
   g -= g_us;
   REQUIRE(g.Normlinf() == 0.0);

   // Submesh to parent.
   ParGridFunction pvs(&psub, &vs, psub.GetPartitioning().GetData());
   ParGridFunction pv(pu);
   ParNURBSSubMesh::Transfer(pvs, pv);
   GetGlobalNURBSValues(pv, g);
   g -= g_v;
   REQUIRE(g.Normlinf() == 0.0);

   // A serial (global) submesh of the parallel parent.
   NURBSSubMesh gsub = sc.bdr ? NURBSSubMesh::CreateFromBoundary(pmesh, attr)
                       : NURBSSubMesh::CreateFromDomain(pmesh, attr);
   REQUIRE(gsub.GetNE() == sub.GetNE());
   FiniteElementSpace gsfes(&gsub, nullptr, &sfec, vdim);
   GridFunction gus(&gsfes);
   NURBSSubMesh::Transfer(pu, gus);
   GetGlobalNURBSValues(gus, g);
   g -= g_us;
   REQUIRE(g.Normlinf() == 0.0);

   // The parent space is unchanged by the transfers.
   REQUIRE(pfes.GlobalTrueVSize() == fes.GetTrueVSize());
}

#endif // MFEM_USE_MPI
