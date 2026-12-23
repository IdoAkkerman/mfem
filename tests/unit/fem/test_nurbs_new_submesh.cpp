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

// Tests of SubMesh for a parent on the new NURBS core (milestone 7 of
// nurbs-redesign/IMPLEMENTATION.md): the submesh is a NURBS mesh of whole
// patches or boundary patches with the exact geometry, and the transfer is a
// signed DOF copy that gives the trace (DESIGN.md, "NURBS submesh"):
//   H1 -> H1, H(curl) -> H(curl) (L2 INTEGRAL on curves), H(div) -> L2
//   INTEGRAL. The cases are those of the nurbs-proj-submesh branch
//   (tests/unit/mesh/test_nurbs_submesh.cpp there).

#include "mfem.hpp"
#include "unit_tests.hpp"

#include <memory>
#include <string>
#include <vector>

using namespace mfem;

namespace
{

struct SubMeshCase
{
   std::string mesh;
   bool bdr;
   std::vector<int> attr;
};

// Domain and boundary submeshes of meshes with several patches, boundary
// attributes and patch orientations (u on one side is v on the other).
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
      {"../../data/pipe-nurbs.mesh", false, {2}},
      {"../../data/pipe-nurbs.mesh", false, {1, 3}},
      {"../../data/ball-nurbs.mesh", true, {1}},
      {"../../data/ball-nurbs.mesh", false, {1}},
      {"../../miniapps/nurbs/meshes/two-squares-nurbs-rot.mesh", false, {1}},
      {"../../miniapps/nurbs/meshes/two-squares-nurbs-rot.mesh", true, {1}},
      {"../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh", false, {1}},
      {"../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh", true, {1}}
   };
}

Array<int> ToArray(const std::vector<int> &v)
{
   Array<int> a((int)v.size());
   for (int i = 0; i < a.Size(); i++) { a[i] = v[i]; }
   return a;
}

void SetValues(GridFunction &u, real_t a)
{
   for (int i = 0; i < u.Size(); i++) { u(i) = std::sin(a*i + 0.1); }
}

// Sample points of the reference element of a submesh element.
IntegrationRule SamplePoints(Geometry::Type g)
{
   return IntRules.Get(g, 5);
}

/** The parent element and the integration point in it of the point @a ip of
    the submesh element @a k: the parent element itself (domain submesh) or
    the element adjacent to the parent boundary element (boundary submesh).
    Also returns the physical point of the parent. */
int ParentPoint(const SubMesh &sub, int k, const IntegrationPoint &ip,
                IntegrationPoint &pip, Vector &px)
{
   Mesh &mesh = const_cast<Mesh&>(*sub.GetParent());
   const int pe = sub.GetParentElementIDMap()[k];
   if (sub.GetFrom() == SubMesh::From::Domain)
   {
      pip = ip;
      ElementTransformation *T = mesh.GetElementTransformation(pe);
      T->SetIntPoint(&ip);
      T->Transform(ip, px);
      return pe;
   }
   FaceElementTransformations *ft = mesh.GetBdrFaceTransformations(pe);
   REQUIRE(ft != nullptr);
   ft->SetAllIntPoints(&ip);
   ft->Transform(ip, px);
   pip = ft->GetElement1IntPoint();
   return ft->Elem1No;
}

enum class Kind { H1, HCurl, HDiv };

/** The largest difference between the submesh field @a us and the trace of
    the parent field @a u at the sample points; @a dist returns the largest
    distance between the submesh points and the parent points. */
real_t CompareTrace(const GridFunction &u, const GridFunction &us, Kind kind,
                    real_t &dist)
{
   const SubMesh &sub = *static_cast<const SubMesh*>(us.FESpace()->GetMesh());
   const bool bdr = (sub.GetFrom() == SubMesh::From::Boundary);
   const int sdim = sub.SpaceDimension();
   real_t diff = 0.0;
   dist = 0.0;
   Vector sx, px, sv, pv, n(sdim);
   for (int k = 0; k < sub.GetNE(); k++)
   {
      ElementTransformation *T =
         const_cast<SubMesh&>(sub).GetElementTransformation(k);
      const IntegrationRule ir = SamplePoints(sub.GetElementBaseGeometry(k));
      for (int i = 0; i < ir.GetNPoints(); i++)
      {
         const IntegrationPoint &ip = ir.IntPoint(i);
         T->SetIntPoint(&ip);
         T->Transform(ip, sx);
         IntegrationPoint pip;
         const int pe = ParentPoint(sub, k, ip, pip, px);
         px -= sx;
         dist = std::max(dist, px.Normlinf());

         u.GetVectorValue(pe, pip, pv);
         if (!bdr || kind == Kind::H1)
         {
            us.GetVectorValue(k, ip, sv);
            sv -= pv;
            diff = std::max(diff, sv.Normlinf());
            continue;
         }
         const DenseMatrix &J = T->Jacobian();
         if (kind == Kind::HDiv)
         {
            // the normal flux density along the submesh element's normal
            CalcOrtho(J, n);
            n /= n.Norml2();
            const real_t s = us.GetValue(k, ip);
            diff = std::max(diff, std::abs(s - (pv*n)));
         }
         else if (sub.Dimension() == 1)
         {
            // H(curl) on a curve: the tangential component along the curve
            Vector t(sdim);
            J.GetColumn(0, t);
            t /= t.Norml2();
            const real_t s = us.GetValue(k, ip);
            diff = std::max(diff, std::abs(s - (pv*t)));
         }
         else
         {
            // H(curl) on a surface: the tangential part
            CalcOrtho(J, n);
            n /= n.Norml2();
            pv.Add(-(pv*n), n);
            us.GetVectorValue(k, ip, sv);
            sv -= pv;
            diff = std::max(diff, sv.Normlinf());
         }
      }
   }
   return diff;
}

SubMesh MakeSubMesh(const Mesh &mesh, const SubMeshCase &sc)
{
   const Array<int> attr = ToArray(sc.attr);
   return sc.bdr ? SubMesh::CreateFromBoundary(mesh, attr) :
          SubMesh::CreateFromDomain(mesh, attr);
}

/** Check the round trips: submesh -> parent keeps the parent DOFs that are
    not on the submesh, and parent -> submesh after it gives back the
    submesh field. */
void CheckRoundTrips(const GridFunction &u, FiniteElementSpace &sfes)
{
   const FiniteElementSpace &fes = *u.FESpace();
   GridFunction vs(&sfes), vs2(&sfes), u3(u);
   SetValues(vs, 0.71);
   SubMesh::Transfer(vs, u3);
   SubMesh::Transfer(u3, vs2);
   vs2 -= vs;
   REQUIRE(vs2.Normlinf() == 0.0);

   // the parent DOFs of the submesh
   const SubMesh &sub = *static_cast<const SubMesh*>(sfes.GetMesh());
   const bool bdr = (sub.GetFrom() == SubMesh::From::Boundary);
   Array<bool> on_sub(fes.GetVSize());
   on_sub = false;
   Array<int> vdofs;
   for (int k = 0; k < sub.GetNE(); k++)
   {
      const int pe = sub.GetParentElementIDMap()[k];
      if (bdr) { fes.GetBdrElementVDofs(pe, vdofs); }
      else { fes.GetElementVDofs(pe, vdofs); }
      for (int d : vdofs) { on_sub[d >= 0 ? d : -1 - d] = true; }
   }
   int nchanged_off_sub = 0;
   for (int i = 0; i < u3.Size(); i++)
   {
      if (u3(i) != u(i) && !on_sub[i]) { nchanged_off_sub++; }
   }
   REQUIRE(nchanged_off_sub == 0);
}

} // anonymous namespace

TEST_CASE("NURBSNew submesh H1", "[NURBSNew][SubMesh]")
{
   const auto cases = SubMeshCases();
   const int ci = GENERATE_COPY(range(0, (int)cases.size()));
   const SubMeshCase &sc = cases[ci];
   const int order = GENERATE(2, 3);
   const int vdim = GENERATE(1, 2);
   CAPTURE(sc.mesh, sc.bdr, order, vdim);

   Mesh mesh = Mesh::LoadFromFile(sc.mesh);
   REQUIRE(mesh.HasNURBSCore());
   mesh.UniformRefinement();
   SubMesh sub = MakeSubMesh(mesh, sc);

   int nsel = 0;
   const int npe = sc.bdr ? mesh.GetNBE() : mesh.GetNE();
   for (int e = 0; e < npe; e++)
   {
      const int a = sc.bdr ? mesh.GetBdrAttribute(e) : mesh.GetAttribute(e);
      if (sc.attr.end() != std::find(sc.attr.begin(), sc.attr.end(), a))
      { nsel++; }
   }
   REQUIRE(sub.HasNURBSCore());
   REQUIRE(sub.GetNE() == nsel);
   REQUIRE(sub.Dimension() == mesh.Dimension() - (sc.bdr ? 1 : 0));
   REQUIRE(sub.SpaceDimension() == mesh.SpaceDimension());
   REQUIRE(sub.GetParent() == &mesh);
   for (int v = 0; v < sub.GetNV(); v++)
   {
      const int pv = sub.GetParentVertexIDMap()[v];
      Vector x(sub.GetVertex(v), sub.SpaceDimension());
      Vector y(mesh.GetVertex(pv), mesh.SpaceDimension());
      x -= y;
      REQUIRE(x.Normlinf() <= 1e-12);
   }

   NURBSFECollection fec(order);
   FiniteElementSpace fes(&mesh, &fec, vdim);
   FiniteElementSpace sfes(&sub, &fec, vdim);
   GridFunction u(&fes), us(&sfes);
   SetValues(u, 0.37);
   us = 0.0;

   // Parent to submesh: the trace of u, at the same physical points.
   SubMesh::Transfer(u, us);
   real_t dist;
   const real_t diff = CompareTrace(u, us, Kind::H1, dist);
   REQUIRE(dist <= 1e-12);
   REQUIRE(diff <= 1e-12);

   // The geometry of the submesh is the trace of the parent's.
   {
      GridFunction xs(sub.GetNodes()->FESpace());
      SubMesh::Transfer(*mesh.GetNodes(), xs);
      xs -= *sub.GetNodes();
      REQUIRE(xs.Normlinf() == 0.0);
   }

   GridFunction u2(u);
   SubMesh::Transfer(us, u2);
   u2 -= u;
   REQUIRE(u2.Normlinf() == 0.0);
   CheckRoundTrips(u, sfes);
}

TEST_CASE("NURBSNew submesh de Rham traces", "[NURBSNew][SubMesh]")
{
   const auto cases = SubMeshCases();
   const int ci = GENERATE_COPY(range(0, (int)cases.size()));
   const SubMeshCase &sc = cases[ci];
   const int p = GENERATE(1, 2);
   const bool curl = GENERATE(false, true);
   CAPTURE(sc.mesh, sc.bdr, p, curl);

   Mesh mesh = Mesh::LoadFromFile(sc.mesh);
   mesh.UniformRefinement();
   SubMesh sub = MakeSubMesh(mesh, sc);
   const int sdim = sub.Dimension();

   std::unique_ptr<FiniteElementCollection> fec, sfec;
   if (curl) { fec.reset(new NURBS_HCurlFECollection(p)); }
   else { fec.reset(new NURBS_HDivFECollection(p)); }
   if (!sc.bdr)
   {
      // a domain submesh: the same space on the selected patches
      if (curl) { sfec.reset(new NURBS_HCurlFECollection(p)); }
      else { sfec.reset(new NURBS_HDivFECollection(p)); }
   }
   else if (curl && sdim > 1) { sfec.reset(new NURBS_HCurlFECollection(p)); }
   else
   {
      // H(div) -> L2 INTEGRAL; H(curl) on a curve -> L2 INTEGRAL
      sfec.reset(new NURBS_L2FECollection(p, FiniteElement::INTEGRAL));
   }
   FiniteElementSpace fes(&mesh, fec.get());
   FiniteElementSpace sfes(&sub, sfec.get());
   REQUIRE(fes.GetNURBSCore() != nullptr);
   REQUIRE(sfes.GetNURBSCore() != nullptr);

   GridFunction u(&fes), us(&sfes);
   SetValues(u, 0.37);
   us = 0.0;
   SubMesh::Transfer(u, us);
   real_t dist;
   const real_t diff = CompareTrace(u, us, curl ? Kind::HCurl : Kind::HDiv,
                                    dist);
   REQUIRE(dist <= 1e-12);
   REQUIRE(diff <= 1e-11);

   // the copy as a matrix (for B = M S of Lagrange multipliers)
   {
      SparseMatrix S;
      TransferMap(u, us).GetCopyMatrix(S);
      REQUIRE(S.Height() == sfes.GetVSize());
      REQUIRE(S.Width() == fes.GetVSize());
      Vector us2(us.Size());
      S.Mult(u, us2);
      us2 -= us;
      REQUIRE(us2.Normlinf() == 0.0);
   }

   GridFunction u2(u);
   SubMesh::Transfer(us, u2);
   u2 -= u;
   REQUIRE(u2.Normlinf() == 0.0);
   CheckRoundTrips(u, sfes);
}

TEST_CASE("NURBSNew submesh linear fields", "[NURBSNew][SubMesh]")
{
   // The trace of a linear field, exact in the isoparametric space, is the
   // same linear field on the submesh; also on a refined, non-uniform mesh.
   const auto cases = SubMeshCases();
   const int ci = GENERATE_COPY(range(0, (int)cases.size()));
   const SubMeshCase &sc = cases[ci];
   CAPTURE(sc.mesh, sc.bdr);

   Mesh mesh = Mesh::LoadFromFile(sc.mesh);
   mesh.UniformRefinement();
   SubMesh sub = MakeSubMesh(mesh, sc);
   const int sdim = mesh.SpaceDimension();
   Vector a(sdim);
   for (int i = 0; i < sdim; i++) { a(i) = 0.3 + 0.2*i; }

   // the isoparametric (variable order) space: homogeneous DOFs w*f
   NURBSFECollection fec;
   FiniteElementSpace fes(&mesh, &fec);
   FiniteElementSpace sfes(&sub, &fec);
   const GridFunction &w = *mesh.GetNURBSWeights();
   const GridFunction &nodes = *mesh.GetNodes();
   const FiniteElementSpace &nfes = *nodes.FESpace();
   REQUIRE(fes.GetNDofs() == nfes.GetNDofs());
   GridFunction u(&fes), us(&sfes);
   for (int i = 0; i < fes.GetNDofs(); i++)
   {
      u(i) = 1.5*w(i);
      for (int c = 0; c < sdim; c++)
      {
         u(i) += a(c)*nodes(nfes.DofToVDof(i, c));
      }
   }
   SubMesh::Transfer(u, us);
   FunctionCoefficient fc([&](const Vector &x)
   {
      real_t f = 1.5;
      for (int c = 0; c < sdim; c++) { f += a(c)*x(c); }
      return f;
   });
   REQUIRE(us.ComputeMaxError(fc) <= 1e-12);
}

TEST_CASE("NURBSNew submesh of a submesh", "[NURBSNew][SubMesh]")
{
   // The boundary of a domain submesh has the exact geometry; transfer
   // between two submeshes of the same parent.
   Mesh mesh = Mesh::LoadFromFile("../../data/beam-hex-nurbs.mesh");
   mesh.UniformRefinement();
   Array<int> dattr({1});
   SubMesh dom = SubMesh::CreateFromDomain(mesh, dattr);
   REQUIRE(dom.HasNURBSCore());
   Array<int> battr({1});
   SubMesh bdr = SubMesh::CreateFromBoundary(dom, battr);
   REQUIRE(bdr.HasNURBSCore());
   SubMesh bdr2 = SubMesh::CreateFromBoundary(mesh, battr);
   REQUIRE(bdr.GetNE() == bdr2.GetNE());
   real_t dist;
   REQUIRE(CompareTrace(*dom.GetNodes(), *bdr.GetNodes(), Kind::H1, dist)
           <= 1e-12);
   REQUIRE(dist <= 1e-12);

   NURBSFECollection fec(2);
   FiniteElementSpace fes(&mesh, &fec), dfes(&dom, &fec), b2fes(&bdr2, &fec);
   GridFunction u(&fes), ud(&dfes), ub2(&b2fes), ub3(&b2fes);
   SetValues(u, 0.37);
   SubMesh::Transfer(u, ud);
   SubMesh::Transfer(u, ub2);
   REQUIRE(CompareTrace(u, ud, Kind::H1, dist) <= 1e-12);
   REQUIRE(CompareTrace(u, ub2, Kind::H1, dist) <= 1e-12);
   // submesh to submesh, through the parent
   ub3 = 0.0;
   SubMesh::Transfer(ud, ub3);
   ub3 -= ub2;
   REQUIRE(ub3.Normlinf() == 0.0);
}

#ifdef MFEM_USE_MPI

TEST_CASE("NURBSNew submesh parallel", "[NURBSNew][SubMesh][Parallel]")
{
   // ParSubMesh keeps the distribution of the parent and gives the same
   // discrete fields as the serial SubMesh: compared through the global
   // (serial) DOF numbers, for the partitioning of the library (whole
   // patches or boxes) and for a scattered element partitioning, where a
   // rank can hold submesh DOFs without a submesh element.
   int nranks, rank;
   MPI_Comm_size(MPI_COMM_WORLD, &nranks);
   MPI_Comm_rank(MPI_COMM_WORLD, &rank);
   const auto cases = SubMeshCases();
   const int ci = GENERATE_COPY(range(0, (int)cases.size()));
   const SubMeshCase &sc = cases[ci];
   const bool scattered = GENERATE(false, true);
   const int kind = GENERATE(0, 1, 2); // H1 (vdim 2), H(curl), H(div)
   CAPTURE(sc.mesh, sc.bdr, scattered, kind, nranks);

   Mesh smesh = Mesh::LoadFromFile(sc.mesh);
   smesh.UniformRefinement();
   std::unique_ptr<int[]> part;
   if (scattered)
   {
      part.reset(new int[smesh.GetNE()]);
      for (int e = 0; e < smesh.GetNE(); e++) { part[e] = (7*e) % nranks; }
   }
   else { part.reset(smesh.GenerateNURBSCorePartitioning(nranks)); }
   ParMesh pmesh(MPI_COMM_WORLD, smesh, part.get());
   REQUIRE(pmesh.HasNURBSCore());

   SubMesh sub = MakeSubMesh(smesh, sc);
   const Array<int> attr = ToArray(sc.attr);
   ParSubMesh psub = sc.bdr ? ParSubMesh::CreateFromBoundary(pmesh, attr) :
                     ParSubMesh::CreateFromDomain(pmesh, attr);
   REQUIRE(psub.HasNURBSCore());
   REQUIRE(psub.GetGlobalNE() == sub.GetNE());
   const int sdim = sub.Dimension();

   std::unique_ptr<FiniteElementCollection> fec, sfec;
   int vdim = 1;
   if (kind == 0)
   {
      fec.reset(new NURBSFECollection(2));
      sfec.reset(new NURBSFECollection(2));
      vdim = 2;
   }
   else if (kind == 1)
   {
      fec.reset(new NURBS_HCurlFECollection(1));
      if (!sc.bdr || sdim > 1) { sfec.reset(new NURBS_HCurlFECollection(1)); }
      else { sfec.reset(new NURBS_L2FECollection(1, FiniteElement::INTEGRAL)); }
   }
   else
   {
      fec.reset(new NURBS_HDivFECollection(1));
      if (!sc.bdr) { sfec.reset(new NURBS_HDivFECollection(1)); }
      else { sfec.reset(new NURBS_L2FECollection(1, FiniteElement::INTEGRAL)); }
   }
   FiniteElementSpace fes(&smesh, fec.get(), vdim);
   FiniteElementSpace sfes(&sub, sfec.get(), vdim);
   ParFiniteElementSpace pfes(&pmesh, fec.get(), vdim);
   ParFiniteElementSpace psfes(&psub, sfec.get(), vdim);
   REQUIRE(pfes.GlobalTrueVSize() == fes.GetTrueVSize());
   REQUIRE(psfes.GlobalTrueVSize() == sfes.GetTrueVSize());

   // the local values of a serial field
   auto restrict = [](const GridFunction &u, ParGridFunction &pu)
   {
      const FiniteElementSpace &f = *u.FESpace();
      const ParFiniteElementSpace &pf = *pu.ParFESpace();
      const Array<int> &l2g = pf.GetNURBSCoreGlobalDofs();
      REQUIRE(l2g.Size() == pf.GetNDofs());
      for (int l = 0; l < pf.GetNDofs(); l++)
      {
         for (int c = 0; c < pf.GetVDim(); c++)
         {
            pu(pf.DofToVDof(l, c)) = u(f.DofToVDof(l2g[l], c));
         }
      }
   };
   auto max_diff = [&](const GridFunction &u, const ParGridFunction &pu)
   {
      ParGridFunction r(const_cast<ParFiniteElementSpace*>(pu.ParFESpace()));
      restrict(u, r);
      r -= pu;
      real_t d = r.Normlinf(), gd;
      MPI_Allreduce(&d, &gd, 1, MPITypeMap<real_t>::mpi_type, MPI_MAX,
                    MPI_COMM_WORLD);
      return gd;
   };

   // the geometry
   REQUIRE(max_diff(*sub.GetNodes(),
                    *static_cast<ParGridFunction*>(psub.GetNodes())) == 0.0);

   // parent -> submesh
   GridFunction u(&fes), us(&sfes);
   ParGridFunction pu(&pfes), pus(&psfes);
   SetValues(u, 0.37);
   restrict(u, pu);
   SubMesh::Transfer(u, us);
   ParSubMesh::Transfer(pu, pus);
   REQUIRE(max_diff(us, pus) == 0.0);

   // submesh -> parent: the parent DOFs of the submesh are set on every
   // rank that holds them, the others are kept
   GridFunction vs(&sfes), u3(u);
   ParGridFunction pvs(&psfes), pu3(&pfes);
   SetValues(vs, 0.71);
   restrict(vs, pvs);
   pu3 = pu;
   SubMesh::Transfer(vs, u3);
   ParSubMesh::Transfer(pvs, pu3);
   // ParTransferMap averages a shared DOF over the ranks of its group (sum,
   // then divide by the group size): exact up to rounding
   REQUIRE(max_diff(u3, pu3) <= 1e-15);
}

#endif // MFEM_USE_MPI
