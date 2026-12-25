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

// The ParMesh side of the new NURBS core: whole patches or boxes of knot
// spans per rank (any element partitioning works). The core (patch topology,
// breakpoints, geometry spec) is global and replicated on every rank, like
// the old ParNURBSExtension; the local elements map to the elements of the
// core. See nurbs-redesign/IMPLEMENTATION.md.

#include "../config/config.hpp"

#ifdef MFEM_USE_MPI

#include "mesh_headers.hpp"
#include "../fem/fem.hpp"
#include "nurbs/interface.hpp"

namespace mfem
{

int ParMesh::NURBSCoreBdrOwner(const Mesh &gmesh, int be)
{
   // The rule of BuildLocalBoundary()
   int el1, el2;
   if (gmesh.Dimension() == 3)
   {
      int face, o;
      gmesh.GetBdrElementFace(be, &face, &o);
      gmesh.GetFaceElements(face, &el1, &el2);
      return (o % 2 == 0 || el2 < 0) ? el1 : el2;
   }
   if (gmesh.Dimension() == 2)
   {
      // the first element of the edge in the edge -> element table
      gmesh.GetFaceElements(gmesh.GetBdrElementFaceIndex(be), &el1, &el2);
      return (el2 < 0) ? el1 : std::min(el1, el2);
   }
   gmesh.GetFaceElements(gmesh.GetBdrElement(be)->GetVertices()[0], &el1,
                         &el2);
   return el1;
}

void ParMesh::SetNURBSCoreMaps(const Mesh &gmesh, const int *part)
{
   const nurbs::MeshExtension &mext = *nurbs_core;
   MFEM_VERIFY(gmesh.GetNE() == mext.GetNE() && gmesh.GetNBE() == mext.GetNBE(),
               "internal error: topology and core differ");
   nurbs_elem_rank.SetSize(gmesh.GetNE());
   nurbs_el_map.SetSize(0);
   for (int e = 0; e < gmesh.GetNE(); e++)
   {
      nurbs_elem_rank[e] = part[e];
      if (part[e] == MyRank) { nurbs_el_map.Append(e); }
   }
   nurbs_bel_map.SetSize(0);
   for (int be = 0; be < gmesh.GetNBE(); be++)
   {
      if (part[NURBSCoreBdrOwner(gmesh, be)] == MyRank)
      {
         nurbs_bel_map.Append(be);
      }
   }
   MFEM_VERIFY(nurbs_el_map.Size() == NumOfElements &&
               nurbs_bel_map.Size() == NumOfBdrElements,
               "internal error: NURBS core maps and local mesh differ");
}

void ParMesh::SetupNURBSCore(const Mesh &mesh, const int *part)
{
   MFEM_VERIFY(mesh.HasNURBSCore() && mesh.GetNodes(), "internal error");
   nurbs_core = new nurbs::MeshExtension(*mesh.GetNURBSCore());
   nurbs_geom = new nurbs::SpaceSpec(mesh.GetNURBSGeometrySpec());
   SetNURBSCoreMaps(mesh, part);

   // weights (serial space, restricted view) and Nodes (parallel space); the
   // same spec as on the serial mesh, so the same global DOF numbering
   const FiniteElementSpace &gnfes = *mesh.GetNodes()->FESpace();
   const int q = nurbs_geom->MaxDegree();
   auto *wfec = new NURBSFECollection(q);
   auto *wsext = new nurbs::SpaceExtension(*nurbs_core, *nurbs_geom, false);
   nurbs_weights = new GridFunction(new FiniteElementSpace(this, wsext, wfec));
   nurbs_weights->MakeOwner(wfec);

   auto *nfec = new NURBSFECollection(q);
   auto *nsext = new nurbs::SpaceExtension(*nurbs_core, *nurbs_geom, true);
   auto *pfes = new ParFiniteElementSpace(this, nsext, nfec, gnfes.GetVDim(),
                                          gnfes.GetOrdering());
   Nodes = new ParGridFunction(pfes);
   Nodes->MakeOwner(nfec);
   own_nodes = 1;

   const GridFunction &gnodes = *mesh.GetNodes();
   const GridFunction &gw = *mesh.GetNURBSWeights();
   gnodes.HostRead();
   gw.HostRead();
   const Array<int> &l2g = pfes->GetNURBSCoreGlobalDofs();
   MFEM_VERIFY(l2g.Size() == pfes->GetNDofs() &&
               gnfes.GetNDofs() == nsext->GetNDofs(), "internal error");
   for (int l = 0; l < l2g.Size(); l++)
   {
      for (int c = 0; c < pfes->GetVDim(); c++)
      {
         (*Nodes)(pfes->DofToVDof(l, c)) = gnodes(gnfes.DofToVDof(l2g[l], c));
      }
      (*nurbs_weights)(l) = gw(l2g[l]);
   }
   SetNURBSCoreVertices();
}

void ParMesh::TakeNURBSCoreTopology(ParMesh &pm)
{
   // Take the local topology and the parallel data of pm; keep the names of
   // the attribute sets.
   DeleteFaceNbrData();
   ResetNURBSInterfaceCells();
   Mesh::Swap(pm, false);
   mfem::Swap(attribute_sets.attr_sets, pm.attribute_sets.attr_sets);
   mfem::Swap(bdr_attribute_sets.attr_sets, pm.bdr_attribute_sets.attr_sets);
   glob_elem_offset = -1;
   glob_offset_sequence = -1;
   gtopo.Swap(pm.gtopo);
   group_svert.Swap(pm.group_svert);
   group_sedge.Swap(pm.group_sedge);
   group_stria.Swap(pm.group_stria);
   group_squad.Swap(pm.group_squad);
   mfem::Swap(shared_edges, pm.shared_edges);
   mfem::Swap(shared_trias, pm.shared_trias);
   mfem::Swap(shared_quads, pm.shared_quads);
   mfem::Swap(svert_lvert, pm.svert_lvert);
   mfem::Swap(sedge_ledge, pm.sedge_ledge);
   mfem::Swap(sface_lface, pm.sface_lface);
   ResetLazyData();
}

void ParMesh::NURBSCoreUniformRefinement(int rf)
{
   MFEM_VERIFY(NURBSCoreNodes(), "the Nodes are not in a new-core NURBS space");

   auto *fine = new nurbs::MeshExtension(*nurbs_core);
   fine->UniformRefinement(rf);
   const nurbs::SpaceSpec fine_geom =
      Nodes->FESpace()->GetNURBSCore()->RefinedSpec(*fine);

   // The refined global topology; a fine element keeps the rank of the
   // coarse element (knot span) that contains it. A ParMesh built from it
   // gives the local topology and the shared entities.
   Mesh gtopo_mesh;
   MakeNURBSCoreTopology(*fine, spaceDim, gtopo_mesh);
   Array<int> part(gtopo_mesh.GetNE());
   {
      const nurbs::MeshExtension &coarse = *nurbs_core;
      const int dim = coarse.Dimension();
      // per patch and direction: fine span -> coarse span
      std::vector<std::vector<Array<int>>> span_map(coarse.NumPatches());
      for (int p = 0; p < coarse.NumPatches(); p++)
      {
         span_map[p].resize(dim);
         for (int d = 0; d < dim; d++)
         {
            Vector cb, fb;
            coarse.GetPatchBreakpoints(p, d, cb);
            fine->GetPatchBreakpoints(p, d, fb);
            Array<int> &m = span_map[p][d];
            m.SetSize(fb.Size() - 1);
            int s = 0;
            for (int i = 0; i < m.Size(); i++)
            {
               const real_t mid = 0.5*(fb(i) + fb(i + 1));
               while (s + 2 < cb.Size() && mid > cb(s + 1)) { s++; }
               m[i] = s;
            }
         }
      }
      for (int e = 0; e < part.Size(); e++)
      {
         int ijk[3] = {0, 0, 0};
         const int p = fine->GetElementPatch(e, ijk);
         int ce = 0;
         for (int d = dim - 1; d >= 0; d--)
         {
            ce = ce*coarse.PatchSpans(p, d) + span_map[p][d][ijk[d]];
         }
         part[e] = nurbs_elem_rank[coarse.PatchElementOffset(p) + ce];
      }
   }
   {
      ParMesh pm(MyComm, gtopo_mesh, part.GetData());
      TakeNURBSCoreTopology(pm);
   }

   delete nurbs_core_prev;
   nurbs_core_prev = nurbs_core;
   nurbs_core = fine;
   *nurbs_geom = fine_geom;
   SetNURBSCoreMaps(gtopo_mesh, part.GetData());

   // The spaces transfer their data from the previous mesh extension (an
   // exact knot insertion; on a box it needs only local source DOFs).
   last_operation = Mesh::NONE;
   sequence++;

   Nodes->FESpace()->Update();
   Nodes->Update();
   nurbs_weights->FESpace()->Update();
   nurbs_weights->Update();
   NodesUpdated();
   SetNURBSCoreVertices();
}

void ParMesh::NURBSUniformRefinement(int rf, real_t tol)
{
   if (HasNURBSCore()) { NURBSCoreUniformRefinement(rf); return; }
   if (MyRank == 0)
   {
      mfem::out << "\nParMesh::NURBSUniformRefinement : Not supported yet!\n";
   }
}

// ---------------------------------------------------------------------------
// Shared interface cells (nurbs-dg). DG coupling across detached NURBS
// interfaces is a stopgap, not the desired conforming coupling: see
// nurbs-dg/IMPLEMENTATION.md, section 5. The cell list is global (from the
// replicated core); a cell with its two elements on different ranks needs
// the geometry of the remote element, sent by its owner. Every rank can
// compute what every rank sends (the cross-rank elements, sorted, grouped by
// owner), so one MPI_Allgatherv suffices.

void ParMesh::ExchangeNURBSInterfaceData()
{
   nurbs_icell_shared.SetSize(0);
   nurbs_xelems.SetSize(0);
   nurbs_remote_elems.SetSize(0);
   nurbs_remote_pm.clear();
   nurbs_remote_w.clear();
   nurbs_remote_attr.SetSize(0);
   nurbs_icell_seq = sequence;
   const nurbs::InterfaceCells *ic = GetNURBSInterfaceCells();
   if (!ic) { return; } // the same on all ranks (global core)
   MFEM_VERIFY(NURBSCoreNodes(), "the Nodes are not in a new-core space");

   const Array<int> &rank = nurbs_elem_rank;
   for (int i = 0; i < ic->Size(); i++)
   {
      const nurbs::InterfaceCell &c = ic->Cell(i);
      const int r0 = rank[c.elem[0]], r1 = rank[c.elem[1]];
      if (r0 == r1) { continue; }
      nurbs_xelems.Append(c.elem[0]);
      nurbs_xelems.Append(c.elem[1]);
      if (r0 == MyRank || r1 == MyRank)
      {
         nurbs_icell_shared.Append(i);
         nurbs_remote_elems.Append(c.elem[r0 == MyRank ? 1 : 0]);
      }
   }
   nurbs_xelems.Sort();
   nurbs_xelems.Unique();
   nurbs_remote_elems.Sort();
   nurbs_remote_elems.Unique();

   // per element: the attribute, the Cartesian control points and the
   // weights (sdim + 1 values per geometry DOF)
   const nurbs::SpaceExtension &gsext = *Nodes->FESpace()->GetNURBSCore();
   auto esize = [&](int e)
   { return 1 + (spaceDim + 1)*gsext.GetElement(e)->GetDof(); };
   Array<int> counts(NRanks), displs(NRanks);
   counts = 0;
   for (int e : nurbs_xelems) { counts[rank[e]] += esize(e); }
   displs[0] = 0;
   for (int r = 1; r < NRanks; r++) { displs[r] = displs[r-1] + counts[r-1]; }
   Vector send(counts[MyRank]), recv(displs[NRanks-1] + counts[NRanks-1]);
   {
      IsoparametricTransformation T;
      int o = 0;
      for (int e : nurbs_xelems)
      {
         if (rank[e] != MyRank) { continue; }
         GetElementTransformation(nurbs_el_g2l[e], &T);
         const DenseMatrix &pm = T.GetPointMat();
         const Vector &w = T.GetWeights();
         send(o++) = T.Attribute;
         for (int j = 0; j < pm.Width(); j++)
         {
            for (int k = 0; k < spaceDim; k++) { send(o++) = pm(k, j); }
            send(o++) = w.Size() ? w(j) : 1.0;
         }
      }
      MFEM_ASSERT(o == send.Size(), "internal error");
   }
   send.HostRead();
   recv.HostWrite();
   MPI_Allgatherv(send.GetData(), send.Size(), MPITypeMap<real_t>::mpi_type,
                  recv.GetData(), counts.GetData(), displs.GetData(),
                  MPITypeMap<real_t>::mpi_type, MyComm);

   const int nr = nurbs_remote_elems.Size();
   nurbs_remote_pm.resize(nr);
   nurbs_remote_w.resize(nr);
   nurbs_remote_attr.SetSize(nr);
   Array<int> off(displs);
   for (int e : nurbs_xelems)
   {
      int &o = off[rank[e]];
      const int k = nurbs_remote_elems.FindSorted(e);
      if (k >= 0)
      {
         const int nd = gsext.GetElement(e)->GetDof();
         nurbs_remote_attr[k] = (int) recv(o);
         nurbs_remote_pm[k].SetSize(spaceDim, nd);
         nurbs_remote_w[k].SetSize(nd);
         for (int j = 0; j < nd; j++)
         {
            for (int c = 0; c < spaceDim; c++)
            {
               nurbs_remote_pm[k](c, j) = recv(o + 1 + (spaceDim + 1)*j + c);
            }
            nurbs_remote_w[k](j) = recv(o + 1 + (spaceDim + 1)*j + spaceDim);
         }
      }
      o += esize(e);
   }
}

int ParMesh::GetNSharedNURBSInterfaceFaces() const
{
   MFEM_VERIFY(NURBSInterfaceDataCurrent() || !GetNURBSInterfaceCells(),
               "call ExchangeNURBSInterfaceData() first");
   return nurbs_icell_shared.Size();
}

int ParMesh::GetSharedNURBSInterfaceFaceLocalSide(int i) const
{
   MFEM_VERIFY(NURBSInterfaceDataCurrent(),
               "call ExchangeNURBSInterfaceData() first");
   const nurbs::InterfaceCell &c =
      GetNURBSInterfaceCells()->Cell(nurbs_icell_shared[i]);
   return (nurbs_elem_rank[c.elem[0]] == MyRank) ? 0 : 1;
}

FaceElementTransformations *
ParMesh::GetSharedNURBSInterfaceFaceTransformations(int i)
{
   GetSharedNURBSInterfaceFaceTransformations(i, FaceElemTr, Transformation,
                                              Transformation2);
   return &FaceElemTr;
}

void ParMesh::GetSharedNURBSInterfaceFaceTransformations(
   int i, FaceElementTransformations &FElTr,
   IsoparametricTransformation &ElTr1,
   IsoparametricTransformation &ElTr2) const
{
   MFEM_VERIFY(NURBSInterfaceDataCurrent(),
               "call ExchangeNURBSInterfaceData() first");
   MFEM_VERIFY(0 <= i && i < nurbs_icell_shared.Size(),
               "invalid shared interface cell " << i);
   const int cell = nurbs_icell_shared[i];
   const nurbs::InterfaceCell &c = GetNURBSInterfaceCells()->Cell(cell);
   const nurbs::SpaceExtension &gsext = *Nodes->FESpace()->GetNURBSCore();
   IsoparametricTransformation *T[2] = {&ElTr1, &ElTr2};
   int en[2];
   for (int s = 0; s < 2; s++)
   {
      const int e = c.elem[s];
      if (nurbs_elem_rank[e] == MyRank)
      {
         en[s] = nurbs_el_g2l[e];
         GetElementTransformation(en[s], T[s]);
         continue;
      }
      const int k = nurbs_remote_elems.FindSorted(e);
      MFEM_ASSERT(k >= 0, "internal error");
      en[s] = NumOfElements + k;
      T[s]->Attribute = nurbs_remote_attr[k];
      T[s]->ElementNo = en[s];
      T[s]->ElementType = ElementTransformation::ELEMENT;
      T[s]->mesh = this;
      T[s]->Reset();
      T[s]->SetFE(gsext.GetElement(e));
      T[s]->SetPointMat(nurbs_remote_pm[k]);
      T[s]->SetWeights(nurbs_remote_w[k]);
   }
   SetNURBSInterfaceCellTransformations(cell, en[0], en[1], ElTr1, ElTr2,
                                        FElTr);
}

real_t ParMesh::GlobalNURBSInterfaceGap(int order)
{
   if (!NURBSInterfaceDataCurrent()) { ExchangeNURBSInterfaceData(); }
   real_t gap = NURBSInterfaceGap(order);
   FaceElementTransformations FT;
   IsoparametricTransformation T1, T2;
   for (int i = 0; i < nurbs_icell_shared.Size(); i++)
   {
      GetSharedNURBSInterfaceFaceTransformations(i, FT, T1, T2);
      gap = std::max(gap, NURBSInterfaceCellGap(FT, order));
   }
   real_t ggap;
   MPI_Allreduce(&gap, &ggap, 1, MPITypeMap<real_t>::mpi_type, MPI_MAX,
                 MyComm);
   return ggap;
}

} // namespace mfem

#endif // MFEM_USE_MPI
