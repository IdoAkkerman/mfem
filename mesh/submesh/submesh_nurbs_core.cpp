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

// The NURBS branch of SubMesh for a parent on the new NURBS core (DESIGN.md,
// "NURBS submesh"): the submesh is a NURBS mesh of whole patches (or whole
// boundary patches) of the parent.

#include "submesh.hpp"
#include "submesh_utils.hpp"
#include "../nurbs/mesh_ext.hpp"
#include "../nurbs/spec.hpp"
#include "../point.hpp"
#include "../../fem/fespace.hpp"
#include "../../fem/gridfunc.hpp"
#include "../../fem/nurbs/space_ext.hpp"
#ifdef MFEM_USE_MPI
#include "psubmesh.hpp"
#include "../../fem/pgridfunc.hpp"
#endif

#include <algorithm>
#include <map>
#include <unordered_map>
#include <vector>

namespace mfem
{

namespace
{

// The breakpoints seen from the other end: u -> lo + hi - u.
nurbs::Breakpoints ReversedBreakpoints(const nurbs::Breakpoints &b)
{
   const int n = b.NumValues();
   nurbs::Breakpoints r;
   r.values.SetSize(n);
   r.inserted.SetSize(n);
   const real_t lo = b.values(0), hi = b.values(n - 1);
   for (int i = 0; i < n; i++)
   {
      r.values(i) = lo + hi - b.values(n - 1 - i);
      r.inserted[i] = b.inserted[n - 1 - i];
   }
   return r;
}

nurbs::ClassSpace ReversedClassSpace(const nurbs::ClassSpace &c)
{
   nurbs::ClassSpace r;
   r.degree = c.degree;
   const int n = c.mult.Size();
   r.mult.SetSize(n);
   for (int i = 0; i < n; i++) { r.mult[i] = c.mult[n - 1 - i]; }
   return r;
}

bool SameBreakpoints(const nurbs::Breakpoints &a, const nurbs::Breakpoints &b)
{
   if (a.NumValues() != b.NumValues()) { return false; }
   const real_t tol = 1e-12*(1.0 + std::abs(a.values(0)) +
                             std::abs(a.values(a.NumValues() - 1)));
   for (int i = 0; i < a.NumValues(); i++)
   {
      if (std::abs(a.values(i) - b.values(i)) > tol ||
          a.inserted[i] != b.inserted[i]) { return false; }
   }
   return true;
}

bool SameClassSpace(const nurbs::ClassSpace &a, const nurbs::ClassSpace &b)
{
   if (a.degree != b.degree || a.mult.Size() != b.mult.Size()) { return false; }
   for (int i = 0; i < a.mult.Size(); i++)
   {
      if (a.mult[i] != b.mult[i]) { return false; }
   }
   return true;
}

} // anonymous namespace

namespace SubMeshUtils
{

void BuildNURBSSubCore(const Mesh &parent, SubMesh::From from,
                       const Array<int> &attributes, NURBSSubCore &out)
{
   const nurbs::MeshExtension &pmext = *parent.GetNURBSCore();
   MFEM_VERIFY(!pmext.HasDetachedFaces(), "SubMesh of a NURBS mesh with "
               "detached interfaces is not supported");
   const Mesh &ptopo = pmext.Topology();
   const bool bdr = (from == SubMesh::From::Boundary);
   const int pdim = pmext.Dimension();
   const int dim = bdr ? pdim - 1 : pdim;
   MFEM_VERIFY(dim >= 1, "a boundary SubMesh of a 1D NURBS mesh is not "
               "supported");
   // local (boundary) element -> core (boundary) element (identity in serial)
   const Array<int> &lmap = bdr ? parent.GetNURBSCoreBdrElementMap() :
                            parent.GetNURBSCoreElementMap();

   auto selected = [&](int attr) { return attributes.Find(attr) >= 0; };

   // 1. The selection must consist of whole patches (boundary patches): the
   //    attribute of every (boundary) element is selected exactly when the
   //    attribute of its patch is. (In parallel each rank checks its own
   //    elements.)
   {
      const int nme = bdr ? parent.GetNBE() : parent.GetNE();
      for (int e = 0; e < nme; e++)
      {
         int ijk[3] = {0, 0, 0};
         const int ge = lmap.Size() ? lmap[e] : e;
         const int q = bdr ? pmext.GetBdrElementPatch(ge, ijk) :
                       pmext.GetElementPatch(ge, ijk);
         const int attr = bdr ? parent.GetBdrAttribute(e) :
                          parent.GetAttribute(e);
         const int pattr = bdr ? ptopo.GetBdrAttribute(q) :
                           ptopo.GetAttribute(q);
         MFEM_VERIFY(selected(attr) == selected(pattr), "SubMesh of a NURBS "
                     "mesh: the selected attributes must form whole "
                     << (bdr ? "boundary patches" : "patches") << "; "
                     << (bdr ? "boundary element " : "element ") << e
                     << " has attribute " << attr << " but its patch " << q
                     << " has attribute " << pattr);
      }
   }
   Array<int> sel; // parent patches (boundary patches) of the sub patches
   const int npp = bdr ? pmext.NumBdrPatches() : pmext.NumPatches();
   for (int q = 0; q < npp; q++)
   {
      if (selected(bdr ? ptopo.GetBdrAttribute(q) : ptopo.GetAttribute(q)))
      {
         sel.Append(q);
      }
   }
   MFEM_VERIFY(sel.Size() > 0, "SubMesh of a NURBS mesh: no "
               << (bdr ? "boundary patches" : "patches")
               << " with the given attributes");

   // 2. The patch topology of the submesh: the selected patch (boundary
   //    patch) elements with the same local vertex order, so the parametric
   //    directions of each sub patch are those of its parent. The topology
   //    vertices are numbered in increasing parent order.
   Array<int> pv2sv(ptopo.GetNV()), sv2pv;
   pv2sv = -1;
   Array<int> v;
   for (int q : sel)
   {
      if (bdr) { ptopo.GetBdrElementVertices(q, v); }
      else { ptopo.GetElementVertices(q, v); }
      for (int pv : v) { pv2sv[pv] = 0; }
   }
   for (int pv = 0; pv < pv2sv.Size(); pv++)
   {
      if (pv2sv[pv] == 0) { pv2sv[pv] = sv2pv.Size(); sv2pv.Append(pv); }
   }

   // the sub patches and their boundary faces
   // (connectivity only: the topology vertices have no coordinates)
   const int sdim = dim;
   const real_t zero[3] = {0.0, 0.0, 0.0};
   auto add_patches = [&](Mesh &t)
   {
      for (int k = 0; k < sv2pv.Size(); k++) { t.AddVertex(zero); }
      for (int q : sel)
      {
         const Element *pel = bdr ? ptopo.GetBdrElement(q) :
                              ptopo.GetElement(q);
         Element *el = pel->Duplicate(&t);
         int *ev = el->GetVertices();
         for (int k = 0; k < el->GetNVertices(); k++) { ev[k] = pv2sv[ev[k]]; }
         el->SetAttribute(pel->GetAttribute());
         t.AddElement(el);
      }
   };
   Mesh t0(dim, sv2pv.Size(), sel.Size(), 0, sdim);
   add_patches(t0);
   t0.FinalizeTopology(false);

   // Boundary attributes as in SubMesh: the parent boundary attribute where
   // the face is a parent boundary patch (domain submesh), else one more
   // than the largest parent boundary attribute.
   const int new_bdr_attr = (parent.bdr_attributes.Size() ?
                             parent.bdr_attributes.Max() : 0) + 1;
   std::map<std::vector<int>, int> pbdr_attr;
   if (!bdr)
   {
      for (int b = 0; b < ptopo.GetNBE(); b++)
      {
         ptopo.GetBdrElementVertices(b, v);
         std::vector<int> key(v.begin(), v.end());
         std::sort(key.begin(), key.end());
         pbdr_attr[key] = ptopo.GetBdrAttribute(b);
      }
   }
   std::vector<Element*> sbdr;
   if (dim == 1)
   {
      // the boundary of a chain of segments: vertices used once
      Array<int> count(sv2pv.Size());
      count = 0;
      for (int p = 0; p < t0.GetNE(); p++)
      {
         t0.GetElementVertices(p, v);
         for (int sv : v) { count[sv]++; }
      }
      for (int sv = 0; sv < count.Size(); sv++)
      {
         if (count[sv] == 1) { sbdr.push_back(new Point(&sv, new_bdr_attr)); }
      }
   }
   else
   {
      for (int f = 0; f < t0.GetNumFaces(); f++)
      {
         if (!t0.GetFaceInformation(f).IsBoundary()) { continue; }
         Element *fe = t0.GetFace(f)->Duplicate(&t0);
         int attr = new_bdr_attr;
         if (!bdr)
         {
            fe->GetVertices(v);
            std::vector<int> key;
            for (int sv : v) { key.push_back(sv2pv[sv]); }
            std::sort(key.begin(), key.end());
            auto it = pbdr_attr.find(key);
            if (it != pbdr_attr.end()) { attr = it->second; }
         }
         fe->SetAttribute(attr);
         sbdr.push_back(fe);
      }
   }
   Mesh t(dim, sv2pv.Size(), sel.Size(), static_cast<int>(sbdr.size()), sdim);
   add_patches(t);
   for (Element *fe : sbdr) { t.AddBdrElement(fe); }
   t.FinalizeTopology(false);

   // 3. The knot classes of the submesh get the breakpoints of the parent
   //    classes, and the geometry spec the parent's degree and
   //    multiplicities; both reversed where a sub class runs against the
   //    parent class. A sub class may contain several parent directions:
   //    they must agree (they are one parent class or classes with the same
   //    breakpoints).
   auto *core = new nurbs::MeshExtension(t);
   const nurbs::SpaceSpec &pgeom = parent.GetNURBSGeometrySpec();
   auto *geom = new nurbs::SpaceSpec;
   geom->cls.resize(core->NumClasses());
   std::vector<bool> done(core->NumClasses(), false);
   for (int p = 0; p < sel.Size(); p++)
   {
      const int q = sel[p];
      for (int d = 0; d < dim; d++)
      {
         const nurbs::ClassDirection scd = core->PatchDirection(p, d);
         const nurbs::ClassDirection pcd = bdr ? pmext.BdrPatchDirection(q, d) :
                                           pmext.PatchDirection(q, d);
         nurbs::Breakpoints b = pmext.GetBreakpoints(pcd.kclass);
         nurbs::ClassSpace cs = pgeom.cls[pcd.kclass];
         if (scd.reversed != pcd.reversed)
         {
            b = ReversedBreakpoints(b);
            cs = ReversedClassSpace(cs);
         }
         if (!done[scd.kclass])
         {
            core->SetBreakpoints(scd.kclass, b);
            geom->cls[scd.kclass] = cs;
            done[scd.kclass] = true;
         }
         else
         {
            MFEM_VERIFY(SameBreakpoints(core->GetBreakpoints(scd.kclass), b) &&
                        SameClassSpace(geom->cls[scd.kclass], cs),
                        "SubMesh of a NURBS mesh: the knot vectors of sub "
                        "class " << scd.kclass << " do not match");
         }
      }
   }
   for (int c = 0; c < core->NumClasses(); c++)
   {
      MFEM_VERIFY(done[c], "internal error: sub class without breakpoints");
   }
   core->Finalize();

   // Check: the knot values of every sub patch direction are those of the
   // parent patch direction (KnotMatch).
   {
      Vector sb, pb;
      for (int p = 0; p < sel.Size(); p++)
      {
         for (int d = 0; d < dim; d++)
         {
            core->GetPatchBreakpoints(p, d, sb);
            if (bdr) { pmext.GetBdrPatchBreakpoints(sel[p], d, pb); }
            else { pmext.GetPatchBreakpoints(sel[p], d, pb); }
            MFEM_VERIFY(sb.Size() == pb.Size(), "internal error: knot match");
            sb -= pb;
            MFEM_VERIFY(sb.Normlinf() <= 1e-12*(1.0 + pb.Normlinf()),
                        "internal error: knot match");
         }
      }
   }

   // 4. Every sub element (span) is one parent (boundary) element: the same
   //    span of the same patch, in the same directions.
   out.elem_map.SetSize(core->GetNE());
   for (int e = 0; e < core->GetNE(); e++)
   {
      int ijk[3] = {0, 0, 0};
      const int p = core->GetElementPatch(e, ijk);
      const int q = sel[p];
      int pe = 0, stride = 1;
      for (int d = 0; d < dim; d++)
      {
         pe += stride*ijk[d];
         stride *= bdr ? pmext.BdrPatchSpans(q, d) : pmext.PatchSpans(q, d);
      }
      pe += bdr ? pmext.BdrPatchElementOffset(q) : pmext.PatchElementOffset(q);
      int pijk[3] = {0, 0, 0};
      const int pq = bdr ? pmext.GetBdrElementPatch(pe, pijk) :
                     pmext.GetElementPatch(pe, pijk);
      MFEM_VERIFY(pq == q && pijk[0] == ijk[0] && pijk[1] == ijk[1] &&
                  pijk[2] == ijk[2], "internal error: parent element");
      out.elem_map[e] = pe;
   }
   out.sel = sel;
   out.core = core;
   out.geom = geom;
}

} // namespace SubMeshUtils

void SubMesh::InitNURBSCore()
{
   const Mesh &parent = *parent_;
   MFEM_VERIFY(parent.GetNURBSCoreElementMap().Size() == 0,
               "a serial SubMesh of a distributed NURBS mesh is not supported, "
               "use ParSubMesh");
   SubMeshUtils::NURBSSubCore sc;
   SubMeshUtils::BuildNURBSSubCore(parent, from_, attributes_, sc);

   // The mesh: one element per knot span; in serial the mesh elements are
   // the core elements.
   nurbs_core = sc.core;
   nurbs_geom = sc.geom;
   spaceDim = parent.SpaceDimension();
   BuildNURBSCoreTopology();
   parent_element_ids_ = sc.elem_map;

   // The mesh vertices (span corners) are those of the parent element.
   const bool bdr = (from_ == From::Boundary);
   parent_vertex_ids_.SetSize(GetNV());
   parent_vertex_ids_ = -1;
   Array<int> sv, pv;
   for (int e = 0; e < GetNE(); e++)
   {
      GetElementVertices(e, sv);
      if (bdr) { parent.GetBdrElementVertices(parent_element_ids_[e], pv); }
      else { parent.GetElementVertices(parent_element_ids_[e], pv); }
      MFEM_VERIFY(sv.Size() == pv.Size(), "internal error: vertex map");
      for (int k = 0; k < sv.Size(); k++)
      {
         MFEM_VERIFY(parent_vertex_ids_[sv[k]] < 0 ||
                     parent_vertex_ids_[sv[k]] == pv[k],
                     "internal error: vertex map");
         parent_vertex_ids_[sv[k]] = pv[k];
      }
   }
}

void SubMesh::InitNURBSCoreNodes()
{
   // The Nodes and weights spaces of the submesh are those of the parent on
   // the sub patches, so their DOFs are the parent DOFs of the face layer
   // (boundary) or of the patches (domain), copied by Transfer(). The
   // geometry is exact.
   const GridFunction *pnodes = parent_->GetNodes();
   const GridFunction *pweights = parent_->GetNURBSWeights();
   MFEM_VERIFY(pnodes && pweights, "internal error: NURBS parent without "
               "Nodes");
   const int q = nurbs_geom->MaxDegree();

   auto *wfec = new NURBSFECollection(q);
   auto *wsext = new nurbs::SpaceExtension(*nurbs_core, *nurbs_geom, false);
   nurbs_weights = new GridFunction(new FiniteElementSpace(this, wsext, wfec));
   nurbs_weights->MakeOwner(wfec);

   auto *nfec = new NURBSFECollection(q);
   auto *nsext = new nurbs::SpaceExtension(*nurbs_core, *nurbs_geom, true);
   Nodes = new GridFunction(new FiniteElementSpace(
                               this, nsext, nfec, spaceDim,
                               pnodes->FESpace()->GetOrdering()));
   Nodes->MakeOwner(nfec);
   own_nodes = 1;

   // The DOF copy from the direct parent (also when the parent is itself a
   // SubMesh, where Transfer() would go through the root parent).
   auto copy = [&](const GridFunction &src, GridFunction &dst)
   {
      Array<int> map;
      SubMeshUtils::BuildVdofToVdofMap(*dst.FESpace(), *src.FESpace(), from_,
                                       parent_element_ids_, map);
      for (int i = 0; i < map.Size(); i++)
      {
         MFEM_VERIFY(map[i] >= 0, "internal error: signed geometry DOF");
         dst(i) = src(map[i]);
      }
   };
   copy(*pweights, *nurbs_weights);
   copy(*pnodes, *Nodes);

   SetNURBSCoreVertices();
   NodesUpdated();
}

#ifdef MFEM_USE_MPI

void ParSubMesh::InitNURBSCore()
{
   const ParMesh &parent = parent_;
   const bool bdr = (from_ == SubMesh::From::Boundary);
   const int sdim = parent.SpaceDimension();
   SubMeshUtils::NURBSSubCore sc;
   SubMeshUtils::BuildNURBSSubCore(parent, from_, attributes_, sc);

   // The global submesh is distributed like the parent: a sub element gets
   // the rank of its parent element, or of the parent element adjacent to
   // its parent boundary element (the owner of that boundary element). So
   // every local sub element has a local parent (boundary) element.
   Mesh gsub;
   MakeNURBSCoreTopology(*sc.core, sdim, gsub);
   Mesh gpar;
   if (bdr) { MakeNURBSCoreTopology(*parent.GetNURBSCore(), sdim, gpar); }
   const Array<int> &prank = parent.GetNURBSCoreElementRanks();
   Array<int> part(gsub.GetNE());
   for (int g = 0; g < part.Size(); g++)
   {
      const int pe = sc.elem_map[g];
      part[g] = prank[bdr ? NURBSCoreBdrOwner(gpar, pe) : pe];
   }
   {
      ParMesh pm(MyComm, gsub, part.GetData());
      TakeNURBSCoreTopology(pm);
   }
   nurbs_core = sc.core;
   nurbs_geom = sc.geom;
   spaceDim = sdim;
   SetNURBSCoreMaps(gsub, part.GetData());

   // parent maps: elements through the global numbers, vertices and edges
   // through the elements
   const Array<int> &pl2g = bdr ? parent.GetNURBSCoreBdrElementMap() :
                            parent.GetNURBSCoreElementMap();
   std::unordered_map<int, int> pg2l;
   for (int l = 0; l < pl2g.Size(); l++) { pg2l[pl2g[l]] = l; }
   parent_element_ids_.SetSize(GetNE());
   for (int e = 0; e < GetNE(); e++)
   {
      const auto it = pg2l.find(sc.elem_map[nurbs_el_map[e]]);
      MFEM_VERIFY(it != pg2l.end(), "internal error: the parent element of "
                  "a local sub element is not local");
      parent_element_ids_[e] = it->second;
   }
   parent_vertex_ids_.SetSize(GetNV());
   parent_vertex_ids_ = -1;
   Array<int> sv, pv;
   for (int e = 0; e < GetNE(); e++)
   {
      GetElementVertices(e, sv);
      if (bdr) { parent.GetBdrElementVertices(parent_element_ids_[e], pv); }
      else { parent.GetElementVertices(parent_element_ids_[e], pv); }
      MFEM_VERIFY(sv.Size() == pv.Size(), "internal error: vertex map");
      for (int k = 0; k < sv.Size(); k++)
      {
         MFEM_VERIFY(parent_vertex_ids_[sv[k]] < 0 ||
                     parent_vertex_ids_[sv[k]] == pv[k],
                     "internal error: vertex map");
         parent_vertex_ids_[sv[k]] = pv[k];
      }
   }
   parent_to_submesh_element_ids_.SetSize(bdr ? parent.GetNBE() :
                                          parent.GetNE());
   parent_to_submesh_element_ids_ = -1;
   for (int i = 0; i < parent_element_ids_.Size(); i++)
   {
      parent_to_submesh_element_ids_[parent_element_ids_[i]] = i;
   }
   parent_to_submesh_vertex_ids_.SetSize(parent.GetNV());
   parent_to_submesh_vertex_ids_ = -1;
   for (int i = 0; i < parent_vertex_ids_.Size(); i++)
   {
      parent_to_submesh_vertex_ids_[parent_vertex_ids_[i]] = i;
   }
   if (Dim > 1)
   {
      DSTable v2v(parent.GetNV());
      parent.GetVertexToVertexTable(v2v);
      Array<int> lv;
      parent_edge_ids_.SetSize(GetNEdges());
      for (int i = 0; i < GetNEdges(); i++)
      {
         GetEdgeVertices(i, lv);
         parent_edge_ids_[i] = v2v(parent_vertex_ids_[lv[0]],
                                   parent_vertex_ids_[lv[1]]);
      }
      parent_to_submesh_edge_ids_.SetSize(parent.GetNEdges());
      parent_to_submesh_edge_ids_ = -1;
      for (int i = 0; i < parent_edge_ids_.Size(); i++)
      {
         parent_to_submesh_edge_ids_[parent_edge_ids_[i]] = i;
      }
   }
   if (Dim == 3)
   {
      parent_face_ids_ = SubMeshUtils::BuildFaceMap(parent, *this,
                                                    parent_element_ids_);
      parent_to_submesh_face_ids_.SetSize(parent.GetNFaces());
      parent_to_submesh_face_ids_ = -1;
      for (int i = 0; i < parent_face_ids_.Size(); i++)
      {
         parent_to_submesh_face_ids_[parent_face_ids_[i]] = i;
      }
   }
   // parent_face_ori_ stays empty: the sub elements have the vertex order of
   // their parent (boundary) elements, and the NURBS spaces have no DOF
   // transformations.

   // Nodes and weights, as in ParMesh::SetupNURBSCore(), with the DOFs
   // copied from the local parent DOFs.
   const GridFunction *pnodes = parent.GetNodes();
   const GridFunction *pweights = parent.GetNURBSWeights();
   MFEM_VERIFY(pnodes && pweights, "internal error: NURBS parent without "
               "Nodes");
   const int q = nurbs_geom->MaxDegree();
   auto *wfec = new NURBSFECollection(q);
   auto *wsext = new nurbs::SpaceExtension(*nurbs_core, *nurbs_geom, false);
   nurbs_weights = new GridFunction(new FiniteElementSpace(this, wsext, wfec));
   nurbs_weights->MakeOwner(wfec);
   auto *nfec = new NURBSFECollection(q);
   auto *nsext = new nurbs::SpaceExtension(*nurbs_core, *nurbs_geom, true);
   auto *pfes = new ParFiniteElementSpace(this, nsext, nfec, sdim,
                                          pnodes->FESpace()->GetOrdering());
   Nodes = new ParGridFunction(pfes);
   Nodes->MakeOwner(nfec);
   own_nodes = 1;
   auto copy = [&](const GridFunction &src, GridFunction &dst)
   {
      Array<int> map;
      SubMeshUtils::BuildVdofToVdofMap(*dst.FESpace(), *src.FESpace(), from_,
                                       parent_element_ids_, map);
      for (int i = 0; i < map.Size(); i++)
      {
         MFEM_VERIFY(map[i] >= 0, "internal error: signed geometry DOF");
         dst(i) = src(map[i]);
      }
   };
   copy(*pweights, *nurbs_weights);
   copy(*pnodes, *Nodes);
   SetNURBSCoreVertices();
   SetAttributes();
}

#endif // MFEM_USE_MPI

} // namespace mfem
