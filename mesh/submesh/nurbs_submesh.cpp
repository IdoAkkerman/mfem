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

#include "nurbs_submesh.hpp"
#include "../nurbs.hpp"
#include "../../fem/fespace.hpp"
#include "../../fem/gridfunc.hpp"
#include "../../fem/nurbs_transfer.hpp"
#ifdef MFEM_USE_MPI
#include "../../fem/pgridfunc.hpp"
#endif

#include <memory>
#include <vector>
#include <cmath>

namespace mfem
{

namespace
{

bool Selected(const Array<int> &attributes, int attr)
{
   return attributes.Find(attr) >= 0;
}

/** Return in @a kv copies of the knot vectors, and in @a dofs the global DOFs
    in Cartesian order, of parent patch @a p (Domain) or of boundary patch
    @a p (Boundary), in the local directions of the patch topology element
    (boundary element). */
void GetParentPatchData(const NURBSExtension &ext,
                        const NURBSPatchEvaluator &eval,
                        SubMesh::From from, int p,
                        std::vector<std::unique_ptr<KnotVector>> &kv,
                        Array<int> &dofs)
{
   kv.clear();
   if (from == SubMesh::From::Domain)
   {
      for (int d = 0; d < eval.Dimension(); d++)
      {
         kv.emplace_back(new KnotVector(eval.GetKnotVector(p, d)));
      }
      dofs = eval.GetPatchDofs(p);
   }
   else
   {
      Array<const KnotVector*> bkv;
      Array<int> orient;
      ext.GetBdrPatchKnotVectors(p, bkv);
      ext.GetBdrPatchDofs(p, dofs, orient);
      for (int d = 0; d < bkv.Size(); d++)
      {
         kv.emplace_back(new KnotVector(*bkv[d]));
         if (orient[d] < 0) { kv.back()->Flip(); }
      }
   }
}

bool SameKnotVector(const KnotVector &a, const KnotVector &b)
{
   if (a.GetOrder() != b.GetOrder() || a.GetNCP() != b.GetNCP() ||
       a.Size() != b.Size()) { return false; }
   const real_t scale = std::abs(a[a.Size() - 1] - a[0]);
   for (int i = 0; i < a.Size(); i++)
   {
      if (std::abs(a[i] - b[i]) > 1e-12*scale) { return false; }
   }
   return true;
}

/// Data describing the submesh of a mesh, or nullptr if it is not a submesh.
struct SubMeshInfo
{
   const Mesh *parent = nullptr;
   SubMesh::From from = SubMesh::From::Domain;
   const Array<int> *ids = nullptr;
};

SubMeshInfo GetSubMeshInfo(const Mesh *mesh)
{
   SubMeshInfo info;
   if (auto s = dynamic_cast<const NURBSSubMesh*>(mesh))
   {
      info.parent = s->GetParent();
      info.from = s->GetFrom();
      info.ids = &s->GetParentPatchIDMap();
   }
#ifdef MFEM_USE_MPI
   else if (auto ps = dynamic_cast<const ParNURBSSubMesh*>(mesh))
   {
      info.parent = ps->GetParent();
      info.from = ps->GetFrom();
      info.ids = &ps->GetParentPatchIDMap();
   }
#endif
   return info;
}

} // anonymous namespace

NURBSSubMesh::NURBSSubMesh(const Mesh &parent, From from,
                           const Array<int> &attributes)
   : parent_(&parent), from_(from), attributes_(attributes)
{
   const NURBSExtension *ext = parent.NURBSExt();
   MFEM_VERIFY(ext && parent.GetNodes(), "The parent is not a NURBS mesh.");
   MFEM_VERIFY(ext->GetPatchTopology().Dimension() == parent.Dimension(),
               "Invalid patch topology.");
   MFEM_VERIFY(!ext->NonconformingPatches(),
               "Nonconforming patch topologies are not supported.");
   const bool bdr = (from == From::Boundary);
   const int dim = parent.Dimension();
   MFEM_VERIFY(!bdr || dim == 2 || dim == 3,
               "Boundary NURBS submeshes need a 2D or 3D parent.");

#ifdef MFEM_USE_MPI
   const ParMesh *pparent = dynamic_cast<const ParMesh*>(&parent);
#endif

   Mesh topo = ext->GetPatchTopology();

   // Select the (boundary) patches.
   const int npp = bdr ? topo.GetNBE() : topo.GetNE();
   for (int p = 0; p < npp; p++)
   {
      const int attr = bdr ? topo.GetBdrAttribute(p) : topo.GetAttribute(p);
      if (Selected(attributes, attr)) { parent_patch_ids_.Append(p); }
   }

   // Verify that the selection consists of whole (boundary) patches.
   long long nbad = 0, nsel = 0, nexpected = 0;
   if (!bdr)
   {
      for (int e = 0; e < parent.GetNE(); e++)
      {
         const int p = ext->GetElementPatch(e);
         if (Selected(attributes, parent.GetAttribute(e)) !=
             Selected(attributes, topo.GetAttribute(p))) { nbad++; }
      }
   }
   else
   {
      // Exact check where the boundary element to patch map is available.
      bool have_bel_to_patch = true;
#ifdef MFEM_USE_MPI
      have_bel_to_patch = (pparent == nullptr);
#endif
      for (int be = 0; be < parent.GetNBE(); be++)
      {
         const bool sel = Selected(attributes, parent.GetBdrAttribute(be));
         if (sel) { nsel++; }
         if (have_bel_to_patch &&
             sel != Selected(attributes,
                             topo.GetBdrAttribute(ext->GetBdrElementPatch(be))))
         {
            nbad++;
         }
      }
      // In parallel, compare the number of selected boundary elements.
      for (int bp : parent_patch_ids_)
      {
         Array<const KnotVector*> bkv;
         ext->GetBdrPatchKnotVectors(bp, bkv);
         long long ne = 1;
         for (const KnotVector *kv : bkv) { ne *= kv->GetNE(); }
         nexpected += ne;
      }
   }
#ifdef MFEM_USE_MPI
   if (pparent)
   {
      MPI_Allreduce(MPI_IN_PLACE, &nbad, 1, MPI_LONG_LONG, MPI_SUM,
                    pparent->GetComm());
      MPI_Allreduce(MPI_IN_PLACE, &nsel, 1, MPI_LONG_LONG, MPI_SUM,
                    pparent->GetComm());
   }
#endif
   MFEM_VERIFY(nbad == 0 && (!bdr || nsel == nexpected),
               "NURBSSubMesh: the "
               << (bdr ? "boundary elements" : "elements")
               << " with the given attributes do not form whole "
               << (bdr ? "boundary patches" : "patches")
               << " of the parent NURBS mesh. Only selections of whole"
               " patches (domain) or whole patch faces (boundary) are"
               " supported; cutting through patches is not.");
   MFEM_VERIFY(parent_patch_ids_.Size() > 0, "No "
               << (bdr ? "boundary patches" : "patches")
               << " with the given attributes.");

   // The patch topology of the submesh.
   const int sub_dim = bdr ? dim - 1 : dim;
   Array<int> vmap(topo.GetNV());
   vmap = -1;
   int nv = 0;
   Array<int> v;
   for (int p : parent_patch_ids_)
   {
      if (bdr) { topo.GetBdrElementVertices(p, v); }
      else { topo.GetElementVertices(p, v); }
      for (int vi : v) { if (vmap[vi] < 0) { vmap[vi] = nv++; } }
   }

   // Boundary of the submesh topology: pairs (vertices, attribute).
   std::vector<std::pair<Array<int>, int>> sub_bdr;
   Array<Geometry::Type> sub_bdr_geom;
   if (!bdr)
   {
      Array<int> selected(topo.GetNE());
      selected = 0;
      for (int p : parent_patch_ids_) { selected[p] = 1; }
      Array<int> face_bdr(topo.GetNumFaces());
      face_bdr = -1;
      for (int be = 0; be < topo.GetNBE(); be++)
      {
         face_bdr[topo.GetBdrElementFaceIndex(be)] = be;
      }
      const int iface_attr = (topo.bdr_attributes.Size() > 0) ?
                             topo.bdr_attributes.Max() + 1 : 1;
      for (int f = 0; f < topo.GetNumFaces(); f++)
      {
         int e1, e2;
         topo.GetFaceElements(f, &e1, &e2);
         const bool in1 = (e1 >= 0 && selected[e1]);
         const bool in2 = (e2 >= 0 && selected[e2]);
         if (!in1 && !in2) { continue; }
         const int be = face_bdr[f];
         if (be >= 0)
         {
            topo.GetBdrElementVertices(be, v);
            sub_bdr.emplace_back(v, topo.GetBdrAttribute(be));
         }
         else if (in1 != in2)
         {
            topo.GetFaceVertices(f, v);
            sub_bdr.emplace_back(v, iface_attr);
         }
         else { continue; }
         sub_bdr_geom.Append(topo.GetFaceGeometry(f));
      }
   }
   else if (sub_dim == 2)
   {
      Array<int> count(topo.GetNEdges()), edges, eor;
      count = 0;
      for (int p : parent_patch_ids_)
      {
         topo.GetBdrElementEdges(p, edges, eor);
         for (int ed : edges) { count[ed]++; }
      }
      for (int ed = 0; ed < count.Size(); ed++)
      {
         if (count[ed] != 1) { continue; }
         topo.GetEdgeVertices(ed, v);
         sub_bdr.emplace_back(v, 1);
         sub_bdr_geom.Append(Geometry::SEGMENT);
      }
   }
   else // sub_dim == 1
   {
      Array<int> count(topo.GetNV());
      count = 0;
      for (int p : parent_patch_ids_)
      {
         topo.GetBdrElementVertices(p, v);
         for (int vi : v) { count[vi]++; }
      }
      for (int vi = 0; vi < count.Size(); vi++)
      {
         if (count[vi] != 1) { continue; }
         v.SetSize(1);
         v[0] = vi;
         sub_bdr.emplace_back(v, 1);
         sub_bdr_geom.Append(Geometry::POINT);
      }
   }

   // The vertex coordinates of a patch topology are not used (and the
   // parent patch topology may have none).
   Mesh sub_topo(sub_dim, nv, parent_patch_ids_.Size(), (int)sub_bdr.size(),
                 sub_dim);
   const real_t zero[3] = {0.0, 0.0, 0.0};
   for (int i = 0; i < nv; i++) { sub_topo.AddVertex(zero); }
   for (int p : parent_patch_ids_)
   {
      const Element *el = bdr ? topo.GetBdrElement(p) : topo.GetElement(p);
      el->GetVertices(v);
      for (int &vi : v) { vi = vmap[vi]; }
      Element *nel = sub_topo.NewElement(el->GetGeometryType());
      nel->SetVertices(v);
      nel->SetAttribute(el->GetAttribute());
      sub_topo.AddElement(nel);
   }
   for (size_t i = 0; i < sub_bdr.size(); i++)
   {
      v = sub_bdr[i].first;
      for (int &vi : v) { vi = vmap[vi]; }
      Element *nel = sub_topo.NewElement(sub_bdr_geom[(int)i]);
      nel->SetVertices(v);
      nel->SetAttribute(sub_bdr[i].second);
      sub_topo.AddBdrElement(nel);
   }
   sub_topo.FinalizeTopology(false);

   // The patches: knot vectors, control points and weights of the parent.
   const GridFunction &nodes = *parent.GetNodes();
   const FiniteElementSpace &nfes = *nodes.FESpace();
   MFEM_VERIFY(nfes.GetNURBSext(), "The parent nodes are not a NURBS field.");
   const int sdim = nfes.GetVDim();
   Vector gx, gw;
   GetGlobalNURBSValues(nodes, gx);
   GetGlobalNURBSWeights(nfes, gw);
   const NURBSExtension &next = *nfes.GetNURBSext();
   const NURBSPatchEvaluator neval(next);

   std::vector<std::unique_ptr<NURBSPatch>> patches;
   Array<const NURBSPatch*> patch_ptrs;
   std::vector<std::unique_ptr<KnotVector>> kv;
   Array<int> dofs;
   for (int p : parent_patch_ids_)
   {
      GetParentPatchData(next, neval, from, p, kv, dofs);
      Array<const KnotVector*> kvp((int)kv.size());
      for (int d = 0; d < kvp.Size(); d++) { kvp[d] = kv[d].get(); }
      Vector cp(dofs.Size()*(sdim + 1));
      for (int i = 0; i < dofs.Size(); i++)
      {
         const int g = dofs[i];
         const real_t w = gw(g);
         for (int c = 0; c < sdim; c++)
         {
            cp(i*(sdim + 1) + c) = gx(g*sdim + c)*w;
         }
         cp(i*(sdim + 1) + sdim) = w;
      }
      patches.emplace_back(new NURBSPatch(kvp, sdim + 1, cp.GetData()));
      patch_ptrs.Append(patches.back().get());
   }

   NURBSExtension sub_ext(&sub_topo, patch_ptrs);
   Mesh sub(sub_ext);
   Mesh::Swap(sub, true);
}

NURBSSubMesh NURBSSubMesh::CreateFromDomain(const Mesh &parent,
                                            const Array<int> &domain_attributes)
{
   return NURBSSubMesh(parent, From::Domain, domain_attributes);
}

NURBSSubMesh NURBSSubMesh::CreateFromBoundary(
   const Mesh &parent, const Array<int> &boundary_attributes)
{
   return NURBSSubMesh(parent, From::Boundary, boundary_attributes);
}

void NURBSSubMesh::GetDofMap(const NURBSExtension &parent_ext,
                             const NURBSExtension &sub_ext, From from,
                             const Array<int> &parent_patch_ids,
                             Array<int> &sub_to_parent)
{
   const NURBSPatchEvaluator peval(parent_ext), seval(sub_ext);
   MFEM_VERIFY(seval.GetNP() == parent_patch_ids.Size(),
               "The number of patches does not match the submesh.");
   sub_to_parent.SetSize(sub_ext.GetNTotalDof());
   sub_to_parent = -1;
   std::vector<std::unique_ptr<KnotVector>> kv;
   Array<int> pdofs;
   for (int k = 0; k < parent_patch_ids.Size(); k++)
   {
      GetParentPatchData(parent_ext, peval, from, parent_patch_ids[k], kv,
                         pdofs);
      MFEM_VERIFY((int)kv.size() == seval.Dimension(),
                  "The space dimensions do not match.");
      for (int d = 0; d < seval.Dimension(); d++)
      {
         MFEM_VERIFY(SameKnotVector(*kv[d], seval.GetKnotVector(k, d)),
                     "The knot vectors of submesh patch " << k
                     << " differ from those of the parent: the NURBS spaces"
                     " do not match.");
      }
      const Array<int> &sdofs = seval.GetPatchDofs(k);
      MFEM_VERIFY(sdofs.Size() == pdofs.Size(), "Internal error.");
      for (int i = 0; i < sdofs.Size(); i++)
      {
         int &m = sub_to_parent[sdofs[i]];
         MFEM_VERIFY(m < 0 || m == pdofs[i],
                     "Inconsistent DOF map between submesh and parent.");
         m = pdofs[i];
      }
   }
   for (int g = 0; g < sub_to_parent.Size(); g++)
   {
      MFEM_VERIFY(sub_to_parent[g] >= 0, "Submesh DOF " << g
                  << " is not in a patch.");
   }
}

void NURBSSubMesh::Transfer(const GridFunction &src, GridFunction &dst)
{
   const FiniteElementSpace &sfes = *src.FESpace();
   const FiniteElementSpace &dfes = *dst.FESpace();
   const NURBSExtension *sext = sfes.GetNURBSext();
   const NURBSExtension *dext = dfes.GetNURBSext();
   MFEM_VERIFY(sext && dext, "Both GridFunctions must be on NURBS spaces.");
   const int vdim = sfes.GetVDim();
   MFEM_VERIFY(dfes.GetVDim() == vdim, "The spaces have different vdim.");

   const SubMeshInfo dinfo = GetSubMeshInfo(dfes.GetMesh());
   const SubMeshInfo sinfo = GetSubMeshInfo(sfes.GetMesh());
   bool to_sub;
   SubMeshInfo info;
   if (dinfo.parent && dinfo.parent == sfes.GetMesh())
   {
      to_sub = true;
      info = dinfo;
   }
   else if (sinfo.parent && sinfo.parent == dfes.GetMesh())
   {
      to_sub = false;
      info = sinfo;
   }
   else
   {
      MFEM_ABORT("One GridFunction must be defined on a NURBS submesh of the"
                 " mesh of the other.");
   }
   const FiniteElementSpace &pfes = to_sub ? sfes : dfes;
   const FiniteElementSpace &subfes = to_sub ? dfes : sfes;

   Array<int> sub_to_parent;
   GetDofMap(*pfes.GetNURBSext(), *subfes.GetNURBSext(), info.from, *info.ids,
             sub_to_parent);

   Vector pw, sw;
   GetGlobalNURBSWeights(pfes, pw);
   GetGlobalNURBSWeights(subfes, sw);
   for (int g = 0; g < sub_to_parent.Size(); g++)
   {
      const real_t w = pw(sub_to_parent[g]);
      MFEM_VERIFY(std::abs(sw(g) - w) <= 1e-12*std::abs(w),
                  "The NURBS weights of the spaces differ.");
   }

   Vector gsrc;
   GetGlobalNURBSValues(src, gsrc);

   // For each global DOF of dst, the global DOF of src, or -1.
   Array<int> dst_to_src;
   if (to_sub) { dst_to_src = sub_to_parent; }
   else
   {
      dst_to_src.SetSize(dext->GetNTotalDof());
      dst_to_src = -1;
      for (int g = 0; g < sub_to_parent.Size(); g++)
      {
         dst_to_src[sub_to_parent[g]] = g;
      }
   }
   for (int g = 0; g < dext->GetNTotalDof(); g++)
   {
      const int a = dext->GetActiveDof(g);
      const int gs = dst_to_src[g];
      if (a <= 0 || gs < 0) { continue; }
      for (int c = 0; c < vdim; c++)
      {
         dst(dfes.DofToVDof(a - 1, c)) = gsrc(gs*vdim + c);
      }
   }
}

#ifdef MFEM_USE_MPI

ParNURBSSubMesh::ParNURBSSubMesh(const ParMesh &parent, From from,
                                 const Array<int> &attributes,
                                 const int *partitioning)
   : parent_(&parent), from_(from), attributes_(attributes)
{
   std::unique_ptr<NURBSSubMesh> serial(
      new NURBSSubMesh(parent, from, attributes));
   parent_patch_ids_ = serial->GetParentPatchIDMap();

   // ParMesh takes the patch topology of the serial mesh, so use a copy.
   Mesh copy(*serial);
   partitioning_.SetSize(copy.GetNE());
   if (partitioning)
   {
      for (int i = 0; i < partitioning_.Size(); i++)
      {
         partitioning_[i] = partitioning[i];
      }
   }
   else
   {
      int *part = copy.GeneratePartitioning(parent.GetNRanks());
      for (int i = 0; i < partitioning_.Size(); i++)
      {
         partitioning_[i] = part[i];
      }
      delete [] part;
   }
   ParMesh pmesh(parent.GetComm(), copy, partitioning_.GetData());
   Swap(pmesh);
   serial_ = std::move(serial);
}

ParNURBSSubMesh ParNURBSSubMesh::CreateFromDomain(
   const ParMesh &parent, const Array<int> &domain_attributes)
{
   return ParNURBSSubMesh(parent, From::Domain, domain_attributes);
}

ParNURBSSubMesh ParNURBSSubMesh::CreateFromBoundary(
   const ParMesh &parent, const Array<int> &boundary_attributes)
{
   return ParNURBSSubMesh(parent, From::Boundary, boundary_attributes);
}

void ParNURBSSubMesh::Transfer(const ParGridFunction &src,
                               ParGridFunction &dst)
{
   NURBSSubMesh::Transfer(src, dst);
}

#endif // MFEM_USE_MPI

} // namespace mfem
