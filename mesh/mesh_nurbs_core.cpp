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

// The Mesh side of the new NURBS core (mesh/nurbs, fem/nurbs): conversion of
// a mesh read by the old reader, element topology, vertices, refinement and
// the writer. See nurbs-redesign/IMPLEMENTATION.md.

#include "mesh_headers.hpp"
#include "../fem/fem.hpp"
#include "nurbs/legacy.hpp"

namespace mfem
{

const nurbs::SpaceSpec &Mesh::GetNURBSGeometrySpec() const
{
   MFEM_VERIFY(nurbs_geom, "not a NURBS mesh on the new core");
   return *nurbs_geom;
}

void Mesh::DestroyNURBSCore()
{
   // the weights' space refers to the mesh extension: delete it first
   delete nurbs_weights;
   nurbs_weights = nullptr;
   delete nurbs_geom;
   nurbs_geom = nullptr;
   delete nurbs_core_prev;
   nurbs_core_prev = nullptr;
   delete nurbs_core;
   nurbs_core = nullptr;
}

bool Mesh::NURBSCoreNodes() const
{
   if (!nurbs_weights || !Nodes) { return false; }
   const nurbs::SpaceExtension *s = Nodes->FESpace()->GetNURBSCore();
   return s && s->IsRational();
}

void Mesh::ApplyNURBSCoreWeights(const Array<int> &dofs,
                                 IsoparametricTransformation *T) const
{
   DenseMatrix &pm = T->GetPointMat();
   MFEM_ASSERT(pm.Width() == dofs.Size(), "internal error");
   nurbs_weights->HostRead();
   Vector w(dofs.Size());
   for (int j = 0; j < dofs.Size(); j++)
   {
      w(j) = (*nurbs_weights)(dofs[j]);
      for (int k = 0; k < pm.Height(); k++) { pm(k, j) /= w(j); }
   }
   T->SetWeights(w);
}

bool Mesh::CanConvertToNURBSCore() const
{
   const NURBSExtension *ext = NURBSExt();
   if (!ext || !Nodes) { return false; }
#ifdef MFEM_USE_MPI
   if (dynamic_cast<const ParNURBSExtension*>(ext)) { return false; }
   if (dynamic_cast<const ParMesh*>(this)) { return false; }
#endif
   if (ext->NonconformingPatches()) { return false; }
   if (ext->IsPeriodicSmooth() || ext->GetMaster().Size() > 0) { return false; }
   for (int i = 0; i < ext->GetNKV(); i++)
   {
      const KnotVector &kv = *ext->GetKnotVector(i);
      if (kv.spacing) { return false; }
      const int p = kv.GetOrder(), n = kv.Size();
      if (kv[0] != kv[p] || kv[n - 1] != kv[n - 1 - p]) { return false; }
   }
   return true;
}

void Mesh::BuildNURBSCoreTopology()
{
   const nurbs::MeshExtension &mext = *nurbs_core;
   Array<Element*> el, bel;
   mext.GetElementTopo(el);
   mext.GetBdrElementTopo(bel);

   Mesh tmp;
   tmp.InitMesh(mext.Dimension(), spaceDim, mext.GetNV(), el.Size(),
                bel.Size());
   const real_t zero[3] = {0.0, 0.0, 0.0};
   for (int v = 0; v < mext.GetNV(); v++) { tmp.AddVertex(zero); }
   for (Element *e : el) { tmp.AddElement(e); }
   for (Element *e : bel) { tmp.AddBdrElement(e); }
   tmp.FinalizeTopology(false);

   // Take the new topology; keep the names of the attribute sets.
   Swap(tmp, false);
   mfem::Swap(attribute_sets.attr_sets, tmp.attribute_sets.attr_sets);
   mfem::Swap(bdr_attribute_sets.attr_sets, tmp.bdr_attribute_sets.attr_sets);
   ResetLazyData();
}

void Mesh::SetNURBSCoreVertices()
{
   Vector x;
   IsoparametricTransformation T;
   for (int e = 0; e < GetNE(); e++)
   {
      GetElementTransformation(e, &T);
      const IntegrationRule &vr =
         *Geometries.GetVertices(GetElementBaseGeometry(e));
      const int *v = elements[e]->GetVertices();
      for (int k = 0; k < vr.GetNPoints(); k++)
      {
         T.Transform(vr.IntPoint(k), x);
         for (int d = 0; d < spaceDim; d++) { vertices[v[k]](d) = x(d); }
      }
   }
}

void Mesh::ConvertToNURBSCore()
{
   MFEM_VERIFY(CanConvertToNURBSCore(), "this NURBS mesh cannot be converted "
               "to the new core");

   nurbs::LegacyNURBS L;
   nurbs::TranslateLegacyNURBSMesh(*this, L);
   const int sdim = L.vdim;

   // Drop the old Nodes, and with them the old NURBSExtension.
   if (own_nodes) { delete Nodes; }
   Nodes = nullptr;
   own_nodes = 1;
   DestroyNURBSCore();

   nurbs_core = L.mext.release();
   nurbs_geom = new nurbs::SpaceSpec(L.nodes);
   spaceDim = sdim;
   BuildNURBSCoreTopology();
   // spaces built on the old-core mesh are invalid now
   last_operation = Mesh::NONE;
   sequence++;

   const int q = nurbs_geom->MaxDegree();
   auto *wfec = new NURBSFECollection(q);
   auto *wsext = new nurbs::SpaceExtension(*nurbs_core, *nurbs_geom, false);
   nurbs_weights = new GridFunction(new FiniteElementSpace(this, wsext, wfec));
   nurbs_weights->MakeOwner(wfec);

   auto *nfec = new NURBSFECollection(q);
   auto *nsext = new nurbs::SpaceExtension(*nurbs_core, *nurbs_geom, true);
   Nodes = new GridFunction(new FiniteElementSpace(this, nsext, nfec, sdim,
                                                   Ordering::byVDIM));
   Nodes->MakeOwner(nfec);
   own_nodes = 1;

   const FiniteElementSpace &nfes = *Nodes->FESpace();
   for (int p = 0; p < nurbs_core->NumPatches(); p++)
   {
      const Array<int> &map = nsext->PatchDofMap(p);
      const int n = map.Size();
      const Vector &net = L.nets[p];
      MFEM_VERIFY(net.Size() == (sdim + 1)*n, "internal error: net size");
      for (int t = 0; t < n; t++)
      {
         for (int c = 0; c < sdim; c++)
         {
            (*Nodes)(nfes.DofToVDof(map[t], c)) = net(c*n + t);
         }
         (*nurbs_weights)(map[t]) = net(sdim*n + t);
      }
   }

   SetNURBSCoreVertices();
   NodesUpdated();
}

void Mesh::NURBSCoreUniformRefinement(int rf)
{
   MFEM_VERIFY(NURBSCoreNodes(), "the Nodes are not in a new-core NURBS space");

   auto *fine = new nurbs::MeshExtension(*nurbs_core);
   fine->UniformRefinement(rf);
   const nurbs::SpaceSpec fine_geom =
      Nodes->FESpace()->GetNURBSCore()->RefinedSpec(*fine);

   delete nurbs_core_prev;
   nurbs_core_prev = nurbs_core;
   nurbs_core = fine;
   *nurbs_geom = fine_geom;
   BuildNURBSCoreTopology();

   // The spaces transfer their data from the previous mesh extension (an
   // exact knot insertion); the refinement transforms of the elements are
   // not needed.
   last_operation = Mesh::NONE;
   sequence++;

   Nodes->FESpace()->Update();
   Nodes->Update();
   nurbs_weights->FESpace()->Update();
   nurbs_weights->Update();
   NodesUpdated();
   SetNURBSCoreVertices();
}

void Mesh::PrintNURBSCore(std::ostream &os, const std::string &comments) const
{
   MFEM_VERIFY(NURBSCoreNodes(), "the Nodes are not in a new-core NURBS space");
   const nurbs::MeshExtension &mext = *nurbs_core;
   const nurbs::SpaceExtension &sext = *Nodes->FESpace()->GetNURBSCore();
   const Mesh &topo = mext.Topology();
   const int dim = mext.Dimension();

   // Edge -> knot class map (signed: negative if the edge, from its lower to
   // its higher vertex, runs against the class direction).
   const int nedges = (dim == 1) ? topo.GetNE() : topo.GetNEdges();
   Array<int> e_to_k(nedges);
   for (int e = 0; e < nedges; e++)
   {
      const nurbs::ClassDirection cd = mext.EdgeDirection(e);
      e_to_k[e] = cd.reversed ? -1 - cd.kclass : cd.kclass;
   }
   // TODO (v1.2): write the coarse/inserted flags of the breakpoints. For
   // now every breakpoint is written as coarse (see the report).
   topo.PrintTopo(os, e_to_k, 10, comments);

   // The patch format: knot vectors in the patch directions and homogeneous
   // control points, first direction fastest.
   os << "\npatches\n";
   const FiniteElementSpace &nfes = *Nodes->FESpace();
   Nodes->HostRead();
   nurbs_weights->HostRead();
   for (int p = 0; p < mext.NumPatches(); p++)
   {
      os << "\n# patch " << p << "\n\nknotvectors\n" << dim << '\n';
      for (int d = 0; d < dim; d++)
      {
         const nurbs::Knots &k = sext.PatchKnots(p, d);
         os << k.Degree() << ' ' << k.NumBasis();
         for (int i = 0; i < k.Size(); i++) { os << ' ' << k[i]; }
         os << '\n';
      }
      os << "\ndimension\n" << spaceDim << "\n\ncontrolpoints\n";
      const Array<int> &map = sext.PatchDofMap(p);
      for (int t = 0; t < map.Size(); t++)
      {
         for (int c = 0; c < spaceDim; c++)
         {
            os << (*Nodes)(nfes.DofToVDof(map[t], c)) << ' ';
         }
         os << (*nurbs_weights)(map[t]) << '\n';
      }
   }
}

FiniteElementCollection *Mesh::NewNaturalFECollection(int order,
                                                      int btype) const
{
   if (IsAnyNURBS()) { return new NURBSFECollection(order); }
   return new H1_FECollection(order, Dim, btype);
}

} // namespace mfem
