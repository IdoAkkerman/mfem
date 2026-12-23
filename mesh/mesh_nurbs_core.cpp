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

#include <algorithm>
#include <array>
#include <sstream>
#include <vector>

#include "mesh_headers.hpp"
#include "../fem/fem.hpp"
#include "nurbs/legacy.hpp"
#include "../general/text.hpp"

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

void Mesh::MakeNURBSCoreTopology(const nurbs::MeshExtension &mext, int sdim,
                                 Mesh &topo)
{
   Array<Element*> el, bel;
   mext.GetElementTopo(el);
   mext.GetBdrElementTopo(bel);

   topo.InitMesh(mext.Dimension(), sdim, mext.GetNV(), el.Size(), bel.Size());
   const real_t zero[3] = {0.0, 0.0, 0.0};
   for (int v = 0; v < mext.GetNV(); v++) { topo.AddVertex(zero); }
   for (Element *e : el) { topo.AddElement(e); }
   for (Element *e : bel) { topo.AddBdrElement(e); }
   topo.FinalizeTopology(false);
}

void Mesh::BuildNURBSCoreTopology()
{
   Mesh tmp;
   MakeNURBSCoreTopology(*nurbs_core, spaceDim, tmp);

   // Take the new topology; keep the names of the attribute sets.
   Swap(tmp, false);
   mfem::Swap(attribute_sets.attr_sets, tmp.attribute_sets.attr_sets);
   mfem::Swap(bdr_attribute_sets.attr_sets, tmp.bdr_attribute_sets.attr_sets);
   ResetLazyData();
}

int *Mesh::GenerateNURBSCorePartitioning(int nparts, int part_method) const
{
   MFEM_VERIFY(HasNURBSCore(), "not a NURBS mesh on the new core");
   const nurbs::MeshExtension &mext = *nurbs_core;
   const int np = mext.NumPatches();
   MFEM_VERIFY(nparts >= 1, "invalid number of parts " << nparts);
   if (nparts > GetNE())
   {
      // one element (span) per part, the remaining parts are empty
      int *part = new int[GetNE()];
      for (int e = 0; e < GetNE(); e++) { part[e] = e; }
      return part;
   }
   if (np < nparts) { return GenerateNURBSCoreBoxPartitioning(nparts); }
   Array<int> ppart(np);
   if (nparts == 1) { ppart = 0; }
   else
   {
      Mesh ptopo(mext.Topology());
      int *pp = ptopo.GeneratePartitioning(nparts, part_method);
      for (int p = 0; p < np; p++) { ppart[p] = pp[p]; }
      delete [] pp;
   }
   int *part = new int[GetNE()];
   for (int e = 0; e < GetNE(); e++)
   {
      int ijk[3];
      part[e] = ppart[mext.GetElementPatch(e, ijk)];
   }
   return part;
}

/// Split the box [lo, hi) of spans into @a k boxes by recursive bisection
/// (each cut across the longest direction, the parts divided in proportion
/// to the elements on each side), numbered from @a first; @a part_of_span
/// gets the part of each span (direction 0 fastest, sizes @a n).
static void SplitBox(int dim, const int n[3], const int lo[3], const int hi[3],
                     int k, int first, Array<int> &part_of_span)
{
   int len[3] = {1, 1, 1}, ne = 1;
   for (int d = 0; d < dim; d++) { len[d] = hi[d] - lo[d]; ne *= len[d]; }
   MFEM_VERIFY(1 <= k && k <= ne, "internal error: box partitioning");
   if (k == 1)
   {
      for (int z = lo[2]; z < (dim > 2 ? hi[2] : 1); z++)
      {
         for (int y = lo[1]; y < (dim > 1 ? hi[1] : 1); y++)
         {
            for (int x = lo[0]; x < hi[0]; x++)
            {
               part_of_span[x + n[0]*(y + n[1]*z)] = first;
            }
         }
      }
      return;
   }
   int d = 0;
   for (int e = 1; e < dim; e++) { if (len[e] > len[d]) { d = e; } }
   const int o = ne/len[d]; // elements per span in direction d
   const int k1 = k/2;
   const int c = std::min(len[d] - 1,
                          std::max(1, int(std::lround(real_t(len[d])*k1/k))));
   // parts of the left side: in proportion, every box non-empty
   const int kl = std::min(std::min(k - 1, c*o),
                           std::max(std::max(1, k - (len[d] - c)*o),
                                    int(std::lround(real_t(k)*c/len[d]))));
   int mid_hi[3] = {hi[0], hi[1], hi[2]}, mid_lo[3] = {lo[0], lo[1], lo[2]};
   mid_hi[d] = lo[d] + c;
   mid_lo[d] = lo[d] + c;
   SplitBox(dim, n, lo, mid_hi, kl, first, part_of_span);
   SplitBox(dim, n, mid_lo, hi, k - kl, first + kl, part_of_span);
}

int *Mesh::GenerateNURBSCoreBoxPartitioning(int nparts) const
{
   // Parts per patch in proportion to the elements (at least one, at most
   // the elements of the patch, largest remainders first); each patch is
   // then split into boxes of knot spans by recursive bisection.
   const nurbs::MeshExtension &mext = *nurbs_core;
   const int np = mext.NumPatches(), dim = mext.Dimension();
   const int NE = GetNE();
   MFEM_VERIFY(nparts >= np && nparts <= NE, "box partitioning: "
               << nparts << " parts for " << np << " patches and " << NE
               << " elements");
   Array<int> ne(np), k(np);
   std::vector<std::pair<real_t, int>> rem;
   int assigned = 0;
   for (int p = 0; p < np; p++)
   {
      ne[p] = 1;
      for (int d = 0; d < dim; d++) { ne[p] *= mext.PatchSpans(p, d); }
      const real_t share = real_t(nparts)*ne[p]/NE;
      k[p] = std::max(1, std::min(ne[p], int(share)));
      assigned += k[p];
      rem.push_back({share - k[p], p});
   }
   std::sort(rem.begin(), rem.end(),
             [](const std::pair<real_t, int> &x, const std::pair<real_t, int> &y)
   { return x.first > y.first || (x.first == y.first && x.second < y.second); });
   while (assigned < nparts)
   {
      for (auto &r : rem)
      {
         if (assigned < nparts && k[r.second] < ne[r.second])
         {
            k[r.second]++;
            assigned++;
         }
      }
   }
   while (assigned > nparts)
   {
      for (auto it = rem.rbegin(); it != rem.rend(); ++it)
      {
         if (assigned > nparts && k[it->second] > 1)
         {
            k[it->second]--;
            assigned--;
         }
      }
   }

   int *part = new int[NE];
   int first = 0;
   for (int p = 0; p < np; p++)
   {
      int n[3] = {1, 1, 1}, lo[3] = {0, 0, 0};
      for (int d = 0; d < dim; d++) { n[d] = mext.PatchSpans(p, d); }
      Array<int> part_of_span(ne[p]);
      SplitBox(dim, n, lo, n, k[p], first, part_of_span);
      const int e0 = mext.PatchElementOffset(p);
      for (int l = 0; l < ne[p]; l++) { part[e0 + l] = part_of_span[l]; }
      first += k[p];
   }
   MFEM_VERIFY(first == nparts, "internal error: box partitioning");
   return part;
}

bool Mesh::NURBSCorePartitioningIsPatchwise(const int *part) const
{
   MFEM_VERIFY(HasNURBSCore(), "not a NURBS mesh on the new core");
   const nurbs::MeshExtension &mext = *nurbs_core;
   for (int e = 0; e < GetNE(); e++)
   {
      int ijk[3];
      const int p = mext.GetElementPatch(e, ijk);
      if (part[e] != part[mext.PatchElementOffset(p)]) { return false; }
   }
   return true;
}

Mesh *Mesh::NewOldNURBSCoreCopy() const
{
   std::stringstream ss;
   ss.precision(17);
   Print(ss);
   return new Mesh(ss, 1, 1, true, NURBSCoreType::Old);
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
   nurbs::TranslateLegacyNURBSMesh(*this, L, nurbs_inserted_read.empty() ?
                                   nullptr : &nurbs_inserted_read);
   nurbs_inserted_read.clear();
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
   // v1.1, or v1.2 (v1.1 and a section with the inserted breakpoints) if
   // the mesh has inserted breakpoints
   const bool v12 = mext.HasInsertedBreakpoints();
   topo.PrintTopo(os, e_to_k, v12 ? 12 : 11, comments);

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

   if (v12)
   {
      // per knot class (as derived from the topology above), the inserted
      // breakpoints in the class direction
      os << "\ninserted_breakpoints\n" << mext.NumClasses() << '\n';
      for (int c = 0; c < mext.NumClasses(); c++)
      {
         const nurbs::Breakpoints &b = mext.GetBreakpoints(c);
         int n = 0;
         for (int i = 0; i < b.NumValues(); i++) { n += b.inserted[i]; }
         os << n;
         for (int i = 0; i < b.NumValues(); i++)
         {
            if (b.inserted[i]) { os << ' ' << b.values(i); }
         }
         os << '\n';
      }
   }
}

void Mesh::ReadNURBSInsertedBreakpoints(std::istream &input)
{
   // optional section
   skip_comment_lines(input, '#');
   if (!input.good() || input.peek() != 'i') { return; }
   std::string ident;
   input >> ident;
   MFEM_VERIFY(ident == "inserted_breakpoints", "NURBS mesh v1.2: unknown "
               "section '" << ident << "'");
   int nc;
   input >> nc;
   MFEM_VERIFY(input.good() && nc >= 0, "NURBS mesh v1.2: invalid "
               "'inserted_breakpoints' section");
   nurbs_inserted_read.assign(nc, Vector());
   for (int c = 0; c < nc; c++)
   {
      int n;
      input >> n;
      MFEM_VERIFY(input.good() && n >= 0, "NURBS mesh v1.2: invalid "
                  "'inserted_breakpoints' section");
      nurbs_inserted_read[c].SetSize(n);
      for (int i = 0; i < n; i++) { input >> nurbs_inserted_read[c](i); }
   }
   MFEM_VERIFY(!input.fail(), "NURBS mesh v1.2: invalid "
               "'inserted_breakpoints' section");
}

FiniteElementCollection *Mesh::NewNaturalFECollection(int order,
                                                      int btype) const
{
   if (IsAnyNURBS()) { return new NURBSFECollection(order); }
   return new H1_FECollection(order, Dim, btype);
}

FiniteElementCollection *Mesh::NewNaturalNDFECollection(int order,
                                                        int cb_type,
                                                        int ob_type) const
{
   if (HasNURBSCore())
   {
      MFEM_VERIFY(order >= 1, "NewNaturalNDFECollection: order >= 1");
      return new NURBS_HCurlFECollection(order - 1, Dim);
   }
   return new ND_FECollection(order, Dim, cb_type, ob_type);
}

FiniteElementCollection *Mesh::NewNaturalRTFECollection(int order,
                                                        int cb_type,
                                                        int ob_type) const
{
   if (HasNURBSCore())
   {
      MFEM_VERIFY(order >= 0, "NewNaturalRTFECollection: order >= 0");
      return new NURBS_HDivFECollection(order, Dim);
   }
   return new RT_FECollection(order, Dim, cb_type, ob_type);
}

FiniteElementCollection *Mesh::NewNaturalL2FECollection(int order,
                                                        int btype,
                                                        int map_type) const
{
   if (HasNURBSCore())
   {
      return new NURBS_L2FECollection(order, map_type);
   }
   return new L2_FECollection(order, Dim, btype, map_type);
}

} // namespace mfem
