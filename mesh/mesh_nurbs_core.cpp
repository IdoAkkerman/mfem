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

void Mesh::ResetNURBSInterfaceCells() const
{
   delete nurbs_icells;
   nurbs_icells = nullptr;
   nurbs_icell_local.DeleteAll();
   nurbs_el_g2l.DeleteAll();
}

void Mesh::DestroyNURBSCore()
{
   ResetNURBSInterfaceCells();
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

   // the interface cells refer to the elements
   ResetNURBSInterfaceCells();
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
   if (const nurbs::NGonData *ng = mext.GetNGonData())
   {
      // n-gon cells are never split: partition the user cells (ordinary
      // patches and whole n-gon cells)
      const Mesh &cells = ng->Cells();
      const int nc = cells.GetNE();
      MFEM_VERIFY(nparts <= nc, "a NURBS mesh with n-gon cells has " << nc
                  << " cells and cannot be split into " << nparts << " parts "
                  "(an n-gon cell is never split)");
      Array<int> cpart(nc);
      if (nparts == 1) { cpart = 0; }
      else
      {
         Mesh ctopo(cells);
         int *cp = ctopo.GeneratePartitioning(nparts, part_method);
         for (int c = 0; c < nc; c++) { cpart[c] = cp[c]; }
         delete [] cp;
      }
      int *part = new int[GetNE()];
      for (int e = 0; e < GetNE(); e++)
      {
         int ijk[3];
         part[e] = cpart[ng->PatchCell(mext.GetElementPatch(e, ijk))];
      }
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
   const bool ngon = (nurbs_ngon_read != nullptr);
   if (ngon)
   {
      // a v1.3 file: the n-gon cells of the expanded topology (checked
      // against it in SetNGonData)
      L.mext->SetNGonData(new nurbs::NGonData(*nurbs_ngon_read));
      nurbs_ngon_read.reset();
   }
   SetNURBSCore(L.mext.release(), L.nodes, L.vdim, L.nets);
   if (ngon)
   {
      // the control points must lie in the smooth space (decision 6)
      const real_t err = NURBSNGonGeometryError();
      MFEM_VERIFY(err <= 1e-10, "NURBS mesh v1.3: the control points are not "
                  "in the smooth space of the n-gon cells (|PRx - x|/|x| = "
                  << err << ")");
      const std::string note = NURBSDGFallbackNote();
      if (!note.empty()) { mfem::out << note << '\n'; }
   }
}

void Mesh::SetNURBSCore(nurbs::MeshExtension *mext,
                        const nurbs::SpaceSpec &geom, int sdim,
                        const std::vector<Vector> &nets)
{
   // Drop the old Nodes, and with them the old NURBSExtension.
   if (own_nodes) { delete Nodes; }
   Nodes = nullptr;
   own_nodes = 1;
   DestroyNURBSCore();

   nurbs_core = mext;
   nurbs_geom = new nurbs::SpaceSpec(geom);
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
      const Vector &net = nets[p];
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

bool Mesh::HasNURBSNGons() const
{
   return nurbs_core && nurbs_core->GetNGonData();
}

std::string Mesh::NURBSDGFallbackNote() const
{
   return HasNURBSNGons() ? nurbs_core->GetNGonData()->DGFallbackNote() :
          std::string();
}

real_t Mesh::NURBSNGonGeometryError() const
{
   MFEM_VERIFY(HasNURBSNGons() && NURBSCoreNodes(), "not a NURBS mesh with "
               "n-gon cells");
   // the DG mode: no smooth space, the geometry is in the space trivially
   if (!nurbs_core->GetNGonData()->NeedsSmoothSpace()) { return 0.0; }
   const FiniteElementSpace &nfes = *Nodes->FESpace();
   const FiniteElementSpace &wfes = *nurbs_weights->FESpace();
   const SparseMatrix *P = nfes.GetConformingProlongation();
   const SparseMatrix *R = nfes.GetConformingRestriction();
   const SparseMatrix *Pw = wfes.GetConformingProlongation();
   const SparseMatrix *Rw = wfes.GetConformingRestriction();
   MFEM_VERIFY(P && R && Pw && Rw, "internal error: no smooth prolongation");
   real_t err = 0.0;
   auto Check = [&](const SparseMatrix &Pm, const SparseMatrix &Rm,
                    const Vector &x)
   {
      Vector t(Rm.Height()), y(x.Size());
      Rm.Mult(x, t);
      Pm.Mult(t, y);
      y -= x;
      const real_t s = std::max(x.Normlinf(), real_t(1e-300));
      err = std::max(err, y.Normlinf()/s);
   };
   Nodes->HostRead();
   nurbs_weights->HostRead();
   Check(*P, *R, *Nodes);
   Check(*Pw, *Rw, *nurbs_weights);
   return err;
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

void Mesh::InsertNURBSBreakpoints(int kclass, const Vector &values)
{
   MFEM_VERIFY(NURBSCoreNodes(), "the Nodes are not in a new-core NURBS space");
#ifdef MFEM_USE_MPI
   MFEM_VERIFY(!dynamic_cast<const ParMesh*>(this), "InsertNURBSBreakpoints: "
               "serial meshes only");
#endif
   auto *fine = new nurbs::MeshExtension(*nurbs_core);
   fine->InsertBreakpoints(kclass, values);
   fine->Finalize();
   const nurbs::SpaceSpec fine_geom =
      Nodes->FESpace()->GetNURBSCore()->RefinedSpec(*fine);

   delete nurbs_core_prev;
   nurbs_core_prev = nurbs_core;
   nurbs_core = fine;
   *nurbs_geom = fine_geom;
   BuildNURBSCoreTopology();
   last_operation = Mesh::NONE;
   sequence++;

   Nodes->FESpace()->Update();
   Nodes->Update();
   nurbs_weights->FESpace()->Update();
   nurbs_weights->Update();
   NodesUpdated();
   SetNURBSCoreVertices();
}

void Mesh::DetachNURBSInterfaces()
{
   MFEM_VERIFY(HasNURBSCore(), "not a NURBS mesh on the new core");
   const Mesh &topo = nurbs_core->Topology();
   Array<int> faces;
   for (int f = 0; f < topo.GetNumFaces(); f++)
   {
      int e1, e2;
      topo.GetFaceElements(f, &e1, &e2);
      if (e2 >= 0) { faces.Append(f); }
   }
   DetachNURBSInterfaces(faces);
}

void Mesh::DetachNURBSInterfaces(const Array<int> &faces)
{
   // Stopgap (nurbs-dg/IMPLEMENTATION.md): in an H1 problem, a detached
   // interface is DG-coupled because its two sides cannot be matched. That
   // is not the desired result; conforming coupling there needs further
   // research.
   MFEM_VERIFY(NURBSCoreNodes(), "the Nodes are not in a new-core NURBS space");
#ifdef MFEM_USE_MPI
   MFEM_VERIFY(!dynamic_cast<const ParMesh*>(this), "DetachNURBSInterfaces: "
               "serial meshes only; detach before building the ParMesh");
#endif
   const nurbs::MeshExtension &old = *nurbs_core;
   Array<int> det;
   old.GetDetachedFaces(det);
   det.Append(faces);
   det.Sort();
   det.Unique();

   // N-gon meshes (ngon/IMPLEMENTATION.md): detaching every interior face is
   // the DG mode (the n-gon cells are forgotten, all composite interfaces
   // become DG). Otherwise only faces between ordinary patches can be
   // detached; the n-gon cells and their cuts stay.
   std::unique_ptr<nurbs::NGonData> ngon;
   if (const nurbs::NGonData *ng = old.GetNGonData())
   {
      ngon.reset(new nurbs::NGonData(*ng));
      const Mesh &topo = old.Topology();
      int ninterior = 0;
      for (int f = 0; f < topo.GetNumFaces(); f++)
      {
         int e1, e2;
         topo.GetFaceElements(f, &e1, &e2);
         if (e2 >= 0) { ninterior++; }
      }
      if (det.Size() == ninterior) { ngon->MakeDG(); }
      else
      {
         for (int f : det)
         {
            int e1, e2;
            topo.GetFaceElements(f, &e1, &e2);
            MFEM_VERIFY(ng->PatchNGon(e1) < 0 && ng->PatchNGon(e2) < 0,
                        "DetachNURBSInterfaces: face " << f << " belongs to "
                        "an n-gon cell; on a mesh with n-gon cells detach "
                        "either faces between ordinary patches only or all "
                        "faces (the DG mode)");
         }
      }
   }
   auto *mext = new nurbs::MeshExtension(old.Topology(), &det);

   // Every new class lies in one old class: breakpoints and the geometry's
   // degree and multiplicities from there, reversed if the directions differ.
   const int dim = mext->Dimension();
   nurbs::SpaceSpec geom;
   geom.cls.resize(mext->NumClasses());
   Array<bool> done(mext->NumClasses());
   done = false;
   for (int p = 0; p < mext->NumPatches(); p++)
   {
      for (int d = 0; d < dim; d++)
      {
         const nurbs::ClassDirection cn = mext->PatchDirection(p, d);
         const nurbs::ClassDirection co = old.PatchDirection(p, d);
         if (done[cn.kclass]) { continue; }
         done[cn.kclass] = true;
         const bool rev = (cn.reversed != co.reversed);
         const nurbs::Breakpoints &bo = old.GetBreakpoints(co.kclass);
         const nurbs::ClassSpace &so = nurbs_geom->cls[co.kclass];
         nurbs::Breakpoints bn;
         nurbs::ClassSpace sn;
         const int n = bo.NumValues();
         bn.values.SetSize(n);
         bn.inserted.SetSize(n);
         sn.degree = so.degree;
         sn.mult.SetSize(n);
         const real_t a = bo.values(0) + bo.values(n - 1);
         for (int i = 0; i < n; i++)
         {
            const int j = rev ? n - 1 - i : i;
            bn.values(i) = rev ? a - bo.values(j) : bo.values(j);
            bn.inserted[i] = bo.inserted[j];
            sn.mult[i] = so.mult[j];
         }
         mext->SetBreakpoints(cn.kclass, bn);
         geom.cls[cn.kclass] = sn;
      }
   }
   mext->Finalize();
   mext->SetNGonData(ngon.release());
   ReplaceNURBSCoreKeepGeometry(mext, geom);
}

void Mesh::ReplaceNURBSCoreKeepGeometry(nurbs::MeshExtension *mext,
                                        const nurbs::SpaceSpec &geom)
{
   // keep the old data until it is copied
   nurbs::MeshExtension *old_core = nurbs_core;
   GridFunction *old_nodes = Nodes, *old_weights = nurbs_weights;
   const int old_own_nodes = own_nodes;

   nurbs_core = mext;
   *nurbs_geom = geom;
   delete nurbs_core_prev;
   nurbs_core_prev = nullptr;
   BuildNURBSCoreTopology();
   last_operation = Mesh::NONE;
   sequence++;

   const int q = nurbs_geom->MaxDegree();
   const int sdim = spaceDim;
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

   // both numberings list the same tensor coefficients per patch
   const FiniteElementSpace &ofes = *old_nodes->FESpace();
   const FiniteElementSpace &nfes = *Nodes->FESpace();
   const nurbs::SpaceExtension &osext = *ofes.GetNURBSCore();
   old_nodes->HostRead();
   old_weights->HostRead();
   for (int p = 0; p < nurbs_core->NumPatches(); p++)
   {
      const Array<int> &omap = osext.PatchDofMap(p);
      const Array<int> &nmap = nsext->PatchDofMap(p);
      MFEM_VERIFY(omap.Size() == nmap.Size(), "internal error: patch size");
      for (int t = 0; t < nmap.Size(); t++)
      {
         for (int c = 0; c < sdim; c++)
         {
            (*Nodes)(nfes.DofToVDof(nmap[t], c)) =
               (*old_nodes)(ofes.DofToVDof(omap[t], c));
         }
         (*nurbs_weights)(nmap[t]) = (*old_weights)(omap[t]);
      }
   }
   if (old_own_nodes) { delete old_nodes; }
   delete old_weights;
   delete old_core;

   SetNURBSCoreVertices();
   NodesUpdated();
}

void Mesh::ElevateNURBSGeometry(const Array<int> &degrees)
{
   MFEM_VERIFY(NURBSCoreNodes(), "the Nodes are not in a new-core NURBS space");
#ifdef MFEM_USE_MPI
   MFEM_VERIFY(!dynamic_cast<const ParMesh*>(this), "ElevateNURBSGeometry: "
               "serial meshes only");
#endif
   const nurbs::MeshExtension &mext = *nurbs_core;
   MFEM_VERIFY(degrees.Size() == mext.NumClasses(), "ElevateNURBSGeometry: "
               "one degree per knot class is needed");
   for (int c = 0; c < mext.NumClasses(); c++)
   {
      MFEM_VERIFY(degrees[c] >= nurbs_geom->cls[c].degree,
                  "ElevateNURBSGeometry: the degree cannot be lowered");
   }
   const nurbs::SpaceSpec geom =
      nurbs::SpaceExtension::GeometryRespectingSpec(mext, *nurbs_geom,
                                                    degrees);
   GridFunction *old_nodes = Nodes, *old_weights = nurbs_weights;
   const int old_own_nodes = own_nodes;
   *nurbs_geom = geom;
   // spaces built before are invalid (the new spaces see the new sequence)
   sequence++;

   const int q = nurbs_geom->MaxDegree();
   const int sdim = spaceDim;
   auto *wfec = new NURBSFECollection(q);
   auto *wsext = new nurbs::SpaceExtension(mext, *nurbs_geom, false);
   nurbs_weights = new GridFunction(new FiniteElementSpace(this, wsext, wfec));
   nurbs_weights->MakeOwner(wfec);
   auto *nfec = new NURBSFECollection(q);
   auto *nsext = new nurbs::SpaceExtension(mext, *nurbs_geom, true);
   Nodes = new GridFunction(new FiniteElementSpace(this, nsext, nfec, sdim,
                                                   Ordering::byVDIM));
   Nodes->MakeOwner(nfec);
   own_nodes = 1;

   // exact: geometry-respecting elevation of the homogeneous coordinates
   nurbs::TransferOperator TN(*old_nodes->FESpace()->GetNURBSCore(), *nsext,
                              sdim, Ordering::byVDIM);
   TN.Mult(*old_nodes, *Nodes);
   nurbs::TransferOperator TW(*old_weights->FESpace()->GetNURBSCore(), *wsext,
                              1, Ordering::byNODES);
   TW.Mult(*old_weights, *nurbs_weights);
   if (old_own_nodes) { delete old_nodes; }
   delete old_weights;
   ResetNURBSInterfaceCells();
   SetNURBSCoreVertices();
   NodesUpdated();
}

void Mesh::GetNURBSCoreTraceTransformation(int e,
                                           IsoparametricTransformation &loc,
                                           Geometry::Type fgeom,
                                           IsoparametricTransformation &FTr) const
{
   IsoparametricTransformation T;
   GetElementTransformation(e, &T);
   GetNURBSCoreTraceTransformation(T, Nodes->FESpace()->GetFE(e)->GetOrder(),
                                   loc, fgeom, FTr);
}

void Mesh::GetNURBSCoreTraceTransformation(IsoparametricTransformation &T,
                                           int order,
                                           IsoparametricTransformation &loc,
                                           Geometry::Type fgeom,
                                           IsoparametricTransformation &FTr) const
{
   const FiniteElement &tfe = nurbs::TraceElement(fgeom, order);
   const IntegrationRule &nodes = tfe.GetNodes();
   const int n = nodes.GetNPoints();
   DenseMatrix &pm = FTr.GetPointMat();
   pm.SetSize(spaceDim, n);
   Vector w(n), x(spaceDim), xr(Dim);
   IntegrationPoint eip;
   for (int j = 0; j < n; j++)
   {
      loc.Transform(nodes.IntPoint(j), xr);
      eip.Set(xr.GetData(), Dim);
      T.SetIntPoint(&eip);
      T.Transform(eip, x);
      w(j) = T.RationalWeight();
      pm.SetCol(j, x);
   }
   FTr.SetFE(&tfe);
   if (fgeom == Geometry::POINT) { FTr.ClearWeights(); }
   else { FTr.SetWeights(w); }
}

const nurbs::InterfaceCells *Mesh::GetNURBSInterfaceCells() const
{
   if (!nurbs_core || !nurbs_core->HasDGInterfaces()) { return nullptr; }
   if (!nurbs_icells)
   {
      nurbs_icells = new nurbs::InterfaceCells(*nurbs_core);
      // the cells with both elements here; in a ParMesh, the local elements
      nurbs_icell_local.SetSize(0);
      nurbs_el_g2l.SetSize(0);
      if (nurbs_el_map.Size() > 0 || nurbs_elem_rank.Size() > 0)
      {
         nurbs_el_g2l.SetSize(nurbs_core->GetNE());
         nurbs_el_g2l = -1;
         for (int e = 0; e < nurbs_el_map.Size(); e++)
         {
            nurbs_el_g2l[nurbs_el_map[e]] = e;
         }
      }
      for (int i = 0; i < nurbs_icells->Size(); i++)
      {
         const nurbs::InterfaceCell &c = nurbs_icells->Cell(i);
         if (nurbs_el_g2l.Size() == 0 ||
             (nurbs_el_g2l[c.elem[0]] >= 0 && nurbs_el_g2l[c.elem[1]] >= 0))
         {
            nurbs_icell_local.Append(i);
         }
      }
      if (Nodes && NURBSCoreNodes())
      {
         // the two sides must describe the same interface
         Vector bmin, bmax;
         const_cast<Mesh*>(this)->GetBoundingBox(bmin, bmax, 1);
         bmax -= bmin;
         const real_t gap = NURBSInterfaceGap();
         if (gap > 1e-10*bmax.Normlinf())
         {
            MFEM_WARNING("the two sides of the detached NURBS interfaces do "
                         "not coincide: the largest gap is " << gap);
         }
      }
   }
   return nurbs_icells;
}

int Mesh::GetNumNURBSInterfaceFaces() const
{
   return GetNURBSInterfaceCells() ? nurbs_icell_local.Size() : 0;
}

FaceElementTransformations *Mesh::GetNURBSInterfaceFaceTransformations(int i)
{
   GetNURBSInterfaceFaceTransformations(i, FaceElemTr, Transformation,
                                        Transformation2);
   return &FaceElemTr;
}

void Mesh::GetNURBSInterfaceFaceTransformations(
   int i, FaceElementTransformations &FElTr,
   IsoparametricTransformation &ElTr1,
   IsoparametricTransformation &ElTr2) const
{
   const nurbs::InterfaceCells *ic = GetNURBSInterfaceCells();
   MFEM_VERIFY(ic && 0 <= i && i < nurbs_icell_local.Size(),
               "invalid interface cell " << i);
   const int cell = nurbs_icell_local[i];
   const nurbs::InterfaceCell &c = ic->Cell(cell);
   const int e1 = nurbs_el_g2l.Size() ? nurbs_el_g2l[c.elem[0]] : c.elem[0];
   const int e2 = nurbs_el_g2l.Size() ? nurbs_el_g2l[c.elem[1]] : c.elem[1];
   GetElementTransformation(e1, &ElTr1);
   GetElementTransformation(e2, &ElTr2);
   SetNURBSInterfaceCellTransformations(cell, e1, e2, ElTr1, ElTr2, FElTr);
}

void Mesh::SetNURBSInterfaceCellTransformations(
   int cell, int e1, int e2, IsoparametricTransformation &T1,
   IsoparametricTransformation &T2, FaceElementTransformations &FElTr) const
{
   const nurbs::InterfaceCells &ic = *nurbs_icells;
   const Geometry::Type fg = ic.FaceGeometry();
   const Element::Type ft = Element::TypeFromGeometry(fg);

   FElTr.SetConfigurationMask(0);
   FElTr.Elem1No = e1;
   FElTr.Elem2No = e2;
   FElTr.Elem1 = &T1;
   FElTr.Elem2 = &T2;
   IsoparametricTransformation *L[2] = {&FElTr.Loc1.Transf,
                                        &FElTr.Loc2.Transf
                                       };
   for (int s = 0; s < 2; s++)
   {
      L[s]->Reset();
      L[s]->SetFE(GetTransformationFEforElementType(ft));
      ic.GetCorners(cell, s, L[s]->GetPointMat());
   }
   // the degree of the geometry on side 0 (its point matrix has one column
   // per geometry DOF of the element)
   GetNURBSCoreTraceTransformation(T1, T1.GetFE()->GetOrder(), *L[0], fg,
                                   FElTr);
   FElTr.Attribute = 1;
   FElTr.ElementNo = -1;
   FElTr.ElementType = ElementTransformation::FACE;
   FElTr.mesh = this;
   FElTr.Reset();
   FElTr.SetConfigurationMask(31);
}

real_t Mesh::NURBSInterfaceCellGap(FaceElementTransformations &FT,
                                   int order) const
{
   const FiniteElement &tfe =
      nurbs::TraceElement(nurbs_icells->FaceGeometry(), order + 1);
   const IntegrationRule &ir = tfe.GetNodes();
   Vector x1(spaceDim), x2(spaceDim);
   real_t gap = 0.0;
   for (int j = 0; j < ir.GetNPoints(); j++)
   {
      IntegrationPoint e1, e2;
      FT.Loc1.Transform(ir.IntPoint(j), e1);
      FT.Loc2.Transform(ir.IntPoint(j), e2);
      FT.Elem1->Transform(e1, x1);
      FT.Elem2->Transform(e2, x2);
      x1 -= x2;
      gap = std::max(gap, x1.Normlinf());
   }
   return gap;
}

real_t Mesh::NURBSInterfaceGap(int order) const
{
   if (!GetNURBSInterfaceCells()) { return 0.0; }
   FaceElementTransformations FT;
   IsoparametricTransformation T1, T2;
   real_t gap = 0.0;
   for (int i = 0; i < nurbs_icell_local.Size(); i++)
   {
      GetNURBSInterfaceFaceTransformations(i, FT, T1, T2);
      gap = std::max(gap, NURBSInterfaceCellGap(FT, order));
   }
   return gap;
}

void Mesh::MergeNGonFileKnotVectors(Array<int> &e_to_k) const
{
   // In 3D, an edge of the expanded topology can be shared by two patches on
   // the two sides of a crack (composite interface) that are not connected
   // through faces, e.g. the vertical edges of an extruded n-gon next to a
   // hexahedron: the edge has two copies, in two knot classes. The file has
   // one knot vector per topology edge, so such classes share one file knot
   // vector; they must have the same knots. (The reader derives the classes
   // from the topology again, and their knots from the patches.)
   const nurbs::MeshExtension &mext = *nurbs_core;
   const nurbs::SpaceExtension &sext = *Nodes->FESpace()->GetNURBSCore();
   const Mesh &topo = mext.Topology();
   const int nc = mext.NumClasses();
   std::vector<int> par(nc), flip(nc, 0);
   for (int c = 0; c < nc; c++) { par[c] = c; }
   auto Find = [&](int x, int &f)
   {
      f = 0;
      while (par[x] != x) { f ^= flip[x]; x = par[x]; }
      return x;
   };
   // per class: its knots in the class direction
   std::vector<nurbs::Knots> ck(nc);
   std::vector<bool> have(nc, false);
   // per topology edge: (class, edge runs against the class direction)
   std::vector<std::pair<int, int>> first(topo.GetNEdges(), {-1, 0});
   Array<int> v, edges, ori;
   for (int p = 0; p < mext.NumPatches(); p++)
   {
      const Element *el = topo.GetElement(p);
      const Geometry::Type g = el->GetGeometryType();
      const IntegrationRule &rv = *Geometries.GetVertices(g);
      topo.GetElementVertices(p, v);
      topo.GetElementEdges(p, edges, ori);
      for (int le = 0; le < edges.Size(); le++)
      {
         const int *ev = el->GetEdgeVertices(le);
         const IntegrationPoint &a = rv.IntPoint(ev[0]), &b = rv.IntPoint(ev[1]);
         const real_t da[3] = {b.x - a.x, b.y - a.y, b.z - a.z};
         int d = 0;
         for (int k = 1; k < 3; k++)
         {
            if (std::abs(da[k]) > std::abs(da[d])) { d = k; }
         }
         // the patch direction from the edge's lower to its higher vertex
         const bool lo_first = (v[ev[0]] < v[ev[1]]);
         const int against_patch = ((da[d] > 0) != lo_first) ? 1 : 0;
         const nurbs::ClassDirection cd = mext.PatchDirection(p, d);
         const int rel = against_patch ^ (cd.reversed ? 1 : 0);
         if (!have[cd.kclass])
         {
            const nurbs::Knots k = sext.PatchKnots(p, d);
            ck[cd.kclass] = cd.reversed ? k.Reversed() : k;
            have[cd.kclass] = true;
         }
         const int e = edges[le];
         if (first[e].first < 0) { first[e] = {cd.kclass, rel}; continue; }
         if (first[e].first == cd.kclass) { continue; }
         // b's direction = a's ^ (rel_a ^ rel_b)
         const int ca = first[e].first, cb = cd.kclass;
         const int r = first[e].second ^ rel;
         int fa, fb;
         const int ra = Find(ca, fa), rb = Find(cb, fb);
         if (ra == rb)
         {
            MFEM_VERIFY((fa ^ fb) == r, "the knot classes sharing a topology "
                        "edge have inconsistent directions; cannot write "
                        "the mesh");
            continue;
         }
         nurbs::VerifyKnotMatch(ck[ca], 1, ck[cb], r ? -1 : 1, "knot classes "
                                "sharing a topology edge (writing an n-gon "
                                "NURBS mesh)");
         const int lo = std::min(ra, rb), hi = std::max(ra, rb);
         par[hi] = lo;
         flip[hi] = fa ^ fb ^ r;
      }
   }
   // file knot vectors: the roots, numbered in class order
   std::vector<int> num(nc, -1);
   int n = 0;
   for (int c = 0; c < nc; c++)
   {
      int f;
      if (Find(c, f) == c) { num[c] = n++; }
   }
   for (int e = 0; e < e_to_k.Size(); e++)
   {
      const int k = (e_to_k[e] < 0) ? -1 - e_to_k[e] : e_to_k[e];
      int f;
      const int r = Find(k, f);
      const bool rev = (e_to_k[e] < 0) != (f != 0);
      e_to_k[e] = rev ? -1 - num[r] : num[r];
   }
}

void Mesh::PrintNURBSCore(std::ostream &os, const std::string &comments) const
{
   MFEM_VERIFY(NURBSCoreNodes(), "the Nodes are not in a new-core NURBS space");
   const nurbs::MeshExtension &mext = *nurbs_core;
   MFEM_VERIFY(!mext.HasDetachedFaces(), "writing a NURBS mesh with detached "
               "interfaces is not supported (the file format has one knot "
               "vector per topology edge)");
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
   topo.GetEdgeVertexTable(); // built on demand (owned by topo)
   const nurbs::NGonData *ngon = mext.GetNGonData();
   if (ngon && dim == 3) { MergeNGonFileKnotVectors(e_to_k); }
   const bool v12 = mext.HasInsertedBreakpoints() || ngon;
   topo.PrintTopo(os, e_to_k, ngon ? 13 : (v12 ? 12 : 11), comments);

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
   // v1.3: the n-gon cells, after the v1.2 sections
   if (ngon) { ngon->Print(os); }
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
