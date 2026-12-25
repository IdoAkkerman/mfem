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

#include "mesh_ext.hpp"
#include "orientation.hpp"
#include "../mesh.hpp"
#include "../point.hpp"
#include "../segment.hpp"
#include "../quadrilateral.hpp"
#include "../hexahedron.hpp"

#include <algorithm>
#include <cmath>
#include <queue>

namespace mfem
{

namespace nurbs
{

// ---------------------------------------------------------------------------
// MeshExtension

/** A copy of the patch topology @a t in which every boundary patch has the
    vertex order of the local face (2D: edge) of its patch, as the mesh face
    created from that patch has. The boundary elements, which follow the
    boundary patch directions, then have the vertex order of their faces:
    the face transformation (from the boundary element DOFs) agrees with the
    local face transformation of the element (from the face orientation),
    and the face normal points out of the patch. A boundary patch that
    already has this order is unchanged. */
static Mesh *FaceOrientedTopology(const Mesh &t)
{
   const int dim = t.Dimension();
   bool oriented = true;
   for (int b = 0; dim > 1 && b < t.GetNBE() && oriented; b++)
   {
      int el, info;
      t.GetBdrElementAdjacentElement(b, el, info);
      oriented = (info % 64 == 0);
   }
   Mesh *m = new Mesh(t);
   if (oriented) { return m; }

   // Reorder the vertices of the boundary elements in place and finalize the
   // topology again: the edge and face numbering (which follows the edges of
   // the mesh file) is kept, the boundary tables are updated.
   Array<int> ev;
   for (int b = 0; b < m->GetNBE(); b++)
   {
      int el, info;
      t.GetBdrElementAdjacentElement(b, el, info);
      const int lf = info/64;
      t.GetElementVertices(el, ev);
      int *bv = m->GetBdrElement(b)->GetVertices();
      if (dim == 2)
      {
         for (int k = 0; k < 2; k++)
         {
            bv[k] = ev[Geometry::Constants<Geometry::SQUARE>::Edges[lf][k]];
         }
      }
      else
      {
         for (int k = 0; k < 4; k++)
         {
            bv[k] = ev[Geometry::Constants<Geometry::CUBE>::FaceVert[lf][k]];
         }
      }
   }
   m->FinalizeTopology(false);
   for (int b = 0; b < m->GetNBE(); b++)
   {
      int el, info;
      m->GetBdrElementAdjacentElement(b, el, info);
      MFEM_VERIFY(info % 64 == 0, "internal error: boundary orientation");
   }
   return m;
}

MeshExtension::MeshExtension(const Mesh &topology, const Array<int> *det)
   : topo(FaceOrientedTopology(topology))
{
   const int dim = Dimension();
   MFEM_VERIFY(dim >= 1 && dim <= 3, "invalid patch topology dimension");
   for (int p = 0; p < topo->GetNE(); p++)
   {
      const Geometry::Type g = topo->GetElementBaseGeometry(p);
      MFEM_VERIFY(g == Geometry::SEGMENT || g == Geometry::SQUARE ||
                  g == Geometry::CUBE, "NURBS patches must be segments, "
                  "quadrilaterals or hexahedra");
   }
   if (det && det->Size() > 0)
   {
      // Stopgap (nurbs-dg/IMPLEMENTATION.md): in an H1 problem a detached
      // interface is DG-coupled only because the two sides cannot be
      // matched. That is not the desired result; conforming coupling there
      // needs further research.
      detached.assign(topo->GetNumFaces(), false);
      for (int i = 0; i < det->Size(); i++)
      {
         const int f = (*det)[i];
         MFEM_VERIFY(0 <= f && f < topo->GetNumFaces(), "detached face " << f
                     << " is not a face of the patch topology");
         int e1, e2;
         topo->GetFaceElements(f, &e1, &e2);
         MFEM_VERIFY(e2 >= 0, "detached face " << f << " is not an interior "
                     "face of the patch topology");
         detached[f] = true;
      }
   }
   copies.reset(new EntityCopies(*topo, detached));
   DeriveClasses();
   DeriveBdrDirections();
   bp.resize(nclasses);
}

MeshExtension::MeshExtension(const MeshExtension &other)
   : topo(new Mesh(*other.topo)), detached(other.detached),
     copies(new EntityCopies(*topo, detached)), nclasses(other.nclasses),
     edge_dir(other.edge_dir), patch_dir(other.patch_dir),
     bdr_dir(other.bdr_dir), bp(other.bp)
{
   if (other.ngon) { ngon.reset(new NGonData(*other.ngon)); }
   if (other.vertex_numbering) { Finalize(); }
}

void MeshExtension::SetNGonData(NGonData *data)
{
   ngon.reset(data);
   if (ngon) { ngon->FinalizeMaps(NumPatches()); ngon->Verify(*this); }
}

bool MeshExtension::HasDGInterfaces() const
{
   return HasDetachedFaces() || (ngon && ngon->HasDGComposite());
}

bool MeshExtension::HasDetachedFaces() const
{
   for (bool d : detached) { if (d) { return true; } }
   return false;
}

void MeshExtension::GetDetachedFaces(Array<int> &faces) const
{
   faces.SetSize(0);
   for (int f = 0; f < (int) detached.size(); f++)
   {
      if (detached[f]) { faces.Append(f); }
   }
}

MeshExtension::~MeshExtension() { delete topo; }

int MeshExtension::Dimension() const { return topo->Dimension(); }

int MeshExtension::NumPatches() const { return topo->GetNE(); }

int MeshExtension::NumBdrPatches() const { return topo->GetNBE(); }

void MeshExtension::DeriveClasses()
{
   const int dim = Dimension();
   const int np = topo->GetNE();
   patch_dir.assign(np*dim, ClassDirection());
   Array<int> v;

   if (dim == 1)
   {
      // Every patch is its own class, in its own direction.
      nclasses = np;
      edge_dir.assign(np, ClassDirection());
      for (int p = 0; p < np; p++)
      {
         topo->GetElementVertices(p, v);
         // the "edge" of a 1D patch runs from its lower to higher vertex
         edge_dir[p].kclass = p;
         edge_dir[p].reversed = (v[0] > v[1]);
         patch_dir[p].kclass = p;
         patch_dir[p].reversed = false;
      }
      return;
   }

   // For each patch and direction: the parallel local edges, and for each
   // whether the edge (lower to higher vertex) runs against the patch
   // direction. Edges in one patch direction belong to one class.
   // the nodes of the class graph are the edge copies (EntityCopies): across
   // a detached face the classes are linked only where the two sides are
   // connected otherwise
   const EntityCopies &cp = *copies;
   const int ne = cp.NumEdges();
   // adjacency: (edge, other edge, parity) with parity = 1 if the class
   // orientations of the two edges differ
   std::vector<std::vector<std::pair<int, int>>> adj(ne);
   Array<int> edges, ori;
   // per patch, per local edge: (dir, flipped)
   auto LocalEdges = [&](int p, std::vector<int> &dirs,
                         std::vector<int> &flip)
   {
      topo->GetElementVertices(p, v);
      topo->GetElementEdges(p, edges, ori);
      const int nle = edges.Size();
      dirs.resize(nle);
      flip.resize(nle);
      for (int le = 0; le < nle; le++)
      {
         int corners[2];
         if (dim == 2)
         {
            int normal, side, tdir;
            SquareEdgeFrame(le, normal, side, tdir, corners);
            dirs[le] = tdir;
         }
         else
         {
            int dir, odir[2], side[2];
            HexEdgeFrame(le, dir, odir, side, corners);
            dirs[le] = dir;
         }
         // the edge (low to high vertex) runs against the patch direction
         // if the patch's start corner has the higher vertex number
         flip[le] = (v[corners[0]] > v[corners[1]]) ? 1 : 0;
      }
   };

   std::vector<int> dirs, flip;
   for (int p = 0; p < np; p++)
   {
      LocalEdges(p, dirs, flip);
      for (int d = 0; d < dim; d++)
      {
         int first = -1;
         for (int le = 0; le < edges.Size(); le++)
         {
            if (dirs[le] != d) { continue; }
            if (first < 0) { first = le; continue; }
            const int par = flip[le] ^ flip[first];
            const int ef = cp.PatchEdge(p, first), el = cp.PatchEdge(p, le);
            adj[ef].push_back({el, par});
            adj[el].push_back({ef, par});
         }
      }
   }

   // Breadth-first search: the class of each edge and its orientation
   // relative to the class (the class direction is that of its first edge).
   edge_dir.assign(ne, ClassDirection());
   nclasses = 0;
   for (int e0 = 0; e0 < ne; e0++)
   {
      if (edge_dir[e0].kclass >= 0) { continue; }
      edge_dir[e0].kclass = nclasses;
      edge_dir[e0].reversed = false;
      std::queue<int> q;
      q.push(e0);
      while (!q.empty())
      {
         const int e = q.front();
         q.pop();
         for (auto &nb : adj[e])
         {
            const bool rev = edge_dir[e].reversed ^ (nb.second == 1);
            if (edge_dir[nb.first].kclass < 0)
            {
               edge_dir[nb.first].kclass = nclasses;
               edge_dir[nb.first].reversed = rev;
               q.push(nb.first);
            }
            else
            {
               MFEM_VERIFY(edge_dir[nb.first].reversed == rev,
                           "NURBS patch topology: the knot class of edge "
                           << nb.first << " has no consistent direction "
                           "(non-orientable chain of patches)");
            }
         }
      }
      nclasses++;
   }

   for (int p = 0; p < np; p++)
   {
      LocalEdges(p, dirs, flip);
      for (int d = 0; d < dim; d++)
      {
         for (int le = 0; le < edges.Size(); le++)
         {
            if (dirs[le] != d) { continue; }
            ClassDirection &cd = patch_dir[p*dim + d];
            const int ec = cp.PatchEdge(p, le);
            cd.kclass = edge_dir[ec].kclass;
            cd.reversed = edge_dir[ec].reversed ^ (flip[le] == 1);
            break;
         }
      }
   }
}

void MeshExtension::DeriveBdrDirections()
{
   const int dim = Dimension();
   const int nb = topo->GetNBE();
   bdr_dir.assign(nb*(dim - 1), ClassDirection());
   if (dim == 1) { return; }
   Array<int> v, edges, ori;
   const EntityCopies &cp = *copies;
   for (int b = 0; b < nb; b++)
   {
      topo->GetBdrElementVertices(b, v);
      int pa, info;
      topo->GetBdrElementAdjacentElement(b, pa, info);
      if (dim == 2)
      {
         const int e = cp.Edge(topo->GetBdrElementFaceIndex(b), pa);
         ClassDirection &cd = bdr_dir[b];
         cd.kclass = edge_dir[e].kclass;
         cd.reversed = edge_dir[e].reversed ^ (v[0] > v[1]);
      }
      else
      {
         topo->GetBdrElementEdges(b, edges, ori);
         for (int le = 0; le < 4; le++)
         {
            int normal, side, tdir, corners[2];
            SquareEdgeFrame(le, normal, side, tdir, corners);
            if (side != 0) { continue; } // one edge per direction
            ClassDirection &cd = bdr_dir[b*2 + tdir];
            const int ec = cp.Edge(edges[le], pa);
            cd.kclass = edge_dir[ec].kclass;
            cd.reversed = edge_dir[ec].reversed ^
                          (v[corners[0]] > v[corners[1]]);
         }
      }
   }
}

void MeshExtension::SetBreakpoints(int c, const Breakpoints &b)
{
   MFEM_VERIFY(0 <= c && c < nclasses, "invalid knot class " << c);
   MFEM_VERIFY(b.values.Size() >= 2 && b.inserted.Size() == b.values.Size(),
               "invalid breakpoints");
   for (int i = 1; i < b.values.Size(); i++)
   {
      MFEM_VERIFY(b.values(i) > b.values(i-1), "breakpoints must increase");
   }
   MFEM_VERIFY(!b.inserted[0] && !b.inserted.Last(),
               "the end breakpoints are always coarse");
   bp[c] = b;
}

static void ReversedValues(const Vector &in, bool reversed, Vector &out)
{
   const int n = in.Size();
   out.SetSize(n);
   if (!reversed) { out = in; return; }
   const real_t a = in(0) + in(n - 1);
   for (int i = 0; i < n; i++) { out(i) = a - in(n - 1 - i); }
}

void MeshExtension::GetPatchBreakpoints(int p, int d, Vector &values) const
{
   const ClassDirection cd = PatchDirection(p, d);
   ReversedValues(bp[cd.kclass].values, cd.reversed, values);
}

void MeshExtension::GetBdrPatchBreakpoints(int b, int d, Vector &values) const
{
   const ClassDirection cd = BdrPatchDirection(b, d);
   ReversedValues(bp[cd.kclass].values, cd.reversed, values);
}

void MeshExtension::Finalize()
{
   const int dim = Dimension();
   for (int c = 0; c < nclasses; c++)
   {
      MFEM_VERIFY(bp[c].values.Size() >= 2, "breakpoints of knot class " << c
                  << " are not set");
   }
   const int np = NumPatches(), nb = NumBdrPatches();
   el_offset.SetSize(np + 1);
   el_offset[0] = 0;
   for (int p = 0; p < np; p++)
   {
      int n = 1;
      for (int d = 0; d < dim; d++) { n *= PatchSpans(p, d); }
      el_offset[p + 1] = el_offset[p] + n;
   }
   bel_offset.SetSize(nb + 1);
   bel_offset[0] = 0;
   for (int b = 0; b < nb; b++)
   {
      int n = 1;
      for (int d = 0; d < dim - 1; d++) { n *= BdrPatchSpans(b, d); }
      bel_offset[b + 1] = bel_offset[b] + n;
   }
   Array<int> npc(nclasses);
   for (int c = 0; c < nclasses; c++) { npc[c] = bp[c].NumValues(); }
   vertex_numbering.reset(new EntityNumbering(*this, npc));
}

int MeshExtension::GetElementPatch(int e, int ijk[3]) const
{
   MFEM_ASSERT(0 <= e && e < GetNE(), "invalid element");
   const int p = static_cast<int>(std::upper_bound(el_offset.begin(),
                                                   el_offset.end(), e)
                                  - el_offset.begin()) - 1;
   int loc = e - el_offset[p];
   for (int d = 0; d < Dimension(); d++)
   {
      const int n = PatchSpans(p, d);
      ijk[d] = loc % n;
      loc /= n;
   }
   return p;
}

int MeshExtension::GetBdrElementPatch(int be, int ijk[2]) const
{
   MFEM_ASSERT(0 <= be && be < GetNBE(), "invalid boundary element");
   const int b = static_cast<int>(std::upper_bound(bel_offset.begin(),
                                                   bel_offset.end(), be)
                                  - bel_offset.begin()) - 1;
   int loc = be - bel_offset[b];
   for (int d = 0; d < Dimension() - 1; d++)
   {
      const int n = BdrPatchSpans(b, d);
      ijk[d] = loc % n;
      loc /= n;
   }
   return b;
}

void MeshExtension::GetElementTopo(Array<Element*> &elements) const
{
   const int dim = Dimension();
   elements.SetSize(GetNE());
   Array<int> n;
   for (int p = 0; p < NumPatches(); p++)
   {
      const Array<int> &map = vertex_numbering->PatchMap(p);
      vertex_numbering->PatchSizes(p, n);
      const int attr = topo->GetAttribute(p);
      int e = el_offset[p];
      if (dim == 1)
      {
         for (int i = 0; i < n[0] - 1; i++)
         {
            elements[e++] = new Segment(map[i], map[i + 1], attr);
         }
      }
      else if (dim == 2)
      {
         for (int j = 0; j < n[1] - 1; j++)
         {
            for (int i = 0; i < n[0] - 1; i++)
            {
               int ind[4];
               ind[0] = map[i     + n[0]*j];
               ind[1] = map[i + 1 + n[0]*j];
               ind[2] = map[i + 1 + n[0]*(j + 1)];
               ind[3] = map[i     + n[0]*(j + 1)];
               elements[e++] = new Quadrilateral(ind, attr);
            }
         }
      }
      else
      {
         for (int k = 0; k < n[2] - 1; k++)
         {
            for (int j = 0; j < n[1] - 1; j++)
            {
               for (int i = 0; i < n[0] - 1; i++)
               {
                  auto V = [&](int a, int b, int c)
                  { return map[(i + a) + n[0]*((j + b) + n[1]*(k + c))]; };
                  int ind[8];
                  ind[0] = V(0, 0, 0); ind[1] = V(1, 0, 0);
                  ind[2] = V(1, 1, 0); ind[3] = V(0, 1, 0);
                  ind[4] = V(0, 0, 1); ind[5] = V(1, 0, 1);
                  ind[6] = V(1, 1, 1); ind[7] = V(0, 1, 1);
                  elements[e++] = new Hexahedron(ind, attr);
               }
            }
         }
      }
   }
}

void MeshExtension::GetBdrElementTopo(Array<Element*> &boundary) const
{
   const int dim = Dimension();
   boundary.SetSize(GetNBE());
   Array<int> n;
   for (int b = 0; b < NumBdrPatches(); b++)
   {
      const Array<int> &map = vertex_numbering->BdrPatchMap(b);
      vertex_numbering->BdrPatchSizes(b, n);
      const int attr = topo->GetBdrAttribute(b);
      int e = bel_offset[b];
      if (dim == 1)
      {
         boundary[e++] = new Point(&map[0], attr);
      }
      else if (dim == 2)
      {
         for (int i = 0; i < n[0] - 1; i++)
         {
            boundary[e++] = new Segment(map[i], map[i + 1], attr);
         }
      }
      else
      {
         for (int j = 0; j < n[1] - 1; j++)
         {
            for (int i = 0; i < n[0] - 1; i++)
            {
               int ind[4];
               ind[0] = map[i     + n[0]*j];
               ind[1] = map[i + 1 + n[0]*j];
               ind[2] = map[i + 1 + n[0]*(j + 1)];
               ind[3] = map[i     + n[0]*(j + 1)];
               boundary[e++] = new Quadrilateral(ind, attr);
            }
         }
      }
   }
}

void MeshExtension::InsertBreakpoints(int c, const Vector &values)
{
   MFEM_VERIFY(0 <= c && c < nclasses, "invalid knot class " << c);
   Breakpoints &b = bp[c];
   const real_t lo = b.values(0), hi = b.values(b.values.Size() - 1);
   const real_t tol = knot_tol*(hi - lo);
   std::vector<std::pair<real_t, bool>> all;
   for (int i = 0; i < b.NumValues(); i++)
   {
      all.push_back({b.values(i), b.inserted[i]});
   }
   for (int i = 0; i < values.Size(); i++)
   {
      const real_t v = values(i);
      MFEM_VERIFY(v > lo + tol && v < hi - tol, "InsertBreakpoints: value "
                  << v << " is not inside the domain of class " << c);
      for (auto &a : all)
      {
         MFEM_VERIFY(std::abs(a.first - v) > tol, "InsertBreakpoints: value "
                     << v << " is already a breakpoint of class " << c);
      }
      all.push_back({v, true});
   }
   std::sort(all.begin(), all.end());
   b.values.SetSize(static_cast<int>(all.size()));
   b.inserted.SetSize(b.values.Size());
   for (int i = 0; i < b.values.Size(); i++)
   {
      b.values(i) = all[i].first;
      b.inserted[i] = all[i].second;
   }
}

void MeshExtension::UniformRefinement(int rf)
{
   MFEM_VERIFY(rf >= 1, "invalid refinement factor");
   if (rf == 1) { return; }
   for (int c = 0; c < nclasses; c++)
   {
      const Vector &v = bp[c].values;
      Vector add((v.Size() - 1)*(rf - 1));
      for (int i = 0, k = 0; i < v.Size() - 1; i++)
      {
         for (int j = 1; j < rf; j++)
         {
            add(k++) = v(i) + (v(i + 1) - v(i))*j/rf;
         }
      }
      InsertBreakpoints(c, add);
   }
   Finalize();
}

bool MeshExtension::HasInsertedBreakpoints() const
{
   for (int c = 0; c < nclasses; c++)
   {
      for (int i = 0; i < bp[c].inserted.Size(); i++)
      {
         if (bp[c].inserted[i]) { return true; }
      }
   }
   return false;
}

// ---------------------------------------------------------------------------
// EntityCopies

namespace
{

int Find(Array<int> &parent, int i)
{
   while (parent[i] != i)
   {
      parent[i] = parent[parent[i]];
      i = parent[i];
   }
   return i;
}

void Union(Array<int> &parent, int i, int j)
{
   i = Find(parent, i);
   j = Find(parent, j);
   if (i != j) { parent[std::max(i, j)] = std::min(i, j); }
}

int LocalIndex(const Array<int> &list, int x)
{
   const int k = list.Find(x);
   MFEM_VERIFY(k >= 0, "internal error: entity is not incident to the patch");
   return k;
}

/// Number the copies: incidences i (entity of i: ent[i]) with the same root
/// in @a parent share a copy; the first group of an entity (in incidence
/// order) keeps the entity number, further groups get n, n+1, ...
int NumberCopies(Array<int> &parent, const Array<int> &ent, int n,
                 Array<int> &copy)
{
   const int ni = ent.Size();
   copy.SetSize(ni);
   Array<int> root_copy(ni);
   root_copy = -1;
   Array<int> first_root(n);
   first_root = -1;
   int next = n;
   for (int i = 0; i < ni; i++)
   {
      const int r = Find(parent, i), x = ent[i];
      if (root_copy[r] < 0)
      {
         if (first_root[x] < 0) { first_root[x] = r; root_copy[r] = x; }
         else { root_copy[r] = next++; }
      }
      copy[i] = root_copy[r];
   }
   return next;
}

} // namespace

EntityCopies::EntityCopies(const Mesh &t, const std::vector<bool> &detached)
   : topo(t)
{
   const int dim = topo.Dimension();
   const int np = topo.GetNE();
   Array<int> v, edges, faces, ori;

   // incidences (patch, local entity) and their entities
   Array<int> v_ent, e_ent, f_ent;
   v_off.SetSize(np + 1);
   e_off.SetSize(np + 1);
   f_off.SetSize(np + 1);
   v_off[0] = e_off[0] = f_off[0] = 0;
   for (int p = 0; p < np; p++)
   {
      topo.GetElementVertices(p, v);
      v_ent.Append(v);
      v_off[p + 1] = v_ent.Size();
      if (dim >= 2)
      {
         topo.GetElementEdges(p, edges, ori);
         e_ent.Append(edges);
      }
      e_off[p + 1] = e_ent.Size();
      if (dim == 3)
      {
         topo.GetElementFaces(p, faces, ori);
         f_ent.Append(faces);
      }
      f_off[p + 1] = f_ent.Size();
   }

   Array<int> vpar(v_ent.Size()), epar(e_ent.Size()), fpar(f_ent.Size());
   for (int i = 0; i < vpar.Size(); i++) { vpar[i] = i; }
   for (int i = 0; i < epar.Size(); i++) { epar[i] = i; }
   for (int i = 0; i < fpar.Size(); i++) { fpar[i] = i; }

   auto patch_list = [&](const Array<int> &ent, const Array<int> &off, int p,
                         Array<int> &list)
   {
      list.MakeRef(const_cast<int*>(ent.GetData()) + off[p],
                   off[p + 1] - off[p]);
   };

   // Join the two sides of every glued interior face for the face itself and
   // each of its vertices and edges.
   const int nf = topo.GetNumFaces();
   Array<int> fv, fe, la, lb;
   for (int f = 0; f < nf; f++)
   {
      int a, b;
      topo.GetFaceElements(f, &a, &b);
      if (b < 0) { continue; }
      if (detached.size() && detached[f]) { continue; }
      if (dim == 1) { fv.SetSize(1); fv[0] = f; }
      else { topo.GetFaceVertices(f, fv); }
      patch_list(v_ent, v_off, a, la);
      patch_list(v_ent, v_off, b, lb);
      for (int x : fv)
      {
         Union(vpar, v_off[a] + LocalIndex(la, x), v_off[b] + LocalIndex(lb, x));
      }
      if (dim >= 2)
      {
         if (dim == 2) { fe.SetSize(1); fe[0] = f; }
         else { topo.GetFaceEdges(f, fe, ori); }
         patch_list(e_ent, e_off, a, la);
         patch_list(e_ent, e_off, b, lb);
         for (int x : fe)
         {
            Union(epar, e_off[a] + LocalIndex(la, x),
                  e_off[b] + LocalIndex(lb, x));
         }
      }
      if (dim == 3)
      {
         patch_list(f_ent, f_off, a, la);
         patch_list(f_ent, f_off, b, lb);
         Union(fpar, f_off[a] + LocalIndex(la, f), f_off[b] + LocalIndex(lb, f));
      }
   }

   nvc = NumberCopies(vpar, v_ent, topo.GetNV(), vc);
   nec = NumberCopies(epar, e_ent, (dim >= 2) ? topo.GetNEdges() : 0, ec);
   nfc = NumberCopies(fpar, f_ent, (dim == 3) ? topo.GetNFaces() : 0, fc);

   // a representative (patch, local index) of every edge and face copy
   e_rep.SetSize(2*nec);
   e_rep = -1;
   f_rep.SetSize(2*nfc);
   f_rep = -1;
   for (int p = 0; p < np; p++)
   {
      for (int i = e_off[p]; i < e_off[p + 1]; i++)
      {
         if (e_rep[2*ec[i]] < 0)
         {
            e_rep[2*ec[i]] = p;
            e_rep[2*ec[i] + 1] = i - e_off[p];
         }
      }
      for (int i = f_off[p]; i < f_off[p + 1]; i++)
      {
         if (f_rep[2*fc[i]] < 0)
         {
            f_rep[2*fc[i]] = p;
            f_rep[2*fc[i] + 1] = i - f_off[p];
         }
      }
   }
}

int EntityCopies::Vertex(int v, int p) const
{
   for (int i = v_off[p]; i < v_off[p + 1]; i++)
   {
      if (topo.GetElement(p)->GetVertices()[i - v_off[p]] == v) { return vc[i]; }
   }
   MFEM_ABORT("internal error: vertex " << v << " is not in patch " << p);
   return -1;
}

int EntityCopies::Edge(int e, int p) const
{
   Array<int> edges, ori;
   topo.GetElementEdges(p, edges, ori);
   return PatchEdge(p, LocalIndex(edges, e));
}

int EntityCopies::Face(int f, int p) const
{
   Array<int> faces, ori;
   topo.GetElementFaces(p, faces, ori);
   return PatchFace(p, LocalIndex(faces, f));
}

// ---------------------------------------------------------------------------
// EntityNumbering

EntityNumbering::EntityNumbering(const MeshExtension &mext_,
                                 const Array<int> &n_per_class)
   : mext(mext_), npc(n_per_class)
{
   MFEM_VERIFY(npc.Size() == mext.NumClasses(), "one count per class needed");
   for (int c = 0; c < npc.Size(); c++)
   {
      MFEM_VERIFY(npc[c] >= 2, "EntityNumbering: at least two points per "
                  "class are needed");
   }
   const Mesh &topo = mext.Topology();
   const EntityCopies &cp = mext.Copies();
   const int dim = mext.Dimension();
   int counter = cp.NumVertices();

   if (dim >= 2)
   {
      // one block per edge copy; its class is that of the edge copy
      const int ne = cp.NumEdges();
      e_offset.SetSize(ne + 1);
      for (int e = 0; e < ne; e++)
      {
         e_offset[e] = counter;
         counter += NumAlong(mext.EdgeDirection(e).kclass) - 2;
      }
      e_offset[ne] = counter;
   }
   if (dim == 3)
   {
      // one block per face copy (numbered in the face's own axes, see
      // BuildPatchMaps()); its size from a patch of the copy
      const int nf = cp.NumFaces();
      f_offset.SetSize(nf + 1);
      for (int f = 0; f < nf; f++)
      {
         f_offset[f] = counter;
         int p, lf, normal, side, tdir[2], c[4];
         cp.FaceRep(f, p, lf);
         HexFaceFrame(lf, normal, side, tdir, c);
         const int m1 = NumAlong(mext.PatchDirection(p, tdir[0]).kclass) - 2;
         const int m2 = NumAlong(mext.PatchDirection(p, tdir[1]).kclass) - 2;
         counter += m1*m2;
      }
      f_offset[nf] = counter;
   }
   const int np = mext.NumPatches();
   p_offset.SetSize(np + 1);
   for (int p = 0; p < np; p++)
   {
      p_offset[p] = counter;
      int n = 1;
      for (int d = 0; d < dim; d++)
      {
         n *= NumAlong(mext.PatchDirection(p, d).kclass) - 2;
      }
      counter += n;
   }
   p_offset[np] = counter;
   size = counter;

   BuildPatchMaps();
   BuildBdrMaps();
}

void EntityNumbering::PatchSizes(int p, Array<int> &n) const
{
   const int dim = mext.Dimension();
   n.SetSize(dim);
   for (int d = 0; d < dim; d++)
   {
      n[d] = NumAlong(mext.PatchDirection(p, d).kclass);
   }
}

void EntityNumbering::BdrPatchSizes(int b, Array<int> &n) const
{
   const int dim = mext.Dimension();
   n.SetSize(std::max(dim - 1, 1));
   if (dim == 1) { n[0] = 1; return; }
   for (int d = 0; d < dim - 1; d++)
   {
      n[d] = NumAlong(mext.BdrPatchDirection(b, d).kclass);
   }
}

namespace
{

// Position of interior point k (0-based, of n-2) along an edge seen from a
// patch whose direction runs from vertex a to vertex b.
inline int EdgePos(int k, int n, int a, int b)
{
   return (a < b) ? k : (n - 3) - k;
}

// Inverse of a quad permutation (base -> test) as test -> base.
void InverseQuadPermutation(int nb1, int nb2, int o, Array<int> &inv)
{
   Array<int> perm;
   QuadDofPermutation(nb1, nb2, o, perm);
   inv.SetSize(perm.Size());
   for (int i = 0; i < perm.Size(); i++) { inv[perm[i]] = i; }
}

} // namespace

void EntityNumbering::BuildPatchMaps()
{
   const Mesh &topo = mext.Topology();
   const EntityCopies &cp = mext.Copies();
   const int dim = mext.Dimension();
   const int np = mext.NumPatches();
   patch_map.resize(np);
   Array<int> v, edges, ori, faces, fori, fv, n;

   // v (topology vertex numbers) decides orientations; the numbers written
   // into the map are those of the copies seen from the patch
   for (int p = 0; p < np; p++)
   {
      PatchSizes(p, n);
      topo.GetElementVertices(p, v);
      auto VC = [&](int lv) { return cp.PatchVertex(p, lv); };
      Array<int> &map = patch_map[p];
      if (dim == 1)
      {
         map.SetSize(n[0]);
         map[0] = VC(0);
         map[n[0] - 1] = VC(1);
         for (int i = 1; i < n[0] - 1; i++) { map[i] = p_offset[p] + i - 1; }
         continue;
      }
      topo.GetElementEdges(p, edges, ori);
      if (dim == 2)
      {
         map.SetSize(n[0]*n[1]);
         // corners
         map[0] = VC(0);
         map[n[0] - 1] = VC(1);
         map[n[0]*n[1] - 1] = VC(2);
         map[n[0]*(n[1] - 1)] = VC(3);
         // edges
         for (int le = 0; le < 4; le++)
         {
            int normal, side, tdir, c[2];
            SquareEdgeFrame(le, normal, side, tdir, c);
            const int nt = n[tdir];
            for (int k = 0; k < nt - 2; k++)
            {
               int ij[2];
               ij[tdir] = k + 1;
               ij[normal] = side*(n[normal] - 1);
               map[ij[0] + n[0]*ij[1]] = e_offset[cp.PatchEdge(p, le)] +
                                         EdgePos(k, nt, v[c[0]], v[c[1]]);
            }
         }
         // interior
         for (int j = 1; j < n[1] - 1; j++)
         {
            for (int i = 1; i < n[0] - 1; i++)
            {
               map[i + n[0]*j] = p_offset[p] + (i - 1) + (n[0] - 2)*(j - 1);
            }
         }
         continue;
      }

      // 3D
      map.SetSize(n[0]*n[1]*n[2]);
      auto Idx = [&](int i, int j, int k) { return i + n[0]*(j + n[1]*k); };
      // corners: local vertex coordinates of the reference hex
      static const int cx[8] = {0, 1, 1, 0, 0, 1, 1, 0};
      static const int cy[8] = {0, 0, 1, 1, 0, 0, 1, 1};
      static const int cz[8] = {0, 0, 0, 0, 1, 1, 1, 1};
      for (int lv = 0; lv < 8; lv++)
      {
         map[Idx(cx[lv]*(n[0] - 1), cy[lv]*(n[1] - 1), cz[lv]*(n[2] - 1))] =
            VC(lv);
      }
      // edges
      for (int le = 0; le < 12; le++)
      {
         int dir, odir[2], side[2], c[2];
         HexEdgeFrame(le, dir, odir, side, c);
         const int nt = n[dir];
         for (int k = 0; k < nt - 2; k++)
         {
            int ijk[3];
            ijk[dir] = k + 1;
            ijk[odir[0]] = side[0]*(n[odir[0]] - 1);
            ijk[odir[1]] = side[1]*(n[odir[1]] - 1);
            map[Idx(ijk[0], ijk[1], ijk[2])] =
               e_offset[cp.PatchEdge(p, le)] + EdgePos(k, nt, v[c[0]], v[c[1]]);
         }
      }
      // faces
      topo.GetElementFaces(p, faces, fori);
      for (int lf = 0; lf < 6; lf++)
      {
         int normal, side, tdir[2], c[4];
         HexFaceFrame(lf, normal, side, tdir, c);
         const int f = cp.PatchFace(p, lf);
         topo.GetFaceVertices(faces[lf], fv);
         int test[4];
         for (int k = 0; k < 4; k++) { test[k] = v[c[k]]; }
         const int o = QuadOrientation(fv.GetData(), test);
         const int m1 = n[tdir[0]] - 2, m2 = n[tdir[1]] - 2;
         const bool swap = QuadOrientationSwapsAxes(o);
         const int nb1 = swap ? m2 : m1, nb2 = swap ? m1 : m2;
         MFEM_VERIFY(nb1*nb2 == f_offset[f + 1] - f_offset[f],
                     "internal error: face size");
         Array<int> inv;
         InverseQuadPermutation(nb1, nb2, o, inv);
         for (int b = 0; b < m2; b++)
         {
            for (int a = 0; a < m1; a++)
            {
               int ijk[3];
               ijk[normal] = side*(n[normal] - 1);
               ijk[tdir[0]] = a + 1;
               ijk[tdir[1]] = b + 1;
               map[Idx(ijk[0], ijk[1], ijk[2])] = f_offset[f] + inv[a + m1*b];
            }
         }
      }
      // interior
      for (int k = 1; k < n[2] - 1; k++)
      {
         for (int j = 1; j < n[1] - 1; j++)
         {
            for (int i = 1; i < n[0] - 1; i++)
            {
               map[Idx(i, j, k)] = p_offset[p] + (i - 1) +
                                   (n[0] - 2)*((j - 1) + (n[1] - 2)*(k - 1));
            }
         }
      }
   }
}

void EntityNumbering::BuildBdrMaps()
{
   const Mesh &topo = mext.Topology();
   const int dim = mext.Dimension();
   const int nb = mext.NumBdrPatches();
   bdr_map.resize(nb);
   Array<int> v, edges, ori, fv, n;
   const EntityCopies &cp = mext.Copies();
   for (int b = 0; b < nb; b++)
   {
      topo.GetBdrElementVertices(b, v);
      BdrPatchSizes(b, n);
      // a boundary patch takes the copies of its patch
      int pa, info;
      topo.GetBdrElementAdjacentElement(b, pa, info);
      auto VC = [&](int k) { return cp.Vertex(v[k], pa); };
      Array<int> &map = bdr_map[b];
      if (dim == 1)
      {
         map.SetSize(1);
         map[0] = VC(0);
         continue;
      }
      if (dim == 2)
      {
         const int e = cp.Edge(topo.GetBdrElementFaceIndex(b), pa);
         map.SetSize(n[0]);
         map[0] = VC(0);
         map[n[0] - 1] = VC(1);
         for (int k = 0; k < n[0] - 2; k++)
         {
            map[k + 1] = e_offset[e] + EdgePos(k, n[0], v[0], v[1]);
         }
         continue;
      }
      // 3D: a quad
      map.SetSize(n[0]*n[1]);
      map[0] = VC(0);
      map[n[0] - 1] = VC(1);
      map[n[0]*n[1] - 1] = VC(2);
      map[n[0]*(n[1] - 1)] = VC(3);
      topo.GetBdrElementEdges(b, edges, ori);
      for (int le = 0; le < 4; le++)
      {
         int normal, side, tdir, c[2];
         SquareEdgeFrame(le, normal, side, tdir, c);
         const int nt = n[tdir];
         for (int k = 0; k < nt - 2; k++)
         {
            int ij[2];
            ij[tdir] = k + 1;
            ij[normal] = side*(n[normal] - 1);
            map[ij[0] + n[0]*ij[1]] = e_offset[cp.Edge(edges[le], pa)] +
                                      EdgePos(k, nt, v[c[0]], v[c[1]]);
         }
      }
      const int tf = topo.GetBdrElementFaceIndex(b);
      const int f = cp.Face(tf, pa);
      topo.GetFaceVertices(tf, fv);
      const int o = QuadOrientation(fv.GetData(), v.GetData());
      const int m1 = n[0] - 2, m2 = n[1] - 2;
      const bool swap = QuadOrientationSwapsAxes(o);
      Array<int> inv;
      InverseQuadPermutation(swap ? m2 : m1, swap ? m1 : m2, o, inv);
      for (int j = 0; j < m2; j++)
      {
         for (int i = 0; i < m1; i++)
         {
            map[(i + 1) + n[0]*(j + 1)] = f_offset[f] + inv[i + m1*j];
         }
      }
   }
}

} // namespace nurbs

} // namespace mfem
