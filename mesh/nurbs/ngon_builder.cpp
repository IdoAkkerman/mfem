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

#include "ngon_builder.hpp"
#include "ngon.hpp"
#include "mesh_ext.hpp"
#include "spec.hpp"
#include "transfer1d.hpp"
#include "../mesh.hpp"
#include "../polygon.hpp"
#include "../../fem/nurbs/space_ext.hpp"
#include "../../fem/nurbs/ngon_space.hpp"
#include "../../fem/fespace.hpp"
#include "../../fem/intrules.hpp"
#include "../../linalg/solvers.hpp"

#include <algorithm>
#include <memory>
#include <sstream>

namespace mfem
{

namespace nurbs
{

/** Gram matrix of the @a d-th derivatives of the basis of @a k:
    G(i, j) = int N_i^(d) N_j^(d) du (Gauss, exact). */
static void Gram1D(const Knots &k, int d, SparseMatrix &G)
{
   const int p = k.Degree();
   const int n = k.NumBasis();
   SparseMatrix Gs(n, n);
   const IntegrationRule &ir = IntRules.Get(Geometry::SEGMENT, 2*p + 1);
   DenseMatrix ders;
   for (int e = 0; e < k.NumSpans(); e++)
   {
      const int s = k.SpanIndex(e);
      const real_t a = k[s], h = k[s + 1] - k[s];
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         k.EvalDerivs(s, a + ip.x*h, d, ders);
         for (int i = 0; i <= p; i++)
         {
            for (int j = 0; j <= p; j++)
            {
               Gs.Add(s - p + i, s - p + j, ip.weight*h*ders(d, i)*ders(d, j));
            }
         }
      }
   }
   Gs.Finalize();
   G.Swap(Gs);
}

namespace
{

/** Solve n_i = s_(i-1) + s_(i+1) (edge i between corners i and i+1, s_j the
    spans of spoke j) for positive integers. Returns false if there is no
    solution; @a note explains a choice for n divisible by 4. */
bool SolveHalves(const Array<int> &ne, Array<int> &s, std::string &note)
{
   const int n = ne.Size();
   int maxn = 1;
   for (int x : ne) { maxn = std::max(maxn, x); }
   s.SetSize(n);
   // chains: s_(i+2) = n_(i+1) - s_i
   const int nchains = (n % 2) ? 1 : 2;
   std::vector<std::vector<int>> valid(nchains); // start values
   for (int ch = 0; ch < nchains; ch++)
   {
      for (int s0 = 1; s0 <= maxn; s0++)
      {
         int cur = s0, i = ch;
         bool ok = true;
         for (int step = 0; step < ((n % 2) ? n : n/2); step++)
         {
            const int next = ne[(i + 1) % n] - cur;
            i = (i + 2) % n;
            cur = next;
            if (cur < 1) { ok = false; break; }
         }
         if (ok && cur == s0) { valid[ch].push_back(s0); }
      }
      if (valid[ch].empty()) { return false; }
   }
   auto Fill = [&](const int *start)
   {
      for (int ch = 0; ch < nchains; ch++)
      {
         int cur = start[ch], i = ch;
         for (int step = 0; step < ((n % 2) ? n : n/2); step++)
         {
            s[i] = cur;
            cur = ne[(i + 1) % n] - cur;
            i = (i + 2) % n;
         }
      }
   };
   int best[2] = {valid[0][0], (nchains > 1) ? valid[1][0] : 0};
   if (valid[0].size() > 1 || (nchains > 1 && valid[1].size() > 1))
   {
      int best_spread = 1 << 30, best_max = 1 << 30;
      for (int a : valid[0])
      {
         for (int b : (nchains > 1) ? valid[1] : std::vector<int> {0})
         {
            const int st[2] = {a, b};
            Fill(st);
            const int mx = s.Max(), mn = s.Min();
            if (mx - mn < best_spread ||
                (mx - mn == best_spread && mx < best_max))
            {
               best_spread = mx - mn;
               best_max = mx;
               best[0] = a;
               best[1] = b;
            }
         }
      }
      std::ostringstream os;
      os << "the halves are not unique (n = " << n << " is divisible by 4); "
         "chose the solution with the smallest spread";
      note = os.str();
   }
   Fill(best);
   for (int i = 0; i < n; i++)
   {
      MFEM_VERIFY(s[(i + n - 1) % n] + s[(i + 1) % n] == ne[i],
                  "internal error: halves");
   }
   return true;
}

/// Breakpoints of a half with @a s spans (length s): uniform, with the last
/// q spans graded into the last @a cap part if s > q.
Vector HalfBreakpoints(int s, int q, real_t cap)
{
   Vector b(s + 1);
   if (cap > 0.0 && s > q)
   {
      const real_t L0 = (1.0 - cap)*s;
      for (int i = 0; i <= s - q; i++) { b(i) = L0*i/(s - q); }
      for (int i = 1; i <= q; i++) { b(s - q + i) = L0 + (s - L0)*i/q; }
   }
   else
   {
      for (int i = 0; i <= s; i++) { b(i) = i; }
   }
   return b;
}

Vector Reversed(const Vector &b)
{
   const int n = b.Size();
   Vector r(n);
   const real_t a = b(0) + b(n - 1);
   for (int i = 0; i < n; i++) { r(i) = a - b(n - 1 - i); }
   return r;
}

bool SameBreakpoints(const Vector &a, const Vector &b)
{
   if (a.Size() != b.Size()) { return false; }
   const real_t L = std::max(a(a.Size() - 1) - a(0), b(b.Size() - 1) - b(0));
   for (int i = 0; i < a.Size(); i++)
   {
      if (std::abs((a(i) - a(0)) - (b(i) - b(0))) > 1e-10*L) { return false; }
   }
   return true;
}

/// Union-find with an orientation bit.
struct FlipUF
{
   std::vector<int> par, flip;
   explicit FlipUF(int n) : par(n), flip(n, 0)
   { for (int i = 0; i < n; i++) { par[i] = i; } }
   int Find(int x, int &f)
   {
      f = 0;
      while (par[x] != x) { f ^= flip[x]; x = par[x]; }
      return x;
   }
   void Union(int a, int b, int rel) // b's direction = a's ^ rel
   {
      int fa, fb;
      const int ra = Find(a, fa), rb = Find(b, fb);
      if (ra == rb)
      {
         MFEM_VERIFY((fa ^ fb) == rel, "inconsistent knot vector directions "
                     "in the quadrilateral cells");
         return;
      }
      par[rb] = ra;
      flip[rb] = fa ^ fb ^ rel;
   }
};

/// A piece of a 2D composite interface: the face of @a patch between its
/// local reference points @a ra and @a rb, which lie at the interface
/// coordinates @a sa and @a sb.
CompositePiece MakePiece2D(int patch, const real_t *ra, const real_t *rb,
                           real_t sa, real_t sb)
{
   CompositePiece P;
   P.patch = patch;
   const int d = (std::abs(rb[0] - ra[0]) > 0.5) ? 0 : 1;
   P.dir[0] = d;
   P.normal_dir = 1 - d;
   P.normal_side = (ra[1 - d] > 0.5) ? 1 : 0;
   P.sgn[0] = ((rb[d] - ra[d])*(sb - sa) > 0.0) ? 1 : -1;
   P.lo[0] = std::min(sa, sb);
   P.hi[0] = std::max(sa, sb);
   return P;
}

const real_t quad_ref[4][2] = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};

} // namespace

NGonMeshBuilder::NGonMeshBuilder(int dim_, int sdim_)
   : dim(dim_), sdim(sdim_ < 0 ? dim_ : sdim_)
{
   MFEM_VERIFY(dim == 2, "NGonMeshBuilder: dimension 2 only (3D cells follow "
               "in later milestones)");
}

int NGonMeshBuilder::AddVertex(const Vector &x)
{
   MFEM_VERIFY(x.Size() >= sdim, "NGonMeshBuilder: vertex dimension");
   Vector v(sdim);
   for (int d = 0; d < sdim; d++) { v(d) = x(d); }
   verts.push_back(v);
   return static_cast<int>(verts.size()) - 1;
}

int NGonMeshBuilder::AddVertex(real_t x, real_t y, real_t z)
{
   Vector v(3);
   v(0) = x; v(1) = y; v(2) = z;
   Vector w(sdim);
   for (int d = 0; d < sdim; d++) { w(d) = v(d); }
   return AddVertex(w);
}

int NGonMeshBuilder::AddPolygon(const Array<int> &v, int attr)
{
   MFEM_VERIFY(v.Size() >= 3, "NGonMeshBuilder: a cell needs 3 vertices");
   Array<int> c;
   v.Copy(c);
   cells.push_back(c);
   cell_attr.push_back(attr);
   return static_cast<int>(cells.size()) - 1;
}

int NGonMeshBuilder::AddPolygon(std::initializer_list<int> v, int attr)
{
   Array<int> a;
   for (int x : v) { a.Append(x); }
   return AddPolygon(a, attr);
}

void NGonMeshBuilder::SetBoundaryAttribute(int v0, int v1, int attr)
{
   bdr_attr[ {std::min(v0, v1), std::max(v0, v1)}] = attr;
}

void NGonMeshBuilder::SetEdgeSpans(int v0, int v1, int n)
{
   MFEM_VERIFY(n >= 1, "NGonMeshBuilder: an edge needs at least one span");
   edge_spans[ {std::min(v0, v1), std::max(v0, v1)}] = n;
}

int NGonMeshBuilder::Spans(int a, int b) const
{
   auto it = edge_spans.find({std::min(a, b), std::max(a, b)});
   return (it == edge_spans.end()) ? default_spans : it->second;
}

void NGonMeshBuilder::SetEdgeCurve(int v0, int v1, const Knots &knots,
                                   const DenseMatrix &cp)
{
   MFEM_VERIFY(cp.Height() == sdim + 1 && cp.Width() == knots.NumBasis(),
               "NGonMeshBuilder: edge curve size");
   const std::pair<int, int> key(std::min(v0, v1), std::max(v0, v1));
   curves[key] = Curve{knots, cp};
   curve_rev[key] = (v0 > v1);
}

Mesh *NGonMeshBuilder::Build()
{
   report.clear();
   return Build2D();
}

Mesh *NGonMeshBuilder::Build2D()
{
   MFEM_VERIFY(curves.empty(), "NGonMeshBuilder: edge curves are not "
               "implemented yet");
   const int nv = static_cast<int>(verts.size());
   const int nc = static_cast<int>(cells.size());
   const int q = degree;
   std::ostringstream rep;

   // 1. The user topology, with the boundary.
   std::map<std::pair<int, int>, int> ecount;
   for (const Array<int> &c : cells)
   {
      for (int i = 0; i < c.Size(); i++)
      {
         const int a = c[i], b = c[(i + 1) % c.Size()];
         ecount[ {std::min(a, b), std::max(a, b)}]++;
      }
   }
   int nbe = 0;
   for (auto &x : ecount) { if (x.second == 1) { nbe++; } }
   Mesh topo(2, nv, nc, nbe, sdim);
   for (const Vector &x : verts) { topo.AddVertex(x.GetData()); }
   for (int c = 0; c < nc; c++)
   {
      const Array<int> &v = cells[c];
      if (v.Size() == 3) { topo.AddTriangle(v.GetData(), cell_attr[c]); }
      else if (v.Size() == 4) { topo.AddQuad(v.GetData(), cell_attr[c]); }
      else { topo.AddElement(new Polygon(v, cell_attr[c])); }
   }
   for (const Array<int> &c : cells)
   {
      for (int i = 0; i < c.Size(); i++)
      {
         const int a = c[i], b = c[(i + 1) % c.Size()];
         const std::pair<int, int> key(std::min(a, b), std::max(a, b));
         if (ecount[key] != 1) { continue; }
         auto it = bdr_attr.find(key);
         topo.AddBdrSegment(a, b, (it == bdr_attr.end()) ? 1 : it->second);
      }
   }
   topo.FinalizeTopology(false);
   const int nedges = topo.GetNEdges();
   Array<int> edges, ori, ev;
   std::vector<Array<int>> cell_edges(nc);
   for (int c = 0; c < nc; c++)
   {
      topo.GetElementEdges(c, edges, ori);
      edges.Copy(cell_edges[c]);
   }
   // cells of every user edge
   std::vector<std::vector<std::pair<int, int>>> edge_cells(nedges);
   for (int c = 0; c < nc; c++)
   {
      for (int i = 0; i < cell_edges[c].Size(); i++)
      {
         edge_cells[cell_edges[c][i]].push_back({c, i});
      }
   }
   auto EdgeFrom = [&](int e) { topo.GetEdgeVertices(e, ev); return ev[0]; };

   // 2. Halves of the n-gon cells.
   const int nn = 0;
   (void) nn;
   std::vector<int> ngon_of_cell(nc, -1);
   std::vector<int> ngon_cells;
   std::vector<std::vector<Vector>> halves; // per n-gon, per spoke
   for (int c = 0; c < nc; c++)
   {
      const Array<int> &v = cells[c];
      const int n = v.Size();
      if (n == 4) { continue; }
      Array<int> ne(n), s;
      for (int i = 0; i < n; i++) { ne[i] = Spans(v[i], v[(i + 1) % n]); }
      std::string note;
      MFEM_VERIFY(SolveHalves(ne, s, note), "NGonMeshBuilder: cell " << c
                  << " (" << n << " corners): the edge span counts have no "
                  "solution n_i = s_(i-1) + s_(i+1) in positive integers");
      ngon_of_cell[c] = static_cast<int>(ngon_cells.size());
      ngon_cells.push_back(c);
      std::vector<Vector> h(n);
      for (int j = 0; j < n; j++) { h[j] = HalfBreakpoints(s[j], q, cap); }
      halves.push_back(h);
      rep << "cell " << c << " (" << n << " corners): halves s = (";
      for (int j = 0; j < n; j++) { rep << (j ? ", " : "") << s[j]; }
      rep << ")";
      if (!note.empty()) { rep << "; " << note; }
      rep << '\n';
   }
   // the edge of an n-gon cell, local edge i, in the direction of the user
   // edge: breakpoints and the cut's parameter
   auto Requirement = [&](int c, int i, Vector &bp, real_t &tau)
   {
      const int g = ngon_of_cell[c];
      const int n = cells[c].Size();
      const Vector &h1 = halves[g][(i + n - 1) % n];
      const Vector &h2 = halves[g][(i + 1) % n];
      const real_t L1 = h1(h1.Size() - 1), L2 = h2(h2.Size() - 1);
      bp.SetSize(h1.Size() + h2.Size() - 1);
      for (int k = 0; k < h1.Size(); k++) { bp(k) = h1(k); }
      for (int k = 1; k < h2.Size(); k++)
      {
         bp(h1.Size() - 1 + k) = L1 + L2 - h2(h2.Size() - 1 - k);
      }
      tau = L1/(L1 + L2);
      if (EdgeFrom(cell_edges[c][i]) != cells[c][i])
      {
         bp = Reversed(bp);
         tau = 1.0 - tau;
      }
   };

   // 3. Knot classes of the quadrilateral cells over the user edges.
   FlipUF uf(nedges);
   std::vector<bool> in_quad(nedges, false);
   for (int c = 0; c < nc; c++)
   {
      if (cells[c].Size() != 4) { continue; }
      const Array<int> &w = cells[c];
      const Array<int> &E = cell_edges[c];
      for (int i = 0; i < 4; i++) { in_quad[E[i]] = true; }
      // E0 (w0->w1) || E2 (w3->w2); E1 (w1->w2) || E3 (w0->w3)
      auto Dir = [&](int e, int from) { return (EdgeFrom(e) == from) ? 0 : 1; };
      uf.Union(E[0], E[2], Dir(E[0], w[0]) ^ Dir(E[2], w[3]));
      uf.Union(E[1], E[3], Dir(E[1], w[1]) ^ Dir(E[3], w[0]));
   }
   std::map<int, Vector> class_bp; // root -> breakpoints in root direction
   for (int g = 0; g < (int) ngon_cells.size(); g++)
   {
      const int c = ngon_cells[g];
      for (int i = 0; i < cells[c].Size(); i++)
      {
         const int e = cell_edges[c][i];
         if (!in_quad[e]) { continue; }
         int f;
         const int r = uf.Find(e, f);
         if (class_bp.count(r)) { continue; }
         Vector bp;
         real_t tau;
         Requirement(c, i, bp, tau);
         class_bp[r] = f ? Reversed(bp) : bp;
      }
   }
   auto EdgeBreakpoints = [&](int e) // in the direction of the user edge
   {
      int f;
      const int r = uf.Find(e, f);
      auto it = class_bp.find(r);
      if (it != class_bp.end()) { return f ? Reversed(it->second) : it->second; }
      topo.GetEdgeVertices(e, ev);
      const int n = Spans(ev[0], ev[1]);
      Vector b(n + 1);
      for (int i = 0; i <= n; i++) { b(i) = i; }
      return b;
   };
   for (int e = 0; e < nedges; e++)
   {
      if (!in_quad[e]) { continue; }
      topo.GetEdgeVertices(e, ev);
      MFEM_VERIFY(EdgeBreakpoints(e).Size() - 1 == Spans(ev[0], ev[1]),
                  "NGonMeshBuilder: edge (" << ev[0] << ", " << ev[1] << ") "
                  "has a span count different from the opposite edges of its "
                  "quadrilateral cells (or from the n-gon halves)");
   }

   // 4. Interfaces of the n-gon cells: glued, conforming or DG.
   // per user edge: the shared cut vertex of two glued n-gon cells
   std::vector<int> glued(nedges, 0);
   std::vector<int> composite_kind(nedges, 0); // 1 conforming, 2 DG
   for (int e = 0; e < nedges; e++)
   {
      if (edge_cells[e].size() != 2) { continue; }
      const auto a = edge_cells[e][0], b = edge_cells[e][1];
      const bool na = (ngon_of_cell[a.first] >= 0);
      const bool nb = (ngon_of_cell[b.first] >= 0);
      if (!na && !nb) { continue; }
      if (na && nb)
      {
         Vector ba, bb;
         real_t ta, tb;
         Requirement(a.first, a.second, ba, ta);
         Requirement(b.first, b.second, bb, tb);
         const bool same = SameBreakpoints(ba, bb) &&
                           std::abs(ta - tb) < 1e-12;
         // n-gon / n-gon with different cuts: DG (stopgap, see the note)
         if (same) { glued[e] = 1; }
         else { composite_kind[e] = 2; }
      }
      else
      {
         const auto x = na ? a : b;
         Vector bp;
         real_t tau;
         Requirement(x.first, x.second, bp, tau);
         // Conforming where the neighbour's edge knots are the n-gon's
         // half | rev(half); otherwise DG. The DG fallback is a stopgap in
         // H1: not the desired result, needs further research.
         composite_kind[e] = SameBreakpoints(bp, EdgeBreakpoints(e)) ? 1 : 2;
      }
   }

   // 5. The expanded topology.
   std::vector<Vector> xv(verts);
   std::vector<int> centre(nc, -1);
   std::map<std::pair<int, int>, int> cut_vertex; // (cell, local edge)
   std::vector<int> edge_cut(nedges, -1);         // glued edges
   for (int g = 0; g < (int) ngon_cells.size(); g++)
   {
      const int c = ngon_cells[g];
      const Array<int> &v = cells[c];
      const int n = v.Size();
      Vector o(sdim);
      o = 0.0;
      for (int i = 0; i < n; i++) { o.Add(1.0/n, verts[v[i]]); }
      centre[c] = static_cast<int>(xv.size());
      xv.push_back(o);
      for (int i = 0; i < n; i++)
      {
         const int e = cell_edges[c][i];
         if (glued[e] && edge_cut[e] >= 0)
         {
            cut_vertex[ {c, i}] = edge_cut[e];
            continue;
         }
         Vector bp;
         real_t tau;
         Requirement(c, i, bp, tau);
         topo.GetEdgeVertices(e, ev);
         Vector x(sdim);
         for (int d = 0; d < sdim; d++)
         {
            x(d) = (1.0 - tau)*verts[ev[0]](d) + tau*verts[ev[1]](d);
         }
         const int id = static_cast<int>(xv.size());
         xv.push_back(x);
         cut_vertex[ {c, i}] = id;
         if (glued[e]) { edge_cut[e] = id; }
      }
   }
   // elements
   std::vector<Array<int>> quads;
   std::vector<int> quad_attr;
   std::vector<Array<int>> cell_patches(nc);
   for (int c = 0; c < nc; c++)
   {
      const Array<int> &v = cells[c];
      const int n = v.Size();
      if (n == 4)
      {
         cell_patches[c].Append(static_cast<int>(quads.size()));
         quads.push_back(v);
         quad_attr.push_back(cell_attr[c]);
         continue;
      }
      for (int i = 0; i < n; i++)
      {
         Array<int> b(4);
         b[0] = v[i];
         b[1] = cut_vertex[ {c, i}];
         b[2] = centre[c];
         b[3] = cut_vertex[ {c, (i + n - 1) % n}];
         cell_patches[c].Append(static_cast<int>(quads.size()));
         quads.push_back(b);
         quad_attr.push_back(cell_attr[c]);
      }
   }
   // boundary
   std::vector<std::array<int, 3>> segs;
   for (int c = 0; c < nc; c++)
   {
      const Array<int> &v = cells[c];
      const int n = v.Size();
      for (int i = 0; i < n; i++)
      {
         const int e = cell_edges[c][i];
         if (edge_cells[e].size() != 1) { continue; }
         const int a = v[i], b = v[(i + 1) % n];
         auto it = bdr_attr.find({std::min(a, b), std::max(a, b)});
         const int attr = (it == bdr_attr.end()) ? 1 : it->second;
         if (n == 4) { segs.push_back({a, b, attr}); }
         else
         {
            const int cv = cut_vertex[ {c, i}];
            segs.push_back({a, cv, attr});
            segs.push_back({cv, b, attr});
         }
      }
   }
   Mesh etopo(2, static_cast<int>(xv.size()), static_cast<int>(quads.size()),
              static_cast<int>(segs.size()), sdim);
   for (const Vector &x : xv) { etopo.AddVertex(x.GetData()); }
   for (size_t i = 0; i < quads.size(); i++)
   {
      etopo.AddQuad(quads[i].GetData(), quad_attr[i]);
   }
   for (auto &s : segs) { etopo.AddBdrSegment(s[0], s[1], s[2]); }
   etopo.FinalizeTopology(false);

   // 6. The mesh extension: breakpoints of every class.
   std::unique_ptr<MeshExtension> mext(new MeshExtension(etopo));
   const int np = mext->NumPatches();
   // breakpoints of every patch direction, in the patch direction
   std::vector<std::array<Vector, 2>> pbp(np);
   for (int c = 0; c < nc; c++)
   {
      const Array<int> &v = cells[c];
      const int n = v.Size();
      if (n == 4)
      {
         const int p = cell_patches[c][0];
         const Array<int> &E = cell_edges[c];
         Vector b0 = EdgeBreakpoints(E[0]);
         if (EdgeFrom(E[0]) != v[0]) { b0 = Reversed(b0); }
         Vector b1 = EdgeBreakpoints(E[3]);
         if (EdgeFrom(E[3]) != v[0]) { b1 = Reversed(b1); }
         pbp[p][0] = b0;
         pbp[p][1] = b1;
         continue;
      }
      const int g = ngon_of_cell[c];
      for (int i = 0; i < n; i++)
      {
         const int p = cell_patches[c][i];
         pbp[p][0] = halves[g][(i + n - 1) % n];
         pbp[p][1] = halves[g][i];
      }
   }
   std::vector<bool> set(mext->NumClasses(), false);
   for (int p = 0; p < np; p++)
   {
      for (int d = 0; d < 2; d++)
      {
         const ClassDirection cd = mext->PatchDirection(p, d);
         const Vector b = cd.reversed ? Reversed(pbp[p][d]) : pbp[p][d];
         if (set[cd.kclass])
         {
            MFEM_VERIFY(SameBreakpoints(b, mext->GetBreakpoints(cd.kclass).values)
                        && std::abs(b(0) - mext->GetBreakpoints(cd.kclass).values(0))
                        < 1e-12, "NGonMeshBuilder: inconsistent knots in "
                        "knot class " << cd.kclass);
            continue;
         }
         Breakpoints bk;
         bk.values = b;
         bk.inserted.SetSize(b.Size());
         bk.inserted = false;
         mext->SetBreakpoints(cd.kclass, bk);
         set[cd.kclass] = true;
      }
   }
   mext->Finalize();
   SpaceSpec geom;
   geom.cls.resize(mext->NumClasses());
   for (int k = 0; k < mext->NumClasses(); k++)
   {
      geom.cls[k].degree = q;
      const int nb = mext->GetBreakpoints(k).NumValues();
      geom.cls[k].mult.SetSize(nb);
      geom.cls[k].mult = 1;
      geom.cls[k].mult[0] = geom.cls[k].mult[nb - 1] = q + 1;
   }

   // 7. The n-gon data.
   NGonData *nd = new NGonData(topo);
   for (int c = 0; c < nc; c++) { nd->SetCellPatches(c, cell_patches[c]); }
   for (int g = 0; g < (int) ngon_cells.size(); g++)
   {
      const int c = ngon_cells[g];
      const int n = cells[c].Size();
      NGonCell cell;
      cell.element = c;
      cell.geom = (n == 3) ? Geometry::TRIANGLE : Geometry::POLYGON;
      cell.kind = NGonKind::Corner;
      cell.continuity = q - 1;
      cell_patches[c].Copy(cell.blocks);
      cell.nhalves = n;
      cell.half.SetSize(2*n);
      for (int i = 0; i < n; i++)
      {
         cell.half[2*i] = (i + n - 1) % n;
         cell.half[2*i + 1] = i;
         NGonCut cut;
         cut.block[0] = i;
         cut.block[1] = (i + 1) % n;
         cut.dir[0] = 0;
         cut.dir[1] = 1;
         cell.cuts.push_back(cut);
      }
      nd->AddNGon(cell);
   }
   for (int e = 0; e < nedges; e++)
   {
      if (!composite_kind[e]) { continue; }
      CompositeInterface I;
      I.user_face = e;
      I.conforming = (composite_kind[e] == 1);
      topo.GetEdgeVertices(e, ev);
      for (int s = 0; s < 2; s++)
      {
         const int c = edge_cells[e][s].first, i = edge_cells[e][s].second;
         const Array<int> &v = cells[c];
         const int n = v.Size();
         if (n == 4)
         {
            const int lb = (i + 1) % 4;
            const bool fwd = (v[i] == ev[0]);
            I.side[s].push_back(MakePiece2D(cell_patches[c][0], quad_ref[i],
                                            quad_ref[lb], fwd ? 0.0 : 1.0,
                                            fwd ? 1.0 : 0.0));
            continue;
         }
         Vector bp;
         real_t tau; // in the user edge frame
         Requirement(c, i, bp, tau);
         const bool fwd = (v[i] == ev[0]);
         const real_t s_vi = fwd ? 0.0 : 1.0, s_vn = fwd ? 1.0 : 0.0;
         // block i: v_i (ref 0) -> c_i (ref 1); block i+1: v_(i+1) (ref 0)
         // -> c_i (ref 3)
         I.side[s].push_back(MakePiece2D(cell_patches[c][i], quad_ref[0],
                                         quad_ref[1], s_vi, tau));
         I.side[s].push_back(MakePiece2D(cell_patches[c][(i + 1) % n],
                                         quad_ref[0], quad_ref[3], s_vn, tau));
      }
      nd->AddComposite(I);
   }
   mext->SetNGonData(nd);

   // 8. Control points: C0 bilinear split (exact on the cell boundaries),
   //    then the interior of every n-gon cell fitted in the smooth space.
   SpaceExtension sext(*mext, geom, false);
   const int ndofs = sext.GetNDofs();
   std::vector<Vector> x0(sdim + 1, Vector(ndofs));
   Array<bool> fixed(ndofs);
   fixed = false;
   for (int c = 0; c < nc; c++)
   {
      const bool ng = (ngon_of_cell[c] >= 0);
      for (int k = 0; k < cell_patches[c].Size(); k++)
      {
         const int p = cell_patches[c][k];
         const Array<int> &qv = quads[p];
         const Knots &K0 = sext.PatchKnots(p, 0), &K1 = sext.PatchKnots(p, 1);
         Vector g0, g1;
         K0.Greville(g0);
         K1.Greville(g1);
         const Array<int> &map = sext.PatchDofMap(p);
         const int n0 = K0.NumBasis(), n1 = K1.NumBasis();
         for (int j = 0; j < n1; j++)
         {
            const real_t t = (g1(j) - K1.Lo())/(K1.Hi() - K1.Lo());
            for (int i = 0; i < n0; i++)
            {
               const real_t s = (g0(i) - K0.Lo())/(K0.Hi() - K0.Lo());
               const int dof = map[i + n0*j];
               for (int d = 0; d < sdim; d++)
               {
                  x0[d](dof) = (1 - s)*(1 - t)*xv[qv[0]](d) +
                               s*(1 - t)*xv[qv[1]](d) + s*t*xv[qv[2]](d) +
                               (1 - s)*t*xv[qv[3]](d);
               }
               x0[sdim](dof) = 1.0;
               if (!ng || i == 0 || j == 0) { fixed[dof] = true; }
            }
         }
      }
   }
   SmoothProlongation sp(sext, geom);
   const SparseMatrix &P = sp.P(), &R = sp.R();
   const int nt = P.Width();
   Array<bool> tfixed(nt);
   tfixed = false;
   for (int t = 0; t < nt; t++)
   {
      const int *J = R.GetRowColumns(t);
      for (int j = 0; j < R.RowSize(t); j++) { if (fixed[J[j]]) { tfixed[t] = true; } }
   }
   Array<int> tfree;
   for (int t = 0; t < nt; t++) { if (!tfixed[t]) { tfree.Append(t); } }
   std::vector<Vector> xs(sdim + 1);
   if (tfree.Size() == 0)
   {
      for (int d = 0; d <= sdim; d++) { xs[d] = x0[d]; }
   }
   else
   {
      // the fit: minimise the parametric Dirichlet energy (harmonic fit,
      // default) or the parametric L2 distance to the C0 bilinear split
      SparseMatrix M(ndofs, ndofs);
      auto add_kron = [&](int p, const SparseMatrix &A0, const SparseMatrix &A1)
      {
         const Array<int> &map = sext.PatchDofMap(p);
         const int n0 = A0.Height();
         for (int j = 0; j < A1.Height(); j++)
         {
            for (int jj = 0; jj < A1.RowSize(j); jj++)
            {
               const int j2 = A1.GetRowColumns(j)[jj];
               const real_t a1 = A1.GetRowEntries(j)[jj];
               for (int i = 0; i < n0; i++)
               {
                  for (int ii = 0; ii < A0.RowSize(i); ii++)
                  {
                     const int i2 = A0.GetRowColumns(i)[ii];
                     M.Add(map[i + n0*j], map[i2 + n0*j2],
                           a1*A0.GetRowEntries(i)[ii]);
                  }
               }
            }
         }
      };
      for (int p = 0; p < np; p++)
      {
         SparseMatrix M0, M1;
         Gram1D(sext.PatchKnots(p, 0), 0, M0);
         Gram1D(sext.PatchKnots(p, 1), 0, M1);
         if (fit == Fit::LeastSquares) { add_kron(p, M0, M1); continue; }
         SparseMatrix K0, K1;
         Gram1D(sext.PatchKnots(p, 0), 1, K0);
         Gram1D(sext.PatchKnots(p, 1), 1, K1);
         add_kron(p, K0, M1);
         add_kron(p, M0, K1);
      }
      M.Finalize();
      SparseMatrix S(nt, tfree.Size());
      for (int k = 0; k < tfree.Size(); k++) { S.Add(tfree[k], k, 1.0); }
      S.Finalize();
      std::unique_ptr<SparseMatrix> PF(Mult(P, S));
      std::unique_ptr<SparseMatrix> A(RAP(*PF, M, *PF));
      DenseMatrix Ad;
      A->ToDenseMatrix(Ad);
      DenseMatrixInverse Ainv(Ad);
      for (int d = 0; d <= sdim; d++)
      {
         Vector y(nt), r(ndofs), Mr(ndofs), b(tfree.Size()), yf(tfree.Size());
         R.Mult(x0[d], y);
         for (int k = 0; k < tfree.Size(); k++) { y(tfree[k]) = 0.0; }
         P.Mult(y, r);
         if (fit == Fit::LeastSquares) { subtract(x0[d], r, r); }
         else { r.Neg(); }
         M.Mult(r, Mr);
         PF->MultTranspose(Mr, b);
         Ainv.Mult(b, yf);
         for (int k = 0; k < tfree.Size(); k++) { y(tfree[k]) = yf(k); }
         xs[d].SetSize(ndofs);
         P.Mult(y, xs[d]);
      }
   }
   std::vector<Vector> nets(np);
   for (int p = 0; p < np; p++)
   {
      const Array<int> &map = sext.PatchDofMap(p);
      const int n = map.Size();
      nets[p].SetSize((sdim + 1)*n);
      for (int t = 0; t < n; t++)
      {
         for (int d = 0; d <= sdim; d++) { nets[p](d*n + t) = xs[d](map[t]); }
      }
   }

   // 9. The mesh, and the checks.
   Mesh *mesh = new Mesh;
   mesh->SetNURBSCore(mext.release(), geom, sdim, nets);
   real_t jmin = infinity(), jmax = -infinity();
   for (int e = 0; e < mesh->GetNE(); e++)
   {
      ElementTransformation *T = mesh->GetElementTransformation(e);
      const IntegrationRule &ir = IntRules.Get(mesh->GetElementGeometry(e),
                                               2*q + 2);
      for (int i = 0; i < ir.GetNPoints(); i++)
      {
         T->SetIntPoint(&ir.IntPoint(i));
         jmin = std::min(jmin, T->Weight());
         jmax = std::max(jmax, T->Weight());
      }
   }
   MFEM_VERIFY(jmin > 0.0, "NGonMeshBuilder: the fitted geometry has a "
               "non-positive Jacobian (min " << jmin << ", max " << jmax
               << "); try a different cap size or more spans");
   rep << "Jacobian min/max " << jmin/jmax << '\n';
   const std::string note = mesh->NURBSDGFallbackNote();
   if (!note.empty())
   {
      rep << note << '\n';
      mfem::out << note << '\n';
   }
   report = rep.str();
   return mesh;
}

} // namespace nurbs

} // namespace mfem
