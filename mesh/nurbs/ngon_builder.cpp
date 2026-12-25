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
#include "../polyhedron.hpp"
#include "../../fem/nurbs/space_ext.hpp"
#include "../../fem/nurbs/ngon_space.hpp"
#include "../../fem/fespace.hpp"
#include "../../fem/gridfunc.hpp"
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

/// Homogeneous point of the curve (@a k, @a cp) at @a u.
void EvalCurve(const Knots &k, const DenseMatrix &cp, real_t u, Vector &X)
{
   const int p = k.Degree();
   const int s = k.FindSpan(u);
   Vector N;
   k.EvalBasis(s, u, N);
   X.SetSize(cp.Height());
   X = 0.0;
   for (int i = 0; i <= p; i++)
   {
      for (int r = 0; r < cp.Height(); r++) { X(r) += N(i)*cp(r, s - p + i); }
   }
}

/** The curve (@a kc, homogeneous control points @a cp) on the knot vector
    @a kt (its domain mapped affinely onto that of @a kt): X = T cp with the
    exact transfer T. Aborts if the curve is not in the space of @a kt. */
void CurveOnKnots(const Knots &kc, const DenseMatrix &cp, const Knots &kt,
                  DenseMatrix &X)
{
   Vector v(kc.Size());
   const real_t a = kc.Lo(), b = kc.Hi();
   for (int i = 0; i < kc.Size(); i++)
   {
      v(i) = kt.Lo() + (kc[i] - a)*(kt.Hi() - kt.Lo())/(b - a);
   }
   const Knots km(kc.Degree(), v);
   SparseMatrix T;
   Transfer1D(km, kt, T);
   X.SetSize(cp.Height(), kt.NumBasis());
   Vector c(cp.Width()), x(kt.NumBasis());
   for (int r = 0; r < cp.Height(); r++)
   {
      for (int j = 0; j < cp.Width(); j++) { c(j) = cp(r, j); }
      T.Mult(c, x);
      for (int j = 0; j < x.Size(); j++) { X(r, j) = x(j); }
   }
   // check: the transfer is exact only if the curve is in the space
   real_t err = 0.0, scale = cp.MaxMaxNorm();
   Vector y0, y1;
   for (int e = 0; e < kt.NumSpans(); e++)
   {
      const int sp = kt.SpanIndex(e);
      for (int q = 1; q <= 4; q++)
      {
         const real_t u = kt[sp] + (kt[sp + 1] - kt[sp])*q/5.0;
         EvalCurve(km, cp, u, y0);
         EvalCurve(kt, X, u, y1);
         y0 -= y1;
         err = std::max(err, y0.Normlinf());
      }
   }
   MFEM_VERIFY(err <= 1e-10*scale, "NGonMeshBuilder: an edge curve is not "
               "in the space of its edge (its breakpoints must be breakpoints "
               "of the edge, at most C^(q-1) there, and its degree at most "
               "the degree q of the geometry); deviation " << err);
}

/// The curve reversed (knots mirrored, control points in reverse order).
void ReverseCurve(Knots &k, DenseMatrix &cp)
{
   Vector v(k.Size());
   const real_t a = k[0] + k[k.Size() - 1];
   for (int i = 0; i < k.Size(); i++) { v(i) = a - k[k.Size() - 1 - i]; }
   k = Knots(k.Degree(), v);
   DenseMatrix r(cp.Height(), cp.Width());
   for (int j = 0; j < cp.Width(); j++)
   {
      for (int i = 0; i < cp.Height(); i++) { r(i, j) = cp(i, cp.Width() - 1 - j); }
   }
   cp = r;
}

/// The distinct knot values of @a k.
void DistinctValues(const Knots &k, Vector &b)
{
   std::vector<real_t> v;
   const real_t tol = 1e-12*(k[k.Size() - 1] - k[0]);
   for (int i = 0; i < k.Size(); i++)
   {
      if (v.empty() || k[i] > v.back() + tol) { v.push_back(k[i]); }
   }
   b.SetSize(static_cast<int>(v.size()));
   for (int i = 0; i < b.Size(); i++) { b(i) = v[i]; }
}

/// Knots of degree q from breakpoints: ends q+1, interior 1, @a c0 (an
/// interior breakpoint index, or -1) with multiplicity q.
Knots EdgeKnots(const Vector &bp, int q, int c0)
{
   Array<int> m(bp.Size());
   m = 1;
   m[0] = m[bp.Size() - 1] = q + 1;
   if (c0 > 0) { m[c0] = q; }
   return Knots(q, bp, m);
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

   // 8. Control points (homogeneous). The boundary of every cell: the edge
   //    curves (exact, also rational) or straight lines; the interior of
   //    an ordinary quadrilateral: the Coons patch of its sides; the
   //    interior of an n-gon cell: fitted in the smooth space (the Coons
   //    patches of the blocks are the initial values / the target of the
   //    least-squares fit).
   SpaceExtension sext(*mext, geom, false);
   const int ndofs = sext.GetNDofs();
   std::vector<Vector> x0(sdim + 1, Vector(ndofs));
   Array<bool> fixed(ndofs);
   fixed = false;
   // the curve of user edge {a, b}, oriented a -> b, on the knots kt
   auto EdgeCurve = [&](int a, int b, const Knots &kt, DenseMatrix &X)
   {
      const std::pair<int, int> key(std::min(a, b), std::max(a, b));
      auto it = curves.find(key);
      if (it == curves.end()) { return false; }
      Knots kc = it->second.knots;
      DenseMatrix cp = it->second.cp;
      const int start = curve_rev[key] ? key.second : key.first;
      if (start != a) { ReverseCurve(kc, cp); }
      MFEM_VERIFY(kc.Degree() <= q, "NGonMeshBuilder: the curve of edge ("
                  << a << ", " << b << ") has a degree above " << q);
      const int last = cp.Width() - 1;
      MFEM_VERIFY(std::abs(cp(sdim, 0) - 1.0) < 1e-12 &&
                  std::abs(cp(sdim, last) - 1.0) < 1e-12, "NGonMeshBuilder: "
                  "the end weights of the curve of edge (" << a << ", " << b
                  << ") must be 1");
      real_t d = 0.0, sc = 0.0;
      for (int r = 0; r < sdim; r++)
      {
         d = std::max(d, std::abs(cp(r, 0) - verts[a](r)));
         d = std::max(d, std::abs(cp(r, last) - verts[b](r)));
         sc = std::max(sc, std::abs(verts[a](r)) + std::abs(verts[b](r)));
      }
      MFEM_VERIFY(d <= 1e-10*std::max(sc, 1.0), "NGonMeshBuilder: the curve "
                  "of edge (" << a << ", " << b << ") does not end at its "
                  "vertices");
      CurveOnKnots(kc, cp, kt, X);
      return true;
   };
   // per patch and side (0: j = 0, 1: i = n0-1, 2: j = n1-1, 3: i = 0), the
   // homogeneous values in increasing i (sides 0, 2) or j (sides 1, 3)
   std::map<std::pair<int, int>, DenseMatrix> side_values;
   for (int c = 0; c < nc; c++)
   {
      const Array<int> &v = cells[c];
      const int n = v.Size();
      if (n == 4)
      {
         const int p = cell_patches[c][0];
         const Knots &K0 = sext.PatchKnots(p, 0), &K1 = sext.PatchKnots(p, 1);
         DenseMatrix X;
         // side 0: v0 -> v1 along dir 0; side 1: v1 -> v2 along dir 1;
         // side 2: v3 -> v2 along dir 0; side 3: v0 -> v3 along dir 1
         if (EdgeCurve(v[0], v[1], K0, X)) { side_values[ {p, 0}] = X; }
         if (EdgeCurve(v[1], v[2], K1, X)) { side_values[ {p, 1}] = X; }
         if (EdgeCurve(v[3], v[2], K0, X)) { side_values[ {p, 2}] = X; }
         if (EdgeCurve(v[0], v[3], K1, X)) { side_values[ {p, 3}] = X; }
         continue;
      }
      for (int i = 0; i < n; i++)
      {
         // local edge i: block i (dir 0, v_i -> c_i), then block i+1
         // (dir 1, v_(i+1) -> c_i) reversed; C0 at the cut
         const int pa = cell_patches[c][i], pb = cell_patches[c][(i + 1) % n];
         const Knots &Ka = sext.PatchKnots(pa, 0), &Kb = sext.PatchKnots(pb, 1);
         Vector ba, bb;
         DistinctValues(Ka, ba);
         DistinctValues(Kb, bb);
         const real_t La = ba(ba.Size() - 1) - ba(0);
         const real_t Lb = bb(bb.Size() - 1) - bb(0);
         Vector bp(ba.Size() + bb.Size() - 1);
         for (int k = 0; k < ba.Size(); k++) { bp(k) = ba(k) - ba(0); }
         for (int k = 1; k < bb.Size(); k++)
         {
            bp(ba.Size() - 1 + k) = La + Lb - (bb(bb.Size() - 1 - k) - bb(0));
         }
         const Knots kt = EdgeKnots(bp, q, ba.Size() - 1);
         DenseMatrix X;
         if (!EdgeCurve(v[i], v[(i + 1) % n], kt, X)) { continue; }
         const int na = Ka.NumBasis(), nb = Kb.NumBasis();
         MFEM_VERIFY(na + nb - 1 == X.Width(), "internal error: edge DOFs");
         DenseMatrix A(sdim + 1, na), B(sdim + 1, nb);
         for (int r = 0; r <= sdim; r++)
         {
            for (int k = 0; k < na; k++) { A(r, k) = X(r, k); }
            for (int k = 0; k < nb; k++) { B(r, k) = X(r, X.Width() - 1 - k); }
         }
         side_values[ {pa, 0}] = A;
         side_values[ {pb, 3}] = B;
      }
   }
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
         Vector s(n0), t(n1);
         for (int i = 0; i < n0; i++) { s(i) = (g0(i) - K0.Lo())/(K0.Hi() - K0.Lo()); }
         for (int j = 0; j < n1; j++) { t(j) = (g1(j) - K1.Lo())/(K1.Hi() - K1.Lo()); }
         // corners (homogeneous) 0: (0,0), 1: (n0-1,0), 2: (n0-1,n1-1),
         // 3: (0,n1-1); sides: given or straight between the corners
         Vector C[4];
         for (int r = 0; r < 4; r++)
         {
            C[r].SetSize(sdim + 1);
            for (int d = 0; d < sdim; d++) { C[r](d) = xv[qv[r]](d); }
            C[r](sdim) = 1.0;
         }
         DenseMatrix S[4];
         const int len[4] = {n0, n1, n0, n1};
         for (int sd = 0; sd < 4; sd++)
         {
            auto it = side_values.find({p, sd});
            if (it == side_values.end()) { continue; }
            S[sd] = it->second;
            MFEM_VERIFY(S[sd].Width() == len[sd], "internal error: side DOFs");
         }
         // corners of curved sides at the cuts (the cut vertices of curved
         // edges): from the curves
         auto SetCorner = [&](int r, int sd, int idx)
         {
            if (S[sd].Width() == 0) { return; }
            for (int d = 0; d <= sdim; d++) { C[r](d) = S[sd](d, idx); }
         };
         SetCorner(1, 0, n0 - 1);
         SetCorner(3, 3, n1 - 1);
         SetCorner(2, 1, n1 - 1);
         SetCorner(2, 2, n0 - 1);
         SetCorner(1, 1, 0);
         SetCorner(3, 2, 0);
         const int ca[4] = {0, 1, 3, 0}, cb[4] = {1, 2, 2, 3};
         for (int sd = 0; sd < 4; sd++)
         {
            if (S[sd].Width()) { continue; }
            const Vector &par = (sd % 2 == 0) ? s : t;
            S[sd].SetSize(sdim + 1, len[sd]);
            for (int k2 = 0; k2 < len[sd]; k2++)
            {
               for (int d = 0; d <= sdim; d++)
               {
                  S[sd](d, k2) = (1 - par(k2))*C[ca[sd]](d) + par(k2)*C[cb[sd]](d);
               }
            }
         }
         for (int j = 0; j < n1; j++)
         {
            for (int i = 0; i < n0; i++)
            {
               const int dof = map[i + n0*j];
               for (int d = 0; d <= sdim; d++)
               {
                  // Coons patch of the four sides
                  x0[d](dof) = (1 - t(j))*S[0](d, i) + t(j)*S[2](d, i) +
                               (1 - s(i))*S[3](d, j) + s(i)*S[1](d, j) -
                               ((1 - s(i))*(1 - t(j))*C[0](d) +
                                s(i)*(1 - t(j))*C[1](d) + s(i)*t(j)*C[2](d) +
                                (1 - s(i))*t(j)*C[3](d));
               }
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
   // the fixed DOFs (cell boundaries) must be reproduced by the smooth
   // space: e.g. an edge curve must be C^(q-1) at the cut points
   {
      real_t err = 0.0, sc = 0.0;
      for (int i = 0; i < ndofs; i++)
      {
         if (!fixed[i]) { continue; }
         for (int d = 0; d <= sdim; d++)
         {
            err = std::max(err, std::abs(xs[d](i) - x0[d](i)));
            sc = std::max(sc, std::abs(x0[d](i)));
         }
      }
      MFEM_VERIFY(err <= 1e-10*sc, "NGonMeshBuilder: the boundary of an n-gon "
                  "cell is not in its smooth space (an edge curve must be "
                  "C^(q-1) at the cut points); deviation " << err);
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


Mesh *ExtrudeNGonMesh(const Mesh &m2, const Vector &levels,
                      const Array<int> &spans, int bottom_attr, int top_attr)
{
   const MeshExtension *mx2 = m2.GetNURBSCore();
   MFEM_VERIFY(mx2 && mx2->GetNGonData() && m2.Dimension() == 2 &&
               m2.SpaceDimension() == 2, "ExtrudeNGonMesh: a 2D new-core "
               "NURBS mesh with n-gon cells in the plane is required");
   const int L = spans.Size();
   MFEM_VERIFY(L >= 1 && levels.Size() == L + 1, "ExtrudeNGonMesh: need "
               "levels.Size() == spans.Size() + 1 >= 2");
   for (int l = 0; l < L; l++)
   {
      MFEM_VERIFY(spans[l] >= 1 && levels(l + 1) > levels(l), "ExtrudeNGonMesh: "
                  "the levels must increase and the spans be positive");
   }
   const NGonData &nd2 = *mx2->GetNGonData();
   const Mesh &t2 = mx2->Topology();
   const Mesh &u2 = nd2.Cells();
   const SpaceSpec &g2 = m2.GetNURBSGeometrySpec();
   const int np2 = mx2->NumPatches();
   const int nv2 = t2.GetNV(), nu2 = u2.GetNV(), nc2 = u2.GetNE();
   const int q = g2.MaxDegree();
   Array<int> v;

   // 1. The expanded topology: the 2D patches x the layers.
   const int nbe = L*t2.GetNBE() + 2*np2;
   Mesh et(3, nv2*(L + 1), np2*L, nbe, 3);
   for (int l = 0; l <= L; l++)
   {
      // (the patch topology of a NURBS file may have no coordinates; the
      // vertices are recomputed from the control points in SetNURBSCore)
      for (int i = 0; i < nv2; i++) { et.AddVertex(0.0, 0.0, levels(l)); }
   }
   for (int l = 0; l < L; l++)
   {
      for (int p = 0; p < np2; p++)
      {
         t2.GetElementVertices(p, v);
         int h[8];
         for (int i = 0; i < 4; i++)
         {
            h[i] = v[i] + l*nv2;
            h[i + 4] = v[i] + (l + 1)*nv2;
         }
         et.AddHex(h, t2.GetAttribute(p));
      }
   }
   for (int l = 0; l < L; l++)
   {
      for (int b = 0; b < t2.GetNBE(); b++)
      {
         t2.GetBdrElementVertices(b, v);
         et.AddBdrQuad(v[0] + l*nv2, v[1] + l*nv2, v[1] + (l + 1)*nv2,
                       v[0] + (l + 1)*nv2, t2.GetBdrAttribute(b));
      }
   }
   for (int p = 0; p < np2; p++)
   {
      t2.GetElementVertices(p, v);
      et.AddBdrQuad(v[0], v[3], v[2], v[1], bottom_attr);
      et.AddBdrQuad(v[0] + L*nv2, v[1] + L*nv2, v[2] + L*nv2, v[3] + L*nv2,
                    top_attr);
   }
   et.FinalizeTopology(false);

   // 2. The mesh extension: the 2D breakpoints and degrees, uniform in z.
   std::unique_ptr<MeshExtension> mext(new MeshExtension(et));
   const int np = mext->NumPatches();
   MFEM_VERIFY(np == np2*L, "internal error: extruded patches");
   SpaceSpec geom;
   geom.cls.resize(mext->NumClasses());
   std::vector<bool> set(mext->NumClasses(), false);
   for (int l = 0; l < L; l++)
   {
      for (int p2 = 0; p2 < np2; p2++)
      {
         const int p = l*np2 + p2;
         for (int d = 0; d < 3; d++)
         {
            // in the patch direction
            Breakpoints bk;
            ClassSpace cs;
            if (d < 2)
            {
               const ClassDirection c2 = mx2->PatchDirection(p2, d);
               const Breakpoints &b2 = mx2->GetBreakpoints(c2.kclass);
               const ClassSpace &s2 = g2.cls[c2.kclass];
               bk.values = c2.reversed ? Reversed(b2.values) : b2.values;
               const int n = b2.NumValues();
               bk.inserted.SetSize(n);
               cs.degree = s2.degree;
               cs.mult.SetSize(n);
               for (int i = 0; i < n; i++)
               {
                  const int j = c2.reversed ? n - 1 - i : i;
                  bk.inserted[i] = b2.inserted[j];
                  cs.mult[i] = s2.mult[j];
               }
            }
            else
            {
               const int s = spans[l];
               bk.values.SetSize(s + 1);
               for (int i = 0; i <= s; i++) { bk.values(i) = i; }
               bk.inserted.SetSize(s + 1);
               bk.inserted = false;
               cs.degree = q;
               cs.mult.SetSize(s + 1);
               cs.mult = 1;
               cs.mult[0] = cs.mult[s] = q + 1;
            }
            const ClassDirection cd = mext->PatchDirection(p, d);
            if (cd.reversed)
            {
               bk.values = Reversed(bk.values);
               const int n = bk.values.Size();
               for (int i = 0; i < n/2; i++)
               {
                  std::swap(bk.inserted[i], bk.inserted[n - 1 - i]);
                  std::swap(cs.mult[i], cs.mult[n - 1 - i]);
               }
            }
            if (set[cd.kclass])
            {
               const Breakpoints &b0 = mext->GetBreakpoints(cd.kclass);
               bool same = SameBreakpoints(bk.values, b0.values) &&
                           std::abs(bk.values(0) - b0.values(0)) < 1e-12 &&
                           geom.cls[cd.kclass].degree == cs.degree;
               for (int i = 0; same && i < cs.mult.Size(); i++)
               {
                  same = (cs.mult[i] == geom.cls[cd.kclass].mult[i]) &&
                         (bk.inserted[i] == b0.inserted[i]);
               }
               MFEM_VERIFY(same, "ExtrudeNGonMesh: inconsistent knots in "
                           "knot class " << cd.kclass);
               continue;
            }
            mext->SetBreakpoints(cd.kclass, bk);
            geom.cls[cd.kclass] = cs;
            set[cd.kclass] = true;
         }
      }
   }
   mext->Finalize();

   // 3. The user topology: hexahedra, prisms, extruded polygons.
   int nbu = L*u2.GetNBE() + 2*nc2;
   Mesh u3(3, nu2*(L + 1), nc2*L, nbu, 3);
   for (int l = 0; l <= L; l++)
   {
      for (int i = 0; i < nu2; i++)
      {
         const real_t *x = u2.GetVertex(i);
         u3.AddVertex(x[0], x[1], levels(l));
      }
   }
   for (int l = 0; l < L; l++)
   {
      for (int c = 0; c < nc2; c++)
      {
         u2.GetElementVertices(c, v);
         const int n = v.Size(), lo = l*nu2, hi = (l + 1)*nu2;
         const int attr = u2.GetAttribute(c);
         if (n == 4 || n == 3)
         {
            int h[8];
            for (int i = 0; i < n; i++) { h[i] = v[i] + lo; h[i + n] = v[i] + hi; }
            if (n == 4) { u3.AddHex(h, attr); }
            else { u3.AddWedge(h, attr); }
            continue;
         }
         Array<int> fs(n + 2), fv;
         fs = 4;
         fs[0] = fs[1] = n;
         for (int i = n - 1; i >= 0; i--) { fv.Append(v[i] + lo); }
         for (int i = 0; i < n; i++) { fv.Append(v[i] + hi); }
         for (int i = 0; i < n; i++)
         {
            const int a = v[i], b = v[(i + 1) % n];
            fv.Append(a + lo);
            fv.Append(b + lo);
            fv.Append(b + hi);
            fv.Append(a + hi);
         }
         u3.AddElement(new Polyhedron(fs, fv, attr));
      }
   }
   for (int l = 0; l < L; l++)
   {
      for (int b = 0; b < u2.GetNBE(); b++)
      {
         u2.GetBdrElementVertices(b, v);
         u3.AddBdrQuad(v[0] + l*nu2, v[1] + l*nu2, v[1] + (l + 1)*nu2,
                       v[0] + (l + 1)*nu2, u2.GetBdrAttribute(b));
      }
   }
   for (int s = 0; s < 2; s++)
   {
      for (int c = 0; c < nc2; c++)
      {
         u2.GetElementVertices(c, v);
         const int n = v.Size();
         Array<int> f(n);
         for (int i = 0; i < n; i++)
         {
            f[i] = (s == 0) ? v[(n - i) % n] : v[i] + L*nu2;
         }
         const int attr = (s == 0) ? bottom_attr : top_attr;
         if (n == 3) { u3.AddBdrTriangle(f.GetData(), attr); }
         else if (n == 4) { u3.AddBdrQuad(f.GetData(), attr); }
         else { u3.AddBdrElement(new Polygon(f, attr)); }
      }
   }
   u3.FinalizeTopology(false);
   std::map<std::vector<int>, int> face_of;
   for (int f = 0; f < u3.GetNumFaces(); f++)
   {
      u3.GetFaceVertices(f, v);
      std::vector<int> key(v.begin(), v.end());
      std::sort(key.begin(), key.end());
      face_of[key] = f;
   }

   // 4. The n-gon data.
   NGonData *nd = new NGonData(u3);
   for (int l = 0; l < L; l++)
   {
      for (int c = 0; c < nc2; c++)
      {
         Array<int> cp(nd2.CellPatches(c));
         for (int &p : cp) { p += l*np2; }
         nd->SetCellPatches(l*nc2 + c, cp);
      }
      for (int g = 0; g < nd2.NumNGons(); g++)
      {
         const NGonCell &c2 = nd2.NGon(g);
         NGonCell c3;
         c3.element = l*nc2 + c2.element;
         c3.geom = (c2.blocks.Size() == 3) ? Geometry::PRISM :
                   Geometry::POLYHEDRON;
         c3.kind = NGonKind::Extruded;
         c3.continuity = c2.continuity;
         c2.blocks.Copy(c3.blocks);
         for (int &b : c3.blocks) { b += l*np2; }
         c3.nhalves = c2.nhalves;
         c3.half.SetSize(3*c2.blocks.Size());
         for (int b = 0; b < c2.blocks.Size(); b++)
         {
            c3.half[3*b] = c2.Half(b, 0, 2);
            c3.half[3*b + 1] = c2.Half(b, 1, 2);
            c3.half[3*b + 2] = -1;
         }
         c3.cuts = c2.cuts;
         nd->AddNGon(c3);
      }
      for (int i = 0; i < nd2.NumComposite(); i++)
      {
         const CompositeInterface &I2 = nd2.Composite(i);
         CompositeInterface I;
         u2.GetEdgeVertices(I2.user_face, v);
         std::vector<int> key = {v[0] + l*nu2, v[1] + l*nu2,
                                 v[0] + (l + 1)*nu2, v[1] + (l + 1)*nu2
                                };
         std::sort(key.begin(), key.end());
         auto it = face_of.find(key);
         MFEM_VERIFY(it != face_of.end(), "internal error: extruded face");
         I.user_face = it->second;
         I.conforming = I2.conforming;
         I.pyramid_base = false;
         for (int s = 0; s < 2; s++)
         {
            for (CompositePiece P : I2.side[s])
            {
               // axis 0: along the user edge (from its first vertex), axis 1:
               // z
               P.patch += l*np2;
               P.dir[1] = 2;
               P.sgn[1] = 1;
               P.lo[1] = 0.0;
               P.hi[1] = 1.0;
               I.side[s].push_back(P);
            }
         }
         nd->AddComposite(I);
      }
   }
   mext->SetNGonData(nd);

   // 5. Control points: the 2D net times the linear map in z.
   SpaceExtension sext2(*mx2, g2, true);
   const GridFunction &X2 = *m2.GetNodes();
   const GridFunction &W2 = *m2.GetNURBSWeights();
   const FiniteElementSpace &xfes = *X2.FESpace();
   std::vector<Vector> nets(np);
   for (int l = 0; l < L; l++)
   {
      const int s = spans[l];
      Vector bp(s + 1);
      for (int i = 0; i <= s; i++) { bp(i) = i; }
      Array<int> mult(s + 1);
      mult = 1;
      mult[0] = mult[s] = q + 1;
      const Knots Kz(q, bp, mult);
      Vector gz;
      Kz.Greville(gz);
      const int nz = Kz.NumBasis();
      for (int p2 = 0; p2 < np2; p2++)
      {
         const Array<int> &map = sext2.PatchDofMap(p2);
         const int n2 = map.Size(), n = n2*nz;
         Vector &net = nets[l*np2 + p2];
         net.SetSize(4*n);
         for (int k = 0; k < nz; k++)
         {
            const real_t z = levels(l) + (levels(l + 1) - levels(l))*gz(k)/s;
            for (int t = 0; t < n2; t++)
            {
               const real_t w = W2(map[t]);
               const int t3 = t + n2*k;
               net(0*n + t3) = X2(xfes.DofToVDof(map[t], 0));
               net(1*n + t3) = X2(xfes.DofToVDof(map[t], 1));
               net(2*n + t3) = w*z;
               net(3*n + t3) = w;
            }
         }
      }
   }

   Mesh *mesh = new Mesh;
   mesh->SetNURBSCore(mext.release(), geom, 3, nets);
   real_t jmin = infinity();
   for (int e = 0; e < mesh->GetNE(); e++)
   {
      ElementTransformation *T = mesh->GetElementTransformation(e);
      const IntegrationRule &ir = IntRules.Get(mesh->GetElementGeometry(e),
                                               2*q + 2);
      for (int i = 0; i < ir.GetNPoints(); i++)
      {
         T->SetIntPoint(&ir.IntPoint(i));
         jmin = std::min(jmin, T->Weight());
      }
   }
   MFEM_VERIFY(jmin > 0.0, "ExtrudeNGonMesh: non-positive Jacobian");
   const std::string note = mesh->NURBSDGFallbackNote();
   if (!note.empty()) { mfem::out << note << '\n'; }
   return mesh;
}

} // namespace nurbs

} // namespace mfem
