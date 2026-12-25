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

// The 3D n-gon generator (ngon/IMPLEMENTATION.md, sections 5 and 6).

#include "ngon_builder.hpp"
#include "ngon_builder_internal.hpp"
#include "ngon.hpp"
#include "mesh_ext.hpp"
#include "spec.hpp"
#include "../mesh.hpp"
#include "../polygon.hpp"
#include "../polyhedron.hpp"
#include "../../fem/nurbs/space_ext.hpp"
#include "../../fem/nurbs/ngon_space.hpp"
#include "../../fem/geom.hpp"
#include "../../fem/intrules.hpp"
#include "../../fem/eltrans.hpp"
#include "../../linalg/solvers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <set>
#include <sstream>

namespace mfem
{

namespace nurbs
{

using namespace ngon_internal;

namespace
{

/// Reference coordinates of the MFEM hexahedron vertices.
const int hex_ref[8][3] =
{
   {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
   {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}
};

int HexVertexAt(int i, int j, int k)
{
   for (int v = 0; v < 8; v++)
   {
      if (hex_ref[v][0] == i && hex_ref[v][1] == j && hex_ref[v][2] == k)
      {
         return v;
      }
   }
   return -1;
}

real_t Triple(const Vector &a, const Vector &b, const Vector &c,
              const Vector &o)
{
   real_t u[3], v[3], w[3];
   for (int d = 0; d < 3; d++)
   {
      u[d] = a(d) - o(d);
      v[d] = b(d) - o(d);
      w[d] = c(d) - o(d);
   }
   return u[0]*(v[1]*w[2] - v[2]*w[1]) - u[1]*(v[0]*w[2] - v[2]*w[0]) +
          u[2]*(v[0]*w[1] - v[1]*w[0]);
}

/// Breakpoints along the edge from the corner with half @a xa to the corner
/// with half @a xb: xa | rev(xb); @a tau: the cut's relative position.
Vector EdgeFromHalves(const Vector &xa, const Vector &xb, real_t &tau)
{
   const real_t L1 = xa(xa.Size() - 1) - xa(0), L2 = xb(xb.Size() - 1) - xb(0);
   Vector bp(xa.Size() + xb.Size() - 1);
   for (int k = 0; k < xa.Size(); k++) { bp(k) = xa(k) - xa(0); }
   for (int k = 1; k < xb.Size(); k++)
   {
      bp(xa.Size() - 1 + k) = L1 + L2 - (xb(xb.Size() - 1 - k) - xb(0));
   }
   tau = L1/(L1 + L2);
   return bp;
}

std::vector<int> SortedKey(const std::vector<int> &l)
{
   std::vector<int> k(l);
   std::sort(k.begin(), k.end());
   return k;
}

struct UF
{
   std::vector<int> par;
   int Add() { par.push_back(static_cast<int>(par.size())); return par.back(); }
   int Find(int x) { while (par[x] != x) { x = par[x] = par[par[x]]; } return x; }
   void Union(int a, int b)
   {
      a = Find(a);
      b = Find(b);
      if (a != b) { par[std::max(a, b)] = std::min(a, b); }
   }
};

} // namespace

// ---------------------------------------------------------------------------
// Cells

int NGonMeshBuilder::AddHex(const Array<int> &v, int attr)
{
   MFEM_VERIFY(dim == 3 && v.Size() == 8, "NGonMeshBuilder::AddHex: 3D, 8 "
               "vertices");
   Cell3 c;
   c.geom = Geometry::CUBE;
   v.Copy(c.v);
   c.attr = attr;
   typedef Geometry::Constants<Geometry::CUBE> G;
   for (int f = 0; f < G::NumFaces; f++)
   {
      std::vector<int> l;
      for (int k = 0; k < 4; k++) { l.push_back(v[G::FaceVert[f][k]]); }
      c.faces.push_back(l);
   }
   cells3.push_back(c);
   return NumUserCells3() - 1;
}

int NGonMeshBuilder::AddTet(const Array<int> &v, int attr)
{
   MFEM_VERIFY(dim == 3 && v.Size() == 4, "NGonMeshBuilder::AddTet: 3D, 4 "
               "vertices");
   Cell3 c;
   c.geom = Geometry::TETRAHEDRON;
   v.Copy(c.v);
   c.attr = attr;
   typedef Geometry::Constants<Geometry::TETRAHEDRON> G;
   for (int f = 0; f < G::NumFaces; f++)
   {
      std::vector<int> l;
      for (int k = 0; k < 3; k++) { l.push_back(v[G::FaceVert[f][k]]); }
      c.faces.push_back(l);
   }
   cells3.push_back(c);
   return NumUserCells3() - 1;
}

int NGonMeshBuilder::AddPrism(const Array<int> &v, int attr)
{
   MFEM_VERIFY(dim == 3 && v.Size() == 6, "NGonMeshBuilder::AddPrism: 3D, 6 "
               "vertices");
   Cell3 c;
   c.geom = Geometry::PRISM;
   v.Copy(c.v);
   c.attr = attr;
   typedef Geometry::Constants<Geometry::PRISM> G;
   for (int f = 0; f < G::NumFaces; f++)
   {
      std::vector<int> l;
      for (int k = 0; k < 4; k++)
      {
         if (G::FaceVert[f][k] >= 0) { l.push_back(v[G::FaceVert[f][k]]); }
      }
      c.faces.push_back(l);
   }
   cells3.push_back(c);
   return NumUserCells3() - 1;
}

int NGonMeshBuilder::AddPyramid(const Array<int> &v, int attr)
{
   MFEM_VERIFY(dim == 3 && v.Size() == 5, "NGonMeshBuilder::AddPyramid: 3D, "
               "5 vertices");
   // two tetrahedra, split along the base diagonal (v0, v2)
   Pyramid P;
   v.Copy(P.v);
   P.attr = attr;
   const int t1[4] = {v[0], v[1], v[2], v[4]}, t2[4] = {v[0], v[2], v[3], v[4]};
   P.tet[0] = static_cast<int>(cells3.size());
   AddTet(Array<int>(const_cast<int*>(t1), 4), attr);
   P.tet[1] = static_cast<int>(cells3.size());
   AddTet(Array<int>(const_cast<int*>(t2), 4), attr);
   const int k = static_cast<int>(pyramids.size());
   cells3[P.tet[0]].pyramid = k;
   cells3[P.tet[1]].pyramid = k;
   pyramids.push_back(P);
   return NumUserCells3() - 1;
}

int NGonMeshBuilder::AddPolyhedron(const std::vector<Array<int>> &faces,
                                   int attr)
{
   MFEM_VERIFY(dim == 3 && faces.size() >= 4, "NGonMeshBuilder::"
               "AddPolyhedron: 3D, at least 4 faces");
   Cell3 c;
   c.geom = Geometry::POLYHEDRON;
   c.attr = attr;
   for (const Array<int> &f : faces)
   {
      MFEM_VERIFY(f.Size() >= 3, "NGonMeshBuilder::AddPolyhedron: a face "
                  "needs 3 vertices");
      std::vector<int> l(f.begin(), f.end());
      c.faces.push_back(l);
      for (int x : f) { if (c.v.Find(x) < 0) { c.v.Append(x); } }
   }
   cells3.push_back(c);
   return NumUserCells3() - 1;
}

void NGonMeshBuilder::SetBoundaryAttribute(const Array<int> &face, int attr)
{
   std::vector<int> l(face.begin(), face.end());
   bdr_attr3[SortedKey(l)] = attr;
}

// ---------------------------------------------------------------------------
// Build3D

Mesh *NGonMeshBuilder::Build3D()
{
   const int nv = static_cast<int>(verts.size());
   const int nc = static_cast<int>(cells3.size());
   const int q = degree;
   MFEM_VERIFY(nc > 0, "NGonMeshBuilder: no cells");
   std::ostringstream rep;

   // 1. User edges and faces.
   std::map<std::pair<int, int>, int> edge_id;
   std::vector<std::pair<int, int>> edges;
   auto EKey = [](int a, int b) { return std::make_pair(std::min(a, b), std::max(a, b)); };
   auto EdgeOf = [&](int a, int b)
   {
      auto it = edge_id.find(EKey(a, b));
      MFEM_VERIFY(it != edge_id.end(), "internal error: edge");
      return it->second;
   };
   // per sorted face key: the (cell, local face) incidences
   std::map<std::vector<int>, std::vector<std::pair<int, int>>> face_cells;
   enum Kind { Ord = 0, Corner = 1, Prism = 2 };
   std::vector<int> kind(nc);
   for (int c = 0; c < nc; c++)
   {
      const Cell3 &C = cells3[c];
      kind[c] = (C.geom == Geometry::CUBE) ? Ord :
                (C.geom == Geometry::PRISM) ? Prism : Corner;
      for (int f = 0; f < (int) C.faces.size(); f++)
      {
         const std::vector<int> &l = C.faces[f];
         face_cells[SortedKey(l)].push_back({c, f});
         for (size_t k = 0; k < l.size(); k++)
         {
            const auto key = EKey(l[k], l[(k + 1) % l.size()]);
            if (!edge_id.count(key))
            {
               edge_id[key] = static_cast<int>(edges.size());
               edges.push_back(key);
            }
         }
      }
      for (int x : C.v)
      {
         MFEM_VERIFY(0 <= x && x < nv, "NGonMeshBuilder: invalid vertex");
      }
   }
   const int ne = static_cast<int>(edges.size());
   for (auto &fc : face_cells)
   {
      MFEM_VERIFY(fc.second.size() <= 2, "NGonMeshBuilder: a face is shared "
                  "by more than two cells");
   }

   // pyramids (two tets each): the base is on the boundary or the base of
   // another pyramid split along the same diagonal
   std::set<std::vector<int>> pyr_base_tri; // base triangles (sorted keys)
   for (int k = 0; k < (int) pyramids.size(); k++)
   {
      const Array<int> &v = pyramids[k].v;
      std::vector<int> quad = {v[0], v[1], v[2], v[3]};
      MFEM_VERIFY(!face_cells.count(SortedKey(quad)), "NGonMeshBuilder: the "
                  "base of pyramid " << k << " is shared with a quadrilateral "
                  "face; coupling the split base of a pyramid to an unsplit "
                  "quadrilateral (DG) needs a non-affine overlay and is not "
                  "implemented (open question)");
      const std::vector<int> tri[2] = {{v[0], v[1], v[2]}, {v[0], v[2], v[3]}};
      for (const std::vector<int> &t : tri)
      {
         pyr_base_tri.insert(SortedKey(t));
      }
      for (int j = 0; j < k; j++)
      {
         const Array<int> &w = pyramids[j].v;
         std::vector<int> qj = {w[0], w[1], w[2], w[3]};
         if (SortedKey(qj) != SortedKey(quad)) { continue; }
         const std::vector<int> dk = SortedKey(std::vector<int>({v[0], v[2]}));
         const std::vector<int> dj = SortedKey(std::vector<int>({w[0], w[2]}));
         MFEM_VERIFY(dk == dj, "NGonMeshBuilder: pyramids " << j << " and "
                     << k << " share their base but split it along different "
                     "diagonals (list the base from the same diagonal)");
      }
   }
   // the boundary attribute of a pyramid base applies to its two triangles
   for (const Pyramid &P : pyramids)
   {
      std::vector<int> quad = {P.v[0], P.v[1], P.v[2], P.v[3]};
      auto it = bdr_attr3.find(SortedKey(quad));
      if (it == bdr_attr3.end()) { continue; }
      const std::vector<int> tri[2] = {{P.v[0], P.v[1], P.v[2]},
         {P.v[0], P.v[2], P.v[3]}
      };
      for (const std::vector<int> &t : tri) { bdr_attr3[SortedKey(t)] = it->second; }
   }

   // orientation of the ordinary and prism cells, and tets
   for (int c = 0; c < nc; c++)
   {
      const Cell3 &C = cells3[c];
      const Array<int> &v = C.v;
      real_t t = 1.0;
      if (C.geom == Geometry::CUBE)
      {
         t = Triple(verts[v[1]], verts[v[3]], verts[v[4]], verts[v[0]]);
      }
      else if (C.geom == Geometry::PRISM || C.geom == Geometry::TETRAHEDRON)
      {
         t = Triple(verts[v[1]], verts[v[2]], verts[v[3]], verts[v[0]]);
      }
      MFEM_VERIFY(t > 0.0, "NGonMeshBuilder: cell " << c << " has a negative "
                  "orientation (MFEM vertex order expected)");
   }

   // 2. Corner cells: one hex block per corner, one half per face.
   struct CornerInfo
   {
      // per corner (local vertex index): the 3 neighbours (right-handed)
      // and the face carried by direction d (the face containing the other
      // two edges)
      std::vector<std::array<int, 3>> w, F;
      std::vector<Vector> half; // per face
   };
   std::vector<CornerInfo> corner(nc);
   // prisms: the 3 halves of the triangle (2D rule)
   std::vector<std::vector<Vector>> prism_half(nc);
   for (int c = 0; c < nc; c++)
   {
      const Cell3 &C = cells3[c];
      if (kind[c] == Prism)
      {
         const Array<int> &v = C.v;
         Array<int> nbot(3), s;
         for (int i = 0; i < 3; i++)
         {
            nbot[i] = Spans(v[i], v[(i + 1) % 3]);
            MFEM_VERIFY(Spans(v[i + 3], v[(i + 1) % 3 + 3]) == nbot[i],
                        "NGonMeshBuilder: prism " << c << ": the top and "
                        "bottom edges need the same span counts");
         }
         MFEM_VERIFY(Spans(v[0], v[3]) == Spans(v[1], v[4]) &&
                     Spans(v[0], v[3]) == Spans(v[2], v[5]), "NGonMeshBuilder:"
                     " prism " << c << ": the vertical edges need the same "
                     "span counts");
         std::string note;
         MFEM_VERIFY(SolveHalves(nbot, s, note), "NGonMeshBuilder: prism " << c
                     << ": the edge span counts have no solution n_i = "
                     "s_(i-1) + s_(i+1) in positive integers");
         for (int i = 0; i < 3; i++)
         {
            prism_half[c].push_back(HalfBreakpoints(s[i], q, cap));
         }
         rep << "cell " << c << " (prism): halves s = (" << s[0] << ", "
             << s[1] << ", " << s[2] << ")\n";
         continue;
      }
      if (kind[c] != Corner) { continue; }
      CornerInfo &I = corner[c];
      const int nf = static_cast<int>(C.faces.size());
      const int ncv = C.v.Size();
      I.w.resize(ncv);
      I.F.resize(ncv);
      for (int i = 0; i < ncv; i++)
      {
         const int v = C.v[i];
         // the neighbours of v in its faces
         std::vector<int> nb, vf;
         for (int f = 0; f < nf; f++)
         {
            const std::vector<int> &l = C.faces[f];
            const int n = static_cast<int>(l.size());
            for (int k = 0; k < n; k++)
            {
               if (l[k] != v) { continue; }
               vf.push_back(f);
               for (int x : {l[(k + 1) % n], l[(k + n - 1) % n]})
               {
                  if (std::find(nb.begin(), nb.end(), x) == nb.end()) { nb.push_back(x); }
               }
            }
         }
         MFEM_VERIFY(nb.size() == 3 && vf.size() == 3, "NGonMeshBuilder: cell "
                     << c << " is not a simple polyhedron (vertex " << v
                     << " has " << nb.size() << " edges)");
         if (Triple(verts[nb[0]], verts[nb[1]], verts[nb[2]], verts[v]) < 0.0)
         {
            std::swap(nb[1], nb[2]);
         }
         for (int d = 0; d < 3; d++)
         {
            I.w[i][d] = nb[d];
            // the face at v containing the two other edges
            const int a = nb[(d + 1) % 3], b = nb[(d + 2) % 3];
            int face = -1;
            for (int f : vf)
            {
               const std::vector<int> &l = C.faces[f];
               if (std::find(l.begin(), l.end(), a) != l.end() &&
                   std::find(l.begin(), l.end(), b) != l.end()) { face = f; }
            }
            MFEM_VERIFY(face >= 0, "internal error: corner faces");
            I.F[i][d] = face;
         }
      }
      // halves: spans(v, w) = x_F(v) + x_F(w), one unknown per face
      std::vector<std::array<int, 3>> eq; // (face a, face b, spans)
      for (int i = 0; i < ncv; i++)
      {
         for (int d = 0; d < 3; d++)
         {
            const int w = I.w[i][d];
            const int j = C.v.Find(w);
            if (C.v[i] > w) { continue; }
            int dw = -1;
            for (int e = 0; e < 3; e++) { if (I.w[j][e] == C.v[i]) { dw = e; } }
            eq.push_back({I.F[i][d], I.F[j][dw], Spans(C.v[i], w)});
         }
      }
      const int m = static_cast<int>(eq.size());
      DenseMatrix A(m, nf);
      A = 0.0;
      Vector rhs(m);
      real_t mean = 0.0;
      for (int r = 0; r < m; r++)
      {
         A(r, eq[r][0]) += 1.0;
         A(r, eq[r][1]) += 1.0;
         rhs(r) = eq[r][2];
         mean += 0.5*eq[r][2]/m;
      }
      // the solution closest to equal halves (regularised least squares)
      Vector x0(nf), r0(m), d(nf), Atr(nf);
      x0 = mean;
      A.Mult(x0, r0);
      subtract(rhs, r0, r0);
      DenseMatrix AtA(nf);
      MultAtB(A, A, AtA);
      for (int k = 0; k < nf; k++) { AtA(k, k) += 1e-9; }
      A.MultTranspose(r0, Atr);
      DenseMatrixInverse inv(AtA);
      inv.Mult(Atr, d);
      Array<int> s(nf);
      bool ok = true;
      for (int k = 0; k < nf; k++)
      {
         s[k] = static_cast<int>(std::lround(x0(k) + d(k)));
         ok = ok && s[k] >= 1;
      }
      for (int r = 0; r < m; r++)
      {
         ok = ok && (s[eq[r][0]] + s[eq[r][1]] == eq[r][2]);
      }
      MFEM_VERIFY(ok, "NGonMeshBuilder: cell " << c << " (" << ncv
                  << " corners): the edge span counts have no solution "
                  "n_vw = x_F(v) + x_F(w) in positive integers (try equal "
                  "even counts on all edges)");
      for (int k = 0; k < nf; k++) { I.half.push_back(HalfBreakpoints(s[k], q, cap)); }
      rep << "cell " << c << " (" << ncv << " corners, " << nf << " faces): "
          "halves x = (";
      for (int k = 0; k < nf; k++) { rep << (k ? ", " : "") << s[k]; }
      rep << ")\n";
   }

   // the halves at the two ends of a cut edge (v, w) of n-gon cell c (false:
   // the edge is not cut)
   auto EdgeHalves = [&](int c, int v, int w, Vector &xv, Vector &xw)
   {
      const Cell3 &C = cells3[c];
      if (kind[c] == Corner)
      {
         const CornerInfo &I = corner[c];
         const int i = C.v.Find(v), j = C.v.Find(w);
         if (i < 0 || j < 0) { return false; }
         int dv = -1, dw = -1;
         for (int e = 0; e < 3; e++)
         {
            if (I.w[i][e] == w) { dv = e; }
            if (I.w[j][e] == v) { dw = e; }
         }
         if (dv < 0) { return false; }
         xv = I.half[I.F[i][dv]];
         xw = I.half[I.F[j][dw]];
         return true;
      }
      if (kind[c] == Prism)
      {
         const Array<int> &p = C.v;
         for (int t = 0; t < 2; t++)
         {
            for (int i = 0; i < 3; i++)
            {
               const int a = p[i + 3*t], b = p[(i + 1) % 3 + 3*t];
               // edge e_i = H_(i-1) | rev(H_(i+1)) from v_i
               const Vector &ha = prism_half[c][(i + 2) % 3];
               const Vector &hb = prism_half[c][(i + 1) % 3];
               if (a == v && b == w) { xv = ha; xw = hb; return true; }
               if (a == w && b == v) { xv = hb; xw = ha; return true; }
            }
         }
      }
      return false;
   };
   // breakpoints from v to w of a cut edge of cell c, and the cut position
   auto EdgeReq = [&](int c, int v, int w, Vector &bp, real_t &tau)
   {
      Vector xv, xw;
      if (!EdgeHalves(c, v, w, xv, xw)) { return false; }
      bp = EdgeFromHalves(xv, xw, tau);
      return true;
   };

   // 3. Knot classes of the uncut edges (hexahedra, prism heights).
   FlipUF uf(ne);
   std::vector<bool> uncut(ne, false);
   auto Dir = [&](int e, int from) { return (edges[e].first == from) ? 0 : 1; };
   for (int c = 0; c < nc; c++)
   {
      const Array<int> &v = cells3[c].v;
      if (kind[c] == Ord)
      {
         for (int d = 0; d < 3; d++)
         {
            int first = -1, ffrom = -1;
            for (int a = 0; a < 8; a++)
            {
               if (hex_ref[a][d] != 0) { continue; }
               int r[3] = {hex_ref[a][0], hex_ref[a][1], hex_ref[a][2]};
               r[d] = 1;
               const int b = HexVertexAt(r[0], r[1], r[2]);
               const int e = EdgeOf(v[a], v[b]);
               uncut[e] = true;
               if (first < 0) { first = e; ffrom = v[a]; continue; }
               uf.Union(first, e, Dir(first, ffrom) ^ Dir(e, v[a]));
            }
         }
      }
      else if (kind[c] == Prism)
      {
         const int e0 = EdgeOf(v[0], v[3]);
         uncut[e0] = true;
         for (int i = 1; i < 3; i++)
         {
            const int e = EdgeOf(v[i], v[i + 3]);
            uncut[e] = true;
            uf.Union(e0, e, Dir(e0, v[0]) ^ Dir(e, v[i]));
         }
      }
   }
   // requirements of the n-gon cells on the edges of faces they share with
   // hexahedra (the hexahedron's knots must be the concatenated halves)
   std::map<int, Vector> class_bp;
   for (auto &fc : face_cells)
   {
      if (fc.second.size() != 2) { continue; }
      const int c1 = fc.second[0].first, c2 = fc.second[1].first;
      if ((kind[c1] == Ord) == (kind[c2] == Ord)) { continue; }
      const int cn = (kind[c1] == Ord) ? c2 : c1;
      const std::vector<int> &l = cells3[cn].faces[(cn == c1) ?
                                                   fc.second[0].second : fc.second[1].second];
      for (size_t k = 0; k < l.size(); k++)
      {
         const int a = l[k], b = l[(k + 1) % l.size()];
         const int e = EdgeOf(a, b);
         Vector bp;
         real_t tau;
         if (!EdgeReq(cn, edges[e].first, edges[e].second, bp, tau)) { continue; }
         int f;
         const int r = uf.Find(e, f);
         if (!class_bp.count(r)) { class_bp[r] = f ? Reversed(bp) : bp; }
      }
   }
   auto EdgeBreakpoints = [&](int e) // in the direction of the user edge
   {
      int f;
      const int r = uf.Find(e, f);
      auto it = class_bp.find(r);
      if (it != class_bp.end()) { return f ? Reversed(it->second) : it->second; }
      const int n = Spans(edges[e].first, edges[e].second);
      Vector b(n + 1);
      for (int i = 0; i <= n; i++) { b(i) = i; }
      return b;
   };
   auto EdgeBp = [&](int a, int b) // from a to b
   {
      const int e = EdgeOf(a, b);
      Vector bp = EdgeBreakpoints(e);
      return (edges[e].first == a) ? bp : Reversed(bp);
   };
   for (int e = 0; e < ne; e++)
   {
      if (!uncut[e]) { continue; }
      MFEM_VERIFY(EdgeBreakpoints(e).Size() - 1 == Spans(edges[e].first,
                                                         edges[e].second),
                  "NGonMeshBuilder: edge (" << edges[e].first << ", "
                  << edges[e].second << ") has a span count different from "
                  "its parallel edges (or from the n-gon halves)");
   }

   // 4. Faces: glued, composite (conforming / DG), boundary.
   enum FaceType { Boundary = 0, Plain = 1, Glued = 2, Conf = 3, DG = 4 };
   std::map<std::vector<int>, int> face_type;
   for (auto &fc : face_cells)
   {
      if (fc.second.size() == 1) { face_type[fc.first] = Boundary; continue; }
      const int c1 = fc.second[0].first, c2 = fc.second[1].first;
      const std::vector<int> &l1 = cells3[c1].faces[fc.second[0].second];
      if (kind[c1] == Ord && kind[c2] == Ord) { face_type[fc.first] = Plain; continue; }
      if (kind[c1] == Ord || kind[c2] == Ord)
      {
         const int cn = (kind[c1] == Ord) ? c2 : c1;
         // Conforming where the hexahedron's edge knots are the n-gon's
         // half | rev(half); otherwise DG. The DG fallback is a stopgap in
         // H1: not the desired result, needs further research.
         bool conf = true;
         for (size_t k = 0; k < l1.size(); k++)
         {
            const int a = l1[k], b = l1[(k + 1) % l1.size()];
            Vector bp;
            real_t tau;
            if (!EdgeReq(cn, a, b, bp, tau)) { continue; }
            conf = conf && SameBreakpoints(bp, EdgeBp(a, b));
         }
         face_type[fc.first] = conf ? Conf : DG;
         continue;
      }
      // two n-gon cells: glued if the cut data agree on every edge (also
      // rotated / reflected: compared edge by edge)
      bool same = true;
      for (size_t k = 0; k < l1.size(); k++)
      {
         const int a = l1[k], b = l1[(k + 1) % l1.size()];
         Vector b1, b2;
         real_t t1 = 0, t2 = 0;
         const bool x1 = EdgeReq(c1, a, b, b1, t1), x2 = EdgeReq(c2, a, b, b2, t2);
         same = same && (x1 == x2) && (!x1 || (SameBreakpoints(b1, b2) &&
                                               std::abs(t1 - t2) < 1e-12));
      }
      if (same) { face_type[fc.first] = Glued; continue; }
      MFEM_VERIFY(l1.size() == 4, "NGonMeshBuilder: cells " << c1 << " and "
                  << c2 << " share a face with " << l1.size() << " vertices "
                  "and different cut data; non-matching triangular/polygonal "
                  "faces between n-gon cells are not supported (open "
                  "question: overlay of two sub-quad decompositions)");
      face_type[fc.first] = DG;
   }

   // 5. Expanded vertices: edge cuts, face centres, cell centres.
   std::vector<Vector> xv(verts);
   auto NewVertex = [&](const Vector &x)
   {
      xv.push_back(x);
      return static_cast<int>(xv.size()) - 1;
   };
   // edge cut incidences (cell, edge), joined across glued faces
   UF cut_uf;
   std::map<std::pair<int, int>, int> cut_inc;
   auto CutInc = [&](int c, int e)
   {
      auto it = cut_inc.find({c, e});
      if (it != cut_inc.end()) { return it->second; }
      const int id = cut_uf.Add();
      cut_inc[ {c, e}] = id;
      return id;
   };
   UF fcen_uf;
   std::map<std::pair<int, int>, int> fcen_inc; // (cell, local face)
   auto FcenInc = [&](int c, int f)
   {
      auto it = fcen_inc.find({c, f});
      if (it != fcen_inc.end()) { return it->second; }
      const int id = fcen_uf.Add();
      fcen_inc[ {c, f}] = id;
      return id;
   };
   auto HasCentre = [&](int c, int f)
   {
      return kind[c] == Corner || (kind[c] == Prism && f < 2);
   };
   for (int c = 0; c < nc; c++)
   {
      if (kind[c] == Ord) { continue; }
      const Cell3 &C = cells3[c];
      for (int f = 0; f < (int) C.faces.size(); f++)
      {
         if (HasCentre(c, f)) { FcenInc(c, f); }
         const std::vector<int> &l = C.faces[f];
         for (size_t k = 0; k < l.size(); k++)
         {
            Vector xa, xb;
            if (EdgeHalves(c, l[k], l[(k + 1) % l.size()], xa, xb))
            {
               CutInc(c, EdgeOf(l[k], l[(k + 1) % l.size()]));
            }
         }
      }
   }
   for (auto &fc : face_cells)
   {
      if (face_type[fc.first] != Glued) { continue; }
      const int c1 = fc.second[0].first, f1 = fc.second[0].second;
      const int c2 = fc.second[1].first, f2 = fc.second[1].second;
      const std::vector<int> &l = cells3[c1].faces[f1];
      for (size_t k = 0; k < l.size(); k++)
      {
         const int e = EdgeOf(l[k], l[(k + 1) % l.size()]);
         if (cut_inc.count({c1, e}) && cut_inc.count({c2, e}))
         {
            cut_uf.Union(cut_inc[ {c1, e}], cut_inc[ {c2, e}]);
         }
      }
      if (fcen_inc.count({c1, f1}) && fcen_inc.count({c2, f2}))
      {
         fcen_uf.Union(fcen_inc[ {c1, f1}], fcen_inc[ {c2, f2}]);
      }
   }
   std::map<int, int> cut_vertex_of_root, fcen_vertex_of_root;
   auto CutVertex = [&](int c, int a, int b)
   {
      const int e = EdgeOf(a, b);
      auto it = cut_inc.find({c, e});
      MFEM_VERIFY(it != cut_inc.end(), "internal error: cut vertex");
      const int r = cut_uf.Find(it->second);
      auto jt = cut_vertex_of_root.find(r);
      if (jt != cut_vertex_of_root.end()) { return jt->second; }
      Vector bp;
      real_t tau;
      EdgeReq(c, a, b, bp, tau);
      Vector x(3);
      for (int d = 0; d < 3; d++) { x(d) = (1 - tau)*verts[a](d) + tau*verts[b](d); }
      const int id = NewVertex(x);
      cut_vertex_of_root[r] = id;
      return id;
   };
   auto FaceCentre = [&](int c, int f)
   {
      const int r = fcen_uf.Find(fcen_inc.at({c, f}));
      auto jt = fcen_vertex_of_root.find(r);
      if (jt != fcen_vertex_of_root.end()) { return jt->second; }
      const std::vector<int> &l = cells3[c].faces[f];
      Vector x(3);
      x = 0.0;
      if (l.size() == 4)
      {
         // the bilinear point at the cut positions (consistent with the
         // bilinear face map of the hexahedra)
         Vector bp;
         real_t s, t;
         EdgeReq(c, l[0], l[1], bp, s);
         EdgeReq(c, l[0], l[3], bp, t);
         for (int d = 0; d < 3; d++)
         {
            x(d) = (1 - s)*(1 - t)*verts[l[0]](d) + s*(1 - t)*verts[l[1]](d) +
                   s*t*verts[l[2]](d) + (1 - s)*t*verts[l[3]](d);
         }
      }
      else
      {
         for (int a : l) { x.Add(1.0/l.size(), verts[a]); }
      }
      const int id = NewVertex(x);
      fcen_vertex_of_root[r] = id;
      return id;
   };
   std::vector<int> centre(nc, -1);

   // 6. Patches (hexahedra of the expanded topology).
   std::vector<std::array<int, 8>> hexes;
   std::vector<int> hex_attr;
   std::vector<Array<int>> cell_patches(nc);
   for (int c = 0; c < nc; c++)
   {
      const Cell3 &C = cells3[c];
      const Array<int> &v = C.v;
      if (kind[c] == Ord)
      {
         std::array<int, 8> h;
         for (int k = 0; k < 8; k++) { h[k] = v[k]; }
         cell_patches[c].Append(static_cast<int>(hexes.size()));
         hexes.push_back(h);
         hex_attr.push_back(C.attr);
         continue;
      }
      if (kind[c] == Prism)
      {
         const int ob = FaceCentre(c, 0), ot = FaceCentre(c, 1);
         for (int i = 0; i < 3; i++)
         {
            const int in = (i + 1) % 3, ip = (i + 2) % 3;
            std::array<int, 8> h =
            {
               v[i], CutVertex(c, v[i], v[in]), ob, CutVertex(c, v[ip], v[i]),
               v[i + 3], CutVertex(c, v[i + 3], v[in + 3]), ot,
               CutVertex(c, v[ip + 3], v[i + 3])
            };
            cell_patches[c].Append(static_cast<int>(hexes.size()));
            hexes.push_back(h);
            hex_attr.push_back(C.attr);
         }
         continue;
      }
      const CornerInfo &I = corner[c];
      Vector o(3);
      o = 0.0;
      for (int a : v) { o.Add(1.0/v.Size(), verts[a]); }
      centre[c] = NewVertex(o);
      for (int i = 0; i < v.Size(); i++)
      {
         const std::array<int, 3> &w = I.w[i];
         std::array<int, 8> h;
         h[0] = v[i];
         h[1] = CutVertex(c, v[i], w[0]);
         h[3] = CutVertex(c, v[i], w[1]);
         h[4] = CutVertex(c, v[i], w[2]);
         h[2] = FaceCentre(c, I.F[i][2]); // face of the edges 0, 1
         h[5] = FaceCentre(c, I.F[i][1]); // edges 0, 2
         h[7] = FaceCentre(c, I.F[i][0]); // edges 1, 2
         h[6] = centre[c];
         cell_patches[c].Append(static_cast<int>(hexes.size()));
         hexes.push_back(h);
         hex_attr.push_back(C.attr);
      }
   }
   // the quads of the patches on user face f of cell c, in the face's loop
   // orientation, with their patches
   struct FacePiece { int patch; std::array<int, 4> q; };
   auto FacePieces = [&](int c, int f)
   {
      std::vector<FacePiece> out;
      const std::vector<int> &l = cells3[c].faces[f];
      const int n = static_cast<int>(l.size());
      auto PatchWith = [&](const std::array<int, 4> &q)
      {
         for (int p : cell_patches[c])
         {
            int found = 0;
            for (int x : q)
            {
               found += (std::find(hexes[p].begin(), hexes[p].end(), x) !=
                         hexes[p].end());
            }
            if (found == 4) { return p; }
         }
         MFEM_ABORT("internal error: face piece without patch");
         return -1;
      };
      if (kind[c] == Ord)
      {
         std::array<int, 4> q = {l[0], l[1], l[2], l[3]};
         out.push_back({cell_patches[c][0], q});
         return out;
      }
      if (HasCentre(c, f))
      {
         const int fcv = FaceCentre(c, f);
         for (int k = 0; k < n; k++)
         {
            std::array<int, 4> q = {l[k], CutVertex(c, l[k], l[(k + 1) % n]), fcv,
                                    CutVertex(c, l[(k + n - 1) % n], l[k])
                                   };
            out.push_back({PatchWith(q), q});
         }
         return out;
      }
      // prism side face: two of its edges are cut
      Vector xa, xb;
      if (EdgeHalves(c, l[0], l[1], xa, xb))
      {
         const int c01 = CutVertex(c, l[0], l[1]), c32 = CutVertex(c, l[3], l[2]);
         std::array<int, 4> q1 = {l[0], c01, c32, l[3]};
         std::array<int, 4> q2 = {c01, l[1], l[2], c32};
         out.push_back({PatchWith(q1), q1});
         out.push_back({PatchWith(q2), q2});
      }
      else
      {
         const int c12 = CutVertex(c, l[1], l[2]), c03 = CutVertex(c, l[0], l[3]);
         std::array<int, 4> q1 = {l[0], l[1], c12, c03};
         std::array<int, 4> q2 = {c03, c12, l[2], l[3]};
         out.push_back({PatchWith(q1), q1});
         out.push_back({PatchWith(q2), q2});
      }
      return out;
   };
   // boundary quads
   std::vector<std::array<int, 5>> bquads; // 4 vertices + attribute
   for (auto &fc : face_cells)
   {
      if (fc.second.size() != 1) { continue; }
      const int c = fc.second[0].first, f = fc.second[0].second;
      auto it = bdr_attr3.find(fc.first);
      const int attr = (it == bdr_attr3.end()) ? 1 : it->second;
      for (const FacePiece &P : FacePieces(c, f))
      {
         bquads.push_back({P.q[0], P.q[1], P.q[2], P.q[3], attr});
      }
   }
   const int np = static_cast<int>(hexes.size());
   Mesh etopo(3, static_cast<int>(xv.size()), np,
              static_cast<int>(bquads.size()), 3);
   for (const Vector &x : xv) { etopo.AddVertex(x.GetData()); }
   for (int p = 0; p < np; p++) { etopo.AddHex(hexes[p].data(), hex_attr[p]); }
   for (auto &b : bquads) { etopo.AddBdrQuad(b.data(), b[4]); }
   etopo.FinalizeTopology(false);

   // 7. The mesh extension: breakpoints of every patch direction.
   std::unique_ptr<MeshExtension> mext(new MeshExtension(etopo));
   MFEM_VERIFY(mext->NumPatches() == np, "internal error: patches");
   std::vector<std::array<Vector, 3>> pbp(np);
   for (int c = 0; c < nc; c++)
   {
      const Array<int> &v = cells3[c].v;
      for (int b = 0; b < cell_patches[c].Size(); b++)
      {
         const int p = cell_patches[c][b];
         if (kind[c] == Ord)
         {
            pbp[p][0] = EdgeBp(v[0], v[1]);
            pbp[p][1] = EdgeBp(v[0], v[3]);
            pbp[p][2] = EdgeBp(v[0], v[4]);
         }
         else if (kind[c] == Prism)
         {
            pbp[p][0] = prism_half[c][(b + 2) % 3];
            pbp[p][1] = prism_half[c][b];
            pbp[p][2] = EdgeBp(v[b], v[b + 3]);
         }
         else
         {
            for (int d = 0; d < 3; d++) { pbp[p][d] = corner[c].half[corner[c].F[b][d]]; }
         }
      }
   }
   std::vector<bool> set(mext->NumClasses(), false);
   for (int p = 0; p < np; p++)
   {
      for (int d = 0; d < 3; d++)
      {
         const ClassDirection cd = mext->PatchDirection(p, d);
         const Vector b = cd.reversed ? Reversed(pbp[p][d]) : pbp[p][d];
         if (set[cd.kclass])
         {
            const Vector &b0 = mext->GetBreakpoints(cd.kclass).values;
            MFEM_VERIFY(SameBreakpoints(b, b0) && std::abs(b(0) - b0(0)) < 1e-12,
                        "NGonMeshBuilder: inconsistent knots in knot class "
                        << cd.kclass << " (patch " << p << ", direction " << d
                        << ")");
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

   // 8. The user topology and the n-gon data.
   // user cells: a pyramid's two tets are one user cell
   std::vector<int> uel(nc);
   int nu = 0;
   for (int c = 0; c < nc; c++)
   {
      const int k = cells3[c].pyramid;
      uel[c] = (k >= 0 && pyramids[k].tet[1] == c) ? uel[pyramids[k].tet[0]] :
               nu++;
   }
   int nbu = 0;
   for (auto &fc : face_cells)
   {
      if (fc.second.size() == 1 && !pyr_base_tri.count(fc.first)) { nbu++; }
   }
   std::vector<bool> pyr_bdr_base(pyramids.size(), false);
   for (int k = 0; k < (int) pyramids.size(); k++)
   {
      const Array<int> &v = pyramids[k].v;
      pyr_bdr_base[k] = (face_cells.at(SortedKey(std::vector<int>(
      {v[0], v[1], v[2]}))).size() == 1);
      nbu += pyr_bdr_base[k];
   }
   Mesh u3(3, nv, nu, nbu, 3);
   for (const Vector &x : verts) { u3.AddVertex(x.GetData()); }
   for (int c = 0; c < nc; c++)
   {
      const Cell3 &C = cells3[c];
      if (C.pyramid >= 0)
      {
         const Pyramid &P = pyramids[C.pyramid];
         if (P.tet[0] == c) { u3.AddPyramid(P.v.GetData(), P.attr); }
      }
      else if (C.geom == Geometry::CUBE) { u3.AddHex(C.v.GetData(), C.attr); }
      else if (C.geom == Geometry::TETRAHEDRON) { u3.AddTet(C.v.GetData(), C.attr); }
      else if (C.geom == Geometry::PRISM) { u3.AddWedge(C.v.GetData(), C.attr); }
      else
      {
         Array<int> fs, fv;
         for (const std::vector<int> &l : C.faces)
         {
            fs.Append(static_cast<int>(l.size()));
            for (int x : l) { fv.Append(x); }
         }
         u3.AddElement(new Polyhedron(fs, fv, C.attr));
      }
   }
   for (int k = 0; k < (int) pyramids.size(); k++)
   {
      if (!pyr_bdr_base[k]) { continue; }
      // the base, outward: reversed MFEM base order
      const Array<int> &v = pyramids[k].v;
      std::vector<int> quad = {v[0], v[1], v[2], v[3]};
      auto it = bdr_attr3.find(SortedKey(quad));
      const int attr = (it == bdr_attr3.end()) ? 1 : it->second;
      const int b[4] = {v[0], v[3], v[2], v[1]};
      u3.AddBdrQuad(b, attr);
   }
   for (auto &fc : face_cells)
   {
      if (fc.second.size() != 1 || pyr_base_tri.count(fc.first)) { continue; }
      const std::vector<int> &l =
         cells3[fc.second[0].first].faces[fc.second[0].second];
      auto it = bdr_attr3.find(fc.first);
      const int attr = (it == bdr_attr3.end()) ? 1 : it->second;
      Array<int> a(static_cast<int>(l.size()));
      for (int k = 0; k < a.Size(); k++) { a[k] = l[k]; }
      if (a.Size() == 3) { u3.AddBdrTriangle(a.GetData(), attr); }
      else if (a.Size() == 4) { u3.AddBdrQuad(a.GetData(), attr); }
      else { u3.AddBdrElement(new Polygon(a, attr)); }
   }
   u3.FinalizeTopology(false);
   std::map<std::vector<int>, int> user_face;
   {
      Array<int> fv;
      for (int f = 0; f < u3.GetNumFaces(); f++)
      {
         u3.GetFaceVertices(f, fv);
         std::vector<int> key(fv.begin(), fv.end());
         user_face[SortedKey(key)] = f;
      }
   }
   NGonData *nd = new NGonData(u3);
   {
      std::vector<Array<int>> up(nu);
      for (int c = 0; c < nc; c++) { up[uel[c]].Append(cell_patches[c]); }
      for (int e = 0; e < nu; e++) { nd->SetCellPatches(e, up[e]); }
   }
   for (int c = 0; c < nc; c++)
   {
      if (kind[c] == Ord) { continue; }
      const Cell3 &C = cells3[c];
      NGonCell cell;
      cell.element = uel[c];
      cell.continuity = q - 1;
      cell_patches[c].Copy(cell.blocks);
      const int nb = cell.blocks.Size();
      cell.half.SetSize(3*nb);
      if (kind[c] == Prism)
      {
         cell.geom = Geometry::PRISM;
         cell.kind = NGonKind::Extruded;
         cell.nhalves = 3;
         for (int i = 0; i < 3; i++)
         {
            cell.half[3*i] = (i + 2) % 3;
            cell.half[3*i + 1] = i;
            cell.half[3*i + 2] = -1;
            NGonCut cut;
            cut.block[0] = i;
            cut.block[1] = (i + 1) % 3;
            cut.dir[0] = 0;
            cut.dir[1] = 1;
            cell.cuts.push_back(cut);
         }
      }
      else
      {
         const CornerInfo &I = corner[c];
         cell.geom = (C.geom == Geometry::TETRAHEDRON) ? Geometry::TETRAHEDRON :
                     Geometry::POLYHEDRON;
         cell.kind = NGonKind::Corner;
         if (C.pyramid >= 0)
         {
            // one of the two tets of a pyramid (ngon/PYRAMID_STUDY.md)
            cell.geom = Geometry::PYRAMID;
            cell.kind = NGonKind::Pyramid;
         }
         cell.nhalves = static_cast<int>(C.faces.size());
         for (int b = 0; b < nb; b++)
         {
            for (int d = 0; d < 3; d++) { cell.half[3*b + d] = I.F[b][d]; }
            for (int d = 0; d < 3; d++)
            {
               const int w = I.w[b][d];
               const int j = C.v.Find(w);
               if (j < b) { continue; }
               int dw = -1;
               for (int e = 0; e < 3; e++) { if (I.w[j][e] == C.v[b]) { dw = e; } }
               NGonCut cut;
               cut.block[0] = b;
               cut.dir[0] = d;
               cut.block[1] = j;
               cut.dir[1] = dw;
               cell.cuts.push_back(cut);
            }
         }
      }
      nd->AddNGon(cell);
   }
   // composite interfaces
   int ndg = 0;
   for (auto &fc : face_cells)
   {
      const int t = face_type[fc.first];
      if (t != Conf && t != DG) { continue; }
      CompositeInterface I;
      I.user_face = user_face.at(fc.first);
      I.conforming = (t == Conf);
      ndg += (t == DG);
      Array<int> fl;
      u3.GetFaceVertices(I.user_face, fl);
      MFEM_VERIFY(fl.Size() == 4, "internal error: composite face");
      const real_t corner_s[4][2] = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
      for (int s = 0; s < 2; s++)
      {
         const int c = fc.second[s].first, f = fc.second[s].second;
         // frame coordinates of the vertices of this side
         std::map<int, std::array<real_t, 2>> fr;
         for (int k = 0; k < 4; k++) { fr[fl[k]] = {corner_s[k][0], corner_s[k][1]}; }
         if (kind[c] != Ord)
         {
            for (int k = 0; k < 4; k++)
            {
               const int a = fl[k], b = fl[(k + 1) % 4];
               Vector bp;
               real_t tau;
               if (!EdgeReq(c, a, b, bp, tau)) { continue; }
               const int cv = CutVertex(c, a, b);
               fr[cv] = {(1 - tau)*corner_s[k][0] + tau*corner_s[(k + 1) % 4][0],
                         (1 - tau)*corner_s[k][1] + tau*corner_s[(k + 1) % 4][1]
                        };
            }
            if (HasCentre(c, f))
            {
               Vector bp;
               real_t s0, s1;
               EdgeReq(c, fl[0], fl[1], bp, s0);
               EdgeReq(c, fl[0], fl[3], bp, s1);
               fr[FaceCentre(c, f)] = {s0, s1};
            }
         }
         for (const FacePiece &FP : FacePieces(c, f))
         {
            const std::array<int, 8> &h = hexes[FP.patch];
            // the local face of the patch with these vertices
            int nd_ = -1, ns = -1;
            for (int d = 0; d < 3 && nd_ < 0; d++)
            {
               for (int sd = 0; sd < 2 && nd_ < 0; sd++)
               {
                  bool all = true;
                  for (int k = 0; k < 8; k++)
                  {
                     if (hex_ref[k][d] != sd) { continue; }
                     all = all && (std::find(FP.q.begin(), FP.q.end(), h[k]) !=
                                   FP.q.end());
                  }
                  if (all) { nd_ = d; ns = sd; }
               }
            }
            MFEM_VERIFY(nd_ >= 0, "internal error: piece face");
            CompositePiece P;
            P.patch = FP.patch;
            P.normal_dir = nd_;
            P.normal_side = ns;
            int r0[3] = {0, 0, 0};
            r0[nd_] = ns;
            const int v0 = h[HexVertexAt(r0[0], r0[1], r0[2])];
            for (int a = 0; a < 2; a++) { P.lo[a] = 1.0; P.hi[a] = 0.0; }
            for (int k = 0; k < 8; k++)
            {
               if (hex_ref[k][nd_] != ns) { continue; }
               const auto &x = fr.at(h[k]);
               for (int a = 0; a < 2; a++)
               {
                  P.lo[a] = std::min(P.lo[a], x[a]);
                  P.hi[a] = std::max(P.hi[a], x[a]);
               }
            }
            for (int d = 0; d < 3; d++)
            {
               if (d == nd_) { continue; }
               int r1[3] = {r0[0], r0[1], r0[2]};
               r1[d] = 1;
               const int v1 = h[HexVertexAt(r1[0], r1[1], r1[2])];
               const auto &x0 = fr.at(v0), &x1 = fr.at(v1);
               const int a = (std::abs(x1[0] - x0[0]) > std::abs(x1[1] - x0[1])) ? 0 : 1;
               P.dir[a] = d;
               P.sgn[a] = (x1[a] > x0[a]) ? 1 : -1;
            }
            I.side[s].push_back(P);
         }
      }
      nd->AddComposite(I);
   }
   mext->SetNGonData(nd);

   // 9. Control points: per patch the trilinear map of its corners (the
   //    C0 split); then faces first (polygonal faces of the n-gon cells:
   //    harmonic in the smooth space, edges and quadrilateral faces fixed),
   //    then the interiors (harmonic, faces fixed).
   SpaceExtension sext(*mext, geom, false);
   const int ndofs = sext.GetNDofs();
   std::vector<Vector> x0(3, Vector(ndofs));
   // per patch, direction, side: the user face (cell-local index) or -1
   std::vector<std::array<std::array<int, 2>, 3>> lab(np);
   for (int c = 0; c < nc; c++)
   {
      for (int b = 0; b < cell_patches[c].Size(); b++)
      {
         const int p = cell_patches[c][b];
         for (int d = 0; d < 3; d++) { lab[p][d] = {-1, -1}; }
         if (kind[c] == Corner)
         {
            for (int d = 0; d < 3; d++) { lab[p][d][0] = corner[c].F[b][d]; }
         }
         else if (kind[c] == Prism)
         {
            lab[p][0][0] = 2 + (b + 2) % 3;
            lab[p][1][0] = 2 + b;
            lab[p][2][0] = 0;
            lab[p][2][1] = 1;
         }
      }
   }
   Array<bool> fixed1(ndofs), bdry(ndofs), polyf(ndofs);
   fixed1 = false;
   bdry = false;
   polyf = false;
   for (int p = 0; p < np; p++)
   {
      const int c = nd->PatchCell(p);
      const bool ord = (kind[c] == Ord);
      int n[3];
      Vector g[3];
      for (int d = 0; d < 3; d++)
      {
         const Knots &K = sext.PatchKnots(p, d);
         n[d] = K.NumBasis();
         K.Greville(g[d]);
         for (int i = 0; i < n[d]; i++) { g[d](i) = (g[d](i) - K.Lo())/(K.Hi() - K.Lo()); }
      }
      const Array<int> &map = sext.PatchDofMap(p);
      for (int k = 0; k < n[2]; k++)
      {
         for (int j = 0; j < n[1]; j++)
         {
            for (int i = 0; i < n[0]; i++)
            {
               const int dof = map[i + n[0]*(j + n[1]*k)];
               const real_t s[3] = {g[0](i), g[1](j), g[2](k)};
               for (int d = 0; d < 3; d++)
               {
                  real_t x = 0.0;
                  for (int v = 0; v < 8; v++)
                  {
                     real_t w = 1.0;
                     for (int a = 0; a < 3; a++)
                     {
                        w *= hex_ref[v][a] ? s[a] : 1.0 - s[a];
                     }
                     x += w*xv[hexes[p][v]](d);
                  }
                  x0[d](dof) = x;
               }
               if (ord) { fixed1[dof] = true; bdry[dof] = true; continue; }
               const int idx[3] = {i, j, k};
               std::set<int> faces;
               for (int d = 0; d < 3; d++)
               {
                  if (idx[d] == 0 && lab[p][d][0] >= 0) { faces.insert(lab[p][d][0]); }
                  if (idx[d] == n[d] - 1 && lab[p][d][1] >= 0) { faces.insert(lab[p][d][1]); }
               }
               if (faces.empty()) { continue; }
               bdry[dof] = true;
               if (faces.size() >= 2) { fixed1[dof] = true; continue; }
               if (cells3[c].faces[*faces.begin()].size() == 4) { fixed1[dof] = true; }
               else { polyf[dof] = true; }
            }
         }
      }
   }
   // energies: 2D on the polygonal faces, 3D on the cells
   SparseMatrix A2(ndofs, ndofs), A3(ndofs, ndofs);
   for (int p = 0; p < np; p++)
   {
      const int c = nd->PatchCell(p);
      SparseMatrix M[3], K[3];
      int n[3];
      for (int d = 0; d < 3; d++)
      {
         Gram1D(sext.PatchKnots(p, d), 0, M[d]);
         Gram1D(sext.PatchKnots(p, d), 1, K[d]);
         n[d] = M[d].Height();
      }
      const Array<int> &map = sext.PatchDofMap(p);
      auto Dof = [&](const int *idx) { return map[idx[0] + n[0]*(idx[1] + n[1]*idx[2])]; };
      // 3D: K x M x M + M x K x M + M x M x K
      for (int t = 0; t < 3; t++)
      {
         const SparseMatrix *F[3] = {&M[0], &M[1], &M[2]};
         F[t] = &K[t];
         for (int k = 0; k < n[2]; k++)
            for (int kk = 0; kk < F[2]->RowSize(k); kk++)
               for (int j = 0; j < n[1]; j++)
                  for (int jj = 0; jj < F[1]->RowSize(j); jj++)
                     for (int i = 0; i < n[0]; i++)
                        for (int ii = 0; ii < F[0]->RowSize(i); ii++)
                        {
                           const int a[3] = {i, j, k};
                           const int b[3] = {F[0]->GetRowColumns(i)[ii],
                                             F[1]->GetRowColumns(j)[jj],
                                             F[2]->GetRowColumns(k)[kk]
                                            };
                           A3.Add(Dof(a), Dof(b), F[0]->GetRowEntries(i)[ii]*
                                  F[1]->GetRowEntries(j)[jj]*
                                  F[2]->GetRowEntries(k)[kk]);
                        }
      }
      if (kind[c] == Ord) { continue; }
      // 2D on the labelled polygonal faces
      for (int d = 0; d < 3; d++)
      {
         for (int sd = 0; sd < 2; sd++)
         {
            const int f = lab[p][d][sd];
            if (f < 0 || cells3[c].faces[f].size() == 4) { continue; }
            const int e0 = (d + 1) % 3, e1 = (d + 2) % 3;
            for (int t = 0; t < 2; t++)
            {
               const SparseMatrix &F0 = t ? K[e0] : M[e0];
               const SparseMatrix &F1 = t ? M[e1] : K[e1];
               for (int j = 0; j < n[e1]; j++)
                  for (int jj = 0; jj < F1.RowSize(j); jj++)
                     for (int i = 0; i < n[e0]; i++)
                        for (int ii = 0; ii < F0.RowSize(i); ii++)
                        {
                           int a[3], b[3];
                           a[d] = b[d] = sd ? n[d] - 1 : 0;
                           a[e0] = i;
                           a[e1] = j;
                           b[e0] = F0.GetRowColumns(i)[ii];
                           b[e1] = F1.GetRowColumns(j)[jj];
                           A2.Add(Dof(a), Dof(b), F0.GetRowEntries(i)[ii]*
                                  F1.GetRowEntries(j)[jj]);
                        }
            }
         }
      }
   }
   A2.Finalize();
   A3.Finalize();
   SmoothProlongation sp(sext, geom);
   const SparseMatrix &P = sp.P(), &R = sp.R();
   const int nt = P.Width();
   auto Touches = [&](int t, const Array<bool> &mark)
   {
      const int *J = R.GetRowColumns(t);
      for (int j = 0; j < R.RowSize(t); j++) { if (mark[J[j]]) { return true; } }
      return false;
   };
   std::vector<Vector> y(3, Vector(nt));
   for (int d = 0; d < 3; d++) { R.Mult(x0[d], y[d]); }
   // minimise y^T P^T A P y over the true DOFs @a tfree (the others fixed)
   auto Minimise = [&](const SparseMatrix &A, const Array<int> &tfree)
   {
      if (tfree.Size() == 0) { return; }
      SparseMatrix S(nt, tfree.Size());
      for (int k = 0; k < tfree.Size(); k++) { S.Add(tfree[k], k, 1.0); }
      S.Finalize();
      std::unique_ptr<SparseMatrix> PF(Mult(P, S));
      std::unique_ptr<SparseMatrix> Ar(RAP(*PF, A, *PF));
      DSmoother prec(*Ar);
      CGSolver cg;
      cg.SetOperator(*Ar);
      cg.SetPreconditioner(prec);
      cg.SetRelTol(1e-14);
      cg.SetAbsTol(0.0);
      cg.SetMaxIter(100000);
      cg.SetPrintLevel(0);
      for (int d = 0; d < 3; d++)
      {
         Vector yf(y[d]), r(ndofs), Ar_(ndofs), b(tfree.Size()), z(tfree.Size());
         for (int k = 0; k < tfree.Size(); k++) { yf(tfree[k]) = 0.0; }
         P.Mult(yf, r);
         A.Mult(r, Ar_);
         PF->MultTranspose(Ar_, b);
         b.Neg();
         z = 0.0;
         cg.Mult(b, z);
         MFEM_VERIFY(cg.GetConverged(), "NGonMeshBuilder: the geometry fit did "
                     "not converge");
         for (int k = 0; k < tfree.Size(); k++) { y[d](tfree[k]) = z(k); }
      }
   };
   Array<int> free1, free2;
   for (int t = 0; t < nt; t++)
   {
      const bool f1 = Touches(t, fixed1), b = Touches(t, bdry);
      if (!f1 && Touches(t, polyf)) { free1.Append(t); }
      if (!b) { free2.Append(t); }
   }
   Minimise(A2, free1);
   Minimise(A3, free2);
   std::vector<Vector> xs(3, Vector(ndofs));
   for (int d = 0; d < 3; d++) { P.Mult(y[d], xs[d]); }
   {
      // the fixed DOFs (edges, quadrilateral faces, hexahedra) must be
      // reproduced by the smooth space
      real_t err = 0.0, sc = 0.0;
      for (int i = 0; i < ndofs; i++)
      {
         if (!fixed1[i]) { continue; }
         for (int d = 0; d < 3; d++)
         {
            err = std::max(err, std::abs(xs[d](i) - x0[d](i)));
            sc = std::max(sc, std::abs(x0[d](i)));
         }
      }
      MFEM_VERIFY(err <= 1e-10*std::max(sc, real_t(1)), "NGonMeshBuilder: the "
                  "edges/quadrilateral faces of an n-gon cell are not in its "
                  "smooth space; deviation " << err);
   }
   std::vector<Vector> nets(np);
   for (int p = 0; p < np; p++)
   {
      const Array<int> &map = sext.PatchDofMap(p);
      const int n = map.Size();
      nets[p].SetSize(4*n);
      for (int t = 0; t < n; t++)
      {
         for (int d = 0; d < 3; d++) { nets[p](d*n + t) = xs[d](map[t]); }
         nets[p](3*n + t) = 1.0;
      }
   }

   // 10. The mesh, and the checks.
   Mesh *mesh = new Mesh;
   mesh->SetNURBSCore(mext.release(), geom, 3, nets);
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
   (void) ndg;
   report = rep.str();
   return mesh;
}

} // namespace nurbs

} // namespace mfem
