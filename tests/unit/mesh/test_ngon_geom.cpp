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

// Tests for the topology-only POLYGON and POLYHEDRON elements of Mesh.

#include "mfem.hpp"
#include "unit_tests.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <set>
#include <sstream>
#include <vector>

using namespace mfem;

namespace ngon_geom
{

using Vec3 = std::array<real_t, 3>;
using Faces = std::vector<std::vector<int>>;

static Vec3 Sub(const Vec3 &a, const Vec3 &b)
{ return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }

static Vec3 Cross(const Vec3 &a, const Vec3 &b)
{
   return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}

static real_t Dot(const Vec3 &a, const Vec3 &b)
{ return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }

/** Faces of the convex hull of the points P[ids], each listed by global
    vertex number, counterclockwise seen from outside (outward orientation).
    The first vertex of every face is its smallest vertex number. */
static Faces HullFaces(const std::vector<Vec3> &P, const std::vector<int> &ids)
{
   const real_t tol = 1e-9;
   Vec3 c = {0.0, 0.0, 0.0};
   for (int i : ids) { for (int d = 0; d < 3; d++) { c[d] += P[i][d]/ids.size(); } }
   std::set<std::vector<int>> seen;
   Faces faces;
   const int n = (int) ids.size();
   for (int a = 0; a < n; a++)
      for (int b = a+1; b < n; b++)
         for (int e = b+1; e < n; e++)
         {
            Vec3 nrm = Cross(Sub(P[ids[b]], P[ids[a]]), Sub(P[ids[e]], P[ids[a]]));
            const real_t len = std::sqrt(Dot(nrm, nrm));
            if (len < tol) { continue; }
            for (auto &x : nrm) { x /= len; }
            if (Dot(nrm, Sub(c, P[ids[a]])) > 0.0) { for (auto &x : nrm) { x = -x; } }
            std::vector<int> on;
            bool ok = true;
            for (int k = 0; k < n && ok; k++)
            {
               const real_t s = Dot(nrm, Sub(P[ids[k]], P[ids[a]]));
               if (s > tol) { ok = false; }
               else if (s > -tol) { on.push_back(ids[k]); }
            }
            if (!ok) { continue; }
            std::vector<int> key = on;
            std::sort(key.begin(), key.end());
            if (!seen.insert(key).second) { continue; }
            // order counterclockwise around the outward normal
            Vec3 fc = {0.0, 0.0, 0.0};
            for (int i : on) { for (int d = 0; d < 3; d++) { fc[d] += P[i][d]/on.size(); } }
            const Vec3 u = Sub(P[on[0]], fc), w = Cross(nrm, u);
            std::sort(on.begin(), on.end(), [&](int i, int j)
            {
               const Vec3 pi = Sub(P[i], fc), pj = Sub(P[j], fc);
               return std::atan2(Dot(pi, w), Dot(pi, u)) <
                      std::atan2(Dot(pj, w), Dot(pj, u));
            });
            std::rotate(on.begin(), std::min_element(on.begin(), on.end()),
                        on.end());
            faces.push_back(on);
         }
   return faces;
}

static Polyhedron *NewPolyhedron(const Faces &faces, int attr = 1)
{
   Array<int> sizes, verts;
   for (const auto &f : faces)
   {
      sizes.Append((int) f.size());
      for (int v : f) { verts.Append(v); }
   }
   return new Polyhedron(sizes, verts, attr);
}

static Mesh MakeMesh(int dim, const std::vector<Vec3> &P,
                     const std::vector<Element*> &elems)
{
   Mesh mesh(dim, (int) P.size(), (int) elems.size(), 0, dim);
   for (const auto &p : P) { mesh.AddVertex(p[0], p[1], p[2]); }
   for (Element *e : elems) { mesh.AddElement(e); }
   mesh.FinalizeTopology(); // generates the boundary
   mesh.Finalize();
   return mesh;
}

// Prism over a convex planar polygon with vertices (x_i, y_i), z in [z0, z1]
static void AddPrismPoints(std::vector<Vec3> &P,
                           const std::vector<std::array<real_t,2>> &xy,
                           real_t z)
{
   for (const auto &q : xy) { P.push_back({q[0], q[1], z}); }
}

static std::vector<std::array<real_t,2>> RegularPolygon(int n, real_t r = 1.0)
{
   std::vector<std::array<real_t,2>> xy;
   for (int i = 0; i < n; i++)
   {
      const real_t t = 2.0*M_PI*i/n;
      xy.push_back({r*std::cos(t), r*std::sin(t)});
   }
   return xy;
}

static std::vector<int> Range(int a, int b)
{
   std::vector<int> r;
   for (int i = a; i < b; i++) { r.push_back(i); }
   return r;
}

static int NumNeighbors(Mesh &mesh, int e)
{
   return mesh.ElementToElementTable().RowSize(e);
}

static bool Neighbors(Mesh &mesh, int e1, int e2)
{
   const Table &t = mesh.ElementToElementTable();
   const int *row = t.GetRow(e1);
   return std::find(row, row + t.RowSize(e1), e2) != row + t.RowSize(e1);
}

/// Check that every interior face has two different elements and odd
/// orientation, and that the face vertices match the orientation.
static void CheckFaceOrientations(Mesh &mesh)
{
   const int dim = mesh.Dimension();
   for (int f = 0; f < mesh.GetNumFaces(); f++)
   {
      int e1, e2, i1, i2;
      mesh.GetFaceElements(f, &e1, &e2);
      mesh.GetFaceInfos(f, &i1, &i2);
      REQUIRE(i1 % 64 == 0);
      if (e2 < 0) { continue; }
      REQUIRE(e1 != e2);
      REQUIRE((i2 % 64) % 2 == 1);
      if (dim < 3) { continue; }
      Array<int> fv, ev;
      mesh.GetFaceVertices(f, fv);
      mesh.GetElementVertices(e2, ev);
      const Element *el = mesh.GetElement(e2);
      const int lf = i2 / 64;
      const int n = el->GetNFaceVertices(lf);
      REQUIRE(n == fv.Size());
      if (n >= 5)
      {
         Array<int> test(n), perm;
         for (int k = 0; k < n; k++) { test[k] = ev[el->GetFaceVertices(lf)[k]]; }
         Polygon::OrientationPermutation(n, i2 % 64, perm);
         for (int k = 0; k < n; k++) { REQUIRE(test[perm[k]] == fv[k]); }
      }
   }
}

/// Print @a mesh, read it back and compare topology and vertices.
static void CheckRoundTrip(Mesh &mesh)
{
   std::stringstream ss;
   ss.precision(16);
   mesh.Print(ss);
   const std::string text = ss.str();
   REQUIRE(text.rfind("MFEM mesh v1.4\n", 0) == 0);
   Mesh m2(ss, 1, 0); // no refinement marking (it reorders triangles)
   REQUIRE(m2.Dimension() == mesh.Dimension());
   REQUIRE(m2.GetNV() == mesh.GetNV());
   REQUIRE(m2.GetNE() == mesh.GetNE());
   REQUIRE(m2.GetNBE() == mesh.GetNBE());
   REQUIRE(m2.GetNEdges() == mesh.GetNEdges());
   REQUIRE(m2.GetNumFaces() == mesh.GetNumFaces());
   REQUIRE(m2.HasPolytopes());
   for (int i = 0; i < mesh.GetNE(); i++)
   {
      const Element *a = mesh.GetElement(i), *b = m2.GetElement(i);
      REQUIRE(a->GetGeometryType() == b->GetGeometryType());
      REQUIRE(a->GetAttribute() == b->GetAttribute());
      Array<int> va, vb;
      a->GetVertices(va);
      b->GetVertices(vb);
      REQUIRE(va.Size() == vb.Size());
      for (int k = 0; k < va.Size(); k++) { REQUIRE(va[k] == vb[k]); }
      REQUIRE(a->GetNFaces() == b->GetNFaces());
      for (int f = 0; f < a->GetNFaces(); f++)
      {
         REQUIRE(a->GetNFaceVertices(f) == b->GetNFaceVertices(f));
         for (int k = 0; k < a->GetNFaceVertices(f); k++)
         {
            REQUIRE(a->GetFaceVertices(f)[k] == b->GetFaceVertices(f)[k]);
         }
      }
   }
   for (int i = 0; i < mesh.GetNBE(); i++)
   {
      Array<int> va, vb;
      mesh.GetBdrElementVertices(i, va);
      m2.GetBdrElementVertices(i, vb);
      REQUIRE(mesh.GetBdrElementGeometry(i) == m2.GetBdrElementGeometry(i));
      REQUIRE(va.Size() == vb.Size());
      for (int k = 0; k < va.Size(); k++) { REQUIRE(va[k] == vb[k]); }
   }
   for (int i = 0; i < mesh.GetNV(); i++)
   {
      for (int d = 0; d < mesh.SpaceDimension(); d++)
      {
         REQUIRE(m2.GetVertex(i)[d] == MFEM_Approx(mesh.GetVertex(i)[d]));
      }
   }
   // printing again gives the same text
   std::stringstream ss2;
   ss2.precision(16);
   m2.Print(ss2);
   REQUIRE(ss2.str() == text);

   // reading with the default refine = 1 (marks tets and triangles, which
   // reorders their vertices and rebuilds the topology) keeps the counts
   std::istringstream is3(text);
   Mesh m3(is3);
   REQUIRE(m3.GetNV() == mesh.GetNV());
   REQUIRE(m3.GetNE() == mesh.GetNE());
   REQUIRE(m3.GetNBE() == mesh.GetNBE());
   REQUIRE(m3.GetNEdges() == mesh.GetNEdges());
   REQUIRE(m3.GetNumFaces() == mesh.GetNumFaces());
   REQUIRE(m3.CheckElementOrientation(false) == 0);
}

} // namespace ngon_geom

using namespace ngon_geom;

TEST_CASE("Polygon orientation", "[NGonGeom]")
{
   for (int n = 3; n <= 9; n++)
   {
      Array<int> base(n);
      for (int k = 0; k < n; k++) { base[k] = 10 + 7*k; }
      std::set<int> seen;
      for (int o = 0; o < 2*n; o++)
      {
         Array<int> perm;
         Polygon::OrientationPermutation(n, o, perm);
         // build test so that test[perm[j]] = base[j]
         Array<int> test(n);
         for (int j = 0; j < n; j++) { test[perm[j]] = base[j]; }
         REQUIRE(Polygon::Orientation(n, base, test) == o);
         // the inverse orientation maps test back to base
         const int oi = Polygon::InvertOrientation(n, o);
         REQUIRE(Polygon::Orientation(n, test, base) == oi);
         REQUIRE(Polygon::ComposeOrientations(n, o, oi) == 0);
         seen.insert(o);
         for (int o2 = 0; o2 < 2*n; o2++)
         {
            Array<int> perm2, test2(n);
            Polygon::OrientationPermutation(n, o2, perm2);
            for (int j = 0; j < n; j++) { test2[perm2[j]] = test[j]; }
            REQUIRE(Polygon::Orientation(n, base, test2) ==
                    Polygon::ComposeOrientations(n, o, o2));
         }
      }
      REQUIRE((int) seen.size() == 2*n);
   }
   // n = 4 agrees with the quad convention of Mesh and Geometry
   for (int o = 0; o < 8; o++)
   {
      Array<int> perm;
      Polygon::OrientationPermutation(4, o, perm);
      for (int j = 0; j < 4; j++)
      {
         REQUIRE(perm[j] == Geometry::Constants<Geometry::SQUARE>::Orient[o][j]);
      }
   }
}

TEST_CASE("Polygon element", "[NGonGeom]")
{
   const int v[5] = {4, 9, 2, 7, 1};
   Polygon p(5, v, 3);
   REQUIRE(p.GetGeometryType() == Geometry::POLYGON);
   REQUIRE(p.GetType() == Element::POLYGON);
   REQUIRE(Element::TypeFromGeometry(Geometry::POLYGON) == Element::POLYGON);
   REQUIRE(p.GetAttribute() == 3);
   REQUIRE(p.GetNVertices() == 5);
   REQUIRE(p.GetNEdges() == 5);
   REQUIRE(p.GetNFaces() == 0);
   for (int e = 0; e < 5; e++)
   {
      REQUIRE(p.GetEdgeVertices(e)[0] == e);
      REQUIRE(p.GetEdgeVertices(e)[1] == (e+1) % 5);
   }
   p.Reverse();
   const int r[5] = {4, 1, 7, 2, 9};
   for (int k = 0; k < 5; k++) { REQUIRE(p.GetVertices()[k] == r[k]); }
   Element *d = p.Duplicate(nullptr);
   REQUIRE(d->GetNVertices() == 5);
   REQUIRE(d->GetAttribute() == 3);
   delete d;
}

TEST_CASE("Polyhedron element", "[NGonGeom]")
{
   // pentagonal prism, global vertices 10..19
   std::vector<Vec3> P;
   AddPrismPoints(P, RegularPolygon(5), 0.0);
   AddPrismPoints(P, RegularPolygon(5), 1.0);
   Faces faces = HullFaces(P, Range(0, 10));
   for (auto &f : faces) { for (auto &v : f) { v += 10; } }
   Polyhedron *ph = NewPolyhedron(faces, 2);
   REQUIRE(ph->GetGeometryType() == Geometry::POLYHEDRON);
   REQUIRE(ph->GetType() == Element::POLYHEDRON);
   REQUIRE(ph->GetNVertices() == 10);
   REQUIRE(ph->GetNEdges() == 15);
   REQUIRE(ph->GetNFaces() == 7);
   REQUIRE(ph->GetMaxNFaceVertices() == 5);
   Array<int> sizes, verts;
   ph->GetFaces(sizes, verts);
   int k = 0;
   for (int f = 0; f < 7; f++)
   {
      REQUIRE(sizes[f] == (int) faces[f].size());
      for (int v : faces[f]) { REQUIRE(verts[k++] == v); }
   }
   // every edge is in exactly two faces
   for (int e = 0; e < ph->GetNEdges(); e++)
   {
      const int *ev = ph->GetEdgeVertices(e);
      int count = 0;
      for (int f = 0; f < ph->GetNFaces(); f++)
      {
         const int n = ph->GetNFaceVertices(f);
         const int *fv = ph->GetFaceVertices(f);
         for (int j = 0; j < n; j++)
         {
            const int a = fv[j], b = fv[(j+1) % n];
            if ((a == ev[0] && b == ev[1]) || (a == ev[1] && b == ev[0])) { count++; }
         }
      }
      REQUIRE(count == 2);
   }
   Element *d = ph->Duplicate(nullptr);
   REQUIRE(d->GetNFaces() == 7);
   REQUIRE(d->GetNEdges() == 15);
   REQUIRE(d->GetAttribute() == 2);
   delete d;
   delete ph;
}

TEST_CASE("Polygon meshes", "[NGonGeom]")
{
   SECTION("Single n-gons")
   {
      for (int n : {5, 6, 8})
      {
         std::vector<Vec3> P;
         for (const auto &q : RegularPolygon(n)) { P.push_back({q[0], q[1], 0.0}); }
         Mesh mesh = MakeMesh(2, P, {new Polygon(Array<int>(Range(0, n).data(), n))});
         REQUIRE(mesh.HasPolytopes());
         REQUIRE(mesh.GetNV() == n);
         REQUIRE(mesh.GetNEdges() == n);
         REQUIRE(mesh.GetNBE() == n);
         REQUIRE(mesh.EulerNumber2D() == 1);
         REQUIRE(mesh.GetElementGeometry(0) == Geometry::POLYGON);
         CheckRoundTrip(mesh);
      }
   }

   SECTION("Pentagon mesh: central pentagon with five around it")
   {
      std::vector<Vec3> P;
      for (int i = 0; i < 5; i++)
      {
         const real_t t = 2*M_PI*i/5, s = 2*M_PI*(i+0.5)/5;
         P.push_back({std::cos(t), std::sin(t), 0.0});         // c_i = i
         P.push_back({2*std::cos(t), 2*std::sin(t), 0.0});     // o_i = 5+i
         P.push_back({2.3*std::cos(s), 2.3*std::sin(s), 0.0}); // m_i = 10+i
      }
      // reorder: c_i at i, o_i at 5+i, m_i at 10+i
      std::vector<Vec3> Q(15);
      for (int i = 0; i < 5; i++)
      {
         Q[i] = P[3*i]; Q[5+i] = P[3*i+1]; Q[10+i] = P[3*i+2];
      }
      std::vector<Element*> el;
      const int c[5] = {0, 1, 2, 3, 4};
      el.push_back(new Polygon(5, c));
      for (int i = 0; i < 5; i++)
      {
         const int j = (i+1) % 5;
         const int v[5] = {i, 5+i, 10+i, 5+j, j}; // counterclockwise
         el.push_back(new Polygon(5, v, 2));
      }
      Mesh mesh = MakeMesh(2, Q, el);
      REQUIRE(mesh.GetNV() == 15);
      REQUIRE(mesh.GetNEdges() == 20);
      REQUIRE(mesh.GetNBE() == 10);
      REQUIRE(mesh.EulerNumber2D() == 1);
      REQUIRE(mesh.CheckElementOrientation(false) == 0);
      REQUIRE(NumNeighbors(mesh, 0) == 5);
      for (int i = 1; i <= 5; i++)
      {
         REQUIRE(NumNeighbors(mesh, i) == 3);
         REQUIRE(Neighbors(mesh, i, 0));
         REQUIRE(Neighbors(mesh, i, 1 + (i % 5)));
         REQUIRE(Neighbors(mesh, i, 1 + ((i+3) % 5)));
      }
      CheckFaceOrientations(mesh);
      CheckRoundTrip(mesh);
   }

   SECTION("Hexagon mesh: three hexagons around a vertex")
   {
      // hexagons with centers at distance sqrt(3) from the origin
      std::vector<Vec3> P;
      std::vector<Element*> el;
      auto vid = [&](real_t x, real_t y)
      {
         for (int i = 0; i < (int) P.size(); i++)
         {
            if (std::abs(P[i][0]-x) + std::abs(P[i][1]-y) < 1e-9) { return i; }
         }
         P.push_back({x, y, 0.0});
         return (int) P.size() - 1;
      };
      for (int h = 0; h < 3; h++)
      {
         const real_t a = 2*M_PI*h/3 + M_PI/6;
         const real_t cx = std::cos(a), cy = std::sin(a);
         int v[6];
         for (int k = 0; k < 6; k++)
         {
            const real_t t = M_PI*k/3 + a + M_PI;
            // unit hexagon around (cx, cy); vertex k = 0 is the origin
            v[k] = vid(cx + std::cos(t), cy + std::sin(t));
         }
         el.push_back(new Polygon(6, v));
      }
      Mesh mesh = MakeMesh(2, P, el);
      REQUIRE(mesh.GetNV() == 13);
      REQUIRE(mesh.GetNEdges() == 15);
      REQUIRE(mesh.GetNBE() == 12);
      REQUIRE(mesh.EulerNumber2D() == 1);
      REQUIRE(mesh.CheckElementOrientation(false) == 0);
      for (int i = 0; i < 3; i++) { REQUIRE(NumNeighbors(mesh, i) == 2); }
      CheckFaceOrientations(mesh);
      CheckRoundTrip(mesh);
   }

   SECTION("Octagon mesh: four octagons around a square")
   {
      // truncated square tiling: regular octagons with apothem 1 centered
      // at (+-1, +-1), and the square between them
      const real_t s = 2.0/(1.0 + std::sqrt(2.0)); // side length
      const real_t R = s/(2*std::sin(M_PI/8));
      std::vector<Vec3> P;
      std::vector<Element*> el;
      auto vid = [&](real_t x, real_t y)
      {
         for (int i = 0; i < (int) P.size(); i++)
         {
            if (std::abs(P[i][0]-x) + std::abs(P[i][1]-y) < 1e-9) { return i; }
         }
         P.push_back({x, y, 0.0});
         return (int) P.size() - 1;
      };
      for (int q = 0; q < 4; q++)
      {
         const real_t cx = (q == 0 || q == 3) ? 1.0 : -1.0;
         const real_t cy = (q < 2) ? 1.0 : -1.0;
         int v[8];
         for (int k = 0; k < 8; k++)
         {
            const real_t t = M_PI/8 + M_PI*k/4;
            v[k] = vid(cx + R*std::cos(t), cy + R*std::sin(t));
         }
         el.push_back(new Polygon(8, v, 1));
      }
      // the gap between the octagons is a square rotated by 45 degrees
      const real_t h = 1.0 - s/2;
      const int sq[4] = {vid(h, 0), vid(0, h), vid(-h, 0), vid(0, -h)};
      el.push_back(new Quadrilateral(sq, 2));
      Mesh mesh = MakeMesh(2, P, el);
      REQUIRE(mesh.GetNV() == 4*8 - 4 - 4);
      // edges: 4*8 octagon edges, 4 shared between octagons, 4 with the square
      REQUIRE(mesh.GetNEdges() == 32 - 4);
      REQUIRE(mesh.EulerNumber2D() == 1);
      REQUIRE(mesh.GetNBE() == 32 - 4 - 4 - 4);
      REQUIRE(mesh.CheckElementOrientation(false) == 0);
      REQUIRE(NumNeighbors(mesh, 4) == 4);
      for (int i = 0; i < 4; i++)
      {
         REQUIRE(NumNeighbors(mesh, i) == 3);
         REQUIRE(Neighbors(mesh, i, 4));
      }
      CheckFaceOrientations(mesh);
      CheckRoundTrip(mesh);
   }

   SECTION("Mixed triangle / quad / pentagon mesh")
   {
      std::vector<Vec3> P =
      {
         {0, 0, 0}, {2, 0, 0}, {2, 1, 0}, {1, 2, 0}, {0, 1, 0},
         {0, -1, 0}, {2, -1, 0}, {2, 2, 0}, {0, 2, 0}
      };
      const int pv[5] = {0, 1, 2, 3, 4};
      std::vector<Element*> el =
      {
         new Polygon(5, pv, 1),
         new Quadrilateral(5, 6, 1, 0, 2),
         new Triangle(2, 7, 3, 3),
         new Triangle(4, 3, 8, 3)
      };
      Mesh mesh = MakeMesh(2, P, el);
      REQUIRE(mesh.GetNV() == 9);
      REQUIRE(mesh.GetNEdges() == 12);
      REQUIRE(mesh.GetNBE() == 9);
      REQUIRE(mesh.EulerNumber2D() == 1);
      REQUIRE(mesh.CheckElementOrientation(false) == 0);
      REQUIRE(NumNeighbors(mesh, 0) == 3);
      for (int i = 1; i < 4; i++)
      {
         REQUIRE(NumNeighbors(mesh, i) == 1);
         REQUIRE(Neighbors(mesh, i, 0));
      }
      CheckFaceOrientations(mesh);
      CheckRoundTrip(mesh);
   }

   SECTION("Clockwise polygon is reoriented by Finalize")
   {
      std::vector<Vec3> P;
      for (const auto &q : RegularPolygon(7)) { P.push_back({q[0], q[1], 0.0}); }
      const int v[7] = {0, 6, 5, 4, 3, 2, 1};
      Mesh mesh(2, 7, 1, 0, 2);
      for (const auto &p : P) { mesh.AddVertex(p[0], p[1], p[2]); }
      mesh.AddElement(new Polygon(7, v));
      mesh.FinalizeTopology();
      REQUIRE(mesh.CheckElementOrientation(false) == 1);
      mesh.Finalize(false, true); // fix the orientation
      REQUIRE(mesh.CheckElementOrientation(false) == 0);
      REQUIRE(mesh.GetNEdges() == 7);
      REQUIRE(mesh.GetNBE() == 7);
      CheckFaceOrientations(mesh);
      for (int k = 0; k < 7; k++) { REQUIRE(mesh.GetElement(0)->GetVertices()[k] == k); }
   }
}

TEST_CASE("Polyhedron meshes", "[NGonGeom]")
{
   const real_t phi = (1.0 + std::sqrt(5.0))/2;

   struct Case { std::string name; std::vector<Vec3> P; int V, E, F, nbr5; };
   std::vector<Case> cases;
   {
      Case c{"pentagonal prism", {}, 10, 15, 7, 2};
      AddPrismPoints(c.P, RegularPolygon(5), 0.0);
      AddPrismPoints(c.P, RegularPolygon(5), 1.0);
      cases.push_back(c);
   }
   {
      Case c{"hexagonal prism", {}, 12, 18, 8, 2};
      AddPrismPoints(c.P, RegularPolygon(6), 0.0);
      AddPrismPoints(c.P, RegularPolygon(6), 0.7);
      cases.push_back(c);
   }
   {
      Case c{"dodecahedron", {}, 20, 30, 12, 12};
      for (int i = 0; i < 8; i++)
      {
         c.P.push_back({(i & 1) ? 1.0 : -1.0, (i & 2) ? 1.0 : -1.0,
                        (i & 4) ? 1.0 : -1.0});
      }
      for (int i = 0; i < 4; i++)
      {
         const real_t a = (i & 1) ? 1/phi : -1/phi, b = (i & 2) ? phi : -phi;
         c.P.push_back({0.0, a, b});
         c.P.push_back({a, b, 0.0});
         c.P.push_back({b, 0.0, a});
      }
      cases.push_back(c);
   }
   {
      Case c{"truncated tetrahedron", {}, 12, 18, 8, 4};
      for (int p = 0; p < 3; p++)
      {
         for (int s = 0; s < 4; s++)
         {
            // even number of minus signs
            Vec3 x = {1.0, 1.0, 1.0};
            x[p] = 3.0;
            if (s == 1) { x[0] = -x[0]; x[1] = -x[1]; }
            if (s == 2) { x[1] = -x[1]; x[2] = -x[2]; }
            if (s == 3) { x[0] = -x[0]; x[2] = -x[2]; }
            c.P.push_back(x);
         }
      }
      cases.push_back(c);
   }

   for (const auto &c : cases)
   {
      DYNAMIC_SECTION("Single " << c.name)
      {
         Faces faces = HullFaces(c.P, Range(0, (int) c.P.size()));
         REQUIRE((int) faces.size() == c.F);
         Mesh mesh = MakeMesh(3, c.P, {NewPolyhedron(faces)});
         REQUIRE(mesh.HasPolytopes());
         REQUIRE(mesh.GetElementGeometry(0) == Geometry::POLYHEDRON);
         REQUIRE(mesh.GetNV() == c.V);
         REQUIRE(mesh.GetNEdges() == c.E);
         REQUIRE(mesh.GetNFaces() == c.F);
         REQUIRE(mesh.GetNBE() == c.F);
         REQUIRE(mesh.EulerNumber() == 1);
         REQUIRE(mesh.CheckElementOrientation(false) == 0);
         int npoly = 0;
         for (int b = 0; b < mesh.GetNBE(); b++)
         {
            const int nv = mesh.GetBdrElement(b)->GetNVertices();
            const Geometry::Type g = mesh.GetBdrElementGeometry(b);
            REQUIRE(g == (nv == 3 ? Geometry::TRIANGLE : nv == 4 ? Geometry::SQUARE
                          : Geometry::POLYGON));
            if (nv >= 5) { npoly++; }
            int el, info;
            mesh.GetBdrElementAdjacentElement(b, el, info);
            REQUIRE(el == 0);
            REQUIRE(mesh.GetBdrElementFaceIndex(b) >= 0);
         }
         REQUIRE(npoly == c.nbr5);
         Array<int> ef, eo;
         mesh.GetElementFaces(0, ef, eo);
         REQUIRE(ef.Size() == c.F);
         CheckRoundTrip(mesh);
      }
   }

   SECTION("Inward-oriented polyhedron is detected")
   {
      Faces faces = HullFaces(cases[2].P, Range(0, 20));
      for (auto &f : faces) { std::reverse(f.begin(), f.end()); }
      Mesh mesh(3, 20, 1, 0, 3);
      for (const auto &p : cases[2].P) { mesh.AddVertex(p[0], p[1], p[2]); }
      mesh.AddElement(NewPolyhedron(faces));
      mesh.FinalizeTopology();
      REQUIRE(mesh.CheckElementOrientation(false) == 1);
   }
}

TEST_CASE("Mixed polyhedral mesh", "[NGonGeom]")
{
   // Pentagonal prisms A (z in [0,1]) and B (z in [1,2]) share a pentagon; a
   // hex H shares the quad face (p0, p1) x [0,1] with A.
   const std::vector<std::array<real_t,2>> pent =
   {{0.0, 0.0}, {1.0, 0.0}, {1.3, 0.9}, {0.5, 1.5}, {-0.3, 0.9}};
   std::vector<Vec3> P;
   AddPrismPoints(P, pent, 0.0); // 0..4
   AddPrismPoints(P, pent, 1.0); // 5..9
   AddPrismPoints(P, pent, 2.0); // 10..14
   P.push_back({0.0, -1.0, 0.0}); // 15
   P.push_back({1.0, -1.0, 0.0}); // 16
   P.push_back({0.0, -1.0, 1.0}); // 17
   P.push_back({1.0, -1.0, 1.0}); // 18

   std::vector<int> a_ids = Range(0, 10), b_ids = Range(5, 15);
   const Faces fa = HullFaces(P, a_ids);
   const Faces fb0 = HullFaces(P, b_ids);
   // the bottom pentagon of B, outward for B (pointing down)
   int bottom = -1;
   for (int f = 0; f < (int) fb0.size(); f++)
   {
      if (fb0[f].size() == 5 && fb0[f][0] < 10) { bottom = f; }
   }
   REQUIRE(bottom >= 0);

   auto build = [&](int rot, bool reflect)
   {
      Faces fb = fb0;
      std::vector<int> &s = fb[bottom];
      if (reflect) { for (auto &f : fb) { std::reverse(f.begin(), f.end()); } }
      std::rotate(s.begin(), s.begin() + rot, s.end());
      Mesh *mesh = new Mesh(3, (int) P.size(), 3, 0, 3);
      for (const auto &p : P) { mesh->AddVertex(p[0], p[1], p[2]); }
      mesh->AddElement(NewPolyhedron(fa, 1));
      mesh->AddElement(NewPolyhedron(fb, 2));
      mesh->AddHex(15, 16, 1, 0, 17, 18, 6, 5, 3);
      mesh->FinalizeTopology();
      return mesh;
   };

   SECTION("Counts, connectivity and file round trip")
   {
      Mesh *mesh = build(0, false);
      mesh->Finalize();
      REQUIRE(mesh->GetNV() == 19);
      REQUIRE(mesh->GetNEdges() == 33);
      REQUIRE(mesh->GetNFaces() == 18);
      REQUIRE(mesh->GetNE() == 3);
      REQUIRE(mesh->GetNBE() == 16);
      REQUIRE(mesh->EulerNumber() == 1);
      REQUIRE(mesh->CheckElementOrientation(false) == 0);
      REQUIRE(NumNeighbors(*mesh, 0) == 2);
      REQUIRE(Neighbors(*mesh, 0, 1));
      REQUIRE(Neighbors(*mesh, 0, 2));
      REQUIRE(NumNeighbors(*mesh, 1) == 1);
      REQUIRE(NumNeighbors(*mesh, 2) == 1);
      int nquad = 0, npent = 0;
      for (int f = 0; f < mesh->GetNFaces(); f++)
      {
         int e1, e2;
         mesh->GetFaceElements(f, &e1, &e2);
         if (e2 < 0) { continue; }
         if (mesh->GetFaceGeometry(f) == Geometry::SQUARE)
         {
            nquad++;
            REQUIRE(std::min(e1, e2) == 0);
            REQUIRE(std::max(e1, e2) == 2);
         }
         else
         {
            REQUIRE(mesh->GetFaceGeometry(f) == Geometry::POLYGON);
            npent++;
            REQUIRE(e1 == 0);
            REQUIRE(e2 == 1);
         }
      }
      REQUIRE(nquad == 1);
      REQUIRE(npent == 1);
      CheckFaceOrientations(*mesh);
      CheckRoundTrip(*mesh);

      // edges of faces, and edges of elements
      for (int f = 0; f < mesh->GetNFaces(); f++)
      {
         Array<int> fe, fo, fv;
         mesh->GetFaceEdges(f, fe, fo);
         mesh->GetFaceVertices(f, fv);
         REQUIRE(fe.Size() == fv.Size());
      }
      Array<int> ee, eo;
      mesh->GetElementEdges(0, ee, eo);
      REQUIRE(ee.Size() == 15);
      mesh->GetElementEdges(2, ee, eo);
      REQUIRE(ee.Size() == 12);

      // copy constructor
      Mesh copy(*mesh);
      REQUIRE(copy.GetNE() == 3);
      REQUIRE(copy.GetNFaces() == 18);
      REQUIRE(copy.GetNEdges() == 33);
      REQUIRE(copy.GetNBE() == 16);
      REQUIRE(copy.HasPolytopes());
      REQUIRE(copy.ElementToElementTable().RowSize(0) == 2);
      delete mesh;
   }

   SECTION("Orientation of the shared pentagon: all rotations and reflections")
   {
      std::set<int> seen;
      for (int reflect = 0; reflect < 2; reflect++)
      {
         for (int rot = 0; rot < 5; rot++)
         {
            Mesh *mesh = build(rot, reflect);
            Array<int> faces, ori;
            mesh->GetElementFaces(1, faces, ori);
            int found = 0;
            for (int j = 0; j < faces.Size(); j++)
            {
               int e1, e2;
               mesh->GetFaceElements(faces[j], &e1, &e2);
               if (e1 != 0) { continue; }
               found++;
               const int o = ori[j];
               REQUIRE(o % 2 == (reflect ? 0 : 1));
               Array<int> base, ev, perm, test(5);
               mesh->GetFaceVertices(faces[j], base);
               mesh->GetElementVertices(1, ev);
               const int *lv = mesh->GetElement(1)->GetFaceVertices(j);
               for (int k = 0; k < 5; k++) { test[k] = ev[lv[k]]; }
               Polygon::OrientationPermutation(5, o, perm);
               for (int k = 0; k < 5; k++) { REQUIRE(test[perm[k]] == base[k]); }
               REQUIRE(Polygon::Orientation(5, base, test) == o);
               seen.insert(o);
            }
            REQUIRE(found == 1);
            delete mesh;
         }
      }
      REQUIRE(seen.size() == 10);
   }
}

TEST_CASE("Polyhedra with tets and prisms", "[NGonGeom]")
{
   SECTION("Truncated tetrahedron with a tet on a triangular face")
   {
      std::vector<Vec3> P;
      for (int p = 0; p < 3; p++)
      {
         for (int s = 0; s < 4; s++)
         {
            Vec3 x = {1.0, 1.0, 1.0};
            x[p] = 3.0;
            if (s == 1) { x[0] = -x[0]; x[1] = -x[1]; }
            if (s == 2) { x[1] = -x[1]; x[2] = -x[2]; }
            if (s == 3) { x[0] = -x[0]; x[2] = -x[2]; }
            P.push_back(x);
         }
      }
      const Faces f = HullFaces(P, Range(0, 12));
      int tri = -1;
      for (int j = 0; j < (int) f.size(); j++) { if (f[j].size() == 3) { tri = j; break; } }
      REQUIRE(tri >= 0);
      // apex outside the triangle, along its outward normal
      Vec3 c = {0, 0, 0};
      for (int v : f[tri]) { for (int d = 0; d < 3; d++) { c[d] += P[v][d]/3; } }
      P.push_back({2*c[0], 2*c[1], 2*c[2]});
      std::vector<Element*> el = {NewPolyhedron(f)};
      // tet (a, b, c, apex) with (a, b, c) the polyhedron's outward face:
      // the apex lies on the positive side, so the tet is positive
      el.push_back(new Tetrahedron(f[tri][0], f[tri][1], f[tri][2], 12, 2));
      Mesh mesh = MakeMesh(3, P, el);
      REQUIRE(mesh.CheckElementOrientation(false) == 0);
      REQUIRE(mesh.GetNV() == 13);
      REQUIRE(mesh.GetNEdges() == 18 + 3);
      REQUIRE(mesh.GetNFaces() == 8 + 3);
      REQUIRE(mesh.GetNBE() == 7 + 3);
      REQUIRE(mesh.EulerNumber() == 1);
      REQUIRE(Neighbors(mesh, 0, 1));
      CheckFaceOrientations(mesh);
      CheckRoundTrip(mesh);
   }

   SECTION("Hexagonal prism with a wedge on a quad face")
   {
      std::vector<Vec3> P;
      AddPrismPoints(P, RegularPolygon(6), 0.0);
      AddPrismPoints(P, RegularPolygon(6), 1.0);
      // wedge triangle: hexagon vertices 0, 1 and a point outside that edge
      const real_t mx = 0.5*(P[0][0] + P[1][0]), my = 0.5*(P[0][1] + P[1][1]);
      P.push_back({2*mx, 2*my, 0.0}); // 12
      P.push_back({2*mx, 2*my, 1.0}); // 13
      std::vector<Element*> el = {NewPolyhedron(HullFaces(P, Range(0, 12)))};
      el.push_back(new Wedge(1, 0, 12, 7, 6, 13, 2));
      Mesh mesh = MakeMesh(3, P, el);
      REQUIRE(mesh.CheckElementOrientation(false) == 0);
      REQUIRE(mesh.GetNV() == 14);
      REQUIRE(mesh.GetNEdges() == 18 + 5);
      REQUIRE(mesh.GetNFaces() == 8 + 4);
      REQUIRE(mesh.EulerNumber() == 1);
      REQUIRE(Neighbors(mesh, 0, 1));
      CheckFaceOrientations(mesh);
      CheckRoundTrip(mesh);
   }
}

TEST_CASE("NGonGeom file format", "[NGonGeom]")
{
   SECTION("v1.4 file with comments, attribute sets and a polygon boundary")
   {
      // two pentagons sharing an edge; boundary given explicitly
      const char *text =
         "MFEM mesh v1.4\n"
         "# a comment\n"
         "dimension\n2\n"
         "elements\n2\n"
         "1 16 5 0 1 2 3 4\n"
         "2 16 5 1 5 6 7 2\n"
         "attribute_sets\n1\n\"all\" 2 1 2\n"
         "boundary\n8\n"
         "1 1 0 1\n1 1 2 3\n1 1 3 4\n1 1 4 0\n"
         "2 1 1 5\n2 1 5 6\n2 1 6 7\n2 1 7 2\n"
         "vertices\n8\n2\n"
         "0 0\n1 0\n1 1\n0.5 1.5\n0 1\n2 0\n2 1\n1.5 1.5\n"
         "mfem_mesh_end\n";
      std::istringstream is(text);
      Mesh mesh(is);
      REQUIRE(mesh.GetNE() == 2);
      REQUIRE(mesh.GetNBE() == 8);
      REQUIRE(mesh.GetNEdges() == 9);
      REQUIRE(mesh.EulerNumber2D() == 1);
      REQUIRE(mesh.attribute_sets.AttributeSetExists("all"));
      REQUIRE(mesh.ElementToElementTable().RowSize(0) == 1);
      REQUIRE(mesh.CheckElementOrientation(false) == 0);
      std::stringstream ss;
      mesh.Print(ss);
      REQUIRE(ss.str().find("attribute_sets") != std::string::npos);
      Mesh m2(ss);
      REQUIRE(m2.GetNE() == 2);
      REQUIRE(m2.attribute_sets.AttributeSetExists("all"));
   }

   SECTION("v1.4 polyhedron syntax")
   {
      // unit cube as a polyhedron, faces outward
      const char *text =
         "MFEM mesh v1.4\n"
         "dimension\n3\n"
         "elements\n1\n"
         "1 17 6  4 0 3 2 1  4 4 5 6 7  4 0 1 5 4  4 1 2 6 5  4 2 3 7 6"
         "  4 3 0 4 7\n"
         "boundary\n0\n"
         "vertices\n8\n3\n"
         "0 0 0\n1 0 0\n1 1 0\n0 1 0\n0 0 1\n1 0 1\n1 1 1\n0 1 1\n"
         "mfem_mesh_end\n";
      std::istringstream is(text);
      Mesh mesh(is);
      REQUIRE(mesh.GetNE() == 1);
      REQUIRE(mesh.GetElement(0)->GetNFaces() == 6);
      REQUIRE(mesh.GetNEdges() == 12);
      REQUIRE(mesh.GetNFaces() == 6);
      REQUIRE(mesh.EulerNumber() == 1);
      REQUIRE(mesh.CheckElementOrientation(false) == 0);
   }

   SECTION("Meshes without polytopes are printed as before")
   {
      const char *text =
         "MFEM mesh v1.0\n"
         "\n"
         "#\n"
         "# MFEM Geometry Types (see fem/geom.hpp):\n"
         "#\n"
         "# POINT       = 0\n"
         "# SEGMENT     = 1\n"
         "# TRIANGLE    = 2\n"
         "# SQUARE      = 3\n"
         "# TETRAHEDRON = 4\n"
         "# CUBE        = 5\n"
         "# PRISM       = 6\n"
         "# PYRAMID     = 7\n"
         "#\n"
         "\n"
         "dimension\n"
         "2\n"
         "\n"
         "elements\n"
         "2\n"
         "1 3 0 1 4 3\n"
         "2 2 1 2 4\n"
         "\n"
         "boundary\n"
         "5\n"
         "1 1 0 1\n"
         "1 1 1 2\n"
         "1 1 2 4\n"
         "1 1 4 3\n"
         "1 1 3 0\n"
         "\n"
         "vertices\n"
         "5\n"
         "2\n"
         "0 0\n"
         "1 0\n"
         "2 0\n"
         "0 1\n"
         "1 1\n";
      std::istringstream is(text);
      Mesh mesh(is, 1, 0);
      REQUIRE(!mesh.HasPolytopes());
      REQUIRE(mesh.GetNEdges() == 6);
      std::stringstream ss;
      mesh.Print(ss);
      REQUIRE(ss.str() == text);
   }

   SECTION("Example meshes read as before")
   {
      for (const char *name : {"star.mesh", "beam-tet.mesh", "fichera-mixed.mesh"})
      {
         Mesh mesh = Mesh::LoadFromFile(std::string("../../data/") + name);
         REQUIRE(!mesh.HasPolytopes());
         std::stringstream ss;
         mesh.Print(ss);
         REQUIRE(ss.str().rfind("MFEM mesh v1.0\n", 0) == 0);
         Mesh m2(ss);
         REQUIRE(m2.GetNE() == mesh.GetNE());
         REQUIRE(m2.GetNEdges() == mesh.GetNEdges());
         REQUIRE(m2.GetNumFaces() == mesh.GetNumFaces());
      }
   }
}
