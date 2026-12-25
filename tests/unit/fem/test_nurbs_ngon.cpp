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

// Tests of the n-gon NURBS patches on the new core (ngon/IMPLEMENTATION.md):
// the smooth prolongation P of a triangular patch against the NumPy
// reference ngon/verify_design.py, the properties of P (partition of unity,
// non-negativity, R P = I, geometry in every space), Poisson convergence on a
// triangle and on a triangle with quadrilateral neighbours, refinement that
// keeps the geometry, the v1.3 file round trip and the linear patch test.

#include "mfem.hpp"
#include "unit_tests.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <vector>

using namespace mfem;

namespace
{

// One entry of a column of P: C0 DOF (block, i, j) and value. A DOF shared
// by several blocks is labelled by its smallest (block, i, j).
struct Entry { int b, i, j; real_t v; };
using Column = std::vector<Entry>;

// Reference columns from ngon/triangle_reference.py (verify_design.Patch in
// the block numbering of the C++ implementation), the halves H_0, H_1, H_2
// and the smooth rows m as arguments:
//    python3 triangle_reference.py 2 "0 1" "0 1" "0 1" 1 1 1
const std::vector<Column> ref_p2_111 =
{
   {{0,1,0,1}, {0,2,0,0.5}},
   {{0,2,0,0.5}, {1,0,1,1}},
   {{0,0,1,1}, {0,0,2,0.5}},
   {{0,0,2,0.5}, {2,1,0,1}},
   {{1,1,0,1}, {1,2,0,0.5}},
   {{1,2,0,0.5}, {2,0,1,1}},
   {{0,0,0,1}},
   {{0,1,1,1}},
   {{0,1,2,1}},
   {{0,2,1,1}},
   {{0,2,2,1}},
   {{1,0,0,1}},
   {{1,1,1,1}},
   {{1,2,1,1}},
   {{2,0,0,1}},
   {{2,1,1,1}},
};

// python3 triangle_reference.py 3 "0 1 2" "0 1" "0 1" 2 1 1
const char *ref_0 = R"(
{{0,1,0,1}, {0,2,0,0.5}, {0,3,0,0.25}},
{{0,2,0,0.5}, {0,3,0,0.5}, {1,0,2,0.5}},
{{0,3,0,0.25}, {1,0,1,1}, {1,0,2,0.5}},
{{0,1,1,1}, {0,2,1,0.5}, {0,3,1,0.25}},
{{0,2,1,0.5}, {0,3,1,0.5}, {1,1,2,0.5}},
{{0,3,1,0.25}, {1,1,1,1}, {1,1,2,0.5}},
{{0,0,2,1}, {0,0,3,0.33333333333333337}, {0,0,4,0.16666666666666669}},
{{0,0,3,0.66666666666666663}, {0,0,4,0.58333333333333326}, {2,2,0,0.5}},
{{0,0,4,0.25}, {2,1,0,1}, {2,2,0,0.5}},
{{1,2,0,1}, {1,3,0,0.33333333333333337}, {1,4,0,0.16666666666666669}},
{{1,3,0,0.66666666666666663}, {1,4,0,0.58333333333333326}, {2,0,2,0.5}},
{{1,4,0,0.25}, {2,0,1,1}, {2,0,2,0.5}},
{{0,0,0,1}},
{{0,0,1,1}},
{{0,1,2,1}},
{{0,1,3,1}},
{{0,1,4,1}},
{{0,2,2,1}},
{{0,2,3,1}},
{{0,2,4,1}},
{{0,3,2,1}},
{{0,3,3,1}},
{{0,3,4,1}},
{{1,0,0,1}},
{{1,1,0,1}},
{{1,2,1,1}},
{{1,3,1,1}},
{{1,4,1,1}},
{{1,2,2,1}},
{{1,3,2,1}},
{{1,4,2,1}},
{{2,0,0,1}},
{{2,1,1,1}},
{{2,2,1,1}},
{{2,1,2,1}},
{{2,2,2,1}},
)";

// python3 triangle_reference.py 2 "0 2.25 2.625 3" "0 2.25 2.625 3" "0 2.25 2.625 3" 3 3 3
const char *ref_1 = R"(
{{0,3,0,1}, {0,4,0,0.5}},
{{0,4,0,0.5}, {1,0,3,1}},
{{0,3,1,1}, {0,4,1,0.5}},
{{0,4,1,0.5}, {1,1,3,1}},
{{0,3,2,1}, {0,4,2,0.5}},
{{0,4,2,0.5}, {1,2,3,1}},
{{0,0,3,1}, {0,0,4,0.5}},
{{0,0,4,0.5}, {2,3,0,1}},
{{0,1,3,1}, {0,1,4,0.5}},
{{0,1,4,0.5}, {2,3,1,1}},
{{0,2,3,1}, {0,2,4,0.5}},
{{0,2,4,0.5}, {2,3,2,1}},
{{1,3,0,1}, {1,4,0,0.5}},
{{1,4,0,0.5}, {2,0,3,1}},
{{1,3,1,1}, {1,4,1,0.5}},
{{1,4,1,0.5}, {2,1,3,1}},
{{1,3,2,1}, {1,4,2,0.5}},
{{1,4,2,0.5}, {2,2,3,1}},
{{0,0,0,1}},
{{0,0,1,1}},
{{0,0,2,1}},
{{0,1,0,1}},
{{0,1,1,1}},
{{0,1,2,1}},
{{0,2,0,1}},
{{0,2,1,1}},
{{0,2,2,1}},
{{0,3,3,1}},
{{0,3,4,1}},
{{0,4,3,1}},
{{0,4,4,1}},
{{1,0,0,1}},
{{1,1,0,1}},
{{1,2,0,1}},
{{1,0,1,1}},
{{1,1,1,1}},
{{1,2,1,1}},
{{1,0,2,1}},
{{1,1,2,1}},
{{1,2,2,1}},
{{1,3,3,1}},
{{1,4,3,1}},
{{2,0,0,1}},
{{2,1,0,1}},
{{2,2,0,1}},
{{2,0,1,1}},
{{2,1,1,1}},
{{2,2,1,1}},
{{2,0,2,1}},
{{2,1,2,1}},
{{2,2,2,1}},
{{2,3,3,1}},
)";

// python3 triangle_reference.py 2 "0 1.125 2.25 2.4375 2.625 2.8125 3" "0 1.125 2.25 2.4375 2.625 2.8125 3" "0 1.125 2.25 2.4375 2.625 2.8125 3" 4 4 4
const char *ref_2 = R"(
{{0,6,0,1}, {0,7,0,0.5}},
{{0,7,0,0.5}, {1,0,6,1}},
{{0,6,1,1}, {0,7,1,0.5}},
{{0,7,1,0.5}, {1,1,6,1}},
{{0,6,2,1}, {0,7,2,0.5}},
{{0,7,2,0.5}, {1,2,6,1}},
{{0,6,3,1}, {0,7,3,0.5}},
{{0,7,3,0.5}, {1,3,6,1}},
{{0,0,6,1}, {0,0,7,0.5}},
{{0,0,7,0.5}, {2,6,0,1}},
{{0,1,6,1}, {0,1,7,0.5}},
{{0,1,7,0.5}, {2,6,1,1}},
{{0,2,6,1}, {0,2,7,0.5}},
{{0,2,7,0.5}, {2,6,2,1}},
{{0,3,6,1}, {0,3,7,0.5}},
{{0,3,7,0.5}, {2,6,3,1}},
{{1,6,0,1}, {1,7,0,0.5}},
{{1,7,0,0.5}, {2,0,6,1}},
{{1,6,1,1}, {1,7,1,0.5}},
{{1,7,1,0.5}, {2,1,6,1}},
{{1,6,2,1}, {1,7,2,0.5}},
{{1,7,2,0.5}, {2,2,6,1}},
{{1,6,3,1}, {1,7,3,0.5}},
{{1,7,3,0.5}, {2,3,6,1}},
{{0,0,0,1}},
{{0,0,1,1}},
{{0,0,2,1}},
{{0,0,3,1}},
{{0,0,4,1}},
{{0,0,5,1}},
{{0,1,0,1}},
{{0,1,1,1}},
{{0,1,2,1}},
{{0,1,3,1}},
{{0,1,4,1}},
{{0,1,5,1}},
{{0,2,0,1}},
{{0,2,1,1}},
{{0,2,2,1}},
{{0,2,3,1}},
{{0,2,4,1}},
{{0,2,5,1}},
{{0,3,0,1}},
{{0,3,1,1}},
{{0,3,2,1}},
{{0,3,3,1}},
{{0,3,4,1}},
{{0,3,5,1}},
{{0,4,0,1}},
{{0,4,1,1}},
{{0,4,2,1}},
{{0,4,3,1}},
{{0,4,4,1}},
{{0,4,5,1}},
{{0,4,6,1}},
{{0,4,7,1}},
{{0,5,0,1}},
{{0,5,1,1}},
{{0,5,2,1}},
{{0,5,3,1}},
{{0,5,4,1}},
{{0,5,5,1}},
{{0,5,6,1}},
{{0,5,7,1}},
{{0,6,4,1}},
{{0,6,5,1}},
{{0,6,6,1}},
{{0,6,7,1}},
{{0,7,4,1}},
{{0,7,5,1}},
{{0,7,6,1}},
{{0,7,7,1}},
{{1,0,0,1}},
{{1,1,0,1}},
{{1,2,0,1}},
{{1,3,0,1}},
{{1,4,0,1}},
{{1,5,0,1}},
{{1,0,1,1}},
{{1,1,1,1}},
{{1,2,1,1}},
{{1,3,1,1}},
{{1,4,1,1}},
{{1,5,1,1}},
{{1,0,2,1}},
{{1,1,2,1}},
{{1,2,2,1}},
{{1,3,2,1}},
{{1,4,2,1}},
{{1,5,2,1}},
{{1,0,3,1}},
{{1,1,3,1}},
{{1,2,3,1}},
{{1,3,3,1}},
{{1,4,3,1}},
{{1,5,3,1}},
{{1,0,4,1}},
{{1,1,4,1}},
{{1,2,4,1}},
{{1,3,4,1}},
{{1,4,4,1}},
{{1,5,4,1}},
{{1,6,4,1}},
{{1,7,4,1}},
{{1,0,5,1}},
{{1,1,5,1}},
{{1,2,5,1}},
{{1,3,5,1}},
{{1,4,5,1}},
{{1,5,5,1}},
{{1,6,5,1}},
{{1,7,5,1}},
{{1,4,6,1}},
{{1,5,6,1}},
{{1,6,6,1}},
{{1,7,6,1}},
{{2,0,0,1}},
{{2,1,0,1}},
{{2,2,0,1}},
{{2,3,0,1}},
{{2,4,0,1}},
{{2,5,0,1}},
{{2,0,1,1}},
{{2,1,1,1}},
{{2,2,1,1}},
{{2,3,1,1}},
{{2,4,1,1}},
{{2,5,1,1}},
{{2,0,2,1}},
{{2,1,2,1}},
{{2,2,2,1}},
{{2,3,2,1}},
{{2,4,2,1}},
{{2,5,2,1}},
{{2,0,3,1}},
{{2,1,3,1}},
{{2,2,3,1}},
{{2,3,3,1}},
{{2,4,3,1}},
{{2,5,3,1}},
{{2,0,4,1}},
{{2,1,4,1}},
{{2,2,4,1}},
{{2,3,4,1}},
{{2,4,4,1}},
{{2,5,4,1}},
{{2,6,4,1}},
{{2,0,5,1}},
{{2,1,5,1}},
{{2,2,5,1}},
{{2,3,5,1}},
{{2,4,5,1}},
{{2,5,5,1}},
{{2,6,5,1}},
{{2,4,6,1}},
{{2,5,6,1}},
{{2,6,6,1}},
)";

// python3 triangle_reference.py 4 "0 1 2" "0 1 2" "0 1 2" 2 2 2
const char *ref_3 = R"(
{{0,2,0,1}, {0,3,0,0.33333333333333337}, {0,4,0,0.11111111111111113}, {0,5,0,0.055555555555555566}},
{{0,3,0,0.66666666666666663}, {0,4,0,0.55555555555555558}, {0,5,0,0.44444444444444448}, {1,0,4,0.33333333333333337}},
{{0,4,0,0.33333333333333331}, {0,5,0,0.44444444444444442}, {1,0,3,0.66666666666666674}, {1,0,4,0.55555555555555558}},
{{0,5,0,0.055555555555555552}, {1,0,2,1}, {1,0,3,0.33333333333333331}, {1,0,4,0.1111111111111111}},
{{0,2,1,1}, {0,3,1,0.33333333333333337}, {0,4,1,0.11111111111111113}, {0,5,1,0.055555555555555566}},
{{0,3,1,0.66666666666666663}, {0,4,1,0.55555555555555558}, {0,5,1,0.44444444444444448}, {1,1,4,0.33333333333333337}},
{{0,4,1,0.33333333333333331}, {0,5,1,0.44444444444444442}, {1,1,3,0.66666666666666674}, {1,1,4,0.55555555555555558}},
{{0,5,1,0.055555555555555552}, {1,1,2,1}, {1,1,3,0.33333333333333331}, {1,1,4,0.1111111111111111}},
{{0,0,2,1}, {0,0,3,0.33333333333333337}, {0,0,4,0.11111111111111113}, {0,0,5,0.055555555555555566}},
{{0,0,3,0.66666666666666663}, {0,0,4,0.55555555555555558}, {0,0,5,0.44444444444444448}, {2,4,0,0.33333333333333337}},
{{0,0,4,0.33333333333333331}, {0,0,5,0.44444444444444442}, {2,3,0,0.66666666666666674}, {2,4,0,0.55555555555555558}},
{{0,0,5,0.055555555555555552}, {2,2,0,1}, {2,3,0,0.33333333333333331}, {2,4,0,0.1111111111111111}},
{{0,1,2,1}, {0,1,3,0.33333333333333337}, {0,1,4,0.11111111111111113}, {0,1,5,0.055555555555555566}},
{{0,1,3,0.66666666666666663}, {0,1,4,0.55555555555555558}, {0,1,5,0.44444444444444448}, {2,4,1,0.33333333333333337}},
{{0,1,4,0.33333333333333331}, {0,1,5,0.44444444444444442}, {2,3,1,0.66666666666666674}, {2,4,1,0.55555555555555558}},
{{0,1,5,0.055555555555555552}, {2,2,1,1}, {2,3,1,0.33333333333333331}, {2,4,1,0.1111111111111111}},
{{1,2,0,1}, {1,3,0,0.33333333333333337}, {1,4,0,0.11111111111111113}, {1,5,0,0.055555555555555566}},
{{1,3,0,0.66666666666666663}, {1,4,0,0.55555555555555558}, {1,5,0,0.44444444444444448}, {2,0,4,0.33333333333333337}},
{{1,4,0,0.33333333333333331}, {1,5,0,0.44444444444444442}, {2,0,3,0.66666666666666674}, {2,0,4,0.55555555555555558}},
{{1,5,0,0.055555555555555552}, {2,0,2,1}, {2,0,3,0.33333333333333331}, {2,0,4,0.1111111111111111}},
{{1,2,1,1}, {1,3,1,0.33333333333333337}, {1,4,1,0.11111111111111113}, {1,5,1,0.055555555555555566}},
{{1,3,1,0.66666666666666663}, {1,4,1,0.55555555555555558}, {1,5,1,0.44444444444444448}, {2,1,4,0.33333333333333337}},
{{1,4,1,0.33333333333333331}, {1,5,1,0.44444444444444442}, {2,1,3,0.66666666666666674}, {2,1,4,0.55555555555555558}},
{{1,5,1,0.055555555555555552}, {2,1,2,1}, {2,1,3,0.33333333333333331}, {2,1,4,0.1111111111111111}},
{{0,0,0,1}},
{{0,0,1,1}},
{{0,1,0,1}},
{{0,1,1,1}},
{{0,2,2,1}},
{{0,2,3,1}},
{{0,2,4,1}},
{{0,2,5,1}},
{{0,3,2,1}},
{{0,3,3,1}},
{{0,3,4,1}},
{{0,3,5,1}},
{{0,4,2,1}},
{{0,4,3,1}},
{{0,4,4,1}},
{{0,4,5,1}},
{{0,5,2,1}},
{{0,5,3,1}},
{{0,5,4,1}},
{{0,5,5,1}},
{{1,0,0,1}},
{{1,1,0,1}},
{{1,0,1,1}},
{{1,1,1,1}},
{{1,2,2,1}},
{{1,3,2,1}},
{{1,4,2,1}},
{{1,5,2,1}},
{{1,2,3,1}},
{{1,3,3,1}},
{{1,4,3,1}},
{{1,5,3,1}},
{{1,2,4,1}},
{{1,3,4,1}},
{{1,4,4,1}},
{{1,5,4,1}},
{{2,0,0,1}},
{{2,1,0,1}},
{{2,0,1,1}},
{{2,1,1,1}},
{{2,2,2,1}},
{{2,3,2,1}},
{{2,4,2,1}},
{{2,2,3,1}},
{{2,3,3,1}},
{{2,4,3,1}},
{{2,2,4,1}},
{{2,3,4,1}},
{{2,4,4,1}},
)";

// Parse the columns printed by triangle_reference.py.
std::vector<Column> Parse(const char *text)
{
   std::vector<Column> cols;
   std::istringstream is(text);
   std::string line;
   while (std::getline(is, line))
   {
      if (line.empty() || line[0] != '{') { continue; }
      for (char &ch : line) { if (ch == '{' || ch == '}' || ch == ',') { ch = ' '; } }
      std::istringstream ls(line);
      Column c;
      Entry e;
      while (ls >> e.b >> e.i >> e.j >> e.v) { c.push_back(e); }
      cols.push_back(c);
   }
   return cols;
}

nurbs::SpaceExtension const &Core(const FiniteElementSpace &fes)
{
   return *fes.GetNURBSCore();
}

// The columns of P of the scalar space @a fes on the triangle mesh @a m
// (patches 0, 1, 2 = blocks 0, 1, 2), labelled as in the reference.
std::vector<Column> Columns(const FiniteElementSpace &fes)
{
   const nurbs::SpaceExtension &se = Core(fes);
   std::map<int, std::array<int, 3>> lab;
   for (int q = 0; q < 3; q++)
   {
      const Array<int> &map = se.PatchDofMap(q);
      const int n0 = se.PatchKnots(q, 0).NumBasis();
      for (int t = 0; t < map.Size(); t++)
      {
         const std::array<int, 3> l{q, t % n0, t / n0};
         auto it = lab.find(map[t]);
         if (it == lab.end() || l < it->second) { lab[map[t]] = l; }
      }
   }
   const SparseMatrix *P = fes.GetConformingProlongation();
   REQUIRE(P != nullptr);
   std::unique_ptr<SparseMatrix> Pt(Transpose(*P));
   std::vector<Column> cols(Pt->Height());
   for (int c = 0; c < Pt->Height(); c++)
   {
      for (int k = 0; k < Pt->RowSize(c); k++)
      {
         const real_t v = Pt->GetRowEntries(c)[k];
         if (std::abs(v) < 1e-15) { continue; }
         const auto &l = lab[Pt->GetRowColumns(c)[k]];
         cols[c].push_back({l[0], l[1], l[2], v});
      }
   }
   return cols;
}

bool Less(const Column &a, const Column &b)
{
   const size_t n = std::min(a.size(), b.size());
   for (size_t k = 0; k < n; k++)
   {
      const std::array<int, 3> x{a[k].b, a[k].i, a[k].j}, y{b[k].b, b[k].i, b[k].j};
      if (x != y) { return x < y; }
      if (std::abs(a[k].v - b[k].v) > 1e-12) { return a[k].v < b[k].v; }
   }
   return a.size() < b.size();
}

void Canonical(std::vector<Column> &cols)
{
   for (Column &c : cols)
   {
      std::sort(c.begin(), c.end(), [](const Entry &x, const Entry &y)
      {
         return std::array<int, 3> {x.b, x.i, x.j} <
                std::array<int, 3> {y.b, y.i, y.j};
      });
   }
   std::sort(cols.begin(), cols.end(), Less);
}

real_t MaxDiff(std::vector<Column> a, std::vector<Column> b)
{
   Canonical(a);
   Canonical(b);
   if (a.size() != b.size()) { return infinity(); }
   real_t d = 0.0;
   for (size_t c = 0; c < a.size(); c++)
   {
      if (a[c].size() != b[c].size()) { return infinity(); }
      for (size_t k = 0; k < a[c].size(); k++)
      {
         if (a[c][k].b != b[c][k].b || a[c][k].i != b[c][k].i ||
             a[c][k].j != b[c][k].j) { return infinity(); }
         d = std::max(d, std::abs(a[c][k].v - b[c][k].v));
      }
   }
   return d;
}

Mesh *TriangleMesh(int q, int s01, int s12, int s20, real_t cap = 0.25)
{
   nurbs::NGonMeshBuilder b(2);
   b.SetDegree(q);
   b.SetCapSize(cap);
   b.AddVertex(0.0, 0.0);
   b.AddVertex(1.0, 0.0);
   b.AddVertex(0.3, 0.9);
   b.AddPolygon({0, 1, 2});
   b.SetEdgeSpans(0, 1, s01);
   b.SetEdgeSpans(1, 2, s12);
   b.SetEdgeSpans(2, 0, s20);
   return b.Build();
}

// A triangle with a quadrilateral on every edge.
Mesh *Mixed(int q, int spans)
{
   nurbs::NGonMeshBuilder b(2);
   b.SetDegree(q);
   b.SetDefaultSpans(spans);
   const real_t X[9][2] = {{0, 0}, {1, 0}, {0.5, 0.8}, {0, -0.6}, {1, -0.6},
      {1.6, 0.3}, {1.1, 1.1}, {-0.1, 1.1}, {-0.6, 0.3}
   };
   for (int i = 0; i < 9; i++) { b.AddVertex(X[i][0], X[i][1]); }
   b.AddPolygon({0, 1, 2});
   b.AddPolygon({3, 4, 1, 0});
   b.AddPolygon({1, 5, 6, 2});
   b.AddPolygon({2, 7, 8, 0});
   return b.Build();
}

// A regular polygon with n corners (or, with @a arcs, the unit disc as an
// n-gon with circular-arc edges: rational quadratic, one span each).
Mesh *RegularPolygon(int n, int q, int spans, bool arcs = false)
{
   nurbs::NGonMeshBuilder b(2);
   b.SetDegree(q);
   b.SetDefaultSpans(spans);
   Array<int> v(n);
   const real_t t0 = arcs ? 0.0 : 0.1;
   for (int i = 0; i < n; i++)
   {
      const real_t t = 2*M_PI*i/n + t0;
      v[i] = b.AddVertex(std::cos(t), std::sin(t));
   }
   b.AddPolygon(v);
   for (int i = 0; arcs && i < n; i++)
   {
      const real_t a0 = 2*M_PI*i/n, a1 = 2*M_PI*(i + 1)/n;
      const real_t h = 0.5*(a1 - a0), w = std::cos(h), am = 0.5*(a0 + a1);
      DenseMatrix cp(3, 3);
      const real_t X[3][2] = {{std::cos(a0), std::sin(a0)},
         {std::cos(am)/w, std::sin(am)/w}, {std::cos(a1), std::sin(a1)}
      };
      const real_t W[3] = {1.0, w, 1.0};
      for (int j = 0; j < 3; j++)
      {
         cp(0, j) = W[j]*X[j][0];
         cp(1, j) = W[j]*X[j][1];
         cp(2, j) = W[j];
      }
      b.SetEdgeCurve(v[i], v[(i + 1) % n],
                     nurbs::Knots(2, Vector({0.0, 0.0, 0.0, 1.0, 1.0, 1.0})),
                     cp);
   }
   return b.Build();
}

// A hexagon with a quadrilateral, a triangle and a pentagon on three of its
// edges.
Mesh *Poly(int q, int spans)
{
   nurbs::NGonMeshBuilder b(2);
   b.SetDegree(q);
   b.SetDefaultSpans(spans);
   std::vector<std::array<real_t, 2>> X;
   for (int i = 0; i < 6; i++)
   {
      X.push_back({std::cos(M_PI*i/3), std::sin(M_PI*i/3)});
   }
   auto out = [&](int a, int c, real_t s, real_t h)
   {
      const real_t dx = X[c][0] - X[a][0], dy = X[c][1] - X[a][1];
      return std::array<real_t, 2> {X[a][0] + s*dx + h*dy, X[a][1] + s*dy - h*dx};
   };
   X.push_back(out(0, 1, 0.0, 0.8));
   X.push_back(out(0, 1, 1.0, 0.8));
   X.push_back(out(2, 3, 0.5, 0.9));
   X.push_back(out(4, 5, -0.1, 0.5));
   X.push_back(out(4, 5, 0.5, 1.0));
   X.push_back(out(4, 5, 1.1, 0.5));
   for (auto &x : X) { b.AddVertex(x[0], x[1]); }
   b.AddPolygon({0, 1, 2, 3, 4, 5});
   b.AddPolygon({0, 6, 7, 1});
   b.AddPolygon({2, 8, 3});
   b.AddPolygon({4, 9, 10, 11, 5});
   return b.Build();
}

// Smooth exact solution of -Delta u + u = f with natural boundary data (in
// 3D with the factor cos(z)).
real_t Cz(const Vector &x) { return (x.Size() == 3) ? std::cos(x(2)) : 1.0; }
real_t U(const Vector &x)
{
   return std::sin(2*x(0) + 1)*std::cos(3*x(1))*Cz(x);
}
void GradU(const Vector &x, Vector &g)
{
   g.SetSize(x.Size());
   g(0) = 2*std::cos(2*x(0) + 1)*std::cos(3*x(1))*Cz(x);
   g(1) = -3*std::sin(2*x(0) + 1)*std::sin(3*x(1))*Cz(x);
   if (x.Size() == 3)
   {
      g(2) = -std::sin(2*x(0) + 1)*std::cos(3*x(1))*std::sin(x(2));
   }
}
real_t F(const Vector &x) { return (x.Size() == 3 ? 15 : 14)*U(x); }

// Solve -Delta u + u = f, natural boundary conditions; return the L2 and H1
// errors. With @a linear, u = 1 + x + 2 y (- z/2 in 3D) (patch test).
void Solve(Mesh &mesh, int order, bool linear, real_t &l2, real_t &h1,
           int extra_quad = 0)
{
   const int dim = mesh.Dimension();
   const Geometry::Type eg = (dim == 3) ? Geometry::CUBE : Geometry::SQUARE;
   const Geometry::Type bg = (dim == 3) ? Geometry::SQUARE : Geometry::SEGMENT;
   std::unique_ptr<FiniteElementCollection> fec(
      mesh.NewNaturalFECollection(order));
   FiniteElementSpace fes(&mesh, fec.get());
   FunctionCoefficient u_lin([](const Vector &x)
   {
      return 1 + x(0) + 2*x(1) - ((x.Size() == 3) ? 0.5*x(2) : 0.0);
   });
   VectorFunctionCoefficient g_lin(dim, [](const Vector &x, Vector &g)
   {
      g.SetSize(x.Size());
      g(0) = 1.0;
      g(1) = 2.0;
      if (x.Size() == 3) { g(2) = -0.5; }
   });
   FunctionCoefficient u_s(U), f_s(F);
   VectorFunctionCoefficient g_s(dim, GradU);
   Coefficient &u = linear ? (Coefficient&) u_lin : (Coefficient&) u_s;
   Coefficient &f = linear ? (Coefficient&) u_lin : (Coefficient&) f_s;
   VectorCoefficient &g = linear ? (VectorCoefficient&) g_lin :
                          (VectorCoefficient&) g_s;
   const int qo = 2*order + 6 + extra_quad;
   const IntegrationRule &ir = IntRules.Get(eg, qo);
   const IntegrationRule &irb = IntRules.Get(bg, qo);
   LinearForm b(&fes);
   b.AddDomainIntegrator(new DomainLFIntegrator(f, &ir));
   auto *bn = new BoundaryNormalLFIntegrator(g);
   bn->SetIntRule(&irb);
   b.AddBoundaryIntegrator(bn);
   b.Assemble();
   BilinearForm a(&fes);
   a.AddDomainIntegrator(new DiffusionIntegrator(&ir));
   a.AddDomainIntegrator(new MassIntegrator(&ir));
   if (mesh.GetNumNURBSInterfaceFaces() > 0)
   {
      // DG interfaces (DG composite interfaces, the DG mode): SIPG
      const real_t kappa = 2*(order + 1.0)*(order + 1.0);
      auto *dg = new DGDiffusionIntegrator(-1.0, kappa);
      dg->SetIntRule(&irb);
      a.AddInterfaceFaceIntegrator(dg);
   }
   a.Assemble();
   GridFunction x(&fes);
   x = 0.0;
   Array<int> ess;
   OperatorPtr A;
   Vector B, X;
   a.FormLinearSystem(ess, x, b, A, X, B);
   GSSmoother M((SparseMatrix&)(*A));
   CGSolver cg;
   cg.SetOperator(*A);
   cg.SetPreconditioner(M);
   cg.SetRelTol(1e-14);
   cg.SetAbsTol(0.0);
   cg.SetMaxIter(100000);
   cg.SetPrintLevel(0);
   cg.Mult(B, X);
   REQUIRE(cg.GetConverged());
   a.RecoverFEMSolution(X, b, x);
   const IntegrationRule *irs[Geometry::NumGeom];
   for (int i = 0; i < Geometry::NumGeom; i++) { irs[i] = nullptr; }
   irs[eg] = &ir;
   l2 = x.ComputeL2Error(u, irs);
   h1 = x.ComputeGradError(&g, irs);
}

// Area and first and second moments of the domain (to check that refinement
// keeps the geometry).
void Moments(Mesh &mesh, real_t m[6])
{
   for (int k = 0; k < 6; k++) { m[k] = 0.0; }
   const IntegrationRule &ir = IntRules.Get(Geometry::SQUARE, 12);
   Vector x;
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      ElementTransformation *T = mesh.GetElementTransformation(e);
      for (int i = 0; i < ir.GetNPoints(); i++)
      {
         const IntegrationPoint &ip = ir.IntPoint(i);
         T->SetIntPoint(&ip);
         T->Transform(ip, x);
         const real_t w = ip.weight*T->Weight();
         const real_t v[6] = {1, x(0), x(1), x(0)*x(0), x(0)*x(1), x(1)*x(1)};
         for (int k = 0; k < 6; k++) { m[k] += w*v[k]; }
      }
   }
}

} // namespace

TEST_CASE("NGon smoothing matrix", "[NURBSNew][NGon]")
{
   // C^1 cut of degree 2 with uniform knots: the C0 functions next to the
   // cut are (1, 1/2, 0), (0, 1/2, 1) in the smooth ones
   Vector kl({-2.0, -1.0}), kr({1.0, 2.0});
   DenseMatrix E;
   nurbs::SmoothingMatrix(kl, 0.0, kr, 2, 1, E);
   REQUIRE(E.Height() == 3);
   REQUIRE(E.Width() == 2);
   CHECK(E(0, 0) == MFEM_Approx(1.0));
   CHECK(E(1, 0) == MFEM_Approx(0.5));
   CHECK(E(1, 1) == MFEM_Approx(0.5));
   CHECK(E(2, 1) == MFEM_Approx(1.0));
   CHECK(std::abs(E(0, 1)) < 1e-15);
   CHECK(std::abs(E(2, 0)) < 1e-15);
   // every column of E is a partition of unity piece: rows sum to one
   for (int p = 2; p <= 4; p++)
   {
      for (int k = 1; k < p; k++)
      {
         Vector a(p), b(p);
         for (int i = 0; i < p; i++) { a(i) = -0.7*(p - i); b(i) = 1.3*(i + 1); }
         nurbs::SmoothingMatrix(a, 0.0, b, p, k, E);
         REQUIRE(E.Height() == 2*k + 1);
         REQUIRE(E.Width() == k + 1);
         for (int r = 0; r < E.Height(); r++)
         {
            real_t s = 0.0;
            for (int c = 0; c < E.Width(); c++)
            {
               s += E(r, c);
               CHECK(E(r, c) >= -1e-15);
            }
            CHECK(s == MFEM_Approx(1.0));
         }
      }
   }
}

TEST_CASE("NGon triangle prolongation vs NumPy", "[NURBSNew][NGon]")
{
   SECTION("p = 2, halves (1, 1, 1), stored reference")
   {
      std::unique_ptr<Mesh> m(TriangleMesh(2, 2, 2, 2));
      std::unique_ptr<FiniteElementCollection> fec(m->NewNaturalFECollection(2));
      FiniteElementSpace fes(m.get(), fec.get());
      CHECK(MaxDiff(Columns(fes), ref_p2_111) < 1e-12);
   }
   SECTION("unequal halves, higher degree, graded cap, refined")
   {
      // (degree, edge spans (0,1), (1,2), (2,0), refinements, reference);
      // the edge spans give the halves (s0, s1, s2) of the reference; the
      // graded knots are those of the cap size 0.25
      struct Case { int p, s01, s12, s20, ref; const char *cols; };
      const Case cases[] =
      {
         {3, 2, 3, 3, 0, ref_0},
         {2, 6, 6, 6, 0, ref_1},
         {2, 6, 6, 6, 1, ref_2},
         {4, 4, 4, 4, 0, ref_3},
      };
      for (const Case &c : cases)
      {
         CAPTURE(c.p, c.s01, c.s12, c.s20, c.ref);
         std::unique_ptr<Mesh> m(TriangleMesh(c.p, c.s01, c.s12, c.s20));
         for (int l = 0; l < c.ref; l++) { m->UniformRefinement(); }
         std::unique_ptr<FiniteElementCollection> fec(
            m->NewNaturalFECollection(c.p));
         FiniteElementSpace fes(m.get(), fec.get());
         CHECK(MaxDiff(Columns(fes), Parse(c.cols)) < 1e-12);
      }
   }
}

TEST_CASE("NGon prolongation properties", "[NURBSNew][NGon]")
{
   for (int p = 2; p <= 4; p++)
   {
      for (int q = 2; q <= p; q++)
      {
         for (int mixed = 0; mixed <= 1; mixed++)
         {
            CAPTURE(p, q, mixed);
            std::unique_ptr<Mesh> m(mixed ? Mixed(q, 4) : TriangleMesh(q, 5, 4, 3));
            for (int l = 0; l < 2; l++)
            {
               if (l) { m->UniformRefinement(); }
               CHECK(m->NURBSNGonGeometryError() < 1e-12);
               std::unique_ptr<FiniteElementCollection> fec(
                  m->NewNaturalFECollection(p));
               FiniteElementSpace fes(m.get(), fec.get());
               const SparseMatrix &P = *fes.GetConformingProlongation();
               const SparseMatrix &R = *fes.GetConformingRestriction();
               // partition of unity and non-negativity
               Vector one(P.Width()), y(P.Height());
               one = 1.0;
               P.Mult(one, y);
               for (int i = 0; i < y.Size(); i++) { CHECK(y(i) == MFEM_Approx(1.0)); }
               real_t pmin = infinity();
               for (int k = 0; k < P.NumNonZeroElems(); k++)
               {
                  pmin = std::min(pmin, P.GetData()[k]);
               }
               CHECK(pmin > -1e-14);
               // R P = I
               std::unique_ptr<SparseMatrix> RP(Mult(R, P));
               for (int i = 0; i < RP->Height(); i++)
               {
                  for (int k = 0; k < RP->RowSize(i); k++)
                  {
                     const int j = RP->GetRowColumns(i)[k];
                     const real_t v = RP->GetRowEntries(i)[k];
                     CHECK(std::abs(v - (i == j ? 1.0 : 0.0)) < 1e-12);
                  }
               }
               // the geometry is in the space of order p >= q
               const FiniteElementSpace *nfes = m->GetNodes()->FESpace();
               FiniteElementSpace vfes(m.get(), fec.get(), 2, Ordering::byVDIM);
               nurbs::TransferOperator T(*nfes->GetNURBSCore(),
                                         *vfes.GetNURBSCore(), 2,
                                         Ordering::byVDIM);
               Vector xg(vfes.GetVSize()), t(vfes.GetTrueVSize()), z(xg.Size());
               T.Mult(*m->GetNodes(), xg);
               vfes.GetConformingRestriction()->Mult(xg, t);
               vfes.GetConformingProlongation()->Mult(t, z);
               z -= xg;
               CHECK(z.Normlinf() < 1e-12*xg.Normlinf());
            }
         }
      }
   }
}

TEST_CASE("NGon refinement keeps the geometry", "[NURBSNew][NGon]")
{
   for (int mixed = 0; mixed <= 1; mixed++)
   {
      for (int q = 2; q <= 3; q++)
      {
         CAPTURE(mixed, q);
         std::unique_ptr<Mesh> m(mixed ? Mixed(q, 4) : TriangleMesh(q, 6, 6, 6));
         real_t m0[6], m1[6];
         Moments(*m, m0);
         m->UniformRefinement();
         m->UniformRefinement(2);
         Moments(*m, m1);
         for (int k = 0; k < 6; k++) { CHECK(std::abs(m1[k] - m0[k]) < 1e-12); }
      }
   }
}

TEST_CASE("NGon file round trip", "[NURBSNew][NGon]")
{
   for (int ref = 0; ref <= 1; ref++)
   {
      CAPTURE(ref);
      std::unique_ptr<Mesh> m(Mixed(2, 4));
      for (int l = 0; l < ref; l++) { m->UniformRefinement(); }
      std::ostringstream os;
      os.precision(17);
      m->Print(os);
      CHECK(os.str().rfind("MFEM NURBS mesh v1.3", 0) == 0);
      std::istringstream is(os.str());
      Mesh m2(is, 1, 1);
      REQUIRE(m2.HasNURBSNGons());
      REQUIRE(m2.GetNE() == m->GetNE());
      GridFunction d(*m->GetNodes());
      d -= *m2.GetNodes();
      CHECK(d.Normlinf() < 1e-14);
      for (int p = 2; p <= 3; p++)
      {
         std::unique_ptr<FiniteElementCollection> fec(m->NewNaturalFECollection(p));
         FiniteElementSpace f1(m.get(), fec.get()), f2(&m2, fec.get());
         REQUIRE(f1.GetTrueVSize() == f2.GetTrueVSize());
         SparseMatrix D(*f1.GetConformingProlongation());
         D.Add(-1.0, *f2.GetConformingProlongation());
         CHECK(D.MaxNorm() < 1e-14);
      }
   }
}

TEST_CASE("NGon patch test", "[NURBSNew][NGon]")
{
   for (int mixed = 0; mixed <= 1; mixed++)
   {
      for (int q = 2; q <= 3; q++)
      {
         for (int p = q; p <= q + 1; p++)
         {
            CAPTURE(mixed, q, p);
            std::unique_ptr<Mesh> m(mixed ? Mixed(q, 4) : TriangleMesh(q, 4, 5, 3));
            real_t l2, h1;
            Solve(*m, p, true, l2, h1);
            CHECK(l2 < 1e-10);
            CHECK(h1 < 1e-9);
         }
      }
   }
}

TEST_CASE("NGon Poisson convergence", "[NURBSNew][NGon]")
{
   struct Case { int mixed, q, p, spans, levels; };
   const Case cases[] =
   {
      {0, 2, 2, 6, 3}, {0, 3, 3, 6, 3}, {0, 4, 4, 6, 2}, {0, 2, 3, 6, 3},
      {1, 2, 2, 4, 3}, {1, 3, 3, 4, 3}, {1, 4, 4, 4, 2},
   };
   for (const Case &c : cases)
   {
      CAPTURE(c.mixed, c.q, c.p);
      std::unique_ptr<Mesh> m(c.mixed ? Mixed(c.q, c.spans) :
                              TriangleMesh(c.q, c.spans, c.spans, c.spans));
      real_t l2o = 0, h1o = 0, rl2 = 0, rh1 = 0;
      for (int l = 0; l <= c.levels; l++)
      {
         if (l) { m->UniformRefinement(); }
         real_t l2, h1;
         Solve(*m, c.p, false, l2, h1);
         if (l)
         {
            rl2 = std::log2(l2o/l2);
            rh1 = std::log2(h1o/h1);
         }
         l2o = l2;
         h1o = h1;
      }
      CHECK(rl2 > c.p + 1 - 0.25);
      CHECK(rh1 > c.p - 0.15);
   }
}

TEST_CASE("NGon polygons", "[NURBSNew][NGon]")
{
   // pentagon, hexagon, heptagon, octagon (n divisible by 4: the halves
   // are not unique), hexagon + quad + triangle + pentagon
   for (int k = 0; k < 5; k++)
   {
      for (int q = 2; q <= 3; q++)
      {
         CAPTURE(k, q);
         auto make = [&]() -> Mesh*
         {
            const int nk[4] = {5, 6, 7, 8};
            return (k < 4) ? RegularPolygon(nk[k], q, 4) : Poly(q, 4);
         };
         std::unique_ptr<Mesh> m(make());
         CHECK(m->NURBSNGonGeometryError() < 1e-12);
         for (int p = q; p <= q + 1; p++)
         {
            real_t l2, h1;
            Solve(*m, p, true, l2, h1);
            CHECK(l2 < 1e-10);
            CHECK(h1 < 1e-9);
         }
         // P 1 = 1, P >= 0, R P = I
         std::unique_ptr<FiniteElementCollection> fec(m->NewNaturalFECollection(q));
         FiniteElementSpace fes(m.get(), fec.get());
         const SparseMatrix &P = *fes.GetConformingProlongation();
         Vector one(P.Width()), y(P.Height());
         one = 1.0;
         P.Mult(one, y);
         y -= 1.0;
         CHECK(y.Normlinf() < 1e-13);
         std::unique_ptr<SparseMatrix> RP(Mult(*fes.GetConformingRestriction(), P));
         SparseMatrix I(RP->Height());
         for (int i = 0; i < RP->Height(); i++) { I.Set(i, i, 1.0); }
         I.Finalize();
         RP->Add(-1.0, I);
         CHECK(RP->MaxNorm() < 1e-12);
      }
   }
   // convergence on the mixed mesh
   for (int p = 2; p <= 3; p++)
   {
      CAPTURE(p);
      std::unique_ptr<Mesh> m(Poly(p, 4));
      real_t l2o = 0, h1o = 0, rl2 = 0, rh1 = 0;
      for (int l = 0; l <= 3; l++)
      {
         if (l) { m->UniformRefinement(); }
         real_t l2, h1;
         Solve(*m, p, false, l2, h1);
         if (l) { rl2 = std::log2(l2o/l2); rh1 = std::log2(h1o/h1); }
         l2o = l2;
         h1o = h1;
      }
      CHECK(rl2 > p + 1 - 0.25);
      CHECK(rh1 > p - 0.15);
   }
}

TEST_CASE("NGon rational disc", "[NURBSNew][NGon]")
{
   for (int n : {3, 5})
   {
      CAPTURE(n);
      std::unique_ptr<Mesh> m(RegularPolygon(n, 2, 4, true));
      CHECK(m->NURBSNGonGeometryError() < 1e-12);
      // exact boundary and area
      real_t rmax = 0.0, mom[6];
      Vector x;
      for (int be = 0; be < m->GetNBE(); be++)
      {
         ElementTransformation *T = m->GetBdrElementTransformation(be);
         const IntegrationRule &ir = IntRules.Get(Geometry::SEGMENT, 8);
         for (int i = 0; i < ir.GetNPoints(); i++)
         {
            T->Transform(ir.IntPoint(i), x);
            rmax = std::max(rmax, std::abs(x.Norml2() - 1.0));
         }
      }
      CHECK(rmax < 1e-14);
      Moments(*m, mom);
      CHECK(std::abs(mom[0] - M_PI) < 1e-12);
      // the geometry stays exact under refinement
      m->UniformRefinement();
      real_t mom1[6];
      Moments(*m, mom1);
      for (int k = 0; k < 6; k++) { CHECK(std::abs(mom1[k] - mom[k]) < 1e-12); }
      // patch test (Neumann data on the rational boundary) and rates
      for (int p = 2; p <= 3; p++)
      {
         real_t l2, h1;
         Solve(*m, p, true, l2, h1, 8);
         CHECK(l2 < 1e-10);
         CHECK(h1 < 1e-9);
      }
      std::unique_ptr<Mesh> c(RegularPolygon(n, 2, 4, true));
      real_t l2o = 0, h1o = 0, rl2 = 0, rh1 = 0;
      for (int l = 0; l <= 3; l++)
      {
         if (l) { c->UniformRefinement(); }
         real_t l2, h1;
         Solve(*c, 2, false, l2, h1);
         if (l) { rl2 = std::log2(l2o/l2); rh1 = std::log2(h1o/h1); }
         l2o = l2;
         h1o = h1;
      }
      CHECK(rl2 > 3 - 0.25);
      CHECK(rh1 > 2 - 0.15);
   }
}

TEST_CASE("New core rational boundary integrators", "[NURBSNew]")
{
   // The boundary linear-form integrators use the rational basis u_hat / W
   // on the new core: with the DOFs e of the constant 1 (homogeneous DOFs:
   // the weights), e.b = int_boundary x.n ds = 2 |Omega| for
   // BoundaryNormalLFIntegrator and the length of the boundary for
   // BoundaryLFIntegrator.
   Mesh m("../../data/disc-nurbs.mesh", 1, 1);
   REQUIRE(m.GetNURBSCore() != nullptr);
   std::unique_ptr<FiniteElementCollection> fec(m.NewNaturalFECollection(2));
   FiniteElementSpace fes(&m, fec.get());
   real_t mom[6];
   Moments(m, mom);
   VectorFunctionCoefficient X(2, [](const Vector &x, Vector &y) { y = x; });
   ConstantCoefficient one(1.0);
   const IntegrationRule &irb = IntRules.Get(Geometry::SEGMENT, 16);
   LinearForm b(&fes), c(&fes);
   auto *bn = new BoundaryNormalLFIntegrator(X);
   bn->SetIntRule(&irb);
   b.AddBoundaryIntegrator(bn);
   b.Assemble();
   auto *bl = new BoundaryLFIntegrator(one);
   bl->SetIntRule(&irb);
   c.AddBoundaryIntegrator(bl);
   c.Assemble();
   real_t len = 0.0;
   for (int be = 0; be < m.GetNBE(); be++)
   {
      ElementTransformation *T = m.GetBdrElementTransformation(be);
      for (int i = 0; i < irb.GetNPoints(); i++)
      {
         T->SetIntPoint(&irb.IntPoint(i));
         len += irb.IntPoint(i).weight*T->Weight();
      }
   }
   GridFunction e(&fes);
   e.ProjectCoefficient(one);
   CHECK(e.ComputeL2Error(one) < 1e-12);
   CHECK((e*b) == MFEM_Approx(2*mom[0], 0.0, 1e-8)); // quadrature of rational terms
   CHECK((e*c) == MFEM_Approx(len, 0.0, 1e-8));
}

namespace
{

// The 2D mesh @a m2 extruded into two layers over 0 <= z <= 1.
Mesh *Extruded(Mesh *m2, int zspans0 = 2, int zspans1 = 1)
{
   std::unique_ptr<Mesh> base(m2);
   Vector levels({0.0, 0.4, 1.0});
   Array<int> spans({zspans0, zspans1});
   return nurbs::ExtrudeNGonMesh(*base, levels, spans, 2, 3);
}

real_t Volume(Mesh &m)
{
   real_t v = 0.0;
   const IntegrationRule &ir = IntRules.Get(Geometry::CUBE, 10);
   for (int e = 0; e < m.GetNE(); e++)
   {
      ElementTransformation *T = m.GetElementTransformation(e);
      for (int i = 0; i < ir.GetNPoints(); i++)
      {
         T->SetIntPoint(&ir.IntPoint(i));
         v += ir.IntPoint(i).weight*T->Weight();
      }
   }
   return v;
}

} // namespace

TEST_CASE("NGon extruded cells", "[NURBSNew][NGon]")
{
   // prisms and extruded polygons with hexahedra: the triangle + 3 quads
   // mesh (area 2.26), and hexagon + quad + triangle + pentagon (n-gon /
   // n-gon and n-gon / quad interfaces)
   for (int base = 0; base <= 1; base++)
   {
      for (int q = 2; q <= 3; q++)
      {
         CAPTURE(base, q);
         std::unique_ptr<Mesh> m(Extruded(base ? Poly(q, 2) : Mixed(q, 4)));
         REQUIRE(m->Dimension() == 3);
         REQUIRE(m->HasNURBSNGons());
         CHECK(m->NURBSNGonGeometryError() < 1e-12);
         const real_t vol = Volume(*m);
         // (relative tolerance: roundoff of the quadrature sums)
         if (!base) { CHECK(vol == MFEM_Approx(2.26, 1e-11)); }
         const nurbs::NGonData &nd = *m->GetNURBSCore()->GetNGonData();
         for (int g = 0; g < nd.NumNGons(); g++)
         {
            CHECK(nd.NGon(g).kind == nurbs::NGonKind::Extruded);
         }
         for (int i = 0; i < nd.NumComposite(); i++)
         {
            CHECK(nd.Composite(i).conforming);
         }
         for (int p = q; p <= q + 1; p++)
         {
            CAPTURE(p);
            std::unique_ptr<FiniteElementCollection> fec(
               m->NewNaturalFECollection(p));
            FiniteElementSpace fes(m.get(), fec.get());
            const SparseMatrix &P = *fes.GetConformingProlongation();
            const SparseMatrix &R = *fes.GetConformingRestriction();
            Vector one(P.Width()), y(P.Height());
            one = 1.0;
            P.Mult(one, y);
            real_t e1 = 0.0;
            for (int i = 0; i < y.Size(); i++)
            {
               e1 = std::max(e1, std::abs(y(i) - 1.0));
            }
            CHECK(e1 < 1e-12);
            real_t pmin = infinity();
            for (int k = 0; k < P.NumNonZeroElems(); k++)
            {
               pmin = std::min(pmin, P.GetData()[k]);
            }
            CHECK(pmin > -1e-14);
            std::unique_ptr<SparseMatrix> RP(Mult(R, P));
            real_t erp = 0.0;
            for (int i = 0; i < RP->Height(); i++)
            {
               for (int k = 0; k < RP->RowSize(i); k++)
               {
                  const int j = RP->GetRowColumns(i)[k];
                  erp = std::max(erp, std::abs(RP->GetRowEntries(i)[k] -
                                               (i == j ? 1.0 : 0.0)));
               }
            }
            CHECK(erp < 1e-12);
            // the geometry is in the space
            const FiniteElementSpace *nfes = m->GetNodes()->FESpace();
            FiniteElementSpace vfes(m.get(), fec.get(), 3, Ordering::byVDIM);
            nurbs::TransferOperator T(*nfes->GetNURBSCore(),
                                      *vfes.GetNURBSCore(), 3,
                                      Ordering::byVDIM);
            Vector xg(vfes.GetVSize()), t(vfes.GetTrueVSize()), z(xg.Size());
            T.Mult(*m->GetNodes(), xg);
            vfes.GetConformingRestriction()->Mult(xg, t);
            vfes.GetConformingProlongation()->Mult(t, z);
            z -= xg;
            CHECK(z.Normlinf() < 1e-12*xg.Normlinf());
            // patch test
            real_t l2, h1;
            Solve(*m, p, true, l2, h1);
            CHECK(l2 < 1e-10);
            CHECK(h1 < 1e-9);
         }
         // file round trip
         std::ostringstream os;
         os.precision(17);
         m->Print(os);
         std::istringstream is(os.str());
         Mesh m2(is, 1, 1);
         REQUIRE(m2.HasNURBSNGons());
         REQUIRE(m2.GetNE() == m->GetNE());
         GridFunction d(*m->GetNodes());
         d -= *m2.GetNodes();
         CHECK(d.Normlinf() < 1e-14);
         {
            std::unique_ptr<FiniteElementCollection> fec(
               m->NewNaturalFECollection(q));
            FiniteElementSpace f1(m.get(), fec.get()), f2(&m2, fec.get());
            REQUIRE(f1.GetTrueVSize() == f2.GetTrueVSize());
            SparseMatrix D(*f1.GetConformingProlongation());
            D.Add(-1.0, *f2.GetConformingProlongation());
            CHECK(D.MaxNorm() < 1e-14);
         }
         // refinement keeps the geometry
         m->UniformRefinement();
         CHECK(m->NURBSNGonGeometryError() < 1e-12);
         CHECK(Volume(*m) == MFEM_Approx(vol, 1e-11));
      }
   }
}

TEST_CASE("NGon extruded convergence", "[NURBSNew][NGon]")
{
   for (int p = 2; p <= 3; p++)
   {
      CAPTURE(p);
      // a prism with 2 layers (rates checked on the last refinement)
      std::unique_ptr<Mesh> m(Extruded(TriangleMesh(p, 4, 4, 4)));
      real_t l2o = 0, h1o = 0, rl2 = 0, rh1 = 0;
      const int levels = 2;
      for (int l = 0; l <= levels; l++)
      {
         if (l) { m->UniformRefinement(); }
         real_t l2, h1;
         Solve(*m, p, false, l2, h1);
         if (l)
         {
            rl2 = std::log2(l2o/l2);
            rh1 = std::log2(h1o/h1);
         }
         l2o = l2;
         h1o = h1;
      }
      CHECK(rl2 > p + 1 - 0.3);
      CHECK(rh1 > p - 0.2);
   }
}

namespace
{

// Faces of the convex hull of @a X (vertex loops, counterclockwise seen from
// outside), by brute force (small point sets only).
std::vector<Array<int>> HullFaces(const std::vector<Vector> &X)
{
   const int n = static_cast<int>(X.size());
   std::vector<Array<int>> faces;
   std::set<std::vector<int>> seen;
   auto Cross = [](const Vector &u, const Vector &v)
   {
      Vector w(3);
      w(0) = u(1)*v(2) - u(2)*v(1);
      w(1) = u(2)*v(0) - u(0)*v(2);
      w(2) = u(0)*v(1) - u(1)*v(0);
      return w;
   };
   for (int a = 0; a < n; a++)
      for (int b = a + 1; b < n; b++)
         for (int c = b + 1; c < n; c++)
         {
            Vector u(3), v(3);
            subtract(X[b], X[a], u);
            subtract(X[c], X[a], v);
            Vector nr = Cross(u, v);
            if (nr.Norml2() < 1e-10) { continue; }
            nr /= nr.Norml2();
            int pos = 0, neg = 0;
            std::vector<int> on;
            for (int k = 0; k < n; k++)
            {
               Vector d(3);
               subtract(X[k], X[a], d);
               const real_t s = d*nr;
               if (s > 1e-9) { pos++; }
               else if (s < -1e-9) { neg++; }
               else { on.push_back(k); }
            }
            if ((pos && neg) || seen.count(on)) { continue; }
            if (pos) { nr.Neg(); }
            seen.insert(on);
            Vector cen(3);
            cen = 0.0;
            for (int k : on) { cen.Add(1.0/on.size(), X[k]); }
            Vector e1(3);
            subtract(X[on[0]], cen, e1);
            const Vector e2 = Cross(nr, e1);
            std::vector<std::pair<real_t, int>> ang;
            for (int k : on)
            {
               Vector d(3);
               subtract(X[k], cen, d);
               ang.push_back({std::atan2(d*e2, d*e1), k});
            }
            std::sort(ang.begin(), ang.end());
            Array<int> f;
            for (auto &x : ang) { f.Append(x.second); }
            faces.push_back(f);
         }
   return faces;
}

// One tetrahedron; edge spans from the face halves @a x (x_a: the face
// opposite corner a; n_ab = x_a + x_b).
Mesh *Tet(int q, const int x[4], std::string *report = nullptr)
{
   nurbs::NGonMeshBuilder b(3);
   b.SetDegree(q);
   b.AddVertex(0.0, 0.0, 0.0);
   b.AddVertex(1.2, 0.0, 0.0);
   b.AddVertex(0.3, 1.0, 0.0);
   b.AddVertex(0.4, 0.3, 1.1);
   for (int i = 0; i < 4; i++)
      for (int j = i + 1; j < 4; j++) { b.SetEdgeSpans(i, j, x[i] + x[j]); }
   b.AddTet(Array<int>({0, 1, 2, 3}));
   Mesh *m = b.Build();
   if (report) { *report = b.Report(); }
   return m;
}

// A hexahedron, a prism on its face x = 1, a tetrahedron on the prism's top
// triangle (listed rotated); 4 spans on every edge.
Mesh *HexPrismTet(int q)
{
   nurbs::NGonMeshBuilder b(3);
   b.SetDegree(q);
   b.SetDefaultSpans(4);
   const real_t X[11][3] =
   {
      {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1},
      {0, 1, 1}, {2, 0.5, 0}, {2, 0.5, 1}, {1.5, 0.5, 1.8}
   };
   for (auto &x : X) { b.AddVertex(x[0], x[1], x[2]); }
   b.AddHex(Array<int>({0, 1, 2, 3, 4, 5, 6, 7}));
   b.AddPrism(Array<int>({1, 8, 2, 5, 9, 6}));
   b.AddTet(Array<int>({9, 6, 5, 10}));
   return b.Build();
}

// A dodecahedron (0) or truncated tetrahedron (1), 4 spans on every edge;
// with @a attach, a pentagonal prism (a corner polyhedron) on face 0 of
// the dodecahedron (its shared face listed rotated), and a hexahedron on a
// side quadrilateral of the prism (a 4-piece composite interface).
Mesh *Polyhedron3D(int which, int q, bool attach = false)
{
   std::vector<Vector> X;
   if (which == 0)
   {
      const real_t f = (1 + std::sqrt(5.0))/2, g = 1/f;
      for (int i : {-1, 1})
         for (int j : {-1, 1})
            for (int k : {-1, 1}) { X.push_back(Vector({real_t(i), real_t(j), real_t(k)})); }
      for (int i : {-1, 1})
         for (int j : {-1, 1})
         {
            X.push_back(Vector({0.0, i*g, j*f}));
            X.push_back(Vector({i*g, j*f, 0.0}));
            X.push_back(Vector({i*f, 0.0, j*g}));
         }
   }
   else
   {
      // the permutations of (3, 1, 1) with an even number of minus signs
      std::set<std::vector<int>> pts;
      int p[3] = {1, 1, 3};
      do
      {
         for (int s = 0; s < 8; s++)
         {
            const int m = (s & 1) + ((s >> 1) & 1) + ((s >> 2) & 1);
            if (m % 2) { continue; }
            pts.insert({(s & 1) ? -p[0] : p[0], (s & 2) ? -p[1] : p[1],
                        (s & 4) ? -p[2] : p[2]});
         }
      }
      while (std::next_permutation(p, p + 3));
      for (auto &x : pts)
      {
         X.push_back(Vector({real_t(x[0]), real_t(x[1]), real_t(x[2])}));
      }
   }
   const std::vector<Array<int>> faces = HullFaces(X);
   nurbs::NGonMeshBuilder b(3);
   b.SetDegree(q);
   b.SetDefaultSpans(4);
   for (auto &x : X) { b.AddVertex(x); }
   b.AddPolyhedron(faces);
   if (attach)
   {
      const Array<int> &F = faces[0];
      const int k = F.Size();
      Vector u(3), v(3), nrm(3);
      subtract(X[F[1]], X[F[0]], u);
      subtract(X[F[2]], X[F[0]], v);
      nrm(0) = u(1)*v(2) - u(2)*v(1);
      nrm(1) = u(2)*v(0) - u(0)*v(2);
      nrm(2) = u(0)*v(1) - u(1)*v(0);
      nrm /= nrm.Norml2();
      Array<int> top(k), bot(k);
      for (int i = 0; i < k; i++)
      {
         Vector y(X[F[i]]);
         y.Add(1.0, nrm);
         top[i] = b.AddVertex(y);
         X.push_back(y);
         bot[i] = F[(2*k - i + 2) % k]; // reversed and rotated
      }
      std::vector<Array<int>> pf = {bot, top};
      for (int i = 0; i < k; i++)
      {
         pf.push_back(Array<int>({F[i], F[(i + 1) % k], top[(i + 1) % k], top[i]}));
      }
      b.AddPolyhedron(pf);
      Vector e(3), m(3);
      subtract(X[F[1]], X[F[0]], e);
      m(0) = e(1)*nrm(2) - e(2)*nrm(1);
      m(1) = e(2)*nrm(0) - e(0)*nrm(2);
      m(2) = e(0)*nrm(1) - e(1)*nrm(0);
      m /= m.Norml2();
      const int q4[4] = {F[0], F[1], top[1], top[0]};
      Array<int> h(8);
      for (int i = 0; i < 4; i++)
      {
         h[i] = q4[i];
         Vector y(X[q4[i]]);
         y.Add(1.0, m);
         h[i + 4] = b.AddVertex(y);
         X.push_back(y);
      }
      b.AddHex(h);
   }
   return b.Build();
}

// P 1 = 1, P >= 0, R P = I, the geometry in the space, the linear patch
// test, for p = q .. pmax; the v1.3 round trip; refinement keeps the volume.
void Check3D(Mesh &m, int q, int pmax)
{
   REQUIRE(m.HasNURBSNGons());
   CHECK(m.NURBSNGonGeometryError() < 1e-12);
   const nurbs::NGonData &nd = *m.GetNURBSCore()->GetNGonData();
   CHECK(!nd.HasDGComposite());
   for (int p = q; p <= pmax; p++)
   {
      CAPTURE(p);
      std::unique_ptr<FiniteElementCollection> fec(m.NewNaturalFECollection(p));
      FiniteElementSpace fes(&m, fec.get());
      const SparseMatrix &P = *fes.GetConformingProlongation();
      const SparseMatrix &R = *fes.GetConformingRestriction();
      Vector one(P.Width()), y(P.Height());
      one = 1.0;
      P.Mult(one, y);
      y -= 1.0;
      CHECK(y.Normlinf() < 1e-12);
      real_t pmin = infinity();
      for (int k = 0; k < P.NumNonZeroElems(); k++)
      {
         pmin = std::min(pmin, P.GetData()[k]);
      }
      CHECK(pmin > -1e-14);
      std::unique_ptr<SparseMatrix> RP(Mult(R, P));
      real_t erp = 0.0;
      for (int i = 0; i < RP->Height(); i++)
      {
         for (int k = 0; k < RP->RowSize(i); k++)
         {
            const int j = RP->GetRowColumns(i)[k];
            erp = std::max(erp, std::abs(RP->GetRowEntries(i)[k] -
                                         (i == j ? 1.0 : 0.0)));
         }
      }
      CHECK(erp < 1e-12);
      const FiniteElementSpace *nfes = m.GetNodes()->FESpace();
      FiniteElementSpace vfes(&m, fec.get(), 3, Ordering::byVDIM);
      nurbs::TransferOperator T(*nfes->GetNURBSCore(), *vfes.GetNURBSCore(), 3,
                                Ordering::byVDIM);
      Vector xg(vfes.GetVSize()), t(vfes.GetTrueVSize()), z(xg.Size());
      T.Mult(*m.GetNodes(), xg);
      vfes.GetConformingRestriction()->Mult(xg, t);
      vfes.GetConformingProlongation()->Mult(t, z);
      z -= xg;
      CHECK(z.Normlinf() < 1e-12*xg.Normlinf());
      real_t l2, h1;
      Solve(m, p, true, l2, h1);
      CHECK(l2 < 1e-10);
      CHECK(h1 < 1e-9);
   }
   std::ostringstream os;
   os.precision(17);
   m.Print(os);
   std::istringstream is(os.str());
   Mesh m2(is, 1, 1);
   REQUIRE(m2.HasNURBSNGons());
   REQUIRE(m2.GetNE() == m.GetNE());
   GridFunction d(*m.GetNodes());
   d -= *m2.GetNodes();
   CHECK(d.Normlinf() < 1e-14);
   {
      std::unique_ptr<FiniteElementCollection> fec(m.NewNaturalFECollection(q));
      FiniteElementSpace f1(&m, fec.get()), f2(&m2, fec.get());
      REQUIRE(f1.GetTrueVSize() == f2.GetTrueVSize());
      SparseMatrix D(*f1.GetConformingProlongation());
      D.Add(-1.0, *f2.GetConformingProlongation());
      CHECK(D.MaxNorm() < 1e-14);
   }
   const real_t vol = Volume(m);
   Mesh mr(m);
   mr.UniformRefinement();
   CHECK(mr.NURBSNGonGeometryError() < 1e-12);
   CHECK(Volume(mr) == MFEM_Approx(vol, 1e-11));
}

} // namespace

TEST_CASE("NGon tetrahedron", "[NURBSNew][NGon]")
{
   // equal halves: the smooth space of tet_study.py (151 DOFs for p = 2)
   const int eq[4] = {2, 2, 2, 2}, uneq[4] = {3, 2, 1, 2};
   for (int q = 2; q <= 3; q++)
   {
      CAPTURE(q);
      std::string rep;
      std::unique_ptr<Mesh> m(Tet(q, eq, &rep));
      if (q == 2)
      {
         std::unique_ptr<FiniteElementCollection> fec(m->NewNaturalFECollection(2));
         FiniteElementSpace fes(m.get(), fec.get());
         CHECK(fes.GetTrueVSize() == 151);
      }
      // volume |det|/6
      CHECK(Volume(*m) == MFEM_Approx(1.2*1.0*1.1/6.0, 1e-11));
      Check3D(*m, q, q + 1);
   }
   // unequal halves (the C0 trilinear split of this cell folds; the fit
   // does not)
   std::string rep;
   std::unique_ptr<Mesh> m(Tet(2, uneq, &rep));
   CHECK(rep.find("halves x = (3, 2, 1, 2)") != std::string::npos);
Check3D(*m, 2, 2);
}

TEST_CASE("NGon hexahedron, prism and tetrahedron", "[NURBSNew][NGon]")
{
   for (int q = 2; q <= 3; q++)
   {
      CAPTURE(q);
      std::unique_ptr<Mesh> m(HexPrismTet(q));
      const nurbs::NGonData &nd = *m->GetNURBSCore()->GetNGonData();
      REQUIRE(nd.NumNGons() == 2);
      CHECK(nd.NGon(0).kind == nurbs::NGonKind::Extruded);
      CHECK(nd.NGon(1).kind == nurbs::NGonKind::Corner);
      REQUIRE(nd.NumComposite() == 1); // the hexahedron / prism face
      CHECK(nd.Composite(0).side[0].size() + nd.Composite(0).side[1].size() == 3);
      CHECK(Volume(*m) == MFEM_Approx(1.0 + 0.5 + 0.5*0.8/3.0, 1e-11));
      Check3D(*m, q, 3);
   }
}

TEST_CASE("NGon simple polyhedra", "[NURBSNew][NGon]")
{
   // dodecahedron, truncated tetrahedron; dodecahedron + pentagonal prism
   // (glued on a rotated pentagon) + hexahedron (4-piece composite face)
   for (int c = 0; c < 3; c++)
   {
      CAPTURE(c);
      std::unique_ptr<Mesh> m(Polyhedron3D(c == 1 ? 1 : 0, 2, c == 2));
      const nurbs::NGonData &nd = *m->GetNURBSCore()->GetNGonData();
      CHECK(nd.NumNGons() == (c == 2 ? 2 : 1));
      if (c == 2)
      {
         REQUIRE(nd.NumComposite() == 1);
         CHECK(nd.Composite(0).conforming);
         CHECK(nd.Composite(0).side[0].size() + nd.Composite(0).side[1].size() == 5);
      }
      Check3D(*m, 2, 2);
   }
}

TEST_CASE("NGon tetrahedron convergence", "[NURBSNew][NGon]")
{
   const int eq[4] = {2, 2, 2, 2};
   std::unique_ptr<Mesh> m(Tet(2, eq));
   real_t l2o = 0, h1o = 0, rl2 = 0, rh1 = 0;
   for (int l = 0; l <= 2; l++)
   {
      if (l) { m->UniformRefinement(); }
      real_t l2, h1;
      Solve(*m, 2, false, l2, h1);
      if (l)
      {
         rl2 = std::log2(l2o/l2);
         rh1 = std::log2(h1o/h1);
      }
      l2o = l2;
      h1o = h1;
   }
   CHECK(rl2 > 3 - 0.3);
   CHECK(rh1 > 2 - 0.2);
}

namespace
{

// A pyramid over the unit square with apex (0.4, 0.45, 0.8); with @a which
// = 1 a tetrahedron on its lateral face (1, 2, 4), with 2 a second pyramid
// below the base (an octahedron, the bases glued).
Mesh *PyramidMesh(int which, int q)
{
   nurbs::NGonMeshBuilder b(3);
   b.SetDegree(q);
   b.SetDefaultSpans(2);
   const real_t X[4][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
   for (auto &x : X) { b.AddVertex(x[0], x[1], x[2]); }
   b.AddVertex(0.4, 0.45, 0.8);
   b.AddPyramid(Array<int>({0, 1, 2, 3, 4}));
   if (which == 1)
   {
      b.AddVertex(1.5, 0.5, 0.6);
      b.AddTet(Array<int>({1, 5, 2, 4}));
   }
   if (which == 2)
   {
      b.AddVertex(0.5, 0.6, -0.7);
      b.AddPyramid(Array<int>({0, 3, 2, 1, 5}));
   }
   return b.Build();
}

} // namespace

TEST_CASE("NGon pyramid", "[NURBSNew][NGon]")
{
   // a pyramid is two tets (split along the base diagonal), one user cell
   // the volume of the tet (1,0,0), (1.5,0.5,0.6), (1,1,0), (0.4,0.45,0.8)
   // is det[(0.5,0.5,0.6), (0,1,0), (-0.6,0.45,0.8)]/6 = 0.76/6
   const real_t vol[3] = {0.8/3, 0.8/3 + 0.76/6, 1.5/3};
   for (int which = 0; which < 3; which++)
   {
      CAPTURE(which);
      std::unique_ptr<Mesh> m(PyramidMesh(which, 2));
      const nurbs::NGonData &nd = *m->GetNURBSCore()->GetNGonData();
      const int npyr = (which == 2) ? 2 : 1;
      CHECK(nd.Cells().GetNE() == npyr + (which == 1));
      CHECK(nd.NumNGons() == 2*npyr + (which == 1));
      int nk = 0;
      for (int i = 0; i < nd.NumNGons(); i++)
      {
         if (nd.NGon(i).kind == nurbs::NGonKind::Pyramid)
         {
            nk++;
            CHECK(nd.NGon(i).geom == Geometry::PYRAMID);
            CHECK(nd.Cells().GetElementGeometry(nd.NGon(i).element) ==
                  Geometry::PYRAMID);
            CHECK(nd.CellPatches(nd.NGon(i).element).Size() == 8);
         }
      }
      CHECK(nk == 2*npyr);
      CHECK(nd.NumComposite() == 0);
      CHECK(Volume(*m) == MFEM_Approx(vol[which], 1e-11));
      Check3D(*m, 2, 3);
   }
}

TEST_CASE("NGon pyramid convergence", "[NURBSNew][NGon]")
{
   std::unique_ptr<Mesh> m(PyramidMesh(0, 2));
   real_t rl2 = 0, rh1 = 0;
   real_t l2o = 0, h1o = 0;
   for (int l = 0; l <= 2; l++)
   {
      if (l) { m->UniformRefinement(); }
      real_t l2, h1;
      Solve(*m, 2, false, l2, h1);
      if (l)
      {
         rl2 = std::log2(l2o/l2);
         rh1 = std::log2(h1o/h1);
      }
      l2o = l2;
      h1o = h1;
   }
   CHECK(rl2 > 3 - 0.3);
   CHECK(rh1 > 2 - 0.2);
}

namespace
{

// Two triangles over the unit square, split along the diagonal (0, 1); the
// halves put the cut of the diagonal at 2/3 from vertex 0 in the first and
// at 1/3 in the second: a DG composite interface. With @a rev, the second
// triangle is listed first. With @a nz > 0, extruded prisms (height 0.8,
// @a nz layers of spans).
Mesh *TwoCells(int q, bool rev, int nz = 0)
{
   nurbs::NGonMeshBuilder b(nz ? 3 : 2);
   b.SetDegree(q);
   const real_t X[4][2] = {{0, 0}, {1, 1}, {0, 1}, {1, 0}};
   for (int k = 0; k < (nz ? 2 : 1); k++)
   {
      for (auto &x : X)
      {
         if (nz) { b.AddVertex(x[0], x[1], 0.8*k); }
         else { b.AddVertex(x[0], x[1]); }
      }
   }
   const int t[2][3] = {{0, 1, 2}, {1, 0, 3}};
   for (int i = 0; i < 2; i++)
   {
      const int *c = t[rev ? 1 - i : i];
      if (nz) { b.AddPrism(Array<int>({c[0], c[1], c[2], c[0] + 4, c[1] + 4, c[2] + 4})); }
      else { b.AddPolygon({c[0], c[1], c[2]}); }
   }
   for (int k = 0; k < (nz ? 2 : 1); k++)
   {
      const int o = 4*k;
      b.SetEdgeSpans(o + 0, o + 1, 3);
      b.SetEdgeSpans(o + 1, o + 2, 3);
      b.SetEdgeSpans(o + 2, o + 0, 2);
      b.SetEdgeSpans(o + 0, o + 3, 3);
      b.SetEdgeSpans(o + 3, o + 1, 2);
   }
   if (nz) { for (int i = 0; i < 4; i++) { b.SetEdgeSpans(i, i + 4, nz); } }
   return b.Build();
}

// The rates of Solve() over @a levels uniform refinements, at the finest pair.
void Rates(Mesh &m, int p, int levels, real_t &rl2, real_t &rh1)
{
   real_t l2o = 0, h1o = 0;
   for (int l = 0; l <= levels; l++)
   {
      if (l) { m.UniformRefinement(); }
      real_t l2, h1;
      Solve(m, p, false, l2, h1);
      if (l)
      {
         rl2 = std::log2(l2o/l2);
         rh1 = std::log2(h1o/h1);
      }
      l2o = l2;
      h1o = h1;
   }
}

} // namespace

TEST_CASE("NGon DG composite interfaces", "[NURBSNew][NGon]")
{
   // Stopgap (ngon/IMPLEMENTATION.md): the DG coupling of a composite
   // interface in H1 is not the desired result; this checks that it works.
   for (bool rev : {false, true})
   {
      for (int nz : {0, 2})
      {
         CAPTURE(rev, nz);
         std::unique_ptr<Mesh> m(TwoCells(2, rev, nz));
         const nurbs::NGonData &nd = *m->GetNURBSCore()->GetNGonData();
         REQUIRE(nd.NumComposite() == 1);
         CHECK(!nd.Composite(0).conforming);
         CHECK(nd.HasDGComposite());
         CHECK(nd.NeedsSmoothSpace());
         CHECK(m->NURBSDGFallbackNote().find("DG") != std::string::npos);
         // the overlay of the cuts at 1/3 and 2/3: 3 cells (x 2 in z)
         CHECK(m->GetNumNURBSInterfaceFaces() == (nz ? 6 : 3));
         CHECK(m->NURBSInterfaceGap() < 1e-14);
         for (int p = 2; p <= 3; p++)
         {
            real_t l2, h1;
            Solve(*m, p, true, l2, h1);
            CHECK(l2 < 1e-11);
            CHECK(h1 < 1e-11);
         }
         if (nz == 0)
         {
            real_t rl2 = 0, rh1 = 0;
            Rates(*m, 2, 3, rl2, rh1);
            CHECK(m->GetNumNURBSInterfaceFaces() == 24);
            CHECK(rl2 > 3 - 0.1);
            CHECK(rh1 > 2 - 0.1);
         }
      }
   }
}

namespace
{

// -Delta u = 0 with u = 1 + x + 2 y (- z/2) on the boundary, SIPG on the
// interface cells and the boundary, in the NURBS L2 space of degree p.
real_t SolveL2PatchTest(Mesh &mesh, int p)
{
   const int dim = mesh.Dimension();
   NURBS_L2FECollection fec(p);
   FiniteElementSpace fes(&mesh, &fec);
   FunctionCoefficient u([](const Vector &x)
   {
      return 1 + x(0) + 2*x(1) - ((x.Size() == 3) ? 0.5*x(2) : 0.0);
   });
   ConstantCoefficient one(1.0);
   const real_t kappa = 2*(p + 1.0)*(p + 1.0);
   const IntegrationRule &irb =
      IntRules.Get(dim == 3 ? Geometry::SQUARE : Geometry::SEGMENT, 2*p + 4);
   LinearForm b(&fes);
   auto *bd = new DGDirichletLFIntegrator(u, one, -1.0, kappa);
   bd->SetIntRule(&irb);
   b.AddBdrFaceIntegrator(bd);
   b.Assemble();
   BilinearForm a(&fes);
   a.AddDomainIntegrator(new DiffusionIntegrator);
   for (int k = 0; k < 2; k++)
   {
      auto *dg = new DGDiffusionIntegrator(one, -1.0, kappa);
      dg->SetIntRule(&irb);
      if (k == 0) { a.AddInterfaceFaceIntegrator(dg); }
      else { a.AddBdrFaceIntegrator(dg); }
   }
   a.Assemble();
   a.Finalize();
   GridFunction x(&fes);
   x = 0.0;
   GSSmoother M(a.SpMat());
   CGSolver cg;
   cg.SetOperator(a.SpMat());
   cg.SetPreconditioner(M);
   cg.SetRelTol(1e-14);
   cg.SetAbsTol(0.0);
   cg.SetMaxIter(100000);
   cg.SetPrintLevel(0);
   cg.Mult(b, x);
   REQUIRE(cg.GetConverged());
   return x.ComputeL2Error(u);
}

} // namespace

TEST_CASE("NGon DG mode", "[NURBSNew][NGon]")
{
   const int eq[4] = {2, 2, 2, 2};
   for (int which = 0; which < 4; which++)
   {
      CAPTURE(which);
      std::unique_ptr<Mesh> m(which == 0 ? Mixed(2, 4) :
                              which == 1 ? TwoCells(2, false) :
                              which == 2 ? TwoCells(2, true, 2) : Tet(2, eq));
      const int ne = m->GetNE();
      int ninterior = 0;
      {
         const Mesh &topo = m->GetNURBSCore()->Topology();
         for (int f = 0; f < topo.GetNumFaces(); f++)
         {
            int e1, e2;
            topo.GetFaceElements(f, &e1, &e2);
            if (e2 >= 0) { ninterior++; }
         }
      }
      m->DetachNURBSInterfaces();
      REQUIRE(m->HasNURBSNGons());
      const nurbs::NGonData &nd = *m->GetNURBSCore()->GetNGonData();
      CHECK(nd.NumNGons() == 0);
      CHECK(!nd.NeedsSmoothSpace());
      for (int i = 0; i < nd.NumComposite(); i++)
      {
         CHECK(!nd.Composite(i).conforming);
      }
      CHECK(m->GetNE() == ne);
      CHECK(m->GetNURBSInterfaceCells()->NumFaces() == ninterior);
      CHECK(m->NURBSInterfaceGap() < 1e-13);
      // H1 blocks coupled by SIPG
      for (int p = 2; p <= 3; p++)
      {
         CAPTURE(p);
         real_t l2, h1;
         Solve(*m, p, true, l2, h1);
         CHECK(l2 < 1e-11);
         CHECK(h1 < 1e-11);
         // the space has no smooth prolongation: all local DOFs are true
         std::unique_ptr<FiniteElementCollection> fec(
            m->NewNaturalFECollection(p));
         FiniteElementSpace fes(m.get(), fec.get());
         CHECK(fes.GetTrueVSize() == fes.GetVSize());
         // the NURBS L2 space of the DG mode
         CHECK(SolveL2PatchTest(*m, p) < 1e-10);
      }
      if (which == 1)
      {
         real_t rl2 = 0, rh1 = 0;
         Rates(*m, 2, 3, rl2, rh1);
         CHECK(rl2 > 3 - 0.1);
         CHECK(rh1 > 2 - 0.1);
      }
   }
}

#ifdef MFEM_USE_MPI

namespace
{

// The parallel version of Solve() (natural boundary conditions; SIPG on
// the DG interfaces).
void ParSolve(ParMesh &pmesh, int order, real_t &l2, real_t &h1,
              HYPRE_BigInt &ntrue)
{
   const int dim = pmesh.Dimension();
   const Geometry::Type eg = (dim == 3) ? Geometry::CUBE : Geometry::SQUARE;
   const Geometry::Type bg = (dim == 3) ? Geometry::SQUARE : Geometry::SEGMENT;
   std::unique_ptr<FiniteElementCollection> fec(
      pmesh.NewNaturalFECollection(order));
   ParFiniteElementSpace fes(&pmesh, fec.get());
   ntrue = fes.GlobalTrueVSize();
   FunctionCoefficient u(U), f(F);
   VectorFunctionCoefficient g(dim, GradU);
   const int qo = 2*order + 6;
   const IntegrationRule &ir = IntRules.Get(eg, qo);
   const IntegrationRule &irb = IntRules.Get(bg, qo);
   ParLinearForm b(&fes);
   b.AddDomainIntegrator(new DomainLFIntegrator(f, &ir));
   auto *bn = new BoundaryNormalLFIntegrator(g);
   bn->SetIntRule(&irb);
   b.AddBoundaryIntegrator(bn);
   b.Assemble();
   ParBilinearForm a(&fes);
   a.AddDomainIntegrator(new DiffusionIntegrator(&ir));
   a.AddDomainIntegrator(new MassIntegrator(&ir));
   if (pmesh.GetNURBSInterfaceCells())
   {
      const real_t kappa = 2*(order + 1.0)*(order + 1.0);
      auto *dg = new DGDiffusionIntegrator(-1.0, kappa);
      dg->SetIntRule(&irb);
      a.AddInterfaceFaceIntegrator(dg);
   }
   a.Assemble();
   ParGridFunction x(&fes);
   x = 0.0;
   Array<int> ess;
   OperatorPtr A;
   Vector B, X;
   a.FormLinearSystem(ess, x, b, A, X, B);
   HypreBoomerAMG amg(*A.As<HypreParMatrix>());
   amg.SetPrintLevel(0);
   CGSolver cg(MPI_COMM_WORLD);
   cg.SetOperator(*A);
   cg.SetPreconditioner(amg);
   cg.SetRelTol(1e-14);
   cg.SetAbsTol(0.0);
   cg.SetMaxIter(5000);
   cg.SetPrintLevel(0);
   cg.Mult(B, X);
   REQUIRE(cg.GetConverged());
   a.RecoverFEMSolution(X, b, x);
   const IntegrationRule *irs[Geometry::NumGeom];
   for (int i = 0; i < Geometry::NumGeom; i++) { irs[i] = nullptr; }
   irs[eg] = &ir;
   l2 = x.ComputeL2Error(u, irs);
   h1 = x.ComputeGradError(&g, irs);
}

// HexPrismTet() with a second hexahedron on the face x = 0 (4 cells).
Mesh *HexPrismTet4(int q)
{
   nurbs::NGonMeshBuilder b(3);
   b.SetDegree(q);
   b.SetDefaultSpans(4);
   const real_t X[15][3] =
   {
      {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1},
      {0, 1, 1}, {2, 0.5, 0}, {2, 0.5, 1}, {1.5, 0.5, 1.8}, {-0.8, 0, 0},
      {-0.8, 1, 0}, {-0.8, 0, 1}, {-0.8, 1, 1}
   };
   for (auto &x : X) { b.AddVertex(x[0], x[1], x[2]); }
   b.AddHex(Array<int>({0, 1, 2, 3, 4, 5, 6, 7}));
   b.AddPrism(Array<int>({1, 8, 2, 5, 9, 6}));
   b.AddTet(Array<int>({9, 6, 5, 10}));
   b.AddHex(Array<int>({11, 0, 3, 12, 13, 4, 7, 14}));
   return b.Build();
}

// The serial and the parallel solution on @a m (refined @a pref times):
// the same true size and errors.
void CompareParallel(Mesh &m, int p, int pref)
{
   Mesh s(m);
   for (int l = 0; l < pref; l++) { s.UniformRefinement(); }
   real_t l2s, h1s;
   Solve(s, p, false, l2s, h1s);
   std::unique_ptr<FiniteElementCollection> fec(s.NewNaturalFECollection(p));
   FiniteElementSpace sfes(&s, fec.get());
   // the default partitioning keeps every n-gon cell on one rank
   ParMesh pmesh(MPI_COMM_WORLD, m);
   for (int l = 0; l < pref; l++) { pmesh.UniformRefinement(); }
   real_t l2, h1;
   HYPRE_BigInt nt;
   ParSolve(pmesh, p, l2, h1, nt);
   CHECK(nt == sfes.GetTrueVSize());
   CHECK(std::abs(l2 - l2s) < 1e-9*l2s);
   CHECK(std::abs(h1 - h1s) < 1e-9*h1s);
}

} // namespace

TEST_CASE("NGon parallel", "[NURBSNew][NGon][Parallel]")
{
   // the same space and solution as in serial, for every number of ranks
   // (np <= 4: the meshes have 4 cells; an n-gon cell is never split)
   const int np = Mpi::WorldSize();
   if (np > 4) { return; }
   for (int k = 0; k < 2; k++)
   {
      for (int pref = 0; pref <= 1; pref++)
      {
         const int p = 2 + k;
         CAPTURE(k, pref, np);
         std::unique_ptr<Mesh> m(k == 0 ? Mixed(2, 4) : Poly(2, 4));
         CompareParallel(*m, p, pref);
      }
   }
}

TEST_CASE("NGon parallel 3D and DG", "[NURBSNew][NGon][Parallel]")
{
   // as "NGon parallel": extruded cells, corner polyhedra, DG composite
   // interfaces, the DG mode, a pyramid (only meshes with at least np
   // cells)
   const int np = Mpi::WorldSize();
   for (int which = 0; which < 6; which++)
   {
      CAPTURE(which, np);
      std::unique_ptr<Mesh> m;
      switch (which)
      {
         case 0: m.reset(Extruded(Mixed(2, 4))); break;
         case 1: m.reset(HexPrismTet4(2)); break;
         case 2: m.reset(TwoCells(2, false)); break;
         case 3: m.reset(TwoCells(2, true, 2)); break;
         case 4:
            m.reset(Mixed(2, 4));
            m->DetachNURBSInterfaces();
            break;
         case 5: m.reset(PyramidMesh(1, 2)); break;
      }
      const int ncells = m->GetNURBSCore()->GetNGonData()->Cells().GetNE();
      if (np > ncells) { continue; }
      CompareParallel(*m, 2, which == 1 ? 0 : 1);
   }
}

#endif // MFEM_USE_MPI
