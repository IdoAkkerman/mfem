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

#include "orientation.hpp"
#include "../../general/error.hpp"
#include "../../fem/geom.hpp"

namespace mfem
{

namespace nurbs
{

int QuadOrientation(const int *base, const int *test)
{
   int i = 0;
   while (i < 4 && test[i] != base[0]) { i++; }
   MFEM_VERIFY(i < 4, "QuadOrientation: the quads have different vertices");
   const int o = (test[(i + 1) % 4] == base[1]) ? 2*i : 2*i + 1;
   // check the remaining vertices
   for (int k = 0; k < 4; k++)
   {
      const int b = (o % 2 == 0) ? (k - i + 4) % 4 : (i - k + 4) % 4;
      MFEM_VERIFY(test[k] == base[b], "QuadOrientation: the quads have "
                  "different vertices or are not related by a symmetry");
   }
   return o;
}

// Base vertex index of test vertex k for orientation o.
static int BaseIndex(int o, int k)
{
   const int i = o/2;
   return (o % 2 == 0) ? (k - i + 4) % 4 : (i - k + 4) % 4;
}

bool QuadOrientationSwapsAxes(int o)
{
   // The test's first axis runs from test vertex 0 to 1. In the base frame
   // the corners are 0 = (0,0), 1 = (1,0), 2 = (1,1), 3 = (0,1).
   static const int cx[4] = {0, 1, 1, 0}, cy[4] = {0, 0, 1, 1};
   const int b0 = BaseIndex(o, 0), b1 = BaseIndex(o, 1);
   return cx[b0] == cx[b1]; // the first test axis is the base's y axis
}

void QuadDofPermutation(int n1, int n2, int o, Array<int> &perm)
{
   SignedQuadDofPermutation(n1, n2, o, 1, perm);
}

void SignedQuadDofPermutation(int n1, int n2, int o, int sign,
                              Array<int> &perm)
{
   MFEM_VERIFY(0 <= o && o < 8, "invalid quad orientation " << o);
   MFEM_VERIFY(sign == 1 || sign == -1, "invalid sign");
   // Base corners of the unit square: the axes of the test frame follow from
   // these, also when a grid side has a single point (n1 or n2 = 1).
   const int ux[4] = {0, 1, 1, 0}, uy[4] = {0, 0, 1, 1};
   const int t0 = BaseIndex(o, 0), t1 = BaseIndex(o, 1), t3 = BaseIndex(o, 3);
   // Unit axes of the test frame in base coordinates.
   const int a1x = ux[t1] - ux[t0], a1y = uy[t1] - uy[t0];
   const int a2x = ux[t3] - ux[t0], a2y = uy[t3] - uy[t0];
   // Origin of the test frame in base grid units.
   const int ox = ux[t0]*(n1 - 1), oy = uy[t0]*(n2 - 1);
   const int m1 = (a1x != 0) ? n1 : n2;
   perm.SetSize(n1*n2);
   for (int j = 0; j < n2; j++)
   {
      for (int i = 0; i < n1; i++)
      {
         const int dx = i - ox, dy = j - oy;
         const int ti = dx*a1x + dy*a1y;
         const int tj = dx*a2x + dy*a2y;
         const int k = ti + m1*tj;
         perm[i + n1*j] = (sign > 0) ? k : -1 - k;
      }
   }
}

void EdgeDofPermutation(int n, bool reversed, Array<int> &perm)
{
   perm.SetSize(n);
   for (int i = 0; i < n; i++) { perm[i] = reversed ? n - 1 - i : i; }
}

// Reference vertex coordinates (0 or 1) of vertex v of geometry geom.
static int RefCoord(Geometry::Type geom, int v, int d)
{
   const IntegrationPoint &ip = Geometries.GetVertices(geom)->IntPoint(v);
   const real_t x = (d == 0) ? ip.x : ((d == 1) ? ip.y : ip.z);
   return (x > 0.5) ? 1 : 0;
}

void HexFaceFrame(int f, int &normal, int &side, int tdir[2], int corners[4])
{
   using C = Geometry::Constants<Geometry::CUBE>;
   const int *fv = C::FaceVert[f];
   normal = -1;
   for (int d = 0; d < 3; d++)
   {
      const int c = RefCoord(Geometry::CUBE, fv[0], d);
      bool constant = true;
      for (int k = 1; k < 4; k++)
      {
         constant = constant && (RefCoord(Geometry::CUBE, fv[k], d) == c);
      }
      if (constant) { normal = d; side = c; }
   }
   MFEM_VERIFY(normal >= 0, "internal error");
   for (int d = 0, k = 0; d < 3; d++) { if (d != normal) { tdir[k++] = d; } }
   static const int lo_hi[4][2] = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
   for (int c = 0; c < 4; c++)
   {
      corners[c] = -1;
      for (int k = 0; k < 4; k++)
      {
         if (RefCoord(Geometry::CUBE, fv[k], tdir[0]) == lo_hi[c][0] &&
             RefCoord(Geometry::CUBE, fv[k], tdir[1]) == lo_hi[c][1])
         {
            corners[c] = fv[k];
         }
      }
      MFEM_VERIFY(corners[c] >= 0, "internal error");
   }
}

void SquareEdgeFrame(int e, int &normal, int &side, int &tdir, int corners[2])
{
   using C = Geometry::Constants<Geometry::SQUARE>;
   const int *ev = C::Edges[e];
   normal = -1;
   for (int d = 0; d < 2; d++)
   {
      if (RefCoord(Geometry::SQUARE, ev[0], d) ==
          RefCoord(Geometry::SQUARE, ev[1], d))
      {
         normal = d;
         side = RefCoord(Geometry::SQUARE, ev[0], d);
      }
   }
   MFEM_VERIFY(normal >= 0, "internal error");
   tdir = 1 - normal;
   const bool inc = RefCoord(Geometry::SQUARE, ev[0], tdir) == 0;
   corners[0] = inc ? ev[0] : ev[1];
   corners[1] = inc ? ev[1] : ev[0];
}

void HexEdgeFrame(int e, int &dir, int odir[2], int side[2], int corners[2])
{
   using C = Geometry::Constants<Geometry::CUBE>;
   const int *ev = C::Edges[e];
   dir = -1;
   for (int d = 0; d < 3; d++)
   {
      if (RefCoord(Geometry::CUBE, ev[0], d) != RefCoord(Geometry::CUBE, ev[1], d))
      {
         dir = d;
      }
   }
   MFEM_VERIFY(dir >= 0, "internal error");
   for (int d = 0, k = 0; d < 3; d++)
   {
      if (d != dir)
      {
         odir[k] = d;
         side[k] = RefCoord(Geometry::CUBE, ev[0], d);
         k++;
      }
   }
   const bool inc = RefCoord(Geometry::CUBE, ev[0], dir) == 0;
   corners[0] = inc ? ev[0] : ev[1];
   corners[1] = inc ? ev[1] : ev[0];
}

} // namespace nurbs

} // namespace mfem
