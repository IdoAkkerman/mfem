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

#include "mesh_headers.hpp"

namespace mfem
{

Polygon::Polygon(int n, const int *ind, int attr)
   : Element(Geometry::POLYGON)
{
   attribute = attr;
   MFEM_VERIFY(n >= 3, "Polygon: a polygon needs at least 3 vertices, got "
               << n);
   indices.SetSize(n);
   for (int i = 0; i < n; i++) { indices[i] = ind[i]; }
   MakeEdges();
}

void Polygon::MakeEdges()
{
   const int n = indices.Size();
   edges.SetSize(2*n);
   for (int i = 0; i < n; i++)
   {
      edges[2*i] = i;
      edges[2*i+1] = (i+1) % n;
   }
}

void Polygon::SetVertices(const Array<int> &v)
{
   MFEM_VERIFY(v.Size() >= 3, "Polygon: a polygon needs at least 3 vertices, "
               "got " << v.Size());
   indices = v;
   if (edges.Size() != 2*indices.Size()) { MakeEdges(); }
}

void Polygon::SetVertices(const int *ind)
{
   for (int i = 0; i < indices.Size(); i++) { indices[i] = ind[i]; }
}

void Polygon::Reverse()
{
   const int n = indices.Size();
   for (int i = 1, j = n-1; i < j; i++, j--)
   {
      mfem::Swap(indices[i], indices[j]);
   }
}

int Polygon::Orientation(int n, const int *base, const int *test)
{
   int i = 0;
   while (i < n && test[i] != base[0]) { i++; }
   MFEM_VERIFY(i < n, "Polygon::Orientation: the polygons have different "
               "vertices");
   int o;
   if (test[(i+1) % n] == base[1]) { o = 2*i; }
   else if (test[(i+n-1) % n] == base[1]) { o = 2*i+1; }
   else
   {
      MFEM_ABORT("Polygon::Orientation: the polygons have different "
                 "vertices or vertex order");
      return -1;
   }
#ifdef MFEM_DEBUG
   Array<int> perm;
   OrientationPermutation(n, o, perm);
   for (int j = 0; j < n; j++)
   {
      MFEM_VERIFY(test[perm[j]] == base[j], "Polygon::Orientation: the "
                  "polygons are not rotations or reflections of each other");
   }
#endif
   return o;
}

void Polygon::OrientationPermutation(int n, int o, Array<int> &perm)
{
   MFEM_VERIFY(n >= 3 && 0 <= o && o < 2*n, "Polygon::OrientationPermutation:"
               " invalid n = " << n << " or orientation o = " << o);
   const int i = o/2;
   perm.SetSize(n);
   for (int j = 0; j < n; j++)
   {
      perm[j] = (o % 2 == 0) ? (i + j) % n : (i - j + n) % n;
   }
}

int Polygon::InvertOrientation(int n, int o)
{
   MFEM_VERIFY(n >= 3 && 0 <= o && o < 2*n, "Polygon::InvertOrientation: "
               "invalid n = " << n << " or orientation o = " << o);
   // A reflection is its own inverse; a rotation by i is undone by n - i.
   return (o % 2 == 1) ? o : 2*((n - o/2) % n);
}

int Polygon::ComposeOrientations(int n, int o_ab, int o_bc)
{
   // b[pab[j]] = a[j] and c[pbc[k]] = b[k], so c[pbc[pab[j]]] = a[j].
   Array<int> pab, pbc;
   OrientationPermutation(n, o_ab, pab);
   OrientationPermutation(n, o_bc, pbc);
   const int i = pbc[pab[0]];
   return (pbc[pab[1]] == (i+1) % n) ? 2*i : 2*i+1;
}

}
