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

// Split linear finite elements

#include "fe_split.hpp"

namespace mfem
{

namespace
{

// Number of split vertices of the split segment, square and cube (dim = 1, 2,
// 3): the vertices, the face centers (cube only) and the center.
int NumSplitVertices(int dim)
{
   static const int num[3] = {3, 5, 15};
   return num[dim - 1];
}

// Returns the number of vertices of the reference segment, square or cube
// whose average is the split vertex i, and stores them in verts.
int SplitVertexAverage(int dim, int i, int verts[8])
{
   const int nv = 1 << dim;
   if (i < nv)
   {
      verts[0] = i;
      return 1;
   }
   if (i < NumSplitVertices(dim) - 1)
   {
      // Face center of the cube.
      using cube = Geometry::Constants<Geometry::CUBE>;
      for (int j = 0; j < 4; j++) { verts[j] = cube::FaceVert[i - nv][j]; }
      return 4;
   }
   // Center.
   for (int j = 0; j < nv; j++) { verts[j] = j; }
   return nv;
}

// Index of the vertex of the reference segment, square or cube with
// coordinates b[0], ..., b[dim-1], each 0 or 1.
int RefVertex(int dim, const int b[3])
{
   static const int square_vert[2][2] = {{0, 1}, {3, 2}}; // [y][x]
   switch (dim)
   {
      case 1: return b[0];
      case 2: return square_vert[b[1]][b[0]];
      default: return 4 * b[2] + square_vert[b[1]][b[0]];
   }
}

// Index of the face of the reference cube where coordinate k equals s (0 or 1),
// as in Geometry::Constants<Geometry::CUBE>::FaceVert.
int CubeFace(int k, int s)
{
   static const int face[3][2] = {{4, 2}, {1, 3}, {0, 5}};
   return face[k][s];
}

// Computes the barycentric coordinates lambda[i], i = 0, ..., dim, of the point
// ip in the sub-simplex of the split reference segment, square or cube that
// contains it, and their gradients grad[i]. The split vertex of lambda[i] is
// idx[i].
//
// The sub-simplex follows from the coordinates sorted by their distance from
// 1/2, largest first, with ties broken by the lower index: the first is
// constant on the face of the element (the vertex of a segment, the edge of a
// square) that the sub-simplex touches, and for a cube the second is constant
// on the edge of that face. With 1, 2, 3 the sorted coordinates and d_k =
// min(x_k, 1 - x_k), the distance of x_k from the nearest side, the barycentric
// coordinates are:
// - segment: center 2 d_1, vertex 1 - 2 d_1;
// - square: center 2 d_1, vertices 1 - x_2 - d_1 and x_2 - d_1;
// - cube: center 2 d_1, face center 2 (d_2 - d_1), vertices 1 - x_3 - d_2 and
//   x_3 - d_2.
void SplitBarycentric(int dim, const IntegrationPoint &ip, int idx[4],
                      real_t lambda[4], real_t grad[4][3])
{
   real_t x[3];
   ip.Get(x, dim);

   // Sort the coordinates by their distance from 1/2 (stable insertion sort).
   int k[3] = {0, 1, 2};
   for (int i = 1; i < dim; i++)
   {
      for (int j = i; j > 0 &&
           std::abs(x[k[j]] - 0.5) > std::abs(x[k[j-1]] - 0.5); j--)
      {
         std::swap(k[j], k[j-1]);
      }
   }

   // Nearest side s, distance d from it, and the derivative of d.
   int s[3];
   real_t d[3], dd[3];
   for (int i = 0; i < dim; i++)
   {
      s[i] = (x[i] >= 0.5) ? 1 : 0;
      d[i] = s[i] ? 1.0 - x[i] : x[i];
      dd[i] = s[i] ? -1.0 : 1.0;
   }

   for (int i = 0; i < 4; i++)
   {
      for (int j = 0; j < 3; j++) { grad[i][j] = 0.0; }
   }

   // The center.
   const int k1 = k[0];
   idx[0] = NumSplitVertices(dim) - 1;
   lambda[0] = 2.0 * d[k1];
   grad[0][k1] = 2.0 * dd[k1];

   int b[3];
   b[k1] = s[k1];
   if (dim == 1)
   {
      idx[1] = RefVertex(dim, b);
      lambda[1] = 1.0 - 2.0 * d[k1];
      grad[1][k1] = -2.0 * dd[k1];
      return;
   }

   // The face center (cube only).
   int n = 1;
   if (dim == 3)
   {
      const int k2 = k[1];
      b[k2] = s[k2];
      idx[1] = (1 << dim) + CubeFace(k1, s[k1]);
      lambda[1] = 2.0 * (d[k2] - d[k1]);
      grad[1][k2] = 2.0 * dd[k2];
      grad[1][k1] = -2.0 * dd[k1];
      n = 2;
   }

   // The two element vertices, at x_kl = 0 and 1.
   const int kp = k[dim - 2], kl = k[dim - 1];
   for (int j = 0; j < 2; j++, n++)
   {
      b[kl] = j;
      idx[n] = RefVertex(dim, b);
      lambda[n] = (j ? x[kl] : 1.0 - x[kl]) - d[kp];
      grad[n][kl] = j ? 1.0 : -1.0;
      grad[n][kp] = -dd[kp];
   }
}

// Tolerance and message for the check that a point lies in the reference
// element.
constexpr real_t point_tol = 1e-6;
constexpr const char *point_msg =
   "Integration point outside the reference element: the integration rule was "
   "probably made for another geometry. Use IntRules.GetSplitRule() with this "
   "element's geometry.";

} // anonymous namespace

SplitLinearFiniteElement::SplitLinearFiniteElement(Geometry::Type G,
                                                   bool reduced_)
   : NodalFiniteElement(Geometry::Dimension[G], G,
                        reduced_ ? Geometry::NumVerts[G] :
                        NumSplitVertices(Geometry::Dimension[G]),
                        1, FunctionSpace::Qk),
     reduced(reduced_)
{
   MFEM_VERIFY(G == Geometry::SEGMENT || G == Geometry::SQUARE ||
               G == Geometry::CUBE,
               "Split elements support only segments, squares and cubes.");

   // The nodes are the split vertices that are dofs.
   const IntegrationRule &ref_vert = *Geometries.GetVertices(G);
   int verts[8];
   for (int i = 0; i < dof; i++)
   {
      const int nv = SplitVertexAverage(dim, i, verts);
      IntegrationPoint &node = Nodes.IntPoint(i);
      node.Init(0);
      for (int j = 0; j < nv; j++)
      {
         node.x += ref_vert[verts[j]].x / nv;
         node.y += ref_vert[verts[j]].y / nv;
         node.z += ref_vert[verts[j]].z / nv;
      }
   }
}

void SplitLinearFiniteElement::CalcShape(const IntegrationPoint &ip,
                                         Vector &shape) const
{
   MFEM_ASSERT(Geometry::CheckPoint(geom_type, ip, point_tol), point_msg);

   int idx[4], verts[8];
   real_t lambda[4], grad[4][3];
   SplitBarycentric(dim, ip, idx, lambda, grad);

   shape = 0.0;
   for (int i = 0; i <= dim; i++)
   {
      if (!reduced)
      {
         shape(idx[i]) += lambda[i];
         continue;
      }
      // Distribute the shape function of an added vertex to the vertices
      // whose average it is.
      const int nv = SplitVertexAverage(dim, idx[i], verts);
      for (int j = 0; j < nv; j++) { shape(verts[j]) += lambda[i] / nv; }
   }
}

void SplitLinearFiniteElement::CalcDShape(const IntegrationPoint &ip,
                                          DenseMatrix &dshape) const
{
   MFEM_ASSERT(Geometry::CheckPoint(geom_type, ip, point_tol), point_msg);

   int idx[4], verts[8];
   real_t lambda[4], grad[4][3];
   SplitBarycentric(dim, ip, idx, lambda, grad);

   dshape = 0.0;
   for (int i = 0; i <= dim; i++)
   {
      if (!reduced)
      {
         for (int d = 0; d < dim; d++) { dshape(idx[i], d) += grad[i][d]; }
         continue;
      }
      // Distribute the shape function of an added vertex to the vertices
      // whose average it is.
      const int nv = SplitVertexAverage(dim, idx[i], verts);
      for (int j = 0; j < nv; j++)
      {
         for (int d = 0; d < dim; d++)
         {
            dshape(verts[j], d) += grad[i][d] / nv;
         }
      }
   }
}

} // namespace mfem
