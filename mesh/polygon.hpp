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

#ifndef MFEM_POLYGON
#define MFEM_POLYGON

#include "../config/config.hpp"
#include "element.hpp"

namespace mfem
{

/** @brief Polygon with n >= 3 vertices: a topology-only element.

    The element has Geometry::POLYGON and Element::POLYGON. Its vertices are
    listed in cyclic order; edge i joins local vertices i and (i+1) mod n.

    A polygon has no reference element, no quadrature and no finite elements.
    Mesh supports it in its topology (vertices, edges, faces, boundary,
    element-to-element) and in the mesh file format "MFEM mesh v1.4"; it can
    be a 2D element, a 3D face, or a 3D boundary element. Everything else
    (finite element spaces, transformations, refinement, ParMesh, VTK) stops
    with an error message. */
class Polygon : public Element
{
protected:
   Array<int> indices; ///< global vertex numbers, in cyclic order
   Array<int> edges;   ///< local vertex pairs (i, i+1 mod n), size 2 n

   void MakeEdges();

public:
   /// Empty polygon; set its vertices with SetVertices(const Array<int> &).
   Polygon() : Element(Geometry::POLYGON) {}

   /// Polygon with the @a n vertices @a ind (n >= 3).
   Polygon(int n, const int *ind, int attr = 1);

   /// Polygon with the vertices @a v (size >= 3).
   explicit Polygon(const Array<int> &v, int attr = 1)
      : Polygon(v.Size(), v.GetData(), attr) { }

   Type GetType() const override { return Element::POLYGON; }

   void GetVertices(Array<int> &v) const override { v = indices; }

   /// Set the vertices; the number of vertices may change (it must be >= 3).
   void SetVertices(const Array<int> &v) override;

   /// Set the vertices; @a ind must hold GetNVertices() entries.
   void SetVertices(const int *ind) override;

   int *GetVertices() override { return indices.GetData(); }

   int GetNVertices() const override { return indices.Size(); }

   int GetNEdges() const override { return indices.Size(); }

   const int *GetEdgeVertices(int ei) const override
   { return edges.GetData() + 2*ei; }

   MFEM_DEPRECATED int GetNFaces(int &nFaceVertices) const override
   { nFaceVertices = 0; return 0; }

   int GetNFaces() const override { return 0; }

   int GetNFaceVertices(int) const override { return 0; }

   const int *GetFaceVertices(int fi) const override { return NULL; }

   /** @brief Reverse the orientation, keeping the first vertex:
       (v0, v1, ..., v_{n-1}) becomes (v0, v_{n-1}, ..., v1). The new edge k
       is the old edge n-1-k. */
   void Reverse();

   Element *Duplicate(Mesh *m) const override
   { return new Polygon(indices, attribute); }

   /** @name Orientation of an n-gon relative to another one.

       Both polygons are given by their n vertex numbers in cyclic order. The
       orientation @a o of @a test relative to @a base is
       - o = 2 i     if test[i] = base[0] and test[(i+1) % n] = base[1]
                     (same rotational sense, rotated by i);
       - o = 2 i + 1 if test[i] = base[0] and test[(i-1) % n] = base[1]
                     (opposite sense, a reflection).
       So 0 <= o < 2 n, and there are 2 n orientations. For n = 4 this is the
       convention of Mesh::GetQuadOrientation() and
       Geometry::Constants<Geometry::SQUARE>::Orient. (For n = 3 Mesh keeps
       its own triangle convention, Mesh::GetTriOrientation(); Mesh uses the
       functions below only for faces with n >= 5 vertices and for polygonal
       boundary elements.) */
   ///@{

   /// Orientation of @a test relative to @a base, see above. Aborts if
   /// @a test is not a rotation or reflection of @a base.
   static int Orientation(int n, const int *base, const int *test);

   /** @brief Vertex permutation of orientation @a o: on return
       test[perm[j]] == base[j] for j = 0, ..., n-1, where o is the
       orientation of @a test relative to @a base. Same meaning as the rows of
       Geometry::Constants<Geometry::SQUARE>::Orient for n = 4. */
   static void OrientationPermutation(int n, int o, Array<int> &perm);

   /// Orientation of @a base relative to @a test, given the orientation
   /// @a o of @a test relative to @a base.
   static int InvertOrientation(int n, int o);

   /** @brief Given the orientation @a o_ab of polygon b relative to a and
       @a o_bc of c relative to b, return the orientation of c relative to
       a. */
   static int ComposeOrientations(int n, int o_ab, int o_bc);
   ///@}

   virtual ~Polygon() = default;
};

}

#endif
