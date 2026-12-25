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

#ifndef MFEM_POLYHEDRON
#define MFEM_POLYHEDRON

#include "../config/config.hpp"
#include "element.hpp"

namespace mfem
{

/** @brief Polyhedron given by its polygonal faces: a topology-only element.

    The element has Geometry::POLYHEDRON and Element::POLYHEDRON. It is
    defined by its faces, each a list of global vertex numbers in cyclic
    order, oriented so that the face normal (right-hand rule) points out of
    the cell. The faces must form a closed, consistently oriented surface:
    every edge belongs to exactly two faces, which traverse it in opposite
    directions. Faces have 3 to 32 vertices.

    Local numbering:
    - vertices: in the order of first appearance in the face lists;
    - faces: in the given order; GetFaceVertices() returns local vertices;
    - edges: in the order of first appearance in the face lists, edge
      (a, b) oriented as it is first traversed.

    Like Polygon, this element has no reference element or finite elements;
    see Polygon for what Mesh supports. */
class Polyhedron : public Element
{
protected:
   Array<int> indices;      ///< global vertex numbers
   Array<int> face_offsets; ///< face f has local vertices
   Array<int> face_lverts;  ///< face_lverts[face_offsets[f] ...]
   Array<int> edges;        ///< local vertex pairs, size 2 x (num edges)

   void MakeEdges();

public:
   /// Empty polyhedron; set its faces with SetFaces().
   Polyhedron() : Element(Geometry::POLYHEDRON) {}

   /** @brief Polyhedron with @a nf faces; face f has @a face_sizes[f]
       vertices, listed (as global vertex numbers) one face after the other
       in @a face_vertices. */
   Polyhedron(int nf, const int *face_sizes, const int *face_vertices,
              int attr = 1);

   /// Same as above with Arrays (the number of faces is face_sizes.Size()).
   Polyhedron(const Array<int> &face_sizes, const Array<int> &face_vertices,
              int attr = 1)
      : Polyhedron(face_sizes.Size(), face_sizes.GetData(),
                   face_vertices.GetData(), attr) { }

   /// (Re)define the polyhedron by its faces, see the constructor.
   void SetFaces(int nf, const int *face_sizes, const int *face_vertices);

   /// Get the faces as global vertex numbers, in the constructor's format.
   void GetFaces(Array<int> &face_sizes, Array<int> &face_vertices) const;

   Type GetType() const override { return Element::POLYHEDRON; }

   void GetVertices(Array<int> &v) const override { v = indices; }

   /** @brief Renumber the vertices: local vertex i gets global number v[i].
       The size of @a v must be GetNVertices(); the faces keep their local
       structure. */
   void SetVertices(const Array<int> &v) override;

   /// Same as SetVertices(const Array<int> &).
   void SetVertices(const int *ind) override;

   int *GetVertices() override { return indices.GetData(); }

   int GetNVertices() const override { return indices.Size(); }

   int GetNEdges() const override { return edges.Size()/2; }

   const int *GetEdgeVertices(int ei) const override
   { return edges.GetData() + 2*ei; }

   MFEM_DEPRECATED int GetNFaces(int &nFaceVertices) const override;

   int GetNFaces() const override { return face_offsets.Size()-1; }

   int GetNFaceVertices(int fi) const override
   { return face_offsets[fi+1] - face_offsets[fi]; }

   const int *GetFaceVertices(int fi) const override
   { return face_lverts.GetData() + face_offsets[fi]; }

   /// Largest number of vertices of a face.
   int GetMaxNFaceVertices() const;

   /** @brief Reverse the orientation of every face (keeping its first
       vertex); turns an inward-oriented polyhedron into an outward one. */
   void Reverse();

   Element *Duplicate(Mesh *m) const override;

   virtual ~Polyhedron() = default;
};

}

#endif
