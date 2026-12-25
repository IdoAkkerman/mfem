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

#ifndef MFEM_NURBS_NEW_NGON_BUILDER
#define MFEM_NURBS_NEW_NGON_BUILDER

#include "../../config/config.hpp"
#include "../../linalg/vector.hpp"
#include "../../linalg/densemat.hpp"
#include "knots.hpp"
#include "../../fem/geom.hpp"

#include <map>
#include <string>
#include <vector>

namespace mfem
{

class Mesh;

namespace nurbs
{

/** @brief Generator of NURBS meshes with n-gon cells on the new core
    (ngon/IMPLEMENTATION.md, section 5).

    Give the corner points, the cells and the number of knot spans of every
    edge; Build() solves for the halves of every n-gon cell (n_i = s_(i-1) +
    s_(i+1)), builds the knot vectors, decides for every interface between
    an n-gon cell and its neighbour whether it is conforming or falls back
    to DG (printing a one-line note), and computes control points that lie
    in the smooth space: the boundary of every cell exactly (straight edges,
    or the given NURBS edge curves), the interior of every n-gon cell by a
    least-squares fit, in the smooth space, of its C0 bilinear (trilinear)
    split. The Jacobian is checked.

    2D cells: quadrilaterals (ordinary patches), triangles and polygons.
    3D cells (straight edges, planar n-gon faces): hexahedra (ordinary
    patches), tetrahedra and simple polyhedra (three edges at every corner;
    one hex block per corner, one half per face, an edge (v, w) is
    X_F(v) | rev(X_F(w)) with F(v) the face at v not containing it), and
    prisms (the triangle's 2D blocks x the height, as ExtrudeNGonMesh).
    Faces shared by two n-gon cells are glued if their cut data agree
    (also rotated/reflected); quadrilateral faces against hexahedra are
    composite interfaces (conforming if the hexahedron's knots are the
    concatenated halves, else DG); other non-matching n-gon faces are
    refused. Control points: faces first (harmonic in the smooth space,
    edges fixed; quadrilateral faces bilinear), then the interiors
    (harmonic, faces fixed); see ngon/TET_STUDY.md. */
class NGonMeshBuilder
{
public:
   /// A builder for a mesh of dimension @a dim in space dimension @a sdim.
   NGonMeshBuilder(int dim, int sdim = -1);

   /// Degree of the geometry (default 2).
   void SetDegree(int q) { degree = q; }
   /** @brief Parametric size of the C0 cap of every half, relative to the
       half (default 0.25): the last breakpoints of a half with more spans
       than the degree are graded into this part, so the cap (the last q
       spans, design 2.3) is small. 0: uniform knots. */
   void SetCapSize(real_t c) { cap = c; }
   /** How the interior control points of the n-gon cells are chosen (the
       cell boundaries are fixed): minimise the parametric Dirichlet energy
       of the map in the smooth space (Harmonic, default: smooth and, in the
       tests, always with a positive Jacobian), or its parametric L2 distance
       to the C0 bilinear split of the blocks (LeastSquares). */
   enum class Fit { Harmonic, LeastSquares };
   void SetFit(Fit f) { fit = f; }
   /// Number of knot spans of the edges without SetEdgeSpans() (default 2).
   void SetDefaultSpans(int n) { default_spans = n; }

   int AddVertex(const Vector &x);
   int AddVertex(real_t x, real_t y, real_t z = 0.0);

   /** @brief A 2D cell with the vertices @a v in counterclockwise order:
       4 vertices give an ordinary quadrilateral patch, 3 a triangle, more
       a polygon. Returns the cell number. */
   int AddPolygon(const Array<int> &v, int attr = 1);
   int AddPolygon(std::initializer_list<int> v, int attr = 1);

   /// Boundary attribute of the boundary edge (v0, v1) (default 1).
   void SetBoundaryAttribute(int v0, int v1, int attr);

   /// 3D: a hexahedron (MFEM vertex order), an ordinary patch.
   int AddHex(const Array<int> &v, int attr = 1);
   /// 3D: a tetrahedron (MFEM vertex order, positive orientation).
   int AddTet(const Array<int> &v, int attr = 1);
   /// 3D: a prism (MFEM wedge order: bottom triangle, then top).
   int AddPrism(const Array<int> &v, int attr = 1);
   /** @brief 3D: a simple polyhedron (three edges at every corner) given by
       its faces, each a vertex loop counterclockwise seen from outside. */
   int AddPolyhedron(const std::vector<Array<int>> &faces, int attr = 1);
   /** @brief 3D: a pyramid (MFEM order: the base quadrilateral, then the
       apex). It is built as two tetrahedra, split along the base diagonal
       (v0, v2) (ngon/PYRAMID_STUDY.md): 8 hex blocks, two n-gon cells of
       kind NGonKind::Pyramid for one user cell. Its base can be on the
       boundary, or the base of another pyramid split along the same
       diagonal. A base shared with any other face (e.g. a hexahedron) is
       refused: coupling the split base to an unsplit quadrilateral (DG)
       needs a non-affine overlay of the two parametrizations, which is not
       implemented (open question). Returns the user cell number. */
   int AddPyramid(const Array<int> &v, int attr = 1);
   /// 3D: boundary attribute of the boundary face with these vertices.
   void SetBoundaryAttribute(const Array<int> &face, int attr);

   /// Number of knot spans of the edge (v0, v1).
   void SetEdgeSpans(int v0, int v1, int n);

   /** @brief A NURBS curve for the edge (v0, v1), running from v0 to v1:
       degree @a p, clamped knot vector @a knots (its interior breakpoints
       are used as the edge's breakpoints; the span count must agree with
       SetEdgeSpans/the n-gon halves), homogeneous control points @a cp
       (sdim + 1 rows: w x_1, ..., w x_sdim, w; one column per control
       point). The curve's degree must not exceed the builder's degree. */
   void SetEdgeCurve(int v0, int v1, const Knots &knots,
                     const DenseMatrix &cp);

   /** @brief Build the mesh (new core). Caller owns it. Prints the DG
       fallback note if there is one (also returned by Report()). */
   Mesh *Build();

   /// What the builder chose (halves per cell, singular systems, DG notes).
   const std::string &Report() const { return report; }

private:
   int dim, sdim;
   int degree = 2;
   real_t cap = 0.25;
   int default_spans = 2;
   Fit fit = Fit::Harmonic;
   std::vector<Vector> verts;
   std::vector<Array<int>> cells;
   std::vector<int> cell_attr;
   std::map<std::pair<int, int>, int> bdr_attr;
   std::map<std::pair<int, int>, int> edge_spans;
   struct Curve { Knots knots; DenseMatrix cp; };
   std::map<std::pair<int, int>, Curve> curves; // key (v0 < v1) ordered
   std::map<std::pair<int, int>, bool> curve_rev;
   std::string report;

   int Spans(int a, int b) const;
   Mesh *Build2D();

   struct Cell3
   {
      Geometry::Type geom;
      Array<int> v;                       ///< vertices
      std::vector<std::vector<int>> faces; ///< outward vertex loops
      int attr;
      int pyramid = -1; ///< the pyramid of this tetrahedron, or -1
   };
   std::vector<Cell3> cells3;
   struct Pyramid { Array<int> v; int tet[2]; int attr; };
   std::vector<Pyramid> pyramids;
   int NumUserCells3() const
   { return static_cast<int>(cells3.size() - pyramids.size()); }
   std::map<std::vector<int>, int> bdr_attr3; // key: sorted face vertices
   Mesh *Build3D();
};

/** @brief Extrude a 2D new-core NURBS mesh with n-gon cells (e.g. from
    NGonMeshBuilder, space dimension 2) in z (milestone 4,
    ngon/IMPLEMENTATION.md section 6): every user cell of layer l becomes a
    hexahedron (quadrilaterals), a prism (triangles) or an extruded polygon,
    between z = @a levels(l) and @a levels(l+1) with @a spans[l] uniform knot
    spans in z. The n-gon cells become NGonKind::Extruded cells (blocks =
    the 2D blocks x the layer, the z direction is full); the composite
    interfaces of the 2D mesh become the composite interfaces of the side
    faces (same conforming/DG decision; the z knots always match); cells of
    neighbouring layers are glued. The geometry is the 2D geometry times the
    linear map in z (degree of the 2D geometry), so it lies in the smooth
    space. The side faces keep the 2D boundary attributes; the bottom and
    top get @a bottom_attr and @a top_attr. Caller owns the result. */
Mesh *ExtrudeNGonMesh(const Mesh &mesh2d, const Vector &levels,
                      const Array<int> &spans, int bottom_attr = 1,
                      int top_attr = 1);

} // namespace nurbs

} // namespace mfem

#endif
