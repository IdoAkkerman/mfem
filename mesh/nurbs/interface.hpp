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

#ifndef MFEM_NURBS_NEW_INTERFACE
#define MFEM_NURBS_NEW_INTERFACE

#include "../../config/config.hpp"
#include "../../fem/geom.hpp"
#include "mesh_ext.hpp"

#include <vector>

namespace mfem
{

class FiniteElement;

namespace nurbs
{

/** @brief One cell of the overlay of the two sides of a detached interface
    (nurbs-dg/IMPLEMENTATION.md, 3.2).

    Side 0 is the first patch of the topology face (its Elem1), side 1 the
    second. The cell lies in one element on each side; its corners, in the
    order of the reference face (point: 1, segment: 2, square: 4), are given
    in the reference coordinates of both elements. The cell's own frame is
    that of the topology face seen from side 0, so the normal of the face
    transformation built from side 0 points out of side 0. */
struct InterfaceCell
{
   int face = -1;     ///< detached topology face, or -1
   int composite = -1; ///< DG composite interface (n-gon meshes), or -1
   int elem[2];       ///< mesh element on side 0 and side 1
   real_t loc[2][12]; ///< corners: dim x corners, column-major, per side
};

/** @brief The cells of all detached interfaces of a mesh extension.

    Each face-frame axis of a detached face is one patch direction on each
    side (with a sign), found from the patch-level local face maps of the
    topology (Mesh::GetFaceElementTransformations on the patch topology), so
    the orientation of the two sides comes from vertex numbers. The
    breakpoints of both sides, normalized to [0, 1], are merged along every
    face axis; the cells are the products of the merged intervals.

    This assumes that the two sides parametrize the interface in the same way
    up to orientation and normalization, as when both come from one geometry
    by refinement or degree elevation. The geometric gap is checked by
    Mesh::NURBSInterfaceGap().

    The DG composite interfaces of an n-gon mesh (nurbs::NGonData,
    ngon/IMPLEMENTATION.md) follow the detached faces: for every pair of
    pieces of the two sides that overlap in the interface frame, the
    breakpoints of both pieces, mapped affinely to the frame, are merged on
    the overlap. Side 0 of these cells is side 0 of the composite interface;
    the corner order is chosen so that the normal points out of side 0.

    @warning In an H1 space, the DG coupling of a composite interface is a
    stopgap: it is not the desired result and needs further research
    (conforming coupling without propagation). */
class InterfaceCells
{
public:
   explicit InterfaceCells(const MeshExtension &mext);

   /// Number of cells.
   int Size() const { return static_cast<int>(cells.size()); }
   const InterfaceCell &Cell(int i) const { return cells[i]; }
   /// Geometry of the cells: POINT (1D), SEGMENT (2D) or SQUARE (3D).
   Geometry::Type FaceGeometry() const { return fgeom; }
   /// Number of corners of a cell.
   int NumCorners() const { return ncorners; }
   /// The corners of cell @a i in the element of @a side (dim x corners).
   void GetCorners(int i, int side, DenseMatrix &pm) const;
   /// The cells of detached face @a f are cells FaceOffset(f) ...
   /// FaceOffset(f + 1) - 1 in the order of GetDetachedFaces().
   int NumFaces() const { return faces.Size(); }
   int Face(int k) const { return faces[k]; }
   int FaceOffset(int k) const { return offsets[k]; }
   /// The cells of the DG composite interfaces are cells
   /// CompositeOffset() ... Size() - 1.
   int CompositeOffset() const { return offsets[faces.Size()]; }

private:
   /// The cells of the overlap [flo, fhi] of two sides given by their
   /// frames (FaceFrame or PieceFrame, interface.cpp); @a flip reverses the
   /// corner order.
   template <typename Frame>
   void AddCells(const MeshExtension &mext, const int patch[2],
                 const Frame fr[2], const real_t flo[2], const real_t fhi[2],
                 bool flip, int f, int composite);

   int dim;
   Geometry::Type fgeom;
   int ncorners;
   std::vector<InterfaceCell> cells;
   Array<int> faces, offsets;
};

/** @brief The Lagrange element (Gauss-Lobatto nodes) of degree @a order on
    @a geom (POINT, SEGMENT or SQUARE), shared and owned by a static cache.
    Used to represent the trace of a NURBS element on a face exactly: in
    homogeneous coordinates (W x, W) the trace is a polynomial of degree
    @a order per direction on every knot span. */
const FiniteElement &TraceElement(Geometry::Type geom, int order);

} // namespace nurbs

} // namespace mfem

#endif
