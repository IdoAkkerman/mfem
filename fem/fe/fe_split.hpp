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

#ifndef MFEM_FE_SPLIT
#define MFEM_FE_SPLIT

#include "fe_base.hpp"

namespace mfem
{

/** @brief Base class of the split linear elements on segments,
    squares and cubes. */
/** The reference element is split symmetrically into simplices, and the shape
    functions are the standard linear functions on each sub-simplex:
    - segment: 2 segments, split at the midpoint;
    - square: 4 triangles around the center;
    - cube: 24 tetrahedra; each face is split into 4 triangles around its
      center, and each triangle is joined to the center of the cube.

    The split depends only on the reference element, not on the numbering of
    its vertices, so neighboring elements split their shared faces identically
    and the spaces are conforming.

    The "split vertices" are the vertices of the sub-simplices: the element
    vertices, then the face centers (cube only, in the order of the faces of
    the reference cube), then the center. In the split elements
    (H1Split_SegmentElement, H1Split_QuadrilateralElement and
    H1Split_HexahedronElement) every split vertex is a dof. In the reduced
    elements (H1SplitReduced_SegmentElement,
    H1SplitReduced_QuadrilateralElement and H1SplitReduced_HexahedronElement)
    only the element vertices are dofs, and the value at a face center or at
    the center is the average of the values at the vertices of the face or of
    the element.

    The shape functions are piecewise linear, so their gradients jump across
    the boundaries between the sub-simplices. On such a boundary, CalcDShape()
    returns the gradient on one of the sub-simplices, always chosen the same
    way.

    Use IntegrationRules::GetSplitRule() to integrate products of these shape
    functions: it is exact for functions that are polynomial on each
    sub-simplex. The standard rules from IntegrationRules::Get() are accurate
    but not exact, because of the kinks along the sub-simplex boundaries. Note
    that BilinearFormIntegrator::SetIntRule() applies one rule to every
    element, and the rule is made for one geometry, so the mesh must have a
    single element geometry. Using a rule for another geometry (e.g. a square
    rule on a cube) cannot be detected, because all reference elements lie in
    the unit cube; debug builds only report points outside the reference
    element.

    Space() is FunctionSpace::Qk and the order is 1, so integrators that choose
    their own rule use the orders of the bilinear and trilinear elements. */
class SplitLinearFiniteElement : public NodalFiniteElement
{
protected:
   /// True if only the element vertices are dofs.
   const bool reduced;

   /** @brief Construct the split element for the geometry @a G (segment,
       square or cube); with @a reduced_ true, only the element vertices are
       dofs. */
   SplitLinearFiniteElement(Geometry::Type G, bool reduced_);

public:
   void CalcShape(const IntegrationPoint &ip, Vector &shape) const override;

   void CalcDShape(const IntegrationPoint &ip,
                   DenseMatrix &dshape) const override;
};

/** @brief Split linear element on a segment, with 3 dofs: the vertices and
    the midpoint. See SplitLinearFiniteElement. */
/** Only used in 1D meshes; the edges of quads and hexes use
    H1SplitReduced_SegmentElement. */
class H1Split_SegmentElement : public SplitLinearFiniteElement
{
public:
   /// Construct the H1Split_SegmentElement.
   H1Split_SegmentElement()
      : SplitLinearFiniteElement(Geometry::SEGMENT, false) { }
};

/** @brief Split linear element on a square, with 5 dofs: the vertices and the
    center. See SplitLinearFiniteElement. */
class H1Split_QuadrilateralElement : public SplitLinearFiniteElement
{
public:
   /// Construct the H1Split_QuadrilateralElement.
   H1Split_QuadrilateralElement()
      : SplitLinearFiniteElement(Geometry::SQUARE, false) { }
};

/** @brief Split linear element on a cube, with 15 dofs: the vertices, the
    face centers and the center. See SplitLinearFiniteElement. */
class H1Split_HexahedronElement : public SplitLinearFiniteElement
{
public:
   /// Construct the H1Split_HexahedronElement.
   H1Split_HexahedronElement()
      : SplitLinearFiniteElement(Geometry::CUBE, false) { }
};

/** @brief Reduced split linear element on a segment, with 2 dofs at the
    vertices. See SplitLinearFiniteElement. */
/** The value at the midpoint is the average of the vertex values, so this
    element is the standard linear segment element. It is a separate class so
    that the split spaces use split elements for all geometries. */
class H1SplitReduced_SegmentElement : public SplitLinearFiniteElement
{
public:
   /// Construct the H1SplitReduced_SegmentElement.
   H1SplitReduced_SegmentElement()
      : SplitLinearFiniteElement(Geometry::SEGMENT, true) { }
};

/** @brief Reduced split linear element on a square, with 4 dofs at the
    vertices. See SplitLinearFiniteElement. */
/** The value at the center is the average of the 4 vertex values. */
class H1SplitReduced_QuadrilateralElement : public SplitLinearFiniteElement
{
public:
   /// Construct the H1SplitReduced_QuadrilateralElement.
   H1SplitReduced_QuadrilateralElement()
      : SplitLinearFiniteElement(Geometry::SQUARE, true) { }
};

/** @brief Reduced split linear element on a cube, with 8 dofs at the
    vertices. See SplitLinearFiniteElement. */
/** The value at a face center is the average of the 4 vertex values of the
    face, and the value at the center is the average of the 8 vertex
    values. */
class H1SplitReduced_HexahedronElement : public SplitLinearFiniteElement
{
public:
   /// Construct the H1SplitReduced_HexahedronElement.
   H1SplitReduced_HexahedronElement()
      : SplitLinearFiniteElement(Geometry::CUBE, true) { }
};

} // namespace mfem

#endif
