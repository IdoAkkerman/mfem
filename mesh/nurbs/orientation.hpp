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

#ifndef MFEM_NURBS_NEW_ORIENTATION
#define MFEM_NURBS_NEW_ORIENTATION

#include "../../config/config.hpp"
#include "../../general/array.hpp"

namespace mfem
{

namespace nurbs
{

/** @name Orientation of patch entities.

    Every direction is derived from vertex numbers (DESIGN.md, "Knot vectors
    and orientation"):
    - The parametric directions of a patch come from its local vertex order:
      u from local vertex 0 to 1, v from 0 to 3, w from 0 to 4.
    - A patch entity (edge or face) is seen by the patch as a slice of its
      tensor grid, in the patch's own increasing directions. Its "slice
      corners" are the local vertices of the slice in that order.
    - An entity of the patch topology has its own vertex order. The relation
      between the two is a comparison of vertex numbers, computed and never
      stored.

    Signed DOF indices follow MFEM: a negative entry -1-i means index i with
    a sign flip. */
///@{

/** @brief Orientation of the quad @a test relative to @a base, both given by
    their four vertex numbers. Same convention as Mesh::GetQuadOrientation():
    o = 2 i if test[i] = base[0] and test runs in the same rotational sense,
    o = 2 i + 1 if it runs in the opposite sense. */
int QuadOrientation(const int *base, const int *test);

/// True if the first axis of the test frame is the second axis of the base.
bool QuadOrientationSwapsAxes(int o);

/** @brief DOF permutation of a quad face with orientation @a o.

    The base grid has @a n1 x @a n2 points, @a n1 along the base's first axis
    (base vertex 0 to 1) and @a n2 along its second axis (vertex 0 to 3),
    numbered i + n1 j. The test grid has the same points, numbered along the
    test's own axes (test vertex 0 to 1 first); its sizes are (n1, n2), or
    (n2, n1) if QuadOrientationSwapsAxes(o).

    On return, perm[i + n1 j] is the test index of base point (i, j). */
void QuadDofPermutation(int n1, int n2, int o, Array<int> &perm);

/** @brief Like QuadDofPermutation(), with every entry signed by @a sign
    (+1 or -1): a negative sign stores -1-k instead of k. Used for H(div)
    normal components across faces whose normals are opposite. */
void SignedQuadDofPermutation(int n1, int n2, int o, int sign,
                              Array<int> &perm);

/** @brief DOF permutation of an edge with @a n DOFs: identity, or reversal
    if @a reversed. perm[i] is the test index of base point i. */
void EdgeDofPermutation(int n, bool reversed, Array<int> &perm);

/** @brief Patch frame of local face @a f of the reference hex.

    On return: @a normal is the direction (0, 1, 2 for u, v, w) normal to the
    face, @a side is 0 at the low end and 1 at the high end, @a tdir holds the
    two tangential directions in increasing order, and @a corners the four
    local vertices of the face in slice order: (lo, lo), (hi, lo), (hi, hi),
    (lo, hi) in (tdir[0], tdir[1]). Derived from the reference vertex
    coordinates. */
void HexFaceFrame(int f, int &normal, int &side, int tdir[2], int corners[4]);

/** @brief Patch frame of local edge @a e of the reference square: @a normal
    and @a side as in HexFaceFrame(), @a tdir the tangential direction, and
    @a corners the two local vertices in increasing @a tdir. */
void SquareEdgeFrame(int e, int &normal, int &side, int &tdir, int corners[2]);

/** @brief Patch frame of local edge @a e of the reference hex: the direction
    @a dir along the edge, the low/high @a side in each of the other two
    directions (@a odir[0] < @a odir[1]), and the two local vertices
    @a corners in increasing @a dir. */
void HexEdgeFrame(int e, int &dir, int odir[2], int side[2], int corners[2]);

///@}

} // namespace nurbs

} // namespace mfem

#endif
