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

#ifndef MFEM_NURBS_NEW_TRANSFER1D
#define MFEM_NURBS_NEW_TRANSFER1D

#include "knots.hpp"
#include "../../linalg/sparsemat.hpp"

namespace mfem
{

namespace nurbs
{

/** @name One-dimensional transfer operators (DESIGN.md, "Transfer operators").

    Knot insertion, degree elevation, coarsening and space construction are
    linear maps between nested spline spaces. They are computed by one routine,
    interpolation at the target space's Greville points:

       T_{A->B} = B_B(x_B)^{-1} B_A(x_B),

    with B_A(x_B) the basis of space A evaluated at the points of space B.
    Only two building blocks are used: basis evaluation at points and a
    banded solve. Nothing is modified in place. A patch applies the 1D
    operators with ApplyKronecker(). */
///@{

/** @brief Collocation matrix B(i, j) = N_j(x_i) of the knot vector @a k at
    the points @a x (banded, stored sparse). With @a side, point i with
    side -1 (+1) evaluates the limit from the left (right), for points on a
    discontinuity. */
void CollocationMatrix(const Knots &k, const Vector &x, SparseMatrix &B,
                       const Array<int> *side = nullptr);

/** @brief Gram (mass) matrix M(i, j) = int N_i N_j du over the domain of
    @a k, with Gauss quadrature of p + 1 points per span (exact). */
void MassMatrix1D(const Knots &k, SparseMatrix &M);

/** @brief The transfer T_{A->B} from space @a from to space @a to, by
    interpolation at the Greville points of @a to (one-sided where two of
    them meet at an interior discontinuity). Size n_to x n_from.

    Exact (to round-off) when the space @a from is contained in @a to, as for
    knot insertion, degree elevation and the geometry-respecting space
    construction. Otherwise it is the interpolant at the points of @a to.
    @a to must be clamped at both ends (the points must satisfy the
    Schoenberg-Whitney condition inside the domain). */
void Transfer1D(const Knots &from, const Knots &to, SparseMatrix &T);

/// Kind of left inverse of a transfer, see Restriction1D().
enum class RestrictionType
{
   Interpolation, ///< interpolation at the coarse Greville points (default)
   L2             ///< L2 projection, R = M_c^{-1} T^t M_f
};

/** @brief Left inverse R of T = Transfer1D(@a coarse, @a fine), with
    R T = I. Size n_coarse x n_fine.

    - Interpolation: R = B_c(x_c)^{-1} B_f(x_c), exact for data in the
      coarse space.
    - L2: R = M_c^{-1} T^t M_f with M_c = T^t M_f T, the best approximation
      in the parametric L2 norm for data not in the coarse space. */
void Restriction1D(const Knots &fine, const Knots &coarse,
                   RestrictionType type, SparseMatrix &R);

/// Knot vector @a k with the values @a values inserted (once each).
Knots InsertKnots(const Knots &k, const Vector &values);

/** @brief Degree elevation by @a t that keeps the continuity: every
    distinct knot value gets t more repetitions (the geometry's
    continuity, creases included). @a k must be clamped. */
Knots ElevateDegree(const Knots &k, int t);

/** @brief The knot vector of the geometry-respecting space of degree @a p
    (DESIGN.md, "Mesh and space"): start from the @a coarse knot vector of
    degree q <= p, elevate it to degree p keeping its continuity, then add
    the @a inserted breakpoints with multiplicity 1.

    | Breakpoint                             | Multiplicity  |
    |----------------------------------------|---------------|
    | end knot                               | p + 1         |
    | coarse interior knot, multiplicity m   | m + (p - q)   |
    | inserted knot                          | 1             |

    The coarse geometry of degree q, refined at @a inserted, lies in this
    space, so the transfer to it is exact. */
Knots GeometryRespecting(int p, const Knots &coarse, const Vector &inserted);

/** @brief The maximally smooth knot vector of degree @a p on the breakpoints
    of @a coarse plus @a inserted: end knots p + 1, coarse interior knots
    keep their multiplicity m (C^{p-m}), inserted knots multiplicity 1.
    This is the old behaviour of KnotVector::DegreeElevate followed by knot
    insertion. The geometry is in this space only if it is smooth enough. */
Knots MaxSmooth(int p, const Knots &coarse, const Vector &inserted);

///@}

} // namespace nurbs

} // namespace mfem

#endif
