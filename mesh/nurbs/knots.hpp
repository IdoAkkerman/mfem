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

#ifndef MFEM_NURBS_NEW_KNOTS
#define MFEM_NURBS_NEW_KNOTS

#include "../../config/config.hpp"
#include "../../general/array.hpp"
#include "../../linalg/vector.hpp"
#include "../../linalg/densemat.hpp"

#include <iostream>

namespace mfem
{

/// The new NURBS core. See nurbs-redesign/DESIGN.md.
namespace nurbs
{

/** @brief A knot vector of degree p: the knots t_0 <= ... <= t_{m-1}, with
    n = m - p - 1 B-spline basis functions.

    The knot vector may be open (unclamped) at either end: nothing assumes
    that the first or last p + 1 knots are equal. The parameter domain is
    [t_p, t_n], where the basis functions form a partition of unity.

    The object is a plain value: it has no hidden state and no cached data. */
class Knots
{
   int p = 0;
   Vector t;

public:
   Knots() = default;

   /// Knots @a knots of degree @a degree, copied as given.
   Knots(int degree, const Vector &knots);

   /** @brief Knots of degree @a degree from the distinct values @a bp and the
       multiplicity @a mult of each value. */
   Knots(int degree, const Vector &bp, const Array<int> &mult);

   int Degree() const { return p; }
   /// Number of knots, multiplicities included.
   int Size() const { return t.Size(); }
   /// Number of basis functions (control points).
   int NumBasis() const { return t.Size() - p - 1; }
   real_t operator[](int i) const { return t(i); }
   const Vector &Values() const { return t; }

   /// Lower end of the parameter domain, t_p.
   real_t Lo() const { return t(p); }
   /// Upper end of the parameter domain, t_n.
   real_t Hi() const { return t(NumBasis()); }

   /// True if the first p + 1 knots are equal.
   bool ClampedLo() const;
   /// True if the last p + 1 knots are equal.
   bool ClampedHi() const;

   /// Number of nonzero knot spans in the domain [Lo(), Hi()].
   int NumSpans() const;
   /** @brief Knot index s of the nonzero span number @a k (0-based) in the
       domain: the span is [t_s, t_{s+1}] with t_s < t_{s+1}. */
   int SpanIndex(int k) const;
   /** @brief Return s with t_s <= u < t_{s+1} and p <= s < n, for u in the
       domain. For u = Hi() the last nonzero span is returned. */
   int FindSpan(real_t u) const;

   /** @brief Values of the p + 1 basis functions that are nonzero on span
       @a s (functions s - p, ..., s), at the parameter @a u. */
   void EvalBasis(int s, real_t u, Vector &N) const;

   /** @brief Basis functions and their derivatives up to order @a nd on span
       @a s at the parameter @a u: ders(k, j) is the k-th derivative of
       function s - p + j. (Piegl and Tiller, algorithm A2.3.) */
   void EvalDerivs(int s, real_t u, int nd, DenseMatrix &ders) const;

   /// Greville abscissa of basis function @a i.
   real_t Greville(int i) const;
   /// All Greville abscissae.
   void Greville(Vector &g) const;

   /** @brief The reversed knot vector: u -> Lo() + Hi() - u, so that the
       domain is mapped onto itself. */
   Knots Reversed() const;

   /** @brief Distinct knot values in the domain [Lo(), Hi()] (the
       breakpoints), and the multiplicity of each among all knots. */
   void GetBreakpoints(Vector &bp, Array<int> &mult) const;

   void Print(std::ostream &os) const;
};

/// Relative tolerance used to compare knot values (relative to the domain).
constexpr real_t knot_tol = 1e-10;

/** @brief Compare two knot vectors, taking the orientation into account,
    without changing either.

    @a dir1 and @a dir2 are +1 or -1. The knot vectors match if @a k1 read in
    direction @a dir1 equals @a k2 read in direction @a dir2: the same
    degree, the same number of knots, the same multiplicities and the same
    values up to the relative tolerance knot_tol (relative to the length of
    the domain). */
bool KnotMatch(const Knots &k1, int dir1, const Knots &k2, int dir2);

/** @brief Like KnotMatch(), but report both knot vectors with MFEM_VERIFY
    if they do not match. @a where is included in the message. */
void VerifyKnotMatch(const Knots &k1, int dir1, const Knots &k2, int dir2,
                     const char *where);

} // namespace nurbs

} // namespace mfem

#endif
