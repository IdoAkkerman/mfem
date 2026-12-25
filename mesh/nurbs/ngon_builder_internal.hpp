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

// Internal helpers of the n-gon generators (ngon_builder.cpp,
// ngon_builder3d.cpp). Not installed API.

#ifndef MFEM_NURBS_NEW_NGON_BUILDER_INTERNAL
#define MFEM_NURBS_NEW_NGON_BUILDER_INTERNAL

#include "../../config/config.hpp"
#include "../../general/array.hpp"
#include "../../general/error.hpp"
#include "../../linalg/vector.hpp"
#include "../../linalg/sparsemat.hpp"
#include "knots.hpp"

#include <string>
#include <vector>

namespace mfem
{

namespace nurbs
{

namespace ngon_internal
{

/** Gram matrix of the @a d-th derivatives of the basis of @a k:
    G(i, j) = int N_i^(d) N_j^(d) du (Gauss, exact). */
void Gram1D(const Knots &k, int d, SparseMatrix &G);

/** Solve n_i = s_(i-1) + s_(i+1) (2D n-gon) for positive integers. */
bool SolveHalves(const Array<int> &ne, Array<int> &s, std::string &note);

/// Breakpoints of a half with @a s spans, graded into the cap (see .cpp).
Vector HalfBreakpoints(int s, int q, real_t cap);

/// Breakpoints reversed: u -> b(0) + b(n-1) - u, in reversed order.
Vector Reversed(const Vector &b);

/// The same breakpoints up to a translation (relative tolerance 1e-10).
bool SameBreakpoints(const Vector &a, const Vector &b);

/// Union-find with an orientation bit.
struct FlipUF
{
   std::vector<int> par, flip;
   explicit FlipUF(int n) : par(n), flip(n, 0)
   { for (int i = 0; i < n; i++) { par[i] = i; } }
   int Find(int x, int &f)
   {
      f = 0;
      while (par[x] != x) { f ^= flip[x]; x = par[x]; }
      return x;
   }
   void Union(int a, int b, int rel) // b's direction = a's ^ rel
   {
      int fa, fb;
      const int ra = Find(a, fa), rb = Find(b, fb);
      if (ra == rb)
      {
         MFEM_VERIFY((fa ^ fb) == rel, "inconsistent knot vector directions "
                     "in the ordinary cells");
         return;
      }
      par[rb] = ra;
      flip[rb] = fa ^ fb ^ rel;
   }
};

} // namespace ngon_internal

} // namespace nurbs

} // namespace mfem

#endif
