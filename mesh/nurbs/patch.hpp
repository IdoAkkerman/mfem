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

#ifndef MFEM_NURBS_NEW_PATCH
#define MFEM_NURBS_NEW_PATCH

#include "../../config/config.hpp"
#include "knots.hpp"
#include "../../linalg/sparsemat.hpp"

#include <vector>

namespace mfem
{

namespace nurbs
{

/** @brief A standalone tensor-product spline patch (DESIGN.md, "Patch and
    extension").

    The patch owns its knot vectors, in its own parametric directions, and
    its local tensor-product numbering (first direction fastest). It knows
    nothing about its neighbours. Coefficient tensors are plain vectors with
    the components as the slowest index: c[i + n0 (j + n1 k) + comp N].

    Patch1D, Patch2D and Patch3D implement the dimension-specific parts with
    plain nested loops. */
class Patch
{
protected:
   std::vector<Knots> kv;

public:
   explicit Patch(const std::vector<Knots> &knots) : kv(knots) { }
   virtual ~Patch() = default;

   /// A Patch1D, Patch2D or Patch3D for the knot vectors @a knots.
   static Patch *New(const std::vector<Knots> &knots);

   int Dimension() const { return static_cast<int>(kv.size()); }
   const Knots &GetKnots(int d) const { return kv[d]; }
   int NumBasis(int d) const { return kv[d].NumBasis(); }
   /// Number of basis functions (DOFs per component).
   int NumDofs() const;
   /// The tensor sizes, one per direction.
   void GetSizes(Array<int> &n) const;

   /** @brief Apply one 1D operator per direction (null: identity) to the
       coefficient tensor @a x with @a ncomp components. */
   void ApplyKronecker(const Array<const SparseMatrix*> &A, int ncomp,
                       const Vector &x, Vector &y) const;

   /** @brief Value of the spline with coefficients @a c (@a ncomp
       components) at the parameter point @a u (one value per direction). */
   virtual void Evaluate(const Vector &c, int ncomp, const real_t *u,
                         Vector &val) const = 0;
};

/// A curve patch.
class Patch1D : public Patch
{
public:
   explicit Patch1D(const std::vector<Knots> &knots);
   void Evaluate(const Vector &c, int ncomp, const real_t *u,
                 Vector &val) const override;
};

/// A surface patch.
class Patch2D : public Patch
{
public:
   explicit Patch2D(const std::vector<Knots> &knots);
   void Evaluate(const Vector &c, int ncomp, const real_t *u,
                 Vector &val) const override;
};

/// A volume patch.
class Patch3D : public Patch
{
public:
   explicit Patch3D(const std::vector<Knots> &knots);
   void Evaluate(const Vector &c, int ncomp, const real_t *u,
                 Vector &val) const override;
};

} // namespace nurbs

} // namespace mfem

#endif
