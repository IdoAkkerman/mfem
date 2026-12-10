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

#ifndef MFEM_KRONECKER_BILINEARFORM
#define MFEM_KRONECKER_BILINEARFORM

#include "../config/config.hpp"
#include "../linalg/densemat.hpp"
#include "../linalg/kronecker.hpp"
#include "fespace.hpp"

#include <memory>

namespace mfem
{

/** @brief Compute the lexicographic ordering of the dofs of @a fes.

    The dofs are sorted by the physical coordinates of their nodes, with the
    x-coordinate varying fastest, then y, then z. On exit, `lex[i]` is the dof
    of @a fes at lexicographic position `i`.

    @a fes must be a scalar space on a nodal finite element collection (for
    example H1). The ordering is only meaningful on tensor-product meshes. */
void GetLexicographicDofOrdering(const FiniteElementSpace &fes,
                                 Array<int> &lex);

/** @brief Assemble the 1D H1 mass and stiffness matrices on a uniform mesh.

    The matrices are assembled with BilinearForm, MassIntegrator and
    DiffusionIntegrator on a uniform mesh of [0, @a length] with
    @a num_elements elements of polynomial order @a order. A Gauss-Legendre
    rule of order 2 * @a order + 1 is used, so both integrals are exact.

    The rows and columns of @a mass and @a stiffness are in lexicographic
    (left-to-right) order. If @a remove_boundary is true, the two boundary
    dofs are removed, which corresponds to homogeneous Dirichlet conditions
    at both ends. */
void AssembleKronecker1DFactors(int num_elements, int order, real_t length,
                                bool remove_boundary, DenseMatrix &mass,
                                DenseMatrix &stiffness);

/** @brief Matrix-free 2D diffusion operator in Kronecker form.

    Represents the H1 stiffness matrix of \f$ -\Delta u \f$ on a uniform
    Cartesian grid of \f$ [0, l_x] \times [0, l_y] \f$, applied as
    \f$ M_y \otimes K_x + K_y \otimes M_x \f$, where the 1D factors come from
    AssembleKronecker1DFactors().

    Vectors use the lexicographic dof ordering returned by
    GetLexicographicDofOrdering(). On this grid, the operator equals the
    matrix assembled by a 2D BilinearForm with a DiffusionIntegrator. */
class KroneckerDiffusionOperator : public Operator
{
public:
   /// Build the operator on an @a nx by @a ny grid of order @a order.
   /// See AssembleKronecker1DFactors() for @a remove_boundary.
   KroneckerDiffusionOperator(int nx, int ny, int order, real_t lx, real_t ly,
                              bool remove_boundary);

   /// Compute y = A x. @a x and @a y must be different vectors.
   void Mult(const Vector &x, Vector &y) const override;

   /// The operator is symmetric, so this is the same as Mult().
   void MultTranspose(const Vector &x, Vector &y) const override
   { Mult(x, y); }

private:
   DenseMatrix mx, kx, my, ky;
   std::unique_ptr<KroneckerProductOperator> term_x; ///< M_y (x) K_x
   std::unique_ptr<KroneckerProductOperator> term_y; ///< K_y (x) M_x
   mutable Vector tmp; ///< Scratch vector for the second term.
};

} // namespace mfem

#endif // MFEM_KRONECKER_BILINEARFORM
