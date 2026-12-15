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

#ifndef MFEM_KRONECKER_PRECONDITIONER
#define MFEM_KRONECKER_PRECONDITIONER

#include "../config/config.hpp"
#include "../general/array.hpp"
#include "fast_diagonalization.hpp"
#include "operator.hpp"

#include <vector>

namespace mfem
{

/// Preconditioner for a tensor-product grid with essential (Dirichlet) DoFs.
/** The preconditioner acts on a vector with one entry per true DoF. On the free
    DoFs it applies a FastDiagonalizationSolver, which only sees the free
    DoFs. On the essential DoFs it acts as the identity, so these entries are
    copied from the input to the output. This matches an operator in which the
    essential rows and columns have been replaced by the identity, such as the
    ConstrainedOperator that is used by FormLinearSystem().

    The grid is described by the 1D sizes @a full_sizes_1d, which include the
    essential DoFs. Entries of the tensor grid are numbered lexicographically,
    with direction 0 varying fastest: the entry with 1D indices
    (i_0, ..., i_{d-1}) has the flat index
    i_0 + n_0 * (i_1 + n_1 * (i_2 + ...)), where n_k is @a full_sizes_1d[k].
    The array @a tensor_to_tdof maps this flat index to the true DoF index.

    @note The preconditioner stores a reference to the
    FastDiagonalizationSolver, which must therefore outlive the preconditioner.
    @note Mult() uses internal work vectors and is not thread safe. */
class KroneckerPreconditioner : public Solver
{
protected:
   const FastDiagonalizationSolver &fd_solver;
   Array<int> ess_tdof_list;
   Array<int> free_map;
   mutable Vector x_free;
   mutable Vector y_free;

public:
   /** @brief Construct the preconditioner for a tensor-product grid.

       @param[in] full_size       Number of true DoFs, including essential DoFs.
       @param[in] ess_tdof_list   True DoF indices of the essential DoFs.
       @param[in] full_sizes_1d   Number of grid points n_k in each direction,
                                  including the essential ones. The product of
                                  the entries must equal @a full_size.
       @param[in] free_dofs_1d    For each direction k, the 1D indices (between
                                  0 and n_k - 1) of the free DoFs, in the order
                                  that is used by @a fd_solver.
       @param[in] tensor_to_tdof  Map from the flat tensor index to the true DoF
                                  index. Its size must equal @a full_size.
       @param[in] fd_solver       Solver for the free DoFs. Its size must equal
                                  the product of the sizes of @a free_dofs_1d.

       Together, the free DoFs and the essential DoFs must cover every true DoF
       exactly once. The constructor checks this, and the other consistency
       conditions on the arguments, with MFEM_VERIFY. */
   KroneckerPreconditioner(int full_size, const Array<int> &ess_tdof_list,
                           const Array<int> &full_sizes_1d,
                           const std::vector<Array<int>> &free_dofs_1d,
                           const Array<int> &tensor_to_tdof,
                           const FastDiagonalizationSolver &fd_solver);

   /// Check that @a op has the same size as the preconditioner.
   /** The operator itself is not used, because the preconditioner is fully
       defined by the arguments of the constructor. */
   void SetOperator(const Operator &op) override;

   /// Apply the preconditioner: y = P x.
   /** The free entries of @a x are passed through the fast diagonalization
       solver, the essential entries are copied. The vectors @a x and @a y may
       be the same vector. */
   void Mult(const Vector &x, Vector &y) const override;
};

} // namespace mfem

#endif // MFEM_KRONECKER_PRECONDITIONER
