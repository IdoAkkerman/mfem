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

#include "../../../linalg/kronecker_preconditioner.hpp"
#include "mfem.hpp"
#include "unit_tests.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace mfem
{

namespace kronecker_preconditioner_test
{

/// Tensor-product grid with a list of free DoFs per direction.
struct Grid
{
   int full_size = 1;
   Array<int> full_sizes_1d;
   std::vector<Array<int>> free_dofs_1d;
   Array<int> tensor_to_tdof;
   Array<int> ess_tdof_list;
   std::vector<DenseMatrix> U_1d;
   std::vector<Vector> lambda_1d;
};

Array<int> MakeArray(const std::vector<int> &values)
{
   Array<int> a(static_cast<int>(values.size()));
   for (int i = 0; i < a.Size(); i++)
   {
      a[i] = values[i];
   }
   return a;
}

/// Position of @a index in @a list, or -1 if it is not in the list.
int PositionInList(const Array<int> &list, int index)
{
   for (int j = 0; j < list.Size(); j++)
   {
      if (list[j] == index)
      {
         return j;
      }
   }
   return -1;
}

/** Build a grid with 1D sizes @a sizes and free DoFs @a free_dofs. The map from
    tensor index to true DoF reverses the numbering, so that the tests do not
    pass by accident with the identity map. The essential DoFs are all tensor
    entries that are not free. */
Grid MakeGrid(const std::vector<int> &sizes,
              const std::vector<std::vector<int>> &free_dofs)
{
   Grid g;
   const int dim = static_cast<int>(sizes.size());
   g.full_sizes_1d = MakeArray(sizes);
   for (int d = 0; d < dim; d++)
   {
      g.full_size *= sizes[d];
      g.free_dofs_1d.push_back(MakeArray(free_dofs[d]));

      const int n_free = static_cast<int>(free_dofs[d].size());
      DenseMatrix U(n_free, n_free);
      U = 0.0;
      Vector lambda(n_free);
      for (int j = 0; j < n_free; j++)
      {
         U(j, j) = 1.0;
         lambda(j) = 1.0 + 0.5 * j + d;
      }
      g.U_1d.push_back(U);
      g.lambda_1d.push_back(lambda);
   }

   g.tensor_to_tdof.SetSize(g.full_size);
   for (int flat = 0; flat < g.full_size; flat++)
   {
      g.tensor_to_tdof[flat] = g.full_size - 1 - flat;
   }

   for (int flat = 0; flat < g.full_size; flat++)
   {
      int rest = flat;
      bool is_free = true;
      for (int d = 0; d < dim; d++)
      {
         const int i = rest % sizes[d];
         rest /= sizes[d];
         is_free = is_free && PositionInList(g.free_dofs_1d[d], i) >= 0;
      }
      if (!is_free)
      {
         g.ess_tdof_list.Append(g.tensor_to_tdof[flat]);
      }
   }
   return g;
}

/** Reference result of the preconditioner. The free entries are gathered with
    an independent loop over the whole grid, passed through @a fd and put back.
    All other entries are copied. */
Vector ReferenceMult(const Grid &g, const FastDiagonalizationSolver &fd,
                     const Vector &x)
{
   const int dim = g.full_sizes_1d.Size();
   const int n_free = fd.Width();

   // Stride of each direction in the vector of free DoFs.
   std::vector<int> free_strides(dim, 1);
   for (int d = 1; d < dim; d++)
   {
      free_strides[d] = free_strides[d - 1] * g.free_dofs_1d[d - 1].Size();
   }

   Vector x_free(n_free), y_free(n_free);
   std::vector<int> free_index(g.full_size, -1);
   for (int flat = 0; flat < g.full_size; flat++)
   {
      int rest = flat;
      int k = 0;
      bool is_free = true;
      for (int d = 0; d < dim; d++)
      {
         const int i = rest % g.full_sizes_1d[d];
         rest /= g.full_sizes_1d[d];
         const int pos = PositionInList(g.free_dofs_1d[d], i);
         is_free = is_free && pos >= 0;
         k += pos * free_strides[d];
      }
      if (is_free)
      {
         free_index[flat] = k;
         x_free(k) = x(g.tensor_to_tdof[flat]);
      }
   }

   fd.Mult(x_free, y_free);

   Vector y(x);
   for (int flat = 0; flat < g.full_size; flat++)
   {
      if (free_index[flat] >= 0)
      {
         y(g.tensor_to_tdof[flat]) = y_free(free_index[flat]);
      }
   }
   return y;
}

Vector MakeTestVector(int size)
{
   Vector x(size);
   for (int i = 0; i < size; i++)
   {
      x(i) = std::sin(1.0 + 0.7 * i) + 0.1 * i;
   }
   return x;
}

real_t MaxAbsDifference(const Vector &a, const Vector &b)
{
   real_t max_diff = 0.0;
   for (int i = 0; i < a.Size(); i++)
   {
      max_diff = std::max(max_diff, std::abs(a(i) - b(i)));
   }
   return max_diff;
}

/// Check Mult, aliasing and the identity on the essential DoFs for grid @a g.
void CheckGrid(const Grid &g)
{
   const FastDiagonalizationSolver fd(g.U_1d, g.lambda_1d);
   const KroneckerPreconditioner P(g.full_size, g.ess_tdof_list,
                                   g.full_sizes_1d, g.free_dofs_1d,
                                   g.tensor_to_tdof, fd);
   REQUIRE(P.Height() == g.full_size);
   REQUIRE(P.Width() == g.full_size);

   const Vector x = MakeTestVector(g.full_size);
   const Vector y_ref = ReferenceMult(g, fd, x);

   Vector y(g.full_size);
   y = 999.0;
   P.Mult(x, y);
   REQUIRE(MaxAbsDifference(y, y_ref) <= 1e-14);

   // The essential entries are copied exactly.
   for (int i = 0; i < g.ess_tdof_list.Size(); i++)
   {
      const int idx = g.ess_tdof_list[i];
      REQUIRE(y(idx) == x(idx));
   }

   // The same vector may be used as input and output.
   Vector xy(x);
   P.Mult(xy, xy);
   REQUIRE(MaxAbsDifference(xy, y_ref) <= 1e-14);
}

} // namespace kronecker_preconditioner_test

TEST_CASE("KroneckerPreconditioner on tensor grids",
          "[Linalg][Kronecker][KroneckerPreconditioner]")
{
   using namespace kronecker_preconditioner_test;

   SECTION("One dimension")
   {
      CheckGrid(MakeGrid({6}, {{1, 2, 3, 4}}));
   }

   SECTION("Two dimensions, interior DoFs are free")
   {
      CheckGrid(MakeGrid({5, 4}, {{1, 2, 3}, {1, 2}}));
   }

   SECTION("Three dimensions, interior DoFs are free")
   {
      CheckGrid(MakeGrid({4, 3, 5}, {{1, 2}, {1}, {1, 2, 3}}));
   }

   SECTION("All DoFs are free")
   {
      CheckGrid(MakeGrid({3, 4}, {{0, 1, 2}, {0, 1, 2, 3}}));
   }

   SECTION("Free DoFs in a different order than the grid")
   {
      CheckGrid(MakeGrid({5, 4}, {{3, 1, 2}, {2, 1}}));
   }

   SECTION("Different numbers of free DoFs per direction")
   {
      CheckGrid(MakeGrid({7, 3}, {{1, 2, 3, 4, 5}, {1}}));
   }
}

TEST_CASE("KroneckerPreconditioner SetOperator and invalid arguments",
          "[Linalg][Kronecker][KroneckerPreconditioner]")
{
   using namespace kronecker_preconditioner_test;

   const Grid g = MakeGrid({5, 4}, {{1, 2, 3}, {1, 2}});
   const FastDiagonalizationSolver fd(g.U_1d, g.lambda_1d);
   KroneckerPreconditioner P(g.full_size, g.ess_tdof_list, g.full_sizes_1d,
                             g.free_dofs_1d, g.tensor_to_tdof, fd);

   SECTION("SetOperator accepts an operator of the same size")
   {
      const IdentityOperator I(g.full_size);
      P.SetOperator(I);
   }

#ifdef MFEM_USE_EXCEPTIONS
   SECTION("SetOperator rejects an operator of another size")
   {
      const IdentityOperator I(g.full_size + 1);
      REQUIRE_THROWS(P.SetOperator(I));
   }

   SECTION("Constructor rejects inconsistent arguments")
   {
      // tensor_to_tdof has the wrong size.
      Array<int> short_map(g.tensor_to_tdof);
      short_map.DeleteLast();
      REQUIRE_THROWS(KroneckerPreconditioner(
                        g.full_size, g.ess_tdof_list, g.full_sizes_1d,
                        g.free_dofs_1d, short_map, fd));

      // A free DoF index is outside the 1D grid.
      std::vector<Array<int>> bad_free = g.free_dofs_1d;
      bad_free[0][0] = g.full_sizes_1d[0];
      REQUIRE_THROWS(KroneckerPreconditioner(
                        g.full_size, g.ess_tdof_list, g.full_sizes_1d,
                        bad_free, g.tensor_to_tdof, fd));

      // An essential DoF coincides with a free DoF.
      Array<int> bad_ess(g.ess_tdof_list);
      bad_ess[0] = g.tensor_to_tdof[1 + g.full_sizes_1d[0]];
      REQUIRE_THROWS(KroneckerPreconditioner(
                        g.full_size, bad_ess, g.full_sizes_1d,
                        g.free_dofs_1d, g.tensor_to_tdof, fd));

      // The solver has a different size than the number of free DoFs.
      const Grid other = MakeGrid({5, 4}, {{1, 2}, {1, 2}});
      const FastDiagonalizationSolver other_fd(other.U_1d, other.lambda_1d);
      REQUIRE_THROWS(KroneckerPreconditioner(
                        g.full_size, g.ess_tdof_list, g.full_sizes_1d,
                        g.free_dofs_1d, g.tensor_to_tdof, other_fd));
   }
#endif
}

} // namespace mfem
