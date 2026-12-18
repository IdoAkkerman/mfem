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

#include "kronecker_preconditioner.hpp"
#include "../general/error.hpp"

namespace mfem
{

namespace
{

/// Check the 1D grid description and return the number of free DoFs.
/** Verifies the number of directions, the 1D sizes, and the free DoF indices
    in each direction. Also verifies that the product of the 1D sizes equals
    @a full_size and that @a tensor_to_tdof has that size. */
int CheckGrid(int full_size, const Array<int> &full_sizes_1d,
              const std::vector<Array<int>> &free_dofs_1d,
              const Array<int> &tensor_to_tdof)
{
   const int dim = full_sizes_1d.Size();
   MFEM_VERIFY(dim >= 1 && dim == static_cast<int>(free_dofs_1d.size()),
               "Dimension mismatch between full_sizes_1d and free_dofs_1d.");
   MFEM_VERIFY(full_size >= 0, "full_size must be non-negative.");
   MFEM_VERIFY(tensor_to_tdof.Size() == full_size,
               "tensor_to_tdof.Size() must equal full_size.");

   long long full_prod = 1;
   long long free_prod = 1;
   for (int d = 0; d < dim; d++)
   {
      const int n_full_d = full_sizes_1d[d];
      const int n_free_d = free_dofs_1d[d].Size();
      MFEM_VERIFY(n_full_d > 0, "1D full sizes must be positive.");
      MFEM_VERIFY(n_free_d >= 0 && n_free_d <= n_full_d,
                  "1D free DoF count out of valid range.");

      for (int j = 0; j < n_free_d; j++)
      {
         const int idx = free_dofs_1d[d][j];
         MFEM_VERIFY(idx >= 0 && idx < n_full_d,
                     "1D free DoF index out of bounds.");
      }

      full_prod *= n_full_d;
      free_prod *= n_free_d;
   }

   MFEM_VERIFY(full_prod == static_cast<long long>(full_size),
               "Product of full_sizes_1d does not equal full_size.");
   return static_cast<int>(free_prod);
}

/// Check that the solver and the essential DoFs are consistent with the grid.
void CheckSolverAndEssentialDofs(int full_size, int n_free,
                                 const Array<int> &ess_tdof_list,
                                 const FastDiagonalizationSolver &fd_solver)
{
   MFEM_VERIFY(fd_solver.Width() == fd_solver.Height(),
               "fd_solver must be square.");
   MFEM_VERIFY(n_free == fd_solver.Width(),
               "Product of free_dofs_1d sizes does not equal "
               "fd_solver.Width().");
   MFEM_VERIFY(fd_solver.Width() + ess_tdof_list.Size() == full_size,
               "fd_solver.Width() + ess_tdof_list.Size() must equal "
               "full_size.");

   for (int i = 0; i < ess_tdof_list.Size(); i++)
   {
      const int idx = ess_tdof_list[i];
      MFEM_VERIFY(idx >= 0 && idx < full_size,
                  "Essential DoF index out of bounds.");
   }
}

/// Map each free DoF to its true DoF index.
/** The free DoFs are the tensor product of the 1D free DoF lists, numbered
    lexicographically with direction 0 fastest. On return, @a free_map[k] is
    the true DoF index of the k-th free DoF. */
void BuildFreeMap(int full_size, const Array<int> &full_sizes_1d,
                  const std::vector<Array<int>> &free_dofs_1d,
                  const Array<int> &tensor_to_tdof, Array<int> &free_map)
{
   const int dim = full_sizes_1d.Size();
   const int n_free = free_map.Size();
   if (n_free == 0)
   {
      return;
   }

   // Stride of each direction in the flat index of the full tensor grid.
   Array<int> strides(dim);
   strides[0] = 1;
   for (int d = 1; d < dim; d++)
   {
      strides[d] = strides[d - 1] * full_sizes_1d[d - 1];
   }

   // Loop over the free DoFs like an odometer: direction 0 changes fastest.
   Array<int> multi_idx(dim);
   multi_idx = 0;
   for (int k = 0; k < n_free; k++)
   {
      int flat_idx = 0;
      for (int d = 0; d < dim; d++)
      {
         flat_idx += free_dofs_1d[d][multi_idx[d]] * strides[d];
      }

      const int tdof = tensor_to_tdof[flat_idx];
      MFEM_VERIFY(tdof >= 0 && tdof < full_size,
                  "Mapped free DoF index out of bounds.");
      free_map[k] = tdof;

      for (int d = 0; d < dim; d++)
      {
         multi_idx[d]++;
         if (multi_idx[d] < free_dofs_1d[d].Size())
         {
            break;
         }
         multi_idx[d] = 0;
      }
   }
}

/// Check that the free and essential DoFs together use no true DoF twice.
void CheckNoDuplicates(int full_size, const Array<int> &free_map,
                       const Array<int> &ess_tdof_list)
{
   Array<int> seen(full_size);
   seen = 0;
   for (int k = 0; k < free_map.Size(); k++)
   {
      const int idx = free_map[k];
      MFEM_VERIFY(seen[idx] == 0,
                  "Duplicate index in KroneckerPreconditioner free_map.");
      seen[idx] = 1;
   }
   for (int i = 0; i < ess_tdof_list.Size(); i++)
   {
      const int idx = ess_tdof_list[i];
      MFEM_VERIFY(seen[idx] == 0,
                  "ess_tdof_list overlaps free_map or contains duplicates.");
      seen[idx] = 1;
   }
}

} // anonymous namespace

KroneckerPreconditioner::KroneckerPreconditioner(
   int full_size, const Array<int> &ess_tdof_list_,
   const Array<int> &full_sizes_1d,
   const std::vector<Array<int>> &free_dofs_1d,
   const Array<int> &tensor_to_tdof,
   const FastDiagonalizationSolver &fd_solver_)
   : Solver(full_size), fd_solver(fd_solver_), ess_tdof_list(ess_tdof_list_)
{
   const int n_free = CheckGrid(full_size, full_sizes_1d, free_dofs_1d,
                                tensor_to_tdof);
   CheckSolverAndEssentialDofs(full_size, n_free, ess_tdof_list, fd_solver);

   free_map.SetSize(n_free);
   x_free.SetSize(n_free);
   y_free.SetSize(n_free);
   BuildFreeMap(full_size, full_sizes_1d, free_dofs_1d, tensor_to_tdof,
                free_map);

   CheckNoDuplicates(full_size, free_map, ess_tdof_list);
}

void KroneckerPreconditioner::SetOperator(const Operator &op)
{
   MFEM_VERIFY(op.Height() == height && op.Width() == width,
               "Operator dimensions do not match KroneckerPreconditioner.");
}

void KroneckerPreconditioner::Mult(const Vector &x, Vector &y) const
{
   MFEM_VERIFY(x.Size() == width && y.Size() == height,
               "Incompatible vector sizes in KroneckerPreconditioner::Mult.");

   const real_t *x_data = x.HostRead();
   const int *fmap = free_map.HostRead();
   const int n_free = free_map.Size();

   // Gather the free entries of x.
   real_t *xf_data = x_free.HostWrite();
   for (int k = 0; k < n_free; k++)
   {
      xf_data[k] = x_data[fmap[k]];
   }

   // Copy essential entries before y.HostWrite() so MakeRef aliasing is safe.
   const int *ess = ess_tdof_list.HostRead();
   const int n_ess = ess_tdof_list.Size();
   std::vector<real_t> x_ess(static_cast<std::size_t>(n_ess));
   for (int i = 0; i < n_ess; i++)
   {
      x_ess[static_cast<std::size_t>(i)] = x_data[ess[i]];
   }

   if (n_free > 0)
   {
      fd_solver.Mult(x_free, y_free);
   }

   // Scatter free entries and identity on essential entries into y.
   const real_t *yf_data = y_free.HostRead();
   real_t *y_data = y.HostWrite();
   for (int k = 0; k < n_free; k++)
   {
      y_data[fmap[k]] = yf_data[k];
   }
   for (int i = 0; i < n_ess; i++)
   {
      y_data[ess[i]] = x_ess[static_cast<std::size_t>(i)];
   }
}

} // namespace mfem
