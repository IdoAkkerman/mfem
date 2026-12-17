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
#include <limits>
#include <vector>

namespace mfem
{

namespace kronecker_preconditioner_test
{

/// Tensor-product grid with a list of free DoFs per direction and matching
/// 2D FastDiagonalizationSolver eigendecomposition data of size n_free.
struct Grid
{
   int full_size = 1;
   int n_free = 1;
   int nx = 1;
   int ny = 1;
   real_t alpha = real_t(0.7);
   real_t beta = real_t(1.3);
   Array<int> full_sizes_1d;
   std::vector<Array<int>> free_dofs_1d;
   Array<int> tensor_to_tdof;
   Array<int> ess_tdof_list;
   DenseMatrix Qx;
   DenseMatrix Qy;
   Vector lx;
   Vector ly;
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

/// Identity mapping: the free-DoF block is the whole solver vector.
Array<int> IdentityMap(int n)
{
   Array<int> map(n);
   for (int k = 0; k < n; k++)
   {
      map[k] = k;
   }
   return map;
}

/// Closed-form eigendecomposition of 1D tridiag(-1, 2, -1) with M = I.
/// Works for any n >= 1 without LAPACK.
void SineBasis(int n, DenseMatrix &Q, Vector &lam)
{
   Q.SetSize(n);
   lam.SetSize(n);
   const real_t pi = real_t(4) * std::atan(real_t(1));
   const real_t h = pi / (n + 1);
   for (int k = 0; k < n; k++)
   {
      lam(k) = real_t(2.0) - real_t(2.0) * std::cos((k + 1) * h);
      for (int i = 0; i < n; i++)
      {
         Q(i, k) = std::sqrt(real_t(2.0) / (n + 1)) *
                   std::sin((i + 1) * (k + 1) * h);
      }
   }
}

/// Symmetric tridiagonal (Toeplitz) matrix: d on the diagonal, o off-diagonal.
DenseMatrix Tridiag(int n, real_t d, real_t o)
{
   DenseMatrix A(n);
   A = real_t(0.0);
   for (int i = 0; i < n; i++)
   {
      A(i, i) = d;
      if (i > 0)
      {
         A(i, i - 1) = o;
      }
      if (i < n - 1)
      {
         A(i, i + 1) = o;
      }
   }
   return A;
}

/// Dense S = alpha * My (x) Kx + beta * Ky (x) Mx, with the x index fastest.
DenseMatrix KroneckerSum(const DenseMatrix &Kx, const DenseMatrix &Mx,
                         const DenseMatrix &Ky, const DenseMatrix &My,
                         real_t alpha, real_t beta)
{
   const int nx = Kx.Height();
   const int ny = Ky.Height();
   DenseMatrix S(nx * ny);
   for (int iy = 0; iy < ny; iy++)
   {
      for (int jy = 0; jy < ny; jy++)
      {
         for (int ix = 0; ix < nx; ix++)
         {
            for (int jx = 0; jx < nx; jx++)
            {
               S(ix + iy * nx, jx + jy * nx) =
                  alpha * My(iy, jy) * Kx(ix, jx) +
                  beta * Ky(iy, jy) * Mx(ix, jx);
            }
         }
      }
   }
   return S;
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
      g.n_free *= static_cast<int>(free_dofs[d].size());
   }

   // Factor n_free into (nx, ny) for the 2D FastDiagonalizationSolver:
   // exact axes in 2D, (n_free, 1) in 1D, and (n0, n1 * n2) in 3D.
   g.nx = g.free_dofs_1d[0].Size();
   g.ny = g.n_free / g.nx;
   SineBasis(g.nx, g.Qx, g.lx);
   SineBasis(g.ny, g.Qy, g.ly);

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

/** Gather the free entries of @a v in tensor order (direction 0 fastest). */
Vector GatherFree(const Grid &g, const Vector &v)
{
   const int dim = g.full_sizes_1d.Size();
   std::vector<int> free_strides(dim, 1);
   for (int d = 1; d < dim; d++)
   {
      free_strides[d] = free_strides[d - 1] * g.free_dofs_1d[d - 1].Size();
   }

   Vector v_free(g.n_free);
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
         v_free(k) = v(g.tensor_to_tdof[flat]);
      }
   }
   return v_free;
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
      x(i) = std::sin(real_t(1.0) + real_t(0.7) * i) + real_t(0.1) * i;
   }
   return x;
}

real_t MaxAbsDifference(const Vector &a, const Vector &b)
{
   real_t max_diff = real_t(0.0);
   for (int i = 0; i < a.Size(); i++)
   {
      max_diff = std::max(max_diff, std::abs(a(i) - b(i)));
   }
   return max_diff;
}

/// Check Mult, aliasing, repeated calls and identity on essential DoFs.
void CheckGridWithSolver(const Grid &g, const FastDiagonalizationSolver &fd)
{
   CAPTURE(g.full_size, g.n_free, g.nx, g.ny);

   const KroneckerPreconditioner P(g.full_size, g.ess_tdof_list,
                                   g.full_sizes_1d, g.free_dofs_1d,
                                   g.tensor_to_tdof, fd);
   REQUIRE(P.Height() == g.full_size);
   REQUIRE(P.Width() == g.full_size);

   const real_t tol = real_t(1000) * std::numeric_limits<real_t>::epsilon();
   const Vector x = MakeTestVector(g.full_size);
   const Vector y_ref = ReferenceMult(g, fd, x);
   REQUIRE(y_ref.Normlinf() > real_t(0.0));

   Vector y(g.full_size);
   y = real_t(999.0);
   P.Mult(x, y);
   REQUIRE(MaxAbsDifference(y, y_ref) <= tol * y_ref.Normlinf());

   // The essential entries are copied exactly.
   for (int i = 0; i < g.ess_tdof_list.Size(); i++)
   {
      const int idx = g.ess_tdof_list[i];
      CAPTURE(i, idx);
      REQUIRE(y(idx) == x(idx));
   }

   // The same vector may be used as input and output.
   Vector xy(x);
   P.Mult(xy, xy);
   REQUIRE(MaxAbsDifference(xy, y_ref) <= tol * y_ref.Normlinf());

   // Repeated const call with a different sentinel must stay clean.
   y = real_t(-999.0);
   P.Mult(x, y);
   REQUIRE(MaxAbsDifference(y, y_ref) <= tol * y_ref.Normlinf());
}

void CheckGrid(const Grid &g)
{
   const FastDiagonalizationSolver fd(g.Qx, g.lx, g.Qy, g.ly,
                                      g.alpha, g.beta,
                                      IdentityMap(g.n_free), g.n_free);
   CheckGridWithSolver(g, fd);
}

#ifdef MFEM_USE_LAPACK
void CheckGridLapack(const Grid &g)
{
   const DenseMatrix Kx = Tridiag(g.nx, real_t(2.0), real_t(-1.0));
   const DenseMatrix Mx = Tridiag(g.nx, real_t(4.0) / real_t(6.0),
                                  real_t(1.0) / real_t(6.0));
   const DenseMatrix Ky = Tridiag(g.ny, real_t(3.0), real_t(-1.0));
   const DenseMatrix My = Tridiag(g.ny, real_t(4.0) / real_t(6.0),
                                  real_t(1.0) / real_t(6.0));

   const FastDiagonalizationSolver fd(Kx, Mx, Ky, My, g.alpha, g.beta,
                                      IdentityMap(g.n_free), g.n_free);
   CheckGridWithSolver(g, fd);
}
#endif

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

   SECTION("2D analytic basis inverts exact Kronecker sum on free DoFs")
   {
      const Grid g = MakeGrid({5, 4}, {{1, 2, 3}, {1, 2}});
      const FastDiagonalizationSolver fd(g.Qx, g.lx, g.Qy, g.ly,
                                         g.alpha, g.beta,
                                         IdentityMap(g.n_free), g.n_free);
      const KroneckerPreconditioner P(g.full_size, g.ess_tdof_list,
                                      g.full_sizes_1d, g.free_dofs_1d,
                                      g.tensor_to_tdof, fd);

      const DenseMatrix Kx = Tridiag(g.nx, real_t(2.0), real_t(-1.0));
      const DenseMatrix Ky = Tridiag(g.ny, real_t(2.0), real_t(-1.0));
      DenseMatrix Ix(g.nx), Iy(g.ny);
      Ix = real_t(0.0);
      Iy = real_t(0.0);
      for (int i = 0; i < g.nx; i++) { Ix(i, i) = real_t(1.0); }
      for (int i = 0; i < g.ny; i++) { Iy(i, i) = real_t(1.0); }
      const DenseMatrix S = KroneckerSum(Kx, Ix, Ky, Iy, g.alpha, g.beta);

      const Vector x = MakeTestVector(g.full_size);
      Vector y(g.full_size);
      y = real_t(999.0);
      P.Mult(x, y);

      const Vector x_free = GatherFree(g, x);
      const Vector y_free = GatherFree(g, y);
      Vector r(g.n_free);
      S.Mult(y_free, r);
      r -= x_free;

      const real_t tol = real_t(1000) * std::numeric_limits<real_t>::epsilon();
      REQUIRE(x_free.Normlinf() > real_t(0.0));
      REQUIRE(r.Normlinf() <= tol * x_free.Normlinf());
   }
}

#ifdef MFEM_USE_LAPACK

TEST_CASE("KroneckerPreconditioner with LAPACK FastDiag constructor",
          "[Linalg][Kronecker][KroneckerPreconditioner]")
{
   using namespace kronecker_preconditioner_test;

   SECTION("One dimension")
   {
      CheckGridLapack(MakeGrid({6}, {{1, 2, 3, 4}}));
   }

   SECTION("Two dimensions, interior DoFs are free")
   {
      CheckGridLapack(MakeGrid({5, 4}, {{1, 2, 3}, {1, 2}}));
   }

   SECTION("Three dimensions, interior DoFs are free")
   {
      CheckGridLapack(MakeGrid({4, 3, 5}, {{1, 2}, {1}, {1, 2, 3}}));
   }

   SECTION("All DoFs are free")
   {
      CheckGridLapack(MakeGrid({3, 4}, {{0, 1, 2}, {0, 1, 2, 3}}));
   }

   SECTION("Free DoFs in a different order than the grid")
   {
      CheckGridLapack(MakeGrid({5, 4}, {{3, 1, 2}, {2, 1}}));
   }

   SECTION("Different numbers of free DoFs per direction")
   {
      CheckGridLapack(MakeGrid({7, 3}, {{1, 2, 3, 4, 5}, {1}}));
   }

   SECTION("Matrix and eigendecomposition constructors agree and invert S")
   {
      const Grid g = MakeGrid({5, 4}, {{1, 2, 3}, {1, 2}});
      const DenseMatrix Kx = Tridiag(g.nx, real_t(2.0), real_t(-1.0));
      const DenseMatrix Mx = Tridiag(g.nx, real_t(4.0) / real_t(6.0),
                                     real_t(1.0) / real_t(6.0));
      const DenseMatrix Ky = Tridiag(g.ny, real_t(3.0), real_t(-1.0));
      const DenseMatrix My = Tridiag(g.ny, real_t(4.0) / real_t(6.0),
                                     real_t(1.0) / real_t(6.0));

      const FastDiagonalizationSolver fd_mat(
         Kx, Mx, Ky, My, g.alpha, g.beta, IdentityMap(g.n_free), g.n_free);

      DenseMatrix Qx, Qy;
      Vector lx, ly;
      DenseMatrix Kxc(Kx), Mxc(Mx), Kyc(Ky), Myc(My);
      Kxc.Eigensystem(Mxc, lx, Qx);
      Kyc.Eigensystem(Myc, ly, Qy);
      const FastDiagonalizationSolver fd_eig(
         Qx, lx, Qy, ly, g.alpha, g.beta, IdentityMap(g.n_free), g.n_free);

      const KroneckerPreconditioner P_mat(g.full_size, g.ess_tdof_list,
                                          g.full_sizes_1d, g.free_dofs_1d,
                                          g.tensor_to_tdof, fd_mat);
      const KroneckerPreconditioner P_eig(g.full_size, g.ess_tdof_list,
                                          g.full_sizes_1d, g.free_dofs_1d,
                                          g.tensor_to_tdof, fd_eig);

      const Vector x = MakeTestVector(g.full_size);
      Vector y_mat(g.full_size), y_eig(g.full_size);
      y_mat = real_t(999.0);
      y_eig = real_t(-999.0);
      P_mat.Mult(x, y_mat);
      P_eig.Mult(x, y_eig);

      const real_t tol = real_t(1000) * std::numeric_limits<real_t>::epsilon();
      REQUIRE(y_eig.Normlinf() > real_t(0.0));
      REQUIRE(MaxAbsDifference(y_mat, y_eig) <= tol * y_eig.Normlinf());

      // Independent oracle: S * y_free == x_free.
      const DenseMatrix S = KroneckerSum(Kx, Mx, Ky, My, g.alpha, g.beta);
      const Vector x_free = GatherFree(g, x);
      const Vector y_free = GatherFree(g, y_mat);
      Vector r(g.n_free);
      S.Mult(y_free, r);
      r -= x_free;
      REQUIRE(x_free.Normlinf() > real_t(0.0));
      REQUIRE(r.Normlinf() <= tol * x_free.Normlinf());
   }
}

#endif // MFEM_USE_LAPACK

TEST_CASE("KroneckerPreconditioner SetOperator and invalid arguments",
          "[Linalg][Kronecker][KroneckerPreconditioner]")
{
   using namespace kronecker_preconditioner_test;

   const Grid g = MakeGrid({5, 4}, {{1, 2, 3}, {1, 2}});
   const FastDiagonalizationSolver fd(g.Qx, g.lx, g.Qy, g.ly,
                                      g.alpha, g.beta,
                                      IdentityMap(g.n_free), g.n_free);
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
      const FastDiagonalizationSolver other_fd(
         other.Qx, other.lx, other.Qy, other.ly,
         other.alpha, other.beta, IdentityMap(other.n_free), other.n_free);
      REQUIRE_THROWS(KroneckerPreconditioner(
                        g.full_size, g.ess_tdof_list, g.full_sizes_1d,
                        g.free_dofs_1d, g.tensor_to_tdof, other_fd));
   }
#endif
}

} // namespace mfem
