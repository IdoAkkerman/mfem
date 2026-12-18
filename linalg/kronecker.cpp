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

#include "kronecker.hpp"
#include "bandmatrix.hpp"
#include "densemat.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>

namespace mfem
{

namespace
{

// Contract D (or D^T) along the middle axis of a column-major 3D tensor
// x(n_inner, in_dim, n_outer) -> y(n_inner, out_dim, n_outer).
template <typename T>
void ContractMode(const Vector &x,
                  const T &D,
                  Vector &y,
                  const int n_inner,
                  const int n_outer,
                  const bool transpose)
{
   const int in_dim = transpose ? D.Height() : D.Width();
   const int out_dim = transpose ? D.Width() : D.Height();
   MFEM_ASSERT(n_inner > 0 && n_outer > 0 && in_dim > 0 && out_dim > 0,
               "ContractMode dimensions must be greater than zero.");
   MFEM_ASSERT(x.Size() == n_inner * in_dim * n_outer,
               "ContractMode input size mismatch.");
   MFEM_ASSERT(y.Size() == n_inner * out_dim * n_outer,
               "ContractMode output size mismatch.");

   if (n_inner == 1)
   {
      // Tensor is a 2D matrix (in_dim x n_outer): compute Y = op(D) * X.
      const DenseMatrix X(const_cast<real_t *>(x.HostRead()), in_dim, n_outer);
      DenseMatrix Y(y.HostWrite(), out_dim, n_outer);
      if (transpose) { MultAtB(D, X, Y); }
      else { Mult(D, X, Y); }
      return;
   }

   // Each slice l is an (n_inner x in_dim) matrix; contracting the middle axis
   // computes Y(l) = X(l) * op(D)^T, i.e. X(l) * D^T or X(l) * D.
   DenseTensor X, Y;
   X.UseExternalData(const_cast<real_t *>(x.HostRead()),
                     n_inner, in_dim, n_outer);
   Y.UseExternalData(y.HostWrite(), n_inner, out_dim, n_outer);
   for (int l = 0; l < n_outer; ++l)
   {
      if (transpose) { Mult(X(l), D, Y(l)); }
      else { MultABt(X(l), D, Y(l)); }
   }
}

// Dispatch ContractMode to the concrete matrix type of op.
void ApplyModeProduct(const Operator &op,
                      const Vector &x,
                      Vector &y,
                      const int n_inner,
                      const int n_outer,
                      const bool transpose)
{
   if (const DenseMatrix *D = dynamic_cast<const DenseMatrix *>(&op))
   {
      D->HostRead();
      ContractMode(x, *D, y, n_inner, n_outer, transpose);
      return;
   }
   if (const BandMatrix *B = dynamic_cast<const BandMatrix *>(&op))
   {
      B->HostRead();
      ContractMode(x, *B, y, n_inner, n_outer, transpose);
      return;
   }
   MFEM_ABORT("Unsupported Kronecker factor type; "
              "expected DenseMatrix or BandMatrix.");
}

// Compute the product of factor heights or widths with overflow checking.
int CheckedDimensionProduct(const Array<const Operator *> &factors,
                            const bool use_height)
{
   const int max_int = std::numeric_limits<int>::max();
   int acc = 1;
   for (int k = 0; k < factors.Size(); ++k)
   {
      const int dim = use_height ? factors[k]->Height() : factors[k]->Width();
      MFEM_ASSERT(dim > 0, "Factor dimension must be greater than zero.");
      MFEM_VERIFY(acc <= max_int / dim,
                  "Integer overflow when calculating Kronecker dimension.");
      acc *= dim;
   }
   return acc;
}

// Build a Smith's-rule contraction plan: contract shrinking modes first and
// expanding modes last so every intermediate tensor fits in max(height, width).
void BuildPlan(const Array<const Operator *> &factors,
               const bool transpose,
               Array<int> &mode,
               Array<int> &outer,
               Array<int> &inner)
{
   const int num_factors = factors.Size();
   Array<int> order(num_factors);
   Array<double> scores(num_factors);
   Array<int> cur_dim(num_factors);

   for (int k = 0; k < num_factors; ++k)
   {
      const int h = factors[k]->Height();
      const int w = factors[k]->Width();
      const int in_dim = transpose ? h : w;
      const int out_dim = transpose ? w : h;
      const double cost = static_cast<double>(h) * static_cast<double>(w);
      order[k] = k;
      cur_dim[k] = in_dim;
      scores[k] = static_cast<double>(in_dim - out_dim) / cost;
   }

   order.Sort([&](const int a, const int b)
   {
      return (scores[a] != scores[b]) ? (scores[a] > scores[b]) : (a < b);
   });

   mode.SetSize(num_factors);
   outer.SetSize(num_factors);
   inner.SetSize(num_factors);
   for (int s = 0; s < num_factors; ++s)
   {
      const int m = order[s];
      int out_sz = 1;
      for (int k = 0; k < m; ++k) { out_sz *= cur_dim[k]; }
      int in_sz = 1;
      for (int k = m + 1; k < num_factors; ++k) { in_sz *= cur_dim[k]; }

      mode[s] = m;
      outer[s] = out_sz;
      inner[s] = in_sz;
      cur_dim[m] = transpose ? factors[m]->Width() : factors[m]->Height();
   }
}

} // namespace

KroneckerProductOperator::KroneckerProductOperator(
   std::initializer_list<const Operator *> factor_list)
{
   MFEM_VERIFY(factor_list.size() <=
               static_cast<size_t>(std::numeric_limits<int>::max()),
               "KroneckerProductOperator factor count exceeds int limit.");
   factors.SetSize(static_cast<int>(factor_list.size()));
   int i = 0;
   for (const Operator *op : factor_list)
   {
      factors[i++] = op;
   }
   Init();
}

KroneckerProductOperator::KroneckerProductOperator(
   const Array<const Operator *> &factor_list)
   : factors(factor_list)
{
   Init();
}

KroneckerProductOperator::KroneckerProductOperator(
   const Array<const DenseMatrix *> &matrices)
{
   const int n = matrices.Size();
   factors.SetSize(n);
   for (int i = 0; i < n; ++i)
   {
      factors[i] = matrices[i];
   }
   Init();
}

KroneckerProductOperator::KroneckerProductOperator(
   const Array<const BandMatrix *> &matrices)
{
   const int n = matrices.Size();
   factors.SetSize(n);
   for (int i = 0; i < n; ++i)
   {
      factors[i] = matrices[i];
   }
   Init();
}

KroneckerProductOperator::KroneckerProductOperator(
   const KroneckerProductOperator &other)
   : Operator(other.height, other.width),
     factors(other.factors),
     fwd_mode(other.fwd_mode),
     fwd_outer(other.fwd_outer),
     fwd_inner(other.fwd_inner),
     trans_mode(other.trans_mode),
     trans_outer(other.trans_outer),
     trans_inner(other.trans_inner)
{
#ifndef MFEM_THREAD_SAFE
   InitScratch();
#endif
}

KroneckerProductOperator &KroneckerProductOperator::operator=(
   const KroneckerProductOperator &other)
{
   if (this != &other)
   {
      height = other.height;
      width = other.width;
      factors = other.factors;
      fwd_mode = other.fwd_mode;
      fwd_outer = other.fwd_outer;
      fwd_inner = other.fwd_inner;
      trans_mode = other.trans_mode;
      trans_outer = other.trans_outer;
      trans_inner = other.trans_inner;
#ifndef MFEM_THREAD_SAFE
      InitScratch();
#endif
   }
   return *this;
}

KroneckerProductOperator::KroneckerProductOperator(
   KroneckerProductOperator &&other) noexcept
   : Operator(other.height, other.width)
{
   factors.Swap(other.factors);
   fwd_mode.Swap(other.fwd_mode);
   fwd_outer.Swap(other.fwd_outer);
   fwd_inner.Swap(other.fwd_inner);
   trans_mode.Swap(other.trans_mode);
   trans_outer.Swap(other.trans_outer);
   trans_inner.Swap(other.trans_inner);
#ifndef MFEM_THREAD_SAFE
   X.Swap(other.X);
   Out.Swap(other.Out);
#endif
   other.height = 0;
   other.width = 0;
}

KroneckerProductOperator &KroneckerProductOperator::operator=(
   KroneckerProductOperator &&other) noexcept
{
   if (this != &other)
   {
      height = other.height;
      width = other.width;

      factors.DeleteAll();
      fwd_mode.DeleteAll();
      fwd_outer.DeleteAll();
      fwd_inner.DeleteAll();
      trans_mode.DeleteAll();
      trans_outer.DeleteAll();
      trans_inner.DeleteAll();

      factors.Swap(other.factors);
      fwd_mode.Swap(other.fwd_mode);
      fwd_outer.Swap(other.fwd_outer);
      fwd_inner.Swap(other.fwd_inner);
      trans_mode.Swap(other.trans_mode);
      trans_outer.Swap(other.trans_outer);
      trans_inner.Swap(other.trans_inner);
#ifndef MFEM_THREAD_SAFE
      X.Destroy();
      Out.Destroy();
      X.Swap(other.X);
      Out.Swap(other.Out);
#endif
      other.height = 0;
      other.width = 0;
   }
   return *this;
}

void KroneckerProductOperator::Init()
{
   const int num_factors = factors.Size();
   MFEM_VERIFY(num_factors > 0,
               "KroneckerProductOperator requires at least one factor.");
   for (int k = 0; k < num_factors; ++k)
   {
      const Operator *op = factors[k];
      MFEM_VERIFY(op != nullptr,
                  "KroneckerProductOperator received a null factor.");
      MFEM_VERIFY(dynamic_cast<const DenseMatrix *>(op) != nullptr ||
                  dynamic_cast<const BandMatrix *>(op) != nullptr,
                  "KroneckerProductOperator factors must be "
                  "DenseMatrix or BandMatrix.");
      MFEM_VERIFY(op->Height() > 0 && op->Width() > 0,
                  "Kronecker factor dimensions must be greater than zero.");
   }

   height = CheckedDimensionProduct(factors, true);
   width = CheckedDimensionProduct(factors, false);

   BuildPlan(factors, false, fwd_mode, fwd_outer, fwd_inner);
   BuildPlan(factors, true, trans_mode, trans_outer, trans_inner);

#ifndef MFEM_THREAD_SAFE
   InitScratch();
#endif
}

#ifndef MFEM_THREAD_SAFE
void KroneckerProductOperator::InitScratch()
{
   // Because shrinking modes run before expanding modes, every intermediate
   // tensor fits within max(height, width).
   const int scratch_size = std::max(height, width);
   X.SetSize(scratch_size);
   Out.SetSize(scratch_size);
   X.UseDevice(false);
   Out.UseDevice(false);
}
#endif

void KroneckerProductOperator::MultImpl(const Vector &x,
                                        Vector &y,
                                        bool transpose) const
{
   const int in_size = transpose ? height : width;
   const int out_size = transpose ? width : height;
   MFEM_VERIFY(in_size > 0 && out_size > 0,
               "KroneckerProductOperator has invalid zero dimensions.");
   MFEM_VERIFY(x.Size() == in_size, "Input vector size mismatch.");
   MFEM_VERIFY(y.Size() == out_size, "Output vector size mismatch.");

#ifdef MFEM_THREAD_SAFE
   const int scratch_size = std::max(height, width);
   Vector X(scratch_size);
   Vector Out(scratch_size);
   X.UseDevice(false);
   Out.UseDevice(false);
#endif

   const Array<int> &mode = transpose ? trans_mode : fwd_mode;
   const Array<int> &outer = transpose ? trans_outer : fwd_outer;
   const Array<int> &inner = transpose ? trans_inner : fwd_inner;

   X.SetSize(in_size);
   X = x.HostRead();

   const int num_factors = factors.Size();
   for (int s = 0; s < num_factors; ++s)
   {
      const Operator *op = factors[mode[s]];
      const int out_dim = transpose ? op->Width() : op->Height();
      const int next_size = outer[s] * out_dim * inner[s];
      MFEM_ASSERT(next_size <= std::max(height, width),
                  "Intermediate tensor size exceeds scratch capacity.");
      Out.SetSize(next_size);
      ApplyModeProduct(*op, X, Out, inner[s], outer[s], transpose);
      X.Swap(Out);
   }

   MFEM_ASSERT(X.Size() == out_size,
               "Unexpected output size after Kronecker contractions.");
   y = X.HostRead();
}

void KroneckerProductOperator::Mult(const Vector &x, Vector &y) const
{
   MultImpl(x, y, false);
}

void KroneckerProductOperator::MultTranspose(const Vector &x, Vector &y) const
{
   MultImpl(x, y, true);
}

} // namespace mfem
