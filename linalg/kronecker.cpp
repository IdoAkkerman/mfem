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
#include <utility>

namespace mfem
{

namespace
{

// Apply a single-mode contraction with D (or D^T if transpose is true) to a
// column-major 3D tensor X_data of shape (inner_size, in_dim, outer_size),
// writing the (inner_size, out_dim, outer_size) result into Out_data.
template <typename T>
void TensorModeProduct(const real_t *X_data,
                       const T &D,
                       real_t *Out_data,
                       const int outer_size,
                       const int inner_size,
                       const bool transpose)
{
   const int mode_height = D.Height();
   const int mode_width = D.Width();
   const int out_dim = transpose ? mode_width : mode_height;
   const int in_dim = transpose ? mode_height : mode_width;
   MFEM_VERIFY(outer_size > 0 && inner_size > 0 && in_dim > 0 &&
               out_dim > 0, "outer_size, inner_size, in_dim and out_dim have to be >0.");

   if (inner_size == 1)
   {
      // Out(out_dim x outer_size) = op(D)(out_dim x in_dim)
      //                           * X(in_dim x outer_size)
      const DenseMatrix X_mat(const_cast<real_t *>(X_data),
                              in_dim, outer_size);
      DenseMatrix Out_mat(Out_data, out_dim, outer_size);
      if (transpose) { MultAtB(D, X_mat, Out_mat); }
      else { Mult(D, X_mat, Out_mat); }
   }
   else
   {
      // For each outer slice l:
      // Out_l(inner_size x out_dim) = X_l(inner_size x in_dim)
      //                             * op(D)(out_dim x in_dim)^T
      const size_t in_stride =
         static_cast<size_t>(inner_size) * static_cast<size_t>(in_dim);
      const size_t out_stride =
         static_cast<size_t>(inner_size) * static_cast<size_t>(out_dim);
      for (int l = 0; l < outer_size; ++l)
      {
         const DenseMatrix X_slice(
            const_cast<real_t *>(X_data + static_cast<size_t>(l) * in_stride),
            inner_size, in_dim);
         DenseMatrix Out_slice(
            Out_data + static_cast<size_t>(l) * out_stride,
            inner_size, out_dim);
         if (transpose) { Mult(X_slice, D, Out_slice); }
         else { MultABt(X_slice, D, Out_slice); }
      }
   }
}

// Dispatch TensorModeProduct to the concrete matrix type of factor.
void ApplyModeProduct(const KroneckerProductOperator::Factor &factor,
                      const real_t *X_data,
                      real_t *Out_data,
                      const int outer_size,
                      const int inner_size,
                      const bool transpose)
{
   switch (factor.kind)
   {
      case KroneckerProductOperator::Factor::Kind::Dense:
      {
         const DenseMatrix &D = *static_cast<const DenseMatrix *>(factor.op);
         D.HostRead();
         TensorModeProduct(X_data, D, Out_data,
                           outer_size, inner_size, transpose);
         return;
      }
      case KroneckerProductOperator::Factor::Kind::Band:
      {
         const BandMatrix &B = *static_cast<const BandMatrix *>(factor.op);
         B.HostRead();
         TensorModeProduct(X_data, B, Out_data,
                           outer_size, inner_size, transpose);
         return;
      }
   }
   MFEM_ABORT("Unsupported Kronecker factor kind.");
}

// Estimate single-vector application cost for contraction ordering.
double FactorApplyCost(const KroneckerProductOperator::Factor &factor)
{
   return static_cast<double>(factor.op->Height()) *
          static_cast<double>(factor.op->Width());
}

// Compute the product of factor heights or widths with overflow checking.
int CheckedDimensionProduct(
   const std::vector<KroneckerProductOperator::Factor> &factors,
   const bool use_height)
{
   for (const KroneckerProductOperator::Factor &f : factors)
   {
      const int dim = use_height ? f.op->Height() : f.op->Width();
      if (dim == 0)
      {
         return 0;
      }
   }

   const int max_int = std::numeric_limits<int>::max();
   int acc = 1;
   for (const KroneckerProductOperator::Factor &f : factors)
   {
      const int dim = use_height ? f.op->Height() : f.op->Width();
      MFEM_VERIFY(acc <= max_int / dim,
                  "Integer overflow when calculating Kronecker dimension.");
      acc *= dim;
   }
   return acc;
}

} // namespace

KroneckerProductOperator::Factor::Factor(const DenseMatrix *A)
   : op(A), kind(Kind::Dense)
{
   MFEM_VERIFY(A != nullptr, "Kronecker factor DenseMatrix must be non-null.");
}

KroneckerProductOperator::Factor::Factor(const BandMatrix *A)
   : op(A), kind(Kind::Band)
{
   MFEM_VERIFY(A != nullptr, "Kronecker factor BandMatrix must be non-null.");
}

KroneckerProductOperator::KroneckerProductOperator(
   std::initializer_list<Factor> factor_list)
   : factors(factor_list.begin(), factor_list.end())
{
   Init();
}

KroneckerProductOperator::KroneckerProductOperator(
   const Array<Factor> &factor_list)
{
   const int n = factor_list.Size();
   factors.reserve(static_cast<size_t>(n));
   for (int i = 0; i < n; ++i)
   {
      factors.push_back(factor_list[i]);
   }
   Init();
}

KroneckerProductOperator::KroneckerProductOperator(
   const Array<const DenseMatrix *> &matrices)
{
   const int n = matrices.Size();
   factors.reserve(static_cast<size_t>(n));
   for (int i = 0; i < n; ++i)
   {
      factors.emplace_back(matrices[i]);
   }
   Init();
}

KroneckerProductOperator::KroneckerProductOperator(
   const Array<const BandMatrix *> &matrices)
{
   const int n = matrices.Size();
   factors.reserve(static_cast<size_t>(n));
   for (int i = 0; i < n; ++i)
   {
      factors.emplace_back(matrices[i]);
   }
   Init();
}

KroneckerProductOperator::KroneckerProductOperator(
   const KroneckerProductOperator &other)
   : Operator(other.height, other.width),
     factors(other.factors),
     fwd_plan(other.fwd_plan),
     trans_plan(other.trans_plan)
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
      fwd_plan = other.fwd_plan;
      trans_plan = other.trans_plan;
#ifndef MFEM_THREAD_SAFE
      InitScratch();
#endif
   }
   return *this;
}

KroneckerProductOperator::KroneckerProductOperator(
   KroneckerProductOperator &&other) noexcept
   : Operator(other.height, other.width),
     factors(std::move(other.factors)),
     fwd_plan(std::move(other.fwd_plan)),
     trans_plan(std::move(other.trans_plan))
#ifndef MFEM_THREAD_SAFE
   , X(std::move(other.X)),
     Out(std::move(other.Out))
#endif
{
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
      factors = std::move(other.factors);
      fwd_plan = std::move(other.fwd_plan);
      trans_plan = std::move(other.trans_plan);
#ifndef MFEM_THREAD_SAFE
      X = std::move(other.X);
      Out = std::move(other.Out);
#endif
      other.height = 0;
      other.width = 0;
   }
   return *this;
}

void KroneckerProductOperator::Init()
{
   const size_t num_factors = factors.size();
   MFEM_VERIFY(num_factors > 0,
               "KroneckerProductOperator requires at least one factor.");
   MFEM_VERIFY(num_factors <=
               static_cast<size_t>(std::numeric_limits<int>::max()),
               "KroneckerProductOperator factor count exceeds int limit.");
   for (const Factor &f : factors)
   {
      MFEM_VERIFY(f.op != nullptr,
                  "KroneckerProductOperator received a null factor.");
      MFEM_VERIFY(f.op->Height() >= 0 && f.op->Width() >= 0,
                  "Kronecker factor dimensions must be non-negative.");
   }

   height = CheckedDimensionProduct(factors, true);
   width = CheckedDimensionProduct(factors, false);

   // Build optimal contraction plans only when all factor dimensions are > 0.
   fwd_plan.clear();
   trans_plan.clear();
   if (height > 0 && width > 0)
   {
      auto build_plan = [&](const bool transpose, std::vector<ModeStep> &plan)
      {
         std::vector<size_t> order(num_factors);
         std::vector<double> scores(num_factors);
         std::vector<int> cur_dim(num_factors);

         for (size_t k = 0; k < num_factors; ++k)
         {
            const int in_dim = transpose ? factors[k].op->Height()
                               : factors[k].op->Width();
            const int out_dim = transpose ? factors[k].op->Width()
                                : factors[k].op->Height();
            order[k] = k;
            cur_dim[k] = in_dim;
            // Smith's rule: contract shrinking modes first, expanding last,
            // keeping intermediate tensor sizes bounded by max(height, width).
            scores[k] = (static_cast<double>(in_dim) -
                         static_cast<double>(out_dim)) /
                        FactorApplyCost(factors[k]);
         }

         std::stable_sort(order.begin(), order.end(),
                          [&](const size_t a, const size_t b)
         {
            return scores[a] > scores[b];
         });

         plan.resize(num_factors);
         for (size_t s = 0; s < num_factors; ++s)
         {
            const size_t m = order[s];
            int outer = 1;
            for (size_t k = 0; k < m; ++k) { outer *= cur_dim[k]; }
            int inner = 1;
            for (size_t k = m + 1; k < num_factors; ++k)
            {
               inner *= cur_dim[k];
            }

            plan[s] = ModeStep{m, outer, inner};
            cur_dim[m] = transpose ? factors[m].op->Width()
                         : factors[m].op->Height();
         }
      };

      build_plan(false, fwd_plan);
      build_plan(true, trans_plan);
   }

#ifndef MFEM_THREAD_SAFE
   InitScratch();
#endif
}

#ifndef MFEM_THREAD_SAFE
void KroneckerProductOperator::InitScratch()
{
   // Because shrinking modes run before expanding modes, every intermediate
   // tensor fits within max(height, width).
   const int scratch_size = (height == 0 || width == 0) ? 0
                            : std::max(height, width);
   X.resize(static_cast<size_t>(scratch_size));
   Out.resize(static_cast<size_t>(scratch_size));
}
#endif

void KroneckerProductOperator::MultImpl(const Vector &x,
                                        Vector &y,
                                        bool transpose) const
{
   const int in_size = transpose ? height : width;
   const int out_size = transpose ? width : height;
   MFEM_VERIFY(x.Size() == in_size, "Input vector size mismatch.");
   MFEM_VERIFY(y.Size() == out_size, "Output vector size mismatch.");
   MFEM_VERIFY(in_size > 0 &&
               out_size > 0, "Input and outpute vector size has to be greater than 0.");

#ifdef MFEM_THREAD_SAFE
   const size_t scratch_size = static_cast<size_t>(std::max(height, width));
   std::vector<real_t> X(scratch_size);
   std::vector<real_t> Out(scratch_size);
#endif

   const std::vector<ModeStep> &plan = transpose ? trans_plan : fwd_plan;
   std::copy_n(x.HostRead(), in_size, X.data());

   for (const ModeStep &step : plan)
   {
      ApplyModeProduct(factors[step.mode], X.data(), Out.data(),
                       step.outer, step.inner, transpose);
      X.swap(Out);
   }

   std::copy_n(X.data(), out_size, y.HostWrite());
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
