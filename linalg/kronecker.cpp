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

#include "../config/config.hpp"
#include "../general/error.hpp"
#include "densemat.hpp"
#include "lapack.hpp"
#include "kronecker.hpp"

#include <algorithm>
#include <limits>

namespace mfem
{

namespace
{

void TensorModeProductImpl(const Vector &X,
                           const DenseMatrix &D,
                           Vector &Out,
                           const size_t outer_size,
                           const size_t inner_size,
                           const bool transpose)
{
   const size_t mode_height = static_cast<size_t>(D.Height());
   const size_t mode_width = static_cast<size_t>(D.Width());
   const size_t out_dim = transpose ? mode_width : mode_height;
   const size_t in_dim = transpose ? mode_height : mode_width;
   if (outer_size == 0 || inner_size == 0 || out_dim == 0)
   {
      return;
   }

   const real_t *x_ptr = X.HostRead();
   const real_t *d_ptr = D.HostRead();
   real_t *out_ptr = Out.HostWrite();

   if (in_dim == 0)
   {
      std::fill_n(out_ptr, outer_size * out_dim * inner_size, real_t(0));
      return;
   }

#ifdef MFEM_USE_LAPACK
   const size_t max_int =
      static_cast<size_t>(std::numeric_limits<int>::max());
   MFEM_VERIFY(outer_size <= max_int && inner_size <= max_int,
               "Tensor dimensions exceed BLAS int capacity.");

   char no_trans_op = 'N';
   real_t product_scale = real_t(1);
   real_t existing_output_scale = real_t(0);
   real_t *d_matrix = const_cast<real_t *>(d_ptr);
   int contracted_dim = static_cast<int>(in_dim);
   int d_col_stride = static_cast<int>(mode_height);

   if (inner_size == 1)
   {
      // Out(out_dim x outer_size) = op(D)(out_dim x in_dim)
      //                           * X(in_dim x outer_size)
      char d_trans_op = transpose ? 'T' : 'N';
      int out_rows = static_cast<int>(out_dim);
      int out_cols = static_cast<int>(outer_size);
      int x_col_stride = contracted_dim;
      int out_col_stride = out_rows;
      real_t *x_matrix = const_cast<real_t *>(x_ptr);

      MFEM_LAPACK_PREFIX(gemm_)(
         &d_trans_op, &no_trans_op,
         &out_rows, &out_cols, &contracted_dim,
         &product_scale,
         d_matrix, &d_col_stride,
         x_matrix, &x_col_stride,
         &existing_output_scale,
         out_ptr, &out_col_stride);
   }
   else
   {
      // For each outer slice l:
      // Out_l(inner_size x out_dim) = X_l(inner_size x in_dim)
      //                             * op(D)(out_dim x in_dim)^T
      char d_trans_op = transpose ? 'N' : 'T';
      int out_rows = static_cast<int>(inner_size);
      int out_cols = static_cast<int>(out_dim);
      int x_col_stride = out_rows;
      int out_col_stride = out_rows;
      const size_t x_slice_size = inner_size * in_dim;
      const size_t out_slice_size = inner_size * out_dim;

      for (size_t l = 0; l < outer_size; ++l)
      {
         real_t *x_slice = const_cast<real_t *>(x_ptr + l * x_slice_size);
         real_t *out_slice = out_ptr + l * out_slice_size;

         MFEM_LAPACK_PREFIX(gemm_)(
            &no_trans_op, &d_trans_op,
            &out_rows, &out_cols, &contracted_dim,
            &product_scale,
            x_slice, &x_col_stride,
            d_matrix, &d_col_stride,
            &existing_output_scale,
            out_slice, &out_col_stride);
      }
   }
#else
   for (size_t l = 0; l < outer_size; ++l)
   {
      const real_t *xl = x_ptr + l * inner_size * in_dim;
      real_t *outl = out_ptr + l * inner_size * out_dim;
      for (size_t r = 0; r < inner_size; ++r)
      {
         for (size_t m = 0; m < out_dim; ++m)
         {
            real_t acc{0};
            const real_t *d_start =
               transpose ? (d_ptr + mode_height * m) : (d_ptr + m);
            const size_t d_step = transpose ? 1 : mode_height;
            for (size_t n = 0; n < in_dim; ++n)
            {
               acc += d_start[n * d_step] * xl[r + inner_size * n];
            }
            outl[r + inner_size * m] = acc;
         }
      }
   }
#endif
}

void TensorModeProductImpl(const Vector &X,
                           const BandMatrix &D,
                           Vector &Out,
                           const size_t outer_size,
                           const size_t inner_size,
                           const bool transpose)
{
   MFEM_VERIFY(D.GetBandWidth() >= 0,
               "BandMatrix must have non-negative bandwidth.");
   const size_t mode_height = static_cast<size_t>(D.Height());
   const size_t mode_width = static_cast<size_t>(D.Width());
   const size_t mode_bandwidth = static_cast<size_t>(D.GetBandWidth());
   const size_t out_dim = transpose ? mode_width : mode_height;
   const size_t in_dim = transpose ? mode_height : mode_width;
   if (outer_size == 0 || inner_size == 0 || out_dim == 0)
   {
      return;
   }

   const real_t *x_ptr = X.HostRead();
   const real_t *d_ptr = D.HostRead();
   real_t *out_ptr = Out.HostWrite();

   if (in_dim == 0)
   {
      std::fill_n(out_ptr, outer_size * out_dim * inner_size, real_t(0));
      return;
   }

   const size_t band_stride = 2 * mode_bandwidth + 1;

#ifdef MFEM_USE_LAPACK
   const size_t max_int =
      static_cast<size_t>(std::numeric_limits<int>::max());
   MFEM_VERIFY(outer_size <= max_int && inner_size <= max_int &&
               mode_bandwidth <= max_int / 2,
               "Tensor dimensions exceed BLAS int capacity.");

   char no_trans_op = 'N';
   char trans_op = 'T';
   real_t product_scale = real_t(1);
   real_t existing_output_scale = real_t(0);
   int unit_stride = 1;
   // Along a row of D, band entries are contiguous (stride 1).
   // Along a column of D (row of D^T), D(n, m) sits at
   // n * band_stride + (m + b - n) = n * (band_stride - 1) + m + b.
   int d_band_inc =
      (transpose && mode_bandwidth > 0)
      ? static_cast<int>(band_stride - 1)
      : 1;

   if (inner_size == 1)
   {
      // Each row m of op(D) has active band entries d_band_vec of length
      // active_band_len (stride d_band_inc). Viewing X as
      // (in_dim x outer_size), rows n_begin..n_end-1 form an
      // (active_band_len x num_outer_slices) submatrix with column stride
      // in_dim, so: Out(m, :) = x_band_rows^T * d_band_vec
      int num_outer_slices = static_cast<int>(outer_size);
      int x_col_stride = static_cast<int>(in_dim);
      int out_row_stride = static_cast<int>(out_dim);

      for (size_t m = 0; m < out_dim; ++m)
      {
         const size_t n_begin =
            (m > mode_bandwidth) ? (m - mode_bandwidth) : 0;
         const size_t n_end =
            (mode_bandwidth < in_dim && m < in_dim - mode_bandwidth)
            ? (m + mode_bandwidth + 1)
            : in_dim;
         if (n_begin >= n_end)
         {
            for (size_t l = 0; l < outer_size; ++l)
            {
               out_ptr[m + l * out_dim] = real_t(0);
            }
            continue;
         }

         int active_band_len = static_cast<int>(n_end - n_begin);
         real_t *x_band_rows = const_cast<real_t *>(x_ptr + n_begin);
         const size_t d_offset =
            transpose
            ? (n_begin * band_stride + ((m + mode_bandwidth) - n_begin))
            : (m * band_stride + ((n_begin + mode_bandwidth) - m));
         real_t *d_band_vec = const_cast<real_t *>(d_ptr + d_offset);
         real_t *out_row = out_ptr + m;

         MFEM_LAPACK_PREFIX(gemv_)(
            &trans_op,
            &active_band_len, &num_outer_slices,
            &product_scale,
            x_band_rows, &x_col_stride,
            d_band_vec, &d_band_inc,
            &existing_output_scale,
            out_row, &out_row_stride);
      }
   }
   else
   {
      // For each outer slice l and row m of op(D), columns n_begin..n_end-1
      // of X_l form a contiguous (inner_len x active_band_len) submatrix
      // with column stride inner_len, so:
      // Out_l(:, m) = x_band_cols * d_band_vec
      int inner_len = static_cast<int>(inner_size);
      int x_col_stride = inner_len;
      const size_t x_slice_size = inner_size * in_dim;
      const size_t out_slice_size = inner_size * out_dim;

      for (size_t l = 0; l < outer_size; ++l)
      {
         const real_t *x_slice = x_ptr + l * x_slice_size;
         real_t *out_slice = out_ptr + l * out_slice_size;

         for (size_t m = 0; m < out_dim; ++m)
         {
            const size_t n_begin =
               (m > mode_bandwidth) ? (m - mode_bandwidth) : 0;
            const size_t n_end =
               (mode_bandwidth < in_dim && m < in_dim - mode_bandwidth)
               ? (m + mode_bandwidth + 1)
               : in_dim;
            real_t *out_col = out_slice + m * inner_size;
            if (n_begin >= n_end)
            {
               std::fill_n(out_col, inner_size, real_t(0));
               continue;
            }

            int active_band_len = static_cast<int>(n_end - n_begin);
            real_t *x_band_cols =
               const_cast<real_t *>(x_slice + n_begin * inner_size);
            const size_t d_offset =
               transpose
               ? (n_begin * band_stride + ((m + mode_bandwidth) - n_begin))
               : (m * band_stride + ((n_begin + mode_bandwidth) - m));
            real_t *d_band_vec = const_cast<real_t *>(d_ptr + d_offset);

            MFEM_LAPACK_PREFIX(gemv_)(
               &no_trans_op,
               &inner_len, &active_band_len,
               &product_scale,
               x_band_cols, &x_col_stride,
               d_band_vec, &d_band_inc,
               &existing_output_scale,
               out_col, &unit_stride);
         }
      }
   }
#else
   for (size_t l = 0; l < outer_size; ++l)
   {
      const real_t *xl = x_ptr + l * inner_size * in_dim;
      real_t *outl = out_ptr + l * inner_size * out_dim;
      for (size_t r = 0; r < inner_size; ++r)
      {
         for (size_t m = 0; m < out_dim; ++m)
         {
            real_t acc{0};
            const size_t n_begin =
               (m > mode_bandwidth) ? (m - mode_bandwidth) : 0;
            const size_t n_end =
               (mode_bandwidth < in_dim && m < in_dim - mode_bandwidth)
               ? (m + mode_bandwidth + 1)
               : in_dim;
            if (n_begin < n_end)
            {
               const size_t d_offset =
                  transpose
                  ? (n_begin * band_stride + ((m + mode_bandwidth) - n_begin))
                  : (m * band_stride + ((n_begin + mode_bandwidth) - m));
               const real_t *d_band = d_ptr + d_offset;
               const size_t d_step = transpose ? (band_stride - 1) : 1;
               for (size_t n = n_begin; n < n_end; ++n)
               {
                  acc += d_band[(n - n_begin) * d_step] *
                         xl[r + inner_size * n];
               }
            }
            outl[r + inner_size * m] = acc;
         }
      }
   }
#endif
}

} // namespace

void KroneckerProductOperator::TensorModeProduct(const Vector &X,
                                                 const Operator &D,
                                                 Vector &Out,
                                                 const size_t outer_size,
                                                 const size_t inner_size,
                                                 const bool transpose) const
{
   if (const DenseMatrix *D_dense = dynamic_cast<const DenseMatrix *>(&D))
   {
      TensorModeProductImpl(
         X, *D_dense, Out, outer_size, inner_size, transpose);
   }
   else if (const BandMatrix *D_band = dynamic_cast<const BandMatrix *>(&D))
   {
      TensorModeProductImpl(
         X, *D_band, Out, outer_size, inner_size, transpose);
   }
   else
   {
      MFEM_ABORT("Unsupported operator type.");
   }
}

void KroneckerProductOperator::MultImpl(const Vector &x,
                                        Vector &y,
                                        const bool transpose) const
{
   const int in_size = transpose ? height : width;
   const int out_size = transpose ? width : height;
   MFEM_ASSERT(x.Size() == in_size, "Input vector size mismatch.");
   MFEM_ASSERT(y.Size() == out_size, "Output vector size mismatch.");
   is_contracted.assign(factors.size(), false);
   auto index_accumulator = [&](const size_t begin, const size_t end)
   {
      size_t acc{1};
      for (size_t i = begin; i < end; ++i)
      {
         const bool use_height = (is_contracted[i] != transpose);
         acc *= use_height ? factors[i]->Height() : factors[i]->Width();
      }
      return acc;
   };

   X.SetVector(x, 0);

   for (size_t mode{0}; mode < factors.size(); ++mode)
   {
      const size_t outer_size = index_accumulator(0, mode);
      const size_t inner_size = index_accumulator(mode + 1, factors.size());
      TensorModeProduct(
         X, *factors[mode], Out, outer_size, inner_size, transpose);
      // Set X to X'
      X.Swap(Out);
      is_contracted[mode] = true;
   }

   std::copy_n(X.HostRead(), out_size, y.HostWrite());
}

void KroneckerProductOperator::Mult(const Vector &x, Vector &y) const
{
   MultImpl(x, y, false);
}

void KroneckerProductOperator::MultTranspose(const Vector &x, Vector &y) const
{
   MultImpl(x, y, true);
}

size_t KroneckerProductOperator::MaxIntermediateTensorSize() const
{
   return AccumulateFactors([](const size_t &acc, const auto &m)
   {
      const size_t dim =
         static_cast<size_t>(std::max(m->Height(), m->Width()));
      MFEM_VERIFY(
         dim == 0 ||
         acc <= static_cast<size_t>(std::numeric_limits<int>::max()) / dim,
         "Integer overflow when calculating max tensor size.");
      return dim * acc;
   });
}

} // namespace mfem
