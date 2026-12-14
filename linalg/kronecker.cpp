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

#include "../general/error.hpp"
#include "densemat.hpp"
#include "kronecker.hpp"

#include <algorithm>

namespace mfem
{

void KroneckerProductOperator::MultImpl(const Vector &x,
                                        Vector &y,
                                        const bool transpose) const
{
   const int in_size = transpose ? height : width;
   const int out_size = transpose ? width : height;
   MFEM_ASSERT(x.Size() == in_size, "Input vector size mismatch.");
   MFEM_ASSERT(y.Size() == out_size, "Output vector size mismatch.");
   is_contracted.assign(factors.size(), false);
   // Product of current tensor extents over modes [begin, end).
   auto dim_product_in_range = [&](const size_t begin, const size_t end)
   {
      size_t acc{1};
      for (size_t i = begin; i < end; ++i)
      {
         const bool use_height = (is_contracted[i] != transpose);
         acc *= use_height ? GetHeight(i) : GetWidth(i);
      }
      return acc;
   };

   // Load input vector into the leading entries of the scratch buffer.
   X.SetVector(x, 0);

   // Sequentially contract each factor mode from outermost to innermost.
   for (size_t mode{0}; mode < factors.size(); ++mode)
   {
      const size_t outer_size = dim_product_in_range(0, mode);
      const size_t inner_size = dim_product_in_range(mode + 1, factors.size());
      const size_t in_dim = transpose ? GetHeight(mode) : GetWidth(mode);
      const size_t out_dim = transpose ? GetWidth(mode) : GetHeight(mode);
      const DenseMatrix X_mat(X.GetData(), in_dim * outer_size,
                              inner_size);
      DenseMatrix Out_mat(Out.GetData(), out_dim * outer_size,
                          inner_size);
      factors[mode].modeProduct(
         X_mat, *factors[mode].op, Out_mat, outer_size, inner_size, transpose);
      // Swap scratch buffers so X holds the updated tensor for the next mode.
      X.Swap(Out);
      is_contracted[mode] = true;
   }

   // Copy final contracted entries to the output vector.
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
   // Upper bound on intermediate tensor size using max(height, width) per mode.
   return AccumulateFactors([](const size_t &acc, const auto &m)
   {
      const size_t dim =
         static_cast<size_t>(std::max(m.op->Height(), m.op->Width()));
      MFEM_VERIFY(
         dim == 0 ||
         acc <= static_cast<size_t>(std::numeric_limits<int>::max()) / dim,
         "Integer overflow when calculating max tensor size.");
      return dim * acc;
   });
}

} // namespace mfem
