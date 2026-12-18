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

#ifndef MFEM_KRONECKER
#define MFEM_KRONECKER

#include "../general/error.hpp"
#include "bandmatrix.hpp"
#include "densemat.hpp"
#include "operator.hpp"

#include <cstddef>
#include <numeric>
#include <type_traits>
#include <vector>

namespace mfem
{

class KroneckerProductOperator : public Operator
{
   std::vector<const Operator *> factors;
   mutable std::vector<bool> is_contracted;

   mutable Vector X;
   mutable Vector Out;

   template<typename T>
   size_t AccumulateFactors(T accumulator) const
   {
      return std::accumulate(factors.begin(), factors.end(), size_t{1}, accumulator);
   }
   size_t MaxIntermediateTensorSize() const;

protected:
   void TensorModeProduct(const Vector &X,
                          const Operator &D,
                          Vector &Out,
                          const size_t outer_size,
                          const size_t inner_size,
                          const bool transpose = false) const;

   void MultImpl(const Vector &x, Vector &y, const bool transpose) const;
public:
   template <typename... T,
             std::enable_if_t<(sizeof...(T) > 0)
             && ((std::is_lvalue_reference_v<T> &&
                  (std::is_same_v<DenseMatrix, std::decay_t<T>> ||
                   std::is_same_v<BandMatrix, std::decay_t<T>>))
                 && ...), int> = 0>
                                 explicit KroneckerProductOperator(T &&...matrices):
                                    factors{&matrices...},
                                    is_contracted(sizeof...(matrices), false),
                                    X(MaxIntermediateTensorSize()),
                                    Out(MaxIntermediateTensorSize())
   {
      height = std::accumulate(factors.begin(), factors.end(),
                               size_t(1), [](const size_t acc, const auto &m)
      {
         size_t res = acc * m->Height();
         MFEM_ASSERT(res >= acc &&
                     res <= static_cast<size_t>(std::numeric_limits<int>::max()),
                     "Integer overflow when calculating operator height.");
         return res;
      });
      width = std::accumulate(factors.begin(), factors.end(),
                              size_t(1), [](const size_t acc, const auto &m)
      {
         size_t res = acc * m->Width();
         MFEM_ASSERT(res >= acc &&
                     res <= static_cast<size_t>(std::numeric_limits<int>::max()),
                     "Integer overflow when calculating operator width.");
         return res;
      });
   }

   /// Calculates action of Kronecker matrix-vector product. Not thread-safe.
   void Mult(const Vector &x, Vector &y) const override;
   /// Calculates action of Kronecker matrix transpose-vector product. Not thread-safe.
   void MultTranspose(const Vector &x, Vector &y) const override;
};
} // namespace mfem

#endif // MFEM_KRONECKER
