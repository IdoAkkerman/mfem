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

#include "../config/config.hpp"
#include "../general/array.hpp"
#include "../general/error.hpp"
#include "bandmatrix.hpp"
#include "densemat.hpp"
#include "operator.hpp"

#include <algorithm>
#include <array>
#include <bitset>
#include <cstddef>
#include <limits>
#include <numeric>
#include <type_traits>
#include <variant>

namespace mfem
{

class KroneckerProductOperatorBase : public Operator
{
protected:
   using FactorMatrix = std::variant<DenseMatrix, BandMatrix>;

   void TensorModeProduct(const Vector &X, const FactorMatrix &D, Vector &Out,
                          const size_t outer_size, const size_t inner_size) const;

};

template <int N>
class KroneckerProductOperator : public KroneckerProductOperatorBase
{
   static_assert(N > 0,
                 "KroneckerProductOperator must have at least one matrix.");
   std::array<FactorMatrix, N> factors;
   mutable std::bitset<N> is_contracted;

   mutable Vector X;
   mutable Vector Out;



   // This overallocates in general, replace can be replaced with optimal max based on contraction plan
   size_t MaxIntermediateTensorSize()
   {
      return std::accumulate(factors.begin(), factors.end(), size_t{1}, [](
                                const size_t &acc, const auto &m)
      {
         return acc * std::max(
         std::visit([](const auto &m) { return m.Height(); },m),
         std::visit([](const auto &m) { return m.Width();},m));
      });
   }

public:
   template <typename... T,
             std::enable_if_t<(sizeof...(T) == static_cast<size_t>(N) &&
                               ((std::is_same_v<DenseMatrix, T> ||
                                 std::is_same_v<BandMatrix, T>) &&
                                ...)), int> = 0>
   explicit KroneckerProductOperator(const T &...matrices)
      : KroneckerProductOperatorBase(),
        factors{matrices...},
        is_contracted(false),
        X(MaxIntermediateTensorSize()),
        Out(MaxIntermediateTensorSize())
   {
      height = std::accumulate(factors.begin(), factors.end(),
      size_t(1), [](const size_t acc, const auto &m) { return acc * std::visit([](const auto &m) { return m.Height();},m);});
      width = std::accumulate(factors.begin(), factors.end(),
      size_t(1), [](const size_t acc, const auto &m) { return acc * std::visit([](const auto &m) { return m.Width();},m);});
   }

   void Mult(const Vector &x, Vector &y) const override
   {
      is_contracted.reset();
      auto index_accumulator = [&](const size_t begin, const size_t end)
      {
         size_t acc{1};
         for (size_t i = begin; i < end; ++i)
         {
            acc *= is_contracted[i] ? std::visit([](const auto &m) {return m.Height(); },
            factors[i]) : std::visit([](const auto &m) {return m.Width(); }, factors[i]);
         }
         return acc;
      };

      for (size_t mode{0}; mode < factors.size(); ++mode)
      {
         size_t outer_size =
         {
            index_accumulator(0, mode)
         };
         size_t inner_size =
         {
            index_accumulator(mode + 1, factors.size())
         };
         TensorModeProduct(mode == 0 ? x : X,factors[mode],
                           mode == factors.size() - 1 ? y :  Out,
                           outer_size, inner_size);
         // Set X to X'
         if (mode < factors.size() - 1) { X.Swap(Out); }
         is_contracted.set(mode, true);
      }
   }
};

template <typename... T>
KroneckerProductOperator(const T &...)
-> KroneckerProductOperator<sizeof...(T)>;
} // namespace mfem

#endif // MFEM_KRONECKER
