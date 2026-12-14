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
#include "bandmatrix.hpp" // necessary for the defined type traits.
#include "densemat.hpp"
#include "operator.hpp"

#include <cstddef>
#include <numeric>
#include <type_traits>
#include <vector>
#include <utility>
#include <limits>

namespace mfem
{

/// Type trait detecting whether mfem::Mult(const A&, const B&, Out&) exists.
template<typename A, typename B, typename Out, typename = void>
struct hasMult : std::false_type {};

template<typename A, typename B, typename Out>
struct hasMult<A, B, Out, decltype(
   mfem::Mult(
      std::declval<const A&>(),
      std::declval<const B&>(),
      std::declval<Out&>()
   )
)> : std::true_type {};

/// Type trait detecting whether mfem::MultAtB(const A&, const B&, Out&) exists.
template<typename A, typename B, typename Out, typename = void>
struct hasMultAtB : std::false_type {};

template<typename A, typename B, typename Out>
struct hasMultAtB<A, B, Out, decltype(
   mfem::MultABt(
      std::declval<const A&>(),
      std::declval<const B&>(),
      std::declval<Out&>()
   )
)> : std::true_type {};

/// Type trait detecting whether mfem::MultABt(const A&, const B&, Out&) exists.
template<typename A, typename B, typename Out, typename = void>
struct hasMultABt : std::false_type {};

template<typename A, typename B, typename Out>
struct hasMultABt<A, B, Out, decltype(
   mfem::MultABt(
      std::declval<const A&>(),
      std::declval<const B&>(),
      std::declval<Out&>()
   )
)> : std::true_type {};

/// Apply a single-mode contraction with @a D (or D^T if @a transpose is true)
/// to a column-major 3D tensor @a X of shape (inner_size, in_dim, outer_size),
/// writing the (inner_size, out_dim, outer_size) result into @a Out.
template<typename T>
void TensorModeProduct(const DenseMatrix &X,
                       const T &D,
                       DenseMatrix &Out,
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

   if (inner_size == 1)
   {
      // Out(out_dim x outer_size) = op(D)(out_dim x in_dim)
      //                           * X(in_dim x outer_size)
      const DenseMatrix X_mat(X.GetData(),in_dim, outer_size);
      DenseMatrix Out_mat(Out.GetData(), out_dim, outer_size);
      if (transpose) { mfem::MultAtB(D, X_mat, Out_mat); }
      else { mfem::Mult(D, X_mat, Out_mat); }
   }
   else
   {
      // For each outer slice l:
      // Out_l(inner_size x out_dim) = X_l(inner_size x in_dim)
      //                             * op(D)(out_dim x in_dim)^T
      for (size_t l = 0; l < outer_size; ++l)
      {
         const DenseMatrix X_slice(X.GetData() + l * inner_size * in_dim,
                                   inner_size,
                                   in_dim);
         DenseMatrix Out_slice(Out.GetData() + l * inner_size * out_dim,
                               inner_size,
                               out_dim);
         if (transpose) { mfem::Mult(X_slice, D, Out_slice); }
         else { mfem::MultABt(X_slice, D, Out_slice); }
      }
   }
}

/// Matrix-free operator representing the Kronecker product
/// @f$ A_0 \otimes A_1 \otimes \dots \otimes A_{d-1} @f$.
class KroneckerProductOperator : public Operator
{
   // Type-erased function pointer to TensorModeProduct<T>.
   // A workaround to not mess with the Operator interface, yet allow
   // for future matrix types without having to change this code.
   using ModeProduct = void (*)(const DenseMatrix&, const Operator&, DenseMatrix&,
                                const size_t, const size_t, const bool);

   // Non-owning factor operator paired with its mode-product kernel.
   struct Factor
   {
      const Operator *op;
      ModeProduct modeProduct;
   };
   std::vector<Factor> factors;

   // Build a type-erased wrapper invoking TensorModeProduct<T>.
   template<typename T>
   ModeProduct MakeModeProductFn()
   {
      return [](const DenseMatrix& X, const Operator& D, DenseMatrix& Out,
                const size_t outer_size, const size_t inner_size, const bool transpose)
      {
         return TensorModeProduct<T>(X, static_cast<const T&>(D), Out, outer_size,
                                     inner_size, transpose);
      };
   }
   // Append a factor operator and bind its concrete mode-product kernel.
   template<typename T>
   void AddFactor(T* op)
   {
      factors.push_back(Factor{op, MakeModeProductFn<T>()});
   }

   // Tracks which modes have been contracted during MultImpl.
   mutable std::vector<bool> is_contracted;

   // Ping-pong scratch buffers for intermediate tensors in MultImpl.
   mutable Vector X;
   mutable Vector Out;

   // Fold accumulator over all Kronecker factors starting from 1.
   template<typename T>
   size_t AccumulateFactors(T accumulator) const
   {
      return std::accumulate(factors.begin(), factors.end(), size_t{1}, accumulator);
   }
   // Return the maximum buffer length needed across all mode contractions.
   size_t MaxIntermediateTensorSize() const;
   // Shared implementation for Mult (transpose = false) and MultTranspose.
   void MultImpl(const Vector &x, Vector &y, const bool transpose) const;

public:

   /// Default copy and move constructors and assignment operators.
   KroneckerProductOperator(KroneckerProductOperator& other) = default;
   KroneckerProductOperator(const KroneckerProductOperator& other) = default;
   KroneckerProductOperator(KroneckerProductOperator&& other) = default;
   KroneckerProductOperator&
   operator=(const KroneckerProductOperator& other) = default;
   KroneckerProductOperator&
   operator=(KroneckerProductOperator& other) = default;
   KroneckerProductOperator& operator=(KroneckerProductOperator&& other) = default;

   /// Non-owning constructor that only accepts lvalues.
   /// Passed matrices have to have the following free functions defined:
   ///  Mult(T, DenseMatrix, DenseMatrix)
   ///  Mult(DenseMatrix, T, DenseMatrix)
   ///  MultAtB(T, DenseMatrix, DenseMatrix)
   ///  MultABt(DenseMatrix, T, DenseMatrix)
   template <typename... T,
             std::enable_if_t<(sizeof...(T) > 0)
             && ((std::is_lvalue_reference_v<T>
                  && hasMult<T, DenseMatrix, DenseMatrix>::value
                  && hasMult<DenseMatrix, T, DenseMatrix>::value
                  && hasMultAtB<T, DenseMatrix, DenseMatrix>::value
                  && hasMultABt<DenseMatrix, T, DenseMatrix>::value
                               )&&
                 ...), int> = 0>
                              explicit KroneckerProductOperator(T &&...matrices):
                                 factors(),
                                 is_contracted(sizeof...(matrices), false)
   {
      factors.reserve(sizeof...(matrices));
      (AddFactor(&matrices), ...);
      // Allocate scratch buffers large enough for any intermediate tensor.
      X.SetSize(MaxIntermediateTensorSize());
      Out.SetSize(MaxIntermediateTensorSize());
      // Compute total operator height as the product of factor heights.
      height = std::accumulate(factors.begin(), factors.end(),
                               size_t(1), [](const size_t acc, const auto &m)
      {
         size_t res = acc * m.op->Height();
         MFEM_ASSERT(res >= acc &&
                     res <= static_cast<size_t>(std::numeric_limits<int>::max()),
                     "Integer overflow when calculating operator height.");
         return res;
      });
      // Compute total operator width as the product of factor widths.
      width = std::accumulate(factors.begin(), factors.end(),
                              size_t(1), [](const size_t acc, const auto &m)
      {
         size_t res = acc * m.op->Width();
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

   /// Retrieves factor i height.
   int GetHeight(size_t i) const
   {
      return (*factors[i].op).Height();
   }
   /// Retrieves factor i width.
   int GetWidth(size_t i) const
   {
      return (*factors[i].op).Width();
   }
};

} // namespace mfem

#endif // MFEM_KRONECKER
