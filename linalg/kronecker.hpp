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
#include "operator.hpp"
#include "vector.hpp"

#include <cstddef>
#include <initializer_list>
#include <vector>

namespace mfem
{

class DenseMatrix;
class BandMatrix;

/// Matrix-free operator representing the Kronecker product
/// @f$ A_0 \otimes A_1 \otimes \dots \otimes A_{d-1} @f$.
///
/// Factor @f$ A_{d-1} @f$ acts along the innermost (stride-1) index and
/// @f$ A_0 @f$ acts along the outermost index. This operator is non-owning:
/// all factor matrices must outlive the KroneckerProductOperator and keep
/// constant dimensions. The mode contraction algorithm follows Mika et al.
/// (2026), with contractions ordered automatically to reduce work and bound
/// intermediate scratch memory to max(height, width).
///
/// Input and output vectors (as well as DenseMatrix factors) may reside on
/// either host or device and are synchronized automatically through MFEM's
/// memory manager; the underlying factor Mult(), MultABt(), and MultAtB()
/// calls execute on the host. When MFEM is built with MFEM_THREAD_SAFE,
/// Mult() and MultTranspose() use local scratch buffers and are safe for
/// concurrent host calls on the same instance; otherwise scratch buffers are
/// reused across calls.
///
/// @par Reference
/// M. Ł. Mika, R. R. Hiemstra, and D. Schillinger, "Matrix-Free Inexact
/// Preconditioning Techniques for Isogeometric Tensor-Product
/// Discretizations," Journal of Scientific Computing, 107(3):81, 2026.
/// https://doi.org/10.1007/s10915-026-03253-4
class KroneckerProductOperator : public Operator
{
public:
   /// Non-owning handle to a supported Kronecker factor matrix.
   struct Factor
   {
      /// Concrete matrix type used to dispatch mode-product kernels.
      enum class Kind
      {
         Dense,
         Band
      };

      const Operator *op;
      Kind kind;

      Factor() = default;
      Factor(std::nullptr_t) = delete;

      /// Wrap a non-owning DenseMatrix factor @a A (must be non-null).
      Factor(const DenseMatrix *A);

      /// Wrap a non-owning BandMatrix factor @a A (must be non-null).
      Factor(const BandMatrix *A);
   };

private:
   // Precomputed tensor extents for a single mode contraction step.
   struct ModeStep
   {
      size_t mode;
      int outer;
      int inner;
   };

   std::vector<Factor> factors;
   std::vector<ModeStep> fwd_plan;
   std::vector<ModeStep> trans_plan;

#ifndef MFEM_THREAD_SAFE
   // Reusable host ping-pong scratch buffers for intermediate tensors.
   mutable std::vector<real_t> X;
   mutable std::vector<real_t> Out;

   // Allocate scratch buffers sized to max(height, width).
   void InitScratch();
#endif

   // Validate factors, compute dimensions, build plans, and allocate scratch.
   void Init();

   // Shared implementation for Mult (transpose = false) and MultTranspose.
   void MultImpl(const Vector &x, Vector &y, bool transpose) const;

public:
   /// Construct from an explicit initializer list of factors, e.g. {&A, &B}.
   explicit KroneckerProductOperator(
      std::initializer_list<Factor> factor_list);

   /// Construct from a runtime array of mixed or homogeneous factors.
   explicit KroneckerProductOperator(const Array<Factor> &factor_list);

   /// Construct from an array of non-owning DenseMatrix pointers.
   explicit KroneckerProductOperator(
      const Array<const DenseMatrix *> &matrices);

   /// Construct from an array of non-owning BandMatrix pointers.
   explicit KroneckerProductOperator(
      const Array<const BandMatrix *> &matrices);

   /// Copy constructor (allocates independent scratch buffers if cached).
   KroneckerProductOperator(const KroneckerProductOperator &other);

   /// Copy assignment (allocates independent scratch buffers if cached).
   KroneckerProductOperator &operator=(const KroneckerProductOperator &other);

   /// Move constructor (resets moved-from dimensions to zero).
   KroneckerProductOperator(KroneckerProductOperator &&other) noexcept;

   /// Move assignment (resets moved-from dimensions to zero).
   KroneckerProductOperator &operator=(
      KroneckerProductOperator &&other) noexcept;

   ~KroneckerProductOperator() override = default;

   /// Apply @f$ y = (A_0 \otimes \dots \otimes A_{d-1}) x @f$.
   void Mult(const Vector &x, Vector &y) const override;

   /// Apply @f$ y = (A_0 \otimes \dots \otimes A_{d-1})^T x @f$.
   void MultTranspose(const Vector &x, Vector &y) const override;

   /// Return the number of Kronecker factors.
   int NumFactors() const { return static_cast<int>(factors.size()); }

   /// Return the height of factor @a i.
   int GetHeight(int i) const
   {
      MFEM_ASSERT(i >= 0 && i < NumFactors(), "Factor index out of range.");
      return factors[static_cast<size_t>(i)].op->Height();
   }

   /// Return the width of factor @a i.
   int GetWidth(int i) const
   {
      MFEM_ASSERT(i >= 0 && i < NumFactors(), "Factor index out of range.");
      return factors[static_cast<size_t>(i)].op->Width();
   }

   /// Return a const reference to factor @a i.
   const Operator &GetFactor(int i) const
   {
      MFEM_ASSERT(i >= 0 && i < NumFactors(), "Factor index out of range.");
      return *factors[static_cast<size_t>(i)].op;
   }
};

} // namespace mfem

#endif // MFEM_KRONECKER
