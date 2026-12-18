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

#include <initializer_list>

namespace mfem
{

class DenseMatrix;
class BandMatrix;

/// Matrix-free operator representing the Kronecker product
/// @f$ A_0 \otimes A_1 \otimes \dots \otimes A_{d-1} @f$.
///
/// Factor @f$ A_{d-1} @f$ acts along the innermost (stride-1) index and
/// @f$ A_0 @f$ acts along the outermost index. Supported factor types are
/// DenseMatrix and BandMatrix. This operator is non-owning: all factor
/// matrices must outlive the KroneckerProductOperator and keep constant
/// dimensions. The mode contraction algorithm follows Mika et al. (2026), with
/// contractions ordered automatically to reduce work and bound intermediate
/// scratch memory to max(height, width).
///
/// Input and output vectors (as well as DenseMatrix and BandMatrix factors)
/// may reside on either host or device and are synchronized automatically
/// through MFEM's memory manager; the underlying factor Mult(), MultABt(), and
/// MultAtB() calls execute on the host. When MFEM is built with
/// MFEM_THREAD_SAFE, Mult() and MultTranspose() use local scratch buffers and
/// are safe for concurrent host calls on the same instance; otherwise scratch
/// buffers are reused across calls.
///
/// @par Reference
/// M. Ł. Mika, R. R. Hiemstra, and D. Schillinger, "Matrix-Free Inexact
/// Preconditioning Techniques for Isogeometric Tensor-Product
/// Discretizations," Journal of Scientific Computing, 107(3):81, 2026.
/// https://doi.org/10.1007/s10915-026-03253-4
class KroneckerProductOperator : public Operator
{
private:
   Array<const Operator *> factors;

   // Precomputed contraction plans for forward and transpose applications.
   Array<int> fwd_mode;
   Array<int> fwd_outer;
   Array<int> fwd_inner;
   Array<int> trans_mode;
   Array<int> trans_outer;
   Array<int> trans_inner;

#ifndef MFEM_THREAD_SAFE
   // Reusable host ping-pong scratch buffers for intermediate tensors.
   mutable Vector X;
   mutable Vector Out;

   // Allocate host scratch buffers sized to max(height, width).
   void InitScratch();
#endif

   // Validate factors, compute dimensions, build plans, and allocate scratch.
   void Init();

   // Shared implementation for Mult (transpose = false) and MultTranspose.
   void MultImpl(const Vector &x, Vector &y, bool transpose) const;

public:
   /// Construct from an initializer list of non-owning factor pointers
   /// (DenseMatrix* or BandMatrix*), e.g. {&A, &B}.
   explicit KroneckerProductOperator(
      std::initializer_list<const Operator *> factor_list);

   /// Construct from a runtime array of mixed or homogeneous factor pointers
   /// (DenseMatrix* or BandMatrix*).
   explicit KroneckerProductOperator(
      const Array<const Operator *> &factor_list);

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
   int NumFactors() const { return factors.Size(); }

   /// Return the height of factor @a i.
   int GetHeight(int i) const
   {
      MFEM_ASSERT(i >= 0 && i < NumFactors(), "Factor index out of range.");
      return factors[i]->Height();
   }

   /// Return the width of factor @a i.
   int GetWidth(int i) const
   {
      MFEM_ASSERT(i >= 0 && i < NumFactors(), "Factor index out of range.");
      return factors[i]->Width();
   }

   /// Return a const reference to factor @a i.
   const Operator &GetFactor(int i) const
   {
      MFEM_ASSERT(i >= 0 && i < NumFactors(), "Factor index out of range.");
      return *factors[i];
   }
};

} // namespace mfem

#endif // MFEM_KRONECKER
