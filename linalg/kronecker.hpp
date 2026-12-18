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
#include "matrix.hpp"
#include "operator.hpp"
#include "sparsemat.hpp"
#include "vector.hpp"

#include <initializer_list>

namespace mfem
{

/** @brief Matrix-free Kronecker product of d matrices (factors).

    The factors are numbered 0, ..., d-1 and factor 0 acts along the fastest
    varying index. The operator therefore is the matrix

        A_{d-1} (x) ... (x) A_1 (x) A_0,

    where (x) is the Kronecker product. An entry of a vector is numbered
    lexicographically, i_0 + n_0*(i_1 + n_1*(i_2 + ...)), where i_k and n_k are
    the index and the size in direction k. This is the same ordering MFEM uses
    for tensor-product grids.

    Each factor is applied with Matrix::TensorMult() (or
    Matrix::TensorMultTranspose()), so DenseMatrix and BandMatrix factors run
    on the device when it is enabled. Other Matrix types use the slower default
    implementation on the host.

    Factors that shrink the vector are applied before factors that expand it,
    so the intermediate vectors are never larger than max(Height(), Width()).

    The factors are not copied: they must outlive the operator and keep their
    sizes. A factor can be owned by the operator, see the constructors.

    Mult() and MultTranspose() use internal work vectors, unless MFEM is built
    with MFEM_THREAD_SAFE. The input and output vectors may be the same vector
    when the operator is square. */
class KroneckerProductOperator : public Operator
{
public:
   /** @brief Construct the Kronecker product of the given @a factors.

       If @a own is empty, the operator owns none of the factors. Otherwise
       @a own must have one entry per factor, and the factors with entry true
       are deleted by the destructor. A factor that appears more than once
       must be owned at most once. */
   KroneckerProductOperator(std::initializer_list<const Matrix *> factors,
                            const Array<bool> &own = Array<bool>());

   /// Construct the Kronecker product of the given @a factors.
   /** See the constructor from an initializer list for @a own. */
   KroneckerProductOperator(const Array<const Matrix *> &factors,
                            const Array<bool> &own = Array<bool>());

   /// Construct the Kronecker product of an array of a Matrix type.
   /** For example Array<DenseMatrix *> or Array<const BandMatrix *>. The type
       M must be derived from Matrix. See the constructor from an initializer
       list for @a own. */
   template <class M>
   KroneckerProductOperator(const Array<M *> &factors,
                            const Array<bool> &own = Array<bool>())
      : KroneckerProductOperator(ToMatrixArray(factors), own) { }

   KroneckerProductOperator(const KroneckerProductOperator &) = delete;
   KroneckerProductOperator &operator=(const KroneckerProductOperator &) =
      delete;

   /// Delete the owned factors.
   ~KroneckerProductOperator() override;

   /// Compute y = A x, where A is the Kronecker product.
   void Mult(const Vector &x, Vector &y) const override;

   /// Compute y = A^T x, where A is the Kronecker product.
   void MultTranspose(const Vector &x, Vector &y) const override;

   /// Compute the diagonal, the Kronecker product of the factor diagonals.
   /** All factors must be square. The diagonals of the factors are read with
       Matrix::Elem() on the host. */
   void AssembleDiagonal(Vector &diag) const override;

   /// The work vectors and kernels use device memory when it is enabled.
   MemoryClass GetMemoryClass() const override;

   /// Return the number of factors.
   int NumFactors() const { return factors.Size(); }

   /// Return factor @a k.
   const Matrix &GetFactor(int k) const { return *factors[k]; }

   /// Assemble the Kronecker product as a SparseMatrix (caller gets ownership).
   /** The entries of the factors are read with Matrix::Elem() on the host and
       zero entries are skipped. Meant for testing and small problems. */
   SparseMatrix *ToSparseMatrix() const;

private:
   /// One step of Mult() or MultTranspose().
   struct Step
   {
      int k; ///< Index of the factor that is applied in this step.
      int I; ///< Product of the current sizes in the directions before k.
      int O; ///< Product of the current sizes in the directions after k.
   };

   /// The factors, not owned unless the corresponding entry of #own is true.
   Array<const Matrix *> factors;
   /// For each factor, whether it is deleted by the destructor.
   Array<bool> own;
   /// The steps of Mult(), in the order in which they are applied.
   Array<Step> mult_steps;
   /// The steps of MultTranspose(), in the order in which they are applied.
   Array<Step> mult_transpose_steps;

#ifndef MFEM_THREAD_SAFE
   /// Work vectors of size max(Height(), Width()) for the intermediate
   /// tensors. Without MFEM_THREAD_SAFE they are reused between calls.
   mutable Vector work1, work2;
#endif

   /// Convert an array of pointers to a Matrix type to Array<const Matrix *>.
   template <class M>
   static Array<const Matrix *> ToMatrixArray(const Array<M *> &factors)
   {
      Array<const Matrix *> result(factors.Size());
      for (int k = 0; k < factors.Size(); k++) { result[k] = factors[k]; }
      return result;
   }

   /// Check the factors, set the ownership flags @a own_ (see the
   /// constructors), compute the size and the steps, and allocate the work
   /// vectors.
   void Init(const Array<bool> &own_);

   /// Compute the @a steps of Mult() (or of MultTranspose() if @a transpose).
   /** Factors that shrink the vector are applied first and factors that
       expand it last, so the intermediate tensors are never larger than
       max(Height(), Width()). */
   void BuildSteps(bool transpose, Array<Step> &steps) const;

   /// Implementation of Mult() and (if @a transpose) MultTranspose().
   void Apply(bool transpose, const Vector &x, Vector &y) const;
};

} // namespace mfem

#endif // MFEM_KRONECKER
