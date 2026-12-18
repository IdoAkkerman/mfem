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

#include "mfem.hpp"
#include "unit_tests.hpp"

#include <limits>
#include <memory>
#include <vector>

using namespace mfem;

namespace
{

const real_t tol = 1e3 * std::numeric_limits<real_t>::epsilon();

Vector RandomVector(int n, int seed)
{
   Vector v(n);
   v.Randomize(seed);
   v -= 0.5;
   return v;
}

DenseMatrix RandomDense(int h, int w, int seed)
{
   DenseMatrix A(h, w);
   Vector v(A.HostWrite(), h*w);
   v.Randomize(seed);
   v -= 0.5;
   return A;
}

BandMatrix RandomBand(int h, int w, int bw, int seed)
{
   const DenseMatrix R = RandomDense(h, w, seed);
   BandMatrix B(h, w, bw);
   B = 0.0;
   for (int i = 0; i < h; i++)
   {
      for (int j = std::max(0, i - bw); j <= std::min(w - 1, i + bw); j++)
      {
         B.Elem(i, j) = R(i, j);
      }
   }
   return B;
}

SparseMatrix RandomSparse(int h, int w, int seed)
{
   const DenseMatrix R = RandomDense(h, w, seed);
   SparseMatrix S(h, w);
   for (int i = 0; i < h; i++)
   {
      for (int j = 0; j < w; j++)
      {
         if ((i + 2*j) % 3 != 0) { S.Set(i, j, R(i, j)); }
      }
   }
   S.Finalize();
   return S;
}

DenseMatrix ToDense(const Matrix &A)
{
   // Elem() reads the data on the host, which may be on the device.
   if (auto *Ad = dynamic_cast<const DenseMatrix *>(&A)) { Ad->HostRead(); }
   if (auto *Ab = dynamic_cast<const BandMatrix *>(&A)) { Ab->HostRead(); }
   if (auto *As = dynamic_cast<const SparseMatrix *>(&A))
   {
      As->HostReadI();
      As->HostReadJ();
      As->HostReadData();
   }
   DenseMatrix D(A.Height(), A.Width());
   for (int i = 0; i < A.Height(); i++)
   {
      for (int j = 0; j < A.Width(); j++) { D(i, j) = A.Elem(i, j); }
   }
   return D;
}

// Reference Kronecker product A (x) B.
DenseMatrix DenseKron(const DenseMatrix &A, const DenseMatrix &B)
{
   A.HostRead();
   B.HostRead();
   const int hb = B.Height(), wb = B.Width();
   DenseMatrix C(A.Height()*hb, A.Width()*wb);
   for (int ia = 0; ia < A.Height(); ia++)
   {
      for (int ja = 0; ja < A.Width(); ja++)
      {
         for (int ib = 0; ib < hb; ib++)
         {
            for (int jb = 0; jb < wb; jb++)
            {
               C(ia*hb + ib, ja*wb + jb) = A(ia, ja) * B(ib, jb);
            }
         }
      }
   }
   return C;
}

// Reference for KroneckerProductOperator(factors): A_{d-1} (x) ... (x) A_0.
DenseMatrix Reference(const std::vector<const Matrix *> &factors)
{
   DenseMatrix C = ToDense(*factors[0]);
   for (size_t k = 1; k < factors.size(); k++)
   {
      C = DenseKron(ToDense(*factors[k]), C);
   }
   return C;
}

real_t RelError(const Vector &y, const Vector &y_ref)
{
   Vector diff(y);
   diff -= y_ref;
   return diff.Normlinf() / std::max(y_ref.Normlinf(), real_t(1.0));
}

// Compare Mult, MultTranspose and ToSparseMatrix with the reference matrix.
void CheckAgainstReference(const KroneckerProductOperator &op,
                           const DenseMatrix &ref, int seed)
{
   REQUIRE(op.Height() == ref.Height());
   REQUIRE(op.Width() == ref.Width());

   const Vector x = RandomVector(op.Width(), seed);
   Vector y(op.Height()), y_ref(op.Height());
   y = 999.0;
   op.Mult(x, y);
   ref.Mult(x, y_ref);
   REQUIRE(RelError(y, y_ref) <= tol);

   const Vector z = RandomVector(op.Height(), seed + 1);
   Vector w(op.Width()), w_ref(op.Width());
   w = 999.0;
   op.MultTranspose(z, w);
   ref.MultTranspose(z, w_ref);
   REQUIRE(RelError(w, w_ref) <= tol);

   std::unique_ptr<SparseMatrix> S(op.ToSparseMatrix());
   DenseMatrix S_dense = ToDense(*S);
   S_dense -= ref;
   REQUIRE(S_dense.MaxMaxNorm() <= tol);
}

// Compare a TensorMult override with the default Matrix implementation.
void CheckTensorMult(const Matrix &A, int I, int O, int seed)
{
   const int M = A.Height(), N = A.Width();

   // Compare with the default implementation applied to a DenseMatrix copy,
   // which does not depend on the Mult of the type being tested.
   const DenseMatrix A_dense = ToDense(A);

   const Vector x = RandomVector(I*N*O, seed);
   Vector y(I*M*O), y_ref(I*M*O);
   A.TensorMult(I, O, x, y);
   A_dense.Matrix::TensorMult(I, O, x, y_ref);
   REQUIRE(RelError(y, y_ref) <= tol);

   const Vector z = RandomVector(I*M*O, seed + 1);
   Vector w(I*N*O), w_ref(I*N*O);
   A.TensorMultTranspose(I, O, z, w);
   A_dense.Matrix::TensorMultTranspose(I, O, z, w_ref);
   REQUIRE(RelError(w, w_ref) <= tol);
}

// A DenseMatrix that counts how often it is deleted.
struct CountedDenseMatrix : public DenseMatrix
{
   int &deleted;
   CountedDenseMatrix(const DenseMatrix &A, int &deleted_)
      : DenseMatrix(A), deleted(deleted_) { }
   ~CountedDenseMatrix() override { deleted++; }
};

} // namespace

TEST_CASE("Matrix::TensorMult", "[KroneckerProductOperator][GPU]")
{
   const int sizes[][2] = {{1, 1}, {1, 7}, {4, 1}, {3, 5}};

   SECTION("DenseMatrix")
   {
      const DenseMatrix A = RandomDense(4, 6, 1);
      int seed = 10;
      for (auto &s : sizes) { CheckTensorMult(A, s[0], s[1], seed++); }
   }

   SECTION("BandMatrix")
   {
      // Bandwidths 1 to 4 have compile-time specializations, 5 does not.
      int seed = 20;
      for (int bw = 1; bw <= 5; bw++)
      {
         CAPTURE(bw);
         const BandMatrix square = RandomBand(13, 13, bw, seed++);
         const BandMatrix tall = RandomBand(15, 8, bw, seed++);
         const BandMatrix wide = RandomBand(6, 12, bw, seed++);
         for (const BandMatrix *B : {&square, &tall, &wide})
         {
            CAPTURE(B->Height(), B->Width());
            for (auto &s : sizes) { CheckTensorMult(*B, s[0], s[1], seed++); }

            // BandMatrix::Mult uses the same kernel as TensorMult with I = 1.
            const Vector x = RandomVector(B->Width(), seed++);
            Vector y(B->Height()), y_ref(B->Height());
            B->Mult(x, y);
            ToDense(*B).Mult(x, y_ref);
            REQUIRE(RelError(y, y_ref) <= tol);
         }
      }
   }
}

TEST_CASE("KroneckerProductOperator ordering",
          "[KroneckerProductOperator][GPU]")
{
   // Factor 0 varies fastest: the operator {A, B} is the matrix B (x) A.
   DenseMatrix A(2, 2), B(3, 2);
   A(0, 0) = 1.0; A(0, 1) = 2.0;
   A(1, 0) = 3.0; A(1, 1) = 4.0;
   B(0, 0) = 1.0; B(0, 1) = 0.0;
   B(1, 0) = 0.0; B(1, 1) = 10.0;
   B(2, 0) = 100.0; B(2, 1) = 0.0;
   KroneckerProductOperator op({&A, &B});

   // x(i_A, i_B) = x[i_A + 2*i_B]; only i_B = 1 is nonzero.
   Vector x(4);
   x = 0.0;
   x(2) = 1.0;
   x(3) = 1.0;
   Vector y(6);
   op.Mult(x, y);
   y.HostReadWrite();

   // y(i_A, i_B) = sum B(i_B, 1) * A(i_A, :) * (1, 1).
   const real_t expected[6] = {0.0, 0.0, 30.0, 70.0, 0.0, 0.0};
   for (int i = 0; i < 6; i++) { REQUIRE(y(i) == MFEM_Approx(expected[i])); }

   CheckAgainstReference(op, DenseKron(B, A), 1);
}

TEST_CASE("KroneckerProductOperator products",
          "[KroneckerProductOperator][GPU]")
{
   SECTION("Single factor")
   {
      const DenseMatrix A = RandomDense(4, 3, 1);
      KroneckerProductOperator op({&A});
      CheckAgainstReference(op, A, 2);
   }

   SECTION("Square dense factors")
   {
      const DenseMatrix A = RandomDense(3, 3, 3);
      const DenseMatrix B = RandomDense(4, 4, 4);
      const DenseMatrix C = RandomDense(2, 2, 5);
      KroneckerProductOperator op({&A, &B, &C});
      CheckAgainstReference(op, Reference({&A, &B, &C}), 6);
   }

   SECTION("Rectangular factors, reordered steps")
   {
      // Factor 0 shrinks, factor 1 expands, factor 2 is square.
      const DenseMatrix A = RandomDense(2, 5, 7);
      const DenseMatrix B = RandomDense(6, 3, 8);
      const DenseMatrix C = RandomDense(4, 4, 9);
      KroneckerProductOperator op({&A, &B, &C});
      CheckAgainstReference(op, Reference({&A, &B, &C}), 10);
   }

   SECTION("Mixed dense, band and sparse factors")
   {
      const DenseMatrix A = RandomDense(3, 4, 11);
      const BandMatrix B = RandomBand(5, 5, 1, 12);
      const SparseMatrix C = RandomSparse(4, 3, 13);
      const BandMatrix D = RandomBand(2, 3, 1, 14);
      KroneckerProductOperator op({&A, &B, &C, &D});
      CheckAgainstReference(op, Reference({&A, &B, &C, &D}), 15);
   }
}

TEST_CASE("KroneckerProductOperator in place",
          "[KroneckerProductOperator][GPU]")
{
   const DenseMatrix A = RandomDense(3, 3, 1);
   const BandMatrix B = RandomBand(4, 4, 1, 2);

   for (int d = 1; d <= 2; d++)
   {
      CAPTURE(d);
      std::unique_ptr<KroneckerProductOperator> op(
         d == 1 ? new KroneckerProductOperator({&A})
         : new KroneckerProductOperator({&A, &B}));

      const Vector x = RandomVector(op->Width(), 3);
      Vector y_ref(op->Height());
      op->Mult(x, y_ref);
      Vector y(x);
      op->Mult(y, y);
      REQUIRE(RelError(y, y_ref) <= tol);

      op->MultTranspose(x, y_ref);
      y = x;
      op->MultTranspose(y, y);
      REQUIRE(RelError(y, y_ref) <= tol);
   }
}

TEST_CASE("KroneckerProductOperator diagonal",
          "[KroneckerProductOperator][GPU]")
{
   const DenseMatrix A = RandomDense(3, 3, 1);
   const BandMatrix B = RandomBand(4, 4, 2, 2);
   const DenseMatrix C = RandomDense(2, 2, 3);
   KroneckerProductOperator op({&A, &B, &C});

   const DenseMatrix ref = Reference({&A, &B, &C});
   Vector diag(op.Height());
   op.AssembleDiagonal(diag);
   for (int i = 0; i < op.Height(); i++)
   {
      REQUIRE(diag(i) == MFEM_Approx(ref(i, i)));
   }
}

TEST_CASE("KroneckerProductOperator constructors",
          "[KroneckerProductOperator][GPU]")
{
   DenseMatrix A = RandomDense(3, 2, 1);
   DenseMatrix B = RandomDense(2, 4, 2);
   const DenseMatrix ref = Reference({&A, &B});

   SECTION("Array of const Matrix pointers")
   {
      Array<const Matrix *> factors({&A, &B});
      KroneckerProductOperator op(factors);
      REQUIRE(op.NumFactors() == 2);
      REQUIRE(&op.GetFactor(1) == &B);
      CheckAgainstReference(op, ref, 3);
   }

   SECTION("Array of DenseMatrix pointers")
   {
      Array<DenseMatrix *> factors({&A, &B});
      KroneckerProductOperator op(factors);
      CheckAgainstReference(op, ref, 4);
   }

   SECTION("Array of const BandMatrix pointers")
   {
      const BandMatrix C = RandomBand(4, 4, 1, 5);
      const BandMatrix D = RandomBand(3, 3, 1, 6);
      Array<const BandMatrix *> factors({&C, &D});
      KroneckerProductOperator op(factors);
      CheckAgainstReference(op, Reference({&C, &D}), 7);
   }

   SECTION("Factors are referenced, not copied")
   {
      KroneckerProductOperator op({&A, &B});
      A(0, 0) += 1.0;
      CheckAgainstReference(op, Reference({&A, &B}), 8);
   }
}

TEST_CASE("KroneckerProductOperator ownership", "[KroneckerProductOperator]")
{
   int deleted = 0;
   const DenseMatrix A = RandomDense(2, 2, 1);
   {
      auto *owned = new CountedDenseMatrix(A, deleted);
      CountedDenseMatrix not_owned(A, deleted);
      const Array<bool> own({true, false});
      KroneckerProductOperator op({owned, &not_owned}, own);
      REQUIRE(deleted == 0);
   }
   // The owned factor is deleted by the operator, the other one goes out of
   // scope.
   REQUIRE(deleted == 2);

   deleted = 0;
   {
      CountedDenseMatrix not_owned(A, deleted);
      KroneckerProductOperator op({&not_owned});
   }
   REQUIRE(deleted == 1);
}

#ifdef MFEM_USE_EXCEPTIONS
TEST_CASE("KroneckerProductOperator errors", "[KroneckerProductOperator]")
{
   const DenseMatrix A = RandomDense(2, 3, 1);
   const DenseMatrix empty(0, 3);

   REQUIRE_THROWS_AS(KroneckerProductOperator({&A, &empty}), ErrorException);
   REQUIRE_THROWS_AS(KroneckerProductOperator({&A}, Array<bool>({true, false})),
                     ErrorException);

   KroneckerProductOperator op({&A, &A});
   Vector y(op.Height());
   REQUIRE_THROWS_AS(op.AssembleDiagonal(y), ErrorException);
#ifdef MFEM_DEBUG
   // The vector sizes are only checked in debug builds.
   Vector x(op.Width() + 1);
   REQUIRE_THROWS_AS(op.Mult(x, y), ErrorException);
#endif
}
#endif
