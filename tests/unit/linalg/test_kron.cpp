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

#include "unit_tests.hpp"
#include "linalg/kronecker.hpp"
#include "mfem.hpp"

#include <algorithm>
#include <initializer_list>
#include <limits>
#include <utility>
#include <vector>

using namespace mfem;

namespace
{

constexpr real_t kSentinel = real_t(999.25);

real_t RelativeTol(int scale_factor = 100)
{
   return real_t(scale_factor) * std::numeric_limits<real_t>::epsilon();
}

Vector MakeVector(std::initializer_list<real_t> vals)
{
   Vector v(static_cast<int>(vals.size()));
   std::copy(vals.begin(), vals.end(), v.HostWrite());
   return v;
}

DenseMatrix MakeDenseMatrix(int h, int w,
                            std::initializer_list<real_t> row_vals)
{
   DenseMatrix M(h, w);
   auto it = row_vals.begin();
   for (int i = 0; i < h; ++i)
   {
      for (int j = 0; j < w; ++j)
      {
         M(i, j) = *it++;
      }
   }
   return M;
}

Vector MakeRandomVector(int size, int seed)
{
   Vector v(size);
   v.Randomize(seed);
   v -= real_t(0.5);
   return v;
}

DenseMatrix MakeRandomDense(int h, int w, int seed)
{
   DenseMatrix M(h, w);
   Vector view(M.HostWrite(), h * w);
   view.Randomize(seed);
   view -= real_t(0.5);
   return M;
}

BandMatrix MakeRandomBand(int n, int bandwidth, int seed, DenseMatrix &ref)
{
   const DenseMatrix raw = MakeRandomDense(n, n, seed);
   ref.SetSize(n, n);
   ref = real_t(0.0);
   BandMatrix B(n, bandwidth);
   for (int i = 0; i < n; ++i)
   {
      const int j_begin = std::max(0, i - bandwidth);
      const int j_end = std::min(n, i + bandwidth + 1);
      for (int j = j_begin; j < j_end; ++j)
      {
         ref(i, j) = raw(i, j);
         B.Elem(i, j) = raw(i, j);
      }
   }
   return B;
}

DenseMatrix DenseKron(const DenseMatrix &A, const DenseMatrix &B)
{
   const int ha = A.Height(), wa = A.Width();
   const int hb = B.Height(), wb = B.Width();
   DenseMatrix C(ha * hb, wa * wb);
   for (int ia = 0; ia < ha; ++ia)
   {
      for (int ib = 0; ib < hb; ++ib)
      {
         for (int ja = 0; ja < wa; ++ja)
         {
            for (int jb = 0; jb < wb; ++jb)
            {
               C(ia * hb + ib, ja * wb + jb) = A(ia, ja) * B(ib, jb);
            }
         }
      }
   }
   return C;
}

DenseMatrix DenseKronAll(const std::vector<DenseMatrix> &mats)
{
   DenseMatrix acc = mats[0];
   for (size_t k = 1; k < mats.size(); ++k)
   {
      acc = DenseKron(acc, mats[k]);
   }
   return acc;
}

real_t RelativeDiffL2(const Vector &actual, const Vector &expected)
{
   Vector diff(actual);
   diff -= expected;
   const real_t denom = expected.Norml2();
   return (denom > real_t(0.0)) ? (diff.Norml2() / denom) : diff.Norml2();
}

real_t RelativeDiffF(const DenseMatrix &actual, const DenseMatrix &expected)
{
   DenseMatrix diff(actual);
   diff -= expected;
   const real_t denom = expected.FNorm();
   return (denom > real_t(0.0)) ? (diff.FNorm() / denom) : diff.FNorm();
}

void CheckOp(const char *label, const Operator &op, const DenseMatrix &ref,
             int seed, real_t tol)
{
   CAPTURE(label);
   REQUIRE(op.Height() == ref.Height());
   REQUIRE(op.Width() == ref.Width());

   const Vector x = MakeRandomVector(op.Width(), seed);
   Vector y(op.Height()), y_ref(op.Height());
   y = kSentinel;
   op.Mult(x, y);
   ref.Mult(x, y_ref);
   {
      INFO("Mult");
      REQUIRE(RelativeDiffL2(y, y_ref) <= tol);
   }

   const Vector z = MakeRandomVector(op.Height(), seed + 1);
   Vector w(op.Width()), w_ref(op.Width());
   w = -kSentinel;
   op.MultTranspose(z, w);
   ref.MultTranspose(z, w_ref);
   {
      INFO("MultTranspose");
      REQUIRE(RelativeDiffL2(w, w_ref) <= tol);
   }
}

} // namespace

TEST_CASE("KroneckerProductOperator Mult and MultTranspose",
          "[Linalg][KroneckerProductOperator]")
{
   SECTION("Golden rectangular action via base Operator")
   {
      const DenseMatrix A = MakeDenseMatrix(2, 3,
      {
         real_t(1), real_t(2), real_t(-1),
         real_t(3), real_t(0), real_t(4)
      });
      const DenseMatrix B = MakeDenseMatrix(2, 2,
      {
         real_t(2), real_t(-3),
         real_t(5), real_t(7)
      });
      const Vector x = MakeVector(
      {
         real_t(1), real_t(2), real_t(3), real_t(-1), real_t(4), real_t(5)
      });
      const Vector exp_y = MakeVector(
      {
         real_t(21), real_t(-20), real_t(-40), real_t(277)
      });
      const Vector z = MakeVector(
      {
         real_t(1), real_t(-2), real_t(3), real_t(4)
      });
      const Vector exp_w = MakeVector(
      {
         real_t(70), real_t(40), real_t(-16),
         real_t(-34), real_t(112), real_t(93)
      });

      const KroneckerProductOperator kron_op({&A, &B});
      const Operator &op = kron_op;
      REQUIRE(op.Height() == 4);
      REQUIRE(op.Width() == 6);

      Vector y(4), w(6);
      y = kSentinel;
      w = -kSentinel;
      op.Mult(x, y);
      op.MultTranspose(z, w);

      const real_t tol = RelativeTol(10);
      REQUIRE(RelativeDiffL2(y, exp_y) <= tol);
      REQUIRE(RelativeDiffL2(w, exp_w) <= tol);
   }

   SECTION("Single factor")
   {
      const DenseMatrix A = MakeRandomDense(5, 3, 101);
      const KroneckerProductOperator op_d({&A});
      CheckOp("N=1 Dense", op_d, A, 102, RelativeTol(100));

      DenseMatrix B_ref;
      const BandMatrix B = MakeRandomBand(5, 1, 103, B_ref);
      const KroneckerProductOperator op_b({&B});
      CheckOp("N=1 Band", op_b, B_ref, 104, RelativeTol(100));
   }

   SECTION("Mixed factors and contraction reordering")
   {
      // Expanding outer + banded middle + shrinking inner:
      // naive order exceeds max(height, width), exercising Smith's-rule
      // reordering and hitting Dense (outer=1, inner>1), Dense (outer>1,
      // inner=1), and Band (outer>1, inner>1, bw=2).
      {
         const DenseMatrix D0 = MakeRandomDense(6, 2, 201);
         DenseMatrix B1_ref;
         const BandMatrix B1 = MakeRandomBand(4, 2, 202, B1_ref);
         const DenseMatrix D2 = MakeRandomDense(2, 5, 203);
         const KroneckerProductOperator op({&D0, &B1, &D2});
         CheckOp("Dense(6x2), Band(4x4, bw=2), Dense(2x5)",
                 op, DenseKronAll({D0, B1_ref, D2}), 204, RelativeTol(300));
      }

      // Diagonal outer + unit-output middle + banded inner:
      // covers Band (outer=1, inner>1, bw=0), Dense (outer>1, inner>1) with
      // a unit extent, and Band (outer>1, inner=1, bw=2).
      {
         DenseMatrix B0_ref, B2_ref;
         const BandMatrix B0 = MakeRandomBand(4, 0, 211, B0_ref);
         const DenseMatrix D1 = MakeRandomDense(1, 4, 212);
         const BandMatrix B2 = MakeRandomBand(4, 2, 213, B2_ref);
         const KroneckerProductOperator op({&B0, &D1, &B2});
         CheckOp("Band(4x4, bw=0), Dense(1x4), Band(4x4, bw=2)",
                 op, DenseKronAll({B0_ref, D1, B2_ref}), 214,
                 RelativeTol(300));
      }

      // Banded outer + non-unit rectangular Dense middle + banded inner:
      // covers Dense (outer>1, inner>1) with non-unit input and output dims
      // and asymmetric outer/inner extents.
      {
         DenseMatrix B0_ref, B2_ref;
         const BandMatrix B0 = MakeRandomBand(4, 1, 221, B0_ref);
         const DenseMatrix D1 = MakeRandomDense(3, 2, 222);
         const BandMatrix B2 = MakeRandomBand(5, 2, 223, B2_ref);
         const KroneckerProductOperator op({&B0, &D1, &B2});
         CheckOp("Band(4x4, bw=1), Dense(3x2), Band(5x5, bw=2)",
                 op, DenseKronAll({B0_ref, D1, B2_ref}), 224,
                 RelativeTol(300));
      }
   }
}

TEST_CASE("KroneckerProductOperator API and Semantics",
          "[Linalg][KroneckerProductOperator]")
{
   SECTION("Constructors and accessors")
   {
      const DenseMatrix D0 = MakeRandomDense(3, 2, 301);
      const DenseMatrix D1 = MakeRandomDense(2, 4, 302);
      DenseMatrix B0_ref, B1_ref;
      const BandMatrix B0 = MakeRandomBand(4, 1, 303, B0_ref);
      const BandMatrix B1 = MakeRandomBand(3, 1, 304, B1_ref);

      Array<const Operator *> mixed;
      mixed.Append(&D0);
      mixed.Append(&B0);
      const KroneckerProductOperator op_mixed(mixed);
      REQUIRE(op_mixed.NumFactors() == 2);
      REQUIRE(op_mixed.GetHeight(0) == 3);
      REQUIRE(op_mixed.GetWidth(0) == 2);
      REQUIRE(op_mixed.GetHeight(1) == 4);
      REQUIRE(op_mixed.GetWidth(1) == 4);
      REQUIRE(&op_mixed.GetFactor(0) == &D0);
      REQUIRE(&op_mixed.GetFactor(1) == &B0);
      CheckOp("Array<const Operator *>", op_mixed, DenseKron(D0, B0_ref),
              310, RelativeTol(200));

      Array<const DenseMatrix *> dense_arr;
      dense_arr.Append(&D0);
      dense_arr.Append(&D1);
      const KroneckerProductOperator op_dense(dense_arr);
      CheckOp("Array<const DenseMatrix *>", op_dense, DenseKron(D0, D1),
              311, RelativeTol(200));

      Array<const BandMatrix *> band_arr;
      band_arr.Append(&B0);
      band_arr.Append(&B1);
      const KroneckerProductOperator op_band(band_arr);
      CheckOp("Array<const BandMatrix *>", op_band, DenseKron(B0_ref, B1_ref),
              312, RelativeTol(200));
   }

   SECTION("Non-owning factor mutation")
   {
      DenseMatrix A = MakeRandomDense(3, 2, 320);
      DenseMatrix B_ref;
      BandMatrix B = MakeRandomBand(4, 1, 321, B_ref);
      const KroneckerProductOperator op({&A, &B});

      CheckOp("before mutation", op, DenseKron(A, B_ref),
              322, RelativeTol(200));

      A *= real_t(-2.0);
      A(0, 1) += real_t(3.5);
      B_ref(1, 2) += real_t(4.0);
      B.Elem(1, 2) = B_ref(1, 2);

      CheckOp("after mutation", op, DenseKron(A, B_ref),
              322, RelativeTol(200));
   }

   SECTION("Copy, move, and repeatability")
   {
      const DenseMatrix A = MakeRandomDense(4, 3, 330);
      DenseMatrix B_ref;
      const BandMatrix B = MakeRandomBand(5, 1, 331, B_ref);
      const DenseMatrix ref = DenseKron(A, B_ref);

      KroneckerProductOperator src({&A, &B});
      KroneckerProductOperator copy_ctor(src);
      KroneckerProductOperator copy_assign({&A});
      copy_assign = src;

      KroneckerProductOperator move_ctor(std::move(src));
      REQUIRE(src.Height() == 0);
      REQUIRE(src.Width() == 0);

      CheckOp("copy ctor", copy_ctor, ref, 332, RelativeTol(200));
      CheckOp("copy assign", copy_assign, ref, 333, RelativeTol(200));
      CheckOp("move ctor", move_ctor, ref, 334, RelativeTol(200));

      KroneckerProductOperator move_assign({&A});
      move_assign = std::move(copy_ctor);
      REQUIRE(copy_ctor.Height() == 0);
      REQUIRE(copy_ctor.Width() == 0);
      CheckOp("move assign", move_assign, ref, 335, RelativeTol(200));

      // Interleaved calls must not leak scratch state.
      const Vector x1 = MakeRandomVector(move_assign.Width(), 336);
      const Vector x2 = MakeRandomVector(move_assign.Width(), 337);
      const Vector z1 = MakeRandomVector(move_assign.Height(), 338);
      Vector y1(move_assign.Height()), y2(move_assign.Height());
      Vector y1_again(move_assign.Height()), w1(move_assign.Width());
      move_assign.Mult(x1, y1);
      move_assign.MultTranspose(z1, w1);
      move_assign.Mult(x2, y2);
      move_assign.Mult(x1, y1_again);
      REQUIRE(RelativeDiffL2(y1_again, y1) <= RelativeTol(10));
   }

   SECTION("In-place aliasing")
   {
      const DenseMatrix R24 = MakeRandomDense(2, 4, 340);
      DenseMatrix B_ref;
      const BandMatrix B = MakeRandomBand(3, 1, 341, B_ref);
      const DenseMatrix R42 = MakeRandomDense(4, 2, 342);
      const KroneckerProductOperator op({&R24, &B, &R42});

      const int n = op.Width();
      const Vector x = MakeRandomVector(n, 343);
      Vector y_ref(n), w_ref(n);
      op.Mult(x, y_ref);
      op.MultTranspose(x, w_ref);

      Vector buf(x);
      op.Mult(buf, buf);
      REQUIRE(RelativeDiffL2(buf, y_ref) <= RelativeTol(300));

      buf = x;
      Vector view;
      view.MakeRef(buf, 0, n);
      op.MultTranspose(buf, view);
      REQUIRE(RelativeDiffL2(view, w_ref) <= RelativeTol(300));
   }

#ifdef MFEM_USE_EXCEPTIONS
   SECTION("Invalid factor inputs")
   {
      const DenseMatrix B = MakeRandomDense(4, 5, 350);

      // Empty factor lists across all constructor overloads.
      const std::initializer_list<const Operator *> empty_init{};
      REQUIRE_THROWS_AS(KroneckerProductOperator(empty_init), ErrorException);

      const Array<const Operator *> empty_ops;
      REQUIRE_THROWS_AS(KroneckerProductOperator(empty_ops), ErrorException);

      const Array<const DenseMatrix *> empty_dense;
      REQUIRE_THROWS_AS(KroneckerProductOperator(empty_dense), ErrorException);

      const Array<const BandMatrix *> empty_band;
      REQUIRE_THROWS_AS(KroneckerProductOperator(empty_band), ErrorException);

      // Null factor pointers.
      const Operator *null_op = nullptr;
      REQUIRE_THROWS_AS(KroneckerProductOperator({null_op, &B}),
                        ErrorException);

      Array<const DenseMatrix *> null_dense;
      null_dense.Append(&B);
      null_dense.Append(nullptr);
      REQUIRE_THROWS_AS(KroneckerProductOperator(null_dense), ErrorException);

      // Zero-height and zero-width factors.
      const DenseMatrix zero_h(0, 3);
      REQUIRE_THROWS_AS(KroneckerProductOperator({&zero_h, &B}),
                        ErrorException);

      const DenseMatrix zero_w(3, 0);
      REQUIRE_THROWS_AS(KroneckerProductOperator({&B, &zero_w}),
                        ErrorException);

      // Unsupported Operator subclass.
      const IdentityOperator id(3);
      REQUIRE_THROWS_AS(KroneckerProductOperator({&id, &B}), ErrorException);
   }
#endif

#if defined(MFEM_THREAD_SAFE) && defined(MFEM_USE_OPENMP)
   SECTION("Concurrent calls under MFEM_THREAD_SAFE")
   {
      const DenseMatrix A = MakeRandomDense(6, 4, 360);
      DenseMatrix B_ref;
      const BandMatrix B = MakeRandomBand(5, 2, 361, B_ref);
      const DenseMatrix C = MakeRandomDense(3, 5, 362);
      const KroneckerProductOperator op({&A, &B, &C});

      constexpr int num_tasks = 8;
      std::vector<Vector> xs(num_tasks);
      std::vector<Vector> zs(num_tasks);
      std::vector<Vector> ys_ref(num_tasks);
      std::vector<Vector> ws_ref(num_tasks);
      for (int t = 0; t < num_tasks; ++t)
      {
         const size_t idx = static_cast<size_t>(t);
         xs[idx] = MakeRandomVector(op.Width(), 363 + 2 * t);
         zs[idx] = MakeRandomVector(op.Height(), 364 + 2 * t);
         ys_ref[idx].SetSize(op.Height());
         ws_ref[idx].SetSize(op.Width());
         op.Mult(xs[idx], ys_ref[idx]);
         op.MultTranspose(zs[idx], ws_ref[idx]);
         xs[idx].HostRead();
         zs[idx].HostRead();
      }

      std::vector<real_t> fwd_err(num_tasks, real_t(1.0));
      std::vector<real_t> trans_err(num_tasks, real_t(1.0));

      #pragma omp parallel for
      for (int t = 0; t < num_tasks; ++t)
      {
         const size_t idx = static_cast<size_t>(t);
         Vector y(op.Height()), w(op.Width());
         y = kSentinel;
         w = -kSentinel;
         op.Mult(xs[idx], y);
         op.MultTranspose(zs[idx], w);
         fwd_err[idx] = RelativeDiffL2(y, ys_ref[idx]);
         trans_err[idx] = RelativeDiffL2(w, ws_ref[idx]);
      }

      const real_t tol = RelativeTol(10);
      for (int t = 0; t < num_tasks; ++t)
      {
         const size_t idx = static_cast<size_t>(t);
         CAPTURE(t);
         REQUIRE(fwd_err[idx] <= tol);
         REQUIRE(trans_err[idx] <= tol);
      }
   }
#endif
}

TEST_CASE("BandMatrix Mult, MultAtB, and MultABt", "[Linalg][BandMatrix]")
{
   constexpr int n = 5;
   const int bw = GENERATE(0, 1, 2, n - 1);
   const int k = GENERATE(1, 3);
   CAPTURE(n, bw, k);

   DenseMatrix B_ref;
   const BandMatrix B = MakeRandomBand(n, bw, 400 + 10 * bw + k, B_ref);
   const DenseMatrix X_left = MakeRandomDense(n, k, 500 + 10 * bw + k);
   const DenseMatrix X_right = MakeRandomDense(k, n, 600 + 10 * bw + k);
   const real_t tol = RelativeTol(200);

   DenseMatrix Y_left(n, k), Y_left_ref(n, k);
   Y_left = kSentinel;
   Mult(B, X_left, Y_left);
   Mult(B_ref, X_left, Y_left_ref);
   {
      INFO("Mult(BandMatrix, DenseMatrix, DenseMatrix)");
      REQUIRE(RelativeDiffF(Y_left, Y_left_ref) <= tol);
   }

   Y_left = -kSentinel;
   MultAtB(B, X_left, Y_left);
   MultAtB(B_ref, X_left, Y_left_ref);
   {
      INFO("MultAtB(BandMatrix, DenseMatrix, DenseMatrix)");
      REQUIRE(RelativeDiffF(Y_left, Y_left_ref) <= tol);
   }

   DenseMatrix Y_right(k, n), Y_right_ref(k, n);
   Y_right = kSentinel;
   Mult(X_right, B, Y_right);
   Mult(X_right, B_ref, Y_right_ref);
   {
      INFO("Mult(DenseMatrix, BandMatrix, DenseMatrix)");
      REQUIRE(RelativeDiffF(Y_right, Y_right_ref) <= tol);
   }

   Y_right = -kSentinel;
   MultABt(X_right, B, Y_right);
   MultABt(X_right, B_ref, Y_right_ref);
   {
      INFO("MultABt(DenseMatrix, BandMatrix, DenseMatrix)");
      REQUIRE(RelativeDiffF(Y_right, Y_right_ref) <= tol);
   }
}
