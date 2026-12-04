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
#include "mfem.hpp"
// Remove if linalg/kronecker.hpp is already included via mfem.hpp.
#include "linalg/kronecker.hpp"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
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
   int idx = 0;
   for (real_t val : vals)
   {
      v(idx++) = val;
   }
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
   v *= real_t(2.0);
   v -= real_t(1.0);
   return v;
}

DenseMatrix MakeRandomDense(int h, int w, int seed)
{
   DenseMatrix M(h, w);
   Vector view(M.GetData(), h * w);
   view.Randomize(seed);
   view *= real_t(2.0);
   view -= real_t(1.0);
   return M;
}

DenseMatrix MakeIdentityDense(int n)
{
   DenseMatrix I(n, n);
   I = real_t(0.0);
   for (int i = 0; i < n; ++i)
   {
      I(i, i) = real_t(1.0);
   }
   return I;
}

DenseMatrix ZeroOutsideBand(const DenseMatrix &A, int bandwidth)
{
   DenseMatrix M(A.Height(), A.Width());
   M = real_t(0.0);
   for (int i = 0; i < A.Height(); ++i)
   {
      const int j_begin = std::max(0, i - bandwidth);
      const int j_end = std::min(A.Width(), i + bandwidth + 1);
      for (int j = j_begin; j < j_end; ++j)
      {
         M(i, j) = A(i, j);
      }
   }
   return M;
}

BandMatrix MakeBandMatrix(const DenseMatrix &dense, int bandwidth)
{
   // Adjust constructor if BandMatrix uses a different signature
   // (e.g., BandMatrix(dense.Height(), bandwidth) for square-only matrices).
   BandMatrix B(dense.Height(), dense.Width(), bandwidth);
   for (int i = 0; i < dense.Height(); ++i)
   {
      const int j_begin = std::max(0, i - bandwidth);
      const int j_end = std::min(dense.Width(), i + bandwidth + 1);
      for (int j = j_begin; j < j_end; ++j)
      {
         B.Elem(i, j) = dense(i, j);
      }
   }
   return B;
}

// Independent textbook dense Kronecker product: (A kron B) with A outer, B inner.
DenseMatrix DenseKron(const DenseMatrix &A, const DenseMatrix &B)
{
   const int ha = A.Height();
   const int wa = A.Width();
   const int hb = B.Height();
   const int wb = B.Width();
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

// Independent Kronecker product of vectors: (u kron v) with u outer, v inner.
Vector VecKron(const Vector &u, const Vector &v)
{
   Vector out(u.Size() * v.Size());
   for (int i = 0; i < u.Size(); ++i)
   {
      for (int j = 0; j < v.Size(); ++j)
      {
         out(i * v.Size() + j) = u(i) * v(j);
      }
   }
   return out;
}

DenseMatrix TransposeDense(const DenseMatrix &A)
{
   DenseMatrix At(A.Width(), A.Height());
   At.Transpose(A);
   return At;
}

real_t RelativeDiffL2(const Vector &actual, const Vector &expected)
{
   Vector diff(actual);
   diff -= expected;
   const real_t denom = expected.Norml2();
   return (denom > real_t(0.0)) ? (diff.Norml2() / denom) : diff.Norml2();
}

// Thin harness exposing protected TensorModeProduct for direct unit tests.
class TensorModeProductHarness : public KroneckerProductOperatorBase
{
public:
   void CallDense(const Vector &X, const DenseMatrix &D, Vector &Out,
                  size_t outer_size, size_t inner_size)
   {
      FactorMatrix f = D;
      TensorModeProduct(X, f, Out, outer_size, inner_size);
   }

   void CallBand(const Vector &X, const BandMatrix &D, Vector &Out,
                 size_t outer_size, size_t inner_size)
   {
      FactorMatrix f = D;
      TensorModeProduct(X, f, Out, outer_size, inner_size);
   }

   virtual void Mult(const Vector &x, Vector &y) const override {}
};

} // namespace

// =============================================================================
// 1. Direct TensorModeProduct unit tests (DenseMatrix & BandMatrix)
// =============================================================================

TEST_CASE("TensorModeProduct exact golden and stride verification",
          "[Linalg][KroneckerProductOperator]")
{
   TensorModeProductHarness harness;

   SECTION("Hand-calculated golden test with outer=2, mode=2x3, inner=2")
   {
      const DenseMatrix D = MakeDenseMatrix(2, 3,
      {
         real_t(1), real_t(2), real_t(-1),
         real_t(3), real_t(0), real_t(4)
      });
      const Vector X = MakeVector(
      {
         real_t(1), real_t(2), real_t(3), real_t(-1), real_t(4), real_t(5),
         real_t(-2), real_t(1), real_t(0), real_t(3), real_t(2), real_t(-4)
      });
      const Vector expected = MakeVector(
      {
         real_t(3), real_t(-5), real_t(19), real_t(26),
         real_t(-4), real_t(11), real_t(2), real_t(-13)
      });

      Vector out(8);
      out = kSentinel;
      harness.CallDense(X, D, out, 2, 2);

      for (int i = 0; i < expected.Size(); ++i)
      {
         CAPTURE(i);
         REQUIRE(out(i) == MFEM_Approx(expected(i), RelativeTol(10)));
      }
   }

   SECTION("DenseMatrix stride and boundary size sweep vs I kron D kron I")
   {
      const int outer = GENERATE(1, 2, 7, 8, 9);
      const int inner = GENERATE(1, 2, 7, 8, 9);
      const int h = GENERATE(1, 3, 8);
      const int w = GENERATE(1, 4, 9);
      CAPTURE(outer, inner, h, w);

      const DenseMatrix D = MakeRandomDense(h, w, 101 + outer * 13 + inner);
      const Vector X = MakeRandomVector(outer * w * inner, 202 + h * 7 + w);

      Vector out(outer * h * inner);
      out = kSentinel;
      harness.CallDense(X, D, out,
                        static_cast<size_t>(outer),
                        static_cast<size_t>(inner));

      const DenseMatrix ref_mat = DenseKronAll(
      {
         MakeIdentityDense(outer), D, MakeIdentityDense(inner)
      });
      Vector ref(outer * h * inner);
      ref_mat.Mult(X, ref);

      REQUIRE(RelativeDiffL2(out, ref) <= RelativeTol(200));
   }

   SECTION("BandMatrix bandwidth boundaries and unsigned underflow guards")
   {
      const int n = GENERATE(1, 2, 5, 8, 9);
      const int bw = GENERATE(0, 1, 2, 3, 7, 12);
      const int outer = GENERATE(1, 3);
      const int inner = GENERATE(1, 4);
      CAPTURE(n, bw, outer, inner);

      const DenseMatrix raw = MakeRandomDense(n, n, 303 + n * 17 + bw);
      const DenseMatrix masked = ZeroOutsideBand(raw, bw);
      const BandMatrix B = MakeBandMatrix(raw, bw);
      const Vector X = MakeRandomVector(outer * n * inner, 404 + outer + inner);

      Vector out_band(outer * n * inner);
      Vector out_dense(outer * n * inner);
      out_band = kSentinel;
      out_dense = -kSentinel;

      harness.CallBand(X, B, out_band,
                       static_cast<size_t>(outer),
                       static_cast<size_t>(inner));
      harness.CallDense(X, masked, out_dense,
                        static_cast<size_t>(outer),
                        static_cast<size_t>(inner));

      REQUIRE(RelativeDiffL2(out_band, out_dense) <= RelativeTol(100));
   }
}

// =============================================================================
// 2. Hand-calculated golden tests (ordering, non-commutativity, API)
// =============================================================================

TEST_CASE("KroneckerProductOperator exact hand-calculated golden tests",
          "[Linalg][KroneckerProductOperator]")
{
   SECTION("N=2 rectangular (2x3) kron (2x2), CTAD, and Operator polymorphism")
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
      const Vector expected = MakeVector(
      {
         real_t(21), real_t(-20), real_t(-40), real_t(277)
      });

      KroneckerProductOperator op(A, B); // Tests CTAD for N=2.
      const Operator &base_op = op;      // Tests polymorphic dispatch.

      REQUIRE(op.Height() == 4);
      REQUIRE(op.Width() == 6);
      REQUIRE(base_op.Height() == 4);
      REQUIRE(base_op.Width() == 6);

      Vector y(4), y_poly(4);
      y = kSentinel;
      y_poly = -kSentinel;

      op.Mult(x, y);
      base_op.Mult(x, y_poly);

      for (int i = 0; i < 4; ++i)
      {
         CAPTURE(i);
         REQUIRE(y(i) == MFEM_Approx(expected(i), RelativeTol(10)));
         REQUIRE(y_poly(i) == MFEM_Approx(expected(i), RelativeTol(10)));
      }
   }

   SECTION("N=2 non-commutativity: P kron Q != Q kron P")
   {
      const DenseMatrix P = MakeDenseMatrix(2, 2,
      {
         real_t(1), real_t(2),
         real_t(3), real_t(4)
      });
      const DenseMatrix Q = MakeDenseMatrix(2, 2,
      {
         real_t(0), real_t(5),
         real_t(-1), real_t(2)
      });
      const Vector v = MakeVector(
      {
         real_t(1), real_t(-2), real_t(3), real_t(4)
      });
      const Vector exp_pq = MakeVector(
      {
         real_t(30), real_t(5), real_t(50), real_t(5)
      });
      const Vector exp_qp = MakeVector(
      {
         real_t(55), real_t(125), real_t(25), real_t(55)
      });

      const KroneckerProductOperator<2> op_pq(P, Q);
      const KroneckerProductOperator<2> op_qp(Q, P);

      Vector y_pq(4), y_qp(4);
      y_pq = kSentinel;
      y_qp = kSentinel;

      op_pq.Mult(v, y_pq);
      op_qp.Mult(v, y_qp);

      for (int i = 0; i < 4; ++i)
      {
         CAPTURE(i);
         REQUIRE(y_pq(i) == MFEM_Approx(exp_pq(i), RelativeTol(10)));
         REQUIRE(y_qp(i) == MFEM_Approx(exp_qp(i), RelativeTol(10)));
      }
   }

   SECTION("N=3 exact golden test exercising outer, middle, and inner modes")
   {
      const DenseMatrix A = MakeDenseMatrix(2, 2,
      {
         real_t(1), real_t(2),
         real_t(-1), real_t(3)
      });
      const DenseMatrix B = MakeDenseMatrix(2, 2,
      {
         real_t(2), real_t(-1),
         real_t(0), real_t(4)
      });
      const DenseMatrix C = MakeDenseMatrix(2, 2,
      {
         real_t(3), real_t(1),
         real_t(-2), real_t(5)
      });
      const Vector x = MakeVector(
      {
         real_t(1), real_t(-1), real_t(2), real_t(0),
         real_t(-3), real_t(4), real_t(1), real_t(2)
      });
      const Vector expected = MakeVector(
      {
         real_t(-32), real_t(78), real_t(64), real_t(48),
         real_t(-43), real_t(142), real_t(36), real_t(112)
      });

      const KroneckerProductOperator op(A, B, C);
      REQUIRE(op.Height() == 8);
      REQUIRE(op.Width() == 8);

      Vector y(8);
      y = kSentinel;
      op.Mult(x, y);

      for (int i = 0; i < 8; ++i)
      {
         CAPTURE(i);
         REQUIRE(y(i) == MFEM_Approx(expected(i), RelativeTol(20)));
      }
   }
}

// =============================================================================
// 3. Dense reference oracle across N=1..4, shapes, blow-up, and variant mixes
// =============================================================================

TEST_CASE("KroneckerProductOperator N=1 single-factor degenerate cases",
          "[Linalg][KroneckerProductOperator]")
{
   SECTION("DenseMatrix shapes including 1x1, row, column, tall, wide")
   {
      const int h = GENERATE(1, 2, 5, 9);
      const int w = GENERATE(1, 2, 4, 8);
      CAPTURE(h, w);

      const DenseMatrix A = MakeRandomDense(h, w, 501 + h * 11 + w);
      const Vector x = MakeRandomVector(w, 601 + h + w * 7);

      const KroneckerProductOperator<1> op(A);
      REQUIRE(op.Height() == h);
      REQUIRE(op.Width() == w);

      Vector y(h), ref(h);
      y = kSentinel;
      op.Mult(x, y);
      A.Mult(x, ref);

      REQUIRE(RelativeDiffL2(y, ref) <= RelativeTol(100));
   }

   SECTION("BandMatrix N=1 across bandwidths")
   {
      const int n = GENERATE(1, 3, 8, 9);
      const int bw = GENERATE(0, 1, 2, 10);
      CAPTURE(n, bw);

      const DenseMatrix raw = MakeRandomDense(n, n, 701 + n * 13 + bw);
      const DenseMatrix masked = ZeroOutsideBand(raw, bw);
      const BandMatrix B = MakeBandMatrix(raw, bw);
      const Vector x = MakeRandomVector(n, 801 + n + bw);

      const KroneckerProductOperator<1> op(B);
      REQUIRE(op.Height() == n);
      REQUIRE(op.Width() == n);

      Vector y(n), ref(n);
      y = kSentinel;
      op.Mult(x, y);
      masked.Mult(x, ref);

      REQUIRE(RelativeDiffL2(y, ref) <= RelativeTol(100));
   }
}

TEST_CASE("KroneckerProductOperator N=2 shapes, intermediate blow-up, and mixes",
          "[Linalg][KroneckerProductOperator]")
{
   SECTION("Rectangular shapes including intermediate tensor blow-up")
   {
      // Note: (7x2) kron (2x8) has input=16, output=14, intermediate=56 or 4!
      // (2x8) kron (7x2) mirrors the reverse contraction order.
      const int case_id = GENERATE(0, 1, 2, 3, 4, 5, 6);
      const int h0_list[] = {1, 1, 4, 5, 2, 7, 2};
      const int w0_list[] = {1, 4, 1, 2, 5, 2, 8};
      const int h1_list[] = {1, 3, 3, 4, 3, 2, 7};
      const int w1_list[] = {1, 2, 5, 2, 6, 8, 2};

      const int h0 = h0_list[case_id];
      const int w0 = w0_list[case_id];
      const int h1 = h1_list[case_id];
      const int w1 = w1_list[case_id];
      CAPTURE(case_id, h0, w0, h1, w1);

      const DenseMatrix A = MakeRandomDense(h0, w0, 901 + case_id * 10);
      const DenseMatrix B = MakeRandomDense(h1, w1, 902 + case_id * 10);
      const Vector x = MakeRandomVector(w0 * w1, 903 + case_id * 10);

      const KroneckerProductOperator<2> op(A, B);
      REQUIRE(op.Height() == h0 * h1);
      REQUIRE(op.Width() == w0 * w1);

      Vector y(op.Height()), ref(op.Height());
      y = kSentinel;
      op.Mult(x, y);
      DenseKron(A, B).Mult(x, ref);

      REQUIRE(RelativeDiffL2(y, ref) <= RelativeTol(200));
   }

   SECTION("All DenseMatrix and BandMatrix variant combinations")
   {
      const int n0 = 7;
      const int n1 = 9;
      const int bw0 = 2;
      const int bw1 = 1;

      const DenseMatrix raw0 = MakeRandomDense(n0, n0, 1001);
      const DenseMatrix raw1 = MakeRandomDense(n1, n1, 1002);
      const DenseMatrix D0 = ZeroOutsideBand(raw0, bw0);
      const DenseMatrix D1 = ZeroOutsideBand(raw1, bw1);
      const BandMatrix B0 = MakeBandMatrix(raw0, bw0);
      const BandMatrix B1 = MakeBandMatrix(raw1, bw1);

      const Vector x = MakeRandomVector(n0 * n1, 1003);
      Vector ref(n0 * n1);
      DenseKron(D0, D1).Mult(x, ref);

      const KroneckerProductOperator<2> op_dd(D0, D1);
      const KroneckerProductOperator<2> op_db(D0, B1);
      const KroneckerProductOperator<2> op_bd(B0, D1);
      const KroneckerProductOperator<2> op_bb(B0, B1);

      Vector y(n0 * n1);

      y = kSentinel;
      op_dd.Mult(x, y);
      INFO("Combination: (Dense, Dense)");
      REQUIRE(RelativeDiffL2(y, ref) <= RelativeTol(200));

      y = kSentinel;
      op_db.Mult(x, y);
      INFO("Combination: (Dense, Band)");
      REQUIRE(RelativeDiffL2(y, ref) <= RelativeTol(200));

      y = kSentinel;
      op_bd.Mult(x, y);
      INFO("Combination: (Band, Dense)");
      REQUIRE(RelativeDiffL2(y, ref) <= RelativeTol(200));

      y = kSentinel;
      op_bb.Mult(x, y);
      INFO("Combination: (Band, Band)");
      REQUIRE(RelativeDiffL2(y, ref) <= RelativeTol(200));
   }
}

TEST_CASE("KroneckerProductOperator N=3 and N=4 dense oracle and variant mixes",
          "[Linalg][KroneckerProductOperator]")
{
   SECTION("N=3 mixed rectangular shapes, size-1 modes, and blow-up")
   {
      const int case_id = GENERATE(0, 1, 2, 3, 4);
      const int h0_list[] = {1, 3, 3, 6, 2};
      const int w0_list[] = {1, 2, 4, 2, 5};
      const int h1_list[] = {3, 1, 4, 2, 5};
      const int w1_list[] = {4, 1, 2, 7, 2};
      const int h2_list[] = {2, 4, 1, 5, 3};
      const int w2_list[] = {5, 3, 1, 2, 6};

      const int h0 = h0_list[case_id], w0 = w0_list[case_id];
      const int h1 = h1_list[case_id], w1 = w1_list[case_id];
      const int h2 = h2_list[case_id], w2 = w2_list[case_id];
      CAPTURE(case_id, h0, w0, h1, w1, h2, w2);

      const DenseMatrix A = MakeRandomDense(h0, w0, 1101 + case_id * 10);
      const DenseMatrix B = MakeRandomDense(h1, w1, 1102 + case_id * 10);
      const DenseMatrix C = MakeRandomDense(h2, w2, 1103 + case_id * 10);
      const Vector x = MakeRandomVector(w0 * w1 * w2, 1104 + case_id * 10);

      const KroneckerProductOperator<3> op(A, B, C);
      REQUIRE(op.Height() == h0 * h1 * h2);
      REQUIRE(op.Width() == w0 * w1 * w2);

      Vector y(op.Height()), ref(op.Height());
      y = kSentinel;
      op.Mult(x, y);
      DenseKronAll({A, B, C}).Mult(x, ref);

      REQUIRE(RelativeDiffL2(y, ref) <= RelativeTol(300));
   }

   SECTION("N=3 mixed DenseMatrix and BandMatrix combinations")
   {
      const int n0 = 4, n1 = 5, n2 = 6;
      const DenseMatrix r0 = MakeRandomDense(n0, n0, 1201);
      const DenseMatrix r1 = MakeRandomDense(n1, n1, 1202);
      const DenseMatrix r2 = MakeRandomDense(n2, n2, 1203);

      const DenseMatrix D0 = ZeroOutsideBand(r0, 1);
      const DenseMatrix D1 = ZeroOutsideBand(r1, 2);
      const DenseMatrix D2 = ZeroOutsideBand(r2, 0);
      const BandMatrix B0 = MakeBandMatrix(r0, 1);
      const BandMatrix B1 = MakeBandMatrix(r1, 2);
      const BandMatrix B2 = MakeBandMatrix(r2, 0);

      const Vector x = MakeRandomVector(n0 * n1 * n2, 1204);
      Vector ref(n0 * n1 * n2);
      DenseKronAll({D0, D1, D2}).Mult(x, ref);

      Vector y(n0 * n1 * n2);

      const KroneckerProductOperator<3> op_bbb(B0, B1, B2);
      y = kSentinel;
      op_bbb.Mult(x, y);
      INFO("Combination: (Band, Band, Band)");
      REQUIRE(RelativeDiffL2(y, ref) <= RelativeTol(300));

      const KroneckerProductOperator<3> op_dbd(D0, B1, D2);
      y = kSentinel;
      op_dbd.Mult(x, y);
      INFO("Combination: (Dense, Band, Dense)");
      REQUIRE(RelativeDiffL2(y, ref) <= RelativeTol(300));

      const KroneckerProductOperator<3> op_bdb(B0, D1, B2);
      y = kSentinel;
      op_bdb.Mult(x, y);
      INFO("Combination: (Band, Dense, Band)");
      REQUIRE(RelativeDiffL2(y, ref) <= RelativeTol(300));
   }

   SECTION("N=4 higher-order space-time tensor with mixed factors")
   {
      const DenseMatrix A = MakeRandomDense(3, 2, 1301);
      const DenseMatrix raw_b = MakeRandomDense(4, 4, 1302);
      const DenseMatrix B_dense = ZeroOutsideBand(raw_b, 1);
      const BandMatrix B_band = MakeBandMatrix(raw_b, 1);
      const DenseMatrix C = MakeRandomDense(2, 3, 1303);
      const DenseMatrix raw_d = MakeRandomDense(3, 3, 1304);
      const DenseMatrix D_dense = ZeroOutsideBand(raw_d, 2);
      const BandMatrix D_band = MakeBandMatrix(raw_d, 2);

      const KroneckerProductOperator<4> op(A, B_band, C, D_band);
      REQUIRE(op.Height() == 3 * 4 * 2 * 3);
      REQUIRE(op.Width() == 2 * 4 * 3 * 3);

      const Vector x = MakeRandomVector(op.Width(), 1305);
      Vector y(op.Height()), ref(op.Height());
      y = kSentinel;
      op.Mult(x, y);
      DenseKronAll({A, B_dense, C, D_dense}).Mult(x, ref);

      REQUIRE(RelativeDiffL2(y, ref) <= RelativeTol(400));
   }
}

// =============================================================================
// 4. BandMatrix edge cases: asymmetric bands & bandwidth sweep
// =============================================================================

TEST_CASE("KroneckerProductOperator BandMatrix bandwidth edge cases",
          "[Linalg][KroneckerProductOperator]")
{
   const int bw0 = GENERATE(0, 1, 3, 5, 8);
   const int bw1 = GENERATE(0, 1, 2, 6);
   const int n0 = 6;
   const int n1 = 5;
   CAPTURE(bw0, bw1, n0, n1);

   // Asymmetric values inside band catch accidental Elem(n, m) transposes.
   const DenseMatrix raw0 = MakeRandomDense(n0, n0, 1401 + bw0);
   const DenseMatrix raw1 = MakeRandomDense(n1, n1, 1402 + bw1);
   const DenseMatrix M0 = ZeroOutsideBand(raw0, bw0);
   const DenseMatrix M1 = ZeroOutsideBand(raw1, bw1);
   const BandMatrix B0 = MakeBandMatrix(raw0, bw0);
   const BandMatrix B1 = MakeBandMatrix(raw1, bw1);

   const KroneckerProductOperator<2> op_band(B0, B1);
   const KroneckerProductOperator<2> op_dense(M0, M1);

   const Vector x = MakeRandomVector(n0 * n1, 1403 + bw0 * 7 + bw1);
   Vector y_band(n0 * n1), y_dense(n0 * n1), ref(n0 * n1);
   y_band = kSentinel;
   y_dense = -kSentinel;

   op_band.Mult(x, y_band);
   op_dense.Mult(x, y_dense);
   DenseKron(M0, M1).Mult(x, ref);

   REQUIRE(RelativeDiffL2(y_band, ref) <= RelativeTol(200));
   REQUIRE(RelativeDiffL2(y_band, y_dense) <= RelativeTol(100));
}

// =============================================================================
// 5. Zero, identity, and extreme scale stability
// =============================================================================

TEST_CASE("KroneckerProductOperator zero, identity, and extreme scales",
          "[Linalg][KroneckerProductOperator]")
{
   SECTION("Zero input vector overwrites sentinel output with exact zeros")
   {
      const DenseMatrix A = MakeRandomDense(4, 3, 1501);
      const DenseMatrix B = MakeRandomDense(5, 4, 1502);
      const KroneckerProductOperator<2> op(A, B);

      Vector x(op.Width());
      x = real_t(0.0);
      Vector y(op.Height());
      y = kSentinel;

      op.Mult(x, y);
      REQUIRE(y.Normlinf() == real_t(0.0));
   }

   SECTION("Single zero factor produces exact zero output")
   {
      const int zero_mode = GENERATE(0, 1, 2);
      CAPTURE(zero_mode);

      DenseMatrix A = MakeRandomDense(3, 2, 1510);
      DenseMatrix B = MakeRandomDense(2, 4, 1511);
      DenseMatrix C = MakeRandomDense(4, 3, 1512);
      if (zero_mode == 0) { A = real_t(0.0); }
      if (zero_mode == 1) { B = real_t(0.0); }
      if (zero_mode == 2) { C = real_t(0.0); }

      const KroneckerProductOperator<3> op(A, B, C);
      const Vector x = MakeRandomVector(op.Width(), 1513);
      Vector y(op.Height());
      y = kSentinel;

      op.Mult(x, y);
      REQUIRE(y.Normlinf() == real_t(0.0));
   }

   SECTION("Identity factors preserve input and isolate middle mode")
   {
      const DenseMatrix I3 = MakeIdentityDense(3);
      const DenseMatrix I4 = MakeIdentityDense(4);
      const DenseMatrix B = MakeRandomDense(5, 2, 1520);

      // (I3 kron I4) x == x
      const KroneckerProductOperator<2> op_id(I3, I4);
      const Vector x_id = MakeRandomVector(12, 1521);
      Vector y_id(12);
      y_id = kSentinel;
      op_id.Mult(x_id, y_id);
      REQUIRE(RelativeDiffL2(y_id, x_id) <= RelativeTol(10));

      // (I3 kron B kron I4) x matches dense reference
      const KroneckerProductOperator<3> op_mid(I3, B, I4);
      const Vector x_mid = MakeRandomVector(3 * 2 * 4, 1522);
      Vector y_mid(3 * 5 * 4), ref_mid(3 * 5 * 4);
      y_mid = kSentinel;
      op_mid.Mult(x_mid, y_mid);
      DenseKronAll({I3, B, I4}).Mult(x_mid, ref_mid);
      REQUIRE(RelativeDiffL2(y_mid, ref_mid) <= RelativeTol(100));
   }

   SECTION("Very small and very large magnitudes preserve relative accuracy")
   {
#ifdef MFEM_USE_SINGLE
      const real_t scale = GENERATE(real_t(1e-12), real_t(1e+12));
#else
      const real_t scale = GENERATE(real_t(1e-30), real_t(1e+30));
#endif
      CAPTURE(scale);

      const DenseMatrix A = MakeRandomDense(4, 3, 1530);
      const DenseMatrix raw_b = MakeRandomDense(5, 5, 1531);
      const DenseMatrix B_dense = ZeroOutsideBand(raw_b, 1);
      const BandMatrix B_band = MakeBandMatrix(raw_b, 1);

      const KroneckerProductOperator<2> op(A, B_band);
      Vector x = MakeRandomVector(op.Width(), 1532);
      x *= scale;

      Vector y(op.Height()), ref(op.Height());
      y = kSentinel;
      op.Mult(x, y);
      DenseKron(A, B_dense).Mult(x, ref);

      REQUIRE(ref.Norml2() > real_t(0.0));
      Vector diff(y);
      diff -= ref;
      const real_t rel_err = diff.Norml2() / ref.Norml2();
      REQUIRE(rel_err <= RelativeTol(200));
   }
}

// =============================================================================
// 6. Ownership isolation, const repeatability, and in-place aliasing
// =============================================================================

TEST_CASE("KroneckerProductOperator ownership, repeatability, and aliasing",
          "[Linalg][KroneckerProductOperator]")
{
   SECTION("Deep-copy isolation: mutating source matrices does not affect op")
   {
      DenseMatrix A = MakeRandomDense(3, 4, 1601);
      DenseMatrix raw_b = MakeRandomDense(5, 5, 1602);
      const DenseMatrix B_ref = ZeroOutsideBand(raw_b, 1);
      BandMatrix B = MakeBandMatrix(raw_b, 1);

      const KroneckerProductOperator<2> op(A, B);

      // Mutate original DenseMatrix and BandMatrix after construction.
      A = real_t(0.0);
      for (int i = 0; i < B.Height(); ++i)
      {
         const int j_begin = std::max(0, i - 1);
         const int j_end = std::min(B.Width(), i + 2);
         for (int j = j_begin; j < j_end; ++j)
         {
            B.Elem(i, j) = real_t(-77.0);
         }
      }

      const Vector x = MakeRandomVector(op.Width(), 1603);
      Vector y(op.Height()), ref(op.Height());
      y = kSentinel;
      op.Mult(x, y);

      const DenseMatrix A_orig = MakeRandomDense(3, 4, 1601);
      DenseKron(A_orig, B_ref).Mult(x, ref);
      REQUIRE(RelativeDiffL2(y, ref) <= RelativeTol(200));
   }

   SECTION("Repeated interleaved calls on const op never leak internal state")
   {
      const DenseMatrix A = MakeRandomDense(4, 3, 1610);
      const DenseMatrix raw_b = MakeRandomDense(5, 5, 1611);
      const BandMatrix B = MakeBandMatrix(raw_b, 2);
      const DenseMatrix C = MakeRandomDense(3, 4, 1612);

      const KroneckerProductOperator<3> op(A, B, C);
      const Vector x1 = MakeRandomVector(op.Width(), 1613);
      const Vector x2 = MakeRandomVector(op.Width(), 1614);

      Vector y1_first(op.Height());
      Vector y2(op.Height());
      Vector y1_second(op.Height());
      y1_first = kSentinel;
      y2 = -kSentinel;
      y1_second = real_t(42.0);

      op.Mult(x1, y1_first);
      op.Mult(x2, y2);
      op.Mult(x1, y1_second);

      // Repeat call with identical input must match bit-for-bit.
      Vector diff(y1_second);
      diff -= y1_first;
      REQUIRE(diff.Normlinf() == real_t(0.0));
   }

   SECTION("In-place aliasing (op.Mult(x, x)) for square N=1, 2, 3")
   {
      const DenseMatrix A = MakeRandomDense(3, 3, 1620);
      const DenseMatrix B = MakeRandomDense(4, 4, 1621);
      const DenseMatrix C = MakeRandomDense(3, 3, 1622);

      // N=1
      {
         const KroneckerProductOperator<1> op1(A);
         const Vector x_orig = MakeRandomVector(op1.Width(), 1623);
         Vector y_ref(op1.Height());
         op1.Mult(x_orig, y_ref);

         Vector x_inplace(x_orig);
         op1.Mult(x_inplace, x_inplace);
         INFO("In-place aliasing N=1");
         REQUIRE(RelativeDiffL2(x_inplace, y_ref) <= RelativeTol(100));
      }

      // N=2
      {
         const KroneckerProductOperator<2> op2(A, B);
         const Vector x_orig = MakeRandomVector(op2.Width(), 1624);
         Vector y_ref(op2.Height());
         op2.Mult(x_orig, y_ref);

         Vector x_inplace(x_orig);
         op2.Mult(x_inplace, x_inplace);
         INFO("In-place aliasing N=2");
         REQUIRE(RelativeDiffL2(x_inplace, y_ref) <= RelativeTol(100));
      }

      // N=3
      {
         const KroneckerProductOperator<3> op3(A, B, C);
         const Vector x_orig = MakeRandomVector(op3.Width(), 1625);
         Vector y_ref(op3.Height());
         op3.Mult(x_orig, y_ref);

         Vector x_inplace(x_orig);
         op3.Mult(x_inplace, x_inplace);
         INFO("In-place aliasing N=3");
         REQUIRE(RelativeDiffL2(x_inplace, y_ref) <= RelativeTol(100));
      }
   }
}

// =============================================================================
// 7. Scale-free algebraic & metamorphic invariants at larger sizes
// =============================================================================

TEST_CASE("KroneckerProductOperator algebraic invariants at scale",
          "[Linalg][KroneckerProductOperator]")
{
   SECTION("Rank-1 separable action: (A kron B kron C)(u kron v kron w)")
   {
      // Larger 3D rectangular + banded sizes (power-of-two neighborhoods).
      const DenseMatrix A = MakeRandomDense(17, 15, 1701);
      const DenseMatrix raw_b = MakeRandomDense(9, 9, 1702);
      const DenseMatrix B_dense = ZeroOutsideBand(raw_b, 2);
      const BandMatrix B_band = MakeBandMatrix(raw_b, 2);
      const DenseMatrix C = MakeRandomDense(13, 8, 1703);

      const Vector u = MakeRandomVector(15, 1704);
      const Vector v = MakeRandomVector(9, 1705);
      const Vector w = MakeRandomVector(8, 1706);

      const Vector x = VecKron(VecKron(u, v), w);
      Vector Au(17), Bv(9), Cw(13);
      A.Mult(u, Au);
      B_dense.Mult(v, Bv);
      C.Mult(w, Cw);
      const Vector expected = VecKron(VecKron(Au, Bv), Cw);

      const KroneckerProductOperator<3> op(A, B_band, C);
      Vector y(op.Height());
      y = kSentinel;
      op.Mult(x, y);

      REQUIRE(RelativeDiffL2(y, expected) <= RelativeTol(500));
   }

   SECTION("Linearity: K(alpha*x + beta*z) == alpha*K(x) + beta*K(z)")
   {
      const DenseMatrix A = MakeRandomDense(9, 7, 1710);
      const DenseMatrix raw_b = MakeRandomDense(8, 8, 1711);
      const BandMatrix B = MakeBandMatrix(raw_b, 3);
      const DenseMatrix C = MakeRandomDense(7, 9, 1712);

      const KroneckerProductOperator<3> op(A, B, C);
      const Vector x = MakeRandomVector(op.Width(), 1713);
      const Vector z = MakeRandomVector(op.Width(), 1714);

      const real_t alpha = real_t(2.75);
      const real_t beta = real_t(-1.35);

      Vector combo(op.Width());
      add(alpha, x, beta, z, combo);

      Vector Kx(op.Height()), Kz(op.Height()), Kcombo(op.Height());
      Kx = kSentinel;
      Kz = kSentinel;
      Kcombo = kSentinel;

      op.Mult(x, Kx);
      op.Mult(z, Kz);
      op.Mult(combo, Kcombo);

      Vector expected(op.Height());
      add(alpha, Kx, beta, Kz, expected);

      REQUIRE(RelativeDiffL2(Kcombo, expected) <= RelativeTol(500));
   }

   SECTION("Mixed-product property: (A kron B)(C kron D)x == (AC kron BD)x")
   {
      const DenseMatrix A = MakeRandomDense(5, 4, 1720);
      const DenseMatrix B = MakeRandomDense(6, 3, 1721);
      const DenseMatrix C = MakeRandomDense(4, 7, 1722);
      const DenseMatrix D = MakeRandomDense(3, 5, 1723);

      DenseMatrix AC(5, 7), BD(6, 5);
      Mult(A, C, AC);
      Mult(B, D, BD);

      const KroneckerProductOperator<2> op_ab(A, B);
      const KroneckerProductOperator<2> op_cd(C, D);
      const KroneckerProductOperator<2> op_acbd(AC, BD);

      const Vector x = MakeRandomVector(op_cd.Width(), 1724);
      Vector tmp(op_cd.Height()), y_composed(op_ab.Height());
      Vector y_combined(op_acbd.Height());
      tmp = kSentinel;
      y_composed = kSentinel;
      y_combined = -kSentinel;

      op_cd.Mult(x, tmp);
      op_ab.Mult(tmp, y_composed);
      op_acbd.Mult(x, y_combined);

      REQUIRE(RelativeDiffL2(y_composed, y_combined) <= RelativeTol(500));
   }

   SECTION("Adjoint consistency: <K x, z> == <x, K^T z> with BandMatrix")
   {
      const DenseMatrix A = MakeRandomDense(9, 7, 1730);
      const DenseMatrix raw_b = MakeRandomDense(8, 8, 1731);
      const BandMatrix B = MakeBandMatrix(raw_b, 2);
      const DenseMatrix raw_bt = TransposeDense(raw_b);
      const BandMatrix Bt = MakeBandMatrix(raw_bt, 2);
      const DenseMatrix C = MakeRandomDense(6, 8, 1732);

      const DenseMatrix At = TransposeDense(A);
      const DenseMatrix Ct = TransposeDense(C);

      const KroneckerProductOperator<3> K(A, B, C);
      const KroneckerProductOperator<3> Kt(At, Bt, Ct);

      const Vector x = MakeRandomVector(K.Width(), 1733);
      const Vector z = MakeRandomVector(K.Height(), 1734);

      Vector Kx(K.Height()), Ktz(Kt.Height());
      Kx = kSentinel;
      Ktz = -kSentinel;

      K.Mult(x, Kx);
      Kt.Mult(z, Ktz);

      const real_t lhs = Kx * z;
      const real_t rhs = x * Ktz;
      const real_t tol = RelativeTol(500);
      REQUIRE(lhs == MFEM_Approx(rhs, tol));
   }

   SECTION("Associativity: (A kron B) kron C == A kron (B kron C) == (A,B,C)")
   {
      const DenseMatrix A = MakeRandomDense(3, 2, 1740);
      const DenseMatrix B = MakeRandomDense(4, 3, 1741);
      const DenseMatrix C = MakeRandomDense(2, 5, 1742);

      const DenseMatrix AB = DenseKron(A, B);
      const DenseMatrix BC = DenseKron(B, C);

      const KroneckerProductOperator<3> op_abc(A, B, C);
      const KroneckerProductOperator<2> op_ab_c(AB, C);
      const KroneckerProductOperator<2> op_a_bc(A, BC);

      const Vector x = MakeRandomVector(op_abc.Width(), 1743);
      Vector y_abc(op_abc.Height());
      Vector y_ab_c(op_abc.Height());
      Vector y_a_bc(op_abc.Height());
      y_abc = kSentinel;
      y_ab_c = kSentinel;
      y_a_bc = kSentinel;

      op_abc.Mult(x, y_abc);
      op_ab_c.Mult(x, y_ab_c);
      op_a_bc.Mult(x, y_a_bc);

      REQUIRE(RelativeDiffL2(y_abc, y_ab_c) <= RelativeTol(300));
      REQUIRE(RelativeDiffL2(y_abc, y_a_bc) <= RelativeTol(300));
   }
}
