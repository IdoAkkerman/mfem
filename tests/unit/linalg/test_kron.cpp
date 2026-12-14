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
#include "linalg/kronecker.hpp"

#include <algorithm>
#include <initializer_list>
#include <limits>
#include <memory>
#include <type_traits>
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
   const int n = dense.Height();
   BandMatrix B(n, bandwidth);
   for (int i = 0; i < n; ++i)
   {
      const int j_begin = std::max(0, i - bandwidth);
      const int j_end = std::min(n, i + bandwidth + 1);
      for (int j = j_begin; j < j_end; ++j)
      {
         B.Elem(i, j) = dense(i, j);
      }
   }
   return B;
}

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

real_t RelativeDiffL2(const Vector &actual, const Vector &expected)
{
   Vector diff(actual);
   diff -= expected;
   const real_t denom = expected.Norml2();
   return (denom > real_t(0.0)) ? (diff.Norml2() / denom) : diff.Norml2();
}

void CheckOp(const Operator &op, const DenseMatrix &ref, int seed, real_t tol)
{
   REQUIRE(op.Height() == ref.Height());
   REQUIRE(op.Width() == ref.Width());

   {
      const Vector x = MakeRandomVector(op.Width(), seed);
      Vector y(op.Height()), y_ref(op.Height());
      y = kSentinel;
      op.Mult(x, y);
      ref.Mult(x, y_ref);
      INFO("Mult");
      REQUIRE(RelativeDiffL2(y, y_ref) <= tol);
   }

   {
      const Vector z = MakeRandomVector(op.Height(), seed + 1);
      Vector w(op.Width()), w_ref(op.Width());
      w = -kSentinel;
      op.MultTranspose(z, w);
      ref.MultTranspose(z, w_ref);
      INFO("MultTranspose");
      REQUIRE(RelativeDiffL2(w, w_ref) <= tol);
   }
}

void CheckAlias(const Operator &op, int seed, real_t tol)
{
   const int n = op.Width();
   REQUIRE(op.Height() == n);

   const Vector x_orig = MakeRandomVector(n, seed);
   Vector y_ref(n), w_ref(n);
   op.Mult(x_orig, y_ref);
   op.MultTranspose(x_orig, w_ref);

   {
      Vector buf(x_orig);
      op.Mult(buf, buf);
      INFO("Mult same object");
      REQUIRE(RelativeDiffL2(buf, y_ref) <= tol);
   }

   {
      Vector buf(x_orig);
      Vector view(buf.GetData(), n);
      op.Mult(buf, view);
      INFO("Mult aliased view");
      REQUIRE(RelativeDiffL2(view, y_ref) <= tol);
   }

   {
      Vector buf(x_orig);
      op.MultTranspose(buf, buf);
      INFO("MultTranspose same object");
      REQUIRE(RelativeDiffL2(buf, w_ref) <= tol);
   }

   {
      Vector buf(x_orig);
      Vector view(buf.GetData(), n);
      op.MultTranspose(buf, view);
      INFO("MultTranspose aliased view");
      REQUIRE(RelativeDiffL2(view, w_ref) <= tol);
   }
}

TEST_CASE("TensorModeProduct", "[Linalg][KroneckerProductOperator]")
{
   SECTION("DenseMatrix")
   {
      const int outer = GENERATE(1, 2, 7, 8, 9);
      const int inner = GENERATE(1, 2, 7, 8, 9);
      const int h = GENERATE(1, 3, 8);
      const int w = GENERATE(1, 4, 9);
      const bool transpose = GENERATE(false, true);
      CAPTURE(outer, inner, h, w, transpose);

      const int in_dim = transpose ? h : w;
      const int out_dim = transpose ? w : h;

      const DenseMatrix D = MakeRandomDense(h, w, 101 + outer * 13 + inner);
      const Vector x = MakeRandomVector(outer * in_dim * inner,
                                        202 + h * 7 + w);
      const DenseMatrix x_mat(x.GetData(), in_dim * outer, inner);

      Vector out(outer * out_dim * inner);
      out = kSentinel;
      DenseMatrix out_mat(out.GetData(), out_dim * outer, inner);

      mfem::TensorModeProduct(x_mat, D, out_mat,
                              static_cast<size_t>(outer),
                              static_cast<size_t>(inner),
                              transpose);

      const DenseMatrix ref_mat = DenseKronAll(
      {
         MakeIdentityDense(outer), D, MakeIdentityDense(inner)
      });
      Vector ref(outer * out_dim * inner);
      if (transpose)
      {
         ref_mat.MultTranspose(x, ref);
      }
      else
      {
         ref_mat.Mult(x, ref);
      }

      REQUIRE(RelativeDiffL2(out, ref) <= RelativeTol(200));
   }

   SECTION("BandMatrix")
   {
      const int n = GENERATE(1, 2, 5, 8, 9);
      const int bw = GENERATE(0, 1, 2, 3, 7, 12);
      const int outer = GENERATE(1, 2, 7, 8, 9);
      const int inner = GENERATE(1, 2, 5, 7, 8, 9);
      const bool transpose = GENERATE(false, true);
      CAPTURE(n, bw, outer, inner, transpose);

      const DenseMatrix raw = MakeRandomDense(n, n, 303 + n * 17 + bw);
      const DenseMatrix masked = ZeroOutsideBand(raw, bw);
      const BandMatrix B = MakeBandMatrix(raw, bw);
      const Vector x = MakeRandomVector(outer * n * inner,
                                        404 + outer + inner);
      const DenseMatrix x_mat(x.GetData(), n * outer, inner);

      Vector out_band(outer * n * inner), out_dense(outer * n * inner);
      out_band = kSentinel;
      out_dense = -kSentinel;
      DenseMatrix out_band_mat(out_band.GetData(), n * outer, inner);
      DenseMatrix out_dense_mat(out_dense.GetData(), n * outer, inner);

      mfem::TensorModeProduct(x_mat, B, out_band_mat,
                              static_cast<size_t>(outer),
                              static_cast<size_t>(inner),
                              transpose);
      mfem::TensorModeProduct(x_mat, masked, out_dense_mat,
                              static_cast<size_t>(outer),
                              static_cast<size_t>(inner),
                              transpose);

      REQUIRE(RelativeDiffL2(out_band, out_dense) <= RelativeTol(100));
   }
}

TEST_CASE("KroneckerProductOperator Golden",
          "[Linalg][KroneckerProductOperator]")
{
   SECTION("Rectangular N=2")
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

      KroneckerProductOperator op(A, B);
      const Operator &base_op = op;

      REQUIRE(op.Height() == 4);
      REQUIRE(op.Width() == 6);
      REQUIRE(base_op.Height() == 4);
      REQUIRE(base_op.Width() == 6);

      Vector y(4), y_poly(4), w(6), w_poly(6);
      y = kSentinel;
      y_poly = -kSentinel;
      w = kSentinel;
      w_poly = -kSentinel;

      op.Mult(x, y);
      base_op.Mult(x, y_poly);
      op.MultTranspose(z, w);
      base_op.MultTranspose(z, w_poly);

      for (int i = 0; i < 4; ++i)
      {
         CAPTURE(i);
         REQUIRE(y(i) == MFEM_Approx(exp_y(i), RelativeTol(10)));
         REQUIRE(y_poly(i) == MFEM_Approx(exp_y(i), RelativeTol(10)));
      }
      for (int i = 0; i < 6; ++i)
      {
         CAPTURE(i);
         REQUIRE(w(i) == MFEM_Approx(exp_w(i), RelativeTol(10)));
         REQUIRE(w_poly(i) == MFEM_Approx(exp_w(i), RelativeTol(10)));
      }
   }

   SECTION("Non-commutativity")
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

      const KroneckerProductOperator op_pq(P, Q);
      const KroneckerProductOperator op_qp(Q, P);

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
}

TEST_CASE("KroneckerProductOperator N=1", "[Linalg][KroneckerProductOperator]")
{
   SECTION("DenseMatrix")
   {
      const int h = GENERATE(1, 2, 5, 9);
      const int w = GENERATE(1, 2, 4, 8);
      CAPTURE(h, w);

      const DenseMatrix A = MakeRandomDense(h, w, 501 + h * 11 + w);
      const KroneckerProductOperator op(A);
      CheckOp(op, A, 601 + h + w * 7, RelativeTol(100));
   }

   SECTION("BandMatrix")
   {
      const int n = GENERATE(1, 3, 8, 9);
      const int bw = GENERATE(0, 1, 2, 10);
      CAPTURE(n, bw);

      const DenseMatrix raw = MakeRandomDense(n, n, 701 + n * 13 + bw);
      const DenseMatrix masked = ZeroOutsideBand(raw, bw);
      const BandMatrix B = MakeBandMatrix(raw, bw);

      const KroneckerProductOperator op(B);
      CheckOp(op, masked, 801 + n + bw, RelativeTol(100));
   }
}

TEST_CASE("KroneckerProductOperator N=2", "[Linalg][KroneckerProductOperator]")
{
   SECTION("Rectangular")
   {
      const int case_id = GENERATE(0, 1, 2, 3, 4, 5, 6);
      const int h0_list[] = {1, 1, 4, 5, 2, 7, 2};
      const int w0_list[] = {1, 4, 1, 2, 5, 2, 8};
      const int h1_list[] = {1, 3, 3, 4, 3, 2, 7};
      const int w1_list[] = {1, 2, 5, 2, 6, 8, 2};

      const int h0 = h0_list[case_id], w0 = w0_list[case_id];
      const int h1 = h1_list[case_id], w1 = w1_list[case_id];
      CAPTURE(case_id, h0, w0, h1, w1);

      const DenseMatrix A = MakeRandomDense(h0, w0, 901 + case_id * 10);
      const DenseMatrix B = MakeRandomDense(h1, w1, 902 + case_id * 10);
      const KroneckerProductOperator op(A, B);
      CheckOp(op, DenseKron(A, B), 903 + case_id * 10, RelativeTol(200));
   }

   SECTION("Mixed types")
   {
      const DenseMatrix raw0 = MakeRandomDense(7, 7, 1001);
      const DenseMatrix raw1 = MakeRandomDense(9, 9, 1002);
      const DenseMatrix D0 = ZeroOutsideBand(raw0, 2);
      const DenseMatrix D1 = ZeroOutsideBand(raw1, 1);
      const BandMatrix B0 = MakeBandMatrix(raw0, 2);
      const BandMatrix B1 = MakeBandMatrix(raw1, 1);
      const DenseMatrix ref = DenseKron(D0, D1);

      auto check = [&](const char *tag, const auto &f0, const auto &f1)
      {
         CAPTURE(tag);
         const KroneckerProductOperator op(f0, f1);
         CheckOp(op, ref, 1003, RelativeTol(200));
      };

      check("Dense, Dense", D0, D1);
      check("Dense, Band", D0, B1);
      check("Band, Dense", B0, D1);
      check("Band, Band", B0, B1);
   }

   SECTION("BandMatrix")
   {
      const int bw0 = GENERATE(0, 1, 8);
      const int bw1 = GENERATE(0, 1, 7);
      const int n0 = 6, n1 = 5;
      CAPTURE(bw0, bw1, n0, n1);

      const DenseMatrix raw0 = MakeRandomDense(n0, n0, 1401 + bw0);
      const DenseMatrix raw1 = MakeRandomDense(n1, n1, 1402 + bw1);
      const DenseMatrix M0 = ZeroOutsideBand(raw0, bw0);
      const DenseMatrix M1 = ZeroOutsideBand(raw1, bw1);
      const BandMatrix B0 = MakeBandMatrix(raw0, bw0);
      const BandMatrix B1 = MakeBandMatrix(raw1, bw1);

      const KroneckerProductOperator op(B0, B1);
      CheckOp(op, DenseKron(M0, M1), 1403 + bw0 * 7 + bw1, RelativeTol(200));
   }
}

TEST_CASE("KroneckerProductOperator N=3 and N=4",
          "[Linalg][KroneckerProductOperator]")
{
   SECTION("N=3 rectangular")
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

      const KroneckerProductOperator op(A, B, C);
      CheckOp(op, DenseKronAll({A, B, C}), 1104 + case_id * 10,
              RelativeTol(300));
   }

   SECTION("N=3 mixed types")
   {
      const DenseMatrix r0 = MakeRandomDense(4, 4, 1201);
      const DenseMatrix r1 = MakeRandomDense(5, 5, 1202);
      const DenseMatrix r2 = MakeRandomDense(6, 6, 1203);

      const DenseMatrix D0 = ZeroOutsideBand(r0, 1);
      const DenseMatrix D1 = ZeroOutsideBand(r1, 2);
      const DenseMatrix D2 = ZeroOutsideBand(r2, 0);
      const BandMatrix B0 = MakeBandMatrix(r0, 1);
      const BandMatrix B1 = MakeBandMatrix(r1, 2);
      const BandMatrix B2 = MakeBandMatrix(r2, 0);
      const DenseMatrix ref = DenseKronAll({D0, D1, D2});

      auto check = [&](const char *tag, const auto &...factors)
      {
         CAPTURE(tag);
         const KroneckerProductOperator op(factors...);
         CheckOp(op, ref, 1204, RelativeTol(300));
      };

      check("Band, Band, Band", B0, B1, B2);
      check("Dense, Band, Dense", D0, B1, D2);
      check("Band, Dense, Band", B0, D1, B2);
   }

   SECTION("N=4")
   {
      const DenseMatrix A = MakeRandomDense(3, 2, 1301);
      const DenseMatrix raw_b = MakeRandomDense(4, 4, 1302);
      const DenseMatrix B_dense = ZeroOutsideBand(raw_b, 1);
      const BandMatrix B_band = MakeBandMatrix(raw_b, 1);
      const DenseMatrix C = MakeRandomDense(2, 3, 1303);
      const DenseMatrix raw_d = MakeRandomDense(3, 3, 1304);
      const DenseMatrix D_dense = ZeroOutsideBand(raw_d, 2);
      const BandMatrix D_band = MakeBandMatrix(raw_d, 2);

      const KroneckerProductOperator op(A, B_band, C, D_band);
      CheckOp(op, DenseKronAll({A, B_dense, C, D_dense}), 1305,
              RelativeTol(400));
   }
}

TEST_CASE("KroneckerProductOperator Edge Cases",
          "[Linalg][KroneckerProductOperator]")
{
   SECTION("Zero vector")
   {
      const DenseMatrix A = MakeRandomDense(4, 3, 1501);
      const DenseMatrix B = MakeRandomDense(5, 4, 1502);
      const KroneckerProductOperator op(A, B);

      Vector x(op.Width()), y(op.Height());
      x = real_t(0.0);
      y = kSentinel;
      op.Mult(x, y);
      REQUIRE(y.Normlinf() == real_t(0.0));

      Vector z(op.Height()), w(op.Width());
      z = real_t(0.0);
      w = kSentinel;
      op.MultTranspose(z, w);
      REQUIRE(w.Normlinf() == real_t(0.0));
   }

   SECTION("Zero factor")
   {
      const int zero_mode = GENERATE(0, 1, 2);
      CAPTURE(zero_mode);

      DenseMatrix A = MakeRandomDense(3, 2, 1510);
      DenseMatrix B = MakeRandomDense(2, 4, 1511);
      DenseMatrix C = MakeRandomDense(4, 3, 1512);
      if (zero_mode == 0) { A = real_t(0.0); }
      if (zero_mode == 1) { B = real_t(0.0); }
      if (zero_mode == 2) { C = real_t(0.0); }

      const KroneckerProductOperator op(A, B, C);
      const Vector x = MakeRandomVector(op.Width(), 1513);
      const Vector z = MakeRandomVector(op.Height(), 1514);
      Vector y(op.Height()), w(op.Width());
      y = kSentinel;
      w = kSentinel;

      op.Mult(x, y);
      op.MultTranspose(z, w);
      REQUIRE(y.Normlinf() == real_t(0.0));
      REQUIRE(w.Normlinf() == real_t(0.0));
   }

   SECTION("Identity")
   {
      const DenseMatrix I3 = MakeIdentityDense(3);
      const DenseMatrix I4 = MakeIdentityDense(4);
      const DenseMatrix B = MakeRandomDense(5, 2, 1520);

      const KroneckerProductOperator op_id(I3, I4);
      const Vector x_id = MakeRandomVector(12, 1521);
      Vector y_id(12);
      y_id = kSentinel;
      op_id.Mult(x_id, y_id);
      REQUIRE(RelativeDiffL2(y_id, x_id) <= RelativeTol(10));

      const KroneckerProductOperator op_mid(I3, B, I4);
      CheckOp(op_mid, DenseKronAll({I3, B, I4}), 1522, RelativeTol(100));
   }

   SECTION("Extreme scale")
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

      const KroneckerProductOperator op(A, B_band);
      Vector x = MakeRandomVector(op.Width(), 1532);
      x *= scale;

      Vector y(op.Height()), ref(op.Height());
      y = kSentinel;
      op.Mult(x, y);
      DenseKron(A, B_dense).Mult(x, ref);

      REQUIRE(ref.Norml2() > real_t(0.0));
      Vector diff(y);
      diff -= ref;
      REQUIRE(diff.Norml2() / ref.Norml2() <= RelativeTol(200));
   }
}

TEST_CASE("KroneckerProductOperator Semantics",
          "[Linalg][KroneckerProductOperator]")
{
   SECTION("Constraints")
   {
      using KPO = KroneckerProductOperator;

      REQUIRE(std::is_constructible_v<KPO, const DenseMatrix &>);
      REQUIRE(std::is_constructible_v<KPO, const BandMatrix &>);
      REQUIRE(std::is_constructible_v<KPO, const DenseMatrix &,
              const BandMatrix &>);
      REQUIRE(std::is_constructible_v<KPO, const BandMatrix &,
              const DenseMatrix &>);

      REQUIRE_FALSE(std::is_constructible_v<KPO, DenseMatrix>);
      REQUIRE_FALSE(std::is_constructible_v<KPO, BandMatrix>);
      REQUIRE_FALSE(std::is_constructible_v<KPO, const DenseMatrix &,
                    DenseMatrix>);
      REQUIRE_FALSE(std::is_constructible_v<KPO, DenseMatrix,
                    const BandMatrix &>);
      REQUIRE_FALSE(std::is_constructible_v<KPO, const DenseMatrix &,
                    const BandMatrix &, DenseMatrix>);

      REQUIRE_FALSE(std::is_constructible_v<KPO, const Operator &>);
      REQUIRE_FALSE(std::is_constructible_v<KPO, const SparseMatrix &>);
      REQUIRE_FALSE(std::is_constructible_v<KPO, const DenseMatrix &,
                    const Operator &>);
      REQUIRE_FALSE(std::is_constructible_v<KPO, const DenseMatrix &,
                    const SparseMatrix &>);
      REQUIRE_FALSE(std::is_constructible_v<KPO, const SparseMatrix &,
                    const BandMatrix &>);
   }

   SECTION("Mutation")
   {
      DenseMatrix A = MakeRandomDense(4, 3, 1601);
      DenseMatrix raw_b = MakeRandomDense(5, 5, 1602);
      BandMatrix B = MakeBandMatrix(raw_b, 2);
      DenseMatrix C = MakeRandomDense(3, 2, 1603);

      const KroneckerProductOperator op(A, B, C);
      const Vector x = MakeRandomVector(op.Width(), 1604);
      const Vector z = MakeRandomVector(op.Height(), 1605);

      Vector y_before(op.Height()), w_before(op.Width());
      op.Mult(x, y_before);
      op.MultTranspose(z, w_before);
      CheckOp(op, DenseKronAll({A, ZeroOutsideBand(raw_b, 2), C}),
              1604, RelativeTol(300));

      A *= real_t(-1.5);
      A(0, 0) += real_t(3.25);
      raw_b(1, 2) += real_t(2.5);
      B.Elem(1, 2) = raw_b(1, 2);
      raw_b(0, 0) *= real_t(-2.0);
      B.Elem(0, 0) = raw_b(0, 0);
      C *= real_t(0.75);
      C(2, 1) -= real_t(4.0);

      Vector y_after(op.Height()), w_after(op.Width());
      op.Mult(x, y_after);
      op.MultTranspose(z, w_after);
      CheckOp(op, DenseKronAll({A, ZeroOutsideBand(raw_b, 2), C}),
              1604, RelativeTol(300));

      REQUIRE(RelativeDiffL2(y_after, y_before) > real_t(1e-3));
      REQUIRE(RelativeDiffL2(w_after, w_before) > real_t(1e-3));
   }

   SECTION("Copy and move")
   {
      const DenseMatrix A = MakeRandomDense(4, 3, 1606);
      const DenseMatrix raw_b = MakeRandomDense(5, 5, 1607);
      const DenseMatrix B_dense = ZeroOutsideBand(raw_b, 1);
      const BandMatrix B = MakeBandMatrix(raw_b, 1);
      const DenseMatrix C = MakeRandomDense(2, 4, 1608);
      const DenseMatrix D_small = MakeRandomDense(2, 2, 1609);
      const DenseMatrix K_ref = DenseKronAll({A, B_dense, C});

      auto verify = [&](const char *tag, const KroneckerProductOperator &k)
      {
         CAPTURE(tag);
         CheckOp(k, K_ref, 1610, RelativeTol(300));
      };

      {
         KroneckerProductOperator op(A, B, C);
         KroneckerProductOperator op_live_copy(op);
         const Vector x1 = MakeRandomVector(op.Width(), 1610);
         const Vector x2 = MakeRandomVector(op.Width(), 1611);
         Vector y1(op.Height()), y2(op.Height()), y1_again(op.Height());
         Vector ref1(op.Height()), ref2(op.Height());
         K_ref.Mult(x1, ref1);
         K_ref.Mult(x2, ref2);

         op.Mult(x1, y1);
         op_live_copy.Mult(x2, y2);
         op.Mult(x1, y1_again);
         REQUIRE(RelativeDiffL2(y1, ref1) <= RelativeTol(300));
         REQUIRE(RelativeDiffL2(y2, ref2) <= RelativeTol(300));
         REQUIRE(RelativeDiffL2(y1_again, ref1) <= RelativeTol(300));
      }

      std::unique_ptr<KroneckerProductOperator> op_copy;
      {
         KroneckerProductOperator src(A, B, C);
         op_copy = std::make_unique<KroneckerProductOperator>(src);
      }
      verify("copy ctor after src destroyed", *op_copy);

      KroneckerProductOperator op_assign(D_small);
      {
         KroneckerProductOperator src(A, B, C);
         op_assign = src;
      }
      verify("copy assign after src destroyed", op_assign);

      std::unique_ptr<KroneckerProductOperator> op_moved;
      {
         KroneckerProductOperator src(A, B, C);
         op_moved = std::make_unique<KroneckerProductOperator>(std::move(src));
      }
      verify("move ctor after src destroyed", *op_moved);

      KroneckerProductOperator op_move_assign(D_small);
      {
         KroneckerProductOperator src(A, B, C);
         op_move_assign = std::move(src);
      }
      verify("move assign after src destroyed", op_move_assign);
   }

   SECTION("Repeatability")
   {
      const DenseMatrix A = MakeRandomDense(4, 3, 1613);
      const BandMatrix B = MakeBandMatrix(MakeRandomDense(5, 5, 1614), 2);
      const DenseMatrix C = MakeRandomDense(3, 4, 1615);

      const KroneckerProductOperator op(A, B, C);
      const Vector x1 = MakeRandomVector(op.Width(), 1616);
      const Vector x2 = MakeRandomVector(op.Width(), 1617);
      const Vector z1 = MakeRandomVector(op.Height(), 1618);
      const Vector z2 = MakeRandomVector(op.Height(), 1619);

      Vector y1(op.Height()), y2(op.Height()), y1_again(op.Height());
      Vector w1(op.Width()), w2(op.Width()), w1_again(op.Width());
      y1 = kSentinel;
      y2 = -kSentinel;
      y1_again = real_t(42.0);
      w1 = kSentinel;
      w2 = -kSentinel;
      w1_again = real_t(-42.0);

      op.Mult(x1, y1);
      op.MultTranspose(z1, w1);
      op.Mult(x2, y2);
      op.MultTranspose(z2, w2);
      op.Mult(x1, y1_again);
      op.MultTranspose(z1, w1_again);

      y1_again -= y1;
      w1_again -= w1;
      REQUIRE(y1_again.Normlinf() == real_t(0.0));
      REQUIRE(w1_again.Normlinf() == real_t(0.0));
   }

   SECTION("In-place aliasing")
   {
      const DenseMatrix A = MakeRandomDense(3, 3, 1620);
      const DenseMatrix B = MakeRandomDense(4, 4, 1621);
      const DenseMatrix C = MakeRandomDense(3, 3, 1622);
      const BandMatrix B_band = MakeBandMatrix(B, 1);
      const DenseMatrix R24 = MakeRandomDense(2, 4, 1623);
      const DenseMatrix R42 = MakeRandomDense(4, 2, 1624);
      const DenseMatrix R25 = MakeRandomDense(2, 5, 1625);
      const DenseMatrix R52 = MakeRandomDense(5, 2, 1626);
      const DenseMatrix R23 = MakeRandomDense(2, 3, 1627);
      const DenseMatrix R35 = MakeRandomDense(3, 5, 1628);

      auto check = [](const char *tag, int seed, real_t tol,
                      const auto &...factors)
      {
         CAPTURE(tag);
         const KroneckerProductOperator op(factors...);
         CheckAlias(op, seed, tol);
      };

      check("N=1 dense", 1630, RelativeTol(100), A);
      check("N=1 band", 1631, RelativeTol(100), B_band);
      check("N=2 square", 1632, RelativeTol(100), A, B);
      check("N=2 rect 2x4 kron 4x2", 1633, RelativeTol(200), R24, R42);
      check("N=2 rect 4x2 kron 2x4", 1634, RelativeTol(200), R42, R24);
      check("N=3 square band", 1635, RelativeTol(200), A, B_band, C);
      check("N=3 rect band", 1636, RelativeTol(300), R25, B_band, R52);
      check("N=3 all rect", 1637, RelativeTol(300), R23, R35, R52);
   }
}

TEST_CASE("KroneckerProductOperator Invariants",
          "[Linalg][KroneckerProductOperator]")
{
   SECTION("Separable action")
   {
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

      const KroneckerProductOperator op(A, B_band, C);
      Vector y(op.Height());
      y = kSentinel;
      op.Mult(x, y);

      REQUIRE(RelativeDiffL2(y, expected) <= RelativeTol(500));
   }

   SECTION("Adjoint")
   {
      const DenseMatrix A = MakeRandomDense(11, 7, 1711);
      const BandMatrix B = MakeBandMatrix(MakeRandomDense(8, 8, 1712), 2);
      const DenseMatrix C = MakeRandomDense(6, 9, 1713);

      const KroneckerProductOperator K(A, B, C);
      const Vector x = MakeRandomVector(K.Width(), 1714);
      const Vector z = MakeRandomVector(K.Height(), 1715);

      Vector Kx(K.Height()), Ktz(K.Width());
      Kx = kSentinel;
      Ktz = -kSentinel;

      K.Mult(x, Kx);
      K.MultTranspose(z, Ktz);

      REQUIRE((Kx * z) == MFEM_Approx(x * Ktz, RelativeTol(500)));
   }
}
}
