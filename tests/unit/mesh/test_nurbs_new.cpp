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

// Tests of the foundations of the new NURBS core (nurbs-redesign/DESIGN.md):
// knot vectors open or clamped at either end, KnotMatch, signed DOF
// permutations of edges and faces, and the tensor utility.

#include "mfem.hpp"
#include "unit_tests.hpp"

using namespace mfem;

namespace
{

Vector MakeVector(std::initializer_list<real_t> v)
{
   Vector r(static_cast<int>(v.size()));
   int i = 0;
   for (real_t x : v) { r(i++) = x; }
   return r;
}

// Random sparse matrix m x n with a few entries per row.
SparseMatrix RandomSparse(int m, int n, int seed)
{
   SparseMatrix A(m, n);
   srand(seed);
   for (int i = 0; i < m; i++)
   {
      for (int k = 0; k < 3; k++)
      {
         const int j = rand() % n;
         A.Add(i, j, (rand() % 1000)/500.0 - 1.0);
      }
   }
   A.Finalize();
   return A;
}

// Access to the protected Mesh::GetQuadOrientation().
struct MeshOrientation : public Mesh
{
   using Mesh::GetQuadOrientation;
};

} // namespace

TEST_CASE("NURBSNew knot vectors", "[NURBSNew]")
{
   using nurbs::Knots;

   SECTION("clamped: agrees with the old KnotVector")
   {
      for (int p = 1; p <= 4; p++)
      {
         // nonuniform interior knots, one with multiplicity 2
         Vector bp = MakeVector({0.0, 0.2, 0.45, 0.5, 0.8, 1.0});
         Array<int> mult({p + 1, 1, 2, 1, 1, p + 1});
         if (p == 1) { mult[2] = 1; }
         Knots k(p, bp, mult);
         REQUIRE(k.ClampedLo());
         REQUIRE(k.ClampedHi());
         REQUIRE(k.NumSpans() == bp.Size() - 1);

         KnotVector old(p, k.Values());
         old.GetElements();
         REQUIRE(old.GetNCP() == k.NumBasis());

         Vector shape_old, N;
         Vector dshape_old;
         DenseMatrix ders;
         for (int e = 0; e < k.NumSpans(); e++)
         {
            const int s = k.SpanIndex(e);
            const real_t h = k[s + 1] - k[s];
            for (real_t xi : {0.0, 0.13, 0.5, 0.77, 1.0})
            {
               const real_t u = k[s] + xi*h;
               shape_old.SetSize(p + 1);
               dshape_old.SetSize(p + 1);
               old.CalcShape(shape_old, s - p, xi);
               old.CalcDShape(dshape_old, s - p, xi);
               k.EvalDerivs(s, u, 1, ders);
               for (int j = 0; j <= p; j++)
               {
                  REQUIRE(ders(0, j) == MFEM_Approx(shape_old(j)));
                  // the old derivative is with respect to xi
                  REQUIRE(ders(1, j)*h == MFEM_Approx(dshape_old(j)));
               }
            }
         }
      }
   }

   SECTION("open at either end: partition of unity and derivatives")
   {
      for (int p = 1; p <= 4; p++)
      {
         for (int variant = 0; variant < 3; variant++)
         {
            // variant 0: open at both ends, 1: open low, 2: open high
            Array<real_t> t;
            for (int i = 0; i < p + 1; i++)
            {
               t.Append(variant == 2 ? 0.0 : -0.1*(p - i) - 0.05*(i % 2));
            }
            for (real_t x : {0.3, 0.35, 0.7}) { t.Append(x); }
            for (int i = 0; i < p + 1; i++)
            {
               t.Append(variant == 1 ? 1.0 : 1.0 + 0.15*i + 0.01*(i % 2));
            }
            if (variant != 2) { t[p] = 0.0; } // domain starts at 0
            if (variant != 1) { t[t.Size() - 1 - p] = 1.0; } // ... ends at 1
            // keep the knots sorted
            for (int i = 1; i < t.Size(); i++) { if (t[i] < t[i-1]) { t[i] = t[i-1]; } }

            Vector tv(t.Size());
            for (int i = 0; i < t.Size(); i++) { tv(i) = t[i]; }
            Knots k(p, tv);
            REQUIRE(k.Lo() == 0.0);
            REQUIRE(k.Hi() == 1.0);
            REQUIRE(k.ClampedLo() == (variant == 2));
            REQUIRE(k.ClampedHi() == (variant == 1));

            DenseMatrix ders, dp, dm;
            const real_t eps = 1e-6;
            for (int q = 0; q <= 40; q++)
            {
               const real_t u = q/40.0;
               const int s = k.FindSpan(u);
               REQUIRE(k[s] <= u);
               REQUIRE(u <= k[s + 1]);
               REQUIRE(k[s] < k[s + 1]);
               k.EvalDerivs(s, u, 2, ders);
               real_t sum = 0.0, dsum = 0.0, d2sum = 0.0;
               for (int j = 0; j <= p; j++)
               {
                  sum += ders(0, j); dsum += ders(1, j); d2sum += ders(2, j);
                  REQUIRE(ders(0, j) >= -1e-14);
               }
               REQUIRE(sum == MFEM_Approx(1.0));
               REQUIRE(std::abs(dsum) < 1e-10);
               REQUIRE(std::abs(d2sum) < 1e-8);

               // finite differences inside the span
               const real_t a = std::max(k[s] + eps, std::min(u, k[s + 1] - eps));
               k.EvalDerivs(s, a + eps, 1, dp);
               k.EvalDerivs(s, a - eps, 1, dm);
               k.EvalDerivs(s, a, 2, ders);
               for (int j = 0; j <= p; j++)
               {
                  const real_t fd = (dp(0, j) - dm(0, j))/(2*eps);
                  REQUIRE(fd == MFEM_Approx(ders(1, j), 1e-6, 1e-6));
                  const real_t fd2 = (dp(1, j) - dm(1, j))/(2*eps);
                  REQUIRE(fd2 == MFEM_Approx(ders(2, j), 1e-4, 1e-4));
               }
            }
         }
      }
   }

   SECTION("reversal mirrors the basis")
   {
      const int p = 3;
      Vector t = MakeVector({-0.3, -0.2, -0.05, 0.0, 0.1, 0.5, 0.5, 0.9, 1.0,
                             1.0, 1.0, 1.0});
      Knots k(p, t);
      Knots r = k.Reversed();
      REQUIRE(r.Lo() == MFEM_Approx(k.Lo()));
      REQUIRE(r.Hi() == MFEM_Approx(k.Hi()));
      const int n = k.NumBasis();
      Vector Nk, Nr;
      for (int q = 0; q < 20; q++)
      {
         // avoid the breakpoints: there the span choice is one-sided
         const real_t u = (q + 0.37)/20.0;
         const real_t ur = k.Lo() + k.Hi() - u;
         const int s = k.FindSpan(u), sr = r.FindSpan(ur);
         k.EvalBasis(s, u, Nk);
         r.EvalBasis(sr, ur, Nr);
         // function i of k is function n-1-i of r
         for (int j = 0; j <= p; j++)
         {
            const int i = s - p + j;
            const int jr = (n - 1 - i) - (sr - p);
            REQUIRE(0 <= jr);
            REQUIRE(jr <= p);
            REQUIRE(Nk(j) == MFEM_Approx(Nr(jr)));
         }
      }
      REQUIRE(nurbs::KnotMatch(k, 1, r, -1));
      REQUIRE(nurbs::KnotMatch(k, -1, r, 1));
      REQUIRE(nurbs::KnotMatch(r.Reversed(), 1, k, 1));
   }

   SECTION("KnotMatch")
   {
      const int p = 2;
      Knots a(p, MakeVector({0, 0, 0, 0.25, 0.5, 0.5, 1, 1, 1}));
      REQUIRE(nurbs::KnotMatch(a, 1, a, 1));
      REQUIRE(nurbs::KnotMatch(a, -1, a, -1));
      // not symmetric, so it does not match its own reversal
      REQUIRE_FALSE(nurbs::KnotMatch(a, 1, a, -1));
      // a value within the tolerance matches, one outside does not
      Vector v(a.Values());
      v(3) += 1e-13;
      REQUIRE(nurbs::KnotMatch(a, 1, Knots(p, v), 1));
      v(3) += 1e-6;
      REQUIRE_FALSE(nurbs::KnotMatch(a, 1, Knots(p, v), 1));
      // multiplicities: same count, different repeated knot
      Knots b(p, MakeVector({0, 0, 0, 0.25, 0.25, 0.5, 1, 1, 1}));
      REQUIRE_FALSE(nurbs::KnotMatch(a, 1, b, 1));
      // degree and size
      Knots c(p + 1, MakeVector({0, 0, 0, 0, 0.25, 0.5, 1, 1, 1, 1}));
      REQUIRE_FALSE(nurbs::KnotMatch(a, 1, c, 1));
      // a shifted domain does not match
      Vector w(a.Values());
      w += 1.0;
      REQUIRE_FALSE(nurbs::KnotMatch(a, 1, Knots(p, w), 1));
   }

   SECTION("breakpoints and multiplicities")
   {
      const int p = 3;
      Vector bp = MakeVector({0.0, 0.3, 0.6, 1.0});
      Array<int> mult({4, 2, 1, 4});
      Knots k(p, bp, mult);
      Vector bp2;
      Array<int> mult2;
      k.GetBreakpoints(bp2, mult2);
      REQUIRE(bp2.Size() == bp.Size());
      for (int i = 0; i < bp.Size(); i++)
      {
         REQUIRE(bp2(i) == bp(i));
         REQUIRE(mult2[i] == mult[i]);
      }
      Vector g;
      k.Greville(g);
      REQUIRE(g.Size() == k.NumBasis());
      REQUIRE(g(0) == 0.0);
      REQUIRE(g(g.Size() - 1) == MFEM_Approx(1.0));
   }
}

TEST_CASE("NURBSNew orientation", "[NURBSNew]")
{
   // The eight orientations of a quad as vertex lists relative to base.
   auto MakeTest = [](const int base[4], int o, int test[4])
   {
      const int i = o/2;
      for (int k = 0; k < 4; k++)
      {
         const int b = (o % 2 == 0) ? (k - i + 4) % 4 : (i - k + 4) % 4;
         test[k] = base[b];
      }
   };

   SECTION("QuadOrientation agrees with Mesh::GetQuadOrientation")
   {
      const int base[4] = {7, 3, 11, 5};
      for (int o = 0; o < 8; o++)
      {
         int test[4];
         MakeTest(base, o, test);
         REQUIRE(nurbs::QuadOrientation(base, test) == o);
         REQUIRE(MeshOrientation::GetQuadOrientation(base, test) == o);
      }
   }

   SECTION("every face of the reference hex in all 8 orientations")
   {
      const IntegrationRule *vert = Geometries.GetVertices(Geometry::CUBE);
      auto X = [&](int v, int d)
      {
         const IntegrationPoint &ip = vert->IntPoint(v);
         return (d == 0) ? ip.x : ((d == 1) ? ip.y : ip.z);
      };
      for (int f = 0; f < 6; f++)
      {
         int normal, side, tdir[2], corners[4];
         nurbs::HexFaceFrame(f, normal, side, tdir, corners);
         REQUIRE(tdir[0] < tdir[1]);
         // the corners lie on the face, in slice order
         for (int c = 0; c < 4; c++)
         {
            REQUIRE(X(corners[c], normal) == side);
            REQUIRE(X(corners[c], tdir[0]) == ((c == 1 || c == 2) ? 1 : 0));
            REQUIRE(X(corners[c], tdir[1]) == ((c >= 2) ? 1 : 0));
         }
         for (int o = 0; o < 8; o++)
         {
            // The topology face ("base") is a symmetry image of the slice
            // ("test"): base[b] = test[k] for the k that maps to b.
            int base[4];
            {
               const int i = o/2;
               for (int k = 0; k < 4; k++)
               {
                  const int b = (o % 2 == 0) ? (k - i + 4) % 4 : (i - k + 4) % 4;
                  base[b] = corners[k];
               }
            }
            REQUIRE(nurbs::QuadOrientation(base, corners) == o);
            for (int n1 : {2, 3, 5})
            {
               for (int n2 : {2, 4})
               {
                  Array<int> perm;
                  nurbs::QuadDofPermutation(n1, n2, o, perm);
                  const bool swap = nurbs::QuadOrientationSwapsAxes(o);
                  const int m1 = swap ? n2 : n1, m2 = swap ? n1 : n2;
                  Array<int> hit(n1*n2);
                  hit = 0;
                  for (int j = 0; j < n2; j++)
                  {
                     for (int i = 0; i < n1; i++)
                     {
                        // point (i,j) of the base grid, in hex coordinates
                        const real_t a = i/(n1 - 1.0), b = j/(n2 - 1.0);
                        real_t P[3];
                        for (int d = 0; d < 3; d++)
                        {
                           P[d] = X(base[0], d) + a*(X(base[1], d) - X(base[0], d))
                                  + b*(X(base[3], d) - X(base[0], d));
                        }
                        // the same point from the slice index
                        const int q = perm[i + n1*j];
                        REQUIRE(q >= 0);
                        REQUIRE(q < n1*n2);
                        hit[q]++;
                        const int ti = q % m1, tj = q / m1;
                        REQUIRE(P[normal] == side);
                        REQUIRE(P[tdir[0]] == MFEM_Approx(ti/(m1 - 1.0)));
                        REQUIRE(P[tdir[1]] == MFEM_Approx(tj/(m2 - 1.0)));
                     }
                  }
                  for (int q = 0; q < n1*n2; q++) { REQUIRE(hit[q] == 1); }

                  Array<int> sperm;
                  nurbs::SignedQuadDofPermutation(n1, n2, o, -1, sperm);
                  for (int q = 0; q < n1*n2; q++)
                  {
                     REQUIRE(sperm[q] == -1 - perm[q]);
                  }
               }
            }
         }
      }
   }

   SECTION("edges of the reference square and hex, both directions")
   {
      const IntegrationRule *vsq = Geometries.GetVertices(Geometry::SQUARE);
      for (int e = 0; e < 4; e++)
      {
         int normal, side, tdir, corners[2];
         nurbs::SquareEdgeFrame(e, normal, side, tdir, corners);
         const IntegrationPoint &a = vsq->IntPoint(corners[0]);
         const IntegrationPoint &b = vsq->IntPoint(corners[1]);
         const real_t xa[2] = {a.x, a.y}, xb[2] = {b.x, b.y};
         REQUIRE(xa[normal] == side);
         REQUIRE(xb[normal] == side);
         REQUIRE(xa[tdir] == 0.0);
         REQUIRE(xb[tdir] == 1.0);
      }
      const IntegrationRule *vh = Geometries.GetVertices(Geometry::CUBE);
      for (int e = 0; e < 12; e++)
      {
         int dir, odir[2], side[2], corners[2];
         nurbs::HexEdgeFrame(e, dir, odir, side, corners);
         const IntegrationPoint &a = vh->IntPoint(corners[0]);
         const IntegrationPoint &b = vh->IntPoint(corners[1]);
         const real_t xa[3] = {a.x, a.y, a.z}, xb[3] = {b.x, b.y, b.z};
         REQUIRE(xa[dir] == 0.0);
         REQUIRE(xb[dir] == 1.0);
         for (int k = 0; k < 2; k++)
         {
            REQUIRE(xa[odir[k]] == side[k]);
            REQUIRE(xb[odir[k]] == side[k]);
         }
      }
      for (int n : {1, 2, 5})
      {
         for (bool rev : {false, true})
         {
            Array<int> perm;
            nurbs::EdgeDofPermutation(n, rev, perm);
            for (int i = 0; i < n; i++)
            {
               // point i at i/(n-1) from the base start is at the same place
               // seen from the other end when reversed
               REQUIRE(perm[i] == (rev ? n - 1 - i : i));
            }
         }
      }
   }
}

TEST_CASE("NURBSNew tensor utility", "[NURBSNew]")
{
   for (int dim = 1; dim <= 3; dim++)
   {
      Array<int> n(dim);
      for (int d = 0; d < dim; d++) { n[d] = 3 + d; }
      const int ncomp = 2;
      int N = 1;
      for (int d = 0; d < dim; d++) { N *= n[d]; }
      Vector x(N*ncomp);
      x.Randomize(dim);

      Array<SparseMatrix*> A(dim);
      Array<const SparseMatrix*> cA(dim);
      for (int d = 0; d < dim; d++)
      {
         A[d] = new SparseMatrix(RandomSparse(n[d] + 2 - d, n[d], 17*d + dim));
         cA[d] = A[d];
      }

      // explicit Kronecker product, factor 0 fastest
      Array<int> m(dim);
      int M = 1;
      for (int d = 0; d < dim; d++) { m[d] = A[d]->Height(); M *= m[d]; }
      Vector yref(M*ncomp);
      yref = 0.0;
      std::vector<DenseMatrix> D(dim);
      for (int d = 0; d < dim; d++) { A[d]->ToDenseMatrix(D[d]); }
      for (int c = 0; c < ncomp; c++)
      {
         for (int r = 0; r < M; r++)
         {
            for (int k = 0; k < N; k++)
            {
               real_t a = 1.0;
               int rr = r, kk = k;
               for (int d = 0; d < dim; d++)
               {
                  a *= D[d](rr % m[d], kk % n[d]);
                  rr /= m[d];
                  kk /= n[d];
               }
               yref(r + M*c) += a*x(k + N*c);
            }
         }
      }

      Vector y;
      nurbs::ApplyKronecker(cA, n, ncomp, x, y);
      REQUIRE(y.Size() == yref.Size());
      y -= yref;
      REQUIRE(y.Normlinf() < 1e-12);

      // a single direction against the Kronecker product with identities
      for (int d = 0; d < dim; d++)
      {
         Array<const SparseMatrix*> one(dim);
         one = nullptr;
         one[d] = A[d];
         Vector y1, y2;
         nurbs::ApplyKronecker(one, n, ncomp, x, y1);
         nurbs::ApplyAlongDirection(*A[d], d, n, ncomp, x, y2);
         y1 -= y2;
         REQUIRE(y1.Normlinf() == 0.0);
      }
      for (int d = 0; d < dim; d++) { delete A[d]; }
   }
}
