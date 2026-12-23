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
            // n = 1: a single interior point along a side (found by the
            // H1 DOF numbering of a degree-2 class)
            for (int n1 : {1, 2, 3, 5})
            {
               for (int n2 : {1, 2, 4})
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
                        // point (i,j) of the base grid, in hex coordinates;
                        // the grids are interior grids (face DOFs), the
                        // points at (i+1)/(n+1)
                        const real_t a = (i + 1.0)/(n1 + 1.0);
                        const real_t b = (j + 1.0)/(n2 + 1.0);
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
                        REQUIRE(P[tdir[0]] == MFEM_Approx((ti + 1.0)/(m1 + 1.0)));
                        REQUIRE(P[tdir[1]] == MFEM_Approx((tj + 1.0)/(m2 + 1.0)));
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

namespace
{

// Evaluate the spline with coefficients c on knots k at u.
real_t EvalSpline(const nurbs::Knots &k, const Vector &c, real_t u)
{
   Vector N;
   const int s = k.FindSpan(u);
   k.EvalBasis(s, u, N);
   real_t v = 0.0;
   for (int j = 0; j <= k.Degree(); j++) { v += N(j)*c(s - k.Degree() + j); }
   return v;
}

real_t MaxDiff(const DenseMatrix &A, const DenseMatrix &B)
{
   REQUIRE(A.Height() == B.Height());
   REQUIRE(A.Width() == B.Width());
   real_t d = 0.0;
   for (int i = 0; i < A.Height(); i++)
   {
      for (int j = 0; j < A.Width(); j++)
      {
         d = std::max(d, std::abs(A(i, j) - B(i, j)));
      }
   }
   return d;
}

void Dense(const SparseMatrix &S, DenseMatrix &D) { S.ToDenseMatrix(D); }

} // namespace

TEST_CASE("NURBSNew transfer operators", "[NURBSNew]")
{
   using namespace nurbs;

   SECTION("quarter circle weights")
   {
      Knots k(2, MakeVector({0, 0, 0, 1, 1, 1}));
      Vector w = MakeVector({1.0, std::sqrt(0.5), 1.0});
      SparseMatrix T;
      Transfer1D(k, InsertKnots(k, MakeVector({0.5})), T);
      Vector wf(T.Height());
      T.Mult(w, wf);
      REQUIRE(wf.Size() == 4);
      const real_t w05 = 0.5 + 0.5*std::sqrt(0.5); // W(0.5)
      REQUIRE(wf(0) == MFEM_Approx(1.0));
      REQUIRE(wf(1) == MFEM_Approx(w05));
      REQUIRE(wf(2) == MFEM_Approx(w05));
      REQUIRE(wf(3) == MFEM_Approx(1.0));
      REQUIRE(std::abs(wf(1) - 0.854) < 5e-4);
      REQUIRE(EvalSpline(k, w, 0.5) == MFEM_Approx(w05));
   }

   SECTION("agreement with the old NURBSPatch insertion and elevation")
   {
      for (int q : {1, 2, 3})
      {
         Vector bp = MakeVector({0.0, 0.3, 0.55, 1.0});
         Array<int> m0({q + 1, 1, std::min(2, q), q + 1});
         Array<int> m1({q + 1, 1, 1, q + 1});
         Knots k0(q, bp, m0), k1(q, bp, m1);
         KnotVector o0(k0.Degree(), k0.Values()), o1(k1.Degree(), k1.Values());
         const int vdim = 3; // homogeneous (w x, w y, w)
         const int n0 = k0.NumBasis(), n1 = k1.NumBasis();
         Vector data(n0*n1*vdim);
         data.Randomize(q);

         auto MakeOld = [&]()
         {
            NURBSPatch *P = new NURBSPatch(&o0, &o1, vdim);
            for (int j = 0; j < n1; j++)
               for (int i = 0; i < n0; i++)
                  for (int l = 0; l < vdim; l++)
                  {
                     (*P)(i, j, l) = data(i + n0*(j + n1*l));
                  }
            return P;
         };
         // max difference between the old patch and the new coefficients
         auto Compare = [&](NURBSPatch &P, const Vector &y, const Knots &kn0,
                            const Knots &kn1)
         {
            REQUIRE(P.GetKV(0)->GetNCP() == kn0.NumBasis());
            REQUIRE(P.GetKV(1)->GetNCP() == kn1.NumBasis());
            for (int i = 0; i < kn0.Size(); i++)
            {
               REQUIRE((*P.GetKV(0))[i] == MFEM_Approx(kn0[i]));
            }
            for (int i = 0; i < kn1.Size(); i++)
            {
               REQUIRE((*P.GetKV(1))[i] == MFEM_Approx(kn1[i]));
            }
            const int a = kn0.NumBasis(), b = kn1.NumBasis();
            real_t err = 0.0;
            for (int j = 0; j < b; j++)
               for (int i = 0; i < a; i++)
                  for (int l = 0; l < vdim; l++)
                  {
                     err = std::max(err, std::abs(P(i, j, l) - y(i + a*(j + b*l))));
                  }
            return err;
         };
         // max pointwise difference of two tensor splines (all components)
         auto PointErr = [&](const Knots &a0, const Knots &a1, const Vector &ca,
                             const Knots &b0, const Knots &b1, const Vector &cb)
         {
            real_t err = 0.0;
            const int na0 = a0.NumBasis(), na1 = a1.NumBasis();
            const int nb0 = b0.NumBasis(), nb1 = b1.NumBasis();
            for (int l = 0; l < vdim; l++)
            {
               for (int qv = 0; qv <= 13; qv++)
               {
                  const real_t v = qv/13.0;
                  // contract direction 1 first
                  Vector ra(na0), rb(nb0);
                  for (int i = 0; i < na0; i++)
                  {
                     Vector col(na1);
                     for (int j = 0; j < na1; j++) { col(j) = ca(i + na0*(j + na1*l)); }
                     ra(i) = EvalSpline(a1, col, v);
                  }
                  for (int i = 0; i < nb0; i++)
                  {
                     Vector col(nb1);
                     for (int j = 0; j < nb1; j++) { col(j) = cb(i + nb0*(j + nb1*l)); }
                     rb(i) = EvalSpline(b1, col, v);
                  }
                  for (int qu = 0; qu <= 17; qu++)
                  {
                     const real_t u = qu/17.0;
                     err = std::max(err, std::abs(EvalSpline(a0, ra, u) -
                                                  EvalSpline(b0, rb, u)));
                  }
               }
            }
            return err;
         };
         // old patch data in the new layout
         auto OldData = [&](NURBSPatch &P)
         {
            const int a = P.GetKV(0)->GetNCP(), b = P.GetKV(1)->GetNCP();
            Vector y(a*b*vdim);
            for (int j = 0; j < b; j++)
               for (int i = 0; i < a; i++)
                  for (int l = 0; l < vdim; l++) { y(i + a*(j + b*l)) = P(i, j, l); }
            return y;
         };
         // The new result must be exact. It must agree with the old one
         // wherever the old one is exact; report the cases where it is not.
         auto Check = [&](NURBSPatch &P, const Vector &y, const Knots &kn0,
                          const Knots &kn1, const std::string &what)
         {
            REQUIRE(PointErr(k0, k1, data, kn0, kn1, y) < 1e-12);
            const real_t diff = Compare(P, y, kn0, kn1);
            if (diff > 1e-12)
            {
               const real_t old_err = PointErr(k0, k1, data, kn0, kn1, OldData(P));
               REQUIRE(old_err > 1e-6); // the old result is wrong here
               WARN("old NURBSPatch " << what << " is not exact here (degree "
                    << q << "): pointwise error " << old_err);
            }
         };

         Array<int> n({n0, n1});
         // knot insertion in direction 0, and in direction 1
         Vector ins = MakeVector({0.1, 0.42, 0.8});
         for (int dir = 0; dir < 2; dir++)
         {
            INFO("insertion: q = " << q << ", dir = " << dir);
            NURBSPatch *P = MakeOld();
            P->KnotInsert(dir, ins);
            const Knots &kd = (dir == 0) ? k0 : k1;
            Knots kn = InsertKnots(kd, ins);
            SparseMatrix T;
            Transfer1D(kd, kn, T);
            Vector y;
            ApplyAlongDirection(T, dir, n, vdim, data, y);
            Check(*P, y, dir == 0 ? kn : k0, dir == 0 ? k1 : kn,
                  "KnotInsert, dir " + std::to_string(dir));
            delete P;
         }
         // degree elevation, keeping the continuity
         for (int dir = 0; dir < 2; dir++)
         {
            for (int t : {1, 2})
            {
               INFO("elevation: q = " << q << ", dir = " << dir << ", t = " << t);
               NURBSPatch *P = MakeOld();
               P->DegreeElevate(dir, t);
               const Knots &kd = (dir == 0) ? k0 : k1;
               Knots kn = ElevateDegree(kd, t);
               SparseMatrix T;
               Transfer1D(kd, kn, T);
               Vector y;
               ApplyAlongDirection(T, dir, n, vdim, data, y);
               Check(*P, y, dir == 0 ? kn : k0, dir == 0 ? k1 : kn,
                     "DegreeElevate, dir " + std::to_string(dir) + ", t " +
                     std::to_string(t));
               delete P;
            }
         }
      }
   }

   SECTION("left inverses, nestedness, geometry-respecting construction")
   {
      // coarse geometry: degree 2 with a C0 crease at 0.5
      Knots A(2, MakeVector({0, 0, 0, 0.3, 0.5, 0.5, 1, 1, 1}));
      Vector ins = MakeVector({0.15, 0.4, 0.75});
      Knots B = GeometryRespecting(2, A, ins); // knot insertion only
      Knots C = GeometryRespecting(4, A, ins); // the degree-4 space

      // the multiplicity table
      Vector bp;
      Array<int> mult;
      C.GetBreakpoints(bp, mult);
      // breakpoints 0, .15, .3, .4, .5, .75, 1
      REQUIRE(bp.Size() == 7);
      Array<int> want({5, 1, 3, 1, 4, 1, 5});
      for (int i = 0; i < bp.Size(); i++) { REQUIRE(mult[i] == want[i]); }

      SparseMatrix TAB, TBC, TAC;
      Transfer1D(A, B, TAB);
      Transfer1D(B, C, TBC);
      Transfer1D(A, C, TAC);
      SparseMatrix *TABC = mfem::Mult(TBC, TAB);
      DenseMatrix D1, D2;
      Dense(*TABC, D1);
      Dense(TAC, D2);
      REQUIRE(MaxDiff(D1, D2) < 1e-12);
      delete TABC;

      // exactness: the coarse function equals its transfer everywhere
      Vector c(A.NumBasis()), cC(C.NumBasis());
      c.Randomize(5);
      TAC.Mult(c, cC);
      for (int q = 0; q <= 50; q++)
      {
         const real_t u = q/50.0;
         REQUIRE(EvalSpline(C, cC, u) == MFEM_Approx(EvalSpline(A, c, u)));
      }

      // the maximally smooth space misses the crease
      Knots S = MaxSmooth(4, A, ins);
      SparseMatrix TAS;
      Transfer1D(A, S, TAS);
      Vector cS(S.NumBasis());
      TAS.Mult(c, cS);
      real_t err = 0.0;
      for (int q = 0; q <= 50; q++)
      {
         const real_t u = q/50.0;
         err = std::max(err, std::abs(EvalSpline(S, cS, u) - EvalSpline(A, c, u)));
      }
      REQUIRE(err > 1e-4);

      // R T = I for both left inverses and all pairs
      for (RestrictionType type :
           {
              RestrictionType::Interpolation,
              RestrictionType::L2
           })
      {
         // B is not contained in C: at an inserted knot B is C^1 (degree
         // 2) and C is C^3 (degree 4). Only A is contained in both.
         const Knots *coarse[2] = {&A, &A};
         const Knots *fine[2] = {&B, &C};
         for (int k = 0; k < 2; k++)
         {
            INFO("pair " << k << ", L2 " << (type == RestrictionType::L2));
            SparseMatrix T, R;
            Transfer1D(*coarse[k], *fine[k], T);
            Restriction1D(*fine[k], *coarse[k], type, R);
            SparseMatrix *RT = mfem::Mult(R, T);
            DenseMatrix D;
            Dense(*RT, D);
            DenseMatrix I(D.Height());
            I = 0.0;
            for (int i = 0; i < I.Height(); i++) { I(i, i) = 1.0; }
            REQUIRE(MaxDiff(D, I) < 1e-11);
            delete RT;
         }
      }

      // L2 restriction is the best approximation: perturbing it increases
      // the L2 error of a function that is not in the coarse space
      {
         Vector f(C.NumBasis());
         f.Randomize(7);
         SparseMatrix R, T, M;
         Restriction1D(C, A, RestrictionType::L2, R);
         Transfer1D(A, C, T);
         MassMatrix1D(C, M);
         auto L2err = [&](const Vector &cc)
         {
            Vector e(C.NumBasis()), Me(C.NumBasis());
            T.Mult(cc, e);
            e -= f;
            M.Mult(e, Me);
            return e*Me;
         };
         Vector cr(A.NumBasis());
         R.Mult(f, cr);
         const real_t e0 = L2err(cr);
         for (int i = 0; i < A.NumBasis(); i++)
         {
            Vector cp(cr);
            cp(i) += 1e-3;
            REQUIRE(L2err(cp) > e0);
         }
      }
   }

   SECTION("patch application through Kronecker products")
   {
      // 3D: insertion in all directions at once equals three old insertions
      Knots k(2, MakeVector({0, 0, 0, 0.5, 1, 1, 1}));
      KnotVector ok(2, k.Values());
      const int n = k.NumBasis(), vdim = 4;
      Vector data(n*n*n*vdim);
      data.Randomize(11);
      NURBSPatch P(&ok, &ok, &ok, vdim);
      for (int c = 0; c < n; c++)
         for (int b = 0; b < n; b++)
            for (int a = 0; a < n; a++)
               for (int l = 0; l < vdim; l++)
               {
                  P(a, b, c, l) = data(a + n*(b + n*(c + n*l)));
               }
      Vector ins = MakeVector({0.25, 0.7});
      Knots kn = InsertKnots(k, ins);
      for (int d = 0; d < 3; d++) { P.KnotInsert(d, ins); }
      SparseMatrix T;
      Transfer1D(k, kn, T);
      Array<const SparseMatrix*> A({&T, &T, &T});
      Array<int> sizes({n, n, n});
      Vector y;
      ApplyKronecker(A, sizes, vdim, data, y);
      const int m = kn.NumBasis();
      real_t err = 0.0;
      for (int c = 0; c < m; c++)
         for (int b = 0; b < m; b++)
            for (int a = 0; a < m; a++)
               for (int l = 0; l < vdim; l++)
               {
                  err = std::max(err, std::abs(P(a, b, c, l) -
                                               y(a + m*(b + m*(c + m*l)))));
               }
      REQUIRE(err < 1e-12);
   }
}

namespace
{

// All conforming NURBS meshes of data/ and miniapps/nurbs/meshes.
const char *legacy_meshes[] =
{
   "../../data/ball-nurbs.mesh",
   "../../data/ball-nurbs-single-patch.mesh",
   "../../data/beam-hex-nurbs.mesh",
   "../../data/beam-quad-nurbs.mesh",
   "../../data/beam-quad-nurbs-sf.mesh",
   "../../data/cube-nurbs.mesh",
   "../../data/disc-nurbs.mesh",
   "../../data/disc-nurbs-single-patch.mesh",
   "../../data/nurbs-segments2d.mesh",
   "../../data/nurbs-segments2d-patches.mesh",
   "../../data/nurbs-segments2d-patches-multispan.mesh",
   "../../data/nurbs-segments3d.mesh",
   "../../data/nurbs-segments3d-patches.mesh",
   "../../data/pipe-nurbs-2d.mesh",
   "../../data/pipe-nurbs-log.mesh",
   "../../data/pipe-nurbs.mesh",
   "../../data/segment-nurbs.mesh",
   "../../data/square-disc-nurbs.mesh",
   "../../data/square-disc-nurbs-patch.mesh",
   "../../data/square-nurbs.mesh",
   "../../data/square-nurbs-pw.mesh",
   "../../miniapps/nurbs/meshes/3patch-nurbs-flipedge.mesh",
   "../../miniapps/nurbs/meshes/3patch-nurbs.mesh",
   "../../miniapps/nurbs/meshes/cube-nurbs-deformed.mesh",
   "../../miniapps/nurbs/meshes/cube-nurbs.mesh",
   "../../miniapps/nurbs/meshes/ijk-hex-nurbs.mesh",
   "../../miniapps/nurbs/meshes/plus-nurbs.mesh",
   "../../miniapps/nurbs/meshes/plus-nurbs-permuted.mesh",
   "../../miniapps/nurbs/meshes/square-nurbs-deformed.mesh",
   "../../miniapps/nurbs/meshes/square-nurbs-distorted.mesh",
   "../../miniapps/nurbs/meshes/square-nurbs.mesh",
   "../../miniapps/nurbs/meshes/two-cubes-nurbs-autoedge.mesh",
   "../../miniapps/nurbs/meshes/two-cubes-nurbs.mesh",
   "../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh",
   "../../miniapps/nurbs/meshes/two-squares-nurbs-autoedge.mesh",
   "../../miniapps/nurbs/meshes/two-squares-nurbs.mesh",
   "../../miniapps/nurbs/meshes/two-squares-nurbs-rot.mesh"
};

// Physical point of patch p at parameter u, from the homogeneous net.
void EvalGeometry(const nurbs::LegacyNURBS &L, int p, const real_t *u,
                  Vector &x)
{
   const nurbs::MeshExtension &mext = *L.mext;
   std::vector<nurbs::Knots> kv;
   for (int d = 0; d < mext.Dimension(); d++)
   {
      kv.push_back(L.nodes.PatchKnots(mext, p, d));
   }
   std::unique_ptr<nurbs::Patch> P(nurbs::Patch::New(kv));
   Vector hx;
   P->Evaluate(L.nets[p], L.vdim + 1, u, hx);
   x.SetSize(L.vdim);
   for (int l = 0; l < L.vdim; l++) { x(l) = hx(l)/hx(L.vdim); }
}

} // namespace

TEST_CASE("NURBSNew topology and reader", "[NURBSNew]")
{
   for (const char *fname : legacy_meshes)
   {
      INFO("mesh: " << fname);
      Mesh old(fname, 1, 1, true, NURBSCoreType::Old);
      REQUIRE(old.NURBSExt() != nullptr);
      const NURBSExtension &oext = *old.NURBSExt();

      nurbs::LegacyNURBS L;
      nurbs::TranslateLegacyNURBSMesh(old, L);
      const nurbs::MeshExtension &mext = *L.mext;
      const int dim = mext.Dimension();
      REQUIRE(dim == old.Dimension());
      REQUIRE(L.vdim == old.SpaceDimension());
      REQUIRE(mext.NumPatches() == oext.GetNP());

      // Knot classes and directions agree with the old code: the old knot
      // vector of every patch direction (in the patch direction) equals the
      // class knot vector read in the patch direction.
      for (int p = 0; p < mext.NumPatches(); p++)
      {
         Array<const KnotVector*> okv;
         oext.GetPatchKnotVectors(p, okv);
         for (int d = 0; d < dim; d++)
         {
            Vector t(okv[d]->Size());
            for (int i = 0; i < t.Size(); i++) { t(i) = (*okv[d])[i]; }
            nurbs::Knots ok(okv[d]->GetOrder(), t);
            REQUIRE(nurbs::KnotMatch(ok, 1, L.nodes.PatchKnots(mext, p, d), 1));
         }
      }
      // Elements: same count, same order, same patch and knot span.
      REQUIRE(mext.GetNE() == old.GetNE());
      REQUIRE(mext.GetNBE() == old.GetNBE());
      REQUIRE(mext.GetNV() == old.GetNV());
      for (int e = 0; e < old.GetNE(); e++)
      {
         int ijk[3];
         const int p = mext.GetElementPatch(e, ijk);
         REQUIRE(p == oext.GetElementPatch(e));
         Array<int> oijk(std::max(dim, 2)); // the old 1D table has 2 columns
         oext.GetElementIJK(e, oijk);
         Array<const KnotVector*> okv;
         oext.GetPatchKnotVectors(p, okv);
         for (int d = 0; d < dim; d++)
         {
            Vector bp;
            mext.GetPatchBreakpoints(p, d, bp);
            const int s = okv[d]->GetOrder() + oijk[d];
            REQUIRE(bp(ijk[d]) == MFEM_Approx((*okv[d])[s]));
            REQUIRE(bp(ijk[d] + 1) == MFEM_Approx((*okv[d])[s + 1]));
         }
      }

      // Geometry: the translated nets reproduce the old transformation.
      {
         const IntegrationRule &ir =
            IntRules.Get(old.GetElementBaseGeometry(0), 3);
         Vector xo, xn;
         for (int e = 0; e < old.GetNE(); e++)
         {
            int ijk[3];
            const int p = mext.GetElementPatch(e, ijk);
            ElementTransformation *T = old.GetElementTransformation(e);
            for (int q = 0; q < ir.GetNPoints(); q++)
            {
               const IntegrationPoint &ip = ir.IntPoint(q);
               T->Transform(ip, xo);
               real_t u[3], ipx[3] = {ip.x, ip.y, ip.z};
               for (int d = 0; d < dim; d++)
               {
                  Vector bp;
                  mext.GetPatchBreakpoints(p, d, bp);
                  u[d] = bp(ijk[d]) + ipx[d]*(bp(ijk[d] + 1) - bp(ijk[d]));
               }
               EvalGeometry(L, p, u, xn);
               xn -= xo;
               REQUIRE(xn.Normlinf() < 1e-12*std::max(real_t(1), xo.Normlinf()));
            }
         }
      }

      // Vertex numbering: a vertex shared by several patches gets the same
      // physical position from each of them.
      {
         const nurbs::EntityNumbering &vn = mext.VertexNumbering();
         std::vector<Vector> pos(vn.Size());
         Array<int> n;
         for (int p = 0; p < mext.NumPatches(); p++)
         {
            vn.PatchSizes(p, n);
            std::vector<Vector> bp(dim);
            for (int d = 0; d < dim; d++) { mext.GetPatchBreakpoints(p, d, bp[d]); }
            const Array<int> &map = vn.PatchMap(p);
            const int n1 = (dim > 1) ? n[1] : 1, n2 = (dim > 2) ? n[2] : 1;
            for (int k = 0; k < n2; k++)
               for (int j = 0; j < n1; j++)
                  for (int i = 0; i < n[0]; i++)
                  {
                     real_t u[3];
                     u[0] = bp[0](i);
                     if (dim > 1) { u[1] = bp[1](j); }
                     if (dim > 2) { u[2] = bp[2](k); }
                     Vector x;
                     EvalGeometry(L, p, u, x);
                     const int v = map[i + n[0]*(j + n1*k)];
                     REQUIRE(v >= 0);
                     REQUIRE(v < vn.Size());
                     if (pos[v].Size() == 0) { pos[v] = x; }
                     else
                     {
                        x -= pos[v];
                        REQUIRE(x.Normlinf() < 1e-12);
                     }
                  }
         }
         for (int v = 0; v < vn.Size(); v++) { REQUIRE(pos[v].Size() == L.vdim); }

         // Boundary patches: their points are points of the patches.
         for (int b = 0; b < mext.NumBdrPatches(); b++)
         {
            const Array<int> &map = vn.BdrPatchMap(b);
            for (int i = 0; i < map.Size(); i++)
            {
               REQUIRE(map[i] >= 0);
               REQUIRE(map[i] < vn.Size());
            }
         }
      }

      // Boundary elements are faces of the new mesh: build the mesh topology
      // and check that every boundary element is a boundary face.
      {
         Array<Element*> elements, boundary;
         mext.GetElementTopo(elements);
         mext.GetBdrElementTopo(boundary);
         Mesh m(dim, mext.GetNV(), elements.Size(), boundary.Size(), L.vdim);
         for (int v = 0; v < mext.GetNV(); v++)
         {
            real_t c[3] = {0.0, 0.0, 0.0};
            m.AddVertex(c);
         }
         for (Element *el : elements) { m.AddElement(el); }
         for (Element *el : boundary) { m.AddBdrElement(el); }
         m.FinalizeTopology(false);
         for (int be = 0; be < m.GetNBE(); be++)
         {
            const int f = m.GetBdrElementFaceIndex(be);
            int e1, e2;
            m.GetFaceElements(f, &e1, &e2);
            REQUIRE(e1 >= 0);
            if (dim > 1) { REQUIRE(e2 < 0); }
         }
         // attribute counts agree with the old mesh
         std::map<int, int> na, no;
         for (int be = 0; be < m.GetNBE(); be++) { na[m.GetBdrAttribute(be)]++; }
         for (int be = 0; be < old.GetNBE(); be++) { no[old.GetBdrAttribute(be)]++; }
         REQUIRE(na == no);
      }
   }
}
