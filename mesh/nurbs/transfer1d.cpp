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

#include "transfer1d.hpp"
#include "../../general/error.hpp"
#include "../../fem/intrules.hpp"
#include "../../fem/geom.hpp"

#include <cmath>
#include <vector>
#include <algorithm>

namespace mfem
{

namespace nurbs
{

namespace
{

/** Banded LU factorization without pivoting. Used for collocation matrices
    at Greville points (totally positive, so elimination without pivoting is
    stable, de Boor 1976) and for spline mass matrices (SPD). */
class BandedLU
{
   int n = 0, kl = 0, ku = 0;
   std::vector<real_t> a; // row i, column j stored at a[i*w + (j - i + kl)]

   int W() const { return kl + ku + 1; }
   real_t &A(int i, int j) { return a[i*W() + (j - i + kl)]; }

public:
   explicit BandedLU(const SparseMatrix &M)
   {
      n = M.Height();
      MFEM_VERIFY(M.Width() == n, "BandedLU: square matrix expected");
      const int *I = M.GetI(), *J = M.GetJ();
      for (int i = 0; i < n; i++)
      {
         for (int q = I[i]; q < I[i + 1]; q++)
         {
            kl = std::max(kl, i - J[q]);
            ku = std::max(ku, J[q] - i);
         }
      }
      // fill-in of LU without pivoting stays inside the band
      a.assign(n*W(), 0.0);
      const real_t *V = M.GetData();
      for (int i = 0; i < n; i++)
      {
         for (int q = I[i]; q < I[i + 1]; q++) { A(i, J[q]) += V[q]; }
      }
      for (int k = 0; k < n; k++)
      {
         const real_t piv = A(k, k);
         MFEM_VERIFY(std::abs(piv) > 0.0, "BandedLU: zero pivot at " << k
                     << "; the points do not satisfy the Schoenberg-Whitney "
                     "condition?");
         for (int i = k + 1; i <= std::min(n - 1, k + kl); i++)
         {
            const real_t l = A(i, k)/piv;
            A(i, k) = l;
            for (int j = k + 1; j <= std::min(n - 1, k + ku); j++)
            {
               A(i, j) -= l*A(k, j);
            }
         }
      }
   }

   void Solve(real_t *x)
   {
      for (int i = 0; i < n; i++)
      {
         for (int j = std::max(0, i - kl); j < i; j++) { x[i] -= A(i, j)*x[j]; }
      }
      for (int i = n - 1; i >= 0; i--)
      {
         for (int j = i + 1; j <= std::min(n - 1, i + ku); j++)
         {
            x[i] -= A(i, j)*x[j];
         }
         x[i] /= A(i, i);
      }
   }
};

/// X = M^{-1} B, column by column, dropping entries below a relative
/// threshold (these are round-off of exact zeros).
void SolveColumns(const SparseMatrix &M, const SparseMatrix &B, SparseMatrix &X)
{
   BandedLU lu(M);
   const int n = B.Height(), m = B.Width();
   DenseMatrix Bd;
   B.ToDenseMatrix(Bd);
   SparseMatrix Xs(n, m);
   std::vector<real_t> col(n);
   for (int j = 0; j < m; j++)
   {
      real_t bmax = 0.0;
      for (int i = 0; i < n; i++) { col[i] = Bd(i, j); bmax = std::max(bmax, std::abs(col[i])); }
      if (bmax == 0.0) { continue; }
      lu.Solve(col.data());
      real_t xmax = 0.0;
      for (int i = 0; i < n; i++) { xmax = std::max(xmax, std::abs(col[i])); }
      for (int i = 0; i < n; i++)
      {
         if (std::abs(col[i]) > 1e-14*xmax) { Xs.Set(i, j, col[i]); }
      }
   }
   Xs.Finalize();
   X.Swap(Xs);
}

/// Merge the breakpoints of @a k with @a inserted; mark which are new.
void MergedBreakpoints(const Knots &k, const Vector &inserted, Vector &bp,
                       Array<int> &mult, Array<bool> &is_new)
{
   Vector cbp;
   Array<int> cmult;
   k.GetBreakpoints(cbp, cmult);
   const real_t tol = knot_tol*(k.Hi() - k.Lo());
   std::vector<std::pair<real_t, int>> all; // value, coarse multiplicity or 0
   for (int i = 0; i < cbp.Size(); i++) { all.push_back({cbp(i), cmult[i]}); }
   for (int i = 0; i < inserted.Size(); i++)
   {
      const real_t v = inserted(i);
      MFEM_VERIFY(v > k.Lo() + tol && v < k.Hi() - tol, "inserted knot "
                  << v << " is not inside the domain");
      bool found = false;
      for (auto &a : all) { if (std::abs(a.first - v) <= tol) { found = true; } }
      MFEM_VERIFY(!found, "inserted knot " << v << " is already present");
      all.push_back({v, 0});
   }
   std::sort(all.begin(), all.end());
   bp.SetSize(static_cast<int>(all.size()));
   mult.SetSize(bp.Size());
   is_new.SetSize(bp.Size());
   for (int i = 0; i < bp.Size(); i++)
   {
      bp(i) = all[i].first;
      mult[i] = all[i].second;
      is_new[i] = (all[i].second == 0);
   }
}

} // namespace

void CollocationMatrix(const Knots &k, const Vector &x, SparseMatrix &B,
                       const Array<int> *side)
{
   const int p = k.Degree();
   const real_t tol = knot_tol*(k.Hi() - k.Lo());
   SparseMatrix Bs(x.Size(), k.NumBasis());
   Vector N;
   for (int i = 0; i < x.Size(); i++)
   {
      // a one-sided limit: the span on that side of x (the polynomial of
      // that span evaluated at x)
      const int sd = side ? (*side)[i] : 0;
      const int s = k.FindSpan(x(i) + sd*tol);
      k.EvalBasis(s, x(i), N);
      for (int j = 0; j <= p; j++)
      {
         if (N(j) != 0.0) { Bs.Set(i, s - p + j, N(j)); }
      }
   }
   Bs.Finalize();
   B.Swap(Bs);
}

void MassMatrix1D(const Knots &k, SparseMatrix &M)
{
   const int p = k.Degree();
   const int n = k.NumBasis();
   SparseMatrix Ms(n, n);
   const IntegrationRule &ir = IntRules.Get(Geometry::SEGMENT, 2*p + 1);
   Vector N;
   for (int e = 0; e < k.NumSpans(); e++)
   {
      const int s = k.SpanIndex(e);
      const real_t a = k[s], h = k[s + 1] - k[s];
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         k.EvalBasis(s, a + ip.x*h, N);
         for (int i = 0; i <= p; i++)
         {
            for (int j = 0; j <= p; j++)
            {
               Ms.Add(s - p + i, s - p + j, ip.weight*h*N(i)*N(j));
            }
         }
      }
   }
   Ms.Finalize();
   M.Swap(Ms);
}

/** The sides of the evaluation at the Greville points @a x of @a k: where
    a Greville point lies on an interior discontinuity (a knot of
    multiplicity p + 1) at the end (start) of its function's support, two
    functions share the point and the basis is evaluated as the limit from
    the left (right): side -1 (+1). Otherwise 0. With these sides the
    collocation matrix is block diagonal over the C^-1 pieces, each block a
    clamped Greville collocation (Schoenberg-Whitney holds). */
static void GrevilleSides(const Knots &k, const Vector &x, Array<int> &side)
{
   const int p = k.Degree();
   const real_t tol = knot_tol*(k.Hi() - k.Lo());
   side.SetSize(x.Size());
   side = 0;
   if (p == 0) { return; } // span midpoints
   for (int i = 0; i < x.Size(); i++)
   {
      const real_t a = k[i], b = k[i + p + 1];
      if (std::abs(x(i) - b) <= tol && b < k.Hi() - tol) { side[i] = -1; }
      else if (std::abs(x(i) - a) <= tol && a > k.Lo() + tol) { side[i] = 1; }
   }
}

void Transfer1D(const Knots &from, const Knots &to, SparseMatrix &T)
{
   MFEM_VERIFY(to.ClampedLo() && to.ClampedHi(), "Transfer1D: the target "
               "knot vector must be clamped; open knot vectors are handled "
               "by restricting the operator of the global knot vector");
   const real_t tol = knot_tol*(to.Hi() - to.Lo());
   MFEM_VERIFY(std::abs(from.Lo() - to.Lo()) <= tol &&
               std::abs(from.Hi() - to.Hi()) <= tol,
               "Transfer1D: the two spaces have different domains");
   Vector x;
   Array<int> side;
   to.Greville(x);
   GrevilleSides(to, x, side);
   SparseMatrix C, E;
   CollocationMatrix(to, x, C, &side);
   CollocationMatrix(from, x, E, &side);
   SolveColumns(C, E, T);
}

void Restriction1D(const Knots &fine, const Knots &coarse,
                   RestrictionType type, SparseMatrix &R)
{
   if (type == RestrictionType::Interpolation)
   {
      Transfer1D(fine, coarse, R);
      return;
   }
   SparseMatrix T, Mf;
   Transfer1D(coarse, fine, T);
   MassMatrix1D(fine, Mf);
   SparseMatrix *Tt = mfem::Transpose(T);
   SparseMatrix *TtMf = mfem::Mult(*Tt, Mf);
   SparseMatrix *Mc = mfem::Mult(*TtMf, T);
   SolveColumns(*Mc, *TtMf, R);
   delete Mc;
   delete TtMf;
   delete Tt;
}

Knots InsertKnots(const Knots &k, const Vector &values)
{
   const int p = k.Degree();
   Vector t(k.Size() + values.Size());
   for (int i = 0; i < k.Size(); i++) { t(i) = k[i]; }
   for (int i = 0; i < values.Size(); i++) { t(k.Size() + i) = values(i); }
   std::sort(t.GetData(), t.GetData() + t.Size());
   return Knots(p, t);
}

Knots ElevateDegree(const Knots &k, int t)
{
   MFEM_VERIFY(t >= 0, "ElevateDegree: negative elevation");
   MFEM_VERIFY(k.ClampedLo() && k.ClampedHi(),
               "ElevateDegree: clamped knot vector expected");
   Vector bp;
   Array<int> mult;
   k.GetBreakpoints(bp, mult);
   for (int i = 0; i < mult.Size(); i++) { mult[i] += t; }
   return Knots(k.Degree() + t, bp, mult);
}

Knots GeometryRespecting(int p, const Knots &coarse, const Vector &inserted)
{
   const int q = coarse.Degree();
   MFEM_VERIFY(p >= q, "GeometryRespecting: degree " << p
               << " below the coarse degree " << q);
   MFEM_VERIFY(coarse.ClampedLo() && coarse.ClampedHi(),
               "GeometryRespecting: clamped coarse knot vector expected");
   Vector bp;
   Array<int> mult;
   Array<bool> is_new;
   MergedBreakpoints(coarse, inserted, bp, mult, is_new);
   const int nb = bp.Size();
   for (int i = 0; i < nb; i++)
   {
      if (i == 0 || i == nb - 1) { mult[i] = p + 1; }
      else if (is_new[i]) { mult[i] = 1; }
      else { mult[i] += p - q; }
   }
   return Knots(p, bp, mult);
}

Knots MaxSmooth(int p, const Knots &coarse, const Vector &inserted)
{
   Vector bp;
   Array<int> mult;
   Array<bool> is_new;
   MFEM_VERIFY(coarse.ClampedLo() && coarse.ClampedHi(),
               "MaxSmooth: clamped coarse knot vector expected");
   MergedBreakpoints(coarse, inserted, bp, mult, is_new);
   const int nb = bp.Size();
   for (int i = 0; i < nb; i++)
   {
      if (i == 0 || i == nb - 1) { mult[i] = p + 1; }
      else if (is_new[i]) { mult[i] = 1; }
      else { mult[i] = std::min(mult[i], p + 1); }
   }
   return Knots(p, bp, mult);
}

} // namespace nurbs

} // namespace mfem
