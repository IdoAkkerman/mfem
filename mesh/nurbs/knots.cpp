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

#include "knots.hpp"
#include "../../general/error.hpp"

#include <cmath>
#include <sstream>

namespace mfem
{

namespace nurbs
{

Knots::Knots(int degree, const Vector &knots) : p(degree), t(knots)
{
   MFEM_VERIFY(p >= 0, "Knots: negative degree " << p);
   MFEM_VERIFY(t.Size() >= 2*p + 2, "Knots: " << t.Size() << " knots are too "
               "few for degree " << p);
   for (int i = 1; i < t.Size(); i++)
   {
      MFEM_VERIFY(t(i) >= t(i-1), "Knots: knots must be nondecreasing");
   }
   MFEM_VERIFY(Hi() > Lo(), "Knots: empty parameter domain");
}

Knots::Knots(int degree, const Vector &bp, const Array<int> &mult)
   : p(degree)
{
   MFEM_VERIFY(bp.Size() == mult.Size() && bp.Size() >= 2,
               "Knots: invalid breakpoints");
   int m = 0;
   for (int i = 0; i < mult.Size(); i++)
   {
      MFEM_VERIFY(mult[i] >= 1 && mult[i] <= p + 1,
                  "Knots: multiplicity " << mult[i] << " out of range");
      m += mult[i];
   }
   t.SetSize(m);
   for (int i = 0, k = 0; i < bp.Size(); i++)
   {
      if (i > 0) { MFEM_VERIFY(bp(i) > bp(i-1), "Knots: unsorted breakpoints"); }
      for (int j = 0; j < mult[i]; j++) { t(k++) = bp(i); }
   }
   MFEM_VERIFY(t.Size() >= 2*p + 2, "Knots: too few knots");
}

bool Knots::ClampedLo() const { return t(0) == t(p); }

bool Knots::ClampedHi() const { return t(t.Size()-1) == t(NumBasis()); }

int Knots::NumSpans() const
{
   int ns = 0;
   for (int s = p; s < NumBasis(); s++)
   {
      if (t(s) < t(s+1)) { ns++; }
   }
   return ns;
}

int Knots::SpanIndex(int k) const
{
   for (int s = p; s < NumBasis(); s++)
   {
      if (t(s) < t(s+1))
      {
         if (k == 0) { return s; }
         k--;
      }
   }
   MFEM_ABORT("Knots::SpanIndex: span number out of range");
   return -1;
}

int Knots::FindSpan(real_t u) const
{
   const int n = NumBasis();
   if (u >= t(n))
   {
      int s = n - 1;
      while (t(s) == t(s+1)) { s--; }
      return s;
   }
   if (u <= t(p))
   {
      int s = p;
      while (t(s) == t(s+1)) { s++; }
      return s;
   }
   int lo = p, hi = n;
   // invariant: t(lo) <= u < t(hi)
   while (hi - lo > 1)
   {
      const int mid = (lo + hi)/2;
      if (u < t(mid)) { hi = mid; }
      else { lo = mid; }
   }
   return lo;
}

void Knots::EvalBasis(int s, real_t u, Vector &N) const
{
   DenseMatrix ders;
   EvalDerivs(s, u, 0, ders);
   N.SetSize(p + 1);
   for (int j = 0; j <= p; j++) { N(j) = ders(0, j); }
}

void Knots::EvalDerivs(int s, real_t u, int nd, DenseMatrix &ders) const
{
   // Piegl and Tiller, The NURBS Book, 2nd ed., algorithm A2.3.
   MFEM_ASSERT(s >= p && s < NumBasis(), "invalid span");
   ders.SetSize(nd + 1, p + 1);
   ders = 0.0;

   DenseMatrix ndu(p + 1, p + 1), a(2, p + 1);
   Vector left(p + 1), right(p + 1);

   ndu(0, 0) = 1.0;
   for (int j = 1; j <= p; j++)
   {
      left(j) = u - t(s + 1 - j);
      right(j) = t(s + j) - u;
      real_t saved = 0.0;
      for (int r = 0; r < j; r++)
      {
         // lower triangle: knot differences
         ndu(j, r) = right(r + 1) + left(j - r);
         const real_t temp = ndu(r, j - 1)/ndu(j, r);
         // upper triangle: basis functions
         ndu(r, j) = saved + right(r + 1)*temp;
         saved = left(j - r)*temp;
      }
      ndu(j, j) = saved;
   }
   for (int j = 0; j <= p; j++) { ders(0, j) = ndu(j, p); }

   const int n = std::min(nd, p);
   for (int r = 0; r <= p; r++)
   {
      int s1 = 0, s2 = 1;
      a(0, 0) = 1.0;
      for (int k = 1; k <= n; k++)
      {
         real_t d = 0.0;
         const int rk = r - k, pk = p - k;
         if (r >= k)
         {
            a(s2, 0) = a(s1, 0)/ndu(pk + 1, rk);
            d = a(s2, 0)*ndu(rk, pk);
         }
         const int j1 = (rk >= -1) ? 1 : -rk;
         const int j2 = (r - 1 <= pk) ? k - 1 : p - r;
         for (int j = j1; j <= j2; j++)
         {
            a(s2, j) = (a(s1, j) - a(s1, j - 1))/ndu(pk + 1, rk + j);
            d += a(s2, j)*ndu(rk + j, pk);
         }
         if (r <= pk)
         {
            a(s2, k) = -a(s1, k - 1)/ndu(pk + 1, r);
            d += a(s2, k)*ndu(r, pk);
         }
         ders(k, r) = d;
         std::swap(s1, s2);
      }
   }
   int r = p;
   for (int k = 1; k <= n; k++)
   {
      for (int j = 0; j <= p; j++) { ders(k, j) *= r; }
      r *= (p - k);
   }
}

real_t Knots::Greville(int i) const
{
   if (p == 0) { return 0.5*(t(i) + t(i + 1)); }
   real_t g = 0.0;
   for (int j = 1; j <= p; j++) { g += t(i + j); }
   return g/p;
}

void Knots::Greville(Vector &g) const
{
   g.SetSize(NumBasis());
   for (int i = 0; i < NumBasis(); i++) { g(i) = Greville(i); }
}

Knots Knots::Reversed() const
{
   const int m = t.Size();
   const real_t a = Lo() + Hi();
   Vector r(m);
   for (int i = 0; i < m; i++) { r(i) = a - t(m - 1 - i); }
   return Knots(p, r);
}

void Knots::GetBreakpoints(Vector &bp, Array<int> &mult) const
{
   const real_t lo = Lo(), hi = Hi();
   Array<real_t> vals;
   mult.SetSize(0);
   for (int i = 0; i < t.Size(); i++)
   {
      if (t(i) < lo || t(i) > hi) { continue; }
      if (vals.Size() > 0 && t(i) == vals.Last()) { continue; }
      vals.Append(t(i));
      int m = 0;
      for (int j = 0; j < t.Size(); j++) { if (t(j) == t(i)) { m++; } }
      mult.Append(m);
   }
   bp.SetSize(vals.Size());
   for (int i = 0; i < vals.Size(); i++) { bp(i) = vals[i]; }
}

void Knots::Print(std::ostream &os) const
{
   os << "degree " << p << ", knots";
   for (int i = 0; i < t.Size(); i++) { os << ' ' << t(i); }
}

bool KnotMatch(const Knots &k1, int dir1, const Knots &k2, int dir2)
{
   MFEM_ASSERT(std::abs(dir1) == 1 && std::abs(dir2) == 1, "invalid direction");
   if (k1.Degree() != k2.Degree() || k1.Size() != k2.Size()) { return false; }
   const int m = k1.Size();
   const bool rev = (dir1 != dir2);
   const real_t len = std::max(k1.Hi() - k1.Lo(), k2.Hi() - k2.Lo());
   const real_t tol = knot_tol*len;
   // Read k2 in the direction of k1: reversal maps u -> lo + hi - u.
   const real_t a2 = k2.Lo() + k2.Hi();
   auto v2 = [&](int i) { return rev ? a2 - k2[m - 1 - i] : k2[i]; };
   const real_t shift = k1.Lo() - (rev ? a2 - k2.Hi() : k2.Lo());
   if (std::abs(shift) > tol) { return false; }
   for (int i = 0; i < m; i++)
   {
      if (std::abs(k1[i] - v2(i)) > tol) { return false; }
      // equal multiplicities: repeated knots must be repeated in both
      if (i > 0 && ((k1[i] == k1[i-1]) != (v2(i) == v2(i-1)))) { return false; }
   }
   return true;
}

void VerifyKnotMatch(const Knots &k1, int dir1, const Knots &k2, int dir2,
                     const char *where)
{
   if (KnotMatch(k1, dir1, k2, dir2)) { return; }
   std::ostringstream s1, s2;
   k1.Print(s1);
   k2.Print(s2);
   MFEM_ABORT(where << ": knot vectors do not match:\n  (" << dir1 << ") "
              << s1.str() << "\n  (" << dir2 << ") " << s2.str());
}

} // namespace nurbs

} // namespace mfem
