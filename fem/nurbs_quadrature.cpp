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

#include "nurbs_quadrature.hpp"
#include "geom.hpp"
#include "../mesh/nurbs.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace mfem
{

// ---------------------------------------------------------------------------
// SplineSpace1D
// ---------------------------------------------------------------------------

SplineSpace1D::SplineSpace1D(int degree_, const Vector &breakpoints,
                             const Array<int> &continuity)
   : degree(degree_), breaks(breakpoints)
{
   MFEM_VERIFY(degree >= 0, "Invalid degree");
   MFEM_VERIFY(breaks.Size() >= 2 && continuity.Size() == breaks.Size(),
               "Invalid breakpoints or continuity");
   continuity.Copy(cont);
   Finalize();
}

SplineSpace1D::SplineSpace1D(const KnotVector &kv)
{
   degree = kv.GetOrder();
   std::vector<real_t> b;
   std::vector<int> r;
   int i = 0;
   while (i < kv.Size())
   {
      int m = 1;
      while (i + m < kv.Size() && kv[i + m] == kv[i]) { m++; }
      b.push_back(kv[i]);
      r.push_back(degree - m);
      i += m;
   }
   breaks.SetSize((int) b.size());
   cont.SetSize((int) r.size());
   for (int j = 0; j < breaks.Size(); ++j)
   {
      breaks(j) = b[j];
      cont[j] = r[j];
   }
   Finalize();
}

SplineSpace1D SplineSpace1D::Polynomials(int degree, real_t a, real_t b)
{
   Vector br(2);
   br(0) = a;
   br(1) = b;
   Array<int> c(2);
   c = -1;
   return SplineSpace1D(degree, br, c);
}

SplineSpace1D SplineSpace1D::FromBreakpoints(int degree,
                                             const Vector &breakpoints,
                                             int continuity)
{
   Array<int> c(breakpoints.Size());
   c = continuity;
   return SplineSpace1D(degree, breakpoints, c);
}

void SplineSpace1D::Finalize()
{
   MFEM_VERIFY(breaks.Size() >= 2, "Invalid breakpoints");
   for (int j = 0; j + 1 < breaks.Size(); ++j)
   {
      MFEM_VERIFY(breaks(j) < breaks(j + 1), "Breakpoints must increase");
   }

   // Keep the end points and the interior breakpoints that are breaks.
   std::vector<real_t> b;
   std::vector<int> r;
   const int nb = breaks.Size();
   for (int j = 0; j < nb; ++j)
   {
      const bool end = (j == 0 || j == nb - 1);
      const int rj = end ? -1 : std::max(cont[j], -1);
      if (end || rj < degree)
      {
         b.push_back(breaks(j));
         r.push_back(rj);
      }
   }
   breaks.SetSize((int) b.size());
   cont.SetSize((int) r.size());
   for (int j = 0; j < breaks.Size(); ++j)
   {
      breaks(j) = b[j];
      cont[j] = r[j];
   }

   // Open knot vector: multiplicity degree - r at each breakpoint.
   int nk = 0;
   for (int j = 0; j < cont.Size(); ++j) { nk += degree - cont[j]; }
   knots.SetSize(nk);
   int k = 0;
   for (int j = 0; j < cont.Size(); ++j)
   {
      for (int m = 0; m < degree - cont[j]; ++m) { knots(k++) = breaks(j); }
   }
}

int SplineSpace1D::Dimension() const
{
   return knots.Size() - degree - 1;
}

// Merge the breakpoints of two spaces on the same domain. For each merged
// breakpoint, the continuity of a space without a break there is "infinite".
static void MergeBreakpoints(const Vector &b1, const Array<int> &c1,
                             const Vector &b2, const Array<int> &c2,
                             Vector &b, Array<int> &c)
{
   const real_t a = b1(0), e = b1(b1.Size() - 1);
   MFEM_VERIFY(std::abs(b2(0) - a) <= 1e-12 * (e - a) &&
               std::abs(b2(b2.Size() - 1) - e) <= 1e-12 * (e - a),
               "Spline spaces must have the same domain");
   const real_t eps = 1e-12 * (e - a);

   // A breakpoint of only one of the spaces keeps its continuity, since the
   // other space is smooth there.
   std::vector<real_t> bm;
   std::vector<int> cm;
   int i = 0, j = 0;
   while (i < b1.Size() || j < b2.Size())
   {
      if (j == b2.Size() || (i < b1.Size() && b1(i) < b2(j) - eps))
      {
         bm.push_back(b1(i));
         cm.push_back(c1[i]);
         i++;
      }
      else if (i == b1.Size() || b2(j) < b1(i) - eps)
      {
         bm.push_back(b2(j));
         cm.push_back(c2[j]);
         j++;
      }
      else // Same breakpoint
      {
         bm.push_back(b1(i));
         cm.push_back(std::min(c1[i], c2[j]));
         i++;
         j++;
      }
   }
   b.SetSize((int) bm.size());
   c.SetSize((int) cm.size());
   for (int k = 0; k < b.Size(); ++k)
   {
      b(k) = bm[k];
      c[k] = cm[k];
   }
}

SplineSpace1D SplineSpace1D::Product(const SplineSpace1D &other) const
{
   Vector b;
   Array<int> c;
   MergeBreakpoints(breaks, cont, other.breaks, other.cont, b, c);
   return SplineSpace1D(degree + other.degree, b, c);
}

SplineSpace1D SplineSpace1D::Union(const SplineSpace1D &other) const
{
   Vector b;
   Array<int> c;
   MergeBreakpoints(breaks, cont, other.breaks, other.cont, b, c);
   return SplineSpace1D(std::max(degree, other.degree), b, c);
}

SplineSpace1D SplineSpace1D::Derivative() const
{
   MFEM_VERIFY(degree >= 1, "The derivative of a piecewise constant space is "
               "not a spline space");
   Array<int> c(cont.Size());
   for (int j = 0; j < c.Size(); ++j) { c[j] = std::max(cont[j] - 1, -1); }
   return SplineSpace1D(degree - 1, breaks, c);
}

SplineSpace1D SplineSpace1D::UniformRefinement(int factor,
                                               int continuity) const
{
   MFEM_VERIFY(factor >= 1, "Invalid refinement factor");
   const int r = (continuity < -1) ? degree - 1 : continuity;
   const int ne = GetNE();
   Vector b(ne * factor + 1);
   Array<int> c(ne * factor + 1);
   for (int e = 0; e < ne; ++e)
   {
      const real_t h = (breaks(e + 1) - breaks(e)) / factor;
      b(e * factor) = breaks(e);
      c[e * factor] = cont[e];
      for (int k = 1; k < factor; ++k)
      {
         b(e * factor + k) = breaks(e) + k * h;
         c[e * factor + k] = r;
      }
   }
   b(ne * factor) = breaks(ne);
   c[ne * factor] = cont[ne];
   return SplineSpace1D(degree, b, c);
}

SplineSpace1D SplineSpace1D::DegreeElevate(int t) const
{
   MFEM_VERIFY(t >= 0, "Invalid degree elevation");
   return SplineSpace1D(degree + t, breaks, cont);
}

bool SplineSpace1D::IsSubspaceOf(const SplineSpace1D &other) const
{
   if (degree > other.degree) { return false; }
   const real_t a = breaks(0), e = breaks(breaks.Size() - 1);
   const real_t eps = 1e-12 * (e - a);
   if (std::abs(other.breaks(0) - a) > eps ||
       std::abs(other.breaks(other.breaks.Size() - 1) - e) > eps)
   {
      return false;
   }
   // Every interior break of this space must be a break of the other space,
   // with at most the same continuity.
   for (int j = 1; j + 1 < breaks.Size(); ++j)
   {
      bool found = false;
      for (int k = 1; k + 1 < other.breaks.Size(); ++k)
      {
         if (std::abs(other.breaks(k) - breaks(j)) <= eps)
         {
            found = (other.cont[k] <= cont[j]);
            break;
         }
      }
      if (!found) { return false; }
   }
   return true;
}

void SplineSpace1D::GetKnots(Vector &k) const { k = knots; }

KnotVector *SplineSpace1D::NewKnotVector() const
{
   return new KnotVector(degree, knots);
}

int SplineSpace1D::FindSpan(real_t x) const
{
   const int n = Dimension();
   if (x >= knots(n)) { return n - 1; }
   if (x <= knots(degree)) { return degree; }
   int low = degree, high = n;
   int mid = (low + high) / 2;
   while (x < knots(mid) || x >= knots(mid + 1))
   {
      if (x < knots(mid)) { high = mid; }
      else { low = mid; }
      mid = (low + high) / 2;
   }
   return mid;
}

// Values of the B-splines of degree q that are nonzero on knot span s, at x:
// N(k) is B-spline s - q + k (The NURBS Book, algorithm A2.2).
static void BasisFunctions(const Vector &U, int s, real_t x, int q,
                           real_t *N)
{
   std::vector<real_t> left(q + 1), right(q + 1);
   N[0] = 1.0;
   for (int j = 1; j <= q; ++j)
   {
      left[j] = x - U(s + 1 - j);
      right[j] = U(s + j) - x;
      real_t saved = 0.0;
      for (int r = 0; r < j; ++r)
      {
         const real_t temp = N[r] / (right[r + 1] + left[j - r]);
         N[r] = saved + right[r + 1] * temp;
         saved = left[j - r] * temp;
      }
      N[j] = saved;
   }
}

void SplineSpace1D::CalcShape(real_t x, int &first, Vector &shape,
                              Vector *dshape) const
{
   const int p = degree;
   const int s = FindSpan(x);
   first = s - p;
   shape.SetSize(p + 1);
   BasisFunctions(knots, s, x, p, shape.GetData());
   if (!dshape) { return; }

   dshape->SetSize(p + 1);
   *dshape = 0.0;
   if (p == 0) { return; }
   std::vector<real_t> Nm(p);
   BasisFunctions(knots, s, x, p - 1, Nm.data());
   for (int k = 0; k <= p; ++k)
   {
      const int i = first + k;
      real_t d = 0.0;
      if (k >= 1)
      {
         const real_t den = knots(i + p) - knots(i);
         if (den > 0.0) { d += p * Nm[k - 1] / den; }
      }
      if (k <= p - 1)
      {
         const real_t den = knots(i + p + 1) - knots(i + 1);
         if (den > 0.0) { d -= p * Nm[k] / den; }
      }
      (*dshape)(k) = d;
   }
}

void SplineSpace1D::GetBasisIntegrals(Vector &integrals) const
{
   const int n = Dimension();
   integrals.SetSize(n);
   for (int i = 0; i < n; ++i)
   {
      integrals(i) = (knots(i + degree + 1) - knots(i)) / (degree + 1);
   }
}

// ---------------------------------------------------------------------------
// NURBSPatchRule1D
// ---------------------------------------------------------------------------

NURBSPatchRule1D::NURBSPatchRule1D(const KnotVector &kv, Type type_, int Q_)
   : type(type_), Q(Q_)
{
   MFEM_VERIFY(Q >= 1, "At least one point per element is required");
   const int p = kv.GetOrder();
   std::vector<real_t> a, h;
   for (int i = 0; i < kv.GetNKS(); ++i)
   {
      if (kv.isElement(i))
      {
         a.push_back(kv[p + i]);
         h.push_back(kv[p + i + 1] - kv[p + i]);
      }
   }
   ne = (int) a.size();
   elem_a.SetSize(ne);
   elem_h.SetSize(ne);
   for (int e = 0; e < ne; ++e)
   {
      elem_a(e) = a[e];
      elem_h(e) = h[e];
   }

   const SplineSpace1D V(kv);
   space_S = V.Product(V);
}

NURBSPatchRule1D::NURBSPatchRule1D(const SplineSpace1D &S, Type type_,
                                   int Q_)
   : type(type_), Q(Q_), space_S(S)
{
   MFEM_VERIFY(Q >= 1, "At least one point per element is required");
   const Vector &b = S.Breakpoints();
   ne = S.GetNE();
   elem_a.SetSize(ne);
   elem_h.SetSize(ne);
   for (int e = 0; e < ne; ++e)
   {
      elem_a(e) = b(e);
      elem_h(e) = b(e + 1) - b(e);
   }
}

int NURBSPatchRule1D::GetNumParameters() const
{
   switch (type)
   {
      case Type::GAUSS: return 0;
      case Type::FREE: return 2 * ne * Q;
      case Type::SHARED_POINTS: return Q + ne * Q;
      case Type::SHARED_POINTS_WEIGHTS: return 2 * Q;
   }
   return 0;
}

int NURBSPatchRule1D::PointColumn(int e, int q) const
{
   return (type == Type::FREE) ? e * Q + q : q;
}

int NURBSPatchRule1D::WeightColumn(int e, int q) const
{
   switch (type)
   {
      case Type::FREE: return ne * Q + e * Q + q;
      case Type::SHARED_POINTS: return Q + e * Q + q;
      default: return Q + q;
   }
}

void NURBSPatchRule1D::GetParameters(Vector &theta) const
{
   theta.SetSize(GetNumParameters());
   for (int e = 0; e < ne; ++e)
   {
      for (int q = 0; q < Q; ++q)
      {
         theta(PointColumn(e, q)) = xi(q, e);
         theta(WeightColumn(e, q)) = w(q, e);
      }
   }
}

void NURBSPatchRule1D::SetParameters(const Vector &theta)
{
   for (int e = 0; e < ne; ++e)
   {
      for (int q = 0; q < Q; ++q)
      {
         // Keep the points inside their elements.
         xi(q, e) = std::min(std::max(theta(PointColumn(e, q)), real_t(0)),
                             real_t(1));
         w(q, e) = theta(WeightColumn(e, q));
      }
   }
}

void NURBSPatchRule1D::Residual(const SplineSpace1D &X, Vector &r,
                                DenseMatrix *J) const
{
   const int m = X.Dimension();
   Vector exact;
   X.GetBasisIntegrals(exact);
   r.SetSize(m);
   r = exact;
   r.Neg();
   if (J)
   {
      J->SetSize(m, GetNumParameters());
      *J = 0.0;
   }

   Vector N, dN;
   int first;
   for (int e = 0; e < ne; ++e)
   {
      const real_t a = elem_a(e), h = elem_h(e);
      for (int q = 0; q < Q; ++q)
      {
         const real_t x = a + h * xi(q, e);
         X.CalcShape(x, first, N, J ? &dN : nullptr);
         for (int k = 0; k < N.Size(); ++k)
         {
            const int i = first + k;
            r(i) += h * w(q, e) * N(k);
            if (J)
            {
               (*J)(i, PointColumn(e, q)) += h * w(q, e) * h * dN(k);
               (*J)(i, WeightColumn(e, q)) += h * N(k);
            }
         }
      }
   }

   if (norm == Norm::RELATIVE)
   {
      for (int i = 0; i < m; ++i)
      {
         r(i) /= exact(i);
         if (J)
         {
            for (int j = 0; j < J->Width(); ++j) { (*J)(i, j) /= exact(i); }
         }
      }
   }
}

void NURBSPatchRule1D::Compute()
{
   if (computed) { return; }
   computed = true;
   iterations = 0;

   SetGauss();
   if (type == Type::GAUSS) { return; }
   const int n = GetNumParameters();

   // If there are enough unknowns, first try to make the rule exact on T
   // itself, which contains S. This is faster and more reliable than fitting
   // T in the least-squares sense.
   if (use_T && space_T.Dimension() <= n && space_S.IsSubspaceOf(space_T))
   {
      std::swap(space_S, space_T);
      iterations = Iterate(false);
      std::swap(space_S, space_T);
      hard_S = (space_S.Dimension() <= n);
      if (MaxError(space_T) < 1e-10 && MaxError(space_S) < 1e-10)
      {
         return;
      }
      SetGauss();
   }

   // Otherwise, first make the rule exact on S, then, from that rule, use the
   // remaining freedom to fit T. Fitting T from the Gauss rule directly can
   // end in a rule that is not exact on S.
   iterations += Iterate(false);
   if (use_T) { iterations += Iterate(true); }
}

void NURBSPatchRule1D::SetGauss()
{
   // The Gauss-Legendre rule with Q points on every element.
   const IntegrationRule &gauss = IntRules.Get(Geometry::SEGMENT, 2 * Q - 1);
   MFEM_VERIFY(gauss.GetNPoints() == Q, "Unexpected Gauss rule");
   xi.SetSize(Q, ne);
   w.SetSize(Q, ne);
   for (int e = 0; e < ne; ++e)
   {
      for (int q = 0; q < Q; ++q)
      {
         xi(q, e) = gauss.IntPoint(q).x;
         w(q, e) = gauss.IntPoint(q).weight;
      }
   }
}

int NURBSPatchRule1D::Iterate(bool fit_T)
{
   int iter = 0;
   const int n = GetNumParameters();
   const int mS = space_S.Dimension();
   hard_S = (mS <= n);

   // Weight of S in the merit function, and in the least-squares problem if
   // exactness on S cannot be imposed as a hard constraint.
   const real_t mu = 1e6;

   Vector theta, theta_new, rS, rT, delta;
   DenseMatrix JS, JT;

   auto merit = [&](const Vector &r_S, const Vector &r_T)
   {
      return mu * (r_S * r_S) + (fit_T ? r_T * r_T : 0.0);
   };

   // Which parameters are reference points, which must stay in [0,1].
   std::vector<bool> is_point(n, false);
   for (int e = 0; e < ne; ++e)
   {
      for (int q = 0; q < Q; ++q) { is_point[PointColumn(e, q)] = true; }
   }

   GetParameters(theta);
   Residual(space_S, rS, &JS);

   // When fitting T to a rule that is already exact on S, every trial step is
   // followed by corrections that restore exactness on S, so that the
   // exactness is not traded for a smaller error on T.
   const bool restore_S = fit_T && hard_S;
   const real_t s_tol = std::max(real_t(1e-12), 10.0 * rS.Normlinf());
   if (fit_T) { Residual(space_T, rT, &JT); }
   real_t phi = merit(rS, rT);

   for (iter = 0; iter < max_iter; ++iter)
   {
      if (!fit_T && std::sqrt(rS * rS) < tol) { break; }

      // Gauss-Newton matrix and gradient of the T part.
      DenseMatrix H(n);
      Vector g(n);
      H = 0.0;
      g = 0.0;
      if (fit_T)
      {
         for (int i = 0; i < n; ++i)
         {
            for (int j = 0; j < n; ++j)
            {
               real_t s = 0.0;
               for (int k = 0; k < JT.Height(); ++k)
               {
                  s += JT(k, i) * JT(k, j);
               }
               H(i, j) = s;
            }
            real_t s = 0.0;
            for (int k = 0; k < JT.Height(); ++k) { s += JT(k, i) * rT(k); }
            g(i) = s;
         }
      }
      // Small regularization, relative to the scale of the problem.
      real_t scale = 1.0;
      for (int i = 0; i < n; ++i) { scale = std::max(scale, H(i, i)); }
      const real_t reg = 1e-12 * scale;

      // Compute the Gauss-Newton step with the parameters in @a fixed held
      // constant.
      auto solve_step = [&](const std::vector<bool> &fixed, Vector &d)
      {
         d.SetSize(n);
         if (hard_S)
         {
            // Minimize the linearized T error subject to the linearized
            // exactness on S, via the KKT system.
            DenseMatrix K(n + mS);
            Vector rhs(n + mS), sol(n + mS);
            K = 0.0;
            for (int i = 0; i < n; ++i)
            {
               for (int j = 0; j < n; ++j) { K(i, j) = H(i, j); }
               K(i, i) += reg;
               rhs(i) = -g(i);
            }
            for (int k = 0; k < mS; ++k)
            {
               for (int j = 0; j < n; ++j)
               {
                  K(n + k, j) = JS(k, j);
                  K(j, n + k) = JS(k, j);
               }
               K(n + k, n + k) = -1e-14;
               rhs(n + k) = -rS(k);
            }
            for (int i = 0; i < n; ++i)
            {
               if (!fixed[i]) { continue; }
               for (int j = 0; j < n + mS; ++j) { K(i, j) = K(j, i) = 0.0; }
               K(i, i) = 1.0;
               rhs(i) = 0.0;
            }
            DenseMatrixInverse Kinv(K);
            Kinv.Mult(rhs, sol);
            for (int i = 0; i < n; ++i) { d(i) = sol(i); }
         }
         else
         {
            // Least squares on S (weighted by mu) and T together.
            DenseMatrix A(H);
            Vector b(g);
            for (int i = 0; i < n; ++i)
            {
               for (int j = 0; j < n; ++j)
               {
                  real_t sum = 0.0;
                  for (int k = 0; k < mS; ++k) { sum += JS(k, i) * JS(k, j); }
                  A(i, j) += mu * sum;
               }
               real_t sum = 0.0;
               for (int k = 0; k < mS; ++k) { sum += JS(k, i) * rS(k); }
               b(i) += mu * sum;
               A(i, i) += mu * reg;
            }
            b.Neg();
            for (int i = 0; i < n; ++i)
            {
               if (!fixed[i]) { continue; }
               for (int j = 0; j < n; ++j) { A(i, j) = A(j, i) = 0.0; }
               A(i, i) = 1.0;
               b(i) = 0.0;
            }
            DenseMatrixInverse Ainv(A);
            Ainv.Mult(b, d);
         }
      };

      // Backtracking line search on the merit function, along @a d.
      auto line_search = [&](const Vector &d)
      {
         real_t alpha = 1.0;
         Vector rS_new, rT_new;
         for (int ls = 0; ls < 40; ++ls, alpha *= 0.5)
         {
            theta_new = theta;
            theta_new.Add(alpha, d);
            SetParameters(theta_new);
            if (restore_S)
            {
               if (!RestoreS(s_tol, rS_new)) { continue; }
            }
            else { Residual(space_S, rS_new, nullptr); }
            if (fit_T) { Residual(space_T, rT_new, nullptr); }
            const real_t phi_new = merit(rS_new, rT_new);
            if (phi_new < phi)
            {
               phi = phi_new;
               return true;
            }
         }
         return false;
      };

      // First the plain step, with points projected back into their
      // elements.
      std::vector<bool> fixed(n, false);
      solve_step(fixed, delta);
      bool accepted = line_search(delta);

      // If that fails, use an active set: points on the boundary of their
      // element that the step would move out of the element are held fixed,
      // and the step is recomputed, as long as enough parameters remain free
      // for exactness on S.
      int nfree = n;
      while (!accepted)
      {
         bool changed = false;
         for (int i = 0; i < n; ++i)
         {
            if (!is_point[i] || fixed[i]) { continue; }
            if (hard_S && nfree - 1 < mS) { break; }
            if ((theta(i) <= 0.0 && delta(i) < 0.0) ||
                (theta(i) >= 1.0 && delta(i) > 0.0))
            {
               fixed[i] = true;
               nfree--;
               changed = true;
            }
         }
         if (!changed) { break; }
         solve_step(fixed, delta);
         accepted = line_search(delta);
      }

      if (!accepted)
      {
         SetParameters(theta); // Restore the last accepted parameters.
         break;
      }

      GetParameters(theta_new); // Parameters after projection.
      Vector step(theta_new);
      step -= theta;
      theta = theta_new;
      Residual(space_S, rS, &JS);
      if (fit_T) { Residual(space_T, rT, &JT); }

      if (step.Normlinf() < tol) { iter++; break; }
   }
   return iter;
}

bool NURBSPatchRule1D::RestoreS(real_t s_tol, Vector &rS)
{
   const int n = GetNumParameters();
   const int mS = space_S.Dimension();
   DenseMatrix J, JJt(mS);
   Vector theta, y(mS), step(n);
   for (int k = 0; k < 10; ++k)
   {
      Residual(space_S, rS, &J);
      if (rS.Normlinf() < s_tol) { return true; }
      // Minimum-norm Newton correction: step = J^T (J J^T)^{-1} rS.
      MultABt(J, J, JJt);
      real_t scale = 0.0;
      for (int i = 0; i < mS; ++i) { scale = std::max(scale, JJt(i, i)); }
      for (int i = 0; i < mS; ++i) { JJt(i, i) += 1e-14 * scale; }
      DenseMatrixInverse inv(JJt);
      inv.Mult(rS, y);
      J.MultTranspose(y, step);
      GetParameters(theta);
      theta -= step;
      SetParameters(theta);
   }
   Residual(space_S, rS, nullptr);
   return rS.Normlinf() < s_tol;
}

real_t NURBSPatchRule1D::MaxError(const SplineSpace1D &X) const
{
   Vector r;
   Residual(X, r, nullptr);
   return r.Normlinf();
}

real_t NURBSPatchRule1D::ErrorS()
{
   Compute();
   return MaxError(space_S);
}

real_t NURBSPatchRule1D::ErrorT()
{
   Compute();
   return use_T ? MaxError(space_T) : 0.0;
}

real_t NURBSPatchRule1D::Error(const SplineSpace1D &X, bool rms)
{
   Compute();
   if (!rms) { return MaxError(X); }
   Vector r;
   Residual(X, r, nullptr);
   return std::sqrt((r * r) / r.Size());
}

real_t NURBSPatchRule1D::MinWeight()
{
   Compute();
   real_t m = w(0, 0);
   for (int e = 0; e < ne; ++e)
   {
      for (int q = 0; q < Q; ++q) { m = std::min(m, w(q, e)); }
   }
   return m;
}

IntegrationRule *NURBSPatchRule1D::NewPatchRule()
{
   Compute();
   // Points sorted by their knot coordinate. A point at the end of element e
   // is assigned to element e + 1 by NURBSMeshRules, so its weight, which is
   // relative to the element length, is rescaled accordingly.
   std::vector<std::pair<real_t, real_t>> pts;
   pts.reserve(ne * Q);
   for (int e = 0; e < ne; ++e)
   {
      for (int q = 0; q < Q; ++q)
      {
         real_t weight = w(q, e);
         if (xi(q, e) >= 1.0 && e + 1 < ne)
         {
            weight *= elem_h(e) / elem_h(e + 1);
         }
         pts.emplace_back(elem_a(e) + elem_h(e) * xi(q, e), weight);
      }
   }
   std::stable_sort(pts.begin(), pts.end(),
                    [](const std::pair<real_t, real_t> &p1,
                       const std::pair<real_t, real_t> &p2)
   { return p1.first < p2.first; });

   IntegrationRule *ir = new IntegrationRule(ne * Q);
   for (int i = 0; i < ne * Q; ++i)
   {
      (*ir)[i].Set1w(pts[i].first, pts[i].second);
   }
   return ir;
}

void NURBSPatchRule1D::GetElementRule(int e, IntegrationRule &ir)
{
   Compute();
   MFEM_VERIFY(0 <= e && e < ne, "Invalid element index");
   ir.SetSize(Q);
   for (int q = 0; q < Q; ++q) { ir[q].Set1w(xi(q, e), w(q, e)); }
}

} // namespace mfem
