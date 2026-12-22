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

#ifndef MFEM_NURBS_QUADRATURE
#define MFEM_NURBS_QUADRATURE

#include "../config/config.hpp"
#include "../general/array.hpp"
#include "../linalg/vector.hpp"
#include "../linalg/densemat.hpp"
#include "intrules.hpp"

namespace mfem
{

class KnotVector;

/** @brief A univariate spline space, defined by a degree, breakpoints and the
    continuity at each breakpoint.

    @details The space consists of all piecewise polynomials of degree
    Degree() on the intervals between consecutive breakpoints, that are
    C^{r_j} at breakpoint j, where r_j = Continuity()[j]. The continuity at the
    two end points is -1. An interior continuity of at least the degree means
    that the breakpoint is not a break; such breakpoints are removed.

    The operations Product(), Union() and Derivative() describe the spaces that
    occur when integrating products of spline functions: for example, the mass
    matrix of a space V integrates functions in V.Product(V), and the stiffness
    matrix functions in V.Derivative().Product(V.Derivative()). With the zero
    space added, the spaces form a commutative semiring with Union() as
    addition and Product() as multiplication, ordered by inclusion
    (IsSubspaceOf()), and Derivative() satisfies the product rule.

    Unlike KnotVector, the degree is not limited, which is needed for target
    spaces of products of high-degree splines. */
class SplineSpace1D
{
public:
   SplineSpace1D() = default;

   /** @brief Construct from @a degree, the increasing @a breakpoints
       (including both end points) and the @a continuity at each of them. The
       values at the end points are ignored and set to -1. */
   SplineSpace1D(int degree, const Vector &breakpoints,
                 const Array<int> &continuity);

   /// Construct the spline space spanned by the B-splines of @a kv.
   explicit SplineSpace1D(const KnotVector &kv);

   /// Polynomials of degree @a degree on [@a a, @a b].
   static SplineSpace1D Polynomials(int degree, real_t a, real_t b);

   /** @brief Splines of degree @a degree with breakpoints @a breakpoints
       (including both end points) and the same continuity @a continuity at
       every interior breakpoint. */
   static SplineSpace1D FromBreakpoints(int degree, const Vector &breakpoints,
                                        int continuity);

   int Degree() const { return degree; }
   const Vector &Breakpoints() const { return breaks; }
   const Array<int> &Continuity() const { return cont; }

   /// Number of intervals between breakpoints.
   int GetNE() const { return breaks.Size() - 1; }

   /// Dimension of the space, which is the number of B-splines.
   int Dimension() const;

   /// The smallest spline space that contains all products f*g, with f in
   /// this space and g in @a other: degree p1+p2, continuity min(r1,r2).
   SplineSpace1D Product(const SplineSpace1D &other) const;

   /// The smallest spline space that contains both spaces: degree
   /// max(p1,p2), continuity min(r1,r2).
   SplineSpace1D Union(const SplineSpace1D &other) const;

   /// The space of derivatives: degree p-1, continuity r-1 (at least -1).
   SplineSpace1D Derivative() const;

   /** @brief The space with @a factor - 1 equally spaced breakpoints inserted
       in every interval, with continuity @a continuity, or Degree() - 1 if
       @a continuity is less than -1. */
   SplineSpace1D UniformRefinement(int factor, int continuity = -2) const;

   /// The space with the degree raised by @a t and the same continuity.
   SplineSpace1D DegreeElevate(int t) const;

   /// Return true if this space is contained in @a other.
   bool IsSubspaceOf(const SplineSpace1D &other) const;

   /// Return the open (clamped) knot vector of the B-spline basis.
   void GetKnots(Vector &knots) const;

   /** @brief Return a new KnotVector with the knots of this space. Requires
       Degree() to be at most the maximal KnotVector order. */
   KnotVector *NewKnotVector() const;

   /** @brief Evaluate the B-splines that are nonzero at @a x: on return,
       @a shape(k) is the value of B-spline @a first + k, for k = 0, ...,
       Degree(). If @a dshape is not null, it is set to the derivatives. */
   void CalcShape(real_t x, int &first, Vector &shape,
                  Vector *dshape = nullptr) const;

   /// Set @a integrals(i) to the integral of B-spline i over the domain.
   void GetBasisIntegrals(Vector &integrals) const;

private:
   int degree = 0;
   Vector breaks;
   Array<int> cont;
   Vector knots; // Open knot vector, set by Finalize().

   /// Remove breakpoints that are not breaks and set the knots.
   void Finalize();

   /// Index of the knot span [knots(s), knots(s+1)) that contains @a x.
   int FindSpan(real_t x) const;
};


/** @brief Construct 1D quadrature rules on a NURBS patch with a fixed number of
    points per element, for use with NURBSMeshRules.

    @details The rule is determined element by element by its points and
    weights in the reference coordinates [0,1] of each element. Four types are
    supported, each a restriction of the previous one:

    - GAUSS: the Gauss-Legendre rule with Q points on every element.
    - FREE: points and weights free on every element.
    - SHARED_POINTS: the same reference points on every element, with weights
      free on every element.
    - SHARED_POINTS_WEIGHTS: the same reference points and weights on every
      element.

    For the types other than GAUSS, the free parameters are computed by a
    Gauss-Newton method, starting from the Gauss-Legendre rule. The rule is
    required to integrate the B-splines of a target space S exactly, as a hard
    constraint when there are at least as many free parameters as conditions,
    and in the least-squares sense otherwise. Optionally, an extra space T
    takes up any remaining freedom: the errors on the B-splines of T are
    minimized in the least-squares sense, subject to exactness on S.

    The errors on the B-splines are measured as set by SetNorm(). Points are
    kept inside their elements; weights are not constrained to be positive,
    see MinWeight(). */
class NURBSPatchRule1D
{
public:
   enum class Type { GAUSS, FREE, SHARED_POINTS, SHARED_POINTS_WEIGHTS };

   /** @brief How the error of the rule on each B-spline of S or T is
       measured. */
   enum class Norm
   {
      ABSOLUTE, ///< The integration error of the B-spline.
      RELATIVE  ///< The error divided by the exact integral of the B-spline.
   };

   /** @brief Rules on the elements of @a kv, with @a Q points per element.
       The target space S is the product space of @a kv with itself, which
       contains the integrands of the mass matrix; see SetTargetSpace(). */
   NURBSPatchRule1D(const KnotVector &kv, Type type, int Q);

   /** @brief Rules on the intervals between the breakpoints of @a S, with @a Q
       points per element, exact on the target space @a S. */
   NURBSPatchRule1D(const SplineSpace1D &S, Type type, int Q);

   /// Set the space S on which the rule should be exact.
   void SetTargetSpace(const SplineSpace1D &S) { space_S = S; }

   /** @brief Set an extra space T to determine any remaining freedom. If
       there are at least as many unknowns as B-splines of T, and S is
       contained in T, the rule is first made exact on T; otherwise, or if
       that fails, the error on T is minimized subject to exactness on S. */
   void SetExtraSpace(const SplineSpace1D &T) { space_T = T; use_T = true; }

   void SetNorm(Norm n) { norm = n; }

   void SetMaxIter(int it) { max_iter = it; }
   void SetTolerance(real_t t) { tol = t; }

   /// Compute the rule. Called by the methods below if needed.
   void Compute();

   /** @brief Return a new 1D rule on the whole patch in the format of
       IntegrationRule::ApplyToKnotIntervals() and NURBSMeshRules: points in
       knot coordinates, weights relative to the element length. The caller
       owns the rule. */
   IntegrationRule *NewPatchRule();

   /// Return the rule of element @a e in reference coordinates [0,1].
   void GetElementRule(int e, IntegrationRule &ir);

   int GetNE() const { return ne; }
   int GetNPoints() const { return Q; }

   /// Number of free parameters of the rule.
   int GetNumParameters() const;

   /// Largest error over the B-splines of S, measured as set by SetNorm().
   real_t ErrorS();

   /// Largest error over the B-splines of T, or 0 if T is not set.
   real_t ErrorT();

   /** @brief Error over the B-splines of any spline space @a X on the patch,
       measured as set by SetNorm(): the largest error, or the root mean
       square of the errors if @a rms is true. */
   real_t Error(const SplineSpace1D &X, bool rms = false);

   /// Smallest weight of the rule.
   real_t MinWeight();

   /// Number of Gauss-Newton iterations of the last Compute(), in total.
   int GetIterations() const { return iterations; }

   /// Whether exactness on S was imposed as a hard constraint.
   bool ExactOnS() const { return hard_S; }

private:
   Type type;
   int Q, ne;
   Vector elem_a, elem_h; // Start and length of each element
   SplineSpace1D space_S, space_T;
   bool use_T = false;
   Norm norm = Norm::RELATIVE;
   int max_iter = 200;
   real_t tol = 1e-13;

   /** @brief Gauss-Newton iterations from the current rule, with T fitted
       if @a fit_T is true. Returns the number of iterations. */
   int Iterate(bool fit_T);

   /// Set the rule to Gauss-Legendre with Q points on every element.
   void SetGauss();

   /** @brief Newton corrections of the current rule until its residual on S,
       returned in @a rS, is below @a s_tol. Returns true on success. */
   bool RestoreS(real_t s_tol, Vector &rS);

   bool computed = false;
   bool hard_S = false;
   int iterations = 0;
   DenseMatrix xi, w; // Reference points and weights, Q x ne

   // Map between the free parameters and (xi, w), and the Jacobian columns.
   void GetParameters(Vector &theta) const;
   void SetParameters(const Vector &theta);
   int PointColumn(int e, int q) const;
   int WeightColumn(int e, int q) const;

   /** Scaled integration errors of the B-splines of @a X, and their
       derivatives with respect to the free parameters if @a J is not null. */
   void Residual(const SplineSpace1D &X, Vector &r, DenseMatrix *J) const;

   real_t MaxError(const SplineSpace1D &X) const;
};

} // namespace mfem

#endif
