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

#ifndef MFEM_NURBS_NEW_ELEMENTS
#define MFEM_NURBS_NEW_ELEMENTS

#include "../../config/config.hpp"
#include "../fe/fe_base.hpp"
#include "../../mesh/nurbs/knots.hpp"

#include <memory>
#include <vector>

namespace mfem
{

namespace nurbs
{

/** @brief The 1D basis of one knot span, shared by every span with the same
    relative knot pattern (decision 3 of the user).

    The key is the degree p and the 2p knots t_{s-p+1}, ..., t_{s+p} around
    span s = [t_s, t_{s+1}], normalized by the span: (t_j - t_s)/(t_{s+1} -
    t_s). These are exactly the knots the p + 1 basis functions on the span
    depend on. The object is immutable. Derivatives are with respect to the
    span's reference coordinate xi in [0, 1]. */
class Group1D
{
   int p;
   Vector window; // 2p normalized knots
   Knots local;   // the window padded to a knot vector with one span

public:
   /// Largest degree supported by the allocation-free evaluation.
   static constexpr int max_degree = 24;

   Group1D(int degree, const Vector &normalized_window);

   int Degree() const { return p; }
   const Vector &Window() const { return window; }

   /// True if this group has degree @a degree and the window @a w.
   bool Matches(int degree, const Vector &w) const;

   /** @brief Values (row 0) and derivatives up to order @a nd (rows 1..nd)
       of the p + 1 basis functions at @a xi. */
   void Eval(real_t xi, int nd, DenseMatrix &ders) const;

   /** @brief Like Eval() without allocation: @a ders is row-major,
       (nd + 1) x (p + 1); rows above the degree are zero. */
   void Eval(real_t xi, int nd, real_t *ders) const;

   /** @brief Greville abscissa of local function @a j (0 <= j <= p) in the
       span's reference coordinate; it may lie outside [0, 1]. */
   real_t Greville(int j) const;

   /** @brief The normalized window of span @a s of the knot vector @a k
       (the key of its group). */
   static void SpanWindow(const Knots &k, int s, Vector &w);
};

/// The groups of a space: a list of unique Group1D objects.
class GroupTable
{
   std::vector<std::unique_ptr<Group1D>> groups;

public:
   /// Index of the group of span @a s of @a k, created if new.
   int FindOrAdd(const Knots &k, int s);
   const Group1D &Get(int g) const { return *groups[g]; }
   int Size() const { return static_cast<int>(groups.size()); }
};

/** @brief Thin, immutable H1 (B-spline) tensor element of the new NURBS core:
    it holds only pointers to its 1D groups (decision 3). It has no Nodes
    rule and no per-element data, and GetFE() loads nothing.

    The element evaluates B-splines only. With the map type RATIONAL_VALUE
    the physical function is u = u_hat / W, with W and grad W from the
    transformation; with VALUE it is a plain B-spline. */
class H1TensorElement : public ScalarFiniteElement
{
   const Group1D *g[3];

   static constexpr int max_n = Group1D::max_degree + 1;
   /// 1D values and derivatives up to order @a nd: B[d][k*(p_d+1) + i].
   void Eval1D(const IntegrationPoint &ip, int nd,
               real_t B[3][3*max_n]) const;

public:
   /** @brief An element of dimension @a dim (1, 2, 3) with the groups
       @a groups (one per direction) and map type VALUE or RATIONAL_VALUE. */
   H1TensorElement(int dim, const Group1D *const *groups, int map_type);

   const Group1D &GetGroup(int d) const { return *g[d]; }

   void CalcShape(const IntegrationPoint &ip, Vector &shape) const override;
   void CalcDShape(const IntegrationPoint &ip,
                   DenseMatrix &dshape) const override;
   void CalcHessian(const IntegrationPoint &ip,
                    DenseMatrix &hessian) const override;
   /// One pass over the 1D bases for the values and the gradients.
   void CalcMappedRefDShape(ElementTransformation &Trans,
                            DenseMatrix &dshape) const override;

   using FiniteElement::Project;
   /** @brief Quasi-interpolation at the Greville points: the DOF of each
       basis function whose Greville point lies in this element is set to
       u(x_g) W(x_g) (homogeneous DOFs) or u(x_g); the others are left
       unchanged. Every DOF is set by the element(s) containing its point. */
   void Project(Coefficient &coeff, ElementTransformation &Trans,
                Vector &dofs) const override;
   void Project(VectorCoefficient &vc, ElementTransformation &Trans,
                Vector &dofs) const override;
};

} // namespace nurbs

} // namespace mfem

#endif
