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
   Vector scale;  // empty, or p + 1 factors of the derivative scaled basis

public:
   /// Largest degree supported by the allocation-free evaluation.
   static constexpr int max_degree = 24;

   /** @brief The group of degree @a degree with the normalized window
       @a normalized_window. With a non-empty @a scale (p + 1 factors) the
       group evaluates the derivative scaled B-splines scale_j N_j (see
       SpanScale()). */
   Group1D(int degree, const Vector &normalized_window,
           const Vector &scale = Vector());

   int Degree() const { return p; }
   const Vector &Window() const { return window; }
   bool IsScaled() const { return scale.Size() > 0; }

   /// True if this group has degree @a degree, the window @a w and the
   /// scale @a sc (empty: not scaled).
   bool Matches(int degree, const Vector &w, const Vector &sc) const;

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

   /** @brief The factors of the derivative scaled B-splines (Curry-Schoenberg
       normalization) of span @a s of @a k, in the span's reference
       coordinate: D_i = (p + 1)/(t_{i+p+1} - t_i) N_i in the parameter of
       @a k becomes scale_j N_j with scale_j = (p + 1) h/(t_{i+p+1} - t_i),
       h the span length and i = s - p + j. The factors depend only on the
       normalized knots t_{s-p} .. t_{s+p+1}, so elements stay shared between
       spans with the same relative knot pattern.

       The de Rham spaces use this basis in their reduced directions (H(div):
       the directions other than the component, H(curl): the component's
       direction, L2 with map INTEGRAL: all): then the reference shapes on a
       span are exactly the Piola transforms of the patch parameter basis,
       whatever the span size, and the discrete derivatives are incidence
       matrices (d/du sum c_i N_i^{p+1} = sum (c_i - c_{i-1}) D_i^p). */
   static void SpanScale(const Knots &k, int s, Vector &scale);
};

/// The groups of a space: a list of unique Group1D objects.
class GroupTable
{
   std::vector<std::unique_ptr<Group1D>> groups;

public:
   /** @brief Index of the group of span @a s of @a k, created if new. With
       @a scaled the derivative scaled basis (Group1D::SpanScale()). */
   int FindOrAdd(const Knots &k, int s, bool scaled = false);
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

/** @brief Thin, immutable H(div) or H(curl) tensor element of the new NURBS
    core (DESIGN.md, "Four spaces, one mechanism").

    Component c is the vector e_c times a tensor product of B-splines with
    the groups g[c][0..dim-1]; for H(div) the degree is one higher in
    direction c, for H(curl) one higher in the other directions (the space
    decides; the element only holds the groups). The DOFs are ordered by
    component, each a tensor grid with the first direction fastest. The
    reference functions are B-splines (no weights): the Piola maps H_DIV and
    H_CURL bring in the rational geometry through J (DESIGN.md, "Map
    types"). */
class VectorTensorElement : public VectorFiniteElement
{
   const Group1D *g[3][3];
   int n[3][3];     // number of 1D functions per component and direction
   int offset[4];   // first DOF of each component

   static constexpr int max_n = Group1D::max_degree + 1;
   static int VectorDofs(int dim, const Group1D *const groups[3][3]);
   static int VectorMaxDegree(int dim, const Group1D *const groups[3][3]);
   /// 1D values and first derivatives of component @a c: B[d][k*n + i].
   void Eval1D(const IntegrationPoint &ip, int c, real_t B[3][2*max_n]) const;

public:
   /** @brief An element of dimension @a dim (2 or 3), map type H_DIV or
       H_CURL, with the groups @a groups[c][d] of component c, direction d. */
   VectorTensorElement(int dim, int map_type,
                       const Group1D *const groups[3][3]);

   const Group1D &GetGroup(int c, int d) const { return *g[c][d]; }

   using FiniteElement::CalcVShape;
   void CalcVShape(const IntegrationPoint &ip,
                   DenseMatrix &shape) const override;
   void CalcVShape(ElementTransformation &Trans,
                   DenseMatrix &shape) const override;
   void CalcDivShape(const IntegrationPoint &ip,
                     Vector &divshape) const override;
   void CalcCurlShape(const IntegrationPoint &ip,
                      DenseMatrix &curl_shape) const override;
};

} // namespace nurbs

} // namespace mfem

#endif
