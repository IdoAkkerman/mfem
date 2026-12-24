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

#ifndef MFEM_LIBCEED_TIMEDEP
#define MFEM_LIBCEED_TIMEDEP

#include "../../../config/config.hpp"
#include "../../../general/array.hpp"
#include "../../../linalg/vector.hpp"
#include "../../../linalg/operator.hpp"
#include "ceed.hpp"
#include <functional>
#include <string>
#include <vector>

namespace mfem
{

class FiniteElement;
class FiniteElementSpace;
class ElementTransformation;
class IntegrationPoint;
class IntegrationRule;

namespace ceed
{

/// Quantities of one field that a time-dependent QFunction reads.
struct TimeDepFieldUse
{
   bool value = false; ///< interpolated value
   bool grad = false;  ///< gradient
   bool hess = false;  ///< Hessian
   bool Any() const { return value || grad || hess; }
};

/** @brief Description of the libCEED path of a time-dependent domain
    integrator.

    Filled by BlockTimeDepNonlinearFormIntegrator::GetCeedInfo() (or the
    single-field TimeDepNonlinearFormIntegrator::GetCeedInfo()). The QFunction
    input and output layout follows from these flags, see
    fem/ceed/interface/timedep_qf.h. The integrator keeps ownership of the
    context data, which is read at each operator application. */
struct TimeDepIntegratorInfo
{
   /// Source locations "file:function" of the QFunctions (JIT backends).
   std::string residual_loc, jacobian_loc;
#ifdef MFEM_USE_CEED
   /// QFunctions for the CPU backends.
   CeedQFunctionUser residual_qf = nullptr, jacobian_qf = nullptr;
   /// Linearization QFunction (CPU backends), see n_qdata.
   CeedQFunctionUser linearize_qf = nullptr;
#endif

   /** @name Optional stored linearization (quadrature-point data)
       If @a n_qdata > 0, SetLinearizationPoint() applies the linearization
       QFunction once: it has the inputs of the Jacobian QFunction (the
       direction components of the stacked fields are not valid yet) and one
       output "qd" with @a n_qdata values per point (CEED_EVAL_NONE, layout
       [value][point]). The Jacobian QFunction then has "qd" as an additional
       input after the stacked fields. For pointwise tangents that are too
       expensive to recompute in every Jacobian action. */
   ///@{
   int n_qdata = 0;
   std::string linearize_loc;  ///< "file:function" (JIT backends)
   ///@}

   /// Per field: quantities of the state x = x0 + dt*k.
   std::vector<TimeDepFieldUse> state;
   /// Per field: quantities of the rate k.
   std::vector<TimeDepFieldUse> rate;
   /// Per field: quantities of the direction (a rate) of the Jacobian action.
   std::vector<TimeDepFieldUse> dir;
   /// Per field: test with the value and/or the gradient of the test functions.
   std::vector<bool> test_value, test_grad;

   /** Context data, a plain struct that starts with a CeedTDHeader (see
       timedep_qf.h), whose members are set by the library. */
   const void *ctx = nullptr;
   size_t ctx_size = 0;

   /** Number of pointwise coefficients, evaluated on the host at every
       quadrature point (QFunction input "qc"), e.g. density or force. */
   int n_qcoeff = 0;
   /// Evaluate the pointwise coefficients at the integration point of @a T.
   std::function<void(ElementTransformation &T, const IntegrationPoint &ip,
                      real_t *out)> qcoeff;
   /// If true, the coefficients are evaluated again when the time changes.
   bool qcoeff_time_dependent = true;
   /** Set the time of the coefficients before they are evaluated (e.g.
       Coefficient::SetTime). */
   std::function<void(real_t t)> qcoeff_set_time;

   /// Integration rule for an element; must be the rule of the CPU integrator.
   std::function<const IntegrationRule &(const Array<const FiniteElement*> &fe,
                                         ElementTransformation &T)> rule;

   /** @name Optional maps of the block L-vectors around the QFunctions
       For integrators that transform their element data at the dofs, before
       the quadrature-point evaluation (e.g. nodal constraints whose dependent
       values are nonlinear functions of the free ones). Unset maps are the
       identity. The maps are called with block L-vectors; they may read and
       write them on the host (HostRead()/HostWrite()) or on the device. */
   ///@{
   /** (x, k) -> (xm, km): replaces the state and the rate of AddMult()
       (@a jac = false) and of SetLinearizationPoint() (@a jac = true). The
       QFunctions see xm and km in place of the state and the rate. */
   std::function<void(bool jac, real_t t, real_t dt, const Vector &x,
                      const Vector &k, Vector &xm, Vector &km)> map_state;
   /** d -> dm: replaces the direction of AddMultJacobian() (called after the
       map_state() of the linearization point). */
   std::function<void(const Vector &d, Vector &dm)> map_dir;
   /** In-place map of the operator's own contribution @a r (residual: @a jac
       = false, Jacobian action: @a jac = true) before it is added to y. */
   std::function<void(bool jac, Vector &r)> map_out;
   ///@}
};

/** @brief libCEED evaluation of a time-dependent domain integrator on a set
    of fields (blocks): the residual and the action of its Jacobian.

    All vectors are block L-vectors (the local vectors of the fields,
    concatenated in field order). The elements are grouped by their reference
    basis: one group for standard H1 meshes, one group per knot-span pattern
    for NURBS meshes. Each group is a CeedOperator (applied one after the
    other; no composite operator, whose number of sub-operators is limited)
    with non-tensor bases that are tabulated from the finite elements at the
    quadrature points. Second derivatives come from two extra "Hessian bases"
    per field. Rational (NURBS) fields use the polynomial basis on weighted
    dofs and the quotient rule in the QFunction.

    The geometry (w det J, J^{-1}, and the data of the second-derivative map)
    is computed once, on the host, with the element transformations, and kept
    as quadrature data. The Jacobian is applied matrix-free: the tangent is
    recomputed in the QFunction from the linearization state. */
class TimeDepOperator
{
#ifdef MFEM_USE_CEED
   struct Group;
   std::vector<Group*> groups;
   CeedQFunction res_qf = nullptr, jac_qf = nullptr, lin_qf = nullptr;
   CeedQFunctionContext ctx = nullptr;
   CeedVector zr_ceed = nullptr, zj_ceed = nullptr, y_ceed = nullptr;
#endif
   TimeDepIntegratorInfo info;
   Array<FiniteElementSpace*> fes;
   Array<int> offsets;
   int dim = 0, nh = 0;
   bool rational = false, hess_geo = false;
   int rational_mask = 0;
   std::vector<char> ctx_data;
   real_t qc_time = -1e300;
   bool qc_valid = false;

   /// Weights of the dofs of the rational fields (block L-vector, 1 elsewhere).
   Vector wts;
   /** Stacked work vectors of the residual (state, rate) and the Jacobian
       (state, rate, direction), see timedep_qf.h, and the positions of the
       block L-vector entries in them. */
   Vector zr, zj;
   Array<int> zr_x, zr_k, zj_x, zj_k, zj_d;
   /// Work vector for the output of rational fields.
   Vector yw;
   /// Work vectors of the optional maps (TimeDepIntegratorInfo::map_state etc.)
   Vector mx, mk, md, mo;
   bool lin_set = false;
   real_t lin_t = 0.0, lin_dt = 0.0;

   void Setup(const Array<int> *elem_marker);
   void UpdateContext(real_t t, real_t dt) const;
   void UpdateQCoeff(real_t t);
   void Apply(bool jacobian, Vector &y);
   /// Apply the linearization QFunction (n_qdata > 0) at the packed zj.
   void Linearize();
   /// Apply() followed by the optional output map; adds to @a y.
   void ApplyMapped(bool jacobian, Vector &y);

public:
   /** Build the operators for the fields @a fes (block L-vector offsets
       @a offsets) and the integrator description @a info, on the elements
       whose attribute is marked in @a elem_marker (all if null). */
   TimeDepOperator(const Array<FiniteElementSpace*> &fes,
                   const Array<int> &offsets,
                   const TimeDepIntegratorInfo &info,
                   const Array<int> *elem_marker = nullptr);

   ~TimeDepOperator();

   /// y += R(x, k) at time @a t with time step @a dt (block L-vectors).
   void AddMult(real_t t, real_t dt, const Vector &x, const Vector &k,
                Vector &y);

   /// Store the linearization point (state @a x and rate @a k).
   void SetLinearizationPoint(real_t t, real_t dt, const Vector &x,
                              const Vector &k);

   /// y += J d, the Jacobian at the linearization point applied to @a d.
   void AddMultJacobian(const Vector &d, Vector &y);

   /// Number of element groups (sub-operators).
   int GetNumGroups() const;

   /// Total size of the block L-vectors.
   int Size() const { return offsets.Last(); }
};

/// The Jacobian of a TimeDepOperator as an mfem::Operator on L-vectors.
class TimeDepJacobian : public mfem::Operator
{
   TimeDepOperator &op;
public:
   TimeDepJacobian(TimeDepOperator &op_)
      : mfem::Operator(op_.Size()), op(op_) { }
   void Mult(const Vector &x, Vector &y) const override
   { y = 0.0; op.AddMultJacobian(x, y); }
   void AddMult(const Vector &x, Vector &y, const real_t a = 1.0) const override;
};

} // namespace ceed

} // namespace mfem

#endif // MFEM_LIBCEED_TIMEDEP
