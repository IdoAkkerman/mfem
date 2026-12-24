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

#ifndef KDVNS_INTEGRATOR_HPP
#define KDVNS_INTEGRATOR_HPP

#include "mfem.hpp"
#include "qf_kdvns.h"
#include <vector>

namespace mfem
{
namespace kdvns
{

/** @brief Integrator of the weak form (19) of the isothermal NSK paper.

    The unknowns {rho, u} live in one space with vdim = dim + 1, ordered
    by nodes: the element vector is [rho (nd), u_1 (nd), ..., u_dim (nd)].

    Holds no physics: it maps the shape functions to physical values,
    gradients and Hessians, calls the pointwise functions of qf_kdvns.h and
    tests with the shape functions. The element Jacobian is with respect to
    the rate (state = state0 + dt*rate), as required by TimeDepNonlinearForm. */
class KdvnsIntegrator : public TimeDepNonlinearFormIntegrator
{
protected:
   KDParams par;
   int nq;     ///< Gauss points per direction (0: order + 1)
   int nh;     ///< number of Hessian entries, dim (dim + 1)/2

   /// Slots used in this dimension, and their meaning (see SetupSlots()).
   std::vector<int> in_act, out_act;
   std::vector<int> in_field, in_kind, in_comp, out_field, out_kind, out_comp;
   std::vector<bool> in_rate;

   double in[KD_NIN], out[KD_NOUT], T[KD_NOUT*KD_NIN];

   /** Shape data at the quadrature points of one element: per point the
       weight*detJ, then shape (nd), physical gradients (nd x dim, column
       major) and physical Hessians (nd x nh, column major). The mesh and the
       space never change, so the data of each element can be cached. */
   bool use_cache = true;
   std::vector<std::vector<real_t>> cache;
   std::vector<real_t> work;
   /// QFunction context of the libCEED path (KDCeedContext)
   std::vector<char> ceed_ctx;

   void SetupSlots();
   const IntegrationRule &GetRule(const FiniteElement &el) const;
   int Stride(int nd) const { return 1 + nd*(1 + par.dim + nh); }
   /// Return the shape data of the element of @a Tr (cached or computed).
   const real_t *ShapeData(const FiniteElement &el, ElementTransformation &Tr,
                           const IntegrationRule &ir);
   /// Point inputs from the shape data of one point.
   void EvalPoint(int nd, const real_t *sd, const Vector &elfun,
                  const Vector &elrate);
   /// Value of the derivative of input slot @a s w.r.t. the rate of dof
   /// (field f, local dof a), from shape data @a sd of one point.
   real_t InCoef(int s, int f, int a, int nd, const real_t *sd) const;
   /// Test-function factor of output slot @a o for dof (field f, dof a).
   real_t OutCoef(int o, int f, int a, int nd, const real_t *sd) const;

public:
   /// @a Ca, @a Re, @a theta: parameters of (34); @a nq_: Gauss points per
   /// direction (0: order + 1).
   KdvnsIntegrator(real_t Ca, real_t Re, real_t theta, int dim, int nq_ = 0);

   const KDParams &GetParams() const { return par; }
   /// Cache the shape data per element (default: on). Results are identical.
   void SetCache(bool c) { use_cache = c; cache.clear(); }
   int GetNumQuadPoints1D() const { return nq; }

   void SetTime(const real_t &t_) override { par.t = t_; }

   void AssembleElementVector(const FiniteElement &el,
                              ElementTransformation &Tr,
                              const Vector &elfun,
                              const Vector &elrate,
                              Vector &elvect) override;

   void AssembleElementGrad(const FiniteElement &el,
                            ElementTransformation &Tr,
                            const Vector &elfun,
                            const Vector &elrate,
                            DenseMatrix &elmat) override;

   /** libCEED path (TimeDepNonlinearForm::UseCeed()): QFunctions of
       qf_kdvns_ceed.h (the same pointwise functions), value, gradient and
       Hessian of the state and the direction, the rate value, test with the
       value, gradient and Hessian (grad(div w)), and the integration rule of
       GetRule(). */
   bool GetCeedInfo(const FiniteElementSpace &fes,
                    ceed::TimeDepIntegratorInfo &info) override;
};

/// Gauss rule with @a nq points per direction on @a geom.
const IntegrationRule &GaussRule(Geometry::Type geom, int nq);

} // namespace kdvns
} // namespace mfem

#endif
