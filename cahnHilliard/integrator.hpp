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

#ifndef CAHN_HILLIARD_INTEGRATOR_HPP
#define CAHN_HILLIARD_INTEGRATOR_HPP

#include "mfem.hpp"
#include "qf_cahn_hilliard.h"

namespace mfem
{
namespace cahnhilliard
{

/** @brief Integrator of the primal weak form (14) of the Cahn-Hilliard paper.

    Holds no physics: it maps the shape functions to physical values,
    gradients and Laplacians, calls the pointwise functions of
    qf_cahn_hilliard.h and tests with the shape functions. The element
    Jacobian is with respect to the rate (state = state0 + dt*rate), as
    required by TimeDepNonlinearForm. */
class CahnHilliardIntegrator : public TimeDepNonlinearFormIntegrator
{
protected:
   CHParams par;
   int nq;     ///< Gauss points per direction (0: order + 1)

   Vector shape, lap, in, out;
   DenseMatrix dshape, B, TB, T;

   /** Shape data at the quadrature points of one element: per point the
       weight*detJ, then shape (nd), physical gradients (nd x dim, column
       major) and Laplacians (nd). The mesh and the space never change, so
       the data of each element can be cached (SetCache()). */
   bool use_cache = true;
   std::vector<std::vector<real_t>> cache;
   std::vector<real_t> work;
   /// QFunction context of the libCEED path (CHCeedContext)
   std::vector<char> ceed_ctx;

   const IntegrationRule &GetRule(const FiniteElement &el,
                                  ElementTransformation &Tr) const;
   /// Return the shape data of the element of @a Tr (cached or computed).
   const real_t *ShapeData(const FiniteElement &el, ElementTransformation &Tr,
                           const IntegrationRule &ir);
   /// Point inputs and the input matrix B (CH_NIN x ndof) from shape data.
   void EvalPoint(int nd, const real_t *sd, const Vector &elfun,
                  const Vector &elrate);

public:
   CahnHilliardIntegrator(real_t alpha, real_t theta, int dim, int nq_ = 0);

   const CHParams &GetParams() const { return par; }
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
       qf_cahn_hilliard_ceed.h (the same pointwise functions), value,
       gradient and Hessian of the state and the direction, the rate value,
       test with the value, gradient and Laplacian (Hessian test), and the
       integration rule of GetRule(). */
   bool GetCeedInfo(const FiniteElementSpace &fes,
                    ceed::TimeDepIntegratorInfo &info) override;
};

/// Gauss rule with @a nq points per direction on @a geom.
const IntegrationRule &GaussRule(Geometry::Type geom, int nq);

} // namespace cahnhilliard
} // namespace mfem

#endif
