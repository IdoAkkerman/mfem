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

#ifndef VAPOR_INTEGRATOR_HPP
#define VAPOR_INTEGRATOR_HPP

#include "mfem.hpp"
#include "qf_vapor.h"
#include <functional>
#include <vector>

namespace mfem
{
namespace vapor
{

/// Source callback: src[0..D+1] (mass, momentum, energy) at x and time t.
using SourceFunction = std::function<void(const Vector &x, real_t t,
                                          double *src)>;

/** @brief Integrator of the fully discrete scheme (152)-(155) of the vapor
    paper, for BlockTimeDepNonlinearForm with D+3 scalar blocks (rho, u/theta,
    -1/theta, V), all on the same space.

    Holds no physics: it maps the shape functions to physical values,
    gradients and the Laplacian, calls the pointwise functions of qf_vapor.h
    and tests with the shape functions. Valid only under the implicit
    midpoint rule (ODE type 32), which hands it y = Y_{n+1/2},
    k = (Y_{n+1} - Y_n)/Dt and dt = Dt/2 (PLAN.md 4b). The element Jacobian is
    with respect to the rate k. */
class VaporIntegrator : public BlockTimeDepNonlinearFormIntegrator
{
protected:
   VaporParams par;
   int nq;     ///< Gauss points per direction (0: order + 1)
   SourceFunction source;

   /** Shape data at the quadrature points of one element: per point the
       weight*detJ, the physical coordinates (dim), then shape (nd), physical
       gradients (nd x dim, column major) and Laplacians (nd). Cached per
       element (the mesh does not change). */
   bool use_cache = true;
   std::vector<std::vector<real_t>> cache;
   std::vector<real_t> work;
   int Stride(int nd) const { return 1 + par.dim + nd*(par.dim + 2); }
   /// libCEED context (VaporCeedContext), see GetCeedInfo().
   std::vector<char> ceed_ctx;

   /// Return the shape data of the element of @a Tr (cached or computed).
   const real_t *ShapeData(const FiniteElement &el, ElementTransformation &Tr,
                           const IntegrationRule &ir);
   /// Point inputs from shape data and the element vectors of the fields.
   void EvalPoint(int nd, const real_t *sd, const Array<const Vector *> &elfun,
                  const Array<const Vector *> &elrate, VaporPoint &p,
                  double *src) const;

public:
   VaporIntegrator(const VaporParams &prm, int nq_ = 0);

   const IntegrationRule &GetRule(const FiniteElement &el) const;
   const VaporParams &GetParams() const { return par; }
   VaporParams &Params() { return par; }
   void SetSource(SourceFunction f) { source = f; }
   bool HasSource() const { return (bool) source; }
   /// Cache the shape data per element (default: on). Results are identical.
   void SetCache(bool c) { use_cache = c; cache.clear(); }
   int GetNumQuadPoints1D() const { return nq; }

   /** libCEED path (BlockTimeDepNonlinearForm::UseCeed()): the residual and
       the Jacobian action through the QFunctions of qf_vapor_ceed.h, which
       call the same pointwise functions of qf_vapor.h. Same integration rule
       as the CPU path (GetRule()); the sources are evaluated on the host at
       the quadrature points (pointwise coefficients). */
   bool GetCeedInfo(const Array<FiniteElementSpace *> &fes,
                    ceed::TimeDepIntegratorInfo &info) override;

   void SetTime(const real_t &t_) override { par.t = t_; }

   void AssembleElementVector(const Array<const FiniteElement *> &el,
                              ElementTransformation &Tr,
                              const Array<const Vector *> &elfun,
                              const Array<const Vector *> &elrate,
                              const Array<Vector *> &elvec) override;

   void AssembleElementGrad(const Array<const FiniteElement*> &el,
                            ElementTransformation &Tr,
                            const Array<const Vector *> &elfun,
                            const Array<const Vector *> &elrate,
                            const Array2D<DenseMatrix *> &elmats) override;
};

/// Gauss rule with @a nq points per direction on @a geom.
const IntegrationRule &GaussRule(Geometry::Type geom, int nq);

} // namespace vapor
} // namespace mfem

#endif
