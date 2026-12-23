// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

#ifndef RBVMS_HDIV_INTEGRATOR_HPP
#define RBVMS_HDIV_INTEGRATOR_HPP

#include "mfem.hpp"
#include "qf_rbvms_hdiv.h"
#include <vector>

/** Integrators and solvers of rbvms-hdiv: single-phase RBVMS with the
    velocity in NURBS H(div) and the compatible pressure space (single patch),
    so that div(V_h) = Q_h and the discrete velocity is exactly divergence
    free. The physics is in qf_rbvms_hdiv.h; the integrators only evaluate the
    Piola-mapped shape functions, call the pointwise functions and test. */
namespace rbvms_hdiv
{

using namespace mfem;

/** Integration rule of the interior and boundary integrators for the
    velocity element order @a p (that of NURBS_HDivFECollection, i.e. the
    pressure order): order 2p+2, as in rbvms-ls-hdiv. */
const IntegrationRule &GetRule(Geometry::Type geom, int p);

/** Residual-based variational multiscale integrator for incompressible flow
    with an H(div) velocity.

    Blocks: 0 = velocity (H(div)), 1 = pressure. The unknowns are the rates of
    the fields (see BlockTimeDepNonlinearForm). The Jacobian is the exact
    pointwise tangent of hdiv_jvp(). */
class RBVMSIntegrator : public BlockTimeDepNonlinearFormIntegrator
{
protected:
   /// Body force per unit volume
   VectorCoefficient &c_force;

   /// Parameters (dt is set at each call)
   HdivParams prm;

   /// Dimension
   int dim;

   /// Maximum CFL number since the last SetTime()
   real_t cfl = 0.0;

   /// Work data
   DenseMatrix Gij, shu, shg_p, tangent;
   DenseTensor dshu, hshu;
   Vector sh_p, f, col;

   /// QFunction context of the libCEED path
   std::vector<char> ceed_ctx;
   Vector ceed_f;

   /// Size the shape function data for the element
   void InitElement(const Array<const FiniteElement *> &el,
                    const ElementTransformation &Tr);

   /** Evaluate the shape functions and the state at the integration point of
       @a Tr, and the metric and force there. */
   void EvalPoint(const Array<const FiniteElement *> &el,
                  ElementTransformation &Tr,
                  const Array<const Vector *> &elsol,
                  const Array<const Vector *> &elrate,
                  HdivPoint &s, double G[HDIV_MAX_DIM][HDIV_MAX_DIM],
                  double fq[HDIV_MAX_DIM]);

public:
   /** Constructor: @a prm_ holds rho, mu, Cd, Ct, hess and form (see
       HdivParams); dim and dt are set by the integrator. */
   RBVMSIntegrator(VectorCoefficient &force_, const HdivParams &prm_);

   /// Parameters
   const HdivParams &GetParams() const { return prm; }

   /// Maximum CFL number seen since the last SetTime()
   real_t GetCFL() const { return cfl; }

   /// Set the time
   void SetTime(const real_t &t) override { c_force.SetTime(t); cfl = 0.0; }

   /// Assemble the element interior residual vectors
   void AssembleElementVector(const Array<const FiniteElement *> &el,
                              ElementTransformation &Tr,
                              const Array<const Vector *> &elsol,
                              const Array<const Vector *> &elrate,
                              const Array<Vector *> &elvec) override;

   /// Assemble the element interior gradient matrices
   void AssembleElementGrad(const Array<const FiniteElement*> &el,
                            ElementTransformation &Tr,
                            const Array<const Vector *> &elsol,
                            const Array<const Vector *> &elrate,
                            const Array2D<DenseMatrix *> &elmats) override;

   /** libCEED path (BlockTimeDepNonlinearForm::UseCeed()): QFunctions of
       qf_rbvms_hdiv_ceed.h, the force as a pointwise coefficient, same
       integration rule. */
   bool GetCeedInfo(const Array<FiniteElementSpace *> &fes,
                    ceed::TimeDepIntegratorInfo &info) override;
};

/** Weak (Nitsche) imposition of the tangential velocity on boundary faces,
    see hdiv_weakbc_residual_t(). The normal velocity is imposed strongly
    (H(div) essential dofs) on every boundary. The boundary data g is used in
    full, so g.n must equal the strongly imposed normal velocity. */
class WeakBCIntegrator : public BlockTimeDepNonlinearFormIntegrator
{
protected:
   /// Prescribed velocity
   VectorCoefficient &c_sol_u;

   /// Parameters (rho, mu, Cb)
   HdivParams prm;

   /// Dimension
   int dim;

   /// Work data
   DenseMatrix shu;
   DenseTensor dshu;
   Vector nor, hn, ug;

   /** Evaluate the shape functions, the velocity and the normal data at the
       face point of @a Tr. */
   void EvalPoint(const Array<const FiniteElement *> &el,
                  FaceElementTransformations &Tr,
                  const Vector &elsol_u,
                  double u[HDIV_MAX_DIM],
                  double gu[HDIV_MAX_DIM][HDIV_MAX_DIM],
                  double ugq[HDIV_MAX_DIM], double nq[HDIV_MAX_DIM],
                  double &hn_norm);

public:
   /// Constructor
   WeakBCIntegrator(VectorCoefficient &sol_u, const HdivParams &prm_);

   /// Set the time
   void SetTime(const real_t &t) override { c_sol_u.SetTime(t); }

   /// Assemble the boundary residual vectors
   void AssembleFaceVector(const Array<const FiniteElement *> &el1,
                           const Array<const FiniteElement *> &el2,
                           FaceElementTransformations &Tr,
                           const Array<const Vector *> &elsol,
                           const Array<const Vector *> &elrate,
                           const Array<Vector *> &elvec) override;

   /// Assemble the boundary gradient matrices
   void AssembleFaceGrad(const Array<const FiniteElement *>&el1,
                         const Array<const FiniteElement *>&el2,
                         FaceElementTransformations &Tr,
                         const Array<const Vector *> &elsol,
                         const Array<const Vector *> &elrate,
                         const Array2D<DenseMatrix *> &elmats) override;
};

/** Scaling c of the pressure mass matrix M_p(c) that approximates the Schur
    complement of the Jacobian, as in rbvms-ls-hdiv:
    - STOKES:  c = dt/mu;
    - INERTIA: c = dt/(mu + rho h^2/dt). */
class SchurScaleCoefficient : public Coefficient
{
public:
   /// Available scalings
   enum class Type { STOKES, INERTIA };

private:
   const real_t rho, mu;
   const BlockTimeDepNonlinearFormIntegrator &integ;
   const Type type;
   DenseMatrix Gij;

public:
   /// Constructor: @a integ_ provides the time step of the current solve.
   SchurScaleCoefficient(real_t rho_, real_t mu_,
                         const BlockTimeDepNonlinearFormIntegrator &integ_,
                         Type type_)
      : rho(rho_), mu(mu_), integ(integ_), type(type_) { }

   /// Evaluate the scaling
   real_t Eval(ElementTransformation &T, const IntegrationPoint &ip) override;
};

/** Block LU preconditioner of the Jacobian
    A = [ K   G ]
        [ D   0 ]
    of rbvms-ls-hdiv (from miniapps/nurbs/nurbs_stokes.cpp), with the
    momentum preconditioner @a mom_pc for K and a scaled pressure mass matrix
    (CG with a Jacobi smoother) for the Schur complement. */
class JacobianPreconditioner : public Solver
{
private:
   Array<int> offsets;
   std::unique_ptr<Solver> mom_pc;
   ParBilinearForm schur_form;
   std::unique_ptr<HypreParMatrix> schur_mat;
   HypreSmoother schur_smoother;
   CGSolver schur_solver;
   const Operator *G = nullptr, *D = nullptr;
   mutable Vector tmp0, tmp1, tmp2;

public:
   /// Constructor; takes ownership of @a mom_pc_.
   JacobianPreconditioner(const Array<int> &offsets_, Solver *mom_pc_,
                          ParFiniteElementSpace &p_space,
                          Coefficient &schur_scale);

   /// Set the tolerance and the maximum iterations of the Schur solver
   void SetSchurTolerance(real_t rtol, int max_iter)
   {
      schur_solver.SetRelTol(rtol);
      schur_solver.SetMaxIter(max_iter);
   }

   /// Set the Jacobian, a BlockOperator of HypreParMatrix blocks
   void SetOperator(const Operator &op) override;

   /// Apply the preconditioner
   void Mult(const Vector &x, Vector &y) const override;
};

} // namespace rbvms_hdiv

#endif
