// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

#ifndef RBVMS_LS_HDIV_HPP
#define RBVMS_LS_HDIV_HPP

#include "mfem.hpp"

using namespace mfem;

/** Integrators and solvers for the level set RBVMS formulation with an H(div)
    velocity and a compatible pressure space (NURBS, single patch).

    The velocity space satisfies div(V_h) = Q_h, so the Galerkin continuity
    equation makes the discrete velocity exactly divergence free. For this
    reason the formulation has no PSPG terms, and the pressure-pressure block
    of the Jacobian is zero.

    The velocity gradients come from FiniteElement::CalcPhysDVShape, which is
    exact for affinely mapped elements only. */
namespace RBVMS_HDiv
{

/** Density and viscosity of the two fluids. The level set is positive in
    fluid 1 and negative in fluid 0; the properties are blended with the
    smoothed Heaviside function of the level set (see Heaviside). */
class FluidProperties
{
public:
   /// Density of fluid 0 (default: air at 20C)
   real_t rho0 = 1.20;
   /// Density of fluid 1 (default: water at 20C)
   real_t rho1 = 998.2;
   /// Dynamic viscosity of fluid 0 (default: air at 20C)
   real_t mu0 = 1.82e-5;
   /// Dynamic viscosity of fluid 1 (default: water at 20C)
   real_t mu1 = 1.00e-3;

   /// Density for the level set value @a phi
   real_t Rho(real_t phi, Vector &grad_phi, DenseMatrix &Gij) const;

   /// Viscosity for the level set value @a phi
   real_t Mu(real_t phi, Vector &grad_phi, DenseMatrix &Gij) const;

   /// Derivative of the density with respect to the level set value
   real_t RhoDeriv(real_t phi, Vector &grad_phi, DenseMatrix &Gij) const;
};

/** Residual-based variational multiscale integrator for incompressible
    two-fluid flow with a convected level set, for an H(div) velocity.

    Blocks: 0 = velocity (H(div)), 1 = pressure, 2 = level set. The
    unknowns are the time derivatives of the fields (see
    BlockTimeDepNonlinearForm). The momentum equation has the RBVMS (SUPG)
    and grad-div stabilization of RBVMS::RBVMSIntegrator; the continuity
    equation is plain Galerkin (no PSPG). */
class RBVMSIntegrator : public BlockTimeDepNonlinearFormIntegrator
{
private:
   /// Physical coefficients
   VectorCoefficient &c_force;
   const FluidProperties &fluid;

   /// Diffusive and temporal constants of the stabilisation parameters
   real_t Cd = 6.0;
   real_t Ct = 1.0;

   /// Inconsistent and consistent discontinuity capturing parameters
   real_t kdc0 = 0.0;
   real_t kdc1 = 0.1;

   /// Integrate with IntegrationRules::GetSplitRule()
   bool use_split_rule = false;

   /// Dimension
   int dim;

   /// Metric tensor of the element map
   DenseMatrix Gij;

   /// Values at the integration point
   Vector u, dudt, f, acc, grad_p, grad_phi, res_m, up;
   DenseMatrix grad_u, flux;

   /// Shape function data
   Vector div_shu, sh_p, sh_phi, ushg_phi, test_phi, acc_shu, gphi_shu;
   DenseMatrix shu, ugshu, shg_p, shg_phi;
   DenseTensor dshu;

   /// Compute the shape functions and the fields at the integration point
   void EvalFields(const Array<const FiniteElement *> &el,
                   ElementTransformation &Tr,
                   const Array<const Vector *> &elsol,
                   const Array<const Vector *> &elrate,
                   real_t &p, real_t &phi, real_t &dphidt);

   /// Compute RBVMS stabilisation parameters
   void GetTau(real_t &tau_m, real_t &tau_c, real_t &tau_ls,
               real_t rho, real_t mu) const;

   /// Compute discontinuity capturing viscosity
   real_t GetKdc() const;

public:
   /// Constructor
   RBVMSIntegrator(VectorCoefficient &force_, const FluidProperties &fluid_);

   /// Set tau parameters
   void SetTauParams(real_t Cd_, real_t Ct_) { Cd = Cd_; Ct = Ct_; }

   /// Set the inconsistent discontinuity capturing parameter
   void SetInconsistentDC(real_t k0) { kdc0 = k0; }

   /// Set the consistent discontinuity capturing parameter
   void SetConsistentDC(real_t k1) { kdc1 = k1; }

   /** Integrate with IntegrationRules::GetSplitRule() instead of the standard
       rule. Use it for a level set in a split space (H1Split_FECollection):
       the split rule follows the kinks of the level set between the
       simplices of the split. Its order is raised so that it integrates the
       velocity mass terms exactly, as the standard rule does. */
   void UseSplitRule(bool use) { use_split_rule = use; }

   /// Set the time
   void SetTime(const real_t &t) override { c_force.SetTime(t); }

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
};

/** Weak (Nitsche) imposition of the tangential velocity on boundary faces.

    The normal velocity is imposed strongly (H(div) essential dofs) on every
    boundary, so the normal component of test functions vanishes on the
    boundary and the pressure does not appear here. The terms are the
    symmetric Nitsche terms of the viscous stress 2 mu eps(u), with penalty
    Cb mu / h_n. The boundary data g is used in full, so g.n must equal the
    strongly imposed normal velocity (its initial value). */
class WeakBCIntegrator : public BlockTimeDepNonlinearFormIntegrator
{
private:
   /// Physical coefficients
   VectorCoefficient &c_sol_u;
   const FluidProperties &fluid;

   /// Penalty parameter
   real_t Cb = 12.0;

   /// Integrate with IntegrationRules::GetSplitRule()
   bool use_split_rule = false;

   /// Dimension
   int dim;

   /// Values at the integration point
   DenseMatrix Gij;
   Vector u, g, nor, grad_phi, traction, eps_n;

   /// Shape function data
   Vector sh_phi;
   DenseMatrix shu, shg_phi, epsn_shu;
   DenseTensor dshu;

   /// Compute the shape functions and the fields at the face point
   void EvalFields(const Array<const FiniteElement *> &el,
                   FaceElementTransformations &Tr,
                   const Array<const Vector *> &elsol,
                   real_t &mu, real_t &tau_b);

public:
   /// Constructor
   WeakBCIntegrator(VectorCoefficient &sol_u, const FluidProperties &fluid_);

   /// Set the penalty parameter
   void SetPenalty(real_t Cb_) { Cb = Cb_; }

   /** Integrate with IntegrationRules::GetSplitRule() of the face instead of
       the standard rule (see RBVMSIntegrator::UseSplitRule). Needed in 3D,
       where the level set has kinks on the faces; in 2D it is linear along
       each edge, so the split rule only adds points. */
   void UseSplitRule(bool use) { use_split_rule = use; }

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
    complement S = D K^{-1} G of the Jacobian.

    For pressure modes at the mesh scale h, K ~ rho M + dt mu K_visc. The
    unknowns are time derivatives, so G and D carry a factor dt, and
    S ~ dt^2/(rho h^2 + dt mu) M_p. This gives the scalings
    - STOKES:  c = dt/mu, the viscous dominated (Stokes) limit;
    - INERTIA: c = dt/(mu + rho h^2/dt), which reduces to STOKES for large dt.
    The density and viscosity follow the level set. */
class SchurScaleCoefficient : public Coefficient
{
public:
   /// Available scalings
   enum class Type { STOKES, INERTIA };

private:
   /// Fluid properties, level set and integrator providing the time step
   const FluidProperties &fluid;
   const GridFunction &phi;
   const BlockTimeDepNonlinearFormIntegrator &integ;

   /// Selected scaling
   const Type type;

   /// Temporary data
   DenseMatrix Gij;
   Vector grad_phi;

public:
   /** Constructor: @a phi_ is the level set, @a integ_ provides the time step
       of the current solve. */
   SchurScaleCoefficient(const FluidProperties &fluid_,
                         const GridFunction &phi_,
                         const BlockTimeDepNonlinearFormIntegrator &integ_,
                         Type type_)
      : fluid(fluid_), phi(phi_), integ(integ_), type(type_) {}

   /// Evaluate the scaling
   real_t Eval(ElementTransformation &T, const IntegrationPoint &ip) override;
};

/** Solver that applies a hypre preconditioner to a serial SparseMatrix, by
    wrapping it in a HypreParMatrix on MPI_COMM_SELF. */
class SerialHypreSolver : public Solver
{
private:
   /// The hypre preconditioner
   std::unique_ptr<HypreSolver> solver;

   /// The wrapped matrix and its row partitioning
   std::unique_ptr<HypreParMatrix> mat;
   HYPRE_BigInt row_starts[2];

public:
   /// Constructor, takes ownership of @a solver_
   explicit SerialHypreSolver(HypreSolver *solver_) : solver(solver_) {}

   /** Set the operator, which must be a finalized SparseMatrix. The wrapper
       shares the data of the matrix, which must outlive it, and moves the
       diagonal entry of each row to the front (see HypreParMatrix). */
   void SetOperator(const Operator &op) override;

   /// Apply the preconditioner
   void Mult(const Vector &x, Vector &y) const override { solver->Mult(x, y); }
};

/** Block LU preconditioner of the saddle point problem
    A = [ K   G ]
        [ D   0 ]
    copied from miniapps/nurbs/nurbs_stokes.cpp. The blocks set with
    SetBlock() are K^{-1}, G, D and S^{-1}, where S = D K^{-1} G is the Schur
    complement. */
class SaddlePointLUPreconditioner : public Solver
{
private:
   /// Offsets of the two blocks
   Array<int> offsets;

   /// Blocks of the LU decomposition, not owned
   Array2D<Operator *> ops;

   /// Temporary vectors
   mutable BlockVector sol, rhs;
   mutable Vector tmp0, tmp1;

public:
   /// Constructor with the offsets of the two blocks
   SaddlePointLUPreconditioner(const Array<int> &offsets_);

   /// Set the block (@a iRow, @a iCol) to @a op
   void SetBlock(int iRow, int iCol, Operator *op);

   /// The blocks are set with SetBlock()
   void SetOperator(const Operator &op) override { }

   /// Apply the preconditioner
   void Mult(const Vector &x, Vector &y) const override;
};

/** Block lower triangular preconditioner of the Jacobian with blocks
    (velocity, pressure, level set). The velocity-pressure block is
    preconditioned with SaddlePointLUPreconditioner, with the momentum
    preconditioner @a mom_pc for K and a scaled pressure mass matrix for the
    Schur complement. The level set block uses @a ls_pc. */
class JacobianPreconditioner : public Solver
{
private:
   /// Offsets of the three blocks, and of the velocity-pressure blocks
   Array<int> offsets;
   Array<int> up_offsets;

   /// Preconditioners for the momentum and level set blocks
   std::unique_ptr<Solver> mom_pc, ls_pc;

   /// Schur complement approximation: scaled pressure mass matrix
   BilinearForm schur_form;
   GSSmoother schur_smoother;
   CGSolver schur_solver;

   /// Preconditioner of the velocity-pressure blocks
   SaddlePointLUPreconditioner saddle_pc;

   /// Level set coupling blocks, not owned
   const Operator *J20 = nullptr, *J21 = nullptr;

   /// Temporary vector
   mutable Vector rhs_ls;

public:
   /** Constructor; takes ownership of @a mom_pc_ and @a ls_pc_.
       @a p_space is the pressure space and @a schur_scale the scaling of the
       pressure mass matrix, which is reassembled in each SetOperator(). */
   JacobianPreconditioner(const Array<int> &offsets_,
                          Solver *mom_pc_, Solver *ls_pc_,
                          FiniteElementSpace &p_space,
                          Coefficient &schur_scale);

   /// Set the tolerance and the maximum iterations of the Schur solver
   void SetSchurTolerance(real_t rtol, int max_iter)
   {
      schur_solver.SetRelTol(rtol);
      schur_solver.SetMaxIter(max_iter);
   }

   /// Set the Jacobian, a BlockOperator of SparseMatrix blocks
   void SetOperator(const Operator &op) override;

   /// Apply the preconditioner
   void Mult(const Vector &x, Vector &y) const override;
};

} // namespace RBVMS_HDiv

#endif
