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

#ifndef RBVMS_NAVSTO_HPP
#define RBVMS_NAVSTO_HPP

#include "mfem.hpp"
#include "qf_rbvms.h"

using namespace mfem;

/** This class defines the time-dependent integrator for the
    Residual-based Variational multiscale formulation
    for incompressible Navier-Stokes flow.
*/
class RBVMSIntegrator: public BlockTimeDepNonlinearFormIntegrator
{
private:

   // Physical parameters
   Coefficient &c_rho;
   Coefficient &c_mu;
   VectorCoefficient &c_force;

   /// Numerical parameters
   DenseMatrix Gij;

   /// Dimension data
   int dim = -1;

   /// Tangent: 0 legacy (default), 1 exact, see qf_rbvms.h
   int jac = 0;

   /** If true (default), reproduce the original force handling in
       AssembleElementGrad(): the force is not evaluated there and the member
       @a f, as left by the last AssembleElementVector() call, is used. */
   bool legacy_force = true;

   /// Physical values
   Vector u, f, grad_p;

   /// Solution & Residual vector
   DenseMatrix elf_u, elf_du, elv_u;

   /// Shape function data
   Vector sh_u, sh_p;
   DenseMatrix shg_u, shh_u, shg_p, grad_u, hess_u, tangent;

   real_t cfl = 0;

   /// QFunction context of the libCEED path (RBVMSCeedContext)
   std::vector<char> ceed_ctx;
   /// Force at a point, for the libCEED path
   Vector ceed_f;

   /// Size the work arrays
   void SetSizes(int dof_u, int dof_p);

   /// Evaluate the state at the integration point of @a Tr
   void EvalState(const Array<const FiniteElement *> &el,
                  ElementTransformation &Tr,
                  const Vector &elsol_p, bool hess,
                  RBVMSPointT<double> &s);

   /// Test a column of pointwise outputs, see AssembleElementGrad()
   void TestColumn(int dof_u, int dof_p, const Vector &col,
                   DenseMatrix &mat_w, DenseMatrix &mat_q, int jcol);

public:
   /// Constructor
   RBVMSIntegrator(Coefficient &rho_,
                   Coefficient &mu_,
                   VectorCoefficient &force_);

   /// Select the tangent: 0 legacy (default), 1 exact
   void SetJacobianType(int jac_) { jac = jac_; }

   /** Original force handling in the tangent (default true): use the force
       as left by the last AssembleElementVector() call (minus rho times the
       rate) instead of evaluating it, see AssembleElementGrad(). The libCEED
       path requires false. */
   void SetLegacyForce(bool legacy) { legacy_force = legacy; }

   /** libCEED path (BlockTimeDepNonlinearForm::UseCeed()): QFunctions of
       qf_rbvms_ceed.h, density, viscosity and force as pointwise
       coefficients, same integration rule. Not available with the legacy
       force handling. */
   bool GetCeedInfo(const Array<FiniteElementSpace *> &fes,
                    ceed::TimeDepIntegratorInfo &info) override;

   /// Set the time @a t
   void SetTime(const real_t &t) override
   {
      c_rho.SetTime(t);
      c_mu.SetTime(t);
      c_force.SetTime(t);
      cfl = 0;
   };

   /// Assemble the local energy
   real_t GetElementEnergy(const Array<const FiniteElement *>&el,
                           ElementTransformation &Tr,
                           const Array<const Vector *> &elfun,
                           const Array<const Vector *> &elrate) override;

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

/** This class defines the time-dependent integrator for the
    Residual-based Variational multiscale formulation
    for incompressible Navier-Stokes flow.
*/
class OutflowIntegrator: public BlockTimeDepNonlinearFormIntegrator
{
private:

   // Physical parameters
   Coefficient &c_rho;
   VectorCoefficient *c_traction = nullptr;

   /// Dimension data
   int dim = -1;

   /// Physical values
   Vector u, nor, traction;

   /// Solution & Residual vector
   DenseMatrix elf_u, elv_u;

   /// Shape function data
   Vector sh_u;

   /// Set dimension
   void SetDim (int dim_);

public:
   /// Constructor
   /// Object does not own @a traction
   OutflowIntegrator(Coefficient &rho_,
                     VectorCoefficient *traction = nullptr)
      : c_rho(rho_), c_traction(traction) {};

   /// Set the time @a t
   void SetTime(const real_t &t) override
   {
      c_rho.SetTime(t);
   };

   /// Assemble the outflow boundary residual vectors
   void AssembleFaceVector(const Array<const FiniteElement *> &el1,
                           const Array<const FiniteElement *> &el2,
                           FaceElementTransformations &Tr,
                           const Array<const Vector *> &elfun,
                           const Array<const Vector *> &elrate,
                           const Array<Vector *> &elvect) override;

   /// Assemble the outflow boundary gradient matrices
   void AssembleFaceGrad(const Array<const FiniteElement *>&el1,
                         const Array<const FiniteElement *>&el2,
                         FaceElementTransformations &Tr,
                         const Array<const Vector *> &elfun,
                         const Array<const Vector *> &elrate,
                         const Array2D<DenseMatrix *> &elmats) override;
};

/** This class defines the time-dependent integrator for the
    Residual-based Variational multiscale formulation
    for incompressible Navier-Stokes flow.
*/
class WeakBCIntegrator: public BlockTimeDepNonlinearFormIntegrator
{
private:

   // Physical parameters
   Coefficient &c_rho;
   Coefficient &c_mu;
   VectorCoefficient *c_sol = nullptr;

   /// Numerical parameters
   Vector hn;

   /// Dimension data
   int dim = -1;

   /// Physical values
   Vector u, ug, nor;

   /// Solution & Residual vector
   DenseMatrix elf_u, elv_u;

   /// Shape function data
   Vector sh_u, sh_p;
   DenseMatrix shg_u, grad_u;

   /// Set dimension
   void SetDim (int dim_);

   /// Evaluate the parameters, normal, shapes and velocity at a point
   void EvalPoint(const Array<const FiniteElement *> &el1,
                  FaceElementTransformations &Tr,
                  const IntegrationPoint &eip,
                  RBVMSParams &prm, double &hn_norm);

public:
   /// Constructor
   /// Object does not own @a sol
   WeakBCIntegrator(Coefficient &rho_,
                    Coefficient &mu_,
                    VectorCoefficient *sol_ = nullptr)
      : c_rho(rho_), c_mu(mu_), c_sol(sol_) {};

   /// Set the time @a d
   void SetTime(const real_t &t) override
   {
      c_rho.SetTime(t);
      c_mu.SetTime(t);
      c_sol->SetTime(t);
   };

   /// Assemble the outflow boundary residual vectors
   void AssembleFaceVector(const Array<const FiniteElement *> &el1,
                           const Array<const FiniteElement *> &el2,
                           FaceElementTransformations &Tr,
                           const Array<const Vector *> &elfun,
                           const Array<const Vector *> &elrate,
                           const Array<Vector *> &elvect) override;

   /// Assemble the outflow boundary gradient matrices
   void AssembleFaceGrad(const Array<const FiniteElement *>&el1,
                         const Array<const FiniteElement *>&el2,
                         FaceElementTransformations &Tr,
                         const Array<const Vector *> &elfun,
                         const Array<const Vector *> &elrate,
                         const Array2D<DenseMatrix *> &elmats) override;
};

/// Newton's method for solving F(x)=b for a given operator F.
/** The method GetGradient() must be implemented for the operator F.
    The preconditioner is used (in non-iterative mode) to evaluate
    the action of the inverse gradient of the operator. */
class NewtonSystemSolver : public NewtonSolver
{
private:
   Array<int> &bOffsets;
   int nvar;

   // Compute the norms for each component
   void Norms(const Vector &r,Vector& norm) const;

   bool parallel = false;

public:
   // Constructor, provide MPI context and component subdivision
   NewtonSystemSolver( Array<int> &offsets)
      : bOffsets(offsets)
   {
      nvar = bOffsets.Size()-1;
      parallel = false;

   }
#ifdef MFEM_USE_MPI
   NewtonSystemSolver(MPI_Comm comm_, Array<int> &offsets)
      : NewtonSolver(comm_), bOffsets(offsets)
   {
      nvar = bOffsets.Size()-1;
      parallel = true;
   }
#endif
   /// Solve the nonlinear system with right-hand side @a b.
   /** If `b.Size() != Height()`, then @a b is assumed to be zero. */
   virtual void Mult(const Vector &b, Vector &x) const;
};


#endif
