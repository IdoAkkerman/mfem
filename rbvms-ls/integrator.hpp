// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

#ifndef RBVMS_LS_NAVSTO_HPP
#define RBVMS_LS_NAVSTO_HPP

#include "mfem.hpp"
#include "qf_rbvms_ls.h"
#include <vector>

using namespace mfem;

namespace RBVMS
{

/** This class defines the time-dependent integrator for the
    Residual-based Variational multiscale formulation
    for incompressible Navier-Stokes flow.
*/
class IncNavStoIntegrator
{
private:

   /// Physical coefficients
   VectorCoefficient &c_force;
   VectorCoefficient &c_sol_u;
   Coefficient &c_sol_phi;
   Coefficient &c_suction;
   Coefficient &c_blowing;

   /// Numerical parameters
   real_t Cd = 6.0;
   real_t Ct = 1.0;
   real_t Cb = 12.0;
   real_t Cn = 100.0;

   real_t kdc0 = 0.0;
   real_t kdc1 = 0.1;

   /// Discretization parameters
   real_t dt = -1.0;
   DenseMatrix Gij;
   Vector hn;

   /// Dimension data
   int dim = -1;
   Array2D<int> hmap;

   /// Physical values
   Vector u, dudt, f, grad_p, grad_phi, res_m, up, nor, traction;
   DenseMatrix flux;

   /// Solution & Residual vector
   DenseMatrix elf_u, elf_du, elv_u;

   /// Shape function data
   Vector sh_u, ushg_u, sh_p, sh_phi, ushg_phi, dupdu;
   DenseMatrix shg_u, shh_u, shg_p, shg_phi, grad_u, hess_u;

   /// Compute RBVMS stabilisation parameters
   void GetTau(real_t &tau_m, real_t &tau_c, real_t &tau_ls, real_t &cfl2,
               real_t &rho, real_t &mu, Vector &u,
               DenseMatrix &Gij);

   /// Compute Weak Dirichlet stabilisation parameters
   void GetTauB(real_t &tau_b, real_t &tau_n,
                real_t &mu, Vector &u,
                Vector &nor,
                DenseMatrix &Gij);

   /// Compute discontinuity capturing parameters
   real_t GetKdc(Vector &res,
                 DenseMatrix &grad_u,
                 DenseMatrix &Gij);

public:
   /// Constructor
   IncNavStoIntegrator(VectorCoefficient &force_,
                       VectorCoefficient &sol_u,
                       Coefficient &sol_phi,
                       Coefficient &suction_,
                       Coefficient &blowing_);

   /// Set tau parameters
   void SetTauParams(real_t Cd_, real_t Ct_) { Cd = Cd_; Ct = Ct_; };

   /// Set wbc parameters
   void SetWBCParams(real_t Cb_, real_t Cn_) { Cb = Cb_; Cn = Cn_; };

   /// Set kbc parameters
   void SetKDCParams(real_t k0, real_t k1) { kdc0 = k0; kdc1 = k1; };

   void SetInconsistentDC(real_t k0) { kdc0 = k0; };
   void SetConsistentDC(real_t k1) { kdc1 = k1; };

   /// Set the timestep size @a dt_
   void SetTimeAndStep(const real_t &t, const real_t &dt_)
   {
      dt = dt_;
    //  c_mu.SetTime(t);
      c_force.SetTime(t);
      c_sol_u.SetTime(t);
      c_sol_phi.SetTime(t);
      c_suction.SetTime(t);
      c_blowing.SetTime(t);
   };

   /// Assemble the local energy
   void AssembleElementEnergy(const Array<const FiniteElement *>&el,
                              ElementTransformation &Tr,
                              const Array<const Vector *> &elfun,
                              Vector &energy);

   /// Assemble the element interior residual vectors
   void AssembleElementVector(const Array<const FiniteElement *> &el,
                              ElementTransformation &Tr,
                              const Array<const Vector *> &elsol,
                              const Array<const Vector *> &elrate,
                              const Array<Vector *> &elvec,
                              real_t &cfl);

   /// Assemble the element interior gradient matrices
   void AssembleElementGrad(const Array<const FiniteElement*> &el,
                            ElementTransformation &Tr,
                            const Array<const Vector *> &elsol,
                            const Array<const Vector *> &elrate,
                            const Array2D<DenseMatrix *> &elmats);

   /// Assemble the outflow boundary residual vectors
   void AssembleOutflowVector(const Array<const FiniteElement *> &el1,
                              const Array<const FiniteElement *> &el2,
                              FaceElementTransformations &Tr,
                              const Array<const Vector *> &elfun,
                              const Array<const Vector *> &elrate,
                              const Array<Vector *> &elvect,
                              real_t &outflow,
                              bool suction = false);

   /// Assemble the outflow boundary gradient matrices
   void AssembleOutflowGrad(const Array<const FiniteElement *>&el1,
                            const Array<const FiniteElement *>&el2,
                            FaceElementTransformations &Tr,
                            const Array<const Vector *> &elfun,
                            const Array<const Vector *> &elrate,
                            const Array2D<DenseMatrix *> &elmats,
                            bool suction = false);

   /// Assemble the weak Dirichlet BC boundary residual vectors
   void AssembleWeakDirBCVector(const Array<const FiniteElement *> &el1,
                                const Array<const FiniteElement *> &el2,
                                FaceElementTransformations &Tr,
                                const Array<const Vector *> &elfun,
                                const Array<const Vector *> &elrate,
                                const Array<Vector *> &elvect,
                                bool blowing = false);

   /// Assemble the weak Dirichlet BC boundary gradient matrices
   void AssembleWeakDirBCGrad(const Array<const FiniteElement *>&el1,
                              const Array<const FiniteElement *>&el2,
                              FaceElementTransformations &Tr,
                              const Array<const Vector *> &elfun,
                              const Array<const Vector *> &elrate,
                              const Array2D<DenseMatrix *> &elmats,
                              bool blowing = false);

   /// Assemble the normal Dirichlet BC boundary residual vectors
   void AssembleNormalBCVector(const Array<const FiniteElement *> &el1,
                               const Array<const FiniteElement *> &el2,
                               FaceElementTransformations &Tr,
                               const Array<const Vector *> &elfun,
                               const Array<const Vector *> &elrate,
                               const Array<Vector *> &elvect);

   /// Assemble the normal Dirichlet BC boundary gradient matrices
   void AssembleNormalBCGrad(const Array<const FiniteElement *>&el1,
                             const Array<const FiniteElement *>&el2,
                             FaceElementTransformations &Tr,
                             const Array<const Vector *> &elfun,
                             const Array<const Vector *> &elrate,
                             const Array2D<DenseMatrix *> &elmats);
};

/** Interior integrator of rbvms-ls: residual-based variational multiscale
    formulation of two-fluid incompressible flow, coupled to the SUPG
    convection of the level set. Fields: velocity, pressure, level set (all
    with the same basis).

    The physics is in the pointwise functions of qf_rbvms_ls.h; this class
    evaluates the fields at the quadrature points, calls them and tests with
    the shape functions. The element Jacobian is assembled from the pointwise
    tangent. The same functions are used by the libCEED path, see
    GetCeedInfo(). */
class RBVMSIntegrator: public BlockTimeDepNonlinearFormIntegrator
{
private:

   /// Physical coefficients
   VectorCoefficient &c_force;

   /// Numerical parameters
   real_t Cd = 6.0;
   real_t Ct = 1.0;

   real_t kdc0 = 0.0;
   real_t kdc1 = 0.1;

   /// Tangent: 0 legacy (default), 1 exact, see qf_rbvms_ls.h
   int jac = 0;

   /** If true (default), AssembleElementGrad() uses the force of the last
       quadrature point of the last residual evaluation, as the original
       code did. If false, the force is evaluated at each point (needed for
       the libCEED path; the same for a constant force). */
   bool legacy_force = true;

   /// Dimension
   int dim = -1;

   /// Work data
   Vector f;
   DenseMatrix Gij, tangent;
   DenseMatrix elf_u, elf_du, elv_u;
   Vector sh_u, sh_p, sh_phi;
   DenseMatrix shg_u, shg_p, shg_phi;

   /// QFunction context of the libCEED path (RBVMSLSCeedContext)
   std::vector<char> ceed_ctx;
   Vector ceed_f;

   /// Parameters of the pointwise functions
   void GetParams(RBVMSLSParams &prm) const;

   /// Evaluate the fields at the current integration point of @a Tr
   void EvalState(const Array<const FiniteElement *> &el,
                  ElementTransformation &Tr,
                  const Array<const Vector *> &elsol,
                  const Array<const Vector *> &elrate,
                  RBVMSLSPoint &s);

   /// Size the work arrays
   void SetSizes(int dof_u, int dof_p, int dof_phi);

public:
   /// Constructor
   RBVMSIntegrator(VectorCoefficient &force_);

   /// Set tau parameters
   void SetTauParams(real_t Cd_, real_t Ct_) { Cd = Cd_; Ct = Ct_; };

   /// Set kbc parameters
   void SetKDCParams(real_t k0, real_t k1) { kdc0 = k0; kdc1 = k1; };

   void SetInconsistentDC(real_t k0) { kdc0 = k0; };
   void SetConsistentDC(real_t k1) { kdc1 = k1; };

   /// Select the tangent: 0 legacy (default), 1 exact
   void SetJacobianType(int jac_) { jac = jac_; }

   /// See legacy_force
   void SetLegacyForce(bool legacy) { legacy_force = legacy; }

   /// Set the time @a d
   void SetTime(const real_t &t) override
   {
      c_force.SetTime(t);
   };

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
       qf_rbvms_ls_ceed.h, the force as a pointwise coefficient, the same
       integration rule. Needs SetLegacyForce(false). */
   bool GetCeedInfo(const Array<FiniteElementSpace *> &fes,
                    ceed::TimeDepIntegratorInfo &info) override;
};


/** This class defines the time-dependent integrator for the
    Residual-based Variational multiscale formulation
    for incompressible Navier-Stokes flow.
*/
class OutflowIntegrator: public BlockTimeDepNonlinearFormIntegrator
{
private:

   /// Physical coefficients
   VectorCoefficient &c_sol_u;

   /// Discretization parameters
   // real_t dt = -1.0;
   DenseMatrix Gij;
   Vector hn;

   /// Dimension data
   int dim = -1;
   Array2D<int> hmap;

   /// Physical values
   Vector u, dudt, f, grad_p, grad_phi, res_m, up, nor, traction;
   DenseMatrix flux;

   /// Solution & Residual vector
   DenseMatrix elf_u, elf_du, elv_u;

   /// Shape function data
   Vector sh_u, ushg_u, sh_p, sh_phi, ushg_phi, dupdu;
   DenseMatrix shg_u, shh_u, shg_p, shg_phi, grad_u, hess_u;

   /// Compute RBVMS stabilisation parameters
   void GetTau(real_t &tau_m, real_t &tau_c, real_t &tau_ls, real_t &cfl2,
               real_t &rho, real_t &mu, Vector &u,
               DenseMatrix &Gij);

   /// Compute Weak Dirichlet stabilisation parameters
   void GetTauB(real_t &tau_b, real_t &tau_n,
                real_t &mu, Vector &u,
                Vector &nor,
                DenseMatrix &Gij);

   /// Compute discontinuity capturing parameters
   real_t GetKdc(Vector &res,
                 DenseMatrix &grad_u,
                 DenseMatrix &Gij);

public:
   /// Constructor
   OutflowIntegrator(VectorCoefficient &c_sol_u);

   /// Set the time @a d
   void SetTime(const real_t &t) override
   {
      c_sol_u.SetTime(t);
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

/** Weak (normal) Dirichlet boundary integrator of rbvms-ls: Nitsche-type
    weak velocity condition with tangential (Cb) and normal (Cn) penalties,
    inflow convection of momentum and level set. The physics is in
    qf_rbvms_ls.h. Runs on the CPU also in the libCEED path. */
class WeakBCIntegrator: public BlockTimeDepNonlinearFormIntegrator
{
private:

   /// Physical coefficients
   VectorCoefficient &c_sol_u;
   Coefficient &c_sol_phi;

   /// Numerical parameters
   real_t Cb = 12.0;
   real_t Cn = 100.0;

   /// Tangent: 0 legacy (default), 1 exact, see qf_rbvms_ls.h
   int jac = 0;

   /// Dimension
   int dim = -1;

   /// Work data
   Vector ug, nor;
   DenseMatrix Gij, tangent;
   DenseMatrix elf_u, elv_u;
   Vector sh_u, sh_p, sh_phi;
   DenseMatrix shg_u, shg_phi;

   /// Evaluate the fields and the data at the current face point
   void EvalState(const Array<const FiniteElement *> &el,
                  FaceElementTransformations &Tr,
                  const IntegrationPoint &eip,
                  const Array<const Vector *> &elsol,
                  RBVMSLSBdrPoint &s, RBVMSLSBdrData &b);

public:
   /// Constructor
   WeakBCIntegrator(VectorCoefficient &sol_u,
                    Coefficient &sol_phi);

   /// Set wbc parameters
   void SetWBCParams(real_t Cb_, real_t Cn_) { Cb = Cb_; Cn = Cn_; };

   /// Select the tangent: 0 legacy (default), 1 exact
   void SetJacobianType(int jac_) { jac = jac_; }

   /// Set the time @a d
   void SetTime(const real_t &t) override
   {
      c_sol_u.SetTime(t);
      c_sol_phi.SetTime(t);
   };

   /// Assemble the weak Dirichlet boundary residual vectors
   void AssembleFaceVector(const Array<const FiniteElement *> &el1,
                           const Array<const FiniteElement *> &el2,
                           FaceElementTransformations &Tr,
                           const Array<const Vector *> &elfun,
                           const Array<const Vector *> &elrate,
                           const Array<Vector *> &elvect) override;

   /// Assemble the weak Dirichlet boundary gradient matrices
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
/*
class NormalBCIntegrator: public BlockTimeDepNonlinearFormIntegrator
{
private:


   /// Physical coefficients
   Coefficient &c_rho;
   Coefficient &c_mu;
   VectorCoefficient &c_sol_u;
   Coefficient &c_sol_phi;

   real_t rho0 = 1.0;
   real_t rho1 = 1000.0;

   /// Numerical parameters
   real_t Cd = 6.0;
   real_t Ct = 1.0;
   real_t Cb = 12.0;
   real_t Cn = 100.0;

   real_t kdc0 = 0.0;
   real_t kdc1 = 0.1;

   /// Discretization parameters
   real_t dt = -1.0;
   DenseMatrix Gij;
   Vector hn;

   /// Dimension data
   int dim = -1;
   Array2D<int> hmap;

   /// Physical values
   Vector u, dudt, f, grad_p, grad_phi, res_m, up, nor, traction;
   DenseMatrix flux;

   /// Solution & Residual vector
   DenseMatrix elf_u, elf_du, elv_u;

   /// Shape function data
   Vector sh_u, ushg_u, sh_p, sh_phi, ushg_phi, dupdu;
   DenseMatrix shg_u, shh_u, shg_p, shg_phi, grad_u, hess_u;

   /// Compute density
   real_t GetRho(real_t &phi, Vector &grad_phi, DenseMatrix &Gij);

   /// Compute density gradient
   real_t GetRhoGrad(real_t &phi, Vector &grad_phi, DenseMatrix &Gij);

public:
   /// Constructor
   NormalBCIntegrator(Coefficient &rho_,
                      Coefficient &mu_,
                      VectorCoefficient &sol_u,
                      Coefficient &sol_phi);

   /// Set densities of the two fluids
   void SetDensities(real_t r0, real_t r1) { rho0 = r0; rho1 = r1; };

   /// Set wbc parameters
   void SetWBCParams(real_t Cb_, real_t Cn_) { Cb = Cb_; Cn = Cn_; };

   /// Set the time @a d
   void SetTime(const real_t &t) override
   {
      c_rho.SetTime(t);
      c_mu.SetTime(t);
      c_sol_u.SetTime(t);
      c_sol_phi.SetTime(t);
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
};*/




} // namespace RBVMS

#endif
