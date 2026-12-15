// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

#include "integrator_hdiv.hpp"
#include "dist_solver.hpp"

using namespace mfem;

namespace RBVMS_HDiv
{

real_t FluidProperties::Rho(real_t phi, Vector &grad_phi,
                            DenseMatrix &Gij) const
{
   return rho0 + (rho1 - rho0)*Heaviside::step(phi, grad_phi, Gij);
}

real_t FluidProperties::Mu(real_t phi, Vector &grad_phi,
                           DenseMatrix &Gij) const
{
   return mu0 + (mu1 - mu0)*Heaviside::step(phi, grad_phi, Gij);
}

real_t FluidProperties::RhoDeriv(real_t phi, Vector &grad_phi,
                                 DenseMatrix &Gij) const
{
   return (rho1 - rho0)*Heaviside::dirac(phi, grad_phi, Gij);
}

// Standard or split integration rule for the velocity order p. The standard
// (tensor) rule of order 2p+2 is exact for the velocity mass integrand, of
// degree 2p+2 in one direction and 2p in the others. The split rule is made
// of simplex rules, exact up to a total degree, so it needs order 2 d p + 2,
// with d the dimension of the geometry.
static const IntegrationRule &GetRule(Geometry::Type geom, int p, bool split)
{
   if (!split) { return IntRules.Get(geom, 2*p + 2); }
   return IntRules.GetSplitRule(geom, 2*Geometry::Dimension[geom]*p + 2);
}

// Sum over i,j of A(a,i,j)*B(i,j) for each shape function a
static void AddContract(real_t w, const DenseTensor &A, const DenseMatrix &B,
                        Vector &y)
{
   const int dim = B.Height();
   for (int a = 0; a < A.SizeI(); a++)
   {
      real_t s = 0.0;
      for (int j = 0; j < dim; j++)
      {
         for (int i = 0; i < dim; i++)
         {
            s += A(a,i,j)*B(i,j);
         }
      }
      y(a) += w*s;
   }
}

// Add w*(grad v_a : (grad v_b + grad v_b^T)) to M(a,b), with dv the gradients
// of the shape functions v. With w = mu this is the matrix of 2 mu eps(u).
static void AddStrainMatrix(real_t w, const DenseTensor &dv, DenseMatrix &M)
{
   const int nd = dv.SizeI();
   const int dim = dv.SizeJ();
   for (int b = 0; b < nd; b++)
   {
      for (int a = 0; a < nd; a++)
      {
         real_t s = 0.0;
         for (int j = 0; j < dim; j++)
         {
            for (int i = 0; i < dim; i++)
            {
               s += dv(a,i,j)*(dv(b,i,j) + dv(b,j,i));
            }
         }
         M(a,b) += w*s;
      }
   }
}

// Constructor
RBVMSIntegrator::RBVMSIntegrator(VectorCoefficient &force_,
                                 const FluidProperties &fluid_)
   : c_force(force_), fluid(fluid_), dim(force_.GetVDim())
{
   MFEM_VERIFY(dim == 2 || dim == 3, "Only implemented for 2D and 3D");
   Gij.SetSize(dim);
   u.SetSize(dim);
   dudt.SetSize(dim);
   f.SetSize(dim);
   acc.SetSize(dim);
   grad_p.SetSize(dim);
   grad_phi.SetSize(dim);
   res_m.SetSize(dim);
   up.SetSize(dim);
   grad_u.SetSize(dim);
   flux.SetSize(dim);
}

// Compute the shape functions and the fields at the integration point
void RBVMSIntegrator::EvalFields(const Array<const FiniteElement *> &el,
                                 ElementTransformation &Tr,
                                 const Array<const Vector *> &elsol,
                                 const Array<const Vector *> &elrate,
                                 real_t &p, real_t &phi, real_t &dphidt)
{
   const int dof_u = el[0]->GetDof();

   MultAtB(Tr.InverseJacobian(), Tr.InverseJacobian(), Gij);

   // Velocity
   el[0]->CalcPhysVShape(Tr, shu);
   el[0]->CalcPhysDivShape(Tr, div_shu);
   el[0]->CalcPhysDVShape(Tr, dshu);

   shu.MultTranspose(*elsol[0], u);
   shu.MultTranspose(*elrate[0], dudt);

   grad_u = 0.0;
   for (int a = 0; a < dof_u; a++)
   {
      const real_t xa = (*elsol[0])(a);
      for (int j = 0; j < dim; j++)
      {
         for (int i = 0; i < dim; i++)
         {
            grad_u(i,j) += xa*dshu(a,i,j);
         }
      }
   }

   // (u.grad) of the velocity shape functions
   ugshu = 0.0;
   for (int a = 0; a < dof_u; a++)
   {
      for (int j = 0; j < dim; j++)
      {
         for (int i = 0; i < dim; i++)
         {
            ugshu(a,i) += dshu(a,i,j)*u(j);
         }
      }
   }

   // Pressure
   el[1]->CalcPhysShape(Tr, sh_p);
   p = sh_p*(*elsol[1]);
   el[1]->CalcPhysDShape(Tr, shg_p);
   shg_p.MultTranspose(*elsol[1], grad_p);

   // Level set
   el[2]->CalcPhysShape(Tr, sh_phi);
   phi = sh_phi*(*elsol[2]);
   dphidt = sh_phi*(*elrate[2]);
   el[2]->CalcPhysDShape(Tr, shg_phi);
   shg_phi.MultTranspose(*elsol[2], grad_phi);
   shg_phi.Mult(u, ushg_phi);
}

// Compute RBVMS stabilisation parameters
void RBVMSIntegrator::GetTau(real_t &tau_m, real_t &tau_c, real_t &tau_ls,
                             real_t rho, real_t mu) const
{
   // Temporal part
   const real_t tau_t = Ct/(dt*dt);

   // Convective part
   real_t tau_u = 0.0;
   for (int j = 0; j < dim; j++)
   {
      for (int i = 0; i < dim; i++)
      {
         tau_u += Gij(i,j)*u(i)*u(j);
      }
   }

   // Levelset stabilisation parameter
   tau_ls = 1.0/(tau_t + tau_u);

   // Momentum stabilisation parameter, with the diffusive part
   real_t tau_m2 = rho*rho*(tau_t + tau_u);
   const real_t tmp = Cd*Cd*mu*mu;
   for (int j = 0; j < dim; j++)
   {
      for (int i = 0; i < dim; i++)
      {
         tau_m2 += tmp*Gij(i,j)*Gij(i,j);
      }
   }
   tau_m = 1.0/sqrt(tau_m2);

   // Continuity (grad-div) stabilisation parameter
   tau_c = 1.0/(tau_m*Gij.Trace());
}

// Compute discontinuity capturing viscosity
real_t RBVMSIntegrator::GetKdc() const
{
   const real_t h = 1.0/sqrt(Gij.Trace()/dim);
   const real_t gnorm = grad_u.FNorm();
   return kdc0*h*h*gnorm +
          kdc1*h*res_m.Norml2()/fmax(gnorm, Heaviside::epsilon);
}

// Assemble the element interior residual vectors
void RBVMSIntegrator::AssembleElementVector(
   const Array<const FiniteElement *> &el,
   ElementTransformation &Tr,
   const Array<const Vector *> &elsol,
   const Array<const Vector *> &elrate,
   const Array<Vector *> &elvec)
{
   MFEM_VERIFY(el.Size() == 3, "Incorrect number of blocks");
   MFEM_VERIFY(Tr.GetSpaceDim() == dim, "Not defined on manifold meshes");

   const int dof_u = el[0]->GetDof();
   const int dof_p = el[1]->GetDof();
   const int dof_phi = el[2]->GetDof();

   elvec[0]->SetSize(dof_u);
   elvec[1]->SetSize(dof_p);
   elvec[2]->SetSize(dof_phi);
   *elvec[0] = 0.0;
   *elvec[1] = 0.0;
   *elvec[2] = 0.0;

   shu.SetSize(dof_u, dim);
   ugshu.SetSize(dof_u, dim);
   div_shu.SetSize(dof_u);
   dshu.SetSize(dof_u, dim, dim);
   sh_p.SetSize(dof_p);
   shg_p.SetSize(dof_p, dim);
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);
   ushg_phi.SetSize(dof_phi);

   const IntegrationRule &ir = GetRule(el[0]->GetGeomType(),
                                       el[0]->GetOrder(), use_split_rule);

   real_t p, phi, dphidt, tau_m, tau_c, tau_ls;
   for (int i = 0; i < ir.GetNPoints(); ++i)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);
      Tr.SetIntPoint(&ip);
      const real_t w = ip.weight * Tr.Weight();
      c_force.Eval(f, Tr, ip);

      EvalFields(el, Tr, elsol, elrate, p, phi, dphidt);
      const real_t rho = fluid.Rho(phi, grad_phi, Gij);
      real_t mu = fluid.Mu(phi, grad_phi, Gij);

      // Strong momentum residual (no viscous term)
      grad_u.Mult(u, acc);    // Convection
      acc += dudt;            // Acceleration
      acc -= f;               // Force
      add(rho, acc, 1.0, grad_p, res_m);
      const real_t div_u = div_shu*(*elsol[0]);

      // Stabilisation parameters and small scales
      GetTau(tau_m, tau_c, tau_ls, rho, mu);
      up.Set(-tau_m, res_m);
      p -= tau_c*div_u;
      mu += GetKdc();

      // Momentum: acceleration, convection and force
      shu.AddMult_a(w*rho, acc, *elvec[0]);

      // Momentum: pressure, including grad-div stabilisation
      elvec[0]->Add(-w*p, div_shu);

      // Momentum: viscous stress and SUPG
      flux = grad_u;
      flux.Symmetrize();
      flux *= 2*mu;
      AddMult_a_VWt(-rho, up, u, flux);
      AddContract(w, dshu, flux, *elvec[0]);

      // Continuity: Galerkin only
      elvec[1]->Add(-w*div_u, sh_p);

      // Level set convection: Galerkin and SUPG
      const real_t res_ls = dphidt + u*grad_phi;
      elvec[2]->Add(w*res_ls, sh_phi);
      elvec[2]->Add(w*res_ls*tau_ls, ushg_phi);
   }
}

// Assemble the element interior gradient matrices
void RBVMSIntegrator::AssembleElementGrad(
   const Array<const FiniteElement*> &el,
   ElementTransformation &Tr,
   const Array<const Vector *> &elsol,
   const Array<const Vector *> &elrate,
   const Array2D<DenseMatrix *> &elmats)
{
   MFEM_VERIFY(el.Size() == 3, "Incorrect number of blocks");
   const int dof_u = el[0]->GetDof();
   const int dof_p = el[1]->GetDof();
   const int dof_phi = el[2]->GetDof();
   const Array<int> dofs({dof_u, dof_p, dof_phi});

   for (int i = 0; i < 3; i++)
   {
      for (int j = 0; j < 3; j++)
      {
         elmats(i,j)->SetSize(dofs[i], dofs[j]);
         *elmats(i,j) = 0.0;
      }
   }

   DenseMatrix &mat_wu = *elmats(0,0);
   DenseMatrix &mat_wp = *elmats(0,1);
   DenseMatrix &mat_wphi = *elmats(0,2);
   DenseMatrix &mat_qu = *elmats(1,0);
   DenseMatrix &mat_vu = *elmats(2,0);
   DenseMatrix &mat_vphi = *elmats(2,2);

   shu.SetSize(dof_u, dim);
   ugshu.SetSize(dof_u, dim);
   div_shu.SetSize(dof_u);
   dshu.SetSize(dof_u, dim, dim);
   sh_p.SetSize(dof_p);
   shg_p.SetSize(dof_p, dim);
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);
   ushg_phi.SetSize(dof_phi);
   test_phi.SetSize(dof_phi);
   acc_shu.SetSize(dof_u);
   gphi_shu.SetSize(dof_u);

   DenseMatrix dup(dof_u, dim);

   const IntegrationRule &ir = GetRule(el[0]->GetGeomType(),
                                       el[0]->GetOrder(), use_split_rule);

   real_t p, phi, dphidt, tau_m, tau_c, tau_ls;
   for (int i = 0; i < ir.GetNPoints(); ++i)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);
      Tr.SetIntPoint(&ip);
      const real_t w = ip.weight * Tr.Weight();
      c_force.Eval(f, Tr, ip);

      EvalFields(el, Tr, elsol, elrate, p, phi, dphidt);
      const real_t rho = fluid.Rho(phi, grad_phi, Gij);
      const real_t drho = fluid.RhoDeriv(phi, grad_phi, Gij);
      real_t mu = fluid.Mu(phi, grad_phi, Gij);

      // Strong momentum residual (no viscous term)
      grad_u.Mult(u, acc);
      acc += dudt;
      acc -= f;
      add(rho, acc, 1.0, grad_p, res_m);

      GetTau(tau_m, tau_c, tau_ls, rho, mu);
      mu += GetKdc();

      // Momentum - velocity: acceleration and convection (Picard)
      AddMult_a_ABt(w*rho, shu, shu, mat_wu);
      AddMult_a_ABt(w*dt*rho, shu, ugshu, mat_wu);

      // Momentum - velocity: SUPG, with d(up)/du = -tau_m rho (v + dt u.grad v)
      dup = shu;
      dup.Add(dt, ugshu);
      AddMult_a_ABt(w*tau_m*rho*rho, ugshu, dup, mat_wu);

      // Momentum - velocity: viscous stress and grad-div stabilisation
      AddStrainMatrix(w*dt*mu, dshu, mat_wu);
      AddMult_a_VVt(w*dt*tau_c, div_shu, mat_wu);

      // Momentum - pressure: Galerkin and SUPG
      AddMult_a_VWt(-w*dt, div_shu, sh_p, mat_wp);
      AddMult_a_ABt(w*dt*tau_m*rho, ugshu, shg_p, mat_wp);

      // Momentum - level set: density variation in the Galerkin terms
      shu.Mult(acc, acc_shu);
      AddMult_a_VWt(w*dt*drho, acc_shu, sh_phi, mat_wphi);

      // Continuity - velocity
      AddMult_a_VWt(-w*dt, sh_p, div_shu, mat_qu);

      // Level set - level set: Galerkin and SUPG
      // d(res_ls)/d(rate) = sh_phi + dt u.grad sh_phi
      add(sh_phi, tau_ls, ushg_phi, test_phi);
      AddMult_a_VWt(w, test_phi, sh_phi, mat_vphi);
      AddMult_a_VWt(w*dt, test_phi, ushg_phi, mat_vphi);

      // Level set - velocity: Galerkin and SUPG
      const real_t res_ls = dphidt + u*grad_phi;
      shu.Mult(grad_phi, gphi_shu);
      AddMult_a_VWt(w*dt, test_phi, gphi_shu, mat_vu);
      AddMult_a_ABt(w*dt*tau_ls*res_ls, shg_phi, shu, mat_vu);
   }
}

// Constructor
WeakBCIntegrator::WeakBCIntegrator(VectorCoefficient &sol_u,
                                   const FluidProperties &fluid_)
   : c_sol_u(sol_u), fluid(fluid_), dim(sol_u.GetVDim())
{
   Gij.SetSize(dim);
   u.SetSize(dim);
   g.SetSize(dim);
   nor.SetSize(dim);
   grad_phi.SetSize(dim);
   traction.SetSize(dim);
   eps_n.SetSize(dim);
}

// Compute the shape functions and the fields at the face point
void WeakBCIntegrator::EvalFields(const Array<const FiniteElement *> &el,
                                  FaceElementTransformations &Tr,
                                  const Array<const Vector *> &elsol,
                                  real_t &mu, real_t &tau_b)
{
   const int dof_u = el[0]->GetDof();
   const int dof_phi = el[2]->GetDof();
   ElementTransformation &Tr1 = *Tr.Elem1;

   MultAtB(Tr1.InverseJacobian(), Tr1.InverseJacobian(), Gij);
   CalcOrtho(Tr.Jacobian(), nor);
   nor /= nor.Norml2();

   // Velocity and eps(v) n of the shape functions
   shu.SetSize(dof_u, dim);
   dshu.SetSize(dof_u, dim, dim);
   epsn_shu.SetSize(dof_u, dim);
   el[0]->CalcPhysVShape(Tr1, shu);
   el[0]->CalcPhysDVShape(Tr1, dshu);
   shu.MultTranspose(*elsol[0], u);

   epsn_shu = 0.0;
   for (int a = 0; a < dof_u; a++)
   {
      for (int j = 0; j < dim; j++)
      {
         for (int i = 0; i < dim; i++)
         {
            epsn_shu(a,i) += 0.5*(dshu(a,i,j) + dshu(a,j,i))*nor(j);
         }
      }
   }

   // Level set
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);
   el[2]->CalcPhysShape(Tr1, sh_phi);
   const real_t phi = sh_phi*(*elsol[2]);
   el[2]->CalcPhysDShape(Tr1, shg_phi);
   shg_phi.MultTranspose(*elsol[2], grad_phi);

   mu = fluid.Mu(phi, grad_phi, Gij);

   // Penalty: Cb mu / h_n with h_n the element size normal to the face
   real_t nGn = 0.0;
   for (int j = 0; j < dim; j++)
   {
      for (int i = 0; i < dim; i++)
      {
         nGn += Gij(i,j)*nor(i)*nor(j);
      }
   }
   tau_b = Cb*mu*sqrt(nGn);
}

// Assemble the boundary residual vectors
void WeakBCIntegrator::AssembleFaceVector(
   const Array<const FiniteElement *> &el1,
   const Array<const FiniteElement *> &el2,
   FaceElementTransformations &Tr,
   const Array<const Vector *> &elsol,
   const Array<const Vector *> &elrate,
   const Array<Vector *> &elvec)
{
   elvec[0]->SetSize(el1[0]->GetDof());
   elvec[1]->SetSize(el1[1]->GetDof());
   elvec[2]->SetSize(el1[2]->GetDof());
   *elvec[0] = 0.0;
   *elvec[1] = 0.0;
   *elvec[2] = 0.0;

   const IntegrationRule &ir = GetRule(Tr.GetGeometryType(),
                                       el1[0]->GetOrder(), use_split_rule);

   real_t mu, tau_b;
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);
      Tr.SetAllIntPoints(&ip);
      const real_t w = ip.weight * Tr.Weight();

      EvalFields(el1, Tr, elsol, mu, tau_b);
      c_sol_u.Eval(g, *Tr.Elem1, Tr.GetElement1IntPoint());

      // Velocity mismatch u - g
      g -= u;
      g.Neg();

      // Consistency and penalty
      epsn_shu.MultTranspose(*elsol[0], eps_n);
      add(-2*mu, eps_n, tau_b, g, traction);
      shu.AddMult_a(w, traction, *elvec[0]);

      // Symmetry (adjoint consistency)
      epsn_shu.AddMult_a(-2*mu*w, g, *elvec[0]);
   }
}

// Assemble the boundary gradient matrices
void WeakBCIntegrator::AssembleFaceGrad(
   const Array<const FiniteElement *> &el1,
   const Array<const FiniteElement *> &el2,
   FaceElementTransformations &Tr,
   const Array<const Vector *> &elsol,
   const Array<const Vector *> &elrate,
   const Array2D<DenseMatrix *> &elmats)
{
   for (int i = 0; i < 3; i++)
   {
      for (int j = 0; j < 3; j++)
      {
         elmats(i,j)->SetSize(el1[i]->GetDof(), el1[j]->GetDof());
         *elmats(i,j) = 0.0;
      }
   }
   DenseMatrix &mat_wu = *elmats(0,0);

   const IntegrationRule &ir = GetRule(Tr.GetGeometryType(),
                                       el1[0]->GetOrder(), use_split_rule);

   real_t mu, tau_b;
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);
      Tr.SetAllIntPoints(&ip);
      const real_t w = ip.weight * Tr.Weight();

      EvalFields(el1, Tr, elsol, mu, tau_b);

      // Penalty, consistency and symmetry terms
      AddMult_a_ABt(w*dt*tau_b, shu, shu, mat_wu);
      AddMult_a_ABt(-2*mu*w*dt, shu, epsn_shu, mat_wu);
      AddMult_a_ABt(-2*mu*w*dt, epsn_shu, shu, mat_wu);
   }
}

// Evaluate the Schur complement scaling
real_t SchurScaleCoefficient::Eval(ElementTransformation &T,
                                   const IntegrationPoint &ip)
{
   const int dim = T.GetSpaceDim();
   Gij.SetSize(dim);
   grad_phi.SetSize(dim);
   MultAtB(T.InverseJacobian(), T.InverseJacobian(), Gij);

   const real_t phi_val = phi.GetValue(T, ip);
   phi.GetGradient(T, grad_phi);
   const real_t mu = fluid.Mu(phi_val, grad_phi, Gij);
   const real_t dt = integ.GetTimeStep();

   if (type == Type::STOKES)
   {
      return dt/mu;
   }
   const real_t rho = fluid.Rho(phi_val, grad_phi, Gij);
   const real_t h2 = dim/Gij.Trace();
   return dt/(mu + rho*h2/dt);
}

// Wrap the SparseMatrix in a HypreParMatrix and set up the hypre solver
void SerialHypreSolver::SetOperator(const Operator &op)
{
   const SparseMatrix *A = dynamic_cast<const SparseMatrix *>(&op);
   MFEM_VERIFY(A, "SerialHypreSolver needs a SparseMatrix");
   height = width = A->Height();
   row_starts[0] = 0;
   row_starts[1] = A->Height();
   std::unique_ptr<HypreParMatrix> new_mat(
      new HypreParMatrix(MPI_COMM_SELF, A->Height(), row_starts,
                         const_cast<SparseMatrix *>(A)));
   solver->SetOperator(*new_mat);
   mat = std::move(new_mat);
}

// Constructor
SaddlePointLUPreconditioner::SaddlePointLUPreconditioner(
   const Array<int> &offsets_)
   : Solver(offsets_.Last()), ops(2, 2)
{
   MFEM_VERIFY(offsets_.Size() == 3, "Wrong number of offsets");
   ops = static_cast<Operator *>(NULL);
   offsets.MakeRef(offsets_);
   tmp0.SetSize(offsets[1] - offsets[0]);
   tmp1.SetSize(offsets[2] - offsets[1]);
}

// Set a block of the LU decomposition
void SaddlePointLUPreconditioner::SetBlock(int iRow, int iCol, Operator *op)
{
   MFEM_VERIFY(offsets[iRow+1] - offsets[iRow] == op->NumRows() &&
               offsets[iCol+1] - offsets[iCol] == op->NumCols(),
               "incompatible Operator dimensions");
   ops(iRow, iCol) = op;
}

// Apply the LU decomposition
void SaddlePointLUPreconditioner::Mult(const Vector &x, Vector &y) const
{
   MFEM_ASSERT(x.Size() == width, "incorrect input Vector size");
   MFEM_ASSERT(y.Size() == height, "incorrect output Vector size");

   sol.Update(y.GetData(), offsets);
   rhs.Update(x.GetData(), offsets);

   y = 0.0;
   ops(0,0)->Mult(rhs.GetBlock(0), sol.GetBlock(0)); // u = K^-1 f

   tmp1 = rhs.GetBlock(1);
   tmp1.Neg();
   ops(1,0)->AddMult(sol.GetBlock(0), tmp1);         // tmp = -g + Du
   ops(1,1)->Mult(tmp1, sol.GetBlock(1));            // p = S^{-1} (-g + Du)

   ops(0,1)->Mult(sol.GetBlock(1), tmp0);
   ops(0,0)->AddMult(tmp0, sol.GetBlock(0), -1.0);   // u = u - K^-1 G p
}

// Offsets of the velocity and pressure blocks out of the three block offsets
static Array<int> VelocityPressureOffsets(const Array<int> &offsets)
{
   MFEM_VERIFY(offsets.Size() == 4, "Wrong number of offsets");
   Array<int> up_offsets(3);
   for (int i = 0; i < 3; i++) { up_offsets[i] = offsets[i]; }
   return up_offsets;
}

// Constructor
JacobianPreconditioner::JacobianPreconditioner(const Array<int> &offsets_,
                                               Solver *mom_pc_,
                                               Solver *ls_pc_,
                                               FiniteElementSpace &p_space,
                                               Coefficient &schur_scale)
   : Solver(offsets_.Last()),
     offsets(offsets_),
     up_offsets(VelocityPressureOffsets(offsets_)),
     mom_pc(mom_pc_), ls_pc(ls_pc_),
     schur_form(&p_space),
     saddle_pc(up_offsets)
{
   schur_form.AddDomainIntegrator(new MassIntegrator(schur_scale));

   schur_solver.iterative_mode = false;
   schur_solver.SetRelTol(1e-4);
   schur_solver.SetMaxIter(100);
   schur_solver.SetPrintLevel(-1);
   schur_solver.SetPreconditioner(schur_smoother);
}

// Set up the preconditioners for the Jacobian blocks
void JacobianPreconditioner::SetOperator(const Operator &op)
{
   BlockOperator &J = const_cast<BlockOperator &>(
                         dynamic_cast<const BlockOperator &>(op));

   mom_pc->SetOperator(J.GetBlock(0,0));
   ls_pc->SetOperator(J.GetBlock(2,2));

   schur_form.Update();
   schur_form.Assemble();
   schur_form.Finalize();
   schur_smoother.SetOperator(schur_form.SpMat());
   schur_solver.SetOperator(schur_form.SpMat());

   saddle_pc.SetBlock(0, 0, mom_pc.get());
   saddle_pc.SetBlock(0, 1, &J.GetBlock(0,1));
   saddle_pc.SetBlock(1, 0, &J.GetBlock(1,0));
   saddle_pc.SetBlock(1, 1, &schur_solver);

   J20 = &J.GetBlock(2,0);
   J21 = &J.GetBlock(2,1);
}

// Apply the block lower triangular preconditioner
void JacobianPreconditioner::Mult(const Vector &x, Vector &y) const
{
   // Velocity and pressure
   const Vector x_up(const_cast<real_t *>(x.GetData()), offsets[2]);
   Vector y_up(y.GetData(), offsets[2]);
   saddle_pc.Mult(x_up, y_up);

   // Level set, with the coupling to velocity and pressure
   const int n_ls = offsets[3] - offsets[2];
   const Vector y_u(y.GetData() + offsets[0], offsets[1] - offsets[0]);
   const Vector y_p(y.GetData() + offsets[1], offsets[2] - offsets[1]);
   Vector y_ls(y.GetData() + offsets[2], n_ls);

   rhs_ls.SetSize(n_ls);
   rhs_ls = Vector(const_cast<real_t *>(x.GetData()) + offsets[2], n_ls);
   J20->AddMult(y_u, rhs_ls, -1.0);
   J21->AddMult(y_p, rhs_ls, -1.0);
   ls_pc->Mult(rhs_ls, y_ls);
}

} // namespace RBVMS_HDiv
