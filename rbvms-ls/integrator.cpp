// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

#include "integrator.hpp"
#include "dist_solver.hpp"
#ifdef MFEM_USE_CEED
#include "qf_rbvms_ls_ceed.h"
#endif

using namespace mfem;
using namespace RBVMS;


real_t rho0 = 1.20;    // @ 20C
real_t rho1 = 998.2;   // @ 20C

real_t mu0 = 1.82e-5;  // @ 20C
real_t mu1 = 1.00e-3;  // @ 20C

// Compute density
real_t GetRho(real_t &phi, Vector &grad_phi, DenseMatrix &Gij)
{
   return rho0 + (rho1-rho0)*Heaviside::step(phi, grad_phi, Gij);
}

// Compute density
real_t GetMu(real_t &phi, Vector &grad_phi, DenseMatrix &Gij)
{
   return mu0 + (mu1-mu0)*Heaviside::step(phi, grad_phi, Gij);
}

// Compute density gradient
real_t GetRhoGrad(real_t &phi, Vector &grad_phi, DenseMatrix &Gij)
{
   return  (rho1-rho0)*Heaviside::dirac(phi, grad_phi, Gij);
}




// Constructor
IncNavStoIntegrator::IncNavStoIntegrator(VectorCoefficient &force,
                                         VectorCoefficient &sol_u,
                                         Coefficient &sol_phi,
                                         Coefficient &suction,
                                         Coefficient &blowing)
   : c_force(force), c_sol_u(sol_u), c_sol_phi(sol_phi),
     c_suction(suction), c_blowing(blowing)
{
   dim = force.GetVDim();
   u.SetSize(dim);
   dudt.SetSize(dim);
   f.SetSize(dim);
   res_m.SetSize(dim);
   up.SetSize(dim);
   traction.SetSize(dim);
   grad_u.SetSize(dim);
   hess_u.SetSize(dim, (dim*(dim+1))/2);
   grad_p.SetSize(dim);
   grad_phi.SetSize(dim);
   Gij.SetSize(dim);
   nor.SetSize(dim);
   hn.SetSize(dim);
   hmap.SetSize(dim,dim);

   if (dim == 2)
   {
      hmap(0,0) = 0;
      hmap(0,1) =  hmap(1,0) =  1;
      hmap(1,1) = 2;
   }
   else if (dim == 3)
   {
      hmap(0,0) = 0;
      hmap(0,1) = hmap(1,0) = 1;
      hmap(0,2) = hmap(2,0) = 2;
      hmap(1,1) = 3;
      hmap(1,2) = hmap(2,1) = 4;
      hmap(2,2) = 5;
   }
   else
   {
      mfem_error("Only implemented for 2D and 3D");
   }
}

// Compute RBVMS stabilisation parameters
void IncNavStoIntegrator::GetTau(real_t &tau_m, real_t &tau_c,
                                 real_t &tau_ls, real_t &cfl2,
                                 real_t& rho, real_t &mu, Vector &u_,
                                 DenseMatrix &Gij_)
{
   /*   std::cout<<"rho = "<<rho<<std::endl;
      std::cout<<"mu = "<<mu<<std::endl;
      std::cout<<"u = ";  u_.Print();
      std::cout<<"u = ";  u.Print();
      std::cout<<"Gij = ";  Gij_.Print();
      std::cout<<"Gij = ";  Gij.Print();

      std::cout<<"Ct = "<<Ct<<std::endl;
      std::cout<<"Cd = "<<Cd<<std::endl;
      std::cout<<"dim = "<<dim<<std::endl;

      std::cout<<"dt= "<<dt<<std::endl;*/



   // Temporal part
   tau_m = Ct/(dt*dt);

   // Convective part
   tau_ls = 0.0;
   for (int j = 0; j < dim; j++)
   {
      real_t uj = u_[j];
      for (int i = 0; i < dim; i++)
      {
         tau_ls += Gij_(i,j)*u_[i]*uj;
      }
   }
   cfl2 = tau_ls/tau_m;

   //  std::cout<<"cfl2= "<< cfl2<<std::endl;

   tau_ls += tau_m;
   tau_m = rho*rho*tau_ls;

   // Diffusive part
   real_t tmp = Cd*Cd*mu*mu;
   for (int j = 0; j < dim; j++)
   {
      for (int i = 0; i < dim; i++)
      {
         tau_m  += tmp*Gij_(i,j)*Gij_(i,j);
      }
   }

   // Momentum stabilisation parameter
   tau_m = 1.0/sqrt(tau_m);

   // Continuity stabilisation parameter
   tau_c = 1.0/(tau_m*Gij.Trace());

   // Levelset stabilisation parameter
   tau_ls = 1.0/(tau_ls);
}

// Compute Weak Dirichlet stabilisation parameters
void IncNavStoIntegrator::GetTauB(real_t &tau_b, real_t &tau_n,
                                  real_t &mu, Vector &u_,
                                  Vector &nor_,
                                  DenseMatrix &Gij_)
{
   real_t ho1 = 0.0;
   for (int j = 0; j < dim; j++)
   {
      real_t nj = nor_[j];
      for (int i = 0; i < dim; i++)
      {
         ho1 += Gij_(i,j)*nor_[i]*nj;
      }
   }

   tau_b = Cb*mu*sqrt(ho1);
   tau_n = Cn;
}

// Compute discontinuity capturing parameters
real_t IncNavStoIntegrator::GetKdc(Vector &res,
                                   DenseMatrix &grad_u_,
                                   DenseMatrix &Gij_)
{
   real_t h = 1.0/sqrt(Gij_.Trace()/Gij_.Width());
   return kdc0*h*h*grad_u_.FNorm() +
          kdc1*h*res.Norml2()/fmax(grad_u_.FNorm(), Heaviside::epsilon);
}


// Assemble the element energy
void IncNavStoIntegrator::AssembleElementEnergy(
   const Array<const FiniteElement *>&el,
   ElementTransformation &Tr,
   const Array<const Vector *> &elsol,
   Vector &energy)
{
   if (el.Size() != 3)
   {
      mfem_error("IncNavStoIntegrator::AssembleElementVector"
                 " has finite element space of incorrect block number");
   }

   int dof_u = el[0]->GetDof();
   int dof_p = el[1]->GetDof();
   int dof_phi = el[2]->GetDof();

   int spaceDim = Tr.GetSpaceDim();
   //bool hess = false;//(el[0]->GetDerivType() == (int) FiniteElement::HESS);
   if (dim != spaceDim)
   {
      mfem_error("IncNavStoIntegrator::AssembleElementVector"
                 " is not defined on manifold meshes");
   }

   energy.SetSize(3);
   energy = 0.0;

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);

   sh_u.SetSize(dof_u);
   shg_u.SetSize(dof_u, dim);
   ushg_u.SetSize(dof_u);
   shh_u.SetSize(dof_u, (dim*(dim+1))/2);
   sh_p.SetSize(dof_p);
   shg_p.SetSize(dof_p, dim);
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);
   ushg_phi.SetSize(dof_u);

   int intorder = 2*el[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(el[0]->GetGeomType(), intorder);
   //real_t tau_m, tau_c, tau_ls, cfl2;

   for (int i = 0; i < ir.GetNPoints(); ++i)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);
      Tr.SetIntPoint(&ip);
      real_t w = ip.weight * Tr.Weight();
      MultAtB(Tr.InverseJacobian(),Tr.InverseJacobian(),Gij);

      c_force.Eval(f, Tr, ip);

      // Compute shape and interpolate
      el[0]->CalcPhysShape(Tr, sh_u);
      elf_u.MultTranspose(sh_u, u);
      elf_du.MultTranspose(sh_u, dudt);

      el[0]->CalcPhysDShape(Tr, shg_u);
      MultAtB(elf_u, shg_u, grad_u);

      el[1]->CalcPhysShape(Tr, sh_p);
      //real_t p = sh_p*(*elsol[1]);

      el[1]->CalcPhysDShape(Tr, shg_p);
      shg_p.MultTranspose(*elsol[1], grad_p);

      el[2]->CalcPhysShape(Tr, sh_phi);
      real_t phi = sh_phi*(*elsol[2]);

      el[2]->CalcPhysDShape(Tr, shg_phi);
      shg_phi.MultTranspose(*elsol[2], grad_phi);
      shg_phi.Mult(u, ushg_phi);

      real_t rho = GetRho(phi, grad_phi, Gij);
      real_t mu = GetMu(phi, grad_phi, Gij);

      Vector x;
      Tr.Transform(ip, x);

      // Compute strong residual
      energy[0] += (rho*(u*u)/2)*w;
      energy[1] -= rho*(x*f)*w;
      grad_u.Symmetrize();
      energy[2] += 2*mu*grad_u.FNorm2()*w;
   }
}

// Assemble the element interior residual vectors
void IncNavStoIntegrator::AssembleElementVector(
   const Array<const FiniteElement *> &el,
   ElementTransformation &Tr,
   const Array<const Vector *> &elsol,
   const Array<const Vector *> &elrate,
   const Array<Vector *> &elvec,
   real_t &elem_cfl)
{
   if (el.Size() != 3)
   {
      mfem_error("IncNavStoIntegrator::AssembleElementVector"
                 " has finite element space of incorrect block number");
   }

   int dof_u = el[0]->GetDof();
   int dof_p = el[1]->GetDof();
   int dof_phi = el[2]->GetDof();

   int spaceDim = Tr.GetSpaceDim();
   bool hess = false;//(el[0]->GetDerivType() == (int) FiniteElement::HESS);
   if (dim != spaceDim)
   {
      mfem_error("IncNavStoIntegrator::AssembleElementVector"
                 " is not defined on manifold meshes");
   }
   elvec[0]->SetSize(dof_u*dim);
   elvec[1]->SetSize(dof_p);
   elvec[2]->SetSize(dof_phi);

   *elvec[0] = 0.0;
   *elvec[1] = 0.0;
   *elvec[2] = 0.0;

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elf_du.UseExternalData(elrate[0]->GetData(), dof_u, dim);
   elv_u.UseExternalData(elvec[0]->GetData(), dof_u, dim);

   sh_u.SetSize(dof_u);
   shg_u.SetSize(dof_u, dim);
   ushg_u.SetSize(dof_u);
   shh_u.SetSize(dof_u, (dim*(dim+1))/2);
   sh_p.SetSize(dof_p);
   shg_p.SetSize(dof_p, dim);
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);
   ushg_phi.SetSize(dof_u);

   int intorder = 2*el[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(el[0]->GetGeomType(), intorder);
   real_t tau_m, tau_c, tau_ls, cfl2;
   elem_cfl = 0.0;


   for (int i = 0; i < ir.GetNPoints(); ++i)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);
      Tr.SetIntPoint(&ip);
      real_t w = ip.weight * Tr.Weight();
      MultAtB(Tr.InverseJacobian(),Tr.InverseJacobian(),Gij);
      c_force.Eval(f, Tr, ip);

      // Compute shape and interpolate
      el[0]->CalcPhysShape(Tr, sh_u);
      elf_u.MultTranspose(sh_u, u);
      elf_du.MultTranspose(sh_u, dudt);

      el[0]->CalcPhysDShape(Tr, shg_u);
      shg_u.Mult(u, ushg_u);

      el[1]->CalcPhysShape(Tr, sh_p);
      real_t p = sh_p*(*elsol[1]);

      el[1]->CalcPhysDShape(Tr, shg_p);
      shg_p.MultTranspose(*elsol[1], grad_p);

      el[2]->CalcPhysShape(Tr, sh_phi);
      real_t phi = sh_phi*(*elsol[2]);
      real_t dphidt = sh_phi*(*elrate[2]);

      el[2]->CalcPhysDShape(Tr, shg_phi);
      shg_phi.MultTranspose(*elsol[2], grad_phi);
      shg_phi.Mult(u, ushg_phi);

      real_t rho = GetRho(phi, grad_phi, Gij);
      real_t mu = GetMu(phi, grad_phi, Gij);

      // Compute strong residual
      MultAtB(elf_u, shg_u, grad_u);
      grad_u.Mult(u,res_m);   // Add convection
      res_m += dudt;          // Add acceleration
      res_m -= f;             // Subtract force
      res_m *= rho;
      res_m += grad_p;        // Add pressure

      if (hess)               // Add diffusion
      {
         el[0]->CalcPhysHessian(Tr,shh_u);
         MultAtB(elf_u, shh_u, hess_u);
         for (int ii = 0; ii < dim; ++ii)
         {
            for (int jj = 0; jj < dim; ++jj)
            {
               res_m[jj] -= mu*(hess_u(jj,hmap(ii,ii)) +
                                hess_u(ii,hmap(jj,ii)));
            }
         }
      }
      else                   // No diffusion in strong residual
      {
         shh_u = 0.0;
         hess_u = 0.0;
      }
      real_t res_c = grad_u.Trace();

      // Compute stability params
      // std::cout<<"rho = "<<rho<<std::endl;
      // std::cout<<"mu = "<<mu<<std::endl;
      // std::cout<<"u = ";  u.Print();
      // std::cout<<"Gij = ";  Gij.Print();

      GetTau(tau_m, tau_c, tau_ls, cfl2, rho, mu, u, Gij);
      elem_cfl = fmax(elem_cfl, cfl2);

      // Small scale reconstruction
      up.Set(-tau_m,res_m);
      // std::cout<<"tau_m = "<<tau_m<<std::endl;
      // std::cout<<"res_m = "; res_m.Print();
      //std::cout<<"up = "; up.Print();
      //  u += up;
      p -= tau_c*res_c;

      mu += GetKdc(res_m, grad_u, Gij);

      // Compute momentum weak residual
      grad_u.Mult(u,res_m);                       // Add convection (incl cross)
      res_m += dudt;                              // Add acceleration
      res_m -= f;                                 // Add force
      AddMult_a_VWt(w*rho, sh_u, res_m, elv_u);   // Add force + acc term to rhs

      flux.Diag(-p, dim);                         // Add pressure
      grad_u.Symmetrize();                        // Grad to strain
      flux.Add(2*mu,grad_u);                      // Add stress to flux
      AddMult_a_VWt(-rho, up, u, flux);           // Add SUPG to flux (incl rey)
      AddMult_a_ABt(w, shg_u, flux, elv_u);       // Add flux term to rhs

      // Compute continuity weak residual
      elvec[1]->Add(-w*res_c, sh_p);              // Add Galerkin term
      shg_p.Mult(up, sh_p);                       // PSPG help term
      elvec[1]->Add(w, sh_p);                     // Add PSPG term

      // Compute convection weak residual
      real_t res_ls = dphidt + u*grad_phi;
      elvec[2]->Add(w*res_ls, sh_phi);            // Add Galerkin term
      elvec[2]->Add(w*res_ls*tau_ls, ushg_phi);   // Add SUPG term
   }
   //elvec[0]->Print(std::cout,999);
   //elvec[1]->Print(std::cout,999);
   //elvec[2]->Print(std::cout,999);
   elem_cfl = sqrt(elem_cfl);
}

// Assemble the element interior gradient matrices
void IncNavStoIntegrator::AssembleElementGrad(
   const Array<const FiniteElement*> &el,
   ElementTransformation &Tr,
   const Array<const Vector *> &elsol,
   const Array<const Vector *> &elrate,
   const Array2D<DenseMatrix *> &elmats)
{
   int dof_u = el[0]->GetDof();
   int dof_p = el[1]->GetDof();
   int dof_phi = el[2]->GetDof();

   bool hess = false;// = (el[0]->GetDerivType() == (int) FiniteElement::HESS);

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elf_du.UseExternalData(elrate[0]->GetData(), dof_u, dim);

   DenseMatrix &mat_wu = *elmats(0,0);
   DenseMatrix &mat_wp = *elmats(0,1);
   DenseMatrix &mat_wphi = *elmats(0,2);

   DenseMatrix &mat_qu = *elmats(1,0);
   DenseMatrix &mat_qp = *elmats(1,1);
   DenseMatrix &mat_qphi = *elmats(1,2);

   DenseMatrix &mat_vu = *elmats(2,0);
   DenseMatrix &mat_vp = *elmats(2,1);
   DenseMatrix &mat_vphi = *elmats(2,2);

   mat_wu.SetSize(dof_u*dim, dof_u*dim);
   mat_wp.SetSize(dof_u*dim, dof_p);
   mat_wphi.SetSize(dof_u*dim, dof_phi);

   mat_qu.SetSize(dof_p, dof_u*dim);
   mat_qp.SetSize(dof_p, dof_p);
   mat_qphi.SetSize(dof_p, dof_phi);

   mat_vu.SetSize(dof_p, dof_u*dim);
   mat_vp.SetSize(dof_p, dof_p);
   mat_vphi.SetSize(dof_p, dof_phi);

   mat_wu = 0.0;
   mat_wp = 0.0;
   mat_wphi = 0.0;

   mat_qu = 0.0;
   mat_qp = 0.0;
   mat_qphi = 0.0;

   mat_vu = 0.0;
   mat_vp = 0.0;
   mat_vphi = 0.0;

   DenseMatrix mat_wu1(dof_u, dof_u);
   mat_wu1 = 0.0;
   DenseMatrix mat_wp1[dim], mat_qu1[dim], mat_up[dim], mat_wphi1[dim];
   DenseMatrix mat_vu1[dim];

   for (int i_dim = 0; i_dim < dim; ++i_dim)
   {
      mat_wp1[i_dim].SetSize(dof_u,dof_p);
      mat_qu1[i_dim].SetSize(dof_p,dof_u);
      mat_up[i_dim].SetSize(dof_u,dof_p);
      mat_wphi1[i_dim].SetSize(dof_u,dof_phi);
      mat_vu1[i_dim].SetSize(dof_phi,dof_u);
      mat_wp1[i_dim] = 0.0;
      mat_qu1[i_dim] = 0.0;
      mat_up[i_dim] = 0.0;
      mat_wphi1[i_dim] = 0.0;
      mat_vu1[i_dim] = 0.0;
   }

   int dim2 = (dim*(dim+1))/2;
   DenseMatrix  mat_uu[dim*dim];
   for (int i_dim = 0; i_dim < dim2; ++i_dim)
   {
      mat_uu[i_dim].SetSize(dof_u,dof_u);
      mat_uu[i_dim] = 0.0;
   }

   Vector vec_u1(NULL,dof_u), vec_u2(NULL,dof_u), vec_p(NULL,dof_p);

   sh_u.SetSize(dof_u);
   shg_u.SetSize(dof_u, dim);
   ushg_u.SetSize(dof_u);
   dupdu.SetSize(dof_u);
   sh_p.SetSize(dof_p);
   shg_p.SetSize(dof_p, dim);
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);
   ushg_phi.SetSize(dof_u);

   DenseMatrix shg_uT(dim, dof_u);

   int intorder = 2*el[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(el[0]->GetGeomType(), intorder);
   real_t tau_m, tau_c, tau_ls, cfl2;

   for (int i = 0; i < ir.GetNPoints(); ++i)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);
      Tr.SetIntPoint(&ip);
      real_t w = ip.weight * Tr.Weight();
      MultAtB(Tr.InverseJacobian(),Tr.InverseJacobian(),Gij);

      el[0]->CalcPhysShape(Tr, sh_u);
      elf_u.MultTranspose(sh_u, u);
      elf_du.MultTranspose(sh_u, dudt);

      el[0]->CalcPhysDShape(Tr, shg_u);
      MultAtB(elf_u, shg_u, grad_u);
      shg_u.Mult(u, ushg_u);

      el[1]->CalcPhysShape(Tr, sh_p);
      //real_t p = sh_p*(*elsol[1]);

      el[1]->CalcPhysDShape(Tr, shg_p);
      shg_p.MultTranspose(*elsol[1], grad_p);

      el[2]->CalcPhysShape(Tr, sh_phi);
      real_t phi = sh_phi*(*elsol[2]);
      real_t dphidt = sh_phi*(*elrate[2]);

      el[2]->CalcPhysDShape(Tr, shg_phi);
      shg_phi.MultTranspose(*elsol[2], grad_phi);
      shg_phi.Mult(u, ushg_phi);

      real_t rho = GetRho(phi, grad_phi, Gij);
      real_t mu = GetMu(phi, grad_phi, Gij);
      real_t drho = GetRhoGrad(phi, grad_phi, Gij);

      // Compute strong residual
      grad_u.Mult(u,res_m);   // Add convection
      res_m += dudt;          // Add acceleration
      res_m -= f;             // Subtract force
      res_m *= rho;
      res_m += grad_p;        // Add pressure

      /////
      Vector bla(dim);
      grad_u.Mult(u,bla);   // Add convection
      bla += dudt;          // Add acceleration
      bla -= f;             // Subtract force

      if (hess)               // Add diffusion
      {
         el[0]->CalcPhysHessian(Tr,shh_u);
         MultAtB(elf_u, shh_u, hess_u);
         for (int ii = 0; ii < dim; ++ii)
         {
            for (int jj = 0; jj < dim; ++jj)
            {
               res_m[jj] -= mu*(hess_u(jj,hmap(ii,ii)) +
                                hess_u(ii,hmap(jj,ii)));
            }
         }
      }
      else                   // No diffusion in strong residual
      {
         shh_u = 0.0;
         hess_u = 0.0;
      }

      // Compute stability params
      GetTau(tau_m, tau_c, tau_ls, cfl2, rho, mu, u, Gij);

      mu += GetKdc(res_m, grad_u, Gij);

      // Small scale reconstruction
      up.Set(-tau_m,res_m);
      // u += up;

      // Compute small scale jacobian
      for (int j_u = 0; j_u < dof_u; ++j_u)
      {
         dupdu(j_u) = -tau_m*rho*(sh_u(j_u) + ushg_u(j_u)*dt);
      }
      //shg_u.Mult(u, ushg_u);

      // Recompute convective gradient
      MultAtB(elf_u, shg_u, grad_u);
      shg_uT.Transpose(shg_u);

      // Level - set - Block diagonal level-set block (v,phi)

      //   real_t res_ls = dphidt + u*grad_phi;
      //   elvec[2]->Add(w*res_ls, sh_phi);            // Add Galerkin term
      //   elvec[2]->Add(w*res_ls*tau_ls, ushg_phi);   // Add SUPG term

      // Galerkin terms
      AddMult_a_VVt(w, sh_phi, mat_vphi);
      AddMult_a_VWt(dt*w, sh_phi, ushg_phi, mat_vphi);

      // SUPG terms
      AddMult_a_VWt(w*tau_ls, ushg_phi, sh_phi, mat_vphi);
      AddMult_a_VVt(dt*w*tau_ls, ushg_phi, mat_vphi);

      real_t res_ls = dphidt + u*grad_phi;

      Vector col(dof_phi);
      for (int i_dim = 0; i_dim < dim; ++i_dim)
      {
         real_t tmp = dt*w*grad_phi(i_dim);
         // AddMult_a_VWt(tmp,        sh_phi,   sh_u, mat_vu1[i_dim]);
         //AddMult_a_VWt(tmp*tau_ls, ushg_phi, sh_u, mat_vu1[i_dim]);
         AddMult_a_VWt(tmp,        sh_u,sh_phi,    mat_vu1[i_dim]);
         AddMult_a_VWt(tmp*tau_ls, sh_u,ushg_phi,  mat_vu1[i_dim]);

         shg_phi.GetColumn(i_dim,col);
         //   AddMult_a_VWt(dt*w*tau_ls*res_ls, col, sh_u, mat_vu1[i_dim]);
         AddMult_a_VWt(dt*w*tau_ls*res_ls, sh_u, col,  mat_vu1[i_dim]);
      }

      // Cross term Momentem Galerkin wrt phi
      for (int i_dim = 0; i_dim < dim; ++i_dim)
      {
         AddMult_a_VVt(drho*dt*w*bla[i_dim], sh_u, mat_wphi1[i_dim]);
      }

      // Momentum - Block diagonal Velocity block (w,u)
      // Acceleration term
      AddMult_a_VVt(rho*w, sh_u, mat_wu1);

      // Convection terms
      AddMult_a_VWt(dt*rho*w, sh_u, ushg_u, mat_wu1);
      AddMult_a_VWt(-rho*w, ushg_u, dupdu, mat_wu1);

      // Diffusion term
      AddMult_a_AAt(w*mu*dt, shg_u, mat_wu1);

      // Continuity - Pressure block (q,p)
      AddMult_a_AAt(-w*tau_m, shg_p, mat_qp);

      // Off diagional block terms
      int ii = 0;
      for (int i_dim = 0; i_dim < dim; ++i_dim)
      {
         // Getting columns for outer product
         shg_p.GetColumnReference(i_dim, vec_p);
         shg_u.GetColumnReference(i_dim, vec_u1);

         // Momentum + Continuity Galerkin terms
         AddMult_a_VWt(-w, vec_u1, sh_p, mat_up[i_dim]);

         // Momentum - Pressure block (w,p)
         AddMult_a_VWt(tau_m * w, ushg_u, vec_p, mat_wp1[i_dim] );

         // Continuity - Velocity block (q,u)
         AddMult_a_VWt(w, vec_p, dupdu, mat_qu1[i_dim]);

         // Momentum - Velocity block (w,u)
         for (int j_dim = 0; j_dim < i_dim; ++j_dim)
         {
            shg_u.GetColumnReference(j_dim, vec_u2);
            AddMult_a_VWt(w*dt*(mu+tau_c), vec_u1, vec_u2, mat_uu[ii++]);
         }
         AddMult_a_VVt(w*dt*(mu+tau_c), vec_u1, mat_uu[ii++]);
      }
   }

   // Adding sub elements
   int ii = 0;
   for (int i_dim = 0; i_dim < dim; ++i_dim)
   {
      mat_wp1[i_dim] += mat_up[i_dim];
      mat_up[i_dim].Transpose();
      mat_up[i_dim] *= dt;
      mat_qu1[i_dim] += mat_up[i_dim];

      mat_wp.AddSubMatrix(i_dim * dof_u, 0, mat_wp1[i_dim]);
      mat_qu.AddSubMatrix(0, i_dim * dof_u, mat_qu1[i_dim]);
      mat_wu.AddSubMatrix(i_dim*dof_u, mat_wu1);
      for (int j_dim = 0; j_dim < i_dim; ++j_dim)
      {
         mat_wu.AddSubMatrix(i_dim * dof_u, j_dim * dof_u, mat_uu[ii]);
         mat_uu[ii].Transpose();
         mat_wu.AddSubMatrix(j_dim * dof_u, i_dim * dof_u, mat_uu[ii++]);
      }
      mat_wu.AddSubMatrix(i_dim * dof_u, i_dim * dof_u, mat_uu[ii++]);

      mat_wphi.AddSubMatrix(i_dim * dof_u, 0, mat_wphi1[i_dim]);

      mat_vu.AddSubMatrix(0, i_dim * dof_u, mat_vu1[i_dim]);
   }

}

// Assemble the outflow boundary residual vectors
void IncNavStoIntegrator
::AssembleOutflowVector(const Array<const FiniteElement *> &el1,
                        const Array<const FiniteElement *> &el2,
                        FaceElementTransformations &Tr,
                        const Array<const Vector *> &elsol,
                        const Array<const Vector *> &elrate,
                        const Array<Vector *> &elvec,
                        real_t &outflow,
                        bool suction)
{
   int dof_u = el1[0]->GetDof();
   int dof_p = el1[1]->GetDof();
   int dof_phi = el1[2]->GetDof();

   elvec[0]->SetSize(dof_u*dim);
   elvec[1]->SetSize(dof_p);
   elvec[2]->SetSize(dof_phi);

   *elvec[0] = 0.0;
   *elvec[1] = 0.0;
   *elvec[2] = 0.0;
   outflow = 0.0;

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elf_du.UseExternalData(elrate[0]->GetData(), dof_u, dim);
   elv_u.UseExternalData(elvec[0]->GetData(), dof_u, dim);

   sh_u.SetSize(dof_u);
   //Vector
   traction.SetSize(dim);
   int intorder = 2*el1[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), intorder);
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);

      // Set the integration point in the face and the neighboring element
      Tr.SetAllIntPoints(&ip);

      // Access the neighboring element's integration point
      const IntegrationPoint &eip = Tr.GetElement1IntPoint();

      CalcOrtho(Tr.Jacobian(), nor); // nor = n.da
      real_t w = ip.weight;          // No weight --> taken care of by nor
      // real_t hbc = c_hbc.Eval(Tr, ip);
      MultAtB(Tr.Elem1->InverseJacobian(),Tr.Elem1->InverseJacobian(),Gij);

      el1[0]->CalcPhysShape(*Tr.Elem1, sh_u);
      elf_u.MultTranspose(sh_u, u);
      elf_du.MultTranspose(sh_u, dudt);

      el1[2]->CalcPhysShape(*Tr.Elem1, sh_phi);
      real_t phi = sh_phi*(*elsol[2]);

      el1[2]->CalcPhysDShape(*Tr.Elem1, shg_phi);
      shg_phi.MultTranspose(*elsol[2], grad_phi);

      real_t rho = GetRho(phi, grad_phi, Gij);

      real_t un = u*nor;
      if (suction)
      {
         real_t suction_val = c_suction.Eval(*Tr.Elem1, eip);
         traction.Set(suction_val,nor);
         AddMult_a_VWt(w, sh_u, traction, elv_u);
         outflow += rho * un * w; // No weight --> taken care of by nor
      }

      if (un > 0.0) { continue; }

      c_sol_u.Eval(up, *Tr.Elem1, eip);
      up -= u;
      // up.Neg();


      AddMult_a_VWt(rho*w*un, sh_u, up, elv_u);
      //elvec[2]->Add(w*un*(phi0-phi), sh_p);
   }
}

// Assemble the outflow boundary gradient matrices
void IncNavStoIntegrator
::AssembleOutflowGrad(const Array<const FiniteElement *>&el1,
                      const Array<const FiniteElement *>&el2,
                      FaceElementTransformations &Tr,
                      const Array<const Vector *> &elsol,
                      const Array<const Vector *> &elrate,
                      const Array2D<DenseMatrix *> &elmats,
                      bool suction)
{
   int dof_u = el1[0]->GetDof();
   //int dof_p = el1[1]->GetDof();
   int dof_phi = el1[2]->GetDof();

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elf_du.UseExternalData(elrate[0]->GetData(), dof_u, dim);

   DenseMatrix &mat_wu = *elmats(0,0);

   mat_wu.SetSize(dof_u*dim, dof_u*dim);
   elmats(0,1)->SetSize(0,0);
   elmats(0,2)->SetSize(0,0);

   elmats(1,0)->SetSize(0,0);
   elmats(1,1)->SetSize(0,0);
   elmats(1,2)->SetSize(0,0);

   elmats(2,0)->SetSize(0,0);
   elmats(2,1)->SetSize(0,0);
   elmats(2,2)->SetSize(0,0);

   mat_wu = 0.0;

   sh_u.SetSize(dof_u);
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);

   int intorder = 2*el1[0]->GetOrder()+2;
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), intorder);

   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);

      // Set the integration point in the face and the neighboring element
      Tr.SetAllIntPoints(&ip);

      // Access the neighboring element's integration point
      // const IntegrationPoint &eip = Tr.GetElement1IntPoint();

      CalcOrtho(Tr.Jacobian(), nor); // nor = n.da
      real_t w = ip.weight;          // No weight --> taken care of by nor
      MultAtB(Tr.Elem1->InverseJacobian(),Tr.Elem1->InverseJacobian(),Gij);

      el1[0]->CalcPhysShape(*Tr.Elem1, sh_u);
      elf_u.MultTranspose(sh_u, u);
      elf_du.MultTranspose(sh_u, dudt);

      real_t un = u*nor;

      if (un > 0.0) { continue; }

      el1[2]->CalcPhysShape(*Tr.Elem1, sh_phi);
      real_t phi = sh_phi*(*elsol[2]);

      el1[2]->CalcPhysDShape(*Tr.Elem1, shg_phi);
      shg_phi.MultTranspose(*elsol[2], grad_phi);

      real_t rho = GetRho(phi, grad_phi, Gij);

      // Momentum - Velocity block (w,u)
      for (int j_u = 0; j_u < dof_u; ++j_u)
      {
         real_t tmp = -rho*sh_u(j_u)*un*w*dt;
         for (int dim_u = 0; dim_u < dim; ++dim_u)
         {
            for (int i_u = 0; i_u < dof_u; ++i_u)
            {
               mat_wu(i_u + dim_u*dof_u, j_u + dim_u*dof_u) += sh_u(i_u)*tmp;
            }
         }
      }

      // Jacobian due to the normal velocity
      /*   for (int dim_v = 0; dim_v < dim; ++dim_v)
         {
            real_t tmp0 = rho*nor(dim_v)*w*dt;
            for (int j_u = 0; j_u < dof_u; ++j_u)
            {
               real_t tmp1 = tmp0*sh_u(j_u);
               for (int dim_u = 0; dim_u < dim; ++dim_u)
               {
                  real_t tmp2 = tmp1*u(dim_u);
                  for (int i_u = 0; i_u < dof_u; ++i_u)
                  {
                     mat_wu(i_u + dim_u*dof_u, j_u + dim_v*dof_u) += sh_u(i_u)*tmp2;
                  }
               }
            }
         }*/
   }
}

// Assemble the weak Dirichlet BC boundary residual vectors
void IncNavStoIntegrator
::AssembleWeakDirBCVector(const Array<const FiniteElement *> &el1,
                          const Array<const FiniteElement *> &el2,
                          FaceElementTransformations &Tr,
                          const Array<const Vector *> &elsol,
                          const Array<const Vector *> &elrate,
                          const Array<Vector *> &elvec,
                          bool blowing)
{
   int dof_u = el1[0]->GetDof();
   int dof_p = el1[1]->GetDof();
   int dof_phi = el1[2]->GetDof();

   elvec[0]->SetSize(dof_u*dim);
   elvec[1]->SetSize(dof_p);
   elvec[2]->SetSize(dof_phi);

   *elvec[0] = 0.0;
   *elvec[1] = 0.0;
   *elvec[2] = 0.0;

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elf_du.UseExternalData(elrate[0]->GetData(), dof_u, dim);
   elv_u.UseExternalData(elvec[0]->GetData(), dof_u, dim);

   sh_u.SetSize(dof_u);
   shg_u.SetSize(dof_u, dim);

   sh_p.SetSize(dof_p);
   shg_p.SetSize(dof_p, dim);

   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);

   int intorder = 2*el1[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), intorder);
   real_t tau_b, tau_n, mu, w, phi,rho, un;
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);

      // Set the integration point in the face and the neighboring element
      Tr.SetAllIntPoints(&ip);

      // Access the neighboring element's integration point
      const IntegrationPoint &eip = Tr.GetElement1IntPoint();

      c_sol_u.Eval(up, *Tr.Elem1, eip);
      real_t phi0 = c_sol_phi.Eval(*Tr.Elem1, eip);

      w = ip.weight * Tr.Weight();
      MultAtB(Tr.Elem1->InverseJacobian(),Tr.Elem1->InverseJacobian(),Gij);
      CalcOrtho(Tr.Jacobian(), nor);
      nor /= nor.Norml2();

      if (blowing)
      {
         real_t blowing_val = c_blowing.Eval(*Tr.Elem1, eip);
         up.Add(-blowing_val, nor);
      }

      el1[0]->CalcPhysShape(*Tr.Elem1, sh_u);
      elf_u.MultTranspose(sh_u, u);
      elf_du.MultTranspose(sh_u, dudt);

      up -= u;
      up.Neg();
      un = up*nor;

      el1[0]->CalcPhysDShape(*Tr.Elem1, shg_u);
      MultAtB(elf_u, shg_u, grad_u);
      grad_u.Symmetrize();           // Grad to strain

      el1[1]->CalcPhysShape(*Tr.Elem1, sh_p);
      real_t p = sh_p*(*elsol[1]);

      el1[2]->CalcPhysShape(*Tr.Elem1, sh_phi);
      phi = sh_phi*(*elsol[2]);
      //dphidt = sh_phi*(*elrate[2]);

      el1[2]->CalcPhysDShape(*Tr.Elem1, shg_phi);
      shg_phi.MultTranspose(*elsol[2], grad_phi);
      shg_phi.Mult(u, ushg_phi);

      rho = GetRho(phi, grad_phi, Gij);
      mu = 0.0;//GetMu(phi, grad_phi, Gij);

      GetTauB(tau_b, tau_n, mu, u, nor, Gij);

      // Traction
      grad_u.Mult(nor, traction);
      traction *= -2*mu;             // Consistency
      traction.Add(p, nor);          // Pressure
      traction.Add(tau_b,up);        // Penalty
      traction.Add(tau_n*un,nor);    // Penalty -- normal
      AddMult_a_VWt(w, sh_u, traction, elv_u);

      // Dual consistency
      MultVWt(nor, up, flux);
      flux.Symmetrize();
      AddMult_a_ABt(-w*2*mu, shg_u, flux, elv_u);

      // Continuity
      elvec[1]->Add(w*un, sh_p);

      // Convection
      un = u*nor;
      if (un > 0.0) { continue; }

      AddMult_a_VWt(-rho*w*un, sh_u, up, elv_u);

      elvec[2]->Add(w*un*(phi0-phi), sh_p);
   }
}

// Assemble the weak Dirichlet BC boundary gradient matrices
void IncNavStoIntegrator
::AssembleWeakDirBCGrad(const
                        Array<const FiniteElement *>&el1,
                        const Array<const FiniteElement *>&el2,
                        FaceElementTransformations &Tr,
                        const Array<const Vector *> &elsol,
                        const Array<const Vector *> &elrate,
                        const Array2D<DenseMatrix *> &elmats,
                        bool blowing)
{
   int dof_u = el1[0]->GetDof();
   int dof_p = el1[1]->GetDof();
   int dof_phi = el1[2]->GetDof();

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elf_du.UseExternalData(elrate[0]->GetData(), dof_u, dim);

   DenseMatrix &mat_wu = *elmats(0,0);
   DenseMatrix &mat_wp = *elmats(0,1);
   DenseMatrix &mat_wphi = *elmats(0,2);

   DenseMatrix &mat_qu = *elmats(1,0);
   DenseMatrix &mat_qp = *elmats(1,1);
   DenseMatrix &mat_qphi = *elmats(1,2);

   DenseMatrix &mat_vu = *elmats(2,0);
   DenseMatrix &mat_vp = *elmats(2,1);
   DenseMatrix &mat_vphi = *elmats(2,2);

   mat_wu.SetSize(dof_u*dim, dof_u*dim);
   mat_wp.SetSize(dof_u*dim, dof_p);
   mat_wphi.SetSize(dof_u*dim, dof_phi);

   mat_qu.SetSize(dof_p, dof_u*dim);
   mat_qp.SetSize(dof_p, dof_p);
   mat_qphi.SetSize(dof_p, dof_phi);

   mat_vu.SetSize(dof_p, dof_u*dim);
   mat_vp.SetSize(dof_p, dof_p);
   mat_vphi.SetSize(dof_p, dof_phi);

   mat_wu = 0.0;
   mat_wp = 0.0;
   mat_wphi = 0.0;

   mat_qu = 0.0;
   mat_qp = 0.0;
   mat_qphi = 0.0;

   mat_vu = 0.0;
   mat_vp = 0.0;
   mat_vphi = 0.0;

   sh_u.SetSize(dof_u);
   shg_u.SetSize(dof_u, dim);
   ushg_u.SetSize(dof_u);
   dupdu.SetSize(dof_u);
   sh_p.SetSize(dof_p);
   shg_p.SetSize(dof_p, dim);
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);

   int intorder = 2*el1[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), intorder);
   real_t tau_b, tau_n, mu, w, phi,rho;
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);

      // Set the integration point in the face and the neighboring element
      Tr.SetAllIntPoints(&ip);

      // Access the neighboring element's integration point
      const IntegrationPoint &eip = Tr.GetElement1IntPoint();

      CalcOrtho(Tr.Jacobian(), nor);
      nor /= nor.Norml2();

      w = ip.weight * Tr.Weight();
      MultAtB(Tr.Elem1->InverseJacobian(),Tr.Elem1->InverseJacobian(),Gij);
      el1[0]->CalcPhysShape(*Tr.Elem1, sh_u);
      elf_u.MultTranspose(sh_u, u);
      elf_du.MultTranspose(sh_u, dudt);

      el1[0]->CalcPhysDShape(*Tr.Elem1, shg_u);
      el1[1]->CalcPhysShape(*Tr.Elem1, sh_p);

      el1[2]->CalcPhysShape(*Tr.Elem1, sh_phi);
      phi = sh_phi*(*elsol[2]);
      //dphidt = sh_phi*(*elrate[2]);

      el1[2]->CalcPhysDShape(*Tr.Elem1, shg_phi);
      shg_phi.MultTranspose(*elsol[2], grad_phi);
      shg_phi.Mult(u, ushg_phi);

      rho = GetRho(phi, grad_phi, Gij);
      mu = 0.0;//GetMu(phi, grad_phi, Gij);
      GetTauB(tau_b, tau_n, mu, u, nor, Gij);

      // Momentum - Velocity block (w,u)
      // Consistency & Dual: Part 1
      real_t tmp0 = mu*w*dt;
      for (int j_u = 0; j_u < dof_u; ++j_u)
      {
         for (int j_dim = 0; j_dim < dim; ++j_dim)
         {
            real_t tmp1 = nor(j_dim)*shg_u(j_u,j_dim)*tmp0;
            real_t tmp2 = nor(j_dim)*sh_u(j_u)*tmp0;
            for (int i_dim = 0; i_dim < dim; ++i_dim)
            {
               int j_dof = j_u + i_dim*dof_u;
               for (int i_u = 0; i_u < dof_u; ++i_u)
               {
                  mat_wu(i_u + i_dim*dof_u, j_dof)
                  -= (sh_u(i_u)*tmp1 + shg_u(i_u,j_dim)*tmp2);
               }
            }
         }
      }

      // Consistency & Dual: Part 2
      for (int j_u = 0; j_u < dof_u; ++j_u)
      {
         for (int j_dim = 0; j_dim < dim; ++j_dim)
         {
            int j_dof = j_u + j_dim*dof_u;
            real_t tmp1 = nor(j_dim)*sh_u(j_u)*tmp0;
            for (int i_dim = 0; i_dim < dim; ++i_dim)
            {
               real_t tmp2 = nor(j_dim)*shg_u(j_u,i_dim)*tmp0;
               for (int i_u = 0; i_u < dof_u; ++i_u)
               {
                  mat_wu(i_u + i_dim*dof_u, j_dof)
                  -= (sh_u(i_u)*tmp2 +shg_u(i_u,i_dim)*tmp1);
               }
            }
         }
      }

      // Penalty
      tmp0 = tau_b*w*dt;
      for (int dim_u = 0; dim_u < dim; ++dim_u)
      {
         for (int j_u = 0; j_u < dof_u; ++j_u)
         {
            real_t tmp1 = sh_u(j_u)*tmp0;
            int j_dof = j_u + dim_u*dof_u;
            for (int i_u = 0; i_u < dof_u; ++i_u)
            {
               mat_wu(i_u + dim_u*dof_u, j_dof) += sh_u(i_u)*tmp1;
            }
         }
      }

      for (int j_u = 0; j_u < dof_u; ++j_u)
      {
         tmp0 = sh_u(j_u)*w*dt*tau_n;
         for (int j_dim = 0; j_dim < dim; ++j_dim)
         {
            real_t tmp1 = tmp0*nor(j_dim);
            int j_dof = j_u + j_dim*dof_u;
            for (int i_u = 0; i_u < dof_u; ++i_u)
            {
               for (int i_dim = 0; i_dim < dim; ++i_dim)
               {
                  mat_wu(i_u + i_dim*dof_u, j_dof)
                  += sh_u(i_u)*nor(i_dim)*tmp1;
               }
            }
         }
      }

      // Momentum - Pressure block (w,p)
      for (int i_p = 0; i_p < dof_p; ++i_p)
      {
         tmp0 = sh_p(i_p)*w;
         for (int dim_u = 0; dim_u < dim; ++dim_u)
         {
            real_t tmp1 = nor(dim_u)*tmp0;
            for (int j_u = 0; j_u < dof_u; ++j_u)
            {
               mat_wp(j_u + dof_u * dim_u, i_p) += sh_u(j_u)*tmp1;
            }
         }
      }

      // Continuity - Velocity block (q,u)
      for (int dim_u = 0; dim_u < dim; ++dim_u)
      {
         tmp0 = nor(dim_u)*w*dt;
         for (int j_u = 0; j_u < dof_u; ++j_u)
         {
            real_t tmp1 = sh_u(j_u)*tmp0;
            for (int i_p = 0; i_p < dof_p; ++i_p)
            {
               mat_qu(i_p, j_u + dof_u * dim_u) += sh_p(i_p)*tmp1;
            }
         }
      }

      // Convection: Momentum - Velocity block (w,u)
      real_t un = u*nor;
      if (un > 0.0) { continue; }
      for (int j_u = 0; j_u < dof_u; ++j_u)
      {
         real_t tmp = -rho*sh_u(j_u)*un*w*dt;
         for (int dim_u = 0; dim_u < dim; ++dim_u)
         {
            for (int i_u = 0; i_u < dof_u; ++i_u)
            {
               mat_wu(i_u + dim_u*dof_u, j_u + dim_u*dof_u) += sh_u(i_u)*tmp;
            }
         }
      }

      //
      for (int jj = 0; jj < dof_phi; ++jj)
      {
         // real_t tmp = -un*w*dt;
         for (int ii = 0; ii < dof_phi; ++ii)
         {
            mat_vphi(ii, jj) -= sh_phi(ii)*sh_phi(jj)*un*w*dt;
         }
      }

   }
}



// Assemble the normal Dirichlet BC boundary residual vectors
void IncNavStoIntegrator
::AssembleNormalBCVector(const Array<const FiniteElement *> &el1,
                         const Array<const FiniteElement *> &el2,
                         FaceElementTransformations &Tr,
                         const Array<const Vector *> &elsol,
                         const Array<const Vector *> &elrate,
                         const Array<Vector *> &elvec)
{
   int dof_u = el1[0]->GetDof();
   int dof_p = el1[1]->GetDof();
   int dof_phi = el1[2]->GetDof();

   elvec[0]->SetSize(dof_u*dim);
   elvec[1]->SetSize(dof_p);

   *elvec[0] = 0.0;
   *elvec[1] = 0.0;
   *elvec[2] = 0.0;

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   sh_u.SetSize(dof_u);
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);

   int intorder = 2*el1[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), intorder);
   real_t tau_n = 10000.0; // TO BE MOVED
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);

      // Set the integration point in the face and the neighboring element
      Tr.SetAllIntPoints(&ip);

      // Access the neighboring element's integration point
      const IntegrationPoint &eip = Tr.GetElement1IntPoint();

      c_sol_u.Eval(up, *Tr.Elem1, eip);

      real_t w = ip.weight * Tr.Weight();
      MultAtB(Tr.Elem1->InverseJacobian(),Tr.Elem1->InverseJacobian(),Gij);
      CalcOrtho(Tr.Jacobian(), nor);
      nor /= nor.Norml2();

      el1[0]->CalcPhysShape(*Tr.Elem1, sh_u);
      elf_u.MultTranspose(sh_u, u);

      el1[2]->CalcPhysShape(*Tr.Elem1, sh_phi);
      real_t phi = sh_phi*(*elsol[2]);

      el1[2]->CalcPhysDShape(*Tr.Elem1, shg_phi);
      shg_phi.MultTranspose(*elsol[2], grad_phi);

      real_t rho = GetRho(phi, grad_phi, Gij);

      up -= u;
      up.Neg();
      real_t un = up*nor;
      AddMult_a_VWt(w*rho*tau_n*un, sh_u, nor, elv_u);
   }
}

// Assemble the normal Dirichlet BC boundary gradient matrices
void IncNavStoIntegrator
::AssembleNormalBCGrad(const Array<const FiniteElement *>&el1,
                       const Array<const FiniteElement *>&el2,
                       FaceElementTransformations &Tr,
                       const Array<const Vector *> &elsol,
                       const Array<const Vector *> &elrate,
                       const Array2D<DenseMatrix *> &elmats)
{
   int dof_u = el1[0]->GetDof();
   int dof_p = el1[1]->GetDof();
   int dof_phi = el1[2]->GetDof();

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);

   DenseMatrix &mat_wu = *elmats(0,0);
   DenseMatrix &mat_wp = *elmats(0,1);
   DenseMatrix &mat_wphi = *elmats(0,2);

   DenseMatrix &mat_qu = *elmats(1,0);
   DenseMatrix &mat_qp = *elmats(1,1);
   DenseMatrix &mat_qphi = *elmats(1,2);

   DenseMatrix &mat_vu = *elmats(2,0);
   DenseMatrix &mat_vp = *elmats(2,1);
   DenseMatrix &mat_vphi = *elmats(2,2);

   mat_wu.SetSize(dof_u*dim, dof_u*dim);
   mat_wp.SetSize(dof_u*dim, dof_p);
   mat_wphi.SetSize(dof_u*dim, dof_phi);

   mat_qu.SetSize(dof_p, dof_u*dim);
   mat_qp.SetSize(dof_p, dof_p);
   mat_qphi.SetSize(dof_p, dof_phi);

   mat_vu.SetSize(dof_p, dof_u*dim);
   mat_vp.SetSize(dof_p, dof_p);
   mat_vphi.SetSize(dof_p, dof_phi);

   mat_wu = 0.0;
   mat_wp = 0.0;
   mat_wphi = 0.0;

   mat_qu = 0.0;
   mat_qp = 0.0;
   mat_qphi = 0.0;

   mat_vu = 0.0;
   mat_vp = 0.0;
   mat_vphi = 0.0;

   sh_u.SetSize(dof_u);
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);

   int intorder = 2*el1[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), intorder);
   real_t tau_n = 10000.0; // TO BE MOVED
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);

      // Set the integration point in the face and the neighboring element
      Tr.SetAllIntPoints(&ip);

      // Access the neighboring element's integration point
      //const IntegrationPoint &eip = Tr.GetElement1IntPoint();
      CalcOrtho(Tr.Jacobian(), nor);
      nor /= nor.Norml2();

      real_t w = ip.weight * Tr.Weight();
      MultAtB(Tr.Elem1->InverseJacobian(),Tr.Elem1->InverseJacobian(),Gij);
      el1[0]->CalcPhysShape(*Tr.Elem1, sh_u);

      el1[2]->CalcPhysShape(*Tr.Elem1, sh_phi);
      real_t phi = sh_phi*(*elsol[2]);

      el1[2]->CalcPhysDShape(*Tr.Elem1, shg_phi);
      shg_phi.MultTranspose(*elsol[2], grad_phi);

      real_t rho = GetRho(phi, grad_phi, Gij);

      // Penalty
      for (int j_u = 0; j_u < dof_u; ++j_u)
      {
         real_t tmp0 = sh_u(j_u)*w*dt*rho*tau_n;
         for (int j_dim = 0; j_dim < dim; ++j_dim)
         {
            real_t tmp1 = tmp0*nor(j_dim);
            int j_dof = j_u + j_dim*dof_u;
            for (int i_u = 0; i_u < dof_u; ++i_u)
            {
               for (int i_dim = 0; i_dim < dim; ++i_dim)
               {
                  mat_wu(i_u + i_dim*dof_u, j_dof)
                  += sh_u(i_u)*nor(i_dim)*tmp1;
               }
            }
         }
      }
   }
}







// ---------------------------------------------------------------------------
// RBVMSIntegrator: shape functions only, the physics is in qf_rbvms_ls.h
// ---------------------------------------------------------------------------

namespace
{

// Parameters of the pointwise functions shared by the integrators
void FillParams(RBVMSLSParams &prm, int dim, real_t dt)
{
   prm.t = 0.0;
   prm.dt = dt;
   prm.rho0 = rho0;
   prm.rho1 = rho1;
   prm.mu0 = mu0;
   prm.mu1 = mu1;
   prm.Cd = 6.0;
   prm.Ct = 1.0;
   prm.kdc0 = 0.0;
   prm.kdc1 = 0.0;
   prm.Cb = 0.0;
   prm.Cn = 0.0;
   prm.hv_eps = Heaviside::eps;
   prm.hv_tiny = Heaviside::epsilon;
   prm.dim = dim;
   prm.jac = 0;
}

// Copy the metric tensor G = J^{-T} J^{-1} into a fixed-size array.
void GetMetric(const DenseMatrix &invJ, DenseMatrix &Gij,
               double G[RLS_MAX_DIM][RLS_MAX_DIM])
{
   MultAtB(invJ, invJ, Gij);
   for (int i = 0; i < Gij.Height(); i++)
   {
      for (int j = 0; j < Gij.Width(); j++) { G[i][j] = Gij(i,j); }
   }
}

// Pointwise inputs of the interior tangent (rates): k, grad k, kp, grad kp,
// kphi, grad kphi; and outputs: rv, rg, qv, qg, lv, lg.
struct InteriorLayout
{
   int dim, n;
   int i_k, i_gk, i_kp, i_gkp, i_kphi, i_gkphi;
   int o_rv, o_rg, o_qv, o_qg, o_lv, o_lg;
   InteriorLayout(int d) : dim(d)
   {
      i_k = 0; i_gk = dim; i_kp = i_gk + dim*dim; i_gkp = i_kp + 1;
      i_kphi = i_gkp + dim; i_gkphi = i_kphi + 1; n = i_gkphi + dim;
      o_rv = i_k; o_rg = i_gk; o_qv = i_kp; o_qg = i_gkp; o_lv = i_kphi;
      o_lg = i_gkphi;
   }
   void Unit(int m, RBVMSLSDirection &d) const
   {
      for (int i = 0; i < RLS_MAX_DIM; i++)
      {
         d.k[i] = d.gkp[i] = d.gkphi[i] = 0.0;
         for (int j = 0; j < RLS_MAX_DIM; j++) { d.gk[i][j] = 0.0; }
      }
      d.kp = d.kphi = 0.0;
      if (m < i_gk) { d.k[m] = 1.0; }
      else if (m < i_kp) { d.gk[(m-i_gk)/dim][(m-i_gk)%dim] = 1.0; }
      else if (m == i_kp) { d.kp = 1.0; }
      else if (m < i_kphi) { d.gkp[m-i_gkp] = 1.0; }
      else if (m == i_kphi) { d.kphi = 1.0; }
      else { d.gkphi[m-i_gkphi] = 1.0; }
   }
   void Store(const RBVMSLSResidual &r, DenseMatrix &T, int m) const
   {
      for (int i = 0; i < dim; i++)
      {
         T(o_rv + i, m) = r.rv[i];
         T(o_qg + i, m) = r.qg[i];
         T(o_lg + i, m) = r.lg[i];
         for (int j = 0; j < dim; j++) { T(o_rg + i*dim + j, m) = r.rg[i][j]; }
      }
      T(o_qv, m) = r.qv;
      T(o_lv, m) = r.lv;
   }
};

} // anonymous namespace

// Constructor
RBVMSIntegrator::RBVMSIntegrator(VectorCoefficient &force)
   : c_force(force)
{
   dim = force.GetVDim();
   MFEM_VERIFY(dim == 2 || dim == 3, "Only implemented for 2D and 3D");
   f.SetSize(dim);
   f = 0.0;
   Gij.SetSize(dim);
}

void RBVMSIntegrator::GetParams(RBVMSLSParams &prm) const
{
   FillParams(prm, dim, dt);
   prm.Cd = Cd;
   prm.Ct = Ct;
   prm.kdc0 = kdc0;
   prm.kdc1 = kdc1;
   prm.jac = jac;
}

void RBVMSIntegrator::SetSizes(int dof_u, int dof_p, int dof_phi)
{
   sh_u.SetSize(dof_u);
   shg_u.SetSize(dof_u, dim);
   sh_p.SetSize(dof_p);
   shg_p.SetSize(dof_p, dim);
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);
}

// Evaluate the state at the current integration point of Tr
void RBVMSIntegrator::EvalState(const Array<const FiniteElement *> &el,
                                ElementTransformation &Tr,
                                const Array<const Vector *> &elsol,
                                const Array<const Vector *> &elrate,
                                RBVMSLSPoint &s)
{
   el[0]->CalcPhysShape(Tr, sh_u);
   el[0]->CalcPhysDShape(Tr, shg_u);
   el[1]->CalcPhysShape(Tr, sh_p);
   el[1]->CalcPhysDShape(Tr, shg_p);
   el[2]->CalcPhysShape(Tr, sh_phi);
   el[2]->CalcPhysDShape(Tr, shg_phi);

   const int dof_u = sh_u.Size();
   for (int i = 0; i < dim; i++)
   {
      double u = 0.0, k = 0.0;
      for (int a = 0; a < dof_u; a++)
      {
         u += elf_u(a,i)*sh_u(a);
         k += elf_du(a,i)*sh_u(a);
      }
      s.u[i] = u;
      s.k[i] = k;
      for (int j = 0; j < dim; j++)
      {
         double g = 0.0;
         for (int a = 0; a < dof_u; a++) { g += elf_u(a,i)*shg_u(a,j); }
         s.gu[i][j] = g;
      }
   }
   const Vector &xp = *elsol[1], &xphi = *elsol[2], &kphi = *elrate[2];
   s.p = sh_p*xp;
   s.phi = sh_phi*xphi;
   s.kphi = sh_phi*kphi;
   for (int j = 0; j < dim; j++)
   {
      double gp = 0.0, gphi = 0.0;
      for (int a = 0; a < sh_p.Size(); a++) { gp += shg_p(a,j)*xp(a); }
      for (int a = 0; a < sh_phi.Size(); a++) { gphi += shg_phi(a,j)*xphi(a); }
      s.gp[j] = gp;
      s.gphi[j] = gphi;
   }
}

// Assemble the element interior residual vectors
void RBVMSIntegrator::AssembleElementVector(
   const Array<const FiniteElement *> &el,
   ElementTransformation &Tr,
   const Array<const Vector *> &elsol,
   const Array<const Vector *> &elrate,
   const Array<Vector *> &elvec)
{
   MFEM_VERIFY(el.Size() == 3, "RBVMSIntegrator::AssembleElementVector"
               " has finite element space of incorrect block number");
   MFEM_VERIFY(dim == Tr.GetSpaceDim(), "RBVMSIntegrator::"
               "AssembleElementVector is not defined on manifold meshes");

   const int dof_u = el[0]->GetDof();
   const int dof_p = el[1]->GetDof();
   const int dof_phi = el[2]->GetDof();

   elvec[0]->SetSize(dof_u*dim);
   elvec[1]->SetSize(dof_p);
   elvec[2]->SetSize(dof_phi);
   *elvec[0] = 0.0;
   *elvec[1] = 0.0;
   *elvec[2] = 0.0;

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elf_du.UseExternalData(elrate[0]->GetData(), dof_u, dim);
   elv_u.UseExternalData(elvec[0]->GetData(), dof_u, dim);
   SetSizes(dof_u, dof_p, dof_phi);

   RBVMSLSParams prm;
   GetParams(prm);
   RBVMSLSPoint s;
   RBVMSLSResidual r;
   double G[RLS_MAX_DIM][RLS_MAX_DIM], fq[RLS_MAX_DIM], cfl2;

   const int intorder = 2*el[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(el[0]->GetGeomType(), intorder);
   for (int q = 0; q < ir.GetNPoints(); ++q)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetIntPoint(&ip);
      const real_t w = ip.weight * Tr.Weight();
      c_force.Eval(f, Tr, ip);
      for (int i = 0; i < dim; i++) { fq[i] = f(i); }

      EvalState(el, Tr, elsol, elrate, s);
      GetMetric(Tr.InverseJacobian(), Gij, G);
      rbvmsls_residual(&prm, G, fq, s, r, cfl2);

      // Test with the shape functions
      for (int i = 0; i < dim; i++)
      {
         for (int a = 0; a < dof_u; a++)
         {
            real_t v = sh_u(a)*r.rv[i];
            for (int j = 0; j < dim; j++) { v += shg_u(a,j)*r.rg[i][j]; }
            elv_u(a,i) += w*v;
         }
      }
      for (int a = 0; a < dof_p; a++)
      {
         real_t v = sh_p(a)*r.qv;
         for (int j = 0; j < dim; j++) { v += shg_p(a,j)*r.qg[j]; }
         (*elvec[1])(a) += w*v;
      }
      for (int a = 0; a < dof_phi; a++)
      {
         real_t v = sh_phi(a)*r.lv;
         for (int j = 0; j < dim; j++) { v += shg_phi(a,j)*r.lg[j]; }
         (*elvec[2])(a) += w*v;
      }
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
   const int dof_u = el[0]->GetDof();
   const int dof_p = el[1]->GetDof();
   const int dof_phi = el[2]->GetDof();
   // The legacy tangent reproduces terms of the original assembly in which
   // velocity and level-set shape functions were exchanged (qf_rbvms_ls.h).
   MFEM_VERIFY(jac != 0 || (dof_u == dof_phi &&
                            el[0]->GetOrder() == el[2]->GetOrder()),
               "the legacy tangent needs the same velocity and level-set "
               "basis");

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elf_du.UseExternalData(elrate[0]->GetData(), dof_u, dim);
   SetSizes(dof_u, dof_p, dof_phi);

   const int dofs[3] = {dof_u*dim, dof_p, dof_phi};
   for (int i = 0; i < 3; i++)
   {
      for (int j = 0; j < 3; j++)
      {
         elmats(i,j)->SetSize(dofs[i], dofs[j]);
         *elmats(i,j) = 0.0;
      }
   }

   RBVMSLSParams prm;
   GetParams(prm);
   RBVMSLSPoint s;
   RBVMSLSDirection d;
   RBVMSLSResidual dr;
   double G[RLS_MAX_DIM][RLS_MAX_DIM], fq[RLS_MAX_DIM];

   // Pointwise tangent: column m holds the outputs for the unit input m
   const InteriorLayout lay(dim);
   tangent.SetSize(lay.n, lay.n);
   Vector col(lay.n);

   // Test the pointwise outputs col with the shapes and add them to column
   // jcol of the blocks (0,jb), (1,jb), (2,jb)
   auto test_column = [&](int jb, int jcol)
   {
      DenseMatrix &mw = *elmats(0,jb), &mq = *elmats(1,jb), &mv = *elmats(2,jb);
      for (int i = 0; i < dim; i++)
      {
         for (int a = 0; a < dof_u; a++)
         {
            real_t v = sh_u(a)*col(lay.o_rv + i);
            for (int j = 0; j < dim; j++)
            {
               v += shg_u(a,j)*col(lay.o_rg + i*dim + j);
            }
            mw(a + i*dof_u, jcol) += v;
         }
      }
      for (int a = 0; a < dof_p; a++)
      {
         real_t v = sh_p(a)*col(lay.o_qv);
         for (int j = 0; j < dim; j++) { v += shg_p(a,j)*col(lay.o_qg + j); }
         mq(a, jcol) += v;
      }
      for (int a = 0; a < dof_phi; a++)
      {
         real_t v = sh_phi(a)*col(lay.o_lv);
         for (int j = 0; j < dim; j++) { v += shg_phi(a,j)*col(lay.o_lg + j); }
         mv(a, jcol) += v;
      }
   };

   const int intorder = 2*el[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(el[0]->GetGeomType(), intorder);
   for (int q = 0; q < ir.GetNPoints(); ++q)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetIntPoint(&ip);
      const real_t w = ip.weight * Tr.Weight();

      // The original implementation did not evaluate the force here and used
      // the member f as left by AssembleElementVector() (legacy_force).
      if (!legacy_force) { c_force.Eval(f, Tr, ip); }
      for (int i = 0; i < dim; i++) { fq[i] = f(i); }

      EvalState(el, Tr, elsol, elrate, s);
      GetMetric(Tr.InverseJacobian(), Gij, G);

      for (int m = 0; m < lay.n; m++)
      {
         lay.Unit(m, d);
         rbvmsls_jvp(&prm, G, fq, s, d, dr);
         lay.Store(dr, tangent, m);
      }

      // Velocity trial functions (b, c)
      for (int c = 0; c < dim; c++)
      {
         for (int b = 0; b < dof_u; b++)
         {
            for (int o = 0; o < lay.n; o++)
            {
               real_t v = sh_u(b)*tangent(o, lay.i_k + c);
               for (int j = 0; j < dim; j++)
               {
                  v += shg_u(b,j)*tangent(o, lay.i_gk + c*dim + j);
               }
               col(o) = w*v;
            }
            test_column(0, b + c*dof_u);
         }
      }
      // Pressure trial functions
      for (int b = 0; b < dof_p; b++)
      {
         for (int o = 0; o < lay.n; o++)
         {
            real_t v = sh_p(b)*tangent(o, lay.i_kp);
            for (int j = 0; j < dim; j++)
            {
               v += shg_p(b,j)*tangent(o, lay.i_gkp + j);
            }
            col(o) = w*v;
         }
         test_column(1, b);
      }
      // Level-set trial functions
      for (int b = 0; b < dof_phi; b++)
      {
         for (int o = 0; o < lay.n; o++)
         {
            real_t v = sh_phi(b)*tangent(o, lay.i_kphi);
            for (int j = 0; j < dim; j++)
            {
               v += shg_phi(b,j)*tangent(o, lay.i_gkphi + j);
            }
            col(o) = w*v;
         }
         test_column(2, b);
      }
   }
}

bool RBVMSIntegrator::GetCeedInfo(const Array<FiniteElementSpace *> &fes,
                                  ceed::TimeDepIntegratorInfo &info)
{
#ifdef MFEM_USE_CEED
   MFEM_VERIFY(!legacy_force, "the libCEED path of RBVMSIntegrator needs "
               "SetLegacyForce(false)");
   MFEM_VERIFY(fes.Size() == 3 && fes[0]->GetVDim() == dim &&
               fes[1]->GetVDim() == 1 && fes[2]->GetVDim() == 1,
               "invalid spaces");
   if (fes[0]->GetNE() == 0) { return false; }

   ceed_ctx.assign(sizeof(RBVMSLSCeedContext), 0);
   RBVMSLSCeedContext &c =
      *reinterpret_cast<RBVMSLSCeedContext *>(ceed_ctx.data());
   GetParams(c.prm);

   info.residual_loc = rbvmsls_res_qf_loc;
   info.jacobian_loc = rbvmsls_jac_qf_loc;
   info.residual_qf = rbvmsls_res_qf;
   info.jacobian_qf = rbvmsls_jac_qf;
   info.state.resize(3); info.rate.resize(3); info.dir.resize(3);
   for (int s = 0; s < 3; s++)
   {
      info.state[s].value = info.state[s].grad = true;
      info.dir[s] = info.state[s];
   }
   info.rate[0].value = true;
   info.rate[2].value = true;
   info.test_value.assign(3, true);
   info.test_grad.assign(3, true);
   info.ctx = ceed_ctx.data();
   info.ctx_size = ceed_ctx.size();
   info.n_qcoeff = dim;
   ceed_f.SetSize(dim);
   info.qcoeff = [this](ElementTransformation &T, const IntegrationPoint &ip,
                        real_t *out)
   {
      c_force.Eval(ceed_f, T, ip);
      for (int i = 0; i < dim; i++) { out[i] = ceed_f(i); }
   };
   info.qcoeff_set_time = [this](real_t t) { SetTime(t); };
   info.rule = [](const Array<const FiniteElement *> &fe,
                  ElementTransformation &) -> const IntegrationRule &
   {
      return IntRules.Get(fe[0]->GetGeomType(), 2*fe[0]->GetOrder());
   };
   return true;
#else
   return false;
#endif
}


OutflowIntegrator::OutflowIntegrator(VectorCoefficient &sol_u)
   : c_sol_u(sol_u)
{
   dim = c_sol_u.GetVDim();
   u.SetSize(dim);
   dudt.SetSize(dim);
   f.SetSize(dim);
   res_m.SetSize(dim);
   up.SetSize(dim);
   traction.SetSize(dim);
   grad_u.SetSize(dim);
   hess_u.SetSize(dim, (dim*(dim+1))/2);
   grad_p.SetSize(dim);
   grad_phi.SetSize(dim);
   Gij.SetSize(dim);
   nor.SetSize(dim);
   hn.SetSize(dim);
   hmap.SetSize(dim,dim);

   if (dim == 2)
   {
      hmap(0,0) = 0;
      hmap(0,1) =  hmap(1,0) =  1;
      hmap(1,1) = 2;
   }
   else if (dim == 3)
   {
      hmap(0,0) = 0;
      hmap(0,1) = hmap(1,0) = 1;
      hmap(0,2) = hmap(2,0) = 2;
      hmap(1,1) = 3;
      hmap(1,2) = hmap(2,1) = 4;
      hmap(2,2) = 5;
   }
   else
   {
      mfem_error("Only implemented for 2D and 3D");
   }
}

// Assemble the outflow boundary residual vectors
void OutflowIntegrator
::AssembleFaceVector(const Array<const FiniteElement *> &el1,
                     const Array<const FiniteElement *> &el2,
                     FaceElementTransformations &Tr,
                     const Array<const Vector *> &elsol,
                     const Array<const Vector *> &elrate,
                     const Array<Vector *> &elvec)
{
   //  real_t outflow; // TBD
   int dof_u = el1[0]->GetDof();
   int dof_p = el1[1]->GetDof();
   int dof_phi = el1[2]->GetDof();

   elvec[0]->SetSize(dof_u*dim);
   elvec[1]->SetSize(dof_p);
   elvec[2]->SetSize(dof_phi);

   *elvec[0] = 0.0;
   *elvec[1] = 0.0;
   *elvec[2] = 0.0;
   // outflow = 0.0;

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elf_du.UseExternalData(elrate[0]->GetData(), dof_u, dim);
   elv_u.UseExternalData(elvec[0]->GetData(), dof_u, dim);

   sh_u.SetSize(dof_u);
   //Vector
   traction.SetSize(dim);
   int intorder = 2*el1[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), intorder);
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);

      // Set the integration point in the face and the neighboring element
      Tr.SetAllIntPoints(&ip);

      // Access the neighboring element's integration point
      const IntegrationPoint &eip = Tr.GetElement1IntPoint();

      CalcOrtho(Tr.Jacobian(), nor); // nor = n.da
      real_t w = ip.weight;          // No weight --> taken care of by nor
      // real_t hbc = c_hbc.Eval(Tr, ip);
      MultAtB(Tr.Elem1->InverseJacobian(),Tr.Elem1->InverseJacobian(),Gij);

      el1[0]->CalcPhysShape(*Tr.Elem1, sh_u);
      elf_u.MultTranspose(sh_u, u);
      elf_du.MultTranspose(sh_u, dudt);

      el1[2]->CalcPhysShape(*Tr.Elem1, sh_phi);
      real_t phi = sh_phi*(*elsol[2]);

      el1[2]->CalcPhysDShape(*Tr.Elem1, shg_phi);
      shg_phi.MultTranspose(*elsol[2], grad_phi);

      real_t rho = GetRho(phi, grad_phi, Gij);

      real_t un = u*nor;

      if (un > 0.0) { continue; }

      c_sol_u.Eval(up, *Tr.Elem1, eip);
      up -= u;
      // up.Neg();


      AddMult_a_VWt(rho*w*un, sh_u, up, elv_u);
      //elvec[2]->Add(w*un*(phi0-phi), sh_p);
   }
}

// Assemble the outflow boundary gradient matrices
void OutflowIntegrator
::AssembleFaceGrad(const Array<const FiniteElement *>&el1,
                   const Array<const FiniteElement *>&el2,
                   FaceElementTransformations &Tr,
                   const Array<const Vector *> &elsol,
                   const Array<const Vector *> &elrate,
                   const Array2D<DenseMatrix *> &elmats)
{
   int dof_u = el1[0]->GetDof();
   //  int dof_p = el1[1]->GetDof();
   int dof_phi = el1[2]->GetDof();

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elf_du.UseExternalData(elrate[0]->GetData(), dof_u, dim);

   DenseMatrix &mat_wu = *elmats(0,0);

   mat_wu.SetSize(dof_u*dim, dof_u*dim);
   elmats(0,1)->SetSize(0,0);
   elmats(0,2)->SetSize(0,0);

   elmats(1,0)->SetSize(0,0);
   elmats(1,1)->SetSize(0,0);
   elmats(1,2)->SetSize(0,0);

   elmats(2,0)->SetSize(0,0);
   elmats(2,1)->SetSize(0,0);
   elmats(2,2)->SetSize(0,0);

   mat_wu = 0.0;

   sh_u.SetSize(dof_u);
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);

   int intorder = 2*el1[0]->GetOrder()+2;
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), intorder);

   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);

      // Set the integration point in the face and the neighboring element
      Tr.SetAllIntPoints(&ip);

      // Access the neighboring element's integration point
      //  const IntegrationPoint &eip = Tr.GetElement1IntPoint();

      CalcOrtho(Tr.Jacobian(), nor); // nor = n.da
      real_t w = ip.weight;          // No weight --> taken care of by nor
      MultAtB(Tr.Elem1->InverseJacobian(),Tr.Elem1->InverseJacobian(),Gij);

      el1[0]->CalcPhysShape(*Tr.Elem1, sh_u);
      elf_u.MultTranspose(sh_u, u);
      elf_du.MultTranspose(sh_u, dudt);

      real_t un = u*nor;

      if (un > 0.0) { continue; }

      el1[2]->CalcPhysShape(*Tr.Elem1, sh_phi);
      real_t phi = sh_phi*(*elsol[2]);

      el1[2]->CalcPhysDShape(*Tr.Elem1, shg_phi);
      shg_phi.MultTranspose(*elsol[2], grad_phi);

      real_t rho = GetRho(phi, grad_phi, Gij);

      // Momentum - Velocity block (w,u)
      for (int j_u = 0; j_u < dof_u; ++j_u)
      {
         real_t tmp = -rho*sh_u(j_u)*un*w*dt;
         for (int dim_u = 0; dim_u < dim; ++dim_u)
         {
            for (int i_u = 0; i_u < dof_u; ++i_u)
            {
               mat_wu(i_u + dim_u*dof_u, j_u + dim_u*dof_u) += sh_u(i_u)*tmp;
            }
         }
      }

      // Jacobian due to the normal velocity
      /*   for (int dim_v = 0; dim_v < dim; ++dim_v)
         {
            real_t tmp0 = rho*nor(dim_v)*w*dt;
            for (int j_u = 0; j_u < dof_u; ++j_u)
            {
               real_t tmp1 = tmp0*sh_u(j_u);
               for (int dim_u = 0; dim_u < dim; ++dim_u)
               {
                  real_t tmp2 = tmp1*u(dim_u);
                  for (int i_u = 0; i_u < dof_u; ++i_u)
                  {
                     mat_wu(i_u + dim_u*dof_u, j_u + dim_v*dof_u) += sh_u(i_u)*tmp2;
                  }
               }
            }
         }*/
   }
}


// ---------------------------------------------------------------------------
// WeakBCIntegrator: shape functions only, the physics is in qf_rbvms_ls.h
// ---------------------------------------------------------------------------

namespace
{

// Pointwise inputs of the boundary tangent (rates): k, grad k, kp, kphi,
// grad kphi; and outputs: rv, rg, qv, lv.
struct BdrLayout
{
   int dim, n_in, n_out;
   int i_k, i_gk, i_kp, i_kphi, i_gkphi;
   int o_rv, o_rg, o_qv, o_lv;
   BdrLayout(int d) : dim(d)
   {
      i_k = 0; i_gk = dim; i_kp = i_gk + dim*dim; i_kphi = i_kp + 1;
      i_gkphi = i_kphi + 1; n_in = i_gkphi + dim;
      o_rv = 0; o_rg = dim; o_qv = dim + dim*dim; o_lv = o_qv + 1;
      n_out = o_lv + 1;
   }
   void Unit(int m, RBVMSLSBdrDirection &d) const
   {
      for (int i = 0; i < RLS_MAX_DIM; i++)
      {
         d.k[i] = d.gkphi[i] = 0.0;
         for (int j = 0; j < RLS_MAX_DIM; j++) { d.gk[i][j] = 0.0; }
      }
      d.kp = d.kphi = 0.0;
      if (m < i_gk) { d.k[m] = 1.0; }
      else if (m < i_kp) { d.gk[(m-i_gk)/dim][(m-i_gk)%dim] = 1.0; }
      else if (m == i_kp) { d.kp = 1.0; }
      else if (m == i_kphi) { d.kphi = 1.0; }
      else { d.gkphi[m-i_gkphi] = 1.0; }
   }
};

} // anonymous namespace

WeakBCIntegrator::WeakBCIntegrator(VectorCoefficient &sol_u,
                                   Coefficient &sol_phi)
   : c_sol_u(sol_u), c_sol_phi(sol_phi)
{
   dim = c_sol_u.GetVDim();
   MFEM_VERIFY(dim == 2 || dim == 3, "Only implemented for 2D and 3D");
   ug.SetSize(dim);
   nor.SetSize(dim);
   Gij.SetSize(dim);
}

// Evaluate the fields and the boundary data at the current face point
void WeakBCIntegrator::EvalState(const Array<const FiniteElement *> &el,
                                 FaceElementTransformations &Tr,
                                 const IntegrationPoint &eip,
                                 const Array<const Vector *> &elsol,
                                 RBVMSLSBdrPoint &s, RBVMSLSBdrData &b)
{
   const int dof_u = el[0]->GetDof();
   const int dof_p = el[1]->GetDof();
   const int dof_phi = el[2]->GetDof();
   sh_u.SetSize(dof_u);
   shg_u.SetSize(dof_u, dim);
   sh_p.SetSize(dof_p);
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);

   // Prescribed data, normal and metric of the adjacent element
   c_sol_u.Eval(ug, *Tr.Elem1, eip);
   b.phig = c_sol_phi.Eval(*Tr.Elem1, eip);
   CalcOrtho(Tr.Jacobian(), nor);
   nor /= nor.Norml2();
   for (int i = 0; i < dim; i++) { b.ug[i] = ug(i); b.n[i] = nor(i); }
   GetMetric(Tr.Elem1->InverseJacobian(), Gij, b.G);

   // Fields
   el[0]->CalcPhysShape(*Tr.Elem1, sh_u);
   el[0]->CalcPhysDShape(*Tr.Elem1, shg_u);
   el[1]->CalcPhysShape(*Tr.Elem1, sh_p);
   el[2]->CalcPhysShape(*Tr.Elem1, sh_phi);
   el[2]->CalcPhysDShape(*Tr.Elem1, shg_phi);
   for (int i = 0; i < dim; i++)
   {
      double u = 0.0;
      for (int a = 0; a < dof_u; a++) { u += elf_u(a,i)*sh_u(a); }
      s.u[i] = u;
      for (int j = 0; j < dim; j++)
      {
         double g = 0.0;
         for (int a = 0; a < dof_u; a++) { g += elf_u(a,i)*shg_u(a,j); }
         s.gu[i][j] = g;
      }
   }
   const Vector &xphi = *elsol[2];
   s.p = sh_p*(*elsol[1]);
   s.phi = sh_phi*xphi;
   for (int j = 0; j < dim; j++)
   {
      double g = 0.0;
      for (int a = 0; a < dof_phi; a++) { g += shg_phi(a,j)*xphi(a); }
      s.gphi[j] = g;
   }
}

// Assemble the weak Dirichlet BC boundary residual vectors
void WeakBCIntegrator
::AssembleFaceVector(const Array<const FiniteElement *> &el1,
                     const Array<const FiniteElement *> &el2,
                     FaceElementTransformations &Tr,
                     const Array<const Vector *> &elsol,
                     const Array<const Vector *> &elrate,
                     const Array<Vector *> &elvec)
{
   const int dof_u = el1[0]->GetDof();
   const int dof_p = el1[1]->GetDof();
   const int dof_phi = el1[2]->GetDof();

   elvec[0]->SetSize(dof_u*dim);
   elvec[1]->SetSize(dof_p);
   elvec[2]->SetSize(dof_phi);
   *elvec[0] = 0.0;
   *elvec[1] = 0.0;
   *elvec[2] = 0.0;

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elv_u.UseExternalData(elvec[0]->GetData(), dof_u, dim);

   RBVMSLSParams prm;
   FillParams(prm, dim, dt);
   prm.Cb = Cb;
   prm.Cn = Cn;
   prm.jac = jac;
   RBVMSLSBdrPoint s;
   RBVMSLSBdrData b;
   RBVMSLSBdrResidual r;

   const int intorder = 2*el1[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), intorder);
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetAllIntPoints(&ip);
      const IntegrationPoint &eip = Tr.GetElement1IntPoint();
      const real_t w = ip.weight * Tr.Weight();

      EvalState(el1, Tr, eip, elsol, s, b);
      rbvmsls_weakbc_residual(&prm, b, s, r);

      for (int i = 0; i < dim; i++)
      {
         for (int a = 0; a < dof_u; a++)
         {
            real_t v = sh_u(a)*r.rv[i];
            for (int j = 0; j < dim; j++) { v += shg_u(a,j)*r.rg[i][j]; }
            elv_u(a,i) += w*v;
         }
      }
      elvec[1]->Add(w*r.qv, sh_p);
      elvec[2]->Add(w*r.lv, sh_phi);
   }
}

// Assemble the weak Dirichlet BC boundary gradient matrices
void WeakBCIntegrator
::AssembleFaceGrad(const Array<const FiniteElement *>&el1,
                   const Array<const FiniteElement *>&el2,
                   FaceElementTransformations &Tr,
                   const Array<const Vector *> &elsol,
                   const Array<const Vector *> &elrate,
                   const Array2D<DenseMatrix *> &elmats)
{
   const int dof_u = el1[0]->GetDof();
   const int dof_p = el1[1]->GetDof();
   const int dof_phi = el1[2]->GetDof();

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);

   const int dofs[3] = {dof_u*dim, dof_p, dof_phi};
   for (int i = 0; i < 3; i++)
   {
      for (int j = 0; j < 3; j++)
      {
         elmats(i,j)->SetSize(dofs[i], dofs[j]);
         *elmats(i,j) = 0.0;
      }
   }

   RBVMSLSParams prm;
   FillParams(prm, dim, dt);
   prm.Cb = Cb;
   prm.Cn = Cn;
   prm.jac = jac;
   RBVMSLSBdrPoint s;
   RBVMSLSBdrData b;
   RBVMSLSBdrDirection d;
   RBVMSLSBdrResidual dr;

   const BdrLayout lay(dim);
   tangent.SetSize(lay.n_out, lay.n_in);
   Vector col(lay.n_out);

   auto test_column = [&](int jb, int jcol)
   {
      DenseMatrix &mw = *elmats(0,jb), &mq = *elmats(1,jb), &mv = *elmats(2,jb);
      for (int i = 0; i < dim; i++)
      {
         for (int a = 0; a < dof_u; a++)
         {
            real_t v = sh_u(a)*col(lay.o_rv + i);
            for (int j = 0; j < dim; j++)
            {
               v += shg_u(a,j)*col(lay.o_rg + i*dim + j);
            }
            mw(a + i*dof_u, jcol) += v;
         }
      }
      for (int a = 0; a < dof_p; a++) { mq(a, jcol) += sh_p(a)*col(lay.o_qv); }
      for (int a = 0; a < dof_phi; a++) { mv(a, jcol) += sh_phi(a)*col(lay.o_lv); }
   };

   const int intorder = 2*el1[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), intorder);
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetAllIntPoints(&ip);
      const IntegrationPoint &eip = Tr.GetElement1IntPoint();
      const real_t w = ip.weight * Tr.Weight();

      EvalState(el1, Tr, eip, elsol, s, b);

      for (int m = 0; m < lay.n_in; m++)
      {
         lay.Unit(m, d);
         rbvmsls_weakbc_jvp(&prm, b, s, d, dr);
         for (int i = 0; i < dim; i++)
         {
            tangent(lay.o_rv + i, m) = dr.rv[i];
            for (int j = 0; j < dim; j++)
            {
               tangent(lay.o_rg + i*dim + j, m) = dr.rg[i][j];
            }
         }
         tangent(lay.o_qv, m) = dr.qv;
         tangent(lay.o_lv, m) = dr.lv;
      }

      // Velocity trial functions (b, c)
      for (int c = 0; c < dim; c++)
      {
         for (int bb = 0; bb < dof_u; bb++)
         {
            for (int o = 0; o < lay.n_out; o++)
            {
               real_t v = sh_u(bb)*tangent(o, lay.i_k + c);
               for (int j = 0; j < dim; j++)
               {
                  v += shg_u(bb,j)*tangent(o, lay.i_gk + c*dim + j);
               }
               col(o) = w*v;
            }
            test_column(0, bb + c*dof_u);
         }
      }
      // Pressure trial functions
      for (int bb = 0; bb < dof_p; bb++)
      {
         for (int o = 0; o < lay.n_out; o++)
         {
            col(o) = w*sh_p(bb)*tangent(o, lay.i_kp);
         }
         test_column(1, bb);
      }
      // Level-set trial functions
      for (int bb = 0; bb < dof_phi; bb++)
      {
         for (int o = 0; o < lay.n_out; o++)
         {
            real_t v = sh_phi(bb)*tangent(o, lay.i_kphi);
            for (int j = 0; j < dim; j++)
            {
               v += shg_phi(bb,j)*tangent(o, lay.i_gkphi + j);
            }
            col(o) = w*v;
         }
         test_column(2, bb);
      }
   }
}

/*

// Assemble the normal Dirichlet BC boundary residual vectors
void IncNavStoIntegrator
::AssembleNormalBCVector(const Array<const FiniteElement *> &el1,
                         const Array<const FiniteElement *> &el2,
                         FaceElementTransformations &Tr,
                         const Array<const Vector *> &elsol,
                         const Array<const Vector *> &elrate,
                         const Array<Vector *> &elvec)
{
   int dof_u = el1[0]->GetDof();
   int dof_p = el1[1]->GetDof();
   int dof_phi = el1[2]->GetDof();

   elvec[0]->SetSize(dof_u*dim);
   elvec[1]->SetSize(dof_p);

   *elvec[0] = 0.0;
   *elvec[1] = 0.0;
   *elvec[2] = 0.0;

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   sh_u.SetSize(dof_u);
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);

   int intorder = 2*el1[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), intorder);
   real_t tau_n = 10000.0; // TO BE MOVED
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);

      // Set the integration point in the face and the neighboring element
      Tr.SetAllIntPoints(&ip);

      // Access the neighboring element's integration point
      const IntegrationPoint &eip = Tr.GetElement1IntPoint();

      c_sol_u.Eval(up, *Tr.Elem1, eip);

      real_t w = ip.weight * Tr.Weight();
      MultAtB(Tr.Elem1->InverseJacobian(),Tr.Elem1->InverseJacobian(),Gij);
      CalcOrtho(Tr.Jacobian(), nor);
      nor /= nor.Norml2();

      el1[0]->CalcPhysShape(*Tr.Elem1, sh_u);
      elf_u.MultTranspose(sh_u, u);

      el1[2]->CalcPhysShape(*Tr.Elem1, sh_phi);
      real_t phi = sh_phi*(*elsol[2]);

      el1[2]->CalcPhysDShape(*Tr.Elem1, shg_phi);
      shg_phi.MultTranspose(*elsol[2], grad_phi);

      real_t rho = GetRho(phi, grad_phi, Gij);

      up -= u;
      up.Neg();
      real_t un = up*nor;
      AddMult_a_VWt(w*rho*tau_n*un, sh_u, nor, elv_u);
   }
}

// Assemble the normal Dirichlet BC boundary gradient matrices
void IncNavStoIntegrator
::AssembleNormalBCGrad(const Array<const FiniteElement *>&el1,
                       const Array<const FiniteElement *>&el2,
                       FaceElementTransformations &Tr,
                       const Array<const Vector *> &elsol,
                       const Array<const Vector *> &elrate,
                       const Array2D<DenseMatrix *> &elmats)
{
   int dof_u = el1[0]->GetDof();
   int dof_p = el1[1]->GetDof();
   int dof_phi = el1[2]->GetDof();

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);

   DenseMatrix &mat_wu = *elmats(0,0);
   DenseMatrix &mat_wp = *elmats(0,1);
   DenseMatrix &mat_wphi = *elmats(0,2);

   DenseMatrix &mat_qu = *elmats(1,0);
   DenseMatrix &mat_qp = *elmats(1,1);
   DenseMatrix &mat_qphi = *elmats(1,2);

   DenseMatrix &mat_vu = *elmats(2,0);
   DenseMatrix &mat_vp = *elmats(2,1);
   DenseMatrix &mat_vphi = *elmats(2,2);

   mat_wu.SetSize(dof_u*dim, dof_u*dim);
   mat_wp.SetSize(dof_u*dim, dof_p);
   mat_wphi.SetSize(dof_u*dim, dof_phi);

   mat_qu.SetSize(dof_p, dof_u*dim);
   mat_qp.SetSize(dof_p, dof_p);
   mat_qphi.SetSize(dof_p, dof_phi);

   mat_vu.SetSize(dof_p, dof_u*dim);
   mat_vp.SetSize(dof_p, dof_p);
   mat_vphi.SetSize(dof_p, dof_phi);

   mat_wu = 0.0;
   mat_wp = 0.0;
   mat_wphi = 0.0;

   mat_qu = 0.0;
   mat_qp = 0.0;
   mat_qphi = 0.0;

   mat_vu = 0.0;
   mat_vp = 0.0;
   mat_vphi = 0.0;

   sh_u.SetSize(dof_u);
   sh_phi.SetSize(dof_phi);
   shg_phi.SetSize(dof_phi, dim);

   int intorder = 2*el1[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), intorder);
   real_t tau_n = 10000.0; // TO BE MOVED
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);

      // Set the integration point in the face and the neighboring element
      Tr.SetAllIntPoints(&ip);

      // Access the neighboring element's integration point
      const IntegrationPoint &eip = Tr.GetElement1IntPoint();
      CalcOrtho(Tr.Jacobian(), nor);
      nor /= nor.Norml2();

      real_t w = ip.weight * Tr.Weight();
      MultAtB(Tr.Elem1->InverseJacobian(),Tr.Elem1->InverseJacobian(),Gij);
      el1[0]->CalcPhysShape(*Tr.Elem1, sh_u);

      el1[2]->CalcPhysShape(*Tr.Elem1, sh_phi);
      real_t phi = sh_phi*(*elsol[2]);

      el1[2]->CalcPhysDShape(*Tr.Elem1, shg_phi);
      shg_phi.MultTranspose(*elsol[2], grad_phi);

      real_t rho = GetRho(phi, grad_phi, Gij);

      // Penalty
      for (int j_u = 0; j_u < dof_u; ++j_u)
      {
         real_t tmp0 = sh_u(j_u)*w*dt*rho*tau_n;
         for (int j_dim = 0; j_dim < dim; ++j_dim)
         {
            real_t tmp1 = tmp0*nor(j_dim);
            int j_dof = j_u + j_dim*dof_u;
            for (int i_u = 0; i_u < dof_u; ++i_u)
            {
               for (int i_dim = 0; i_dim < dim; ++i_dim)
               {
                  mat_wu(i_u + i_dim*dof_u, j_dof)
                  += sh_u(i_u)*nor(i_dim)*tmp1;
               }
            }
         }
      }
   }
}*/


