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

#include "integrator.hpp"
#include "qf_rbvms.h"
#ifdef MFEM_USE_CEED
#include "qf_rbvms_ceed.h"
#endif

using namespace mfem;

namespace
{

// Copy the metric tensor G = J^{-T} J^{-1} into a fixed-size array.
void GetMetric(ElementTransformation &T, DenseMatrix &Gij,
               double G[RBVMS_MAX_DIM][RBVMS_MAX_DIM])
{
   MultAtB(T.InverseJacobian(), T.InverseJacobian(), Gij);
   for (int i = 0; i < Gij.Height(); i++)
   {
      for (int j = 0; j < Gij.Width(); j++) { G[i][j] = Gij(i,j); }
   }
}

// Number of pointwise inputs of the RBVMS tangent: velocity rate value,
// gradient and Hessian, pressure rate value and gradient.
int RBVMSNumInputs(int dim)
{
   return dim + dim*dim + dim*(dim*(dim+1))/2 + 1 + dim;
}

// Unit direction number n of the RBVMS tangent.
void RBVMSUnitDirection(int dim, int n, RBVMSDirection &d)
{
   const int nh = (dim*(dim+1))/2;
   double *k = d.k, *kp = &d.kp, *gkp = d.gkp;
   for (int i = 0; i < RBVMS_MAX_DIM; i++)
   {
      k[i] = gkp[i] = 0.0;
      for (int j = 0; j < RBVMS_MAX_DIM; j++) { d.gk[i][j] = 0.0; }
      for (int h = 0; h < RBVMS_MAX_NH; h++) { d.hk[i][h] = 0.0; }
   }
   *kp = 0.0;
   if (n < dim) { k[n] = 1.0; return; }
   n -= dim;
   if (n < dim*dim) { d.gk[n/dim][n%dim] = 1.0; return; }
   n -= dim*dim;
   if (n < dim*nh) { d.hk[n/nh][n%nh] = 1.0; return; }
   n -= dim*nh;
   if (n == 0) { *kp = 1.0; return; }
   gkp[n-1] = 1.0;
}

} // anonymous namespace

// Constructor
RBVMSIntegrator::RBVMSIntegrator(Coefficient &rho,
                                 Coefficient &mu,
                                 VectorCoefficient &force)
   : c_rho(rho), c_mu(mu), c_force(force)
{
   dim = force.GetVDim();
   MFEM_VERIFY(dim == 2 || dim == 3, "Only implemented for 2D and 3D");
   u.SetSize(dim);
   f.SetSize(dim);
   grad_p.SetSize(dim);
   Gij.SetSize(dim);
}

// Evaluate the state at the current integration point of Tr
void RBVMSIntegrator::EvalState(const Array<const FiniteElement *> &el,
                                ElementTransformation &Tr,
                                const Vector &elsol_p, bool hess,
                                RBVMSPoint &s)
{
   const int nh = (dim*(dim+1))/2;
   el[0]->CalcPhysShape(Tr, sh_u);
   el[0]->CalcPhysDShape(Tr, shg_u);
   el[1]->CalcPhysShape(Tr, sh_p);
   el[1]->CalcPhysDShape(Tr, shg_p);

   elf_u.MultTranspose(sh_u, u);
   for (int i = 0; i < dim; i++) { s.u[i] = u(i); }
   elf_du.MultTranspose(sh_u, u);
   for (int i = 0; i < dim; i++) { s.k[i] = u(i); }
   MultAtB(elf_u, shg_u, grad_u);
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++) { s.gu[i][j] = grad_u(i,j); }
   }
   s.p = sh_p*elsol_p;
   shg_p.MultTranspose(elsol_p, grad_p);
   for (int i = 0; i < dim; i++) { s.gp[i] = grad_p(i); }

   if (hess)
   {
      el[0]->CalcPhysHessian(Tr, shh_u);
      MultAtB(elf_u, shh_u, hess_u);
      for (int i = 0; i < dim; i++)
      {
         for (int h = 0; h < nh; h++) { s.hu[i][h] = hess_u(i,h); }
      }
   }
   else
   {
      shh_u = 0.0;
      for (int i = 0; i < dim; i++)
      {
         for (int h = 0; h < nh; h++) { s.hu[i][h] = 0.0; }
      }
   }
}

// Get energy
real_t RBVMSIntegrator::GetElementEnergy(
   const Array<const FiniteElement *>&el,
   ElementTransformation &Tr,
   const Array<const Vector *> &elsol,
   const Array<const Vector *> &elrate)
{
   if (el.Size() != 2)
   {
      mfem_error("IncNavStoIntegrator::GetElementEnergy"
                 " has incorrect block finite element space size!");
   }
   int dof_u = el[0]->GetDof();

   sh_u.SetSize(dof_u);
   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);

   int intorder = 2*el[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(el[0]->GetGeomType(), intorder);

   real_t energy = 0.0;

   for (int i = 0; i < ir.GetNPoints(); ++i)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);
      Tr.SetIntPoint(&ip);

      real_t w = ip.weight * Tr.Weight();

      el[0]->CalcPhysShape(Tr, sh_u);
      elf_u.MultTranspose(sh_u, u);

      energy += w*(u*u)/2;
   }

   return energy;
}

// Size the work arrays for the element
void RBVMSIntegrator::SetSizes(int dof_u, int dof_p)
{
   const int nh = (dim*(dim+1))/2;
   sh_u.SetSize(dof_u);
   shg_u.SetSize(dof_u, dim);
   shh_u.SetSize(dof_u, nh);
   sh_p.SetSize(dof_p);
   shg_p.SetSize(dof_p, dim);
   grad_u.SetSize(dim);
   hess_u.SetSize(dim, nh);
}

// Assemble the element interior residual vectors
void RBVMSIntegrator::AssembleElementVector(
   const Array<const FiniteElement *> &el,
   ElementTransformation &Tr,
   const Array<const Vector *> &elsol,
   const Array<const Vector *> &elrate,
   const Array<Vector *> &elvec)
{
   if (el.Size() != 2)
   {
      mfem_error("IncNavStoIntegrator::AssembleElementVector"
                 " has finite element space of incorrect block number");
   }

   int dof_u = el[0]->GetDof();
   int dof_p = el[1]->GetDof();

   int spaceDim = Tr.GetSpaceDim();
   bool hess = (el[0]->GetOrder() >= 2);
   if (dim != spaceDim)
   {
      mfem_error("IncNavStoIntegrator::AssembleElementVector"
                 " is not defined on manifold meshes");
   }
   elvec[0]->SetSize(dof_u*dim);
   elvec[1]->SetSize(dof_p);

   *elvec[0] = 0.0;
   *elvec[1] = 0.0;

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elf_du.UseExternalData(elrate[0]->GetData(), dof_u, dim);
   elv_u.UseExternalData(elvec[0]->GetData(), dof_u, dim);
   SetSizes(dof_u, dof_p);

   RBVMSParams prm;
   prm.t = 0.0; prm.dt = dt; prm.dim = dim; prm.hess = hess; prm.jac = jac;
   RBVMSPoint s;
   RBVMSResidual r;
   double G[RBVMS_MAX_DIM][RBVMS_MAX_DIM], fq[RBVMS_MAX_DIM], cfl2;

   int intorder = 2*el[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(el[0]->GetGeomType(), intorder);
   for (int ii = 0; ii < ir.GetNPoints(); ++ii)
   {
      const IntegrationPoint &ip = ir.IntPoint(ii);
      Tr.SetIntPoint(&ip);
      real_t w = ip.weight * Tr.Weight();
      prm.rho = c_rho.Eval(Tr, ip);
      prm.mu = c_mu.Eval(Tr, ip);
      c_force.Eval(f, Tr, ip);
      for (int i = 0; i < dim; i++) { fq[i] = f(i); }

      EvalState(el, Tr, *elsol[1], hess, s);
      GetMetric(Tr, Gij, G);

      rbvms_residual(&prm, G, fq, s, r, cfl2);
      cfl = std::max(cfl, sqrt(cfl2));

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

      // The original implementation left f - rho*dudt of the last point in
      // the member f, which AssembleElementGrad() uses (see there).
      if (legacy_force)
      {
         for (int i = 0; i < dim; i++) { f(i) -= prm.rho*s.k[i]; }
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
   int dof_u = el[0]->GetDof();
   int dof_p = el[1]->GetDof();
   const int nh = (dim*(dim+1))/2;

   bool hess = (el[0]->GetOrder() >= 2);

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elf_du.UseExternalData(elrate[0]->GetData(), dof_u, dim);
   SetSizes(dof_u, dof_p);

   DenseMatrix &mat_wu = *elmats(0,0);
   DenseMatrix &mat_wp = *elmats(0,1);
   DenseMatrix &mat_qu = *elmats(1,0);
   DenseMatrix &mat_qp = *elmats(1,1);

   mat_wu.SetSize(dof_u*dim, dof_u*dim);
   mat_wp.SetSize(dof_u*dim, dof_p);
   mat_qu.SetSize(dof_p, dof_u*dim);
   mat_qp.SetSize(dof_p, dof_p);

   mat_wu = 0.0;
   mat_wp = 0.0;
   mat_qu = 0.0;
   mat_qp = 0.0;

   RBVMSParams prm;
   prm.t = 0.0; prm.dt = dt; prm.dim = dim; prm.hess = hess; prm.jac = jac;
   RBVMSPoint s;
   RBVMSDirection d;
   RBVMSResidual dr;
   double G[RBVMS_MAX_DIM][RBVMS_MAX_DIM], fq[RBVMS_MAX_DIM];

   // Pointwise tangent: column n holds the outputs (rv, rg, qv, qg) for the
   // unit input direction n (k, grad k, hess k, kp, grad kp).
   const int n_in = RBVMSNumInputs(dim);
   const int n_out = dim + dim*dim + 1 + dim;
   const int o_rg = dim, o_qv = dim + dim*dim, o_qg = o_qv + 1;
   const int i_gk = dim, i_hk = dim + dim*dim, i_kp = i_hk + dim*nh;
   const int i_gkp = i_kp + 1;
   tangent.SetSize(n_out, n_in);
   Vector col(n_out);

   int intorder = 2*el[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(el[0]->GetGeomType(), intorder);
   for (int ii = 0; ii < ir.GetNPoints(); ++ii)
   {
      const IntegrationPoint &ip = ir.IntPoint(ii);
      Tr.SetIntPoint(&ip);
      real_t w = ip.weight * Tr.Weight();

      prm.rho = c_rho.Eval(Tr, ip);
      prm.mu = c_mu.Eval(Tr, ip);
      // The original implementation did not evaluate the force here and used
      // the member f as left by AssembleElementVector() (legacy_force).
      if (!legacy_force) { c_force.Eval(f, Tr, ip); }
      for (int i = 0; i < dim; i++) { fq[i] = f(i); }

      EvalState(el, Tr, *elsol[1], hess, s);
      GetMetric(Tr, Gij, G);

      for (int n = 0; n < n_in; n++)
      {
         if (!hess && n >= i_hk && n < i_kp) { continue; }
         RBVMSUnitDirection(dim, n, d);
         rbvms_jvp(&prm, G, fq, s, d, dr);
         for (int i = 0; i < dim; i++)
         {
            tangent(i, n) = dr.rv[i];
            tangent(o_qg + i, n) = dr.qg[i];
            for (int j = 0; j < dim; j++) { tangent(o_rg + i*dim + j, n) = dr.rg[i][j]; }
         }
         tangent(o_qv, n) = dr.qv;
      }

      // Velocity trial functions (b, c)
      for (int c = 0; c < dim; c++)
      {
         for (int b = 0; b < dof_u; b++)
         {
            for (int o = 0; o < n_out; o++)
            {
               real_t v = sh_u(b)*tangent(o, c);
               for (int j = 0; j < dim; j++)
               {
                  v += shg_u(b,j)*tangent(o, i_gk + c*dim + j);
               }
               if (hess)
               {
                  for (int h = 0; h < nh; h++)
                  {
                     v += shh_u(b,h)*tangent(o, i_hk + c*nh + h);
                  }
               }
               col(o) = w*v;
            }
            const int jcol = b + c*dof_u;
            TestColumn(dof_u, dof_p, col, mat_wu, mat_qu, jcol);
         }
      }
      // Pressure trial functions b
      for (int b = 0; b < dof_p; b++)
      {
         for (int o = 0; o < n_out; o++)
         {
            real_t v = sh_p(b)*tangent(o, i_kp);
            for (int j = 0; j < dim; j++) { v += shg_p(b,j)*tangent(o, i_gkp + j); }
            col(o) = w*v;
         }
         TestColumn(dof_u, dof_p, col, mat_wp, mat_qp, b);
      }
   }
}

bool RBVMSIntegrator::GetCeedInfo(const Array<FiniteElementSpace *> &fes,
                                  ceed::TimeDepIntegratorInfo &info)
{
#ifdef MFEM_USE_CEED
   MFEM_VERIFY(!legacy_force, "the libCEED path of RBVMSIntegrator needs "
               "SetLegacyForce(false)");
   MFEM_VERIFY(fes.Size() == 2 && fes[0]->GetVDim() == dim, "invalid spaces");
   if (fes[0]->GetNE() == 0) { return false; }
   const bool hess = (fes[0]->GetFE(0)->GetOrder() >= 2);
   for (int e = 0; e < fes[0]->GetNE(); e++)
   {
      MFEM_VERIFY((fes[0]->GetFE(e)->GetOrder() >= 2) == hess,
                  "mixed element orders are not supported");
   }

   ceed_ctx.assign(sizeof(RBVMSCeedContext), 0);
   RBVMSCeedContext &c = *reinterpret_cast<RBVMSCeedContext *>(ceed_ctx.data());
   c.prm.dim = dim;
   c.prm.hess = hess ? 1 : 0;
   c.prm.jac = jac;

   info.residual_loc = rbvms_res_qf_loc;
   info.jacobian_loc = rbvms_jac_qf_loc;
   info.residual_qf = rbvms_res_qf;
   info.jacobian_qf = rbvms_jac_qf;
   info.state.resize(2); info.rate.resize(2); info.dir.resize(2);
   info.state[0].value = info.state[0].grad = true;
   info.state[0].hess = hess;
   info.rate[0].value = true;
   info.dir[0] = info.state[0];
   info.state[1].value = info.state[1].grad = true;
   info.dir[1] = info.state[1];
   info.test_value.assign(2, true);
   info.test_grad.assign(2, true);
   info.ctx = ceed_ctx.data();
   info.ctx_size = ceed_ctx.size();
   info.n_qcoeff = 2 + dim;
   ceed_f.SetSize(dim);
   info.qcoeff = [this](ElementTransformation &T, const IntegrationPoint &ip,
                        real_t *out)
   {
      out[0] = c_rho.Eval(T, ip);
      out[1] = c_mu.Eval(T, ip);
      c_force.Eval(ceed_f, T, ip);
      for (int i = 0; i < dim; i++) { out[2 + i] = ceed_f(i); }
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

// Test the pointwise outputs @a col with the velocity and pressure shapes and
// add them to column @a jcol of @a mat_w (velocity rows) and @a mat_q
// (pressure rows).
void RBVMSIntegrator::TestColumn(int dof_u, int dof_p, const Vector &col,
                                 DenseMatrix &mat_w, DenseMatrix &mat_q,
                                 int jcol)
{
   const int o_rg = dim, o_qv = dim + dim*dim, o_qg = o_qv + 1;
   for (int i = 0; i < dim; i++)
   {
      for (int a = 0; a < dof_u; a++)
      {
         real_t v = sh_u(a)*col(i);
         for (int j = 0; j < dim; j++) { v += shg_u(a,j)*col(o_rg + i*dim + j); }
         mat_w(a + i*dof_u, jcol) += v;
      }
   }
   for (int a = 0; a < dof_p; a++)
   {
      real_t v = sh_p(a)*col(o_qv);
      for (int j = 0; j < dim; j++) { v += shg_p(a,j)*col(o_qg + j); }
      mat_q(a, jcol) += v;
   }
}


// Set dimensions
void OutflowIntegrator::SetDim (int dim_)
{
   if (dim == dim_) { return; }
   dim =  dim_;
   u.SetSize(dim);
   traction.SetSize(dim); traction = 0.0;
   nor.SetSize(dim);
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
   SetDim(el1[0]->GetDim());
   int dof_u = el1[0]->GetDof();
   int dof_p = el1[1]->GetDof();

   elvec[0]->SetSize(dof_u*dim);
   elvec[1]->SetSize(dof_p);

   *elvec[0] = 0.0;
   *elvec[1] = 0.0;

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elv_u.UseExternalData(elvec[0]->GetData(), dof_u, dim);

   sh_u.SetSize(dof_u);
   RBVMSParams prm;
   prm.t = 0.0; prm.dt = dt; prm.dim = dim; prm.mu = 0.0;
   double uq[RBVMS_MAX_DIM], nq[RBVMS_MAX_DIM], tq[RBVMS_MAX_DIM];
   double rv[RBVMS_MAX_DIM];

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

      prm.rho = c_rho.Eval(*Tr.Elem1, eip);
      if (c_traction) { c_traction->Eval(traction, *Tr.Elem1, eip); }

      el1[0]->CalcPhysShape(*Tr.Elem1, sh_u);
      elf_u.MultTranspose(sh_u, u);
      for (int d = 0; d < dim; d++)
      {
         uq[d] = u(d); nq[d] = nor(d); tq[d] = traction(d);
      }

      rbvms_outflow_residual(&prm, uq, nq, tq, rv);
      for (int d = 0; d < dim; d++)
      {
         for (int a = 0; a < dof_u; a++) { elv_u(a,d) += w*sh_u(a)*rv[d]; }
      }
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
   SetDim(el1[0]->GetDim());
   int dof_u = el1[0]->GetDof();

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);

   DenseMatrix &mat_wu = *elmats(0,0);
   DenseMatrix &mat_wp = *elmats(0,1);
   DenseMatrix &mat_qu = *elmats(1,0);
   DenseMatrix &mat_qp = *elmats(1,1);

   mat_wu.SetSize(dof_u*dim, dof_u*dim);
   mat_wp.SetSize(0,0);
   mat_qu.SetSize(0,0);
   mat_qp.SetSize(0,0);

   mat_wu = 0.0;

   sh_u.SetSize(dof_u);
   RBVMSParams prm;
   prm.t = 0.0; prm.dt = dt; prm.dim = dim; prm.mu = 0.0;
   double uq[RBVMS_MAX_DIM], nq[RBVMS_MAX_DIM], dk[RBVMS_MAX_DIM];
   double drv[RBVMS_MAX_DIM];

   // The original implementation uses a higher order rule for the gradient
   // than for the residual; this is kept.
   int intorder = 2*el1[0]->GetOrder()+2;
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

      prm.rho = c_rho.Eval(*Tr.Elem1, eip);
      el1[0]->CalcPhysShape(*Tr.Elem1, sh_u);
      elf_u.MultTranspose(sh_u, u);
      for (int d = 0; d < dim; d++) { uq[d] = u(d); nq[d] = nor(d); }

      // Columns of the pointwise tangent, one per velocity component
      for (int c = 0; c < dim; c++)
      {
         for (int d = 0; d < dim; d++) { dk[d] = (c == d) ? 1.0 : 0.0; }
         rbvms_outflow_jvp(&prm, uq, nq, dk, drv);
         for (int d = 0; d < dim; d++)
         {
            if (drv[d] == 0.0) { continue; }
            for (int b = 0; b < dof_u; b++)
            {
               const real_t tmp = w*drv[d]*sh_u(b);
               for (int a = 0; a < dof_u; a++)
               {
                  mat_wu(a + d*dof_u, b + c*dof_u) += sh_u(a)*tmp;
               }
            }
         }
      }
   }
}


// Constructor
void WeakBCIntegrator::SetDim(int dim_)
{
   if (dim == dim_) { return; }
   dim = dim_;
   u.SetSize(dim);
   ug.SetSize(dim); ug = 0.0;
   grad_u.SetSize(dim);
   nor.SetSize(dim);
   hn.SetSize(dim);
}

// Evaluate the pointwise data shared by the residual and the gradient
void WeakBCIntegrator::EvalPoint(const Array<const FiniteElement *> &el1,
                                 FaceElementTransformations &Tr,
                                 const IntegrationPoint &eip,
                                 RBVMSParams &prm, double &hn_norm)
{
   prm.rho = c_rho.Eval(*Tr.Elem1, eip);
   prm.mu = c_mu.Eval(*Tr.Elem1, eip);

   CalcOrtho(Tr.Jacobian(), nor);
   nor /= nor.Norml2();

   el1[0]->CalcPhysShape(*Tr.Elem1, sh_u);
   elf_u.MultTranspose(sh_u, u);
   el1[0]->CalcPhysDShape(*Tr.Elem1, shg_u);
   el1[1]->CalcPhysShape(*Tr.Elem1, sh_p);

   Tr.Elem1->InverseJacobian().Mult(nor, hn);
   hn_norm = hn.Norml2();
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
   SetDim(el1[0]->GetDim());
   int dof_u = el1[0]->GetDof();
   int dof_p = el1[1]->GetDof();

   elvec[0]->SetSize(dof_u*dim);
   elvec[1]->SetSize(dof_p);

   *elvec[0] = 0.0;
   *elvec[1] = 0.0;

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);
   elv_u.UseExternalData(elvec[0]->GetData(), dof_u, dim);

   sh_u.SetSize(dof_u);
   shg_u.SetSize(dof_u, dim);
   sh_p.SetSize(dof_p);

   RBVMSParams prm;
   prm.t = 0.0; prm.dt = dt; prm.dim = dim;
   double uq[RBVMS_MAX_DIM], gq[RBVMS_MAX_DIM][RBVMS_MAX_DIM];
   double ugq[RBVMS_MAX_DIM], nq[RBVMS_MAX_DIM];
   double rv[RBVMS_MAX_DIM], rg[RBVMS_MAX_DIM][RBVMS_MAX_DIM], qv, hn_norm;

   int intorder = 2*el1[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), intorder);
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);

      // Set the integration point in the face and the neighboring element
      Tr.SetAllIntPoints(&ip);

      // Access the neighboring element's integration point
      const IntegrationPoint &eip = Tr.GetElement1IntPoint();
      if (c_sol) { c_sol->Eval(ug, *Tr.Elem1, eip); }

      real_t w = ip.weight * Tr.Weight();
      EvalPoint(el1, Tr, eip, prm, hn_norm);

      MultAtB(elf_u, shg_u, grad_u);
      real_t p = sh_p*(*elsol[1]);
      for (int d = 0; d < dim; d++)
      {
         uq[d] = u(d); ugq[d] = ug(d); nq[d] = nor(d);
         for (int j = 0; j < dim; j++) { gq[d][j] = grad_u(d,j); }
      }

      rbvms_weakbc_residual(&prm, hn_norm, uq, gq, p, ugq, nq, rv, rg, qv);

      for (int d = 0; d < dim; d++)
      {
         for (int a = 0; a < dof_u; a++)
         {
            real_t v = sh_u(a)*rv[d];
            for (int j = 0; j < dim; j++) { v += shg_u(a,j)*rg[d][j]; }
            elv_u(a,d) += w*v;
         }
      }
      elvec[1]->Add(w*qv, sh_p);
   }
}

// Assemble the weak Dirichlet BC boundary gradient matrices
void WeakBCIntegrator
::AssembleFaceGrad(const
                   Array<const FiniteElement *>&el1,
                   const Array<const FiniteElement *>&el2,
                   FaceElementTransformations &Tr,
                   const Array<const Vector *> &elsol,
                   const Array<const Vector *> &elrate,
                   const Array2D<DenseMatrix *> &elmats)
{
   SetDim(el1[0]->GetDim());
   int dof_u = el1[0]->GetDof();
   int dof_p = el1[1]->GetDof();

   elf_u.UseExternalData(elsol[0]->GetData(), dof_u, dim);

   DenseMatrix &mat_wu = *elmats(0,0);
   DenseMatrix &mat_wp = *elmats(0,1);
   DenseMatrix &mat_qu = *elmats(1,0);
   DenseMatrix &mat_qp = *elmats(1,1);

   mat_wu.SetSize(dof_u*dim, dof_u*dim);
   mat_wp.SetSize(dof_u*dim, dof_p);
   mat_qu.SetSize(dof_p, dof_u*dim);
   mat_qp.SetSize(0, 0);

   mat_wu = 0.0;
   mat_wp = 0.0;
   mat_qu = 0.0;

   sh_u.SetSize(dof_u);
   shg_u.SetSize(dof_u, dim);
   sh_p.SetSize(dof_p);

   RBVMSParams prm;
   prm.t = 0.0; prm.dt = dt; prm.dim = dim;
   double uq[RBVMS_MAX_DIM], nq[RBVMS_MAX_DIM], hn_norm;
   double dk[RBVMS_MAX_DIM], dgk[RBVMS_MAX_DIM][RBVMS_MAX_DIM], dkp;
   double drv[RBVMS_MAX_DIM], drg[RBVMS_MAX_DIM][RBVMS_MAX_DIM], dqv;

   // Pointwise tangent, inputs (k, grad k, kp), outputs (rv, rg, qv)
   const int n_in = dim + dim*dim + 1, n_out = dim + dim*dim + 1;
   DenseMatrix tan(n_out, n_in);
   Vector col(n_out);

   int intorder = 2*el1[0]->GetOrder();
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), intorder);
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);

      // Set the integration point in the face and the neighboring element
      Tr.SetAllIntPoints(&ip);

      // Access the neighboring element's integration point
      const IntegrationPoint &eip = Tr.GetElement1IntPoint();
      real_t w = ip.weight * Tr.Weight();
      EvalPoint(el1, Tr, eip, prm, hn_norm);
      for (int d = 0; d < dim; d++) { uq[d] = u(d); nq[d] = nor(d); }

      for (int n = 0; n < n_in; n++)
      {
         for (int d = 0; d < dim; d++)
         {
            dk[d] = (n == d) ? 1.0 : 0.0;
            for (int j = 0; j < dim; j++)
            {
               dgk[d][j] = (n == dim + d*dim + j) ? 1.0 : 0.0;
            }
         }
         dkp = (n == n_in - 1) ? 1.0 : 0.0;
         rbvms_weakbc_jvp(&prm, hn_norm, uq, nq, dk, dgk, dkp, drv, drg, dqv);
         for (int d = 0; d < dim; d++)
         {
            tan(d, n) = drv[d];
            for (int j = 0; j < dim; j++) { tan(dim + d*dim + j, n) = drg[d][j]; }
         }
         tan(n_out - 1, n) = dqv;
      }

      // Velocity trial functions (b, c)
      for (int c = 0; c < dim; c++)
      {
         for (int b = 0; b < dof_u; b++)
         {
            for (int o = 0; o < n_out; o++)
            {
               real_t v = sh_u(b)*tan(o, c);
               for (int j = 0; j < dim; j++) { v += shg_u(b,j)*tan(o, dim + c*dim + j); }
               col(o) = w*v;
            }
            for (int d = 0; d < dim; d++)
            {
               for (int a = 0; a < dof_u; a++)
               {
                  real_t v = sh_u(a)*col(d);
                  for (int j = 0; j < dim; j++) { v += shg_u(a,j)*col(dim + d*dim + j); }
                  mat_wu(a + d*dof_u, b + c*dof_u) += v;
               }
            }
            for (int a = 0; a < dof_p; a++)
            {
               mat_qu(a, b + c*dof_u) += sh_p(a)*col(n_out - 1);
            }
         }
      }
      // Pressure trial functions b
      for (int b = 0; b < dof_p; b++)
      {
         for (int o = 0; o < n_out; o++) { col(o) = w*sh_p(b)*tan(o, n_in - 1); }
         for (int d = 0; d < dim; d++)
         {
            for (int a = 0; a < dof_u; a++)
            {
               real_t v = sh_u(a)*col(d);
               for (int j = 0; j < dim; j++) { v += shg_u(a,j)*col(dim + d*dim + j); }
               mat_wp(a + d*dof_u, b) += v;
            }
         }
      }
   }
}


// Compute a norm for each component
void NewtonSystemSolver::Norms(const Vector &r, Vector& lnorm) const
{
   lnorm.SetSize(nvar);
   // r may be valid only on the device (e.g. after r -= b)
   real_t *rh = const_cast<real_t *>(r.HostRead());
   for (int i = 0; i < nvar; ++i)
   {
      Vector r_i(rh + bOffsets[i], bOffsets[i+1] - bOffsets[i]);
#ifdef MFEM_USE_MPI
      if (parallel)
      {
         lnorm[i] = sqrt(InnerProduct(MPI_COMM_WORLD, r_i, r_i));
      }
      else
#endif
      {
         lnorm[i] = sqrt(r_i*r_i);
      }
      MFEM_VERIFY(IsFinite(lnorm[i]), "norm[" << i << "] = " << lnorm[i]);
   }
}

// Newton solver with a convergence check on each component
void NewtonSystemSolver::Mult(const Vector &b, Vector &x) const
{
   MFEM_VERIFY(oper != NULL, "the Operator is not set (use SetOperator).");
   MFEM_VERIFY(prec != NULL, "the Solver is not set (use SetSolver).");

   int it = 0;
   Vector norm0(nvar), norm(nvar), norm_goal(nvar);
   const bool have_b = (b.Size() == Height());

   if (!iterative_mode)
   {
      x = 0.0;
   }

   ProcessNewState(x);

   oper->Mult(x, r);
   if (have_b)
   {
      r -= b;
   }

   //   initial_norm
   Norms(r, norm0);
   norm = norm0;

   if (print_options.first_and_last && !print_options.iterations)
   {
      mfem::out << "Newton iteration " << std::setw(3) << it <<"\n"
                << " ||r||\n";
      for (int i = 0; i < nvar; ++i)
      {
         mfem::out<<std::setw(8)<<std::defaultfloat<<std::setprecision(4)
                  <<norm0[i]<<" %\n";
      }
   }

   for (int i = 0; i < nvar; ++i)
   {
      norm_goal[i] = std::max(rel_tol*norm0[i], abs_tol);
   }
   prec->iterative_mode = false;

   // x_{i+1} = x_i - [DF(x_i)]^{-1} [F(x_i)-b]
   for (it = 0; true; it++)
   {
      if (print_options.iterations)
      {
         mfem::out << "Newton iteration " << std::setw(3) << it <<"\n"
                   << " ||r||  \t"<< "||r||/||r_0||\n";
         for (int i = 0; i < nvar; ++i)
         {
            mfem::out<<std::setw(8)<<std::defaultfloat<<std::setprecision(4)
                     <<norm[i]<<"\t"
                     <<std::setw(8)<<std::fixed<<std::setprecision(2)
                     <<100*norm[i]/norm0[i]<<" %\n";
         }
      }
      Monitor(it, -1.0, r, x);
      converged = true;
      for (int i = 0; i < nvar; ++i)
      {
         if (norm[i] > norm_goal[i])
         {
            converged = false;
         }
      }
      if (converged) { break; }

      if (it >= max_iter)
      {
         converged = false;
         break;
      }

      grad = &oper->GetGradient(x);
      prec->SetOperator(*grad);

      if (lin_rtol_type)
      {
         AdaptiveLinRtolPreSolve(x, it, norm.Norml2());
      }

      prec->Mult(r, c); // c = [DF(x_i)]^{-1} [F(x_i)-b]

      if (lin_rtol_type)
      {
         AdaptiveLinRtolPostSolve(c, r, it, norm.Norml2());
      }

      const real_t c_scale = ComputeScalingFactor(x, b);
      if (c_scale == 0.0)
      {
         converged = false;
         break;
      }
      add(x, -c_scale, c, x);

      ProcessNewState(x);

      oper->Mult(x, r);
      if (have_b)
      {
         r -= b;
      }

      Norms(r, norm);
   }

   final_iter = it;
   final_norm = norm.Norml2();

   if (print_options.summary || (!converged && print_options.warnings) ||
       print_options.first_and_last)
   {
      mfem::out << "Newton iteration " << std::setw(3) << it <<"\n"
                << " ||r||  \t"<< "||r||/||r_0||\n";
      for (int i = 0; i < nvar; ++i)
      {
         mfem::out<<std::setw(8)<<std::defaultfloat<<std::setprecision(4)
                  <<norm[i]<<"\t"
                  <<std::setw(8)<<std::fixed<<std::setprecision(2)
                  <<100*norm[i]/norm0[i]<<" %\n";
      }
   }
   if (!converged && (print_options.summary || print_options.warnings))
   {
      mfem::out << "Newton: No convergence!\n";
   }
}


