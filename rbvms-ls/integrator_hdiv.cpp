// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

#include "integrator_hdiv.hpp"
#include "dist_solver.hpp"
#ifdef MFEM_USE_CEED
#include "qf_rbvms_ls_hdiv_ceed.h"
#endif

using namespace mfem;

namespace RBVMS_HDiv
{

// Pointwise parameters of the fluid
void FluidProperties::SetParams(int dim, LSHParams &prm) const
{
   prm.rho0 = rho0;
   prm.rho1 = rho1;
   prm.mu0 = mu0;
   prm.mu1 = mu1;
   prm.sharp = sharp ? 1 : 0;
   prm.hv_eps = Heaviside::eps;
   prm.hv_tiny = Heaviside::epsilon;
   prm.dim = dim;
}

// Copy the level set gradient and the metric to plain arrays
static void ToArrays(const Vector &grad_phi, const DenseMatrix &Gij,
                     double g[LSH_MAX_DIM], double G[LSH_MAX_DIM][LSH_MAX_DIM])
{
   const int dim = grad_phi.Size();
   for (int i = 0; i < dim; i++)
   {
      g[i] = grad_phi(i);
      for (int j = 0; j < dim; j++) { G[i][j] = Gij(i,j); }
   }
}

real_t FluidProperties::Rho(real_t phi, Vector &grad_phi,
                            DenseMatrix &Gij) const
{
   LSHParams prm = {};
   SetParams(grad_phi.Size(), prm);
   double g[LSH_MAX_DIM], G[LSH_MAX_DIM][LSH_MAX_DIM], rho, mu;
   ToArrays(grad_phi, Gij, g, G);
   lsh_props<double>(&prm, G, phi, g, rho, mu);
   return rho;
}

real_t FluidProperties::Mu(real_t phi, Vector &grad_phi,
                           DenseMatrix &Gij) const
{
   LSHParams prm = {};
   SetParams(grad_phi.Size(), prm);
   double g[LSH_MAX_DIM], G[LSH_MAX_DIM][LSH_MAX_DIM], rho, mu;
   ToArrays(grad_phi, Gij, g, G);
   lsh_props<double>(&prm, G, phi, g, rho, mu);
   return mu;
}

real_t FluidProperties::RhoDeriv(real_t phi, Vector &grad_phi,
                                 DenseMatrix &Gij) const
{
   LSHParams prm = {};
   SetParams(grad_phi.Size(), prm);
   double g[LSH_MAX_DIM], G[LSH_MAX_DIM][LSH_MAX_DIM];
   ToArrays(grad_phi, Gij, g, G);
   return lsh_rho_deriv(&prm, G, phi, g);
}

// Order of a split or cut rule for the velocity order p
int GetSplitRuleOrder(Geometry::Type geom, int p)
{
   return 2*Geometry::Dimension[geom]*p + 2;
}

// Standard or split integration rule for the velocity order p
const IntegrationRule &GetRule(Geometry::Type geom, int p, bool split)
{
   if (!split) { return IntRules.Get(geom, 2*p + 2); }
   return IntRules.GetSplitRule(geom, GetSplitRuleOrder(geom, p));
}

// Add w * BX_out * T(rows, cols) * BY^T to M, where BX_out is the first
// nrows columns of BX. Nothing is done if this part of T is zero.
static void AddBlock(real_t w, const DenseMatrix &BX, int row0, int nrows,
                     const DenseMatrix &T, const DenseMatrix &BY, int col0,
                     DenseMatrix &tmp, DenseMatrix &M)
{
   const int ncols = BY.Width();
   bool zero = true;
   for (int c = 0; c < ncols && zero; c++)
   {
      for (int r = 0; r < nrows && zero; r++) { zero = (T(row0+r, col0+c) == 0.0); }
   }
   if (zero) { return; }

   const int nx = BX.Height();
   tmp.SetSize(nx, ncols);
   tmp = 0.0;
   for (int c = 0; c < ncols; c++)
   {
      for (int r = 0; r < nrows; r++)
      {
         const real_t t = T(row0+r, col0+c);
         if (t == 0.0) { continue; }
         for (int a = 0; a < nx; a++) { tmp(a,c) += BX(a,r)*t; }
      }
   }
   AddMult_a_ABt(w, tmp, BY, M);
}

// Constructor
RBVMSIntegrator::RBVMSIntegrator(VectorCoefficient &force_,
                                 const FluidProperties &fluid_)
   : c_force(force_), fluid(fluid_), dim(force_.GetVDim()), prm()
{
   MFEM_VERIFY(dim == 2 || dim == 3, "Only implemented for 2D and 3D");
   Gij.SetSize(dim);
   fv.SetSize(dim);
}

// Pointwise parameters for the current time step
void RBVMSIntegrator::GetParams(LSHParams &p) const
{
   p = LSHParams();
   fluid.SetParams(dim, p);
   p.dt = dt;
   p.Cd = Cd;
   p.Ct = Ct;
   p.kdc0 = kdc0;
   p.kdc1 = kdc1;
   p.jac = jac_type;
}

// Check the element and size the shape function data
void RBVMSIntegrator::InitElement(const Array<const FiniteElement *> &el,
                                  const ElementTransformation &Tr)
{
   MFEM_VERIFY(el.Size() == 3, "Incorrect number of blocks");
   MFEM_VERIFY(Tr.GetSpaceDim() == dim, "Not defined on manifold meshes");

   const int dof_u = el[0]->GetDof();
   const int dof_p = el[1]->GetDof();
   const int dof_phi = el[2]->GetDof();

   shu.SetSize(dof_u, dim);
   dshu.SetSize(dof_u, dim, dim);
   div_shu.SetSize(dof_u);
   Bu.SetSize(dof_u, NU());
   Bp.SetSize(dof_p, 1 + dim);
   Bl.SetSize(dof_phi, 1 + dim);

   GetParams(prm);
}

// Shape functions and fields at the integration point
void RBVMSIntegrator::EvalPoint(const Array<const FiniteElement *> &el,
                                ElementTransformation &Tr,
                                const Array<const Vector *> &elsol,
                                const Array<const Vector *> &elrate,
                                LSHPoint &s, bool force)
{
   const int dof_u = el[0]->GetDof();
   const int nu = NU();

   // Metric tensor and force
   MultAtB(Tr.InverseJacobian(), Tr.InverseJacobian(), Gij);
   for (int i = 0; i < dim; i++)
   {
      f[i] = 0.0;
      for (int j = 0; j < dim; j++) { G[i][j] = Gij(i,j); }
   }
   if (force)
   {
      c_force.Eval(fv, Tr, Tr.GetIntPoint());
      for (int i = 0; i < dim; i++) { f[i] = fv(i); }
   }

   // Velocity: values, gradients and divergence of the shape functions
   el[0]->CalcPhysVShape(Tr, shu);
   el[0]->CalcPhysDivShape(Tr, div_shu);
   el[0]->CalcPhysDVShape(Tr, dshu);
   for (int a = 0; a < dof_u; a++)
   {
      for (int i = 0; i < dim; i++)
      {
         Bu(a,i) = shu(a,i);
         for (int j = 0; j < dim; j++) { Bu(a, dim + i*dim + j) = dshu(a,i,j); }
      }
      Bu(a, nu - 1) = div_shu(a);
   }

   const Vector &xu = *elsol[0], &ku = *elrate[0];
   for (int i = 0; i < dim; i++)
   {
      s.u[i] = s.k[i] = 0.0;
      for (int j = 0; j < dim; j++) { s.gu[i][j] = 0.0; }
   }
   s.divu = 0.0;
   for (int a = 0; a < dof_u; a++)
   {
      for (int i = 0; i < dim; i++)
      {
         s.u[i] += xu(a)*shu(a,i);
         s.k[i] += ku(a)*shu(a,i);
         for (int j = 0; j < dim; j++) { s.gu[i][j] += xu(a)*dshu(a,i,j); }
      }
      s.divu += xu(a)*div_shu(a);
   }

   // Pressure and level set: values and gradients
   auto scalar = [&](const FiniteElement &fe, DenseMatrix &B,
                     const Vector &x, const Vector *k, double &v,
                     double g[LSH_MAX_DIM], double *kv)
   {
      const int nd = fe.GetDof();
      Vector sh(B.GetColumn(0), nd);
      DenseMatrix dsh(nd, dim);
      fe.CalcPhysShape(Tr, sh);
      fe.CalcPhysDShape(Tr, dsh);
      v = sh*x;
      if (k) { *kv = sh*(*k); }
      for (int j = 0; j < dim; j++)
      {
         g[j] = 0.0;
         for (int a = 0; a < nd; a++)
         {
            B(a, 1 + j) = dsh(a,j);
            g[j] += x(a)*dsh(a,j);
         }
      }
   };
   scalar(*el[1], Bp, *elsol[1], nullptr, s.p, s.gp, nullptr);
   scalar(*el[2], Bl, *elsol[2], elrate[2], s.phi, s.gphi, &s.kphi);
}

// Test the momentum part of the pointwise residual
void RBVMSIntegrator::AddMomentum(real_t w, const LSHResidual &r,
                                  Vector &elvec_u)
{
   const int nu = NU();
   Vector ru(nu);
   for (int i = 0; i < dim; i++)
   {
      ru(i) = r.rv[i];
      for (int j = 0; j < dim; j++) { ru(dim + i*dim + j) = r.rg[i][j]; }
   }
   ru(nu - 1) = r.rdiv;
   Bu.AddMult_a(w, ru, elvec_u);
}

// Test the pointwise residual
void RBVMSIntegrator::AddResidual(real_t w, const LSHResidual &r,
                                  const Array<Vector *> &elvec)
{
   AddMomentum(w, r, *elvec[0]);

   Vector sh_p(Bp.GetColumn(0), Bp.Height());
   elvec[1]->Add(w*r.qv, sh_p);

   Vector rl(1 + dim);
   rl(0) = r.lv;
   for (int j = 0; j < dim; j++) { rl(1 + j) = r.lg[j]; }
   Bl.AddMult_a(w, rl, *elvec[2]);
}

// Jacobian at the integration point from the pointwise tangent
void RBVMSIntegrator::AddGrad(real_t w, const LSHPoint &s, int parts,
                              const Array2D<DenseMatrix *> &elmats)
{
   // Layout of the pointwise quantities: inputs (velocity, pressure, level
   // set) and outputs (momentum, continuity, level set)
   const int nu = NU(), ns = 1 + dim;
   const int in_off[4] = {0, nu, nu + ns, nu + 2*ns};
   const int out_off[4] = {0, nu, nu + 1, nu + 1 + ns};
   tang.SetSize(out_off[3], in_off[3]);

   // Tangent for unit directions of the inputs
   for (int c = 0; c < in_off[3]; c++)
   {
      LSHDirection d = {};
      if (c < dim) { d.k[c] = 1.0; }
      else if (c < nu - 1) { d.gk[(c - dim)/dim][(c - dim)%dim] = 1.0; }
      else if (c == nu - 1) { d.divk = 1.0; }
      else if (c == in_off[1]) { d.kp = 1.0; }
      else if (c < in_off[2]) { d.gkp[c - in_off[1] - 1] = 1.0; }
      else if (c == in_off[2]) { d.kphi = 1.0; }
      else { d.gkphi[c - in_off[2] - 1] = 1.0; }

      LSHResidual dr;
      lsh_jvp(&prm, G, f, s, d, parts, dr);
      for (int i = 0; i < dim; i++)
      {
         tang(i, c) = dr.rv[i];
         for (int j = 0; j < dim; j++) { tang(dim + i*dim + j, c) = dr.rg[i][j]; }
         tang(out_off[2] + 1 + i, c) = dr.lg[i];
      }
      tang(nu - 1, c) = dr.rdiv;
      tang(out_off[1], c) = dr.qv;
      tang(out_off[2], c) = dr.lv;
   }

   // Element matrices: test functions x tangent x trial functions
   const DenseMatrix *B[3] = {&Bu, &Bp, &Bl};
   const int nout[3] = {nu, 1, ns};
   for (int X = 0; X < 3; X++)
   {
      for (int Y = 0; Y < 3; Y++)
      {
         AddBlock(w, *B[X], out_off[X], nout[X], tang, *B[Y], in_off[Y], tmp,
                  *elmats(X,Y));
      }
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
   InitElement(el, Tr);
   for (int b = 0; b < 3; b++)
   {
      elvec[b]->SetSize(el[b]->GetDof());
      *elvec[b] = 0.0;
   }

   const IntegrationRule &ir = GetRule(el[0]->GetGeomType(),
                                       el[0]->GetOrder(), use_split_rule);

   LSHPoint s;
   LSHResidual r;
   for (int i = 0; i < ir.GetNPoints(); ++i)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);
      Tr.SetIntPoint(&ip);
      const real_t w = ip.weight * Tr.Weight();

      EvalPoint(el, Tr, elsol, elrate, s, true);
      lsh_residual(&prm, G, f, s, LSH_FLOW | LSH_LS, r);
      AddResidual(w, r, elvec);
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
   InitElement(el, Tr);
   for (int i = 0; i < 3; i++)
   {
      for (int j = 0; j < 3; j++)
      {
         elmats(i,j)->SetSize(el[i]->GetDof(), el[j]->GetDof());
         *elmats(i,j) = 0.0;
      }
   }

   const IntegrationRule &ir = GetRule(el[0]->GetGeomType(),
                                       el[0]->GetOrder(), use_split_rule);

   LSHPoint s;
   for (int i = 0; i < ir.GetNPoints(); ++i)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);
      Tr.SetIntPoint(&ip);
      const real_t w = ip.weight * Tr.Weight();

      EvalPoint(el, Tr, elsol, elrate, s, true);
      AddGrad(w, s, LSH_FLOW | LSH_LS, elmats);
   }
}

// libCEED path of the interior integrator
bool RBVMSIntegrator::GetCeedInfo(const Array<FiniteElementSpace *> &fes,
                                  ceed::TimeDepIntegratorInfo &info)
{
#ifdef MFEM_USE_CEED
   MFEM_VERIFY(fes.Size() == 3 && fes[0]->GetVDim() == 1 &&
               fes[0]->FEColl()->GetMapType(dim) == FiniteElement::H_DIV &&
               fes[1]->GetVDim() == 1 && fes[2]->GetVDim() == 1,
               "invalid spaces");
   if (fes[0]->GetNE() == 0) { return false; }

   ceed_ctx.assign(sizeof(LSHCeedContext), 0);
   LSHCeedContext &c = *reinterpret_cast<LSHCeedContext *>(ceed_ctx.data());
   GetParams(c.prm);

   info.residual_loc = lsh_res_qf_loc;
   info.jacobian_loc = lsh_jac_qf_loc;
   info.residual_qf = lsh_res_qf;
   info.jacobian_qf = lsh_jac_qf;
   info.state.resize(3); info.rate.resize(3); info.dir.resize(3);
   for (int s = 0; s < 3; s++)
   {
      info.state[s].value = info.state[s].grad = true;
      info.dir[s] = info.state[s];
   }
   info.rate[0].value = true;
   info.rate[2].value = true;
   info.test_value.assign(3, true);
   info.test_grad = {true, false, true};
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
   info.qcoeff_set_time = [this](real_t t) { c_force.SetTime(t); };
   const bool split = use_split_rule;
   info.rule = [split](const Array<const FiniteElement *> &fe,
                       ElementTransformation &) -> const IntegrationRule &
   {
      return GetRule(fe[0]->GetGeomType(), fe[0]->GetOrder(), split);
   };
   return true;
#else
   return false;
#endif
}

// Constructor
WeakBCIntegrator::WeakBCIntegrator(VectorCoefficient &sol_u,
                                   const FluidProperties &fluid_)
   : c_sol_u(sol_u), fluid(fluid_), dim(sol_u.GetVDim()), prm()
{
   Gij.SetSize(dim);
   g.SetSize(dim);
   nor.SetSize(dim);
}

// Size the data and set the parameters
void WeakBCIntegrator::Init(const Array<const FiniteElement *> &el)
{
   const int dof_u = el[0]->GetDof();
   const int dof_phi = el[2]->GetDof();
   shu.SetSize(dof_u, dim);
   dshu.SetSize(dof_u, dim, dim);
   Bu.SetSize(dof_u, dim + dim*dim);
   sh_phi.SetSize(dof_phi);
   Bl.SetSize(dof_phi, 1 + dim);

   prm = LSHParams();
   fluid.SetParams(dim, prm);
   prm.dt = dt;
   prm.Cb = Cb;
   prm.jac = jac_type;
}

// Compute the shape functions and the fields at the face point
void WeakBCIntegrator::EvalFields(const Array<const FiniteElement *> &el,
                                  FaceElementTransformations &Tr,
                                  const Array<const Vector *> &elsol,
                                  LSHBdrPoint &s, LSHBdrData &b)
{
   const int dof_u = el[0]->GetDof();
   const int dof_phi = el[2]->GetDof();
   ElementTransformation &Tr1 = *Tr.Elem1;

   // Geometry and boundary data
   MultAtB(Tr1.InverseJacobian(), Tr1.InverseJacobian(), Gij);
   CalcOrtho(Tr.Jacobian(), nor);
   nor /= nor.Norml2();
   c_sol_u.Eval(g, Tr1, Tr.GetElement1IntPoint());
   for (int i = 0; i < dim; i++)
   {
      b.g[i] = g(i);
      b.n[i] = nor(i);
      for (int j = 0; j < dim; j++) { b.G[i][j] = Gij(i,j); }
   }

   // Velocity
   el[0]->CalcPhysVShape(Tr1, shu);
   el[0]->CalcPhysDVShape(Tr1, dshu);
   const Vector &xu = *elsol[0];
   for (int i = 0; i < dim; i++)
   {
      s.u[i] = 0.0;
      for (int j = 0; j < dim; j++) { s.gu[i][j] = 0.0; }
   }
   for (int a = 0; a < dof_u; a++)
   {
      for (int i = 0; i < dim; i++)
      {
         Bu(a,i) = shu(a,i);
         s.u[i] += xu(a)*shu(a,i);
         for (int j = 0; j < dim; j++)
         {
            Bu(a, dim + i*dim + j) = dshu(a,i,j);
            s.gu[i][j] += xu(a)*dshu(a,i,j);
         }
      }
   }

   // Level set
   DenseMatrix shg_phi(dof_phi, dim);
   el[2]->CalcPhysShape(Tr1, sh_phi);
   el[2]->CalcPhysDShape(Tr1, shg_phi);
   s.phi = sh_phi*(*elsol[2]);
   for (int j = 0; j < dim; j++)
   {
      s.gphi[j] = 0.0;
      for (int a = 0; a < dof_phi; a++)
      {
         s.gphi[j] += (*elsol[2])(a)*shg_phi(a,j);
         Bl(a, 1 + j) = shg_phi(a,j);
      }
   }
   for (int a = 0; a < dof_phi; a++) { Bl(a,0) = sh_phi(a); }
}

// Test the pointwise residual
void WeakBCIntegrator::AddResidual(real_t w, const LSHBdrResidual &r,
                                   Vector &elvec_u)
{
   Vector ru(dim + dim*dim);
   for (int i = 0; i < dim; i++)
   {
      ru(i) = r.rv[i];
      for (int j = 0; j < dim; j++) { ru(dim + i*dim + j) = r.rg[i][j]; }
   }
   Bu.AddMult_a(w, ru, elvec_u);
}

// Assemble the residual vectors with the given rule
void WeakBCIntegrator::AssembleVector(
   const IntegrationRule &ir,
   const Array<const FiniteElement *> &el,
   FaceElementTransformations &Tr,
   const Array<const Vector *> &elsol,
   const Array<Vector *> &elvec)
{
   Init(el);
   for (int b = 0; b < 3; b++)
   {
      elvec[b]->SetSize(el[b]->GetDof());
      *elvec[b] = 0.0;
   }

   LSHBdrPoint s;
   LSHBdrData bd;
   LSHBdrResidual r;
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);
      Tr.SetAllIntPoints(&ip);
      const real_t w = ip.weight * Tr.Weight();

      EvalFields(el, Tr, elsol, s, bd);
      lsh_weakbc_residual(&prm, bd, s, r);
      AddResidual(w, r, *elvec[0]);
   }
}

// Assemble the gradient matrices with the given rule
void WeakBCIntegrator::AssembleGrad(
   const IntegrationRule &ir,
   const Array<const FiniteElement *> &el,
   FaceElementTransformations &Tr,
   const Array<const Vector *> &elsol,
   const Array2D<DenseMatrix *> &elmats)
{
   Init(el);
   for (int i = 0; i < 3; i++)
   {
      for (int j = 0; j < 3; j++)
      {
         elmats(i,j)->SetSize(el[i]->GetDof(), el[j]->GetDof());
         *elmats(i,j) = 0.0;
      }
   }

   // Inputs: velocity (values, gradients) and level set (value, gradient)
   const int nu = dim + dim*dim, nl = 1 + dim;
   tang.SetSize(nu, nu + nl);

   LSHBdrPoint s;
   LSHBdrData bd;
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);
      Tr.SetAllIntPoints(&ip);
      const real_t w = ip.weight * Tr.Weight();

      EvalFields(el, Tr, elsol, s, bd);
      for (int c = 0; c < nu + nl; c++)
      {
         LSHBdrDirection d = {};
         if (c < dim) { d.k[c] = 1.0; }
         else if (c < nu) { d.gk[(c - dim)/dim][(c - dim)%dim] = 1.0; }
         else if (c == nu) { d.kphi = 1.0; }
         else { d.gkphi[c - nu - 1] = 1.0; }
         LSHBdrResidual dr;
         lsh_weakbc_jvp(&prm, bd, s, d, dr);
         for (int r = 0; r < dim; r++)
         {
            tang(r, c) = dr.rv[r];
            for (int j = 0; j < dim; j++) { tang(dim + r*dim + j, c) = dr.rg[r][j]; }
         }
      }
      AddBlock(w, Bu, 0, nu, tang, Bu, 0, tmp, *elmats(0,0));
      AddBlock(w, Bu, 0, nu, tang, Bl, nu, tmp, *elmats(0,2));
   }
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
   AssembleVector(GetRule(Tr.GetGeometryType(), el1[0]->GetOrder(),
                          use_split_rule), el1, Tr, elsol, elvec);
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
   AssembleGrad(GetRule(Tr.GetGeometryType(), el1[0]->GetOrder(),
                        use_split_rule), el1, Tr, elsol, elmats);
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
                                               ParFiniteElementSpace &p_space,
                                               Coefficient &schur_scale)
   : Solver(offsets_.Last()),
     offsets(offsets_),
     up_offsets(VelocityPressureOffsets(offsets_)),
     mom_pc(mom_pc_), ls_pc(ls_pc_),
     schur_form(&p_space), schur_solver(p_space.GetComm()),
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
   schur_mat.reset(schur_form.ParallelAssemble());
   schur_solver.SetOperator(*schur_mat); // also sets up schur_smoother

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
