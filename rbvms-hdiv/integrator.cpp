// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

#include "integrator.hpp"
#ifdef MFEM_USE_CEED
#include "qf_rbvms_hdiv_ceed.h"
#endif

namespace rbvms_hdiv
{

namespace
{

// Number of pointwise inputs of the tangent: velocity rate value, gradient
// and Hessian, pressure rate value and gradient.
int NumInputs(int dim)
{
   return dim + dim*dim + dim*(dim*(dim+1))/2 + 1 + dim;
}

// Number of pointwise outputs: coefficients of w, grad w and q.
int NumOutputs(int dim) { return dim + dim*dim + 1; }

// Unit direction number n of the tangent.
void UnitDirection(int dim, int n, HdivDirection &d)
{
   const int nh = (dim*(dim+1))/2;
   for (int i = 0; i < HDIV_MAX_DIM; i++)
   {
      d.k[i] = d.gkp[i] = 0.0;
      for (int j = 0; j < HDIV_MAX_DIM; j++) { d.gk[i][j] = 0.0; }
      for (int h = 0; h < HDIV_MAX_NH; h++) { d.hk[i][h] = 0.0; }
   }
   d.kp = 0.0;
   if (n < dim) { d.k[n] = 1.0; return; }
   n -= dim;
   if (n < dim*dim) { d.gk[n/dim][n%dim] = 1.0; return; }
   n -= dim*dim;
   if (n < dim*nh) { d.hk[n/nh][n%nh] = 1.0; return; }
   n -= dim*nh;
   if (n == 0) { d.kp = 1.0; return; }
   d.gkp[n-1] = 1.0;
}

// Copy the metric tensor G = J^{-T} J^{-1} into a fixed-size array.
void GetMetric(ElementTransformation &T, DenseMatrix &Gij,
               double G[HDIV_MAX_DIM][HDIV_MAX_DIM])
{
   MultAtB(T.InverseJacobian(), T.InverseJacobian(), Gij);
   for (int i = 0; i < Gij.Height(); i++)
   {
      for (int j = 0; j < Gij.Width(); j++) { G[i][j] = Gij(i,j); }
   }
}

} // anonymous namespace

const IntegrationRule &GetRule(Geometry::Type geom, int p)
{
   return IntRules.Get(geom, 2*p + 2);
}

// Constructor
RBVMSIntegrator::RBVMSIntegrator(VectorCoefficient &force_,
                                 const HdivParams &prm_)
   : c_force(force_), prm(prm_), dim(force_.GetVDim())
{
   MFEM_VERIFY(dim == 2 || dim == 3, "Only implemented for 2D and 3D");
   prm.dim = dim;
   Gij.SetSize(dim);
   f.SetSize(dim);
}

// Size the shape function data
void RBVMSIntegrator::InitElement(const Array<const FiniteElement *> &el,
                                  const ElementTransformation &Tr)
{
   MFEM_VERIFY(el.Size() == 2, "Incorrect number of blocks");
   MFEM_VERIFY(Tr.GetSpaceDim() == dim, "Not defined on manifold meshes");
   MFEM_VERIFY(el[0]->GetMapType() == FiniteElement::H_DIV,
               "The velocity must be an H(div) element");
   const int nh = (dim*(dim+1))/2;
   const int dof_u = el[0]->GetDof();
   const int dof_p = el[1]->GetDof();
   shu.SetSize(dof_u, dim);
   dshu.SetSize(dof_u, dim, dim);
   if (prm.hess) { hshu.SetSize(dof_u, dim, nh); }
   sh_p.SetSize(dof_p);
   shg_p.SetSize(dof_p, dim);
   prm.dt = dt;
}

// Evaluate the shape functions and the state at the integration point
void RBVMSIntegrator::EvalPoint(const Array<const FiniteElement *> &el,
                                ElementTransformation &Tr,
                                const Array<const Vector *> &elsol,
                                const Array<const Vector *> &elrate,
                                HdivPoint &s,
                                double G[HDIV_MAX_DIM][HDIV_MAX_DIM],
                                double fq[HDIV_MAX_DIM])
{
   const int nh = (dim*(dim+1))/2;
   const int dof_u = el[0]->GetDof();
   const Vector &xu = *elsol[0], &ku = *elrate[0], &xp = *elsol[1];

   GetMetric(Tr, Gij, G);
   c_force.Eval(f, Tr, Tr.GetIntPoint());
   for (int i = 0; i < dim; i++) { fq[i] = f(i); }

   el[0]->CalcPhysVShape(Tr, shu);
   el[0]->CalcPhysDVShape(Tr, dshu);
   if (prm.hess) { el[0]->CalcPhysVHessian(Tr, hshu); }
   el[1]->CalcPhysShape(Tr, sh_p);
   el[1]->CalcPhysDShape(Tr, shg_p);

   for (int i = 0; i < dim; i++)
   {
      double u = 0.0, k = 0.0;
      for (int a = 0; a < dof_u; a++)
      {
         u += xu(a)*shu(a,i);
         k += ku(a)*shu(a,i);
      }
      s.u[i] = u;
      s.k[i] = k;
      for (int j = 0; j < dim; j++)
      {
         double g = 0.0;
         for (int a = 0; a < dof_u; a++) { g += xu(a)*dshu(a,i,j); }
         s.gu[i][j] = g;
      }
      for (int h = 0; h < nh; h++)
      {
         double v = 0.0;
         if (prm.hess)
         {
            for (int a = 0; a < dof_u; a++) { v += xu(a)*hshu(a,i,h); }
         }
         s.hu[i][h] = v;
      }
   }
   s.p = sh_p*xp;
   for (int j = 0; j < dim; j++)
   {
      double g = 0.0;
      for (int a = 0; a < xp.Size(); a++) { g += xp(a)*shg_p(a,j); }
      s.gp[j] = g;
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
   const int dof_u = el[0]->GetDof();
   const int dof_p = el[1]->GetDof();
   elvec[0]->SetSize(dof_u);
   elvec[1]->SetSize(dof_p);
   *elvec[0] = 0.0;
   *elvec[1] = 0.0;
   Vector &ev_u = *elvec[0], &ev_p = *elvec[1];

   HdivPoint s;
   HdivResidual r;
   double G[HDIV_MAX_DIM][HDIV_MAX_DIM], fq[HDIV_MAX_DIM], cfl2;

   const IntegrationRule &ir = GetRule(el[0]->GetGeomType(),
                                       el[0]->GetOrder());
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetIntPoint(&ip);
      const real_t w = ip.weight*Tr.Weight();

      EvalPoint(el, Tr, elsol, elrate, s, G, fq);
      hdiv_residual(&prm, G, fq, s, r, cfl2);
      cfl = std::max(cfl, (real_t) sqrt(cfl2));

      for (int a = 0; a < dof_u; a++)
      {
         real_t v = 0.0;
         for (int i = 0; i < dim; i++)
         {
            v += shu(a,i)*r.rv[i];
            for (int j = 0; j < dim; j++) { v += dshu(a,i,j)*r.rg[i][j]; }
         }
         ev_u(a) += w*v;
      }
      for (int a = 0; a < dof_p; a++) { ev_p(a) += w*sh_p(a)*r.qv; }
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
   const int nh = (dim*(dim+1))/2;
   const int dof_u = el[0]->GetDof();
   const int dof_p = el[1]->GetDof();
   for (int i = 0; i < 2; i++)
   {
      for (int j = 0; j < 2; j++)
      {
         elmats(i,j)->SetSize(el[i]->GetDof(), el[j]->GetDof());
         *elmats(i,j) = 0.0;
      }
   }
   DenseMatrix &mat_wu = *elmats(0,0);
   DenseMatrix &mat_wp = *elmats(0,1);
   DenseMatrix &mat_qu = *elmats(1,0);
   DenseMatrix &mat_qp = *elmats(1,1);

   // Pointwise tangent: column n holds the outputs (rv, rg, qv) for the unit
   // input direction n (k, grad k, hess k, kp, grad kp).
   const int n_in = NumInputs(dim), n_out = NumOutputs(dim);
   const int o_rg = dim, o_qv = dim + dim*dim;
   const int i_gk = dim, i_hk = dim + dim*dim, i_kp = i_hk + dim*nh;
   const int i_gkp = i_kp + 1;
   tangent.SetSize(n_out, n_in);
   col.SetSize(n_out);

   HdivPoint s;
   HdivDirection d;
   HdivResidual dr;
   double G[HDIV_MAX_DIM][HDIV_MAX_DIM], fq[HDIV_MAX_DIM];

   // Test the outputs in col with the shapes, into column b of mat_w, mat_q
   auto test = [&](DenseMatrix &mat_w, DenseMatrix &mat_q, int b)
   {
      for (int a = 0; a < dof_u; a++)
      {
         real_t v = 0.0;
         for (int i = 0; i < dim; i++)
         {
            v += shu(a,i)*col(i);
            for (int j = 0; j < dim; j++)
            {
               v += dshu(a,i,j)*col(o_rg + i*dim + j);
            }
         }
         mat_w(a,b) += v;
      }
      for (int a = 0; a < dof_p; a++) { mat_q(a,b) += sh_p(a)*col(o_qv); }
   };

   const IntegrationRule &ir = GetRule(el[0]->GetGeomType(),
                                       el[0]->GetOrder());
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetIntPoint(&ip);
      const real_t w = ip.weight*Tr.Weight();

      EvalPoint(el, Tr, elsol, elrate, s, G, fq);

      tangent = 0.0;
      for (int n = 0; n < n_in; n++)
      {
         if (!prm.hess && n >= i_hk && n < i_kp) { continue; }
         UnitDirection(dim, n, d);
         hdiv_jvp(&prm, G, fq, s, d, dr);
         for (int i = 0; i < dim; i++)
         {
            tangent(i, n) = dr.rv[i];
            for (int j = 0; j < dim; j++)
            {
               tangent(o_rg + i*dim + j, n) = dr.rg[i][j];
            }
         }
         tangent(o_qv, n) = dr.qv;
      }

      // Velocity trial functions
      for (int b = 0; b < dof_u; b++)
      {
         for (int o = 0; o < n_out; o++)
         {
            real_t v = 0.0;
            for (int c = 0; c < dim; c++)
            {
               v += shu(b,c)*tangent(o, c);
               for (int j = 0; j < dim; j++)
               {
                  v += dshu(b,c,j)*tangent(o, i_gk + c*dim + j);
               }
               if (prm.hess)
               {
                  for (int h = 0; h < nh; h++)
                  {
                     v += hshu(b,c,h)*tangent(o, i_hk + c*nh + h);
                  }
               }
            }
            col(o) = w*v;
         }
         test(mat_wu, mat_qu, b);
      }

      // Pressure trial functions
      for (int b = 0; b < dof_p; b++)
      {
         for (int o = 0; o < n_out; o++)
         {
            real_t v = sh_p(b)*tangent(o, i_kp);
            for (int j = 0; j < dim; j++)
            {
               v += shg_p(b,j)*tangent(o, i_gkp + j);
            }
            col(o) = w*v;
         }
         test(mat_wp, mat_qp, b);
      }
   }
}

bool RBVMSIntegrator::GetCeedInfo(const Array<FiniteElementSpace *> &fes,
                                  ceed::TimeDepIntegratorInfo &info)
{
#ifdef MFEM_USE_CEED
   MFEM_VERIFY(fes.Size() == 2 && fes[0]->GetVDim() == 1 &&
               fes[0]->FEColl()->GetMapType(dim) == FiniteElement::H_DIV,
               "invalid spaces");
   if (fes[0]->GetNE() == 0) { return false; }

   ceed_ctx.assign(sizeof(HdivCeedContext), 0);
   HdivCeedContext &c = *reinterpret_cast<HdivCeedContext *>(ceed_ctx.data());
   c.prm = prm;

   info.residual_loc = hdiv_res_qf_loc;
   info.jacobian_loc = hdiv_jac_qf_loc;
   info.residual_qf = hdiv_res_qf;
   info.jacobian_qf = hdiv_jac_qf;
   info.state.resize(2); info.rate.resize(2); info.dir.resize(2);
   info.state[0].value = info.state[0].grad = true;
   info.state[0].hess = prm.hess;
   info.rate[0].value = true;
   info.dir[0] = info.state[0];
   info.state[1].value = info.state[1].grad = true;
   info.dir[1] = info.state[1];
   info.test_value.assign(2, true);
   info.test_grad = {true, false};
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
   info.rule = [](const Array<const FiniteElement *> &fe,
                  ElementTransformation &) -> const IntegrationRule &
   {
      return GetRule(fe[0]->GetGeomType(), fe[0]->GetOrder());
   };
   return true;
#else
   return false;
#endif
}

// Constructor
WeakBCIntegrator::WeakBCIntegrator(VectorCoefficient &sol_u,
                                   const HdivParams &prm_)
   : c_sol_u(sol_u), prm(prm_), dim(sol_u.GetVDim())
{
   prm.dim = dim;
   nor.SetSize(dim);
   hn.SetSize(dim);
   ug.SetSize(dim);
}

// Evaluate the shape functions and the fields at the face point
void WeakBCIntegrator::EvalPoint(const Array<const FiniteElement *> &el,
                                 FaceElementTransformations &Tr,
                                 const Vector &elsol_u,
                                 double u[HDIV_MAX_DIM],
                                 double gu[HDIV_MAX_DIM][HDIV_MAX_DIM],
                                 double ugq[HDIV_MAX_DIM],
                                 double nq[HDIV_MAX_DIM], double &hn_norm)
{
   ElementTransformation &Tr1 = *Tr.Elem1;
   const int dof_u = el[0]->GetDof();

   CalcOrtho(Tr.Jacobian(), nor);
   nor /= nor.Norml2();
   Tr1.InverseJacobian().Mult(nor, hn);
   hn_norm = hn.Norml2();
   c_sol_u.Eval(ug, Tr1, Tr.GetElement1IntPoint());

   el[0]->CalcPhysVShape(Tr1, shu);
   el[0]->CalcPhysDVShape(Tr1, dshu);
   for (int i = 0; i < dim; i++)
   {
      nq[i] = nor(i);
      ugq[i] = ug(i);
      double v = 0.0;
      for (int a = 0; a < dof_u; a++) { v += elsol_u(a)*shu(a,i); }
      u[i] = v;
      for (int j = 0; j < dim; j++)
      {
         double g = 0.0;
         for (int a = 0; a < dof_u; a++) { g += elsol_u(a)*dshu(a,i,j); }
         gu[i][j] = g;
      }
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
   const int dof_u = el1[0]->GetDof();
   elvec[0]->SetSize(dof_u);
   elvec[1]->SetSize(el1[1]->GetDof());
   *elvec[0] = 0.0;
   *elvec[1] = 0.0;
   shu.SetSize(dof_u, dim);
   dshu.SetSize(dof_u, dim, dim);
   prm.dt = dt;

   double u[HDIV_MAX_DIM], gu[HDIV_MAX_DIM][HDIV_MAX_DIM], ugq[HDIV_MAX_DIM];
   double nq[HDIV_MAX_DIM], rv[HDIV_MAX_DIM], rg[HDIV_MAX_DIM][HDIV_MAX_DIM];
   double hn_norm;

   const IntegrationRule &ir = GetRule(Tr.GetGeometryType(),
                                       el1[0]->GetOrder());
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetAllIntPoints(&ip);
      const real_t w = ip.weight*Tr.Weight();

      EvalPoint(el1, Tr, *elsol[0], u, gu, ugq, nq, hn_norm);
      hdiv_weakbc_residual(&prm, hn_norm, u, gu, ugq, nq, rv, rg);
      for (int a = 0; a < dof_u; a++)
      {
         real_t v = 0.0;
         for (int i = 0; i < dim; i++)
         {
            v += shu(a,i)*rv[i];
            for (int j = 0; j < dim; j++) { v += dshu(a,i,j)*rg[i][j]; }
         }
         (*elvec[0])(a) += w*v;
      }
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
   const int dof_u = el1[0]->GetDof();
   for (int i = 0; i < 2; i++)
   {
      for (int j = 0; j < 2; j++)
      {
         elmats(i,j)->SetSize(el1[i]->GetDof(), el1[j]->GetDof());
         *elmats(i,j) = 0.0;
      }
   }
   DenseMatrix &mat_wu = *elmats(0,0);
   shu.SetSize(dof_u, dim);
   dshu.SetSize(dof_u, dim, dim);
   prm.dt = dt;

   double u[HDIV_MAX_DIM], gu[HDIV_MAX_DIM][HDIV_MAX_DIM], ugq[HDIV_MAX_DIM];
   double nq[HDIV_MAX_DIM], hn_norm;
   double dk[HDIV_MAX_DIM], dgk[HDIV_MAX_DIM][HDIV_MAX_DIM];
   double drv[HDIV_MAX_DIM], drg[HDIV_MAX_DIM][HDIV_MAX_DIM];

   // Tangent: column n for the unit input n (dk, then dgk)
   const int n_in = dim + dim*dim, n_out = dim + dim*dim;
   DenseMatrix T(n_out, n_in);
   Vector out(n_out);

   const IntegrationRule &ir = GetRule(Tr.GetGeometryType(),
                                       el1[0]->GetOrder());
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetAllIntPoints(&ip);
      const real_t w = ip.weight*Tr.Weight();

      EvalPoint(el1, Tr, *elsol[0], u, gu, ugq, nq, hn_norm);
      for (int n = 0; n < n_in; n++)
      {
         for (int i = 0; i < HDIV_MAX_DIM; i++)
         {
            dk[i] = 0.0;
            for (int j = 0; j < HDIV_MAX_DIM; j++) { dgk[i][j] = 0.0; }
         }
         if (n < dim) { dk[n] = 1.0; }
         else { dgk[(n-dim)/dim][(n-dim)%dim] = 1.0; }
         hdiv_weakbc_jvp(&prm, hn_norm, u, gu, ugq, nq, dk, dgk, drv, drg);
         for (int i = 0; i < dim; i++)
         {
            T(i, n) = drv[i];
            for (int j = 0; j < dim; j++) { T(dim + i*dim + j, n) = drg[i][j]; }
         }
      }

      for (int b = 0; b < dof_u; b++)
      {
         for (int o = 0; o < n_out; o++)
         {
            real_t v = 0.0;
            for (int c = 0; c < dim; c++)
            {
               v += shu(b,c)*T(o, c);
               for (int j = 0; j < dim; j++)
               {
                  v += dshu(b,c,j)*T(o, dim + c*dim + j);
               }
            }
            out(o) = w*v;
         }
         for (int a = 0; a < dof_u; a++)
         {
            real_t v = 0.0;
            for (int i = 0; i < dim; i++)
            {
               v += shu(a,i)*out(i);
               for (int j = 0; j < dim; j++)
               {
                  v += dshu(a,i,j)*out(dim + i*dim + j);
               }
            }
            mat_wu(a,b) += v;
         }
      }
   }
}

// Evaluate the Schur complement scaling
real_t SchurScaleCoefficient::Eval(ElementTransformation &T,
                                   const IntegrationPoint &ip)
{
   const int dim = T.GetSpaceDim();
   Gij.SetSize(dim);
   MultAtB(T.InverseJacobian(), T.InverseJacobian(), Gij);
   const real_t dt = integ.GetTimeStep();
   if (type == Type::STOKES) { return dt/mu; }
   const real_t h2 = dim/Gij.Trace();
   return dt/(mu + rho*h2/dt);
}

// Constructor
JacobianPreconditioner::JacobianPreconditioner(const Array<int> &offsets_,
                                               Solver *mom_pc_,
                                               ParFiniteElementSpace &p_space,
                                               Coefficient &schur_scale)
   : Solver(offsets_.Last()), offsets(offsets_), mom_pc(mom_pc_),
     schur_form(&p_space), schur_solver(p_space.GetComm())
{
   MFEM_VERIFY(offsets.Size() == 3, "Wrong number of offsets");
   schur_form.AddDomainIntegrator(new MassIntegrator(schur_scale));
   schur_solver.iterative_mode = false;
   schur_solver.SetRelTol(1e-4);
   schur_solver.SetMaxIter(100);
   schur_solver.SetPrintLevel(-1);
   schur_solver.SetPreconditioner(schur_smoother);
   tmp0.SetSize(offsets[1] - offsets[0]);
   tmp1.SetSize(offsets[2] - offsets[1]);
   tmp2.SetSize(offsets[1] - offsets[0]);
}

// Set up the preconditioners for the Jacobian blocks
void JacobianPreconditioner::SetOperator(const Operator &op)
{
   const BlockOperator &J = dynamic_cast<const BlockOperator &>(op);
   mom_pc->SetOperator(J.GetBlock(0,0));
   G = &J.GetBlock(0,1);
   D = &J.GetBlock(1,0);

   schur_form.Update();
   schur_form.Assemble();
   schur_form.Finalize();
   schur_mat.reset(schur_form.ParallelAssemble());
   schur_solver.SetOperator(*schur_mat); // also sets up schur_smoother
}

// Apply the block LU preconditioner (see rbvms-ls-hdiv)
void JacobianPreconditioner::Mult(const Vector &x, Vector &y) const
{
   const int nu = offsets[1], np = offsets[2] - offsets[1];
   const Vector xu(const_cast<real_t *>(x.GetData()), nu);
   const Vector xp(const_cast<real_t *>(x.GetData()) + nu, np);
   Vector yu(y.GetData(), nu), yp(y.GetData() + nu, np);

   mom_pc->Mult(xu, yu);        // u = K^-1 f
   tmp1 = xp;
   tmp1.Neg();
   D->AddMult(yu, tmp1);        // tmp = -g + D u
   schur_solver.Mult(tmp1, yp); // p = S^-1 (-g + D u)
   G->Mult(yp, tmp0);
   mom_pc->Mult(tmp0, tmp2);
   yu -= tmp2;                  // u = u - K^-1 G p
}

} // namespace rbvms_hdiv
