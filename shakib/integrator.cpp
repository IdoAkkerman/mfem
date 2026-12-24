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
#ifdef MFEM_USE_CEED
#include "qf_shakib_ceed.h"
#endif
#include <cmath>
#include <limits>

namespace shakib
{

// ---------------------------------------------------------------------------
// Constraints
// ---------------------------------------------------------------------------
void Constraints::Set(int i, int mask, int prio, const double g[5])
{
   if (idx[i] >= 0)
   {
      NodeBC &b = bc[idx[i]];
      if (b.prio > prio) { return; }
      if (b.prio == prio) { mask |= b.mask; }
      b.mask = mask; b.prio = prio;
      for (int k = 0; k < 5; k++) { b.g[k] = g[k]; }
      return;
   }
   NodeBC b;
   b.mask = mask; b.prio = prio;
   for (int k = 0; k < 5; k++) { b.g[k] = g[k]; }
   idx[i] = (int) bc.size();
   bc.push_back(b);
}

int Constraints::DepSlots(int mask, int dep[4]) const
{
   int n = 0;
   MFEM_VERIFY(!((mask & BC_RHO) && (mask & BC_P)),
               "rho and p cannot both be prescribed at a node");
   if (P.set == SHK_SET_U)
   {
      if (mask & BC_RHO) { dep[n++] = 0; }
      if (mask & BC_U1) { dep[n++] = 1; }
      if (mask & BC_U2) { dep[n++] = 2; }
      if (mask & BC_T) { dep[n++] = 3; }
      if (mask & BC_P) { dep[n++] = (mask & BC_T) ? 0 : 3; }
   }
   else
   {
      if (mask & (BC_RHO | BC_P)) { dep[n++] = 0; }
      if (mask & BC_U1) { dep[n++] = 1; }
      if (mask & BC_U2) { dep[n++] = 2; }
      if (mask & BC_T) { dep[n++] = 3; }
   }
   return n;
}

static void prim5(const ShkParams &P, const double Y[4], double q[5],
                  double dq[5][4])
{
   typedef shk_dual<double> D;
   for (int s = 0; s < 4; s++)
   {
      D Yd[4];
      for (int c = 0; c < 4; c++) { Yd[c] = shk_mk<double>(Y[c], c == s ? 1.0 : 0.0); }
      ShkPrim<D> qd;
      shk_prim(&P, Yd, qd);
      const D v[5] = { qd.rho, qd.u[0], qd.u[1], qd.T, qd.p };
      for (int k = 0; k < 5; k++)
      {
         dq[k][s] = v[k].d;
         if (s == 0) { q[k] = v[k].v; }
      }
   }
}

bool Constraints::Apply(int i, double Y[4], double S[4][4]) const
{
   const NodeBC &b = Get(i);
   int dep[4];
   const int n = DepSlots(b.mask, dep);
   int qk[5], m = 0;
   for (int k = 0; k < 5; k++) { if (b.mask & (1 << k)) { qk[m++] = k; } }
   MFEM_VERIFY(m == n, "internal error in Constraints::Apply");
   for (int a = 0; a < 4; a++)
   {
      for (int c = 0; c < 4; c++) { S[a][c] = (a == c); }
   }
   if (n == 0) { return true; }
   int isdep[4] = {0, 0, 0, 0};
   for (int l = 0; l < n; l++) { isdep[dep[l]] = 1; }

   double q[5], dq[5][4], Jd[4][4], r[4], dx[4];
   bool ok = false;
   for (int it = 0; it < 50; it++)
   {
      prim5(P, Y, q, dq);
      for (int k = 0; k < n; k++)
      {
         r[k] = q[qk[k]] - b.g[qk[k]];
         for (int l = 0; l < n; l++) { Jd[k][l] = dq[qk[k]][dep[l]]; }
      }
      if (!shk_solve(n, Jd, r, dx)) { return false; }
      // step halving: keep the state admissible (rho, T > 0 and finite) and
      // do not increase the scaled residual
      double r0 = 0.0;
      // velocity scale: sqrt(p/rho) (or |u| + 1e-300 for the incompressible EOS)
      const double vsc = (P.eos == SHK_EOS_INC) ?
                         fabs(q[1]) + fabs(q[2]) + fabs(b.g[1]) + fabs(b.g[2]) + 1e-300
                         : sqrt(fabs(q[4]/q[0])) + 1e-300;
      for (int k = 0; k < n; k++)
      {
         const double sc = (qk[k] == 1 || qk[k] == 2) ? vsc
                           : fabs(b.g[qk[k]]) + fabs(q[qk[k]]) + 1e-300;
         r0 += r[k]*r[k]/(sc*sc);
      }
      double Ys[4] = { Y[0], Y[1], Y[2], Y[3] }, lam = 1.0;
      for (int ls = 0; ls < 30; ls++, lam *= 0.5)
      {
         for (int l = 0; l < n; l++) { Y[dep[l]] = Ys[dep[l]] - lam*dx[l]; }
         double qt[5], dqt[5][4];
         prim5(P, Y, qt, dqt);
         bool adm = qt[0] > 0.0 && qt[3] > 0.0 && std::isfinite(qt[4])
                    && (P.eos == SHK_EOS_INC || qt[4] > 0.0);
         if (!adm) { continue; }
         double r1 = 0.0;
         for (int k = 0; k < n; k++)
         {
            const double rk = qt[qk[k]] - b.g[qk[k]];
            const double sc = (qk[k] == 1 || qk[k] == 2) ? vsc
                              : fabs(b.g[qk[k]]) + fabs(q[qk[k]]) + 1e-300;
            r1 += rk*rk/(sc*sc);
         }
         if (r1 <= r0 || r0 < 1e-28) { break; }
      }
      double nx = 0.0, ny = 0.0;
      for (int l = 0; l < n; l++)
      {
         nx += lam*lam*dx[l]*dx[l];
         ny += Y[dep[l]]*Y[dep[l]];
      }
      if (!std::isfinite(nx)) { return false; }
      if (nx <= 1e-30*ny || nx == 0.0) { ok = true; break; }
   }
   if (!ok) { return false; }
   prim5(P, Y, q, dq);
   for (int k = 0; k < n; k++)
   {
      for (int l = 0; l < n; l++) { Jd[k][l] = dq[qk[k]][dep[l]]; }
   }
   // dY_d/dY_f = -Jd^{-1} dq/dY_f
   for (int f = 0; f < 4; f++)
   {
      if (isdep[f]) { continue; }
      double rhs[4], x[4];
      for (int k = 0; k < n; k++) { rhs[k] = -dq[qk[k]][f]; }
      if (!shk_solve(n, Jd, rhs, x)) { return false; }
      for (int l = 0; l < n; l++) { S[dep[l]][f] = x[l]; }
   }
   for (int l = 0; l < n; l++) { S[dep[l]][dep[l]] = 0.0; }
   return true;
}

void Constraints::MarkEssential(const Array<FiniteElementSpace*> &fes,
                                Array<Array<int>*> &marker) const
{
   for (int s = 0; s < 3; s++)
   {
      marker[s]->SetSize(fes[s]->GetVSize());
      *marker[s] = 0;
   }
   for (int i = 0; i < (int) idx.size(); i++)
   {
      if (idx[i] < 0) { continue; }
      int dep[4];
      const int n = DepSlots(bc[idx[i]].mask, dep);
      for (int l = 0; l < n; l++)
      {
         switch (dep[l])
         {
            case 0: (*marker[0])[fes[0]->DofToVDof(i, 0)] = 1; break;
            case 1: (*marker[1])[fes[1]->DofToVDof(i, 0)] = 1; break;
            case 2: (*marker[1])[fes[1]->DofToVDof(i, 1)] = 1; break;
            default: (*marker[2])[fes[2]->DofToVDof(i, 0)] = 1; break;
         }
      }
   }
}

// ---------------------------------------------------------------------------
// IntegratorBase
// ---------------------------------------------------------------------------
void IntegratorBase::Gather(int elem, const Array<const FiniteElement *> &el,
                            const Array<const Vector *> &elfun,
                            const Array<const Vector *> &elrate)
{
   nd = el[0]->GetDof();
   MFEM_ASSERT(el[1]->GetDof() == nd && el[2]->GetDof() == nd,
               "all blocks must use the same scalar space");
   Ye.SetSize(nd, 4);
   Yo.SetSize(nd, 4);
   const Vector &f0 = *elfun[0], &f1 = *elfun[1], &f2 = *elfun[2];
   const Vector &r0 = *elrate[0], &r1 = *elrate[1], &r2 = *elrate[2];
   for (int a = 0; a < nd; a++)
   {
      Ye(a, 0) = f0[a]; Ye(a, 1) = f1[a]; Ye(a, 2) = f1[nd + a]; Ye(a, 3) = f2[a];
      Yo(a, 0) = f0[a] - dt*r0[a];
      Yo(a, 1) = f1[a] - dt*r1[a];
      Yo(a, 2) = f1[nd + a] - dt*r1[nd + a];
      Yo(a, 3) = f2[a] - dt*r2[a];
   }
   hasS.assign(nd, 0);
   Sn.resize(16*nd);
   if (!cons) { return; }
   fes0->GetElementDofs(elem, dofs);
   for (int a = 0; a < nd; a++)
   {
      if (!cons->Has(dofs[a])) { continue; }
      double Y[4] = { Ye(a, 0), Ye(a, 1), Ye(a, 2), Ye(a, 3) };
      double S[4][4];
      if (!cons->Apply(dofs[a], Y, S))
      {
         for (int c = 0; c < 4; c++) { Y[c] = std::numeric_limits<double>::quiet_NaN(); }
      }
      for (int c = 0; c < 4; c++)
      {
         Ye(a, c) = Y[c];
         for (int d = 0; d < 4; d++) { Sn[16*a + 4*c + d] = S[c][d]; }
      }
      hasS[a] = 1;
   }
}

void IntegratorBase::ScatterVec(DenseMatrix &Re, const Array<Vector *> &elvec)
{
   for (int a = 0; a < nd; a++)
   {
      if (!hasS[a] || cons->rows) { continue; }
      const double *S = &Sn[16*a];
      // free rows: S^T R; dependent rows (zero column of S) keep their own
      // residual: they are essential in the solve, and their value is the
      // boundary reaction used for the consistent fluxes ([S] 5.3)
      double r[4];
      for (int d = 0; d < 4; d++)
      {
         bool dep = true;
         for (int c = 0; c < 4; c++) { if (S[4*c + d] != 0.0) { dep = false; } }
         if (dep) { r[d] = Re(a, d); continue; }
         r[d] = 0.0;
         for (int c = 0; c < 4; c++) { r[d] += S[4*c + d]*Re(a, c); }
      }
      for (int d = 0; d < 4; d++) { Re(a, d) = r[d]; }
   }
   elvec[0]->SetSize(nd);
   elvec[1]->SetSize(2*nd);
   elvec[2]->SetSize(nd);
   for (int a = 0; a < nd; a++)
   {
      (*elvec[0])[a] = Re(a, 0);
      (*elvec[1])[a] = Re(a, 1);
      (*elvec[1])[nd + a] = Re(a, 2);
      (*elvec[2])[a] = Re(a, 3);
   }
}

static inline void comp_loc(int c, int a, int nd, int &blk, int &loc)
{
   switch (c)
   {
      case 0: blk = 0; loc = a; break;
      case 1: blk = 1; loc = a; break;
      case 2: blk = 1; loc = nd + a; break;
      default: blk = 2; loc = a; break;
   }
}

void IntegratorBase::ScatterMat(DenseMatrix &Ke,
                                const Array2D<DenseMatrix *> &elmats)
{
   const int n = 4*nd;
   // K <- S^T K S, node blocks
   for (int a = 0; a < nd; a++)
   {
      if (!hasS[a]) { continue; }
      const double *S = &Sn[16*a];
      // rows of node a: K(4a+d, :) = sum_c S[c][d] K(4a+c, :) (rows = 0),
      // or the raw free rows (rows = 1; dependent rows are essential)
      for (int col = 0; col < n && !cons->rows; col++)
      {
         double r[4];
         for (int d = 0; d < 4; d++)
         {
            r[d] = 0.0;
            for (int c = 0; c < 4; c++) { r[d] += S[4*c + d]*Ke(4*a + c, col); }
         }
         for (int d = 0; d < 4; d++) { Ke(4*a + d, col) = r[d]; }
      }
      // columns of node a: K(:, 4a+d) = sum_c K(:, 4a+c) S[c][d]
      for (int row = 0; row < n; row++)
      {
         double r[4];
         for (int d = 0; d < 4; d++)
         {
            r[d] = 0.0;
            for (int c = 0; c < 4; c++) { r[d] += Ke(row, 4*a + c)*S[4*c + d]; }
         }
         for (int d = 0; d < 4; d++) { Ke(row, 4*a + d) = r[d]; }
      }
   }
   const int sz[3] = { nd, 2*nd, nd };
   for (int i = 0; i < 3; i++)
   {
      for (int j = 0; j < 3; j++)
      {
         elmats(i, j)->SetSize(sz[i], sz[j]);
         *elmats(i, j) = 0.0;
      }
   }
   for (int a = 0; a < nd; a++)
   {
      for (int c = 0; c < 4; c++)
      {
         int bi, li;
         comp_loc(c, a, nd, bi, li);
         for (int b = 0; b < nd; b++)
         {
            for (int d = 0; d < 4; d++)
            {
               int bj, lj;
               comp_loc(d, b, nd, bj, lj);
               (*elmats(bi, bj))(li, lj) += Ke(4*a + c, 4*b + d);
            }
         }
      }
   }
}

// Interpolate the state and its physical gradient at a point
static void interp(const DenseMatrix &Ye, const DenseMatrix &Yo,
                   const Vector &shape, const DenseMatrix &dshape,
                   double Y[4], double gY[4][2], double Yold[4])
{
   const int nd = shape.Size();
   for (int c = 0; c < 4; c++)
   {
      Y[c] = 0.0; Yold[c] = 0.0; gY[c][0] = 0.0; gY[c][1] = 0.0;
      for (int a = 0; a < nd; a++)
      {
         Y[c] += shape[a]*Ye(a, c);
         Yold[c] += shape[a]*Yo(a, c);
         gY[c][0] += dshape(a, 0)*Ye(a, c);
         gY[c][1] += dshape(a, 1)*Ye(a, c);
      }
   }
}

static void jac2(ElementTransformation &Tr, double J[2][2])
{
   const DenseMatrix &Jm = Tr.Jacobian();
   for (int i = 0; i < 2; i++)
   {
      for (int k = 0; k < 2; k++) { J[i][k] = Jm(i, k); }
   }
}

// Add the tested tangent w*(B_a^T D B_b) to Ke
static void add_tangent(const Vector &shape, const DenseMatrix &dshape,
                        const double D[SHK_NIN][SHK_NIN], double w,
                        DenseMatrix &Ke)
{
   const int nd = shape.Size();
   double ba[SHK_NIN], tmp[SHK_NIN];
   for (int a = 0; a < nd; a++)
   {
      for (int c = 0; c < 4; c++)
      {
         // test vector for (a,c): out index c -> N_a, 4+2c+j -> dN_a/dx_j
         for (int i = 0; i < SHK_NIN; i++)
         {
            tmp[i] = shape[a]*D[c][i] + dshape(a, 0)*D[4 + 2*c][i]
                     + dshape(a, 1)*D[4 + 2*c + 1][i];
         }
         for (int b = 0; b < nd; b++)
         {
            for (int d = 0; d < 4; d++)
            {
               double s = tmp[d]*shape[b] + tmp[4 + 2*d]*dshape(b, 0)
                          + tmp[4 + 2*d + 1]*dshape(b, 1);
               Ke(4*a + c, 4*b + d) += w*s;
            }
         }
      }
   }
   (void) ba;
}

// ---------------------------------------------------------------------------
// SlabConstIntegrator
// ---------------------------------------------------------------------------
void SlabConstIntegrator::AssembleElementVector(
   const Array<const FiniteElement *> &el, ElementTransformation &Tr,
   const Array<const Vector *> &elfun, const Array<const Vector *> &elrate,
   const Array<Vector *> &elvec)
{
   Gather(Tr.ElementNo, el, elfun, elrate);
   Re.SetSize(nd, 4);
   Re = 0.0;
   shape.SetSize(nd);
   dshape.SetSize(nd, 2);
   ShkParams Pl = P;
   Pl.dt = dt;
   const IntegrationRule &ir = IntRules.Get(el[0]->GetGeomType(), qorder);
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetIntPoint(&ip);
      el[0]->CalcShape(ip, shape);
      el[0]->CalcPhysDShape(Tr, dshape);
      double Y[4], gY[4][2], Yold[4], J[2][2], rv[4], rg[4][2];
      interp(Ye, Yo, shape, dshape, Y, gY, Yold);
      jac2(Tr, J);
      ShkGeom G;
      shk_geom(J, &G);
      ShkDiag diag;
      if (!shk_residual(&Pl, &G, Y, gY, Yold, rv, rg, &diag))
      {
         fail++;
         for (int c = 0; c < 4; c++)
         {
            rv[c] = std::numeric_limits<double>::quiet_NaN();
            rg[c][0] = rg[c][1] = rv[c];
         }
      }
      nu_max = std::max(nu_max, diag.nu);
      const double w = ip.weight*Tr.Weight();
      for (int a = 0; a < nd; a++)
      {
         for (int c = 0; c < 4; c++)
         {
            Re(a, c) += w*(shape[a]*rv[c] + dshape(a, 0)*rg[c][0]
                           + dshape(a, 1)*rg[c][1]);
         }
      }
   }
   ScatterVec(Re, elvec);
}

void SlabConstIntegrator::AssembleElementGrad(
   const Array<const FiniteElement*> &el, ElementTransformation &Tr,
   const Array<const Vector *> &elfun, const Array<const Vector *> &elrate,
   const Array2D<DenseMatrix *> &elmats)
{
   Gather(Tr.ElementNo, el, elfun, elrate);
   Ke.SetSize(4*nd, 4*nd);
   Ke = 0.0;
   shape.SetSize(nd);
   dshape.SetSize(nd, 2);
   ShkParams Pl = P;
   Pl.dt = dt;
   const IntegrationRule &ir = IntRules.Get(el[0]->GetGeomType(), qorder);
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetIntPoint(&ip);
      el[0]->CalcShape(ip, shape);
      el[0]->CalcPhysDShape(Tr, dshape);
      double Y[4], gY[4][2], Yold[4], J[2][2], rv[4], rg[4][2];
      double D[SHK_NIN][SHK_NIN];
      interp(Ye, Yo, shape, dshape, Y, gY, Yold);
      jac2(Tr, J);
      ShkGeom G;
      shk_geom(J, &G);
      if (!shk_tangent(&Pl, &G, Y, gY, Yold, rv, rg, D, nullptr))
      {
         fail++;
         for (int i = 0; i < SHK_NIN; i++)
         {
            for (int k = 0; k < SHK_NIN; k++) { D[i][k] = 0.0; }
         }
      }
      // dR/dk = dt * dR/dY (the state moves with dt*k)
      add_tangent(shape, dshape, D, ip.weight*Tr.Weight()*dt, Ke);
   }
   ScatterMat(Ke, elmats);
}

// ---------------------------------------------------------------------------
// SlabConstIntegrator: libCEED path
// ---------------------------------------------------------------------------
bool SlabConstIntegrator::GetCeedInfo(const Array<FiniteElementSpace *> &fes,
                                      ceed::TimeDepIntegratorInfo &info)
{
#ifdef MFEM_USE_CEED
   MFEM_VERIFY(fes.Size() == 3 && fes[0]->GetVDim() == 1 &&
               fes[1]->GetVDim() == 2 && fes[2]->GetVDim() == 1,
               "SlabConstIntegrator: blocks (scalar, vdim 2, scalar) expected");
   MFEM_VERIFY(fes[0]->GetMesh()->Dimension() == 2, "2D only");
   const int nnd = fes[0]->GetNDofs();
   MFEM_VERIFY(fes[1]->GetNDofs() == nnd && fes[2]->GetNDofs() == nnd,
               "all blocks must use the same scalar space");
   // L-vector positions of the components of each node (block L-vector)
   const int o1 = fes[0]->GetVSize(), o2 = o1 + fes[1]->GetVSize();
   lpos.resize(4*nnd);
   for (int i = 0; i < nnd; i++)
   {
      lpos[4*i + 0] = fes[0]->DofToVDof(i, 0);
      lpos[4*i + 1] = o1 + fes[1]->DofToVDof(i, 0);
      lpos[4*i + 2] = o1 + fes[1]->DofToVDof(i, 1);
      lpos[4*i + 3] = o2 + fes[2]->DofToVDof(i, 0);
   }
   MFEM_VERIFY(!cons || cons->Size() == nnd, "constraint size mismatch");

   ceed_ctx.assign(sizeof(ShkCeedContext), 0);
   ShkCeedContext &c = *reinterpret_cast<ShkCeedContext *>(ceed_ctx.data());
   c.prm = P;

   info.residual_loc = shakib_res_qf_loc;
   info.jacobian_loc = shakib_jac_qf_loc;
   info.residual_qf = shakib_res_qf;
   info.jacobian_qf = shakib_jac_qf;
   // the tangent is stored at the linearization point (12 x 12 per point)
   info.n_qdata = SHK_CEED_NQD;
   info.linearize_loc = shakib_lin_qf_loc;
   info.linearize_qf = shakib_lin_qf;
   info.state.resize(3); info.rate.resize(3); info.dir.resize(3);
   for (int f = 0; f < 3; f++)
   {
      info.state[f].value = info.state[f].grad = true;
      info.rate[f].value = true;   // the old state, see map_state
      info.dir[f] = info.state[f];
   }
   info.test_value.assign(3, true);
   info.test_grad.assign(3, true);
   info.ctx = ceed_ctx.data();
   info.ctx_size = ceed_ctx.size();
   // The element Jacobian at the point, as jac2() on the CPU
   info.n_qcoeff = 4;
   info.qcoeff = [](ElementTransformation &T, const IntegrationPoint &ip,
                    real_t *out)
   {
      T.SetIntPoint(&ip);
      const DenseMatrix &Jm = T.Jacobian();
      for (int i = 0; i < 2; i++)
      {
         for (int k = 0; k < 2; k++) { out[2*i + k] = Jm(i, k); }
      }
   };
   info.qcoeff_time_dependent = false;
   const int qo = qorder;
   info.rule = [qo](const Array<const FiniteElement *> &fe,
                    ElementTransformation &) -> const IntegrationRule &
   {
      return IntRules.Get(fe[0]->GetGeomType(), qo);
   };
   info.map_state = [this](bool jac, real_t, real_t dt_, const Vector &x,
                           const Vector &k, Vector &xm, Vector &km)
   { CeedMapState(jac, dt_, x, k, xm, km); };
   if (cons)
   {
      info.map_dir = [this](const Vector &d, Vector &dm) { CeedMapDir(d, dm); };
      if (!cons->rows)
      {
         info.map_out = [this](bool jac, Vector &r) { CeedMapOut(jac, r); };
      }
   }
   return true;
#else
   MFEM_CONTRACT_VAR(fes);
   MFEM_CONTRACT_VAR(info);
   return false;
#endif
}

void SlabConstIntegrator::CeedMapState(bool jac, real_t dt_, const Vector &x,
                                       const Vector &k, Vector &xm, Vector &km)
{
#ifdef MFEM_USE_CEED
   // The parameters may change between steps (dt_tau, C_tau): refresh the
   // context, which the library copies before each operator application
   reinterpret_cast<ShkCeedContext *>(ceed_ctx.data())->prm = P;
#endif
   const int n = x.Size();
   const real_t *xh = x.HostRead(), *kh = k.HostRead();
   real_t *xmh = xm.HostWrite(), *kmh = km.HostWrite();
   // old state at the nodes, as Gather(): Yo = f - dt*r
   for (int i = 0; i < n; i++)
   {
      xmh[i] = xh[i];
      kmh[i] = xh[i] - dt_*kh[i];
   }
   if (!cons) { return; }
   std::vector<double> &Sv = jac ? S_lin : S_res;
   const int nnd = cons->Size();
   Sv.assign(16*nnd, 0.0);
   for (int i = 0; i < nnd; i++)
   {
      if (!cons->Has(i)) { continue; }
      const int *lp = &lpos[4*i];
      double Y[4] = { xh[lp[0]], xh[lp[1]], xh[lp[2]], xh[lp[3]] };
      double S[4][4];
      if (!cons->Apply(i, Y, S))
      {
         for (int c = 0; c < 4; c++) { Y[c] = std::numeric_limits<double>::quiet_NaN(); }
      }
      for (int c = 0; c < 4; c++)
      {
         xmh[lp[c]] = Y[c];
         for (int d = 0; d < 4; d++) { Sv[16*i + 4*c + d] = S[c][d]; }
      }
   }
}

void SlabConstIntegrator::CeedMapDir(const Vector &d, Vector &dm) const
{
   // J_red = J S at the constrained nodes (ScatterMat, columns)
   const int n = d.Size();
   const real_t *dh = d.HostRead();
   real_t *dmh = dm.HostWrite();
   for (int i = 0; i < n; i++) { dmh[i] = dh[i]; }
   const int nnd = cons->Size();
   for (int i = 0; i < nnd; i++)
   {
      if (!cons->Has(i)) { continue; }
      const int *lp = &lpos[4*i];
      const double *S = &S_lin[16*i];
      for (int c = 0; c < 4; c++)
      {
         double s = 0.0;
         for (int e = 0; e < 4; e++) { s += S[4*c + e]*dh[lp[e]]; }
         dmh[lp[c]] = s;
      }
   }
}

void SlabConstIntegrator::CeedMapOut(bool jac, Vector &r) const
{
   // -crows 0: S^T R at the constrained nodes (ScatterVec: the dependent rows
   // keep their raw residual; ScatterMat: all rows)
   real_t *rh = r.HostReadWrite();
   const std::vector<double> &Sv = jac ? S_lin : S_res;
   const int nnd = cons->Size();
   for (int i = 0; i < nnd; i++)
   {
      if (!cons->Has(i)) { continue; }
      const int *lp = &lpos[4*i];
      const double *S = &Sv[16*i];
      double R[4] = { rh[lp[0]], rh[lp[1]], rh[lp[2]], rh[lp[3]] }, o[4];
      for (int d = 0; d < 4; d++)
      {
         bool dep = !jac;
         for (int c = 0; c < 4 && dep; c++) { if (S[4*c + d] != 0.0) { dep = false; } }
         if (dep) { o[d] = R[d]; continue; }
         o[d] = 0.0;
         for (int c = 0; c < 4; c++) { o[d] += S[4*c + d]*R[c]; }
      }
      for (int d = 0; d < 4; d++) { rh[lp[d]] = o[d]; }
   }
}

// ---------------------------------------------------------------------------
// BoundaryIntegrator
// ---------------------------------------------------------------------------
void BoundaryIntegrator::AssembleFaceVector(
   const Array<const FiniteElement *> &el1,
   const Array<const FiniteElement *> &el2,
   FaceElementTransformations &Tr, const Array<const Vector *> &elfun,
   const Array<const Vector *> &elrate, const Array<Vector *> &elvect)
{
   Gather(Tr.Elem1No, el1, elfun, elrate);
   Re.SetSize(nd, 4);
   Re = 0.0;
   shape.SetSize(nd);
   dshape.SetSize(nd, 2);
   const ShkBdrData *B = &data[Tr.Attribute - 1];
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), 3);
   Vector nor(2);
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetAllIntPoints(&ip);
      const IntegrationPoint &eip = Tr.GetElement1IntPoint();
      el1[0]->CalcShape(eip, shape);
      el1[0]->CalcPhysDShape(*Tr.Elem1, dshape);
      CalcOrtho(Tr.Jacobian(), nor);
      const double nl = nor.Norml2();
      const double n[2] = { nor[0]/nl, nor[1]/nl };
      double Y[4], gY[4][2], Yold[4], f[4];
      interp(Ye, Yo, shape, dshape, Y, gY, Yold);
      shk_bdr_flux(&P, B, Y, gY, n, f);
      const double w = ip.weight*nl;
      for (int a = 0; a < nd; a++)
      {
         for (int c = 0; c < 4; c++) { Re(a, c) += w*shape[a]*f[c]; }
      }
   }
   ScatterVec(Re, elvect);
}

void BoundaryIntegrator::AssembleFaceGrad(
   const Array<const FiniteElement *>&el1,
   const Array<const FiniteElement *>&el2,
   FaceElementTransformations &Tr, const Array<const Vector *> &elfun,
   const Array<const Vector *> &elrate, const Array2D<DenseMatrix *> &elmats)
{
   Gather(Tr.Elem1No, el1, elfun, elrate);
   Ke.SetSize(4*nd, 4*nd);
   Ke = 0.0;
   shape.SetSize(nd);
   dshape.SetSize(nd, 2);
   const ShkBdrData *B = &data[Tr.Attribute - 1];
   const IntegrationRule &ir = IntRules.Get(Tr.GetGeometryType(), 3);
   Vector nor(2);
   double D[SHK_NIN][SHK_NIN];
   for (int i = 0; i < SHK_NIN; i++)
   {
      for (int k = 0; k < SHK_NIN; k++) { D[i][k] = 0.0; }
   }
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetAllIntPoints(&ip);
      const IntegrationPoint &eip = Tr.GetElement1IntPoint();
      el1[0]->CalcShape(eip, shape);
      el1[0]->CalcPhysDShape(*Tr.Elem1, dshape);
      CalcOrtho(Tr.Jacobian(), nor);
      const double nl = nor.Norml2();
      const double n[2] = { nor[0]/nl, nor[1]/nl };
      double Y[4], gY[4][2], Yold[4], f[4], Df[4][SHK_NIN];
      interp(Ye, Yo, shape, dshape, Y, gY, Yold);
      shk_bdr_tangent(&P, B, Y, gY, n, f, Df);
      for (int c = 0; c < 4; c++)
      {
         for (int k = 0; k < SHK_NIN; k++) { D[c][k] = Df[c][k]; }
      }
      add_tangent(shape, dshape, D, ip.weight*nl*dt, Ke);
   }
   ScatterMat(Ke, elmats);
}

} // namespace shakib
