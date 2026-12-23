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

#include "timedep.hpp"
#include "timedep_qf.h"
#include "util.hpp"
#include "../../fespace.hpp"
#include "../../fe/fe_nurbs.hpp"
#include "../../../general/forall.hpp"
#include <cmath>
#include <cstring>
#include <map>

namespace mfem
{

namespace ceed
{

void TimeDepJacobian::AddMult(const Vector &x, Vector &y, const real_t a) const
{
   if (a == 1.0) { op.AddMultJacobian(x, y); return; }
   Vector t(y.Size());
   t.UseDevice(true);
   t = 0.0;
   op.AddMultJacobian(x, t);
   y.Add(a, t);
}

#ifdef MFEM_USE_CEED

namespace
{

CeedElemTopology GetTopology(Geometry::Type geom)
{
   switch (geom)
   {
      case Geometry::SEGMENT: return CEED_TOPOLOGY_LINE;
      case Geometry::TRIANGLE: return CEED_TOPOLOGY_TRIANGLE;
      case Geometry::SQUARE: return CEED_TOPOLOGY_QUAD;
      case Geometry::TETRAHEDRON: return CEED_TOPOLOGY_TET;
      case Geometry::CUBE: return CEED_TOPOLOGY_HEX;
      case Geometry::PRISM: return CEED_TOPOLOGY_PRISM;
      case Geometry::PYRAMID: return CEED_TOPOLOGY_PYRAMID;
      default: MFEM_ABORT("unsupported geometry");
   }
   return CEED_TOPOLOGY_LINE;
}

// Polynomial (unweighted) reference basis of @a fe at the points of @a ir:
// values, gradients and (if @a hess) Hessians.
void Tabulate(const FiniteElement &fe, const IntegrationRule &ir, bool hess,
              std::vector<double> &B, std::vector<double> &G,
              std::vector<double> &H)
{
   // NURBS: the polynomial basis (unit weights). The element weights are
   // restored below: NURBSExtension::LoadFE() does not reload them for the
   // element that is already loaded.
   const NURBSFiniteElement *nfe = dynamic_cast<const NURBSFiniteElement*>(&fe);
   Vector saved;
   if (nfe) { saved = nfe->Weights(); nfe->Weights() = 1.0; }
   const int P = fe.GetDof(), Q = ir.GetNPoints(), D = fe.GetDim();
   const int nh = (D*(D+1))/2;
   Vector shape(P);
   DenseMatrix dshape(P, D), hshape(P, nh);
   B.assign(Q*P, 0.0);
   G.assign(D*Q*P, 0.0);
   H.assign(hess ? nh*Q*P : 0, 0.0);
   for (int q = 0; q < Q; q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      fe.CalcShape(ip, shape);
      fe.CalcDShape(ip, dshape);
      for (int p = 0; p < P; p++)
      {
         B[q*P + p] = shape(p);
         for (int d = 0; d < D; d++) { G[(d*Q + q)*P + p] = dshape(p, d); }
      }
      if (hess)
      {
         fe.CalcHessian(ip, hshape);
         for (int p = 0; p < P; p++)
         {
            for (int h = 0; h < nh; h++) { H[(h*Q + q)*P + p] = hshape(p, h); }
         }
      }
   }
   if (nfe) { nfe->Weights() = saved; }
}

// Reference vector basis of the H(div) element @a fe at the points of @a ir,
// packed for EVAL_GRAD bases whose "derivative" a is reference component a
// (dim x Q x P each): T[0] the values, T[1+b] the derivatives d/dxi_b and
// (if @a hess) T[1+dim+h] the second derivatives, h in the ordering of
// FiniteElement::CalcHessian. One input then delivers all dim components, so
// an H(div) field costs 1 + dim (+ nh) QFunction inputs and 1 (+ dim) outputs.
void TabulateHdiv(const FiniteElement &fe, const IntegrationRule &ir,
                  bool hess, std::vector<std::vector<double>> &T)
{
   const int P = fe.GetDof(), Q = ir.GetNPoints(), D = fe.GetDim();
   const int nh = (D*(D+1))/2, nt = 1 + D + (hess ? nh : 0);
   DenseMatrix vshape(P, D);
   DenseTensor dvshape(P, D, D), hvshape;
   if (hess) { hvshape.SetSize(P, D, nh); }
   T.assign(nt, std::vector<double>(D*Q*P, 0.0));
   for (int q = 0; q < Q; q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      fe.CalcVShape(ip, vshape);
      fe.CalcDVShape(ip, dvshape);
      if (hess) { fe.CalcVHessian(ip, hvshape); }
      for (int a = 0; a < D; a++)
      {
         for (int p = 0; p < P; p++)
         {
            const int i = (a*Q + q)*P + p;
            T[0][i] = vshape(p, a);
            for (int b = 0; b < D; b++) { T[1 + b][i] = dvshape(p, a, b); }
            for (int h = 0; hess && h < nh; h++)
            {
               T[1 + D + h][i] = hvshape(p, a, h);
            }
         }
      }
   }
}

void AppendKey(std::vector<long long> &key, const std::vector<double> &v)
{
   for (double x : v) { key.push_back(llround(x*1e10)); }
}

// Fixed-key data of a CeedBasis created from tabulated matrices.
CeedBasis CreateBasis(CeedElemTopology topo, int ncomp, int P, int Q, int D,
                      const double *interp, const double *grad,
                      const IntegrationRule &ir)
{
   std::vector<double> qref(D*Q), qw(Q);
   for (int q = 0; q < Q; q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      const double x[3] = {ip.x, ip.y, ip.z};
      for (int d = 0; d < D; d++) { qref[d*Q + q] = x[d]; }
      qw[q] = ip.weight;
   }
   CeedBasis basis;
   PCeedChk(CeedBasisCreateH1(internal::ceed, topo, ncomp, P, Q, interp, grad,
                              qref.data(), qw.data(), &basis));
   return basis;
}

std::string Num(int s) { return std::to_string(s); }

} // anonymous namespace

/// Element group: elements with the same reference bases and rule.
struct TimeDepOperator::Group
{
   std::vector<int> elems;
   const IntegrationRule *ir = nullptr;
   Geometry::Type geom;
   int Q = 0;
   // Per field and for the residual (0) and Jacobian (1) stacked vectors:
   // value/grad basis, Hessian bases, restriction. R: output restriction.
   std::vector<CeedBasis> B[2], HA[2], HB[2], BO;
   // H(div) fields, [field][t]: packed bases (see TabulateHdiv), t = 0 the
   // vector value, 1..dim its reference derivatives, then its Hessian
   std::vector<std::vector<CeedBasis>> VB[2], VBO;
   std::vector<CeedElemRestriction> RZ[2], R;
   CeedElemRestriction geo_r = nullptr, qc_r = nullptr;
   CeedVector geo = nullptr, qc = nullptr;
   CeedOperator op[2] = {nullptr, nullptr};
   std::vector<real_t> qc_host;

   ~Group()
   {
      for (int j = 0; j < 2; j++)
      {
         for (auto v : {&B[j], &HA[j], &HB[j]})
         {
            for (CeedBasis &b : *v) { if (b) { CeedBasisDestroy(&b); } }
         }
         for (auto &w : VB[j])
         {
            for (CeedBasis &b : w) { if (b) { CeedBasisDestroy(&b); } }
         }
         for (CeedElemRestriction &r : RZ[j]) { if (r) { CeedElemRestrictionDestroy(&r); } }
         if (op[j]) { CeedOperatorDestroy(&op[j]); }
      }
      for (CeedBasis &b : BO) { if (b) { CeedBasisDestroy(&b); } }
      for (auto &w : VBO)
      {
         for (CeedBasis &b : w) { if (b) { CeedBasisDestroy(&b); } }
      }
      for (CeedElemRestriction &r : R) { if (r) { CeedElemRestrictionDestroy(&r); } }
      if (geo_r) { CeedElemRestrictionDestroy(&geo_r); }
      if (qc_r) { CeedElemRestrictionDestroy(&qc_r); }
      if (geo) { CeedVectorDestroy(&geo); }
      if (qc) { CeedVectorDestroy(&qc); }
   }
};

#endif // MFEM_USE_CEED

TimeDepOperator::TimeDepOperator(const Array<FiniteElementSpace*> &fes_,
                                 const Array<int> &offsets_,
                                 const TimeDepIntegratorInfo &info_,
                                 const Array<int> *elem_marker)
   : info(info_)
{
   fes.SetSize(fes_.Size());
   for (int s = 0; s < fes.Size(); s++) { fes[s] = fes_[s]; }
   offsets = offsets_;
#ifdef MFEM_USE_CEED
   MFEM_VERIFY(DeviceCanUseCeed(), "the device is not configured for libCEED");
   Setup(elem_marker);
#else
   MFEM_CONTRACT_VAR(elem_marker);
   MFEM_ABORT("MFEM must be built with MFEM_USE_CEED=YES to use libCEED.");
#endif
}

TimeDepOperator::~TimeDepOperator()
{
#ifdef MFEM_USE_CEED
   for (Group *g : groups) { delete g; }
   if (res_qf) { CeedQFunctionDestroy(&res_qf); }
   if (jac_qf) { CeedQFunctionDestroy(&jac_qf); }
   if (ctx) { CeedQFunctionContextDestroy(&ctx); }
   for (CeedVector *v : {&zr_ceed, &zj_ceed, &y_ceed})
   {
      if (*v) { CeedVectorDestroy(v); }
   }
#endif
}

int TimeDepOperator::GetNumGroups() const
{
#ifdef MFEM_USE_CEED
   return (int) groups.size();
#else
   return 0;
#endif
}

#ifdef MFEM_USE_CEED

void TimeDepOperator::Setup(const Array<int> *elem_marker)
{
   Ceed ceed = internal::ceed;
   const int nf = fes.Size();
   Mesh &mesh = *fes[0]->GetMesh();
   dim = mesh.Dimension();
   nh = (dim*(dim+1))/2;
   MFEM_VERIFY(mesh.SpaceDimension() == dim,
               "libCEED time-dependent forms: manifolds are not supported");
   MFEM_VERIFY((int) info.state.size() == nf && (int) info.rate.size() == nf &&
               (int) info.dir.size() == nf &&
               (int) info.test_value.size() == nf &&
               (int) info.test_grad.size() == nf,
               "TimeDepIntegratorInfo: wrong number of fields");
   MFEM_VERIFY(info.ctx_size >= sizeof(CeedTDHeader),
               "the context must start with a CeedTDHeader");
   MFEM_VERIFY(info.rule, "TimeDepIntegratorInfo: no integration rule");

   // Which fields need Hessians, which are rational, which are H(div)
   // (contravariant Piola map, not rational: the NURBS H(div) shapes are
   // polynomial)
   std::vector<bool> fhess(nf), frat(nf), fhdiv(nf);
   for (int s = 0; s < nf; s++)
   {
      fhess[s] = info.state[s].hess || info.rate[s].hess || info.dir[s].hess;
      hess_geo = hess_geo || fhess[s];
      fhdiv[s] = fes[s]->FEColl()->GetMapType(dim) == FiniteElement::H_DIV;
      MFEM_VERIFY(fes[s]->FEColl()->GetRangeType(dim) == FiniteElement::SCALAR
                  || fhdiv[s], "libCEED time-dependent forms: vector fields "
                  "must be H(div) fields");
      frat[s] = (fes[s]->GetNURBSext() != nullptr) && !fhdiv[s];
      if (frat[s]) { rational = true; rational_mask |= (1 << s); }
      if (fhdiv[s])
      {
         MFEM_VERIFY(fes[s]->GetVDim() == 1, "H(div) fields must have vdim 1");
         piola = true;
         piola2 = piola2 || fhess[s];
      }
      MFEM_VERIFY(fes[s]->GetVDim() <= CEEDTD_MAX_COMP,
                  "too many vector components");
   }

   // Group the elements and collect the dof weights of the rational fields
   wts.SetSize(offsets.Last());
   wts = 1.0;
   std::map<std::vector<long long>, int> keys;
   Array<int> dofs;
   Array<const FiniteElement*> fe(nf);
   std::vector<double> Bt, Gt, Ht;
   std::vector<std::vector<double>> Tv;
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      if (elem_marker && (*elem_marker)[mesh.GetAttribute(e)-1] == 0)
      {
         continue;
      }
      ElementTransformation &T = *mesh.GetElementTransformation(e);
      for (int s = 0; s < nf; s++) { fe[s] = fes[s]->GetFE(e); }
      const IntegrationRule &ir = info.rule(fe, T);
      std::vector<long long> key;
      key.push_back((long long) mesh.GetElementBaseGeometry(e));
      key.push_back((long long)(size_t) &ir);
      for (int s = 0; s < nf; s++)
      {
         const FiniteElement *f = fes[s]->GetFE(e);
         const NURBSFiniteElement *nfe =
            dynamic_cast<const NURBSFiniteElement*>(f);
         if (!nfe)
         {
            key.push_back((long long)(size_t) f);
            continue;
         }
         if (fhdiv[s])
         {
            // Polynomial vector basis (no weights) as the group key
            TabulateHdiv(*f, ir, fhess[s], Tv);
            for (const std::vector<double> &t : Tv) { AppendKey(key, t); }
            continue;
         }
         // Dof weights, then the polynomial basis as the group key
         fes[s]->GetElementDofs(e, dofs);
         const int vdim = fes[s]->GetVDim(), nd = fes[s]->GetNDofs();
         const bool bynodes = fes[s]->GetOrdering() == Ordering::byNODES;
         for (int p = 0; p < dofs.Size(); p++)
         {
            for (int c = 0; c < vdim; c++)
            {
               const int i = bynodes ? dofs[p] + c*nd : dofs[p]*vdim + c;
               wts(offsets[s] + i) = nfe->Weights()(p);
            }
         }
         Tabulate(*f, ir, fhess[s], Bt, Gt, Ht);
         AppendKey(key, Bt); AppendKey(key, Gt); AppendKey(key, Ht);
      }
      auto it = keys.find(key);
      int g;
      if (it == keys.end())
      {
         g = (int) groups.size();
         keys[key] = g;
         groups.push_back(new Group);
         groups[g]->ir = &ir;
         groups[g]->geom = mesh.GetElementBaseGeometry(e);
         groups[g]->Q = ir.GetNPoints();
      }
      else { g = it->second; }
      groups[g]->elems.push_back(e);
   }

   // Stacked work vectors: per field s, nct[j][s] components of nd dofs
   // (j = 0 residual, j = 1 Jacobian), see timedep_qf.h
   const CeedSize lsize = offsets.Last();
   std::vector<int> nct[2], zb[2];
   int zsize[2] = {0, 0};
   for (int j = 0; j < 2; j++)
   {
      nct[j].resize(nf); zb[j].resize(nf);
      for (int s = 0; s < nf; s++)
      {
         nct[j][s] = ceedtd_ncomp(fes[s]->GetVDim(), j, frat[s]);
         zb[j][s] = zsize[j];
         zsize[j] += nct[j][s]*fes[s]->GetNDofs();
      }
   }
   zr.SetSize(zsize[0]); zr.UseDevice(true); zr = 0.0;
   zj.SetSize(zsize[1]); zj.UseDevice(true); zj = 0.0;
   zr_x.SetSize(lsize); zr_k.SetSize(lsize);
   zj_x.SetSize(lsize); zj_k.SetSize(lsize); zj_d.SetSize(lsize);
   {
      Vector &zrh = zr, &zjh = zj;
      real_t *zr_h = zrh.HostReadWrite(), *zj_h = zjh.HostReadWrite();
      for (int s = 0; s < nf; s++)
      {
         const int nd = fes[s]->GetNDofs(), vdim = fes[s]->GetVDim();
         const bool bynodes = fes[s]->GetOrdering() == Ordering::byNODES;
         for (int dof = 0; dof < nd; dof++)
         {
            for (int c = 0; c < vdim; c++)
            {
               const int i = offsets[s] + (bynodes ? dof + c*nd : dof*vdim + c);
               zr_x[i] = zb[0][s] + c*nd + dof;
               zr_k[i] = zb[0][s] + (vdim + c)*nd + dof;
               zj_x[i] = zb[1][s] + c*nd + dof;
               zj_k[i] = zb[1][s] + (vdim + c)*nd + dof;
               zj_d[i] = zb[1][s] + (2*vdim + c)*nd + dof;
            }
            if (frat[s])
            {
               // The weight function W: the weights as the last component
               const int i = offsets[s] + (bynodes ? dof : dof*vdim);
               zr_h[zb[0][s] + (nct[0][s] - 1)*nd + dof] = wts(i);
               zj_h[zb[1][s] + (nct[1][s] - 1)*nd + dof] = wts(i);
            }
         }
      }
   }

   // Context
   ctx_data.resize(info.ctx_size);
   std::memcpy(ctx_data.data(), info.ctx, info.ctx_size);
   PCeedChk(CeedQFunctionContextCreate(ceed, &ctx));
   PCeedChk(CeedQFunctionContextSetData(ctx, CEED_MEM_HOST, CEED_COPY_VALUES,
                                        info.ctx_size, ctx_data.data()));

   // QFunctions
   const int QD0 = CEEDTD_GEO_SIZE(dim, hess_geo);
   const int QD = QD0 + (piola ? CEEDTD_PIOLA_SIZE(dim, piola2) : 0);
   for (int j = 0; j < 2; j++)
   {
      CeedQFunction &qf = j ? jac_qf : res_qf;
      PCeedChk(CeedQFunctionCreateInterior(
                  ceed, 1, j ? info.jacobian_qf : info.residual_qf,
                  (j ? info.jacobian_loc : info.residual_loc).c_str(), &qf));
      int n_in = 1, n_out = 0;
      PCeedChk(CeedQFunctionAddInput(qf, "geo", QD, CEED_EVAL_NONE));
      if (info.n_qcoeff > 0)
      {
         PCeedChk(CeedQFunctionAddInput(qf, "qc", info.n_qcoeff,
                                        CEED_EVAL_NONE));
         n_in++;
      }
      for (int s = 0; s < nf; s++)
      {
         const int nc = nct[j][s];
         if (fhdiv[s])
         {
            const int nt = 1 + dim + (fhess[s] ? nh : 0);
            for (int t = 0; t < nt; t++)
            {
               const std::string n = "z" + Num(s) + "t" + Num(t);
               PCeedChk(CeedQFunctionAddInput(qf, n.c_str(), nc*dim,
                                              CEED_EVAL_GRAD));
            }
            n_in += nt;
            continue;
         }
         const std::string n = "z" + Num(s);
         PCeedChk(CeedQFunctionAddInput(qf, n.c_str(), nc, CEED_EVAL_INTERP));
         PCeedChk(CeedQFunctionAddInput(qf, ("g" + n).c_str(), nc*dim,
                                        CEED_EVAL_GRAD));
         n_in += fhess[s] ? 4 : 2;
         if (fhess[s])
         {
            PCeedChk(CeedQFunctionAddInput(qf, ("ha" + n).c_str(), nc*dim,
                                           CEED_EVAL_GRAD));
            PCeedChk(CeedQFunctionAddInput(qf, ("hb" + n).c_str(), nc*dim,
                                           CEED_EVAL_GRAD));
         }
      }
      for (int s = 0; s < nf; s++)
      {
         const int vdim = fes[s]->GetVDim();
         const bool tg = info.test_grad[s];
         if (fhdiv[s])
         {
            // The value output is needed for the gradient (Piola map)
            const int nt = (info.test_value[s] || tg ? 1 : 0) + (tg ? dim : 0);
            for (int t = 0; t < nt; t++)
            {
               const std::string n = "v" + Num(s) + "t" + Num(t);
               PCeedChk(CeedQFunctionAddOutput(qf, n.c_str(), dim,
                                               CEED_EVAL_GRAD));
            }
            n_out += nt;
            continue;
         }
         const bool tv = info.test_value[s] || (frat[s] && tg);
         if (tv) { PCeedChk(CeedQFunctionAddOutput(qf, ("v" + Num(s)).c_str(), vdim, CEED_EVAL_INTERP)); }
         if (tg) { PCeedChk(CeedQFunctionAddOutput(qf, ("gv" + Num(s)).c_str(), vdim*dim, CEED_EVAL_GRAD)); }
         n_out += (tv ? 1 : 0) + (tg ? 1 : 0);
      }
      // CeedOperatorDestroy (libCEED 1.1.2) visits input_fields[i] and
      // output_fields[i] for all i < n_in + n_out, both arrays have
      // CEED_FIELD_MAX entries.
      MFEM_VERIFY(n_in + n_out <= 16, "the integrator needs " << n_in
                  << " QFunction inputs and " << n_out << " outputs; libCEED "
                  "allows at most 16 fields in total (fewer fields, or no "
                  "Hessians, are needed)");
      PCeedChk(CeedQFunctionSetContext(qf, ctx));
   }

   // Ceed vectors (arrays set at each application)
   PCeedChk(CeedVectorCreate(ceed, zsize[0], &zr_ceed));
   PCeedChk(CeedVectorCreate(ceed, zsize[1], &zj_ceed));
   PCeedChk(CeedVectorCreate(ceed, lsize, &y_ceed));

   // Groups: bases, restrictions, geometry, operators
   for (Group *gp : groups)
   {
      Group &g = *gp;
      const int Q = g.Q, ne = (int) g.elems.size();
      const IntegrationRule &ir = *g.ir;
      const CeedElemTopology topo = GetTopology(g.geom);
      for (int j = 0; j < 2; j++)
      {
         g.B[j].assign(nf, nullptr); g.HA[j].assign(nf, nullptr);
         g.HB[j].assign(nf, nullptr); g.RZ[j].assign(nf, nullptr);
      }
      g.BO.assign(nf, nullptr); g.R.assign(nf, nullptr);
      for (int j = 0; j < 2; j++)
      {
         g.VB[j].resize(nf);
      }
      g.VBO.resize(nf);
      const int e0 = g.elems[0];
      for (int s = 0; s < nf; s++)
      {
         const FiniteElement &f = *fes[s]->GetFE(e0);
         const int P = f.GetDof(), vdim = fes[s]->GetVDim();
         if (fhdiv[s])
         {
            TabulateHdiv(f, ir, fhess[s], Tv);
            const int nt = (int) Tv.size();
            std::vector<double> zero(Q*P, 0.0);
            for (int j = 0; j < 2; j++)
            {
               g.VB[j][s].assign(nt, nullptr);
               for (int t = 0; t < nt; t++)
               {
                  g.VB[j][s][t] = CreateBasis(topo, nct[j][s], P, Q, dim,
                                              zero.data(), Tv[t].data(), ir);
               }
            }
            g.VBO[s].assign(1 + dim, nullptr);
            for (int t = 0; t <= dim; t++)
            {
               g.VBO[s][t] = CreateBasis(topo, 1, P, Q, dim, zero.data(),
                                         Tv[t].data(), ir);
            }
         }
         else
         {
            Tabulate(f, ir, fhess[s], Bt, Gt, Ht);
            std::vector<double> HAg(dim*Q*P, 0.0), HBg(dim*Q*P, 0.0), zero(Q*P, 0.0);
            if (fhess[s])
            {
               for (int h = 0; h < nh; h++)
               {
                  double *dst = (h < dim) ? &HAg[h*Q*P] : &HBg[(h - dim)*Q*P];
                  std::memcpy(dst, &Ht[h*Q*P], sizeof(double)*Q*P);
               }
            }
            for (int j = 0; j < 2; j++)
            {
               const int nc = nct[j][s];
               g.B[j][s] = CreateBasis(topo, nc, P, Q, dim, Bt.data(), Gt.data(), ir);
               if (fhess[s])
               {
                  g.HA[j][s] = CreateBasis(topo, nc, P, Q, dim, zero.data(), HAg.data(), ir);
                  g.HB[j][s] = CreateBasis(topo, nc, P, Q, dim, zero.data(), HBg.data(), ir);
               }
            }
            g.BO[s] = CreateBasis(topo, vdim, P, Q, dim, Bt.data(), Gt.data(), ir);
         }
         // Restrictions: output (block L-vector) and stacked vectors
         const int nd = fes[s]->GetNDofs();
         const bool bynodes = fes[s]->GetOrdering() == Ordering::byNODES;
         std::vector<CeedInt> off(ne*P), offz[2];
         offz[0].resize(ne*P); offz[1].resize(ne*P);
         for (int i = 0; i < ne; i++)
         {
            fes[s]->GetElementDofs(g.elems[i], dofs);
            MFEM_VERIFY(dofs.Size() == P, "inconsistent element dofs");
            for (int p = 0; p < P; p++)
            {
               const int dof = dofs[p];
               MFEM_VERIFY(dof >= 0, "oriented dofs are not supported");
               off[i*P + p] = offsets[s] + (bynodes ? dof : dof*vdim);
               offz[0][i*P + p] = zb[0][s] + dof;
               offz[1][i*P + p] = zb[1][s] + dof;
            }
         }
         PCeedChk(CeedElemRestrictionCreate(ceed, ne, P, vdim,
                                            bynodes ? nd : 1, lsize,
                                            CEED_MEM_HOST, CEED_COPY_VALUES,
                                            off.data(), &g.R[s]));
         for (int j = 0; j < 2; j++)
         {
            PCeedChk(CeedElemRestrictionCreate(ceed, ne, P, nct[j][s], nd,
                                               zsize[j], CEED_MEM_HOST,
                                               CEED_COPY_VALUES,
                                               offz[j].data(), &g.RZ[j][s]));
         }
      }

      // Geometry, computed with the element transformations
      std::vector<double> geo((size_t) ne*Q*QD);
      DenseMatrix lhm(nh);
      Vector mult(nh);
      Array<int> map(dim*dim);
      if (dim == 3)
      {
         const int m3[9] = {0, 1, 2, 1, 3, 4, 2, 4, 5};
         for (int i = 0; i < 9; i++) { map[i] = m3[i]; }
      }
      else if (dim == 2)
      {
         map[0] = 0; map[1] = 1; map[2] = 1; map[3] = 2;
      }
      else { map[0] = 0; }
      for (int i = 0; i < ne; i++)
      {
         ElementTransformation &T = *mesh.GetElementTransformation(g.elems[i]);
         for (int q = 0; q < Q; q++)
         {
            const IntegrationPoint &ip = ir.IntPoint(q);
            T.SetIntPoint(&ip);
            double *gq = &geo[(size_t) i*Q*QD];
            int o = 0;
            gq[(o++)*Q + q] = ip.weight*T.Weight();
            const DenseMatrix &iJ = T.InverseJacobian();
            for (int r = 0; r < dim; r++)
            {
               for (int c = 0; c < dim; c++) { gq[(o++)*Q + q] = iJ(r, c); }
            }
            if (hess_geo)
            {
               // As FiniteElement::CalcPhysHessian
               const DenseMatrix &Th = T.Hessian();
               const bool curved = Th.FNorm2() > 1e-10;
               for (int d = 0; d < dim; d++)
               {
                  for (int h = 0; h < nh; h++)
                  {
                     gq[(o++)*Q + q] = curved ? Th(d, h) : 0.0;
                  }
               }
               const DenseMatrix &J = T.Jacobian();
               lhm = 0.0;
               for (int a = 0; a < dim; a++)
                  for (int b = 0; b < dim; b++)
                     for (int c = 0; c < dim; c++)
                        for (int d = 0; d < dim; d++)
                        {
                           lhm(map[a*dim+b], map[c*dim+d]) += J(a,c)*J(b,d);
                        }
               mult = 0.0;
               for (int a = 0; a < dim*dim; a++) { mult[map[a]]++; }
               lhm.InvRightScaling(mult);
               lhm.Invert();
               for (int r = 0; r < nh; r++)
               {
                  for (int c = 0; c < nh; c++) { gq[(o++)*Q + q] = lhm(r, c); }
               }
            }
            if (piola)
            {
               // As VectorFiniteElement::CalcPhysDVShape_RT/CalcPhysVHessian_RT
               MFEM_ASSERT(o == QD0, "invalid geometry layout");
               gq[(o++)*Q + q] = 1.0/T.Weight();
               const DenseMatrix &Jm = T.Jacobian();
               for (int r = 0; r < dim; r++)
               {
                  for (int c = 0; c < dim; c++) { gq[(o++)*Q + q] = Jm(r, c); }
               }
               const DenseMatrix &d2x = T.Hessian();
               for (int r = 0; r < dim; r++)
               {
                  for (int h = 0; h < nh; h++) { gq[(o++)*Q + q] = d2x(r, h); }
               }
               if (piola2)
               {
                  const DenseMatrix &d3x = T.ThirdDerivative();
                  for (int r = 0; r < dim; r++)
                  {
                     for (int h = 0; h < CEEDTD_N3(dim); h++)
                     {
                        gq[(o++)*Q + q] = d3x(r, h);
                     }
                  }
               }
            }
         }
      }
      const CeedInt strides[3] = {1, Q, Q*QD};
      PCeedChk(CeedElemRestrictionCreateStrided(ceed, ne, Q, QD,
                                                (CeedSize) ne*Q*QD, strides,
                                                &g.geo_r));
      PCeedChk(CeedVectorCreate(ceed, (CeedSize) ne*Q*QD, &g.geo));
      PCeedChk(CeedVectorSetArray(g.geo, CEED_MEM_HOST, CEED_COPY_VALUES,
                                  geo.data()));
      if (info.n_qcoeff > 0)
      {
         const int nq = info.n_qcoeff;
         const CeedInt qs[3] = {1, Q, Q*nq};
         PCeedChk(CeedElemRestrictionCreateStrided(ceed, ne, Q, nq,
                                                   (CeedSize) ne*Q*nq, qs,
                                                   &g.qc_r));
         PCeedChk(CeedVectorCreate(ceed, (CeedSize) ne*Q*nq, &g.qc));
         g.qc_host.resize((size_t) ne*Q*nq);
      }

      // Operators
      for (int j = 0; j < 2; j++)
      {
         CeedOperator &op = g.op[j];
         PCeedChk(CeedOperatorCreate(ceed, j ? jac_qf : res_qf, NULL, NULL,
                                     &op));
         PCeedChk(CeedOperatorSetField(op, "geo", g.geo_r, CEED_BASIS_NONE,
                                       g.geo));
         if (info.n_qcoeff > 0)
         {
            PCeedChk(CeedOperatorSetField(op, "qc", g.qc_r, CEED_BASIS_NONE,
                                          g.qc));
         }
         CeedVector z = j ? zj_ceed : zr_ceed;
         for (int s = 0; s < nf; s++)
         {
            if (fhdiv[s])
            {
               for (int t = 0; t < (int) g.VB[j][s].size(); t++)
               {
                  const std::string n = "z" + Num(s) + "t" + Num(t);
                  PCeedChk(CeedOperatorSetField(op, n.c_str(), g.RZ[j][s],
                                                g.VB[j][s][t], z));
               }
               continue;
            }
            const std::string n = "z" + Num(s);
            PCeedChk(CeedOperatorSetField(op, n.c_str(), g.RZ[j][s],
                                          g.B[j][s], z));
            PCeedChk(CeedOperatorSetField(op, ("g" + n).c_str(), g.RZ[j][s],
                                          g.B[j][s], z));
            if (fhess[s])
            {
               PCeedChk(CeedOperatorSetField(op, ("ha" + n).c_str(),
                                             g.RZ[j][s], g.HA[j][s], z));
               PCeedChk(CeedOperatorSetField(op, ("hb" + n).c_str(),
                                             g.RZ[j][s], g.HB[j][s], z));
            }
         }
         for (int s = 0; s < nf; s++)
         {
            const bool tg = info.test_grad[s];
            if (fhdiv[s])
            {
               const int t0 = (info.test_value[s] || tg) ? 0 : 1;
               const int nt = tg ? 1 + dim : t0 ? 0 : 1;
               for (int t = t0; t < nt; t++)
               {
                  const std::string n = "v" + Num(s) + "t" + Num(t - t0);
                  PCeedChk(CeedOperatorSetField(op, n.c_str(), g.R[s],
                                                g.VBO[s][t],
                                                CEED_VECTOR_ACTIVE));
               }
               continue;
            }
            const bool tv = info.test_value[s] || (frat[s] && tg);
            if (tv)
            {
               PCeedChk(CeedOperatorSetField(op, ("v" + Num(s)).c_str(), g.R[s],
                                             g.BO[s], CEED_VECTOR_ACTIVE));
            }
            if (tg)
            {
               PCeedChk(CeedOperatorSetField(op, ("gv" + Num(s)).c_str(), g.R[s],
                                             g.BO[s], CEED_VECTOR_ACTIVE));
            }
         }
      }
   }
}

void TimeDepOperator::UpdateContext(real_t t, real_t dt) const
{
   void *data;
   PCeedChk(CeedQFunctionContextGetData(ctx, CEED_MEM_HOST, &data));
   std::memcpy(data, info.ctx, info.ctx_size);
   CeedTDHeader *h = static_cast<CeedTDHeader*>(data);
   h->t = t;
   h->dt = dt;
   h->dim = dim;
   h->rational = rational_mask;
   h->hess_geo = hess_geo ? 1 : 0;
   h->piola = (piola ? 1 : 0) | (piola2 ? 2 : 0);
   PCeedChk(CeedQFunctionContextRestoreData(ctx, &data));
}

void TimeDepOperator::UpdateQCoeff(real_t t)
{
   if (info.n_qcoeff == 0) { return; }
   if (qc_valid && (!info.qcoeff_time_dependent || t == qc_time)) { return; }
   if (info.qcoeff_set_time) { info.qcoeff_set_time(t); }
   Mesh &mesh = *fes[0]->GetMesh();
   const int nq = info.n_qcoeff;
   Vector val(nq);
   for (Group *gp : groups)
   {
      Group &g = *gp;
      const int Q = g.Q;
      for (size_t i = 0; i < g.elems.size(); i++)
      {
         ElementTransformation &T = *mesh.GetElementTransformation(g.elems[i]);
         for (int q = 0; q < Q; q++)
         {
            const IntegrationPoint &ip = g.ir->IntPoint(q);
            T.SetIntPoint(&ip);
            info.qcoeff(T, ip, val.GetData());
            for (int c = 0; c < nq; c++)
            {
               g.qc_host[i*Q*nq + c*Q + q] = val(c);
            }
         }
      }
      PCeedChk(CeedVectorSetArray(g.qc, CEED_MEM_HOST, CEED_COPY_VALUES,
                                  g.qc_host.data()));
   }
   qc_time = t;
   qc_valid = true;
}

namespace
{
// True if the libCEED operators run on the device.
bool CeedOnDevice()
{
   CeedMemType mem;
   CeedGetPreferredMemType(internal::ceed, &mem);
   return Device::Allows(Backend::DEVICE_MASK) && mem == CEED_MEM_DEVICE;
}

// z[pos[i]] = w[i]*x[i], on the device if @a dev (independent of the
// UseDevice() flags of the vectors)
void Pack(const Vector &x, const Vector &w, const Array<int> &pos, Vector &z,
          bool dev)
{
   const int n = x.Size();
   const auto xd = mfem::Read(x.GetMemory(), n, dev);
   const auto wd = mfem::Read(w.GetMemory(), n, dev);
   const auto pd = mfem::Read(pos.GetMemory(), n, dev);
   auto zd = mfem::ReadWrite(z.GetMemory(), z.Size(), dev);
   mfem::forall_switch(dev, n, [=] MFEM_HOST_DEVICE (int i)
   {
      zd[pd[i]] = wd[i]*xd[i];
   });
}
}

void TimeDepOperator::Apply(bool jacobian, Vector &y)
{
   const bool dev = CeedOnDevice();
   const CeedMemType mem = dev ? CEED_MEM_DEVICE : CEED_MEM_HOST;

   Vector &z = jacobian ? zj : zr;
   CeedVector z_ceed = jacobian ? zj_ceed : zr_ceed;
   Vector &out = rational ? yw : y;
   if (rational)
   {
      yw.SetSize(y.Size());
      yw.UseDevice(true);
      yw = 0.0;
   }
   const CeedScalar *zp = mfem::Read(z.GetMemory(), z.Size(), dev);
   CeedScalar *yp = mfem::ReadWrite(out.GetMemory(), out.Size(), dev);
   PCeedChk(CeedVectorSetArray(z_ceed, mem, CEED_USE_POINTER,
                               const_cast<CeedScalar*>(zp)));
   PCeedChk(CeedVectorSetArray(y_ceed, mem, CEED_USE_POINTER, yp));
   for (Group *g : groups)
   {
      PCeedChk(CeedOperatorApplyAdd(g->op[jacobian ? 1 : 0], CEED_VECTOR_NONE,
                                    y_ceed, CEED_REQUEST_IMMEDIATE));
   }
   PCeedChk(CeedVectorTakeArray(z_ceed, mem, const_cast<CeedScalar**>(&zp)));
   PCeedChk(CeedVectorTakeArray(y_ceed, mem, &yp));

   if (rational)
   {
      yw *= wts;
      y += yw;
   }
}

void TimeDepOperator::AddMult(real_t t, real_t dt, const Vector &x,
                              const Vector &k, Vector &y)
{
   MFEM_VERIFY(x.Size() == Size() && k.Size() == Size() && y.Size() == Size(),
               "invalid vector sizes");
   UpdateQCoeff(t);
   UpdateContext(t, dt);
   Pack(x, wts, zr_x, zr, CeedOnDevice());
   Pack(k, wts, zr_k, zr, CeedOnDevice());
   Apply(false, y);
}

void TimeDepOperator::SetLinearizationPoint(real_t t, real_t dt,
                                            const Vector &x, const Vector &k)
{
   MFEM_VERIFY(x.Size() == Size() && k.Size() == Size(),
               "invalid vector sizes");
   lin_t = t; lin_dt = dt;
   Pack(x, wts, zj_x, zj, CeedOnDevice());
   Pack(k, wts, zj_k, zj, CeedOnDevice());
   lin_set = true;
}

void TimeDepOperator::AddMultJacobian(const Vector &d, Vector &y)
{
   MFEM_VERIFY(lin_set, "the linearization point is not set");
   MFEM_VERIFY(d.Size() == Size() && y.Size() == Size(),
               "invalid vector sizes");
   UpdateQCoeff(lin_t);
   UpdateContext(lin_t, lin_dt);
   Pack(d, wts, zj_d, zj, CeedOnDevice());
   Apply(true, y);
}

#else

void TimeDepOperator::AddMult(real_t, real_t, const Vector &, const Vector &,
                              Vector &) { }
void TimeDepOperator::SetLinearizationPoint(real_t, real_t, const Vector &,
                                            const Vector &) { }
void TimeDepOperator::AddMultJacobian(const Vector &, Vector &) { }

#endif // MFEM_USE_CEED

} // namespace ceed

} // namespace mfem
