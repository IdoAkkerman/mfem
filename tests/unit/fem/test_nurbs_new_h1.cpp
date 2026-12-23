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

// Tests of H1 spaces on the new NURBS core (milestone 4 of
// nurbs-redesign/IMPLEMENTATION.md): the geometry and the solution of the
// ex1 problem agree with the old core for the same discrete space, the thin
// element views, refinement with exact transfer, and the writer.

#include "mfem.hpp"
#include "unit_tests.hpp"

#include <array>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <vector>

using namespace mfem;

namespace
{

const char *h1_meshes[] =
{
   "../../data/segment-nurbs.mesh",
   "../../data/square-disc-nurbs.mesh",
   "../../data/disc-nurbs.mesh",
   "../../data/pipe-nurbs-2d.mesh",
   "../../data/square-disc-nurbs-patch.mesh",
   "../../data/cube-nurbs.mesh",
   "../../data/pipe-nurbs.mesh",
   "../../data/beam-hex-nurbs.mesh",
   "../../miniapps/nurbs/meshes/two-squares-nurbs-rot.mesh",
   "../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh",
};

// The ex1 problem -Delta u = 1, u = 0 on the boundary.
void SolveEx1(FiniteElementSpace &fes, GridFunction &x)
{
   Mesh &mesh = *fes.GetMesh();
   Array<int> ess_tdof_list;
   if (mesh.bdr_attributes.Size())
   {
      Array<int> ess_bdr(mesh.bdr_attributes.Max());
      ess_bdr = 1;
      fes.GetEssentialTrueDofs(ess_bdr, ess_tdof_list);
   }
   ConstantCoefficient one(1.0);
   LinearForm b(&fes);
   b.AddDomainIntegrator(new DomainLFIntegrator(one));
   b.Assemble();
   BilinearForm a(&fes);
   a.AddDomainIntegrator(new DiffusionIntegrator(one));
   a.Assemble();
   x = 0.0;
   OperatorPtr A;
   Vector B, X;
   a.FormLinearSystem(ess_tdof_list, x, b, A, X, B);
   GSSmoother M(static_cast<SparseMatrix&>(*A));
   CGSolver cg;
   cg.SetRelTol(1e-14);
   cg.SetAbsTol(0.0);
   cg.SetMaxIter(5000);
   cg.SetPrintLevel(-1);
   cg.SetOperator(*A);
   cg.SetPreconditioner(M);
   cg.Mult(B, X);
   a.RecoverFEMSolution(X, b, x);
}

// Max difference of the values and gradients of two functions on two meshes
// with the same elements, at the quadrature points; also the geometry.
struct Diff { real_t x = 0, J = 0, u = 0, du = 0, umax = 0; };

Diff Compare(Mesh &m1, const GridFunction *u1, Mesh &m2,
             const GridFunction *u2)
{
   Diff d;
   const IntegrationRule &ir =
      IntRules.Get(m1.GetElementBaseGeometry(0), 5);
   IsoparametricTransformation T1, T2;
   Vector x1, x2, g1, g2;
   for (int e = 0; e < m1.GetNE(); e++)
   {
      m1.GetElementTransformation(e, &T1);
      m2.GetElementTransformation(e, &T2);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         T1.SetIntPoint(&ip);
         T2.SetIntPoint(&ip);
         T1.Transform(ip, x1);
         T2.Transform(ip, x2);
         x1 -= x2;
         d.x = std::max(d.x, x1.Normlinf());
         DenseMatrix J(T1.Jacobian());
         J -= T2.Jacobian();
         d.J = std::max(d.J, J.MaxMaxNorm());
         if (u1)
         {
            const real_t v1 = u1->GetValue(T1, ip), v2 = u2->GetValue(T2, ip);
            d.u = std::max(d.u, std::abs(v1 - v2));
            d.umax = std::max(d.umax, std::abs(v1));
            u1->GetGradient(T1, g1);
            u2->GetGradient(T2, g2);
            g1 -= g2;
            d.du = std::max(d.du, g1.Normlinf());
         }
      }
   }
   return d;
}

} // namespace

TEST_CASE("NURBSNew H1 reader and ex1 agree with the old core",
          "[NURBSNew]")
{
   for (const char *fname : h1_meshes)
   {
      INFO("mesh: " << fname);
      Mesh mold(fname, 1, 1, true, NURBSCoreType::Old);
      Mesh mnew(fname, 1, 1);
      REQUIRE(mold.IsNURBS());
      REQUIRE(!mnew.IsNURBS());
      REQUIRE(mnew.HasNURBSCore());
      REQUIRE(mnew.IsAnyNURBS());
      mold.UniformRefinement();
      mnew.UniformRefinement();
      REQUIRE(mold.GetNE() == mnew.GetNE());
      REQUIRE(mold.GetNBE() == mnew.GetNBE());
      REQUIRE(mold.GetNV() == mnew.GetNV());
      for (int v = 0; v < mold.GetNV(); v++)
      {
         for (int c = 0; c < mold.SpaceDimension(); c++)
         {
            REQUIRE(mnew.GetVertex(v)[c] == MFEM_Approx(mold.GetVertex(v)[c]));
         }
      }
      for (int be = 0; be < mold.GetNBE(); be++)
      {
         REQUIRE(mnew.GetBdrAttribute(be) == mold.GetBdrAttribute(be));
      }

      // The isogeometric space: the same discrete space on both cores.
      NURBSFECollection fec_old, fec_new;
      FiniteElementSpace fes_old(&mold, &fec_old), fes_new(&mnew, &fec_new);
      REQUIRE(fes_new.GetNURBSCore() != nullptr);
      REQUIRE(fes_new.GetVSize() == fes_old.GetVSize());
      GridFunction x_old(&fes_old), x_new(&fes_new);
      SolveEx1(fes_old, x_old);
      SolveEx1(fes_new, x_new);
      const Diff d = Compare(mold, &x_old, mnew, &x_new);
      REQUIRE(d.x < 1e-12);
      REQUIRE(d.J < 1e-11);
      REQUIRE(d.umax > 0.0);
      REQUIRE(d.u < 1e-10*d.umax);
      REQUIRE(d.du < 1e-9*std::max(real_t(1), d.umax));
   }
}

TEST_CASE("NURBSNew H1 degree above the geometry", "[NURBSNew]")
{
   const char *fname = GENERATE("../../data/square-disc-nurbs.mesh",
                                "../../data/pipe-nurbs.mesh");
   INFO("mesh: " << fname);
   Mesh mold(fname, 1, 1, true, NURBSCoreType::Old);
   Mesh mnew(fname, 1, 1);
   const int p = mnew.GetNURBSGeometrySpec().MaxDegree() + 1;

   SECTION("the old core's space: maximally smooth B-splines")
   {
      // The old NURBSExtension(parent, p) gives B-splines (weights 1) that
      // keep the multiplicity of the interior knots. On the new core: the
      // max-smooth spec, not rational.
      NURBSFECollection fec_old(p), fec_new(p);
      FiniteElementSpace fes_old(&mold, new NURBSExtension(mold.NURBSExt(), p),
                                 &fec_old);
      auto *sext = new nurbs::SpaceExtension(
         *mnew.GetNURBSCore(),
         nurbs::SpaceExtension::MaxSmoothSpec(*mnew.GetNURBSCore(),
                                              mnew.GetNURBSGeometrySpec(), p),
         false);
      FiniteElementSpace fes_new(&mnew, sext, &fec_new);
      REQUIRE(fes_new.GetVSize() == fes_old.GetVSize());
      GridFunction x_old(&fes_old), x_new(&fes_new);
      SolveEx1(fes_old, x_old);
      SolveEx1(fes_new, x_new);
      const Diff d = Compare(mold, &x_old, mnew, &x_new);
      REQUIRE(d.u < 1e-10*d.umax);
      REQUIRE(d.du < 1e-9*std::max(real_t(1), d.umax));
   }

   SECTION("the natural space contains the geometry (exact elevation)")
   {
      // Transfer the Nodes and the weights to the geometry-respecting space
      // of degree p: the geometry does not change.
      NURBSFECollection fec(p);
      FiniteElementSpace fes(&mnew, &fec);
      const nurbs::SpaceExtension &geom =
         *mnew.GetNodes()->FESpace()->GetNURBSCore();
      const int sdim = mnew.SpaceDimension();
      nurbs::TransferOperator Tn(geom, *fes.GetNURBSCore(), sdim,
                                 Ordering::byVDIM);
      nurbs::TransferOperator Tw(geom, *fes.GetNURBSCore(), 1,
                                 Ordering::byNODES);
      Vector d(Tn.Height()), w(Tw.Height());
      Tn.Mult(*mnew.GetNodes(), d);
      Tw.Mult(*mnew.GetNURBSWeights(), w);

      // Evaluate x = sum d N / sum w N on every element at a few points.
      const IntegrationRule &ir = IntRules.Get(mnew.GetElementBaseGeometry(0), 4);
      Array<int> dofs;
      Vector shape, x;
      real_t err = 0.0;
      for (int e = 0; e < mnew.GetNE(); e++)
      {
         const FiniteElement &fe = *fes.GetFE(e);
         fes.GetElementDofs(e, dofs);
         shape.SetSize(fe.GetDof());
         ElementTransformation &T = *mnew.GetElementTransformation(e);
         for (int q = 0; q < ir.GetNPoints(); q++)
         {
            const IntegrationPoint &ip = ir.IntPoint(q);
            fe.CalcShape(ip, shape);
            T.Transform(ip, x);
            real_t W = 0.0;
            for (int j = 0; j < dofs.Size(); j++) { W += w(dofs[j])*shape(j); }
            for (int c = 0; c < sdim; c++)
            {
               real_t X = 0.0;
               for (int j = 0; j < dofs.Size(); j++)
               {
                  X += d(dofs[j]*sdim + c)*shape(j);
               }
               err = std::max(err, std::abs(X/W - x(c)));
            }
         }
      }
      REQUIRE(err < 1e-12);
   }
}

TEST_CASE("NURBSNew thin elements", "[NURBSNew]")
{
   const char *fname = GENERATE("../../data/square-disc-nurbs.mesh",
                                "../../data/pipe-nurbs.mesh");
   INFO("mesh: " << fname);
   Mesh mesh(fname, 1, 1);
   mesh.UniformRefinement();
   const int p = 3;
   NURBSFECollection fec(p);
   FiniteElementSpace fes(&mesh, &fec);
   const nurbs::SpaceExtension &sext = *fes.GetNURBSCore();
   const nurbs::MeshExtension &mext = *mesh.GetNURBSCore();
   const int dim = mesh.Dimension();
   const int ne = mesh.GetNE();

   // Direct evaluation of the basis of element e at ip from the patch knot
   // vectors, with the global DOFs of the tensor functions.
   auto Direct = [&](int e, const IntegrationPoint &ip, Vector &val,
                     Array<int> &gdofs)
   {
      int ijk[3];
      const int pt = mext.GetElementPatch(e, ijk);
      const real_t xi[3] = {ip.x, ip.y, ip.z};
      Vector N[3];
      int s[3] = {0, 0, 0}, deg[3] = {0, 0, 0}, nb[3] = {1, 1, 1};
      for (int d = 0; d < dim; d++)
      {
         const nurbs::Knots &k = sext.PatchKnots(pt, d);
         s[d] = k.SpanIndex(ijk[d]);
         deg[d] = k.Degree();
         nb[d] = k.NumBasis();
         const real_t u = k[s[d]] + xi[d]*(k[s[d] + 1] - k[s[d]]);
         k.EvalBasis(s[d], u, N[d]);
      }
      for (int d = dim; d < 3; d++) { N[d].SetSize(1); N[d] = 1.0; }
      const Array<int> &map = sext.PatchDofMap(pt);
      std::vector<real_t> v;
      gdofs.SetSize(0);
      for (int c = 0; c <= deg[2]; c++)
         for (int b = 0; b <= deg[1]; b++)
            for (int a = 0; a <= deg[0]; a++)
            {
               v.push_back(N[0](a)*N[1](b)*N[2](c));
               const int i = s[0] - deg[0] + a;
               const int j = (dim > 1) ? s[1] - deg[1] + b : 0;
               const int k = (dim > 2) ? s[2] - deg[2] + c : 0;
               gdofs.Append(map[i + nb[0]*(j + nb[1]*k)]);
            }
      val.SetSize(static_cast<int>(v.size()));
      for (int i = 0; i < val.Size(); i++) { val(i) = v[i]; }
   };

   IntegrationPoint ip;
   ip.Set3(0.3, 0.71, 0.45);

   SECTION("two element pointers at once agree with direct evaluation")
   {
      const FiniteElement *e1 = fes.GetFE(0);
      const FiniteElement *e2 = fes.GetFE(ne - 1);
      Vector s1(e1->GetDof()), s2(e2->GetDof()), v1, v2;
      Array<int> g1, g2, d1, d2;
      e1->CalcShape(ip, s1);
      e2->CalcShape(ip, s2);
      Direct(0, ip, v1, g1);
      Direct(ne - 1, ip, v2, g2);
      fes.GetElementDofs(0, d1);
      fes.GetElementDofs(ne - 1, d2);
      REQUIRE(s1.Size() == v1.Size());
      REQUIRE(s2.Size() == v2.Size());
      for (int i = 0; i < s1.Size(); i++)
      {
         REQUIRE(s1(i) == MFEM_Approx(v1(i)));
         REQUIRE(d1[i] == g1[i]);
      }
      for (int i = 0; i < s2.Size(); i++)
      {
         REQUIRE(s2(i) == MFEM_Approx(v2(i)));
         REQUIRE(d2[i] == g2[i]);
      }
   }

   SECTION("results do not depend on the call order")
   {
      std::vector<Vector> fwd(ne), bwd(ne);
      for (int e = 0; e < ne; e++)
      {
         const FiniteElement *fe = fes.GetFE(e);
         fwd[e].SetSize(fe->GetDof());
         fe->CalcShape(ip, fwd[e]);
      }
      for (int e = ne - 1; e >= 0; e--)
      {
         const FiniteElement *fe = fes.GetFE(e);
         bwd[e].SetSize(fe->GetDof());
         fe->CalcShape(ip, bwd[e]);
      }
      Vector v;
      Array<int> g;
      for (int e = 0; e < ne; e++)
      {
         REQUIRE(fwd[e].Size() == bwd[e].Size());
         Direct(e, ip, v, g);
         for (int i = 0; i < fwd[e].Size(); i++)
         {
            REQUIRE(fwd[e](i) == bwd[e](i));
            REQUIRE(fwd[e](i) == MFEM_Approx(v(i)));
         }
      }
   }

   SECTION("elements are shared by spans with the same knot pattern")
   {
      // a uniform knot vector of degree p has at most 2p - 1 groups per
      // class; the element types are combinations of groups
      REQUIRE(sext.NumGroups() <= mext.NumClasses()*(2*p - 1));
      REQUIRE(sext.NumElementTypes() <= ne);
      std::set<const FiniteElement*> distinct;
      for (int e = 0; e < ne; e++) { distinct.insert(fes.GetFE(e)); }
      REQUIRE(static_cast<int>(distinct.size()) == sext.NumElementTypes());
      INFO("element view memory: " << sext.ElementViewMemory() << " bytes");
      REQUIRE(sext.ElementViewMemory() > 0);
   }
}

TEST_CASE("NURBSNew H1 refinement transfers exactly", "[NURBSNew]")
{
   const char *fname = GENERATE("../../data/square-disc-nurbs.mesh",
                                "../../data/pipe-nurbs.mesh",
                                "../../data/segment-nurbs.mesh");
   INFO("mesh: " << fname);
   Mesh mesh(fname, 1, 1);
   const int dim = mesh.Dimension();
   for (int p : {1, 2, 3})
   {
      INFO("degree " << p);
      NURBSFECollection fec(p);
      FiniteElementSpace fes(&mesh, &fec);
      GridFunction u(&fes);
      FunctionCoefficient f([](const Vector &x)
      {
         real_t s = 0.3;
         for (int i = 0; i < x.Size(); i++) { s += std::sin(1.3*x(i) + i); }
         return s;
      });
      u.ProjectCoefficient(f);
      REQUIRE(u.Normlinf() > 0.0);

      Mesh refined(mesh);
      FiniteElementSpace rfes(&refined, &fec);
      GridFunction ru(&rfes);
      ru = u;
      refined.UniformRefinement();
      rfes.Update();
      ru.Update();
      REQUIRE(refined.GetNE() == mesh.GetNE()*(1 << dim));

      // Compare pointwise: coarse span s of a patch direction is split into
      // the fine spans 2s and 2s+1.
      const nurbs::MeshExtension &cm = *mesh.GetNURBSCore();
      const nurbs::MeshExtension &fm = *refined.GetNURBSCore();
      std::map<std::array<int, 4>, int> fine_index;
      for (int e = 0; e < refined.GetNE(); e++)
      {
         int ijk[3] = {0, 0, 0};
         const int pt = fm.GetElementPatch(e, ijk);
         fine_index[ {pt, ijk[0], dim > 1 ? ijk[1] : 0, dim > 2 ? ijk[2] : 0}] = e;
      }
      const IntegrationRule &ir = IntRules.Get(mesh.GetElementBaseGeometry(0), 4);
      real_t diff = 0.0, umax = 0.0;
      for (int e = 0; e < mesh.GetNE(); e++)
      {
         int ijk[3] = {0, 0, 0};
         const int pt = cm.GetElementPatch(e, ijk);
         ElementTransformation &Tc = *mesh.GetElementTransformation(e);
         for (int q = 0; q < ir.GetNPoints(); q++)
         {
            const IntegrationPoint &ip = ir.IntPoint(q);
            const real_t xi[3] = {ip.x, ip.y, ip.z};
            int fijk[3] = {0, 0, 0};
            real_t fxi[3] = {0.0, 0.0, 0.0};
            for (int d = 0; d < dim; d++)
            {
               const int h = (xi[d] < 0.5) ? 0 : 1;
               fijk[d] = 2*ijk[d] + h;
               fxi[d] = 2*xi[d] - h;
            }
            const int fe = fine_index.at({pt, fijk[0], fijk[1], fijk[2]});
            IntegrationPoint fip;
            fip.Set3(fxi[0], fxi[1], fxi[2]);
            ElementTransformation &Tf = *refined.GetElementTransformation(fe);
            Tc.SetIntPoint(&ip);
            Tf.SetIntPoint(&fip);
            const real_t vc = u.GetValue(Tc, ip), vf = ru.GetValue(Tf, fip);
            diff = std::max(diff, std::abs(vc - vf));
            umax = std::max(umax, std::abs(vc));
            Vector xc, xf;
            Tc.Transform(ip, xc);
            Tf.Transform(fip, xf);
            xc -= xf;
            REQUIRE(xc.Normlinf() < 1e-12*std::max(real_t(1), xf.Normlinf()));
         }
      }
      REQUIRE(diff < 1e-12*std::max(real_t(1), umax));
   }
}

TEST_CASE("NURBSNew writer and reader", "[NURBSNew]")
{
   const char *fname = GENERATE("../../data/square-disc-nurbs.mesh",
                                "../../data/pipe-nurbs.mesh",
                                "../../data/segment-nurbs.mesh",
                                "../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh");
   INFO("mesh: " << fname);
   Mesh mesh(fname, 1, 1);
   mesh.UniformRefinement();
   std::stringstream ss;
   ss.precision(17);
   mesh.Print(ss);
   Mesh copy(ss, 1, 1);
   REQUIRE(copy.HasNURBSCore());
   REQUIRE(copy.GetNE() == mesh.GetNE());
   REQUIRE(copy.GetNBE() == mesh.GetNBE());
   const Diff d = Compare(mesh, nullptr, copy, nullptr);
   REQUIRE(d.x < 1e-12);
   REQUIRE(d.J < 1e-11);
   for (int be = 0; be < mesh.GetNBE(); be++)
   {
      REQUIRE(copy.GetBdrAttribute(be) == mesh.GetBdrAttribute(be));
   }
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      REQUIRE(copy.GetAttribute(e) == mesh.GetAttribute(e));
   }
}

TEST_CASE("NURBSNew writer: v1.1, v1.2 with inserted breakpoints",
          "[NURBSNew]")
{
   const char *fname = GENERATE("../../data/square-disc-nurbs.mesh",
                                "../../data/pipe-nurbs.mesh",
                                "../../data/segment-nurbs.mesh",
                                "../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh");
   INFO("mesh: " << fname);
   Mesh mesh(fname, 1, 1);
   {
      // as read: all breakpoints coarse, written as v1.1
      REQUIRE(!mesh.GetNURBSCore()->HasInsertedBreakpoints());
      std::stringstream ss;
      mesh.Print(ss);
      std::string header;
      std::getline(ss, header);
      REQUIRE(header == "MFEM NURBS mesh v1.1");
   }
   mesh.UniformRefinement();
   const nurbs::MeshExtension &mext = *mesh.GetNURBSCore();
   REQUIRE(mext.HasInsertedBreakpoints());
   std::stringstream ss;
   ss.precision(17);
   mesh.Print(ss);
   const std::string text = ss.str();
   REQUIRE(text.rfind("MFEM NURBS mesh v1.2\n", 0) == 0);
   REQUIRE(text.find("\ninserted_breakpoints\n") != std::string::npos);

   // new core: the same breakpoints and flags
   std::istringstream in1(text);
   Mesh copy(in1, 1, 1);
   REQUIRE(copy.HasNURBSCore());
   const nurbs::MeshExtension &cext = *copy.GetNURBSCore();
   REQUIRE(cext.NumClasses() == mext.NumClasses());
   for (int c = 0; c < mext.NumClasses(); c++)
   {
      const nurbs::Breakpoints &a = mext.GetBreakpoints(c);
      const nurbs::Breakpoints &b = cext.GetBreakpoints(c);
      REQUIRE(a.NumValues() == b.NumValues());
      for (int i = 0; i < a.NumValues(); i++)
      {
         REQUIRE(b.values(i) == MFEM_Approx(a.values(i)));
         REQUIRE(b.inserted[i] == a.inserted[i]);
      }
   }
   Diff d = Compare(mesh, nullptr, copy, nullptr);
   REQUIRE(d.x < 1e-12);
   REQUIRE(d.J < 1e-11);

   // old core: reads v1.2, the flags are dropped
   std::istringstream in2(text);
   Mesh old(in2, 1, 1, true, NURBSCoreType::Old);
   REQUIRE(old.IsNURBS());
   REQUIRE(old.GetNE() == mesh.GetNE());
   d = Compare(mesh, nullptr, old, nullptr);
   REQUIRE(d.x < 1e-12);
   REQUIRE(d.J < 1e-11);
}

TEST_CASE("NURBSNew old-core copy", "[NURBSNew]")
{
   // Used by ParMesh when a partitioning splits patches: the same elements
   // in the same order, the same geometry.
   const char *fname = GENERATE("../../data/square-disc-nurbs.mesh",
                                "../../data/pipe-nurbs.mesh",
                                "../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh");
   INFO("mesh: " << fname);
   Mesh mesh(fname, 1, 1);
   mesh.UniformRefinement();
   std::unique_ptr<Mesh> old(mesh.NewOldNURBSCoreCopy());
   REQUIRE(old->IsNURBS());
   REQUIRE(!old->HasNURBSCore());
   REQUIRE(old->GetNE() == mesh.GetNE());
   REQUIRE(old->GetNBE() == mesh.GetNBE());
   const Diff d = Compare(mesh, nullptr, *old, nullptr);
   REQUIRE(d.x < 1e-12);
   REQUIRE(d.J < 1e-11);
   for (int be = 0; be < mesh.GetNBE(); be++)
   {
      REQUIRE(old->GetBdrAttribute(be) == mesh.GetBdrAttribute(be));
   }
}

#ifdef MFEM_USE_MPI

namespace
{

// The ex1 problem in parallel.
void SolveEx1(ParFiniteElementSpace &fes, ParGridFunction &x)
{
   ParMesh &mesh = *fes.GetParMesh();
   Array<int> ess_tdof_list;
   if (mesh.bdr_attributes.Size())
   {
      Array<int> ess_bdr(mesh.bdr_attributes.Max());
      ess_bdr = 1;
      fes.GetEssentialTrueDofs(ess_bdr, ess_tdof_list);
   }
   ConstantCoefficient one(1.0);
   ParLinearForm b(&fes);
   b.AddDomainIntegrator(new DomainLFIntegrator(one));
   b.Assemble();
   ParBilinearForm a(&fes);
   a.AddDomainIntegrator(new DiffusionIntegrator(one));
   a.Assemble();
   x = 0.0;
   OperatorPtr A;
   Vector B, X;
   a.FormLinearSystem(ess_tdof_list, x, b, A, X, B);
   HypreSmoother M(*A.As<HypreParMatrix>(), HypreSmoother::Jacobi);
   CGSolver cg(fes.GetComm());
   cg.SetRelTol(1e-14);
   cg.SetAbsTol(0.0);
   cg.SetMaxIter(20000);
   cg.SetPrintLevel(-1);
   cg.SetOperator(*A);
   cg.SetPreconditioner(M);
   cg.Mult(B, X);
   a.RecoverFEMSolution(X, b, x);
}

// Max difference between the parallel and the serial solution (values and
// gradients at quadrature points) and geometry; local element e of pmesh is
// element emap[e] of smesh. Reduced over the ranks.
Diff CompareParSer(ParMesh &pmesh, const GridFunction &up, Mesh &smesh,
                   const GridFunction &us, const Array<int> &emap)
{
   Diff d;
   REQUIRE(emap.Size() == pmesh.GetNE());
   const IntegrationRule &ir =
      IntRules.Get(smesh.GetElementBaseGeometry(0), 5);
   IsoparametricTransformation T1, T2;
   Vector x1, x2, g1, g2;
   for (int e = 0; e < pmesh.GetNE(); e++)
   {
      pmesh.GetElementTransformation(e, &T1);
      smesh.GetElementTransformation(emap[e], &T2);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         T1.SetIntPoint(&ip);
         T2.SetIntPoint(&ip);
         T1.Transform(ip, x1);
         T2.Transform(ip, x2);
         x1 -= x2;
         d.x = std::max(d.x, x1.Normlinf());
         const real_t v1 = up.GetValue(T1, ip), v2 = us.GetValue(T2, ip);
         d.u = std::max(d.u, std::abs(v1 - v2));
         d.umax = std::max(d.umax, std::abs(v2));
         up.GetGradient(T1, g1);
         us.GetGradient(T2, g2);
         g1 -= g2;
         d.du = std::max(d.du, g1.Normlinf());
      }
   }
   real_t loc[4] = {d.x, d.u, d.du, d.umax}, glob[4];
   MPI_Allreduce(loc, glob, 4, MPITypeMap<real_t>::mpi_type, MPI_MAX,
                 pmesh.GetComm());
   d.x = glob[0]; d.u = glob[1]; d.du = glob[2]; d.umax = glob[3];
   return d;
}

} // namespace

TEST_CASE("NURBSNew H1 parallel ex1 equals serial", "[NURBSNew][Parallel]")
{
   int nranks;
   MPI_Comm_size(MPI_COMM_WORLD, &nranks);
   const char *fname = GENERATE("../../data/square-disc-nurbs.mesh",
                                "../../data/pipe-nurbs.mesh",
                                "../../data/square-disc-nurbs-patch.mesh",
                                "../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh",
                                "../../data/segment-nurbs.mesh");
   const int order = GENERATE(-1, 3);
   INFO("mesh: " << fname << ", order " << order << ", ranks " << nranks);
   Mesh smesh(fname, 1, 1);
   REQUIRE(smesh.HasNURBSCore());
   if (smesh.Dimension() < 3) { smesh.UniformRefinement(); }

   // Whole patches, or boxes of knot spans with fewer patches than ranks
   // (milestone 6), or any element partitioning (METIS on the elements):
   // always the new core and the same discrete problem.
   const bool metis = GENERATE(false, true);
   if (metis && nranks > smesh.GetNE()) { return; }
   std::unique_ptr<int[]> part(
      metis ? smesh.GeneratePartitioning(nranks) :
      smesh.GenerateNURBSCorePartitioning(nranks));
   const bool whole_patches = smesh.NURBSCorePartitioningIsPatchwise(part.get());
   INFO("METIS " << metis << ", whole patches " << whole_patches);
   ParMesh pmesh(MPI_COMM_WORLD, smesh, part.get());
   REQUIRE(pmesh.HasNURBSCore());
   REQUIRE(!pmesh.IsNURBS());

   // ex1p refines the parallel mesh
   pmesh.UniformRefinement();
   smesh.UniformRefinement();

   std::unique_ptr<FiniteElementCollection> sfec, pfec;
   if (order > 0)
   {
      sfec.reset(smesh.NewNaturalFECollection(order));
      pfec.reset(pmesh.NewNaturalFECollection(order));
   }
   else
   {
      sfec.reset(new NURBSFECollection);
      pfec.reset(new NURBSFECollection);
   }
   FiniteElementSpace sfes(&smesh, sfec.get());
   ParFiniteElementSpace pfes(&pmesh, pfec.get());
   REQUIRE(pfes.GlobalTrueVSize() == sfes.GetTrueVSize());

   GridFunction us(&sfes);
   ParGridFunction up(&pfes);
   SolveEx1(sfes, us);
   SolveEx1(pfes, up);

   Array<int> emap;
   pmesh.GetNURBSCoreElementMap().Copy(emap);
   const Diff d = CompareParSer(pmesh, up, smesh, us, emap);
   REQUIRE(d.x < 1e-12);
   REQUIRE(d.umax > 0.0);
   REQUIRE(d.u < 1e-9*d.umax);
   REQUIRE(d.du < 1e-8*std::max(real_t(1), d.umax));
}

#endif // MFEM_USE_MPI

TEST_CASE("NURBSNew box partitioning", "[NURBSNew][NURBS]")
{
   // Milestone 6: with fewer patches than parts every patch is split into
   // boxes of knot spans: every part is non-empty, lies in one patch and is
   // a Cartesian product of span ranges; the parts of a patch tile it.
   const char *fname = GENERATE("../../data/segment-nurbs.mesh",
                                "../../data/square-nurbs.mesh",
                                "../../data/disc-nurbs.mesh",
                                "../../data/pipe-nurbs.mesh",
                                "../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh");
   Mesh mesh(fname, 1, 1);
   REQUIRE(mesh.HasNURBSCore());
   for (int r = 0; r < 2; r++) { mesh.UniformRefinement(); }
   const nurbs::MeshExtension &mext = *mesh.GetNURBSCore();
   const int np = mext.NumPatches(), dim = mesh.Dimension();
   for (int nparts = 1; nparts <= 24; nparts++)
   {
      CAPTURE(fname, nparts);
      std::unique_ptr<int[]> part(mesh.GenerateNURBSCorePartitioning(nparts));
      std::vector<int> count(nparts, 0), patch(nparts, -1);
      std::vector<std::array<int, 3>> lo(nparts), hi(nparts);
      for (int e = 0; e < mesh.GetNE(); e++)
      {
         const int k = part[e];
         REQUIRE((0 <= k && k < nparts));
         int ijk[3] = {0, 0, 0};
         const int p = mext.GetElementPatch(e, ijk);
         if (count[k] == 0)
         {
            patch[k] = p;
            for (int d = 0; d < 3; d++) { lo[k][d] = hi[k][d] = ijk[d]; }
         }
         for (int d = 0; d < 3; d++)
         {
            lo[k][d] = std::min(lo[k][d], ijk[d]);
            hi[k][d] = std::max(hi[k][d], ijk[d]);
         }
         if (nparts >= np) { REQUIRE(patch[k] == p); }
         count[k]++;
      }
      // more parts than elements: one element per part, the rest empty
      for (int k = 0; k < nparts; k++)
      {
         REQUIRE(count[k] == ((nparts <= mesh.GetNE() || k < mesh.GetNE()) ?
                              std::max(count[k], 1) : 0));
      }
      if (nparts < np) { continue; } // whole patches (METIS)
      for (int k = 0; k < nparts; k++)
      {
         if (count[k] == 0) { continue; }
         int box = 1;
         for (int d = 0; d < dim; d++) { box *= hi[k][d] - lo[k][d] + 1; }
         REQUIRE(box == count[k]); // a Cartesian product of span ranges
      }
   }
}
