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

#include "mfem.hpp"
#include "unit_tests.hpp"
#include "general/forall.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <vector>

using namespace mfem;

namespace kronecker_bform_test
{

real_t Pi()
{
   return real_t(4) * std::atan(real_t(1));
}

Mesh MakeBoxNURBS(const int dim, const real_t len[3], const int order)
{
   MFEM_VERIFY(dim >= 1 && dim <= 3, "dim must be 1, 2, or 3.");
   MFEM_VERIFY(order >= 1, "order must be >= 1.");
   std::ostringstream oss;
   oss << std::setprecision(17);
   oss << "MFEM NURBS mesh v1.0\n\ndimension\n" << dim << "\n\n";
   if (dim == 1)
   {
      oss << "elements\n1\n1 1 0 1\n\n"
          << "boundary\n2\n1 0 0\n2 0 1\n\n"
          << "edges\n1\n0 0 1\n\n"
          << "vertices\n2\n\nknotvectors\n1\n"
          << "1 2 0 0 1 1\n\n"
          << "weights\n2.5 2.5\n\n"
          << "FiniteElementSpace\nFiniteElementCollection: NURBS1\n"
          << "VDim: 1\nOrdering: 1\n\n"
          << "0\n" << len[0] << "\n";
   }
   else if (dim == 2)
   {
      oss << "elements\n1\n1 3 0 1 2 3\n\n"
          << "boundary\n4\n1 1 0 1\n2 1 1 2\n3 1 2 3\n4 1 3 0\n\n"
          << "edges\n4\n0 0 1\n0 3 2\n1 0 3\n1 1 2\n\n"
          << "vertices\n4\n\nknotvectors\n2\n"
          << "1 2 0 0 1 1\n1 2 0 0 1 1\n\n"
          << "weights\n2.5 2.5 2.5 2.5\n\n"
          << "FiniteElementSpace\nFiniteElementCollection: NURBS1\n"
          << "VDim: 2\nOrdering: 1\n\n"
          << "0 0\n" << len[0] << " 0\n"
          << len[0] << " " << len[1] << "\n0 " << len[1] << "\n";
   }
   else
   {
      oss << "elements\n1\n1 5 0 1 2 3 4 5 6 7\n\n"
          << "boundary\n6\n1 3 0 3 2 1\n2 3 4 5 6 7\n3 3 0 1 5 4\n"
          << "4 3 1 2 6 5\n5 3 2 3 7 6\n6 3 3 0 4 7\n\n"
          << "edges\n12\n0 0 1\n0 3 2\n0 4 5\n0 7 6\n1 0 3\n1 1 2\n"
          << "1 4 7\n1 5 6\n2 0 4\n2 1 5\n2 2 6\n2 3 7\n\n"
          << "vertices\n8\n\nknotvectors\n3\n"
          << "1 2 0 0 1 1\n1 2 0 0 1 1\n1 2 0 0 1 1\n\n"
          << "weights\n2.5 2.5 2.5 2.5 2.5 2.5 2.5 2.5\n\n"
          << "FiniteElementSpace\nFiniteElementCollection: NURBS1\n"
          << "VDim: 3\nOrdering: 1\n\n"
          << "0 0 0\n" << len[0] << " 0 0\n"
          << len[0] << " " << len[1] << " 0\n0 " << len[1] << " 0\n"
          << "0 0 " << len[2] << "\n" << len[0] << " 0 " << len[2] << "\n"
          << len[0] << " " << len[1] << " " << len[2] << "\n"
          << "0 " << len[1] << " " << len[2] << "\n";
   }

   std::istringstream iss(oss.str());
   Mesh mesh(iss, 1, 1);
   if (order > 1) { mesh.DegreeElevate(order - 1, order); }
   mesh.UniformRefinement();
   return mesh;
}

Mesh MakeTwoPatchNURBS2D()
{
   std::ostringstream oss;
   oss << "MFEM NURBS mesh v1.0\n\ndimension\n2\n\n"
       << "elements\n2\n1 3 0 1 2 3\n1 3 1 4 5 2\n\n"
       << "boundary\n6\n1 1 0 1\n1 1 1 4\n2 1 4 5\n"
       << "3 1 5 2\n3 1 2 3\n4 1 3 0\n\n"
       << "edges\n7\n0 0 1\n0 3 2\n1 1 4\n1 2 5\n"
       << "2 0 3\n2 1 2\n2 4 5\n\n"
       << "vertices\n6\n\nknotvectors\n3\n"
       << "1 2 0 0 1 1\n1 2 0 0 1 1\n1 2 0 0 1 1\n\n"
       << "weights\n1 1 1 1 1 1\n\n"
       << "FiniteElementSpace\nFiniteElementCollection: NURBS1\n"
       << "VDim: 2\nOrdering: 1\n\n"
       << "0 0\n1 0\n1 1\n0 1\n2 0\n2 1\n";
   std::istringstream iss(oss.str());
   return Mesh(iss, 1, 1);
}

// Strictly monotonic separable 1D stretch preserving [o, o + len[d]] endpoints.
void StretchMesh(Mesh &mesh, const real_t len[3],
                 const real_t origin[3] = nullptr)
{
   const real_t pi = Pi();
   auto stretch = [&](const real_t c, const int d, const real_t amp)
   {
      const real_t o = origin ? origin[d] : real_t(0);
      return c + (amp * len[d] / pi) * std::sin(pi * (c - o) / len[d]);
   };

   const int dim = mesh.Dimension();
   if (GridFunction *nodes = mesh.GetNodes())
   {
      const FiniteElementSpace *nfes = nodes->FESpace();
      real_t *data = nodes->HostReadWrite();
      for (int i = 0; i < nfes->GetNDofs(); ++i)
      {
         for (int d = 0; d < dim; ++d)
         {
            const int vdof = nfes->DofToVDof(i, d);
            data[vdof] = stretch(data[vdof], d, real_t(0.08));
         }
      }
      // Keep mesh vertices synced with the deformed NURBS/high-order geometry.
      Array<int> verts;
      Vector phys(dim);
      for (int e = 0; e < mesh.GetNE(); ++e)
      {
         mesh.GetElementVertices(e, verts);
         ElementTransformation *T = mesh.GetElementTransformation(e);
         const IntegrationRule *ir =
            Geometries.GetVertices(mesh.GetElementBaseGeometry(e));
         for (int j = 0; j < verts.Size(); ++j)
         {
            T->Transform(ir->IntPoint(j), phys);
            real_t *v = mesh.GetVertex(verts[j]);
            for (int d = 0; d < dim; ++d) { v[d] = phys(d); }
         }
      }
      return;
   }
   for (int v = 0; v < mesh.GetNV(); ++v)
   {
      real_t *c = mesh.GetVertex(v);
      for (int d = 0; d < dim; ++d)
      {
         c[d] = stretch(c[d], d, real_t(0.12));
      }
   }
}

void TranslateMesh(Mesh &mesh, const real_t shift[3])
{
   const int dim = mesh.Dimension();
   if (GridFunction *nodes = mesh.GetNodes())
   {
      const FiniteElementSpace *nfes = nodes->FESpace();
      real_t *data = nodes->HostReadWrite();
      for (int i = 0; i < nfes->GetNDofs(); ++i)
      {
         for (int d = 0; d < dim; ++d)
         {
            data[nfes->DofToVDof(i, d)] += shift[d];
         }
      }
   }
   for (int v = 0; v < mesh.GetNV(); ++v)
   {
      real_t *c = mesh.GetVertex(v);
      for (int d = 0; d < dim; ++d) { c[d] += shift[d]; }
   }
}

void ScaleMesh(Mesh &mesh, const real_t factor)
{
   const int dim = mesh.Dimension();
   if (GridFunction *nodes = mesh.GetNodes())
   {
      real_t *data = nodes->HostReadWrite();
      for (int i = 0; i < nodes->Size(); ++i) { data[i] *= factor; }
   }
   for (int v = 0; v < mesh.GetNV(); ++v)
   {
      real_t *c = mesh.GetVertex(v);
      for (int d = 0; d < dim; ++d) { c[d] *= factor; }
   }
}

struct TestSpace
{
   Mesh mesh;
   std::unique_ptr<FiniteElementCollection> fec;
   std::unique_ptr<FiniteElementSpace> fes;

   TestSpace(const int dim, const int order, const bool is_nurbs,
             const bool sfc = false, const bool stretch = false,
             const bool translate = false)
   {
      const real_t len[3] = {real_t(1.3), real_t(0.8), real_t(1.1)};
      const real_t shift[3] = {real_t(-0.7), real_t(1.2), real_t(-0.4)};
      if (is_nurbs)
      {
         mesh = MakeBoxNURBS(dim, len, order);
         fec = std::make_unique<NURBSFECollection>(order);
      }
      else
      {
         if (dim == 1)
         {
            mesh = Mesh::MakeCartesian1D(4, len[0]);
         }
         else if (dim == 2)
         {
            mesh = Mesh::MakeCartesian2D(3, 2, Element::QUADRILATERAL, false,
                                         len[0], len[1], sfc);
         }
         else
         {
            // Non-cubic (1 x 2 x 3) so all 3D axis DOF counts are distinct.
            mesh = Mesh::MakeCartesian3D(1, 2, 3, Element::HEXAHEDRON,
                                         len[0], len[1], len[2], sfc);
         }
         fec = std::make_unique<H1_FECollection>(order, dim);
      }
      if (stretch) { StretchMesh(mesh, len); }
      if (translate) { TranslateMesh(mesh, shift); }
      fes = std::make_unique<FiniteElementSpace>(&mesh, fec.get());
   }
};

Array<int> GetAllBdrTrueDofs(const Mesh &mesh, const FiniteElementSpace &fes)
{
   REQUIRE(mesh.bdr_attributes.Size() > 0);
   Array<int> ess_bdr(mesh.bdr_attributes.Max());
   ess_bdr = 1;
   Array<int> ess_tdofs;
   fes.GetEssentialTrueDofs(ess_bdr, ess_tdofs);
   REQUIRE(ess_tdofs.Size() > 0);
   return ess_tdofs;
}

Array<int> GetPartialBdrTrueDofs(const Mesh &mesh,
                                 const FiniteElementSpace &fes)
{
   REQUIRE(mesh.bdr_attributes.Size() >= 2);
   Array<int> ess_bdr(mesh.bdr_attributes.Max());
   ess_bdr = 0;
   ess_bdr[0] = 1;
   Array<int> ess_tdofs;
   fes.GetEssentialTrueDofs(ess_bdr, ess_tdofs);
   REQUIRE(ess_tdofs.Size() > 0);
   REQUIRE(ess_tdofs.Size() < fes.GetTrueVSize());
   return ess_tdofs;
}

bool IsIdentityPerm(const Array<int> &perm)
{
   const int *p = perm.HostRead();
   for (int i = 0; i < perm.Size(); ++i)
   {
      if (p[i] != i) { return false; }
   }
   return true;
}

bool IsValidPerm(const Array<int> &perm, const int n)
{
   if (perm.Size() != n) { return false; }
   std::vector<char> seen(n, 0);
   const int *p = perm.HostRead();
   for (int i = 0; i < n; ++i)
   {
      if (p[i] < 0 || p[i] >= n || seen[p[i]]) { return false; }
      seen[p[i]] = 1;
   }
   return true;
}

real_t L2Diff(const Vector &a, const Vector &b)
{
   Vector d(a);
   d -= b;
   return d.Norml2();
}

void FillSignedRandom(Vector &v, const int seed)
{
   v.Randomize(seed);
   v -= real_t(0.5);
}

// Copy src into dst on the active device (poisoning dst's host buffer under
// -d debug so missing HostRead() calls fail immediately).
void CopyToDevice(const Vector &src, Vector &dst)
{
   const int n = src.Size();
   dst.SetSize(n);
   if (n == 0) { return; }
   const real_t *s = src.Read();
   real_t *d = dst.Write();
   mfem::forall(n, [=] MFEM_HOST_DEVICE (int i) { d[i] = s[i]; });
}

void CopyToDevice(const Array<int> &src, Array<int> &dst)
{
   const int n = src.Size();
   dst.SetSize(n);
   if (n == 0) { return; }
   const int *s = src.Read();
   int *d = dst.Write();
   mfem::forall(n, [=] MFEM_HOST_DEVICE (int i) { d[i] = s[i]; });
}

void AssembleHelmholtz(BilinearForm &a, ConstantCoefficient &cd,
                       ConstantCoefficient &cm, const bool kron,
                       const Operator::DiagonalPolicy dp = Operator::DIAG_ONE)
{
   a.SetDiagonalPolicy(dp);
   if (kron) { a.SetAssemblyLevel(AssemblyLevel::KRONECKER); }
   a.AddDomainIntegrator(new DiffusionIntegrator(cd));
   a.AddDomainIntegrator(new MassIntegrator(cm));
   a.Assemble();
   if (!kron) { a.Finalize(); }
}

void SolveCG(const Operator &A, const Vector &B, Vector &X, const real_t rtol,
             const char *label)
{
   CGSolver cg;
   cg.SetRelTol(rtol);
   cg.SetAbsTol(real_t(0));
   cg.SetMaxIter(500);
   cg.SetPrintLevel(0);
   cg.SetOperator(A);
   cg.Mult(B, X);
   INFO(label << ": iters=" << cg.GetNumIterations()
        << ", final_norm=" << cg.GetFinalNorm());
   REQUIRE(cg.GetConverged());
}

// SparseMatrix does not override Operator::AssembleDiagonal(); use GetDiag().
void GetOperatorDiagonal(const Operator &op, Vector &diag)
{
   if (const auto *spmat = dynamic_cast<const SparseMatrix *>(&op))
   {
      spmat->GetDiag(diag);
   }
   else
   {
      op.AssembleDiagonal(diag);
   }
}

// Verify Mult, AssembleDiagonal, MultTranspose, AddMult, and AddMultTranspose
// on two Operators through const Operator & dispatch.
void CheckOperatorParity(const Operator &op_leg, const Operator &op_kron,
                         const real_t tol, const int seed, const char *label,
                         const bool zero_op = false)
{
   const int n = op_leg.Height();
   CAPTURE(label, n, seed, zero_op);
   REQUIRE(op_kron.Height() == n);
   REQUIRE(op_kron.Width() == n);

   Vector x(n), x2(n), y0(n);
   FillSignedRandom(x, seed);
   FillSignedRandom(x2, seed + 13);
   FillSignedRandom(y0, seed + 29);

   Vector y_leg(n), y_kron(n), d_leg(n), d_kron(n), w_leg(n), w_kron(n);
   y_kron = real_t(-7.0);
   d_kron = real_t(-7.0);
   w_kron = real_t(-7.0);

   // Interleave AssembleDiagonal between Mult and MultTranspose with a
   // distinct input x2 to expose mutable scratch leakage.
   op_leg.Mult(x, y_leg);
   op_kron.Mult(x, y_kron);
   GetOperatorDiagonal(op_leg, d_leg);
   op_kron.AssembleDiagonal(d_kron);
   op_leg.MultTranspose(x2, w_leg);
   op_kron.MultTranspose(x2, w_kron);

   if (zero_op)
   {
      const real_t x_tol = tol * x.Norml2();
      const real_t x2_tol = tol * x2.Norml2();
      const real_t d_tol = tol * std::sqrt(real_t(n));
      {
         INFO("Mult (zero_op)");
         REQUIRE(y_leg.Norml2() <= x_tol);
         REQUIRE(y_kron.Norml2() <= x_tol);
      }
      {
         INFO("AssembleDiagonal (zero_op)");
         REQUIRE(d_leg.Norml2() <= d_tol);
         REQUIRE(d_kron.Norml2() <= d_tol);
      }
      {
         INFO("MultTranspose (zero_op)");
         REQUIRE(w_leg.Norml2() <= x2_tol);
         REQUIRE(w_kron.Norml2() <= x2_tol);
      }
   }
   else
   {
      {
         INFO("Mult");
         REQUIRE(y_leg.Norml2() > real_t(0));
         REQUIRE(L2Diff(y_kron, y_leg) <= tol * y_leg.Norml2());
      }
      {
         INFO("AssembleDiagonal");
         REQUIRE(d_leg.Norml2() > real_t(0));
         REQUIRE(L2Diff(d_kron, d_leg) <= tol * d_leg.Norml2());
      }
      {
         INFO("MultTranspose");
         REQUIRE(w_leg.Norml2() > real_t(0));
         REQUIRE(L2Diff(w_kron, w_leg) <= tol * w_leg.Norml2());
      }
   }

   const real_t alpha = real_t(-1.5);
   Vector ya_leg(y0), ya_kron(y0), wa_leg(y0), wa_kron(y0);
   op_leg.AddMult(x, ya_leg, alpha);
   op_kron.AddMult(x, ya_kron, alpha);
   op_leg.AddMultTranspose(x2, wa_leg, alpha);
   op_kron.AddMultTranspose(x2, wa_kron, alpha);
   {
      INFO("AddMult");
      REQUIRE(ya_leg.Norml2() > real_t(0));
      REQUIRE(L2Diff(ya_kron, ya_leg) <= tol * ya_leg.Norml2());
   }
   {
      INFO("AddMultTranspose");
      REQUIRE(wa_leg.Norml2() > real_t(0));
      REQUIRE(L2Diff(wa_kron, wa_leg) <= tol * wa_leg.Norml2());
   }
}

// Verify Mult, MultTranspose, AddMult, AddMultTranspose, and AssembleDiagonal
// with device-resident inputs/outputs (host poisoned under -d debug).
void CheckDeviceOpParity(const Operator &op_leg, const Operator &op_kron,
                         const real_t tol, const int seed, const char *label)
{
   INFO(label);
   const int n = op_leg.Height();
   REQUIRE(op_kron.Height() == n);
   REQUIRE(op_kron.Width() == n);

   const real_t alpha = real_t(-1.5);
   Vector x_h(n), y0_h(n), y_ref(n), wt_ref(n), ya_ref(n), wa_ref(n), d_ref(n);
   FillSignedRandom(x_h, seed);
   FillSignedRandom(y0_h, seed + 101);

   op_leg.Mult(x_h, y_ref);
   op_leg.MultTranspose(x_h, wt_ref);
   ya_ref = y0_h;
   op_leg.AddMult(x_h, ya_ref, alpha);
   wa_ref = y0_h;
   op_leg.AddMultTranspose(x_h, wa_ref, alpha);
   GetOperatorDiagonal(op_leg, d_ref);

   Vector x_d(n), y_d(n);
   auto check = [&](const char *op_name, const Vector &ref)
   {
      CAPTURE(op_name);
      REQUIRE(ref.Norml2() > real_t(0));
      REQUIRE(L2Diff(y_d, ref) <= tol * ref.Norml2());
   };

   CopyToDevice(x_h, x_d);
   y_d = real_t(9.0);
   op_kron.Mult(x_d, y_d);
   check("Mult", y_ref);

   CopyToDevice(x_h, x_d);
   y_d = real_t(-9.0);
   op_kron.MultTranspose(x_d, y_d);
   check("MultTranspose", wt_ref);

   CopyToDevice(x_h, x_d);
   CopyToDevice(y0_h, y_d);
   op_kron.AddMult(x_d, y_d, alpha);
   check("AddMult", ya_ref);

   CopyToDevice(x_h, x_d);
   CopyToDevice(y0_h, y_d);
   op_kron.AddMultTranspose(x_d, y_d, alpha);
   check("AddMultTranspose", wa_ref);

   y_d = real_t(5.0);
   op_kron.AssembleDiagonal(y_d);
   check("AssembleDiagonal", d_ref);
}

// Verify in-place aliasing (&x == &y, offset-0 MakeRef in both directions, and
// partially overlapping offset-1 MakeRef in both directions) on device.
void CheckDeviceAliasing(const Operator &op_leg, const Operator &op_kron,
                         const real_t tol, const int seed, const char *label)
{
   INFO(label);
   const int n = op_leg.Height();
   REQUIRE(n > 1);
   const real_t alpha = real_t(-1.5);

   auto apply_op = [&](const Operator &op, const int kind,
                       const Vector &x, Vector &y)
   {
      if (kind == 0) { op.Mult(x, y); }
      else if (kind == 1) { op.MultTranspose(x, y); }
      else if (kind == 2) { op.AddMult(x, y, alpha); }
      else { op.AddMultTranspose(x, y, alpha); }
   };
   const char *op_names[4] =
   {
      "Mult", "MultTranspose", "AddMult", "AddMultTranspose"
   };

   Vector x_h(n);
   FillSignedRandom(x_h, seed);
   Vector refs[4];
   for (int k = 0; k < 4; ++k)
   {
      refs[k] = x_h;
      apply_op(op_leg, k, x_h, refs[k]);
      REQUIRE(refs[k].Norml2() > real_t(0));
   }

   Vector v_d(n);
   for (int k = 0; k < 4; ++k)
   {
      const char *op_name = op_names[k];
      CAPTURE(op_name);

      // Same-object aliasing (&x == &y).
      CopyToDevice(x_h, v_d);
      apply_op(op_kron, k, v_d, v_d);
      REQUIRE(L2Diff(v_d, refs[k]) <= tol * refs[k].Norml2());

      // Offset-0 MakeRef: base -> alias.
      {
         CopyToDevice(x_h, v_d);
         Vector v_alias;
         v_alias.MakeRef(v_d, 0, n);
         apply_op(op_kron, k, v_d, v_alias);
         REQUIRE(L2Diff(v_alias, refs[k]) <= tol * refs[k].Norml2());
      }

      // Offset-0 MakeRef: alias -> base.
      {
         CopyToDevice(x_h, v_d);
         Vector v_alias;
         v_alias.MakeRef(v_d, 0, n);
         apply_op(op_kron, k, v_alias, v_d);
         REQUIRE(L2Diff(v_d, refs[k]) <= tol * refs[k].Norml2());
      }
   }

   // Partially overlapping MakeRef views (&x != &y, x.GetData() != y.GetData())
   // in both shift directions (0 -> 1 and 1 -> 0).
   Vector buf_h(n + 1), buf_d(n + 1);
   FillSignedRandom(buf_h, seed + 31);
   for (int dir = 0; dir < 2; ++dir)
   {
      const int x_off = dir;
      const int y_off = 1 - dir;
      Vector x_sub_h(n), y_init_h(n);
      for (int i = 0; i < n; ++i)
      {
         x_sub_h(i) = buf_h(x_off + i);
         y_init_h(i) = buf_h(y_off + i);
      }

      for (int k = 0; k < 4; ++k)
      {
         const char *op_name = op_names[k];
         CAPTURE(op_name, x_off, y_off);

         Vector ref(y_init_h);
         apply_op(op_leg, k, x_sub_h, ref);
         REQUIRE(ref.Norml2() > real_t(0));

         CopyToDevice(buf_h, buf_d);
         Vector x_sub, y_sub;
         x_sub.MakeRef(buf_d, x_off, n);
         y_sub.MakeRef(buf_d, y_off, n);
         apply_op(op_kron, k, x_sub, y_sub);
         REQUIRE(L2Diff(y_sub, ref) <= tol * ref.Norml2());
      }
   }
}

} // namespace kronecker_bform_test

using namespace kronecker_bform_test;

TEST_CASE("Kronecker BilinearForm API, modes, and lifecycle",
          "[FEM][Kronecker][GPU]")
{
   const real_t eps = std::numeric_limits<real_t>::epsilon();
   const real_t op_tol = real_t(1e3) * eps;

   // 2D H1 p=2, SFC-ordered, stretched, and translated.
   TestSpace sp(2, 2, false, true, true, true);
   FiniteElementSpace &fes = *sp.fes;
   const int n = fes.GetTrueVSize();
   const Array<int> ess_tdofs = GetAllBdrTrueDofs(sp.mesh, fes);
   const Array<int> partial_tdofs = GetPartialBdrTrueDofs(sp.mesh, fes);

   SECTION("DiagonalPolicy, FormLinearSystem, and alpha == 0")
   {
      ConstantCoefficient cd(real_t(1.75)), cm(real_t(0.5));

      // SetAssemblyLevel(KRONECKER) preserves default DIAG_KEEP and explicit
      // DIAG_ZERO (set before or after SetAssemblyLevel); DIAG_KEEP maps to
      // DIAG_ONE in FormSystemMatrix/FormLinearSystem.
      BilinearForm a_kron(&fes);
      a_kron.SetAssemblyLevel(AssemblyLevel::KRONECKER);
      REQUIRE(a_kron.GetDiagonalPolicy() == Operator::DIAG_KEEP);
      const auto *kext = dynamic_cast<const KroneckerBilinearFormExtension *>(
                            a_kron.GetExtension());
      REQUIRE(kext != nullptr);
      REQUIRE_FALSE(kext->IsAssembled());

      auto check_handle_ownership = [](const OperatorHandle &h,
                                       const BilinearForm &bf)
      {
         REQUIRE(h.Ptr() != nullptr);
         REQUIRE(h.OwnsOperator() == (h.Ptr() != bf.GetExtension()));
      };

      BilinearForm a_leg_z(&fes), a_kron_z(&fes), a_kron_z_after(&fes);
      AssembleHelmholtz(a_leg_z, cd, cm, false, Operator::DIAG_ZERO);
      AssembleHelmholtz(a_kron_z, cd, cm, true, Operator::DIAG_ZERO);
      REQUIRE(a_kron_z.GetDiagonalPolicy() == Operator::DIAG_ZERO);

      a_kron_z_after.SetAssemblyLevel(AssemblyLevel::KRONECKER);
      a_kron_z_after.SetDiagonalPolicy(Operator::DIAG_ZERO);
      a_kron_z_after.AddDomainIntegrator(new DiffusionIntegrator(cd));
      a_kron_z_after.AddDomainIntegrator(new MassIntegrator(cm));
      a_kron_z_after.Assemble();
      REQUIRE(a_kron_z_after.GetDiagonalPolicy() == Operator::DIAG_ZERO);

      OperatorHandle Az_leg, Az_kron, Az_kron_after;
      a_leg_z.FormSystemMatrix(ess_tdofs, Az_leg);
      a_kron_z.FormSystemMatrix(ess_tdofs, Az_kron);
      a_kron_z_after.FormSystemMatrix(ess_tdofs, Az_kron_after);
      check_handle_ownership(Az_kron, a_kron_z);
      check_handle_ownership(Az_kron_after, a_kron_z_after);
      CheckOperatorParity(*Az_leg, *Az_kron, op_tol, 12,
                          "DIAG_ZERO before SetAssemblyLevel");
      CheckOperatorParity(*Az_leg, *Az_kron_after, op_tol, 13,
                          "DIAG_ZERO after SetAssemblyLevel");

      // Assemble default-DIAG_KEEP form and verify FormSystemMatrix parity
      // against legacy DIAG_ONE and explicit Kronecker DIAG_ONE.
      a_kron.AddDomainIntegrator(new DiffusionIntegrator(cd));
      a_kron.AddDomainIntegrator(new MassIntegrator(cm));
      a_kron.Assemble();
      REQUIRE(kext->IsAssembled());
      REQUIRE(kext->Height() == n);
      REQUIRE(kext->Width() == n);

      BilinearForm a_leg_one(&fes), a_kron_one(&fes);
      AssembleHelmholtz(a_leg_one, cd, cm, false, Operator::DIAG_ONE);
      AssembleHelmholtz(a_kron_one, cd, cm, true, Operator::DIAG_ONE);
      REQUIRE(a_kron_one.GetDiagonalPolicy() == Operator::DIAG_ONE);

      OperatorHandle A_leg_one, A_kron_keep, A_kron_one;
      a_leg_one.FormSystemMatrix(ess_tdofs, A_leg_one);
      a_kron.FormSystemMatrix(ess_tdofs, A_kron_keep);
      a_kron_one.FormSystemMatrix(ess_tdofs, A_kron_one);
      check_handle_ownership(A_kron_keep, a_kron);
      check_handle_ownership(A_kron_one, a_kron_one);
      CheckOperatorParity(*A_leg_one, *A_kron_keep, op_tol, 14,
                          "DIAG_KEEP vs legacy DIAG_ONE");
      CheckOperatorParity(*A_leg_one, *A_kron_one, op_tol, 15,
                          "Explicit DIAG_ONE vs legacy DIAG_ONE");

      // FormSystemMatrix with empty ess_tdofs and partial ess_tdofs (fresh
      // legacy forms since FormSystemMatrix mutates SparseMatrix in-place).
      Array<int> empty_ess;
      BilinearForm a_leg_empty(&fes);
      AssembleHelmholtz(a_leg_empty, cd, cm, false, Operator::DIAG_ONE);
      OperatorHandle A_leg_empty, A_kron_empty;
      a_leg_empty.FormSystemMatrix(empty_ess, A_leg_empty);
      a_kron.FormSystemMatrix(empty_ess, A_kron_empty);
      check_handle_ownership(A_kron_empty, a_kron);
      CheckOperatorParity(*A_leg_empty, *A_kron_empty, op_tol, 16,
                          "FormSystemMatrix empty ess_tdofs");

      BilinearForm a_leg_part(&fes);
      AssembleHelmholtz(a_leg_part, cd, cm, false, Operator::DIAG_ONE);
      OperatorHandle A_leg_part, A_kron_part;
      a_leg_part.FormSystemMatrix(partial_tdofs, A_leg_part);
      a_kron.FormSystemMatrix(partial_tdofs, A_kron_part);
      check_handle_ownership(A_kron_part, a_kron);
      CheckOperatorParity(*A_leg_part, *A_kron_part, op_tol, 17,
                          "FormSystemMatrix partial ess_tdofs");

      // alpha == 0 must leave y untouched for both AddMult and AddMultTranspose.
      {
         Vector v(n), y0(n), y_zero(n);
         FillSignedRandom(v, 11);
         FillSignedRandom(y0, 22);
         const Operator &op_kron = a_kron;

         y_zero = y0;
         op_kron.AddMult(v, y_zero, real_t(0));
         REQUIRE(L2Diff(y_zero, y0) == real_t(0));

         y_zero = y0;
         op_kron.AddMultTranspose(v, y_zero, real_t(0));
         REQUIRE(L2Diff(y_zero, y0) == real_t(0));
      }

      // FormLinearSystem + RecoverFEMSolution (copy_interior = 0, 1) under
      // all-boundary, partial-boundary, and empty (natural) BCs.
      Vector x_init(n), b_init(n), X_rec(n);
      FillSignedRandom(x_init, 33);
      FillSignedRandom(b_init, 44);
      FillSignedRandom(X_rec, 55);

      const Array<int> *bc_sets[3] = {&ess_tdofs, &partial_tdofs, &empty_ess};
      const char *bc_names[3] = {"all_bdr", "partial_bdr", "empty_bdr"};

      for (int bc = 0; bc < 3; ++bc)
      {
         for (int copy_int = 0; copy_int <= 1; ++copy_int)
         {
            CAPTURE(bc_names[bc], copy_int);
            BilinearForm a_leg(&fes);
            AssembleHelmholtz(a_leg, cd, cm, false);

            GridFunction x_leg(&fes), x_kron(&fes);
            x_leg = x_init;
            x_kron = x_init;
            Vector b_leg(b_init), b_kron(b_init), X_leg, B_leg, X_kron, B_kron;
            OperatorHandle A_leg, A_kron;

            a_leg.FormLinearSystem(*bc_sets[bc], x_leg, b_leg, A_leg, X_leg,
                                   B_leg, copy_int);
            a_kron.FormLinearSystem(*bc_sets[bc], x_kron, b_kron, A_kron,
                                    X_kron, B_kron, copy_int);
            check_handle_ownership(A_kron, a_kron);

            if (bc == 2 && copy_int == 0)
            {
               REQUIRE(X_leg.Norml2() == real_t(0));
               REQUIRE(X_kron.Norml2() <= op_tol * x_init.Norml2());
            }
            else
            {
               REQUIRE(X_leg.Norml2() > real_t(0));
               REQUIRE(L2Diff(X_kron, X_leg) <= op_tol * X_leg.Norml2());
            }
            REQUIRE(B_leg.Norml2() > real_t(0));
            REQUIRE(L2Diff(B_kron, B_leg) <= op_tol * B_leg.Norml2());
            CheckOperatorParity(*A_leg, *A_kron, op_tol,
                                100 + 10 * bc + copy_int,
                                "FormLinearSystem operator parity");

            X_leg = X_rec;
            X_kron = X_rec;
            a_leg.RecoverFEMSolution(X_leg, b_leg, x_leg);
            a_kron.RecoverFEMSolution(X_kron, b_kron, x_kron);
            REQUIRE(x_leg.Norml2() > real_t(0));
            REQUIRE(L2Diff(x_kron, x_leg) <= op_tol * x_leg.Norml2());
         }
      }

      // Degenerate case: 1-element p=1 mesh where all DOFs are essential.
      {
         Mesh m1 = Mesh::MakeCartesian2D(1, 1, Element::QUADRILATERAL, false,
                                         real_t(1.3), real_t(0.8));
         H1_FECollection fec1(1, 2);
         FiniteElementSpace fes1(&m1, &fec1);
         const int n1 = fes1.GetTrueVSize();
         const Array<int> all_ess = GetAllBdrTrueDofs(m1, fes1);
         REQUIRE(all_ess.Size() == n1);

         BilinearForm a_leg1(&fes1), a_kron1(&fes1);
         AssembleHelmholtz(a_leg1, cd, cm, false);
         AssembleHelmholtz(a_kron1, cd, cm, true);

         GridFunction x_leg1(&fes1), x_kron1(&fes1);
         FillSignedRandom(x_leg1, 71);
         x_kron1 = x_leg1;
         Vector b_leg1(n1), b_kron1(n1), X_leg1, B_leg1, X_kron1, B_kron1;
         FillSignedRandom(b_leg1, 72);
         b_kron1 = b_leg1;
         OperatorHandle A_leg1, A_kron1;
         a_leg1.FormLinearSystem(all_ess, x_leg1, b_leg1, A_leg1, X_leg1,
                                 B_leg1);
         a_kron1.FormLinearSystem(all_ess, x_kron1, b_kron1, A_kron1, X_kron1,
                                  B_kron1);
         check_handle_ownership(A_kron1, a_kron1);
         REQUIRE(X_leg1.Norml2() > real_t(0));
         REQUIRE(B_leg1.Norml2() > real_t(0));
         REQUIRE(L2Diff(X_kron1, X_leg1) <= op_tol * X_leg1.Norml2());
         REQUIRE(L2Diff(B_kron1, B_leg1) <= op_tol * B_leg1.Norml2());
         CheckOperatorParity(*A_leg1, *A_kron1, op_tol, 73,
                             "All-DOFs-essential 1-element p=1");

         Vector X_rec1(n1);
         FillSignedRandom(X_rec1, 74);
         X_leg1 = X_rec1;
         X_kron1 = X_rec1;
         a_leg1.RecoverFEMSolution(X_leg1, b_leg1, x_leg1);
         a_kron1.RecoverFEMSolution(X_kron1, b_kron1, x_kron1);
         REQUIRE(x_leg1.Norml2() > real_t(0));
         REQUIRE(L2Diff(x_kron1, x_leg1) <= op_tol * x_leg1.Norml2());
      }

      // 1D H1, 3D H1, and 2D NURBS FormSystemMatrix, FormLinearSystem, and
      // RecoverFEMSolution parity.
      struct BCCase { int dim; bool is_nurbs; const char *name; };
      const BCCase cases[3] =
      {
         {1, false, "1D H1"},
         {3, false, "3D H1"},
         {2, true,  "2D NURBS"}
      };
      for (int c = 0; c < 3; ++c)
      {
         CAPTURE(cases[c].name);
         TestSpace sp_c(cases[c].dim, 2, cases[c].is_nurbs,
                        cases[c].dim == 3, !cases[c].is_nurbs, true);
         FiniteElementSpace &fes_c = *sp_c.fes;
         const int nc = fes_c.GetTrueVSize();
         const Array<int> ess_c = GetPartialBdrTrueDofs(sp_c.mesh, fes_c);

         BilinearForm a_leg_c(&fes_c), a_kron_c(&fes_c);
         AssembleHelmholtz(a_leg_c, cd, cm, false);
         AssembleHelmholtz(a_kron_c, cd, cm, true);

         OperatorHandle Asm_l, Asm_k;
         a_leg_c.FormSystemMatrix(ess_c, Asm_l);
         a_kron_c.FormSystemMatrix(ess_c, Asm_k);
         check_handle_ownership(Asm_k, a_kron_c);
         CheckOperatorParity(*Asm_l, *Asm_k, op_tol, 80 + c,
                             "1D/3D/NURBS FormSystemMatrix parity");

         BilinearForm a_leg_ls(&fes_c);
         AssembleHelmholtz(a_leg_ls, cd, cm, false);
         GridFunction xl(&fes_c), xk(&fes_c);
         FillSignedRandom(xl, 85 + c);
         xk = xl;
         Vector bl(nc), bk(nc), Xl, Bl, Xk, Bk, X_rec_c(nc);
         FillSignedRandom(bl, 90 + c);
         bk = bl;
         FillSignedRandom(X_rec_c, 95 + c);
         OperatorHandle Al, Ak;
         a_leg_ls.FormLinearSystem(ess_c, xl, bl, Al, Xl, Bl, 1);
         a_kron_c.FormLinearSystem(ess_c, xk, bk, Ak, Xk, Bk, 1);
         check_handle_ownership(Ak, a_kron_c);
         REQUIRE(Xl.Norml2() > real_t(0));
         REQUIRE(Bl.Norml2() > real_t(0));
         REQUIRE(L2Diff(Xk, Xl) <= op_tol * Xl.Norml2());
         REQUIRE(L2Diff(Bk, Bl) <= op_tol * Bl.Norml2());
         CheckOperatorParity(*Al, *Ak, op_tol, 98 + c,
                             "1D/3D/NURBS FormLinearSystem parity");

         Xl = X_rec_c;
         Xk = X_rec_c;
         a_leg_ls.RecoverFEMSolution(Xl, bl, xl);
         a_kron_c.RecoverFEMSolution(Xk, bk, xk);
         REQUIRE(xl.Norml2() > real_t(0));
         REQUIRE(L2Diff(xk, xl) <= op_tol * xl.Norml2());
      }
   }

   SECTION("Integrator modes, default/signed coefficients, and 1D factors")
   {
      ConstantCoefficient c125(real_t(1.25)), c05(real_t(0.5)),
                          cm04(real_t(-0.4)), cm25(real_t(-2.5)),
                          cpos(real_t(1.0)), cneg(real_t(-1.0));

      for (int mode = 0; mode < 4; ++mode)
      {
         CAPTURE(mode);
         BilinearForm a_leg(&fes), a_kron(&fes);
         a_leg.SetDiagonalPolicy(Operator::DIAG_ONE);
         a_kron.SetAssemblyLevel(AssemblyLevel::KRONECKER);

         real_t exp_cd = real_t(0), exp_cm = real_t(0);
         auto add_pair = [&](BilinearForm &a)
         {
            if (mode == 0) // default nullptr Diffusion
            {
               a.AddDomainIntegrator(new DiffusionIntegrator);
               exp_cd = real_t(1);
            }
            else if (mode == 1) // default + negative Mass (mass-only branch)
            {
               a.AddDomainIntegrator(new MassIntegrator);
               a.AddDomainIntegrator(new MassIntegrator(cm25));
               exp_cm = real_t(-1.5);
            }
            else if (mode == 2) // multi-Diffusion + negative Mass
            {
               a.AddDomainIntegrator(new DiffusionIntegrator(c125));
               a.AddDomainIntegrator(new DiffusionIntegrator(c05));
               a.AddDomainIntegrator(new MassIntegrator(cm04));
               exp_cd = real_t(1.75);
               exp_cm = real_t(-0.4);
            }
            else // cancelling zero-sum
            {
               a.AddDomainIntegrator(new DiffusionIntegrator(cpos));
               a.AddDomainIntegrator(new DiffusionIntegrator(cneg));
            }
         };
         add_pair(a_leg);
         add_pair(a_kron);

         // skip_zeros = 0 retains CSR diagonals for DIAG_ONE on mode 3.
         a_leg.Assemble(0);
         a_leg.Finalize(0);
         a_kron.Assemble();

         const auto *kext =
            dynamic_cast<const KroneckerBilinearFormExtension *>(
               a_kron.GetExtension());
         REQUIRE(kext != nullptr);
         REQUIRE(std::abs(kext->GetDiffusionCoefficient() - exp_cd) <= op_tol);
         REQUIRE(std::abs(kext->GetMassCoefficient() - exp_cm) <= op_tol);

         if (mode == 0)
         {
            int prod = 1;
            for (int d = 0; d < 2; ++d)
            {
               const DenseMatrix &Md = kext->GetMass1D(d);
               const DenseMatrix &Kd = kext->GetStiffness1D(d);
               REQUIRE(Md.Height() == Md.Width());
               REQUIRE(Kd.Height() == Md.Height());
               REQUIRE(Kd.Width() == Md.Width());
               prod *= Md.Height();
            }
            REQUIRE(prod == fes.GetVSize());
            REQUIRE(IsValidPerm(kext->GetLexToMFEM(), fes.GetVSize()));
         }

         CheckOperatorParity(a_leg, a_kron, op_tol, 101 + mode,
                             "integrator mode", mode == 3);

         if (mode == 3)
         {
            OperatorHandle A_leg, A_kron;
            a_leg.FormSystemMatrix(ess_tdofs, A_leg);
            a_kron.FormSystemMatrix(ess_tdofs, A_kron);
            CheckOperatorParity(*A_leg, *A_kron, op_tol, 66,
                                "zero-sum FormSystemMatrix");
         }
      }
   }

   SECTION("Re-Assemble() without Update(), Update() after refinement, and "
           "cross-dimension/cross-type Update(new_fes)")
   {
      TestSpace n_sp(2, 2, true);
      FiniteElementSpace &nfes = *n_sp.fes;
      ConstantCoefficient cd(real_t(1.5)), cm(real_t(0.5));

      BilinearForm a_kron(&nfes);
      AssembleHelmholtz(a_kron, cd, cm, true);
      const auto *kext = dynamic_cast<const KroneckerBilinearFormExtension *>(
                            a_kron.GetExtension());
      REQUIRE(kext != nullptr);
      REQUIRE(kext->IsAssembled());
      REQUIRE(kext->Height() == nfes.GetVSize());
      REQUIRE(kext->Width() == nfes.GetVSize());

      // Mutate coefficients and re-assemble directly without calling Update().
      cd.constant = real_t(3.25);
      cm.constant = real_t(-0.75);
      a_kron.Assemble();
      REQUIRE(kext->IsAssembled());
      REQUIRE(std::abs(kext->GetDiffusionCoefficient() - real_t(3.25)) <=
              op_tol);
      REQUIRE(std::abs(kext->GetMassCoefficient() - real_t(-0.75)) <= op_tol);
      {
         BilinearForm a_leg_reasm(&nfes);
         AssembleHelmholtz(a_leg_reasm, cd, cm, false);
         CheckOperatorParity(a_leg_reasm, a_kron, op_tol, 201,
                             "re-Assemble without Update");
      }

      // UniformRefinement + Update().
      const int old_n = nfes.GetVSize();
      n_sp.mesh.UniformRefinement();
      nfes.Update();
      a_kron.Update();
      REQUIRE(a_kron.GetExtension() == kext);
      REQUIRE_FALSE(kext->IsAssembled());
      REQUIRE(nfes.GetVSize() > old_n);

      a_kron.Assemble();
      REQUIRE(kext->IsAssembled());
      REQUIRE(a_kron.Height() == nfes.GetVSize());
      REQUIRE(a_kron.Width() == nfes.GetVSize());
      REQUIRE(kext->Height() == nfes.GetVSize());
      REQUIRE(kext->Width() == nfes.GetVSize());
      {
         BilinearForm a_leg_ref(&nfes);
         AssembleHelmholtz(a_leg_ref, cd, cm, false);
         CheckOperatorParity(a_leg_ref, a_kron, op_tol, 202,
                             "Update after NURBS UniformRefinement");
      }

      // Cross-dimension and cross-type rebinding via Update(new_fes):
      // 2D NURBS -> 3D H1 -> 1D H1 -> 2D H1 -> 2D NURBS.
      TestSpace sp3(3, 2, false, true, true);
      TestSpace sp1(1, 3, false, false, true);
      FiniteElementSpace *targets[4] =
      {
         sp3.fes.get(), sp1.fes.get(), &fes, &nfes
      };
      const char *target_labels[4] =
      {
         "Update(3D H1)", "Update(1D H1)", "Update(2D H1)", "Update(2D NURBS)"
      };
      Array<int> empty_ess;
      for (int t = 0; t < 4; ++t)
      {
         CAPTURE(target_labels[t]);
         a_kron.Update(targets[t]);
         REQUIRE(a_kron.GetExtension() == kext);
         REQUIRE_FALSE(kext->IsAssembled());
         a_kron.Assemble();
         const int nt = targets[t]->GetVSize();
         REQUIRE(a_kron.Height() == nt);
         REQUIRE(a_kron.Width() == nt);
         REQUIRE(kext->Height() == nt);
         REQUIRE(kext->Width() == nt);

         BilinearForm a_leg_t(targets[t]);
         AssembleHelmholtz(a_leg_t, cd, cm, false);
         CheckOperatorParity(a_leg_t, a_kron, op_tol, 210 + t,
                             target_labels[t]);

         // Exercise the extension directly via empty-ess FormSystemMatrix.
         OperatorHandle Al_e, Ak_e;
         a_leg_t.FormSystemMatrix(empty_ess, Al_e);
         a_kron.FormSystemMatrix(empty_ess, Ak_e);
         REQUIRE(Ak_e.OwnsOperator() == (Ak_e.Ptr() != a_kron.GetExtension()));
         CheckOperatorParity(*Al_e, *Ak_e, op_tol, 220 + t,
                             "Update(new_fes) empty-ess FormSystemMatrix");
      }
   }
}

TEST_CASE("Kronecker BilinearForm 1D/3D and NURBS parity",
          "[FEM][Kronecker][GPU]")
{
   const real_t eps = std::numeric_limits<real_t>::epsilon();
   const real_t op_tol = real_t(1e3) * eps;
   const real_t rat_tol = std::max(op_tol, real_t(1e-6));
#ifdef MFEM_USE_SINGLE
   const real_t cg_rtol = real_t(5e-5);
   const real_t sol_tol = real_t(5e-3);
#else
   const real_t cg_rtol = real_t(1e-12);
   const real_t sol_tol = real_t(1e-9);
#endif
   const real_t len[3] = {real_t(1.3), real_t(0.8), real_t(1.1)};
   const real_t shift[3] = {real_t(-0.7), real_t(1.2), real_t(-0.4)};

   auto run_parity = [&](const int dim, const int order, const bool is_nurbs,
                         const bool sfc, const bool stretch,
                         const bool translate)
   {
      CAPTURE(dim, order, is_nurbs, sfc, stretch, translate);
      TestSpace sp(dim, order, is_nurbs, sfc, stretch, translate);
      ConstantCoefficient cd(real_t(1.75)), cm(real_t(0.5));
      BilinearForm a_leg(sp.fes.get()), a_kron(sp.fes.get());
      AssembleHelmholtz(a_leg, cd, cm, false);
      AssembleHelmholtz(a_kron, cd, cm, true);
      CheckOperatorParity(a_leg, a_kron, op_tol, 300 + dim * 10 + order,
                          "run_parity");
   };

   // Check stretched NURBS Mass (exact polynomial) and Diffusion (vs ir_hi).
   auto check_stretched_nurbs = [&](FiniteElementSpace &fes,
                                    const Geometry::Type geom,
                                    const int ir_order, const int seed,
                                    const char *label)
   {
      ConstantCoefficient cd(real_t(1.75)), cm(real_t(0.5));
      BilinearForm m_leg(&fes), m_kron(&fes);
      m_kron.SetAssemblyLevel(AssemblyLevel::KRONECKER);
      m_leg.AddDomainIntegrator(new MassIntegrator(cm));
      m_kron.AddDomainIntegrator(new MassIntegrator(cm));
      m_leg.Assemble();
      m_leg.Finalize();
      m_kron.Assemble();
      CheckOperatorParity(m_leg, m_kron, op_tol, seed, label);

      const IntegrationRule &ir_hi = IntRules.Get(geom, ir_order);
      BilinearForm k_ref(&fes), k_kron(&fes);
      k_kron.SetAssemblyLevel(AssemblyLevel::KRONECKER);
      auto *di_ref = new DiffusionIntegrator(cd);
      di_ref->SetIntRule(&ir_hi);
      k_ref.AddDomainIntegrator(di_ref);
      k_kron.AddDomainIntegrator(new DiffusionIntegrator(cd));
      k_ref.Assemble();
      k_ref.Finalize();
      k_kron.Assemble();
      CheckOperatorParity(k_ref, k_kron, rat_tol, seed + 50, label);
   };

   SECTION("1D H1 p=3 stretched and translated")
   {
      run_parity(1, 3, false, false, true, true);
   }
   SECTION("1D single-patch NURBS (affine p=2 and stretched p=3, shifted)")
   {
      run_parity(1, 2, true, false, false, true);

      // Stretched p=3 has mass degree 3p-1 = 8 > 2p+1 = 7 and rational 1/x'.
      TestSpace sp1(1, 3, true, false, true, true);
      check_stretched_nurbs(*sp1.fes, Geometry::SEGMENT, 18, 320,
                            "1D stretched NURBS p=3");
   }
   SECTION("3D non-cubic H1 p=2 SFC stretched and translated")
   {
      run_parity(3, 2, false, true, true, true);
   }
   SECTION("3D non-cubic NURBS p=2 with non-uniform knots (affine & stretched)")
   {
      Mesh mesh = MakeBoxNURBS(3, len, 2);
      // Insert asymmetric knots so all 3 axes have distinct NCP and non-uniform
      // parametric span widths.
      Vector k0(0), k1(1), k2(2);
      k1[0] = real_t(0.25);
      k2[0] = real_t(0.2);
      k2[1] = real_t(0.75);
      Array<Vector *> knots(3);
      knots[0] = &k0;
      knots[1] = &k1;
      knots[2] = &k2;
      mesh.KnotInsert(knots);
      TranslateMesh(mesh, shift);

      REQUIRE(mesh.NURBSExt()->GetKnotVector(0)->GetNCP() == 4);
      REQUIRE(mesh.NURBSExt()->GetKnotVector(1)->GetNCP() == 5);
      REQUIRE(mesh.NURBSExt()->GetKnotVector(2)->GetNCP() == 6);

      NURBSFECollection fec;
      FiniteElementSpace fes(&mesh, &fec);
      {
         ConstantCoefficient cd(real_t(1.75)), cm(real_t(0.5));
         BilinearForm a_leg(&fes), a_kron(&fes);
         AssembleHelmholtz(a_leg, cd, cm, false);
         AssembleHelmholtz(a_kron, cd, cm, true);

         const auto *kext =
            dynamic_cast<const KroneckerBilinearFormExtension *>(
               a_kron.GetExtension());
         REQUIRE(kext != nullptr);
         REQUIRE(kext->GetMass1D(0).Height() == 4);
         REQUIRE(kext->GetMass1D(1).Height() == 5);
         REQUIRE(kext->GetMass1D(2).Height() == 6);

         CheckOperatorParity(a_leg, a_kron, op_tol, 340,
                             "3D non-cubic affine NURBS");
      }

      // Stretch geometry to exercise non-constant 3D separable Jacobians.
      StretchMesh(mesh, len, shift);
      check_stretched_nurbs(fes, Geometry::CUBE, 12, 345,
                            "3D non-cubic stretched NURBS");
   }
   SECTION("Anisotropic 2D NURBS orders (px=2, py=3, shifted)")
   {
      Mesh mesh = MakeBoxNURBS(2, len, 1);
      TranslateMesh(mesh, shift);
      Array<int> aniso_order(2);
      aniso_order[0] = 2;
      aniso_order[1] = 3;
      NURBSFECollection fec;
      // FiniteElementSpace takes ownership of aniso_ext (own_ext = 1).
      auto *aniso_ext = new NURBSExtension(mesh.NURBSExt(), aniso_order);
      FiniteElementSpace fes(&mesh, aniso_ext, &fec);
      REQUIRE(fes.GetNURBSext() == aniso_ext);
      REQUIRE(fes.GetNURBSext() != mesh.NURBSExt());
      REQUIRE(aniso_ext->GetKnotVector(0)->GetOrder() == 2);
      REQUIRE(aniso_ext->GetKnotVector(1)->GetOrder() == 3);

      ConstantCoefficient cd(real_t(1.75)), cm(real_t(0.5));
      BilinearForm a_leg(&fes), a_kron(&fes);
      AssembleHelmholtz(a_leg, cd, cm, false);
      AssembleHelmholtz(a_kron, cd, cm, true);

      const auto *kext = dynamic_cast<const KroneckerBilinearFormExtension *>(
                            a_kron.GetExtension());
      REQUIRE(kext != nullptr);
      const int nx = aniso_ext->GetKnotVector(0)->GetNCP();
      const int ny = aniso_ext->GetKnotVector(1)->GetNCP();
      REQUIRE(nx != ny);
      REQUIRE(kext->GetMass1D(0).Height() == nx);
      REQUIRE(kext->GetMass1D(1).Height() == ny);
      REQUIRE(kext->GetStiffness1D(0).Height() == nx);
      REQUIRE(kext->GetStiffness1D(1).Height() == ny);
      REQUIRE(nx * ny == fes.GetVSize());

      CheckOperatorParity(a_leg, a_kron, op_tol, 350, "anisotropic 2D NURBS");
   }
   SECTION("2D NURBS with non-uniform knots, repeated C0 knot, and shift")
   {
      Mesh mesh = MakeBoxNURBS(2, len, 2);
      Vector k0(2), k1(1);
      k0[0] = real_t(0.2);
      k0[1] = real_t(0.5); // repeats existing 0.5 -> C0 multiplicity
      k1[0] = real_t(0.75);
      Array<Vector *> knots(2);
      knots[0] = &k0;
      knots[1] = &k1;
      mesh.KnotInsert(knots);
      TranslateMesh(mesh, shift);

      REQUIRE(mesh.NURBSExt()->GetKnotVector(0)->GetNCP() == 6);
      REQUIRE(mesh.NURBSExt()->GetKnotVector(0)->GetNE() == 3);
      REQUIRE(mesh.NURBSExt()->GetKnotVector(1)->GetNCP() == 5);
      REQUIRE(mesh.NURBSExt()->GetKnotVector(1)->GetNE() == 3);

      NURBSFECollection fec;
      FiniteElementSpace fes(&mesh, &fec);
      ConstantCoefficient cd(real_t(1.75)), cm(real_t(0.5));
      BilinearForm a_leg(&fes), a_kron(&fes);
      AssembleHelmholtz(a_leg, cd, cm, false);
      AssembleHelmholtz(a_kron, cd, cm, true);

      const auto *kext = dynamic_cast<const KroneckerBilinearFormExtension *>(
                            a_kron.GetExtension());
      REQUIRE(kext != nullptr);
      REQUIRE(kext->GetMass1D(0).Height() == 6);
      REQUIRE(kext->GetMass1D(1).Height() == 5);

      CheckOperatorParity(a_leg, a_kron, op_tol, 360,
                          "2D non-uniform C0 NURBS");
   }
   SECTION("Distinct FE and geometric NURBS orders (affine and stretched)")
   {
      // Cover p_g > 2 so stretched mass degree 2*p_fe + p_g - 1 exceeds
      // 2*p_fe + 1 (both p_fe < p_g and inherited fe_ext == nullptr), plus
      // p_fe > p_g.
      struct OrderPair { int geom_order; int fe_order; };
      const OrderPair pairs[3] = { {3, -1}, {3, 1}, {2, 3} };
      const int idx = GENERATE(0, 1, 2);
      const int geom_order = pairs[idx].geom_order;
      const int fe_order = pairs[idx].fe_order;
      CAPTURE(geom_order, fe_order);

      Mesh mesh = MakeBoxNURBS(2, len, geom_order);
      NURBSFECollection fec;
      // FiniteElementSpace takes ownership of a non-null NURBSExtension.
      // NURBSExtension(parent, newOrder) only elevates, so clone a matching
      // lower-order extension when fe_order < geom_order.
      NURBSExtension *fe_ext = nullptr;
      if (fe_order >= 0)
      {
         if (fe_order < geom_order)
         {
            Mesh fe_mesh = MakeBoxNURBS(2, len, fe_order);
            fe_ext = new NURBSExtension(*fe_mesh.NURBSExt());
         }
         else
         {
            fe_ext = new NURBSExtension(mesh.NURBSExt(), fe_order);
         }
      }
      FiniteElementSpace fes(&mesh, fe_ext, &fec);
      REQUIRE((fes.GetNURBSext() == mesh.NURBSExt()) == (fe_order < 0));
      const int expected_order = (fe_order < 0) ? geom_order : fe_order;
      REQUIRE(fes.GetNURBSext()->GetKnotVector(0)->GetOrder() ==
              expected_order);
      REQUIRE(fes.GetNURBSext()->GetKnotVector(1)->GetOrder() ==
              expected_order);

      {
         ConstantCoefficient cd(real_t(1.75)), cm(real_t(0.5));
         BilinearForm a_leg(&fes), a_kron(&fes);
         AssembleHelmholtz(a_leg, cd, cm, false);
         AssembleHelmholtz(a_kron, cd, cm, true);
         CheckOperatorParity(a_leg, a_kron, op_tol, 370 + idx,
                             "distinct orders affine");
      }

      StretchMesh(mesh, len);
      const int ir_order = 4 * std::max(geom_order, expected_order) + 6;
      check_stretched_nurbs(fes, Geometry::SQUARE, ir_order, 380 + idx,
                            "distinct orders stretched");
   }
   SECTION("Non-GLL H1 basis (Bernstein / BasisType::Positive)")
   {
      Mesh mesh = Mesh::MakeCartesian2D(3, 2, Element::QUADRILATERAL, false,
                                        len[0], len[1], true);
      StretchMesh(mesh, len);
      TranslateMesh(mesh, shift);
      H1_FECollection fec(2, 2, BasisType::Positive);
      FiniteElementSpace fes(&mesh, &fec);

      ConstantCoefficient cd(real_t(1.75)), cm(real_t(0.5));
      BilinearForm a_leg(&fes), a_kron(&fes);
      AssembleHelmholtz(a_leg, cd, cm, false);
      AssembleHelmholtz(a_kron, cd, cm, true);
      CheckOperatorParity(a_leg, a_kron, op_tol, 390, "Bernstein H1");
   }
   SECTION("Extreme domain scales in 1D and 3D (H1 and NURBS)")
   {
#ifdef MFEM_USE_SINGLE
      const real_t scale = GENERATE(real_t(1e-3), real_t(1e3));
#else
      const real_t scale = GENERATE(real_t(1e-5), real_t(1e5));
#endif
      const int dim = GENERATE(1, 3);
      const bool is_nurbs = GENERATE(false, true);
      CAPTURE(scale, dim, is_nurbs);

      const real_t slen[3] =
      {
         scale * len[0], scale * len[1], scale * len[2]
      };
      const real_t sshift[3] =
      {
         scale * shift[0], scale * shift[1], scale * shift[2]
      };

      Mesh mesh;
      std::unique_ptr<FiniteElementCollection> fec;
      if (is_nurbs)
      {
         mesh = MakeBoxNURBS(dim, slen, 2);
         fec = std::make_unique<NURBSFECollection>(2);
      }
      else
      {
         if (dim == 1)
         {
            mesh = Mesh::MakeCartesian1D(4, slen[0]);
         }
         else
         {
            mesh = Mesh::MakeCartesian3D(1, 2, 3, Element::HEXAHEDRON,
                                         slen[0], slen[1], slen[2], true);
         }
         StretchMesh(mesh, slen);
         fec = std::make_unique<H1_FECollection>(2, dim);
      }
      TranslateMesh(mesh, sshift);
      FiniteElementSpace fes(&mesh, fec.get());

      // Match diffusion (L^(d-2)) and mass (cm * L^d) magnitudes at all scales.
      ConstantCoefficient cd(real_t(1.75));
      ConstantCoefficient cm(real_t(0.5) / (scale * scale));
      BilinearForm a_leg(&fes), a_kron(&fes);
      AssembleHelmholtz(a_leg, cd, cm, false);
      AssembleHelmholtz(a_kron, cd, cm, true);
      CheckOperatorParity(a_leg, a_kron, op_tol,
                          400 + dim * 10 + (is_nurbs ? 1 : 0),
                          "extreme domain scale");
   }
   SECTION("Graded non-affine 2D NURBS exactness and manufactured solves")
   {
      // Test both p=2 (where 3p-1 == 2p+1) and p=3 (where 3p-1 == 8 > 2p+1).
      const int order = GENERATE(2, 3);
      CAPTURE(order);

      TestSpace sp(2, order, true, false, true);
      FiniteElementSpace &fes = *sp.fes;
      const int n = fes.GetVSize();
      const Array<int> ess_tdofs = GetAllBdrTrueDofs(sp.mesh, fes);
      const IntegrationRule &ir_hi =
         IntRules.Get(Geometry::SQUARE, 4 * order + 6);

      BilinearForm m_leg(&fes), m_kron(&fes), k_ref(&fes), k_kron(&fes);
      m_kron.SetAssemblyLevel(AssemblyLevel::KRONECKER);
      k_kron.SetAssemblyLevel(AssemblyLevel::KRONECKER);
      m_leg.AddDomainIntegrator(new MassIntegrator);
      m_kron.AddDomainIntegrator(new MassIntegrator);
      auto *di_ref = new DiffusionIntegrator;
      di_ref->SetIntRule(&ir_hi);
      k_ref.AddDomainIntegrator(di_ref);
      k_kron.AddDomainIntegrator(new DiffusionIntegrator);
      m_leg.Assemble();
      m_leg.Finalize();
      m_kron.Assemble();
      k_ref.Assemble();
      k_ref.Finalize();
      k_kron.Assemble();

      // Mass is an exact degree-(3p-1) polynomial on graded NURBS.
      CheckOperatorParity(m_leg, m_kron, op_tol, 450 + order,
                          "graded NURBS mass");

      // Diffusion matches high-order reference quadrature on rational 1/x'
      // and annihilates constants (pre-fill tmp to prevent no-op pass).
      CheckOperatorParity(k_ref, k_kron, rat_tol, 460 + order,
                          "graded NURBS diffusion");
      {
         Vector ones(n), tmp(n), x(n), y_ref(n);
         ones = real_t(1);
         FillSignedRandom(x, 77 + order);
         k_ref.Mult(x, y_ref);
         const real_t kn = y_ref.Norml2();
         REQUIRE(kn > real_t(0));
         tmp = real_t(-7.0);
         k_kron.Mult(ones, tmp);
         REQUIRE(tmp.Norml2() <= op_tol * kn);
      }

      // Linear harmonic patch test.
      FunctionCoefficient u_lin([](const Vector &pt)
      {
         return real_t(1.0) + real_t(1.2) * pt(0) - real_t(0.5) * pt(1);
      });
      GridFunction x_exact(&fes), x_num(&fes);
      x_exact.ProjectCoefficient(u_lin);
      REQUIRE(x_exact.Norml2() > real_t(0));
      x_num = x_exact;
      x_num.SetSubVectorComplement(ess_tdofs, real_t(0));
      Vector b_zero(n), X, B;
      b_zero = real_t(0);
      OperatorHandle A;
      k_kron.FormLinearSystem(ess_tdofs, x_num, b_zero, A, X, B);
      SolveCG(*A, B, X, cg_rtol, "graded NURBS linear patch");
      k_kron.RecoverFEMSolution(X, b_zero, x_num);
      REQUIRE(L2Diff(x_num, x_exact) <= sol_tol * x_exact.Norml2());

      // Non-linear manufactured Poisson solve so 1/x' does not cancel:
      // u(x,y) = sin(pi*x/Lx)*sin(pi*y/Ly) vanishes on [0,Lx]x[0,Ly] boundary.
      const real_t pi = Pi();
      const real_t Lx = len[0], Ly = len[1];
      const real_t lam = pi * pi * (real_t(1) / (Lx * Lx) +
                                    real_t(1) / (Ly * Ly));
      FunctionCoefficient u_nl([=](const Vector &pt)
      {
         return std::sin(pi * pt(0) / Lx) * std::sin(pi * pt(1) / Ly);
      });
      FunctionCoefficient f_nl([=](const Vector &pt)
      {
         return lam * std::sin(pi * pt(0) / Lx) * std::sin(pi * pt(1) / Ly);
      });

      LinearForm rhs(&fes);
      auto *lfi = new DomainLFIntegrator(f_nl);
      lfi->SetIntRule(&ir_hi);
      rhs.AddDomainIntegrator(lfi);
      rhs.Assemble();

      GridFunction u_ref_gf(&fes), u_kron_gf(&fes);
      u_ref_gf = real_t(0);
      u_kron_gf = real_t(0);
      Vector b_ref(rhs), b_kron(rhs), X_ref, B_ref, X_kron, B_kron;
      OperatorHandle A_ref, A_kron;
      k_ref.FormLinearSystem(ess_tdofs, u_ref_gf, b_ref, A_ref, X_ref, B_ref);
      k_kron.FormLinearSystem(ess_tdofs, u_kron_gf, b_kron, A_kron, X_kron,
                              B_kron);
      REQUIRE(B_ref.Norml2() > real_t(0));
      REQUIRE(X_kron.Norml2() == real_t(0));
      REQUIRE(L2Diff(B_kron, B_ref) <= op_tol * B_ref.Norml2());

      SolveCG(*A_ref, B_ref, X_ref, cg_rtol, "graded NURBS nl ref");
      SolveCG(*A_kron, B_kron, X_kron, cg_rtol, "graded NURBS nl kron");
      k_ref.RecoverFEMSolution(X_ref, b_ref, u_ref_gf);
      k_kron.RecoverFEMSolution(X_kron, b_kron, u_kron_gf);

      REQUIRE(u_ref_gf.Norml2() > real_t(0));
      REQUIRE(L2Diff(u_kron_gf, u_ref_gf) <=
              std::max(sol_tol, real_t(1e-6)) * u_ref_gf.Norml2());
      const real_t l2_err = u_kron_gf.ComputeL2Error(u_nl);
      const real_t l2_ref = u_ref_gf.ComputeL2Error(u_nl);
      REQUIRE(std::abs(l2_err - l2_ref) <=
              std::max(sol_tol, real_t(1e-6)) * l2_ref);
      REQUIRE(l2_err < (order == 2 ? real_t(4e-2) : real_t(5e-3)));
   }
}

TEST_CASE("Kronecker BilinearForm aliasing and host-device sync",
          "[FEM][Kronecker][GPU]")
{
   const real_t eps = std::numeric_limits<real_t>::epsilon();
   const real_t op_tol = real_t(1e3) * eps;
#ifdef MFEM_USE_SINGLE
   const real_t cg_rtol = real_t(5e-5);
   const real_t sol_tol = real_t(5e-3);
#else
   const real_t cg_rtol = real_t(1e-12);
   const real_t sol_tol = real_t(1e-9);
#endif

   SECTION("2D identity vs permuted device sync, aliasing, and linear system")
   {
      const bool sfc = GENERATE(false, true);
      const int order = sfc ? 2 : 1;
      const bool expect_identity = !sfc;
      CAPTURE(order, sfc, expect_identity);

      TestSpace sp(2, order, false, sfc, true, true);
      FiniteElementSpace &fes = *sp.fes;
      const int n = fes.GetVSize();

      ConstantCoefficient cd(real_t(1.75)), cm(real_t(0.5));
      BilinearForm a_leg(&fes), a_kron(&fes);
      AssembleHelmholtz(a_leg, cd, cm, false);
      AssembleHelmholtz(a_kron, cd, cm, true);

      const auto *kext = dynamic_cast<const KroneckerBilinearFormExtension *>(
                            a_kron.GetExtension());
      REQUIRE(kext != nullptr);
      REQUIRE(IsIdentityPerm(kext->GetLexToMFEM()) == expect_identity);

      CheckDeviceOpParity(a_leg, a_kron, op_tol, 404 + order,
                          "2D unconstrained device parity");
      CheckDeviceAliasing(a_leg, a_kron, op_tol, 404 + order,
                          "2D device aliasing");

      // Constrained operator via FormSystemMatrix with device-resident
      // ess_tdofs for both identity (!sfc) and permuted (sfc) paths.
      const Array<int> ess_tdofs = GetAllBdrTrueDofs(sp.mesh, fes);
      Array<int> ess_tdofs_d;
      CopyToDevice(ess_tdofs, ess_tdofs_d);

      BilinearForm a_leg_sm(&fes);
      AssembleHelmholtz(a_leg_sm, cd, cm, false);
      OperatorHandle Asm_leg, Asm_kron;
      a_leg_sm.FormSystemMatrix(ess_tdofs, Asm_leg);
      a_kron.FormSystemMatrix(ess_tdofs_d, Asm_kron);
      CheckDeviceOpParity(*Asm_leg, *Asm_kron, op_tol, 450 + order,
                          "2D constrained device parity");

      // End-to-end FormLinearSystem -> CG -> RecoverFEMSolution with
      // device-resident vectors and ess_tdofs.
      Vector x_h(n), b_h(n);
      FillSignedRandom(x_h, 404 + order);
      FillSignedRandom(b_h, 505 + order);

      for (int copy_int = 0; copy_int <= 1; ++copy_int)
      {
         CAPTURE(copy_int);
         BilinearForm a_leg_ls(&fes);
         AssembleHelmholtz(a_leg_ls, cd, cm, false);

         GridFunction x_leg(&fes), x_dev(&fes);
         x_leg = x_h;
         Vector b_leg(b_h), b_dev(n);
         CopyToDevice(x_h, x_dev);
         CopyToDevice(b_h, b_dev);
         CopyToDevice(ess_tdofs, ess_tdofs_d);

         OperatorHandle A_leg, A_kron;
         Vector X_leg, B_leg, X_kron, B_kron;
         a_leg_ls.FormLinearSystem(ess_tdofs, x_leg, b_leg, A_leg, X_leg, B_leg,
                                   copy_int);
         a_kron.FormLinearSystem(ess_tdofs_d, x_dev, b_dev, A_kron, X_kron,
                                 B_kron, copy_int);
         REQUIRE(X_leg.Norml2() > real_t(0));
         REQUIRE(B_leg.Norml2() > real_t(0));
         REQUIRE(L2Diff(X_kron, X_leg) <= op_tol * X_leg.Norml2());
         REQUIRE(L2Diff(B_kron, B_leg) <= op_tol * B_leg.Norml2());

         SolveCG(*A_leg, B_leg, X_leg, cg_rtol, "device pipeline leg");
         SolveCG(*A_kron, B_kron, X_kron, cg_rtol, "device pipeline kron");

         // Place x_dev on host with a sentinel and update alias X_kron on
         // device so a missing x.SyncMemory(X) fails under -d debug.
         Vector X_sol_h(X_kron);
         X_sol_h.HostRead();
         {
            real_t *xh = x_dev.HostWrite();
            for (int i = 0; i < n; ++i) { xh[i] = real_t(-13.0); }
         }
         CopyToDevice(X_sol_h, X_kron);

         a_leg_ls.RecoverFEMSolution(X_leg, b_leg, x_leg);
         a_kron.RecoverFEMSolution(X_kron, b_dev, x_dev);
         REQUIRE(x_leg.Norml2() > real_t(0));
         REQUIRE(L2Diff(x_dev, x_leg) <= sol_tol * x_leg.Norml2());
      }
   }

   SECTION("1D and 3D device sync and aliasing")
   {
      const int dim = GENERATE(1, 3);
      const int order = (dim == 1) ? 3 : 2;
      const bool sfc = (dim == 3);
      CAPTURE(dim, order, sfc);

      TestSpace sp(dim, order, false, sfc, true, true);
      ConstantCoefficient cd(real_t(1.75)), cm(real_t(0.5));
      BilinearForm a_leg(sp.fes.get()), a_kron(sp.fes.get());
      AssembleHelmholtz(a_leg, cd, cm, false);
      AssembleHelmholtz(a_kron, cd, cm, true);

      if (sfc)
      {
         const auto *kext =
            dynamic_cast<const KroneckerBilinearFormExtension *>(
               a_kron.GetExtension());
         REQUIRE(kext != nullptr);
         REQUIRE_FALSE(IsIdentityPerm(kext->GetLexToMFEM()));
      }

      CheckDeviceOpParity(a_leg, a_kron, op_tol, 600 + dim,
                          "1D/3D device op parity");
      CheckDeviceAliasing(a_leg, a_kron, op_tol, 600 + dim,
                          "1D/3D device aliasing");
   }

   SECTION("NURBS device-resident nodes and weights during Assemble")
   {
      // Stretched and translated so interior control points are non-affine
      // and GetVertex() cannot mask a missing GetNodes()->HostRead().
      TestSpace n_sp(2, 2, true, false, true, true);
      FiniteElementSpace &nfes = *n_sp.fes;
      ConstantCoefficient cd(real_t(1.75)), cm(real_t(0.5));
      const IntegrationRule &ir_hi = IntRules.Get(Geometry::SQUARE, 14);

      // Assemble legacy reference first so it cannot refresh host copies
      // before Kronecker assembly runs.
      BilinearForm a_leg(&nfes), a_kron(&nfes);
      auto *di_ref = new DiffusionIntegrator(cd);
      di_ref->SetIntRule(&ir_hi);
      a_leg.AddDomainIntegrator(di_ref);
      a_leg.AddDomainIntegrator(new MassIntegrator(cm));
      a_leg.Assemble();
      a_leg.Finalize();

      GridFunction *nodes = n_sp.mesh.GetNodes();
      REQUIRE(nodes != nullptr);
      Vector nodes_h(*nodes);
      CopyToDevice(nodes_h, *nodes);

      Vector &weights = n_sp.mesh.NURBSExt()->GetWeights();
      Vector weights_h(weights);
      CopyToDevice(weights_h, weights);

      AssembleHelmholtz(a_kron, cd, cm, true);

      const real_t nurbs_tol = std::max(op_tol, real_t(1e-6));
      CheckDeviceOpParity(a_leg, a_kron, nurbs_tol, 707,
                          "NURBS device op parity");
      CheckDeviceAliasing(a_leg, a_kron, nurbs_tol, 707,
                          "NURBS device aliasing");
   }
}

#ifdef MFEM_USE_EXCEPTIONS
TEST_CASE("Kronecker BilinearForm error handling", "[FEM][Kronecker]")
{
   struct DerivedConstCoeff : public ConstantCoefficient
   {
      using ConstantCoefficient::Eval;
      DerivedConstCoeff() : ConstantCoefficient(real_t(1.0)) {}
      real_t Eval(ElementTransformation &T,
                  const IntegrationPoint &ip) override
      {
         Vector x;
         T.Transform(ip, x);
         return constant + x(0);
      }
   };

   const real_t len[3] = {real_t(1.0), real_t(1.0), real_t(1.0)};
#ifdef MFEM_USE_SINGLE
   // 10% perturbation (1e-8) falls below unscaled float tolerances (~1e-6).
   const real_t tiny_scale = real_t(1e-7);
#else
   // 10% perturbation (1e-13) falls below unscaled double tolerances (~1e-12).
   const real_t tiny_scale = real_t(1e-12);
#endif

   SECTION("Invalid NURBS geometries (weights, control net, multi-patch, "
           "and tiny scale)")
   {
      auto expect_nurbs_throw = [](Mesh &m, const char *desc)
      {
         INFO(desc);
         NURBSFECollection fec;
         FiniteElementSpace fes(&m, &fec);
         BilinearForm a(&fes);
         a.SetAssemblyLevel(AssemblyLevel::KRONECKER);
         a.AddDomainIntegrator(new DiffusionIntegrator);
         REQUIRE_THROWS_AS(a.Assemble(), mfem::ErrorException);
      };

      Mesh bad_w = MakeBoxNURBS(2, len, 2);
      bad_w.NURBSExt()->GetWeights().HostReadWrite()[0] = real_t(3.0);
      expect_nurbs_throw(bad_w, "Non-constant NURBS weights");

      Mesh tiny_w = MakeBoxNURBS(2, len, 2);
      {
         Vector &w = tiny_w.NURBSExt()->GetWeights();
         real_t *wd = w.HostReadWrite();
         for (int i = 0; i < w.Size(); ++i) { wd[i] = tiny_scale; }
         wd[0] = real_t(1.1) * tiny_scale;
      }
      expect_nurbs_throw(tiny_w, "Tiny-scale non-constant NURBS weights");

      Mesh bad_net = MakeBoxNURBS(2, len, 2);
      REQUIRE(bad_net.GetNodes() != nullptr);
      bad_net.GetNodes()->HostReadWrite()[0] += real_t(0.05);
      expect_nurbs_throw(bad_net, "Non-separable NURBS control net");

      Mesh tiny_net = MakeBoxNURBS(2, len, 2);
      ScaleMesh(tiny_net, tiny_scale);
      REQUIRE(tiny_net.GetNodes() != nullptr);
      tiny_net.GetNodes()->HostReadWrite()[0] += real_t(0.1) * tiny_scale;
      expect_nurbs_throw(tiny_net, "Tiny-domain non-separable NURBS net");

      Mesh mp = MakeTwoPatchNURBS2D();
      REQUIRE(mp.NURBSExt()->GetNP() == 2);
      expect_nurbs_throw(mp, "Multi-patch NURBS mesh");
   }

   SECTION("Invalid H1 meshes (sheared, L-shaped, curved, simplex, "
           "non-conforming, periodic)")
   {
      auto expect_mesh_throw = [](Mesh &m, const int order, const char *desc)
      {
         INFO(desc);
         H1_FECollection fec(order, m.Dimension());
         FiniteElementSpace fes(&m, &fec);
         BilinearForm a(&fes);
         a.SetAssemblyLevel(AssemblyLevel::KRONECKER);
         a.AddDomainIntegrator(new DiffusionIntegrator);
         REQUIRE_THROWS_AS(a.Assemble(), mfem::ErrorException);
      };

      Mesh sheared = Mesh::MakeCartesian2D(2, 2, Element::QUADRILATERAL, false,
                                           real_t(1.0), real_t(1.0));
      sheared.GetVertex(sheared.GetNV() - 1)[0] += real_t(0.15);
      expect_mesh_throw(sheared, 1, "perturbed-vertex H1 mesh");

      Mesh affine_shear = Mesh::MakeCartesian2D(2, 2, Element::QUADRILATERAL,
                                                false, real_t(1.0),
                                                real_t(1.0));
      for (int v = 0; v < affine_shear.GetNV(); ++v)
      {
         real_t *c = affine_shear.GetVertex(v);
         c[0] += real_t(0.25) * c[1];
      }
      expect_mesh_throw(affine_shear, 1, "uniform affine shear H1 mesh");

      Mesh tiny_shear = Mesh::MakeCartesian2D(2, 2, Element::QUADRILATERAL,
                                              false, tiny_scale, tiny_scale);
      for (int v = 0; v < tiny_shear.GetNV(); ++v)
      {
         real_t *c = tiny_shear.GetVertex(v);
         c[0] += real_t(0.1) * c[1];
      }
      expect_mesh_throw(tiny_shear, 1, "tiny-domain sheared H1 mesh");

      Mesh lshape(2, 8, 3);
      const real_t lv[8][2] =
      {
         {real_t(0), real_t(0)}, {real_t(1), real_t(0)},
         {real_t(2), real_t(0)}, {real_t(0), real_t(1)},
         {real_t(1), real_t(1)}, {real_t(2), real_t(1)},
         {real_t(0), real_t(2)}, {real_t(1), real_t(2)}
      };
      for (int i = 0; i < 8; ++i) { lshape.AddVertex(lv[i]); }
      lshape.AddQuad(0, 1, 4, 3);
      lshape.AddQuad(1, 2, 5, 4);
      lshape.AddQuad(3, 4, 7, 6);
      lshape.FinalizeQuadMesh(1);
      expect_mesh_throw(lshape, 1, "L-shaped non-tensor-product H1 mesh");

      Mesh curved = Mesh::MakeCartesian2D(2, 2, Element::QUADRILATERAL, false,
                                          real_t(1.0), real_t(1.0));
      curved.SetCurvature(2);
      expect_mesh_throw(curved, 2, "curved H1 mesh");

      Mesh tri = Mesh::MakeCartesian2D(2, 2, Element::TRIANGLE, false,
                                       real_t(1.0), real_t(1.0));
      expect_mesh_throw(tri, 1, "simplex triangle mesh");

      Mesh nc = Mesh::MakeCartesian2D(2, 2, Element::QUADRILATERAL, false,
                                      real_t(1.0), real_t(1.0));
      nc.EnsureNCMesh();
      Array<int> ref_elems(1);
      ref_elems[0] = 0;
      nc.GeneralRefinement(ref_elems);
      REQUIRE(nc.Nonconforming());
      expect_mesh_throw(nc, 1, "non-conforming AMR mesh");

      Mesh base_per = Mesh::MakeCartesian2D(3, 2, Element::QUADRILATERAL,
                                            false, real_t(1.0), real_t(1.0));
      Vector tr(2);
      tr(0) = real_t(1.0);
      tr(1) = real_t(0.0);
      std::vector<Vector> translations(1, tr);
      Mesh per = Mesh::MakePeriodic(
                    base_per,
                    base_per.CreatePeriodicVertexMapping(translations));
      expect_mesh_throw(per, 1, "periodic mesh");
   }

   SECTION("Unsupported coefficients, integrators, markers, rules, and spaces")
   {
      Mesh mesh = Mesh::MakeCartesian2D(2, 2, Element::QUADRILATERAL, false,
                                        real_t(1.0), real_t(1.0));
      mesh.SetAttribute(0, 1);
      mesh.SetAttribute(1, 2);
      mesh.SetAttributes();

      H1_FECollection fec(1, 2);
      FiniteElementSpace fes(&mesh, &fec);

      ConstantCoefficient c1(real_t(1.0));
      FunctionCoefficient fc([](const Vector &x)
      {
         return real_t(1.0) + x(0);
      });
      DerivedConstCoeff dc;
      Vector vval(2);
      vval = real_t(1.0);
      VectorConstantCoefficient vc(vval);
      DenseMatrix mval(2, 2);
      mval = real_t(0.0);
      mval(0, 0) = real_t(1.0);
      mval(1, 1) = real_t(2.0);
      MatrixConstantCoefficient mc(mval);

      auto expect_assemble_throw = [&](const char *desc, auto configure)
      {
         INFO(desc);
         BilinearForm a(&fes);
         a.SetAssemblyLevel(AssemblyLevel::KRONECKER);
         configure(a);
         REQUIRE_THROWS_AS(a.Assemble(), mfem::ErrorException);
      };

      expect_assemble_throw("no integrators", [](BilinearForm &) {});
      expect_assemble_throw("FunctionCoefficient on Diffusion",
                            [&](BilinearForm &a)
      {
         a.AddDomainIntegrator(new DiffusionIntegrator(fc));
      });
      expect_assemble_throw("FunctionCoefficient on Mass",
                            [&](BilinearForm &a)
      {
         a.AddDomainIntegrator(new MassIntegrator(fc));
      });
      expect_assemble_throw("DerivedConstCoeff on Diffusion",
                            [&](BilinearForm &a)
      {
         a.AddDomainIntegrator(new DiffusionIntegrator(dc));
      });
      expect_assemble_throw("DerivedConstCoeff on Mass",
                            [&](BilinearForm &a)
      {
         a.AddDomainIntegrator(new MassIntegrator(dc));
      });
      expect_assemble_throw("VectorConstantCoefficient on Diffusion",
                            [&](BilinearForm &a)
      {
         a.AddDomainIntegrator(new DiffusionIntegrator(vc));
      });
      expect_assemble_throw("MatrixConstantCoefficient on Diffusion",
                            [&](BilinearForm &a)
      {
         a.AddDomainIntegrator(new DiffusionIntegrator(mc));
      });
      expect_assemble_throw("Unsupported domain integrator (Convection)",
                            [&](BilinearForm &a)
      {
         a.AddDomainIntegrator(new ConvectionIntegrator(vc));
      });
      expect_assemble_throw("Boundary integrator", [](BilinearForm &a)
      {
         a.AddDomainIntegrator(new DiffusionIntegrator);
         a.AddBoundaryIntegrator(new BoundaryMassIntegrator);
      });
      expect_assemble_throw("Interior face integrator", [&](BilinearForm &a)
      {
         a.AddDomainIntegrator(new DiffusionIntegrator);
         a.AddInteriorFaceIntegrator(
            new DGDiffusionIntegrator(c1, real_t(-1.0), real_t(1.0)));
      });
      expect_assemble_throw("Boundary face integrator", [&](BilinearForm &a)
      {
         a.AddDomainIntegrator(new DiffusionIntegrator);
         a.AddBdrFaceIntegrator(
            new DGDiffusionIntegrator(c1, real_t(-1.0), real_t(1.0)));
      });

      Array<int> attr_marker(2);
      attr_marker[0] = 1;
      attr_marker[1] = 0;
      expect_assemble_throw("Partial domain attribute marker on Diffusion",
                            [&](BilinearForm &a)
      {
         a.AddDomainIntegrator(new DiffusionIntegrator, attr_marker);
      });
      expect_assemble_throw("Partial domain attribute marker on Mass",
                            [&](BilinearForm &a)
      {
         a.AddDomainIntegrator(new MassIntegrator, attr_marker);
      });

      const IntegrationRule &custom_ir = IntRules.Get(Geometry::SQUARE, 5);
      expect_assemble_throw("Custom IntegrationRule on Diffusion",
                            [&](BilinearForm &a)
      {
         auto *di = new DiffusionIntegrator;
         di->SetIntRule(&custom_ir);
         a.AddDomainIntegrator(di);
      });
      expect_assemble_throw("Custom IntegrationRule on Mass",
                            [&](BilinearForm &a)
      {
         auto *mi = new MassIntegrator;
         mi->SetIntRule(&custom_ir);
         a.AddDomainIntegrator(mi);
      });

      auto expect_space_throw = [&](FiniteElementSpace &bad_fes,
                                    const char *desc)
      {
         INFO(desc);
         BilinearForm a(&bad_fes);
         a.SetAssemblyLevel(AssemblyLevel::KRONECKER);
         a.AddDomainIntegrator(new DiffusionIntegrator);
         REQUIRE_THROWS_AS(a.Assemble(), mfem::ErrorException);
      };

      FiniteElementSpace vfes(&mesh, &fec, 2);
      expect_space_throw(vfes, "vector-valued H1 space (vdim=2)");

      L2_FECollection l2_fec(1, 2);
      FiniteElementSpace l2_fes(&mesh, &l2_fec);
      expect_space_throw(l2_fes, "L2 space");

      ND_FECollection nd_fec(1, 2);
      FiniteElementSpace nd_fes(&mesh, &nd_fec);
      expect_space_throw(nd_fes, "ND space");

      RT_FECollection rt_fec(1, 2);
      FiniteElementSpace rt_fes(&mesh, &rt_fec);
      expect_space_throw(rt_fes, "RT space");

      H1_FECollection ser_fec(2, 2, BasisType::Serendipity);
      FiniteElementSpace ser_fes(&mesh, &ser_fec);
      expect_space_throw(ser_fes, "Serendipity H1 space");
   }

   SECTION("Lifecycle guards and DIAG_ZERO in FormLinearSystem")
   {
      Mesh mesh = Mesh::MakeCartesian2D(2, 2, Element::QUADRILATERAL, false,
                                        real_t(1.0), real_t(1.0));
      H1_FECollection fec(1, 2);
      FiniteElementSpace fes(&mesh, &fec);
      const int n = fes.GetTrueVSize();
      const Array<int> ess_tdofs = GetAllBdrTrueDofs(mesh, fes);

      // Keep a valid DiagonalPolicy (DIAG_ONE) so FormLinearSystem tests
      // !IsAssembled() rather than tripping DIAG_ZERO.
      BilinearForm a(&fes);
      a.SetAssemblyLevel(AssemblyLevel::KRONECKER);
      a.SetDiagonalPolicy(Operator::DIAG_ONE);
      a.AddDomainIntegrator(new DiffusionIntegrator);

      Vector x(n), y(n), d(n), X_in(n), X, B;
      x = real_t(0.0);
      y = real_t(1.0);
      X_in = real_t(0.0);
      OperatorHandle A;

      auto expect_unassembled_throws = [&](const char *stage)
      {
         INFO(stage);
         REQUIRE_THROWS_AS(a.Mult(x, y), mfem::ErrorException);
         REQUIRE_THROWS_AS(a.MultTranspose(x, y), mfem::ErrorException);
         REQUIRE_THROWS_AS(a.AddMult(x, y), mfem::ErrorException);
         REQUIRE_THROWS_AS(a.AddMult(x, y, real_t(0)), mfem::ErrorException);
         REQUIRE_THROWS_AS(a.AddMultTranspose(x, y), mfem::ErrorException);
         REQUIRE_THROWS_AS(a.AddMultTranspose(x, y, real_t(0)),
                           mfem::ErrorException);
         REQUIRE_THROWS_AS(a.AssembleDiagonal(d), mfem::ErrorException);
         REQUIRE_THROWS_AS(a.FormSystemMatrix(ess_tdofs, A),
                           mfem::ErrorException);
         REQUIRE_THROWS_AS(a.FormLinearSystem(ess_tdofs, x, y, A, X, B),
                           mfem::ErrorException);
         REQUIRE_THROWS_AS(a.RecoverFEMSolution(X_in, y, x),
                           mfem::ErrorException);
      };

      expect_unassembled_throws("before Assemble()");

      a.Assemble();
      a.Update();
      expect_unassembled_throws("after Update()");

      // Separately verify assembled DIAG_ZERO rejection in FormLinearSystem.
      BilinearForm a_zero(&fes);
      a_zero.SetAssemblyLevel(AssemblyLevel::KRONECKER);
      a_zero.SetDiagonalPolicy(Operator::DIAG_ZERO);
      a_zero.AddDomainIntegrator(new DiffusionIntegrator);
      a_zero.Assemble();
      REQUIRE_THROWS_AS(a_zero.FormLinearSystem(ess_tdofs, x, y, A, X, B),
                        mfem::ErrorException);
   }
}
#endif
