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
#include <limits>
#include <memory>
#include <sstream>

using namespace mfem;

namespace
{

Mesh MakeBoxNURBS(const int dim, const real_t len[3], const int order)
{
   std::ostringstream oss;
   oss << "MFEM NURBS mesh v1.0\n\ndimension\n" << dim << "\n\n";
   if (dim == 2)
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

// Strictly monotonic separable 1D stretch preserving [0, len[d]] endpoints.
void StretchMesh(Mesh &mesh, const real_t len[3])
{
   const real_t pi = real_t(3.14159265358979323846);
   auto stretch = [&](const real_t c, const int d, const real_t amp)
   {
      return c + (amp * len[d] / pi) * std::sin(pi * c / len[d]);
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

struct TestSpace
{
   Mesh mesh;
   std::unique_ptr<FiniteElementCollection> fec;
   std::unique_ptr<FiniteElementSpace> fes;

   TestSpace(const int dim, const int order, const bool is_nurbs,
             const bool sfc = false, const bool stretch = false)
   {
      const real_t len[3] = {real_t(1.3), real_t(0.8), real_t(1.1)};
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
            mesh = Mesh::MakeCartesian3D(2, 2, 2, Element::HEXAHEDRON,
                                         len[0], len[1], len[2], sfc);
         }
         fec = std::make_unique<H1_FECollection>(order, dim);
      }
      if (stretch) { StretchMesh(mesh, len); }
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
   const real_t *s = src.Read();
   real_t *d = dst.Write();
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

void SolveCG(const Operator &A, const Vector &B, Vector &X, const real_t rtol)
{
   CGSolver cg;
   cg.SetRelTol(rtol);
   cg.SetAbsTol(real_t(0));
   cg.SetMaxIter(500);
   cg.SetPrintLevel(0);
   cg.SetOperator(A);
   cg.Mult(B, X);
   REQUIRE(cg.GetConverged());
}

// Verify Mult, MultTranspose, AddMult, AddMultTranspose, and AssembleDiagonal.
void CheckOpParity(BilinearForm &a_leg, BilinearForm &a_kron,
                   const real_t tol, const bool zero_op = false)
{
   const int n = a_leg.Height();
   const Operator &op_kron = a_kron;

   Vector x(n), y0(n);
   FillSignedRandom(x, 101 + n);
   FillSignedRandom(y0, 202 + n);

   Vector y_leg(n), y_kron(n), w_leg(n), w_kron(n), d_leg(n), d_kron(n);
   y_kron = real_t(-7.0);
   w_kron = real_t(-7.0);
   d_kron = real_t(-7.0);
   a_leg.Mult(x, y_leg);
   op_kron.Mult(x, y_kron);
   a_leg.MultTranspose(x, w_leg);
   op_kron.MultTranspose(x, w_kron);
   a_leg.AssembleDiagonal(d_leg);
   a_kron.AssembleDiagonal(d_kron);

   if (zero_op)
   {
      REQUIRE(y_kron.Norml2() <= tol);
      REQUIRE(w_kron.Norml2() <= tol);
      REQUIRE(d_kron.Norml2() <= tol);
   }
   else
   {
      REQUIRE(y_leg.Norml2() > real_t(0));
      REQUIRE(L2Diff(y_kron, y_leg) <= tol * y_leg.Norml2());
      REQUIRE(L2Diff(w_kron, w_leg) <= tol * w_leg.Norml2());
      REQUIRE(L2Diff(d_kron, d_leg) <= tol * d_leg.Norml2());
   }

   const real_t alpha = real_t(-1.5);
   Vector ya_leg(y0), ya_kron(y0), wa_leg(y0), wa_kron(y0);
   a_leg.AddMult(x, ya_leg, alpha);
   op_kron.AddMult(x, ya_kron, alpha);
   a_leg.AddMultTranspose(x, wa_leg, alpha);
   op_kron.AddMultTranspose(x, wa_kron, alpha);
   REQUIRE(L2Diff(ya_kron, ya_leg) <= tol * ya_leg.Norml2());
   REQUIRE(L2Diff(wa_kron, wa_leg) <= tol * wa_leg.Norml2());
}

} // namespace

TEST_CASE("Kronecker BilinearForm API, modes, and lifecycle",
          "[FEM][Kronecker]")
{
   const real_t eps = std::numeric_limits<real_t>::epsilon();
   const real_t op_tol = real_t(1e3) * eps;

   TestSpace sp(2, 2, false, true, true);
   FiniteElementSpace &fes = *sp.fes;
   const int n = fes.GetTrueVSize();
   const Array<int> ess_tdofs = GetAllBdrTrueDofs(sp.mesh, fes);

   SECTION("DiagonalPolicy, FormLinearSystem, and alpha == 0")
   {
      ConstantCoefficient cd(real_t(1.75)), cm(real_t(0.5));
      Vector v(n), y_leg(n), y_kron(n);
      FillSignedRandom(v, 11);

      // Default DIAG_KEEP -> DIAG_ONE; explicit DIAG_ZERO is preserved.
      BilinearForm a_kron(&fes);
      a_kron.SetAssemblyLevel(AssemblyLevel::KRONECKER);
      REQUIRE(a_kron.GetDiagonalPolicy() == Operator::DIAG_ONE);
      auto *kext = dynamic_cast<KroneckerBilinearFormExtension *>(
                      a_kron.GetExtension());
      REQUIRE(kext != nullptr);
      REQUIRE_FALSE(kext->IsAssembled());

      BilinearForm a_leg_z(&fes), a_kron_z(&fes);
      AssembleHelmholtz(a_leg_z, cd, cm, false, Operator::DIAG_ZERO);
      AssembleHelmholtz(a_kron_z, cd, cm, true, Operator::DIAG_ZERO);
      REQUIRE(a_kron_z.GetDiagonalPolicy() == Operator::DIAG_ZERO);

      OperatorHandle Az_leg, Az_kron;
      a_leg_z.FormSystemMatrix(ess_tdofs, Az_leg);
      a_kron_z.FormSystemMatrix(ess_tdofs, Az_kron);
      Az_leg->Mult(v, y_leg);
      Az_kron->Mult(v, y_kron);
      REQUIRE(L2Diff(y_kron, y_leg) <= op_tol * y_leg.Norml2());

      // alpha == 0 must leave y untouched.
      a_kron.AddDomainIntegrator(new DiffusionIntegrator(cd));
      a_kron.AddDomainIntegrator(new MassIntegrator(cm));
      a_kron.Assemble();
      Vector y0(n), y_zero(n);
      FillSignedRandom(y0, 22);
      y_zero = y0;
      a_kron.AddMult(v, y_zero, real_t(0));
      a_kron.AddMultTranspose(v, y_zero, real_t(0));
      REQUIRE(L2Diff(y_zero, y0) == real_t(0));

      // FormLinearSystem + RecoverFEMSolution (copy_interior = 0, 1).
      Vector x_init(n), b_init(n), X_rec(n);
      FillSignedRandom(x_init, 33);
      FillSignedRandom(b_init, 44);
      FillSignedRandom(X_rec, 55);

      for (int copy_int = 0; copy_int <= 1; ++copy_int)
      {
         CAPTURE(copy_int);
         BilinearForm a_leg(&fes);
         AssembleHelmholtz(a_leg, cd, cm, false);

         GridFunction x_leg(&fes), x_kron(&fes);
         x_leg = x_init;
         x_kron = x_init;
         Vector b_leg(b_init), b_kron(b_init), X_leg, B_leg, X_kron, B_kron;
         OperatorHandle A_leg, A_kron;

         a_leg.FormLinearSystem(ess_tdofs, x_leg, b_leg, A_leg, X_leg, B_leg,
                                copy_int);
         a_kron.FormLinearSystem(ess_tdofs, x_kron, b_kron, A_kron, X_kron,
                                 B_kron, copy_int);
         REQUIRE(L2Diff(X_kron, X_leg) <=
                 op_tol * (real_t(1) + X_leg.Norml2()));
         REQUIRE(L2Diff(B_kron, B_leg) <= op_tol * B_leg.Norml2());
         A_leg->Mult(v, y_leg);
         A_kron->Mult(v, y_kron);
         REQUIRE(L2Diff(y_kron, y_leg) <= op_tol * y_leg.Norml2());

         a_leg.RecoverFEMSolution(X_rec, b_leg, x_leg);
         a_kron.RecoverFEMSolution(X_rec, b_kron, x_kron);
         REQUIRE(L2Diff(x_kron, x_leg) <= op_tol * x_leg.Norml2());
      }

      // Empty ess_tdofs (natural BC) ownership and operator parity.
      BilinearForm a_leg_nat(&fes);
      AssembleHelmholtz(a_leg_nat, cd, cm, false);
      Array<int> empty_ess;
      GridFunction x_leg(&fes), x_kron(&fes);
      x_leg = real_t(0);
      x_kron = real_t(0);
      Vector b_leg(b_init), b_kron(b_init), X_leg, B_leg, X_kron, B_kron;
      OperatorHandle A_leg, A_kron;
      a_leg_nat.FormLinearSystem(empty_ess, x_leg, b_leg, A_leg, X_leg, B_leg);
      a_kron.FormLinearSystem(empty_ess, x_kron, b_kron, A_kron, X_kron,
                              B_kron);
      REQUIRE(A_kron.OwnsOperator() == (A_kron.Ptr() != a_kron.GetExtension()));
      REQUIRE(L2Diff(B_kron, B_leg) <= op_tol * B_leg.Norml2());
      A_leg->Mult(v, y_leg);
      A_kron->Mult(v, y_kron);
      REQUIRE(L2Diff(y_kron, y_leg) <= op_tol * y_leg.Norml2());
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

         const auto *kext = dynamic_cast<const KroneckerBilinearFormExtension *>(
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
            REQUIRE(kext->GetLexToMFEM().Size() == fes.GetVSize());
         }

         CheckOpParity(a_leg, a_kron, op_tol, mode == 3);

         if (mode == 3)
         {
            OperatorHandle A_leg, A_kron;
            a_leg.FormSystemMatrix(ess_tdofs, A_leg);
            a_kron.FormSystemMatrix(ess_tdofs, A_kron);
            Vector x(n), y_leg(n), y_kron(n);
            FillSignedRandom(x, 66);
            A_leg->Mult(x, y_leg);
            A_kron->Mult(x, y_kron);
            REQUIRE(y_leg.Norml2() > real_t(0));
            REQUIRE(L2Diff(y_kron, y_leg) <= op_tol * y_leg.Norml2());
         }
      }
   }

   SECTION("Update() after NURBS UniformRefinement and Update(new_fes)")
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
      BilinearForm a_leg_ref(&nfes);
      AssembleHelmholtz(a_leg_ref, cd, cm, false);
      CheckOpParity(a_leg_ref, a_kron, op_tol);

      // Rebind from NURBS to H1 stretched SFC via Update(new_fes).
      a_kron.Update(&fes);
      REQUIRE_FALSE(kext->IsAssembled());
      a_kron.Assemble();
      REQUIRE(a_kron.Height() == fes.GetVSize());
      BilinearForm a_leg_h1(&fes);
      AssembleHelmholtz(a_leg_h1, cd, cm, false);
      CheckOpParity(a_leg_h1, a_kron, op_tol);
   }
}

TEST_CASE("Kronecker BilinearForm 1D/3D and NURBS parity",
          "[FEM][Kronecker]")
{
   const real_t eps = std::numeric_limits<real_t>::epsilon();
   const real_t op_tol = real_t(1e3) * eps;
   const real_t cg_rtol = real_t(1e2) * eps;
   const real_t sol_tol = real_t(2e4) * eps;

   auto run_parity = [&](const int dim, const int order, const bool is_nurbs,
                         const bool sfc, const bool stretch)
   {
      CAPTURE(dim, order, is_nurbs, sfc, stretch);
      TestSpace sp(dim, order, is_nurbs, sfc, stretch);
      ConstantCoefficient cd(real_t(1.75)), cm(real_t(0.5));
      BilinearForm a_leg(sp.fes.get()), a_kron(sp.fes.get());
      AssembleHelmholtz(a_leg, cd, cm, false);
      AssembleHelmholtz(a_kron, cd, cm, true);
      CheckOpParity(a_leg, a_kron, op_tol);
   };

   SECTION("1D H1 p=3 stretched")
   {
      run_parity(1, 3, false, false, true);
   }
   SECTION("3D H1 p=2 SFC stretched")
   {
      run_parity(3, 2, false, true, true);
   }
   SECTION("3D single-patch NURBS p=2 (non-unit weights)")
   {
      run_parity(3, 2, true, false, false);
   }
   SECTION("Graded non-affine 2D NURBS exactness and harmonic patch test")
   {
      TestSpace sp(2, 2, true, false, true);
      FiniteElementSpace &fes = *sp.fes;
      const int n = fes.GetVSize();
      const Array<int> ess_tdofs = GetAllBdrTrueDofs(sp.mesh, fes);

      BilinearForm m_leg(&fes), m_kron(&fes), k_leg(&fes), k_kron(&fes);
      m_kron.SetAssemblyLevel(AssemblyLevel::KRONECKER);
      k_kron.SetAssemblyLevel(AssemblyLevel::KRONECKER);
      m_leg.AddDomainIntegrator(new MassIntegrator);
      m_kron.AddDomainIntegrator(new MassIntegrator);
      k_leg.AddDomainIntegrator(new DiffusionIntegrator);
      k_kron.AddDomainIntegrator(new DiffusionIntegrator);
      m_leg.Assemble();
      m_leg.Finalize();
      m_kron.Assemble();
      k_leg.Assemble();
      k_leg.Finalize();
      k_kron.Assemble();

      // Mass is exact to machine precision even on graded quadratic NURBS.
      Vector ones(n), tmp(n), x(n), y_leg(n), y_kron(n);
      ones = real_t(1);
      FillSignedRandom(x, 77);
      m_leg.Mult(x, y_leg);
      m_kron.Mult(x, y_kron);
      REQUIRE(L2Diff(y_kron, y_leg) <= op_tol * y_leg.Norml2());

      // Diffusion annihilates constants and reproduces linear harmonic u.
      k_kron.Mult(ones, tmp);
      k_leg.Mult(x, y_leg);
      k_kron.Mult(x, y_kron);
      const real_t kn = y_leg.Norml2();
      REQUIRE(tmp.Norml2() <= op_tol * kn);
      REQUIRE(L2Diff(y_kron, y_leg) <= std::max(op_tol, real_t(1e-6)) * kn);

      FunctionCoefficient u_exact([](const Vector &pt)
      {
         return real_t(1.0) + real_t(1.2) * pt(0) - real_t(0.5) * pt(1);
      });
      GridFunction x_exact(&fes), x_num(&fes);
      x_exact.ProjectCoefficient(u_exact);
      x_num = x_exact;
      x_num.SetSubVectorComplement(ess_tdofs, real_t(0));
      Vector b_zero(n), X, B;
      b_zero = real_t(0);
      OperatorHandle A;
      k_kron.FormLinearSystem(ess_tdofs, x_num, b_zero, A, X, B);
      SolveCG(*A, B, X, cg_rtol);
      k_kron.RecoverFEMSolution(X, b_zero, x_num);
      REQUIRE(L2Diff(x_num, x_exact) <= sol_tol * x_exact.Norml2());
   }
}

TEST_CASE("Kronecker BilinearForm aliasing and host-device sync",
          "[FEM][Kronecker][GPU]")
{
   const real_t eps = std::numeric_limits<real_t>::epsilon();
   const real_t op_tol = real_t(1e3) * eps;
   const real_t cg_rtol = real_t(1e2) * eps;
   const real_t sol_tol = real_t(2e4) * eps;

   const bool sfc = GENERATE(false, true);
   const int order = sfc ? 2 : 1;
   const bool expect_identity = !sfc;
   CAPTURE(order, sfc, expect_identity);

   TestSpace sp(2, order, false, sfc);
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

   // Host reference results.
   Vector x_h(n), y0_h(n), y_ref(n), wt_ref(n), ya_ref(n), d_ref(n);
   FillSignedRandom(x_h, 404 + order);
   FillSignedRandom(y0_h, 505 + order);
   const real_t alpha = real_t(-1.5);

   a_leg.Mult(x_h, y_ref);
   a_leg.MultTranspose(x_h, wt_ref);
   ya_ref = y0_h;
   a_leg.AddMult(x_h, ya_ref, alpha);
   a_leg.AssembleDiagonal(d_ref);

   // Out-of-place device-resident calls (host poisoned under -d debug).
   Vector x_d(n), y_d(n);
   y_d.UseDevice(true);

   CopyToDevice(x_h, x_d);
   y_d = real_t(9.0);
   a_kron.Mult(x_d, y_d);
   REQUIRE(L2Diff(y_d, y_ref) <= op_tol * y_ref.Norml2());

   CopyToDevice(x_h, x_d);
   y_d = real_t(-9.0);
   a_kron.MultTranspose(x_d, y_d);
   REQUIRE(L2Diff(y_d, wt_ref) <= op_tol * wt_ref.Norml2());

   CopyToDevice(x_h, x_d);
   CopyToDevice(y0_h, y_d);
   a_kron.AddMult(x_d, y_d, alpha);
   REQUIRE(L2Diff(y_d, ya_ref) <= op_tol * ya_ref.Norml2());

   y_d = real_t(5.0);
   a_kron.AssembleDiagonal(y_d);
   REQUIRE(L2Diff(y_d, d_ref) <= op_tol * d_ref.Norml2());

   // In-place aliasing on device-resident vectors.
   Vector v_d(n), alias_add_ref(x_h);
   a_leg.AddMult(x_h, alias_add_ref, alpha);

   CopyToDevice(x_h, v_d);
   a_kron.Mult(v_d, v_d);
   REQUIRE(L2Diff(v_d, y_ref) <= op_tol * y_ref.Norml2());

   CopyToDevice(x_h, v_d);
   a_kron.AddMult(v_d, v_d, alpha);
   REQUIRE(L2Diff(v_d, alias_add_ref) <= op_tol * alias_add_ref.Norml2());

   // End-to-end FormLinearSystem -> CG -> RecoverFEMSolution with device inputs.
   if (sfc)
   {
      const Array<int> ess_tdofs = GetAllBdrTrueDofs(sp.mesh, fes);
      GridFunction x_leg(&fes), x_dev(&fes);
      x_leg = x_h;
      Vector b_leg(y0_h), b_dev(n);
      CopyToDevice(x_h, x_dev);
      CopyToDevice(y0_h, b_dev);

      OperatorHandle A_leg, A_kron;
      Vector X_leg, B_leg, X_kron, B_kron;
      a_leg.FormLinearSystem(ess_tdofs, x_leg, b_leg, A_leg, X_leg, B_leg);
      a_kron.FormLinearSystem(ess_tdofs, x_dev, b_dev, A_kron, X_kron, B_kron);
      SolveCG(*A_leg, B_leg, X_leg, cg_rtol);
      SolveCG(*A_kron, B_kron, X_kron, cg_rtol);
      a_leg.RecoverFEMSolution(X_leg, b_leg, x_leg);
      a_kron.RecoverFEMSolution(X_kron, b_dev, x_dev);
      REQUIRE(L2Diff(x_dev, x_leg) <= sol_tol * x_leg.Norml2());
   }
}
