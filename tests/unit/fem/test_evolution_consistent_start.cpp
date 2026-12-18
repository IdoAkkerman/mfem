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

// Tests for Evolution::SetConsistentStart and
// BlockEvolution::SetConsistentStart.
//
// Model problem: the heat equation in residual form,
//    R(x,k) = (w, k) + (grad w, grad x),
// where k is the rate and x = x0 + dt*k the state. On a uniform periodic
// n x n quadrilateral mesh with bilinear elements, the interpolant of the
// Fourier mode sin(2*pi*m*x) is an exact eigenvector of M^{-1} K with the
// discrete eigenvalue
//    lambda_h = 6 (1 - cos(theta)) / (h^2 (2 + cos(theta))), theta = 2 pi m h,
// so the consistent rate is exactly k = -lambda_h x0 (up to solver
// tolerance), and the semi-discrete solution is x(t) = exp(-lambda_h t) x0.

#include "mfem.hpp"
#include "unit_tests.hpp"

#include <cmath>

using namespace mfem;

namespace consistent_start
{

// R = M k + K x, dR/dk = M + dt K
class HeatRateIntegrator : public TimeDepNonlinearFormIntegrator
{
   MassIntegrator mass;
   DiffusionIntegrator diff;
   mutable DenseMatrix M, K;

public:
   void AssembleElementVector(const FiniteElement &el,
                              ElementTransformation &Tr,
                              const Vector &elfun,
                              const Vector &elrate,
                              Vector &elvect) override
   {
      mass.AssembleElementMatrix(el, Tr, M);
      diff.AssembleElementMatrix(el, Tr, K);
      elvect.SetSize(elfun.Size());
      M.Mult(elrate, elvect);
      K.AddMult(elfun, elvect);
   }

   void AssembleElementGrad(const FiniteElement &el,
                            ElementTransformation &Tr,
                            const Vector &elfun,
                            const Vector &elrate,
                            DenseMatrix &elmat) override
   {
      mass.AssembleElementMatrix(el, Tr, M);
      diff.AssembleElementMatrix(el, Tr, K);
      elmat = M;
      elmat.Add(dt, K);
   }
};

// Two fields (u, v), or one field u and an algebraic field p.
//  - coupled heat (algebraic = false):
//       R_u = M k_u + K u + c M v,   R_v = M k_v + K v
//  - with an algebraic block (algebraic = true):
//       R_u = M k_u + K u,           R_p = M p   (no rate: dR_p/dk_p = dt M)
class BlockHeatRateIntegrator : public BlockTimeDepNonlinearFormIntegrator
{
   MassIntegrator mass;
   DiffusionIntegrator diff;
   mutable DenseMatrix M, K;
   const real_t c;
   const bool algebraic;

public:
   BlockHeatRateIntegrator(real_t c_, bool algebraic_ = false)
      : c(c_), algebraic(algebraic_) { }

   void AssembleElementVector(const Array<const FiniteElement *> &el,
                              ElementTransformation &Tr,
                              const Array<const Vector *> &elfun,
                              const Array<const Vector *> &elrate,
                              const Array<Vector *> &elvec) override
   {
      mass.AssembleElementMatrix(*el[0], Tr, M);
      diff.AssembleElementMatrix(*el[0], Tr, K);
      const int nd = elfun[0]->Size();
      elvec[0]->SetSize(nd);
      elvec[1]->SetSize(nd);
      if (!algebraic)
      {
         M.Mult(*elrate[0], *elvec[0]);
         K.AddMult(*elfun[0], *elvec[0]);
         M.AddMult(*elfun[1], *elvec[0], c);
         M.Mult(*elrate[1], *elvec[1]);
         K.AddMult(*elfun[1], *elvec[1]);
      }
      else
      {
         M.Mult(*elrate[0], *elvec[0]);
         K.AddMult(*elfun[0], *elvec[0]);
         M.Mult(*elfun[1], *elvec[1]);
      }
   }

   void AssembleElementGrad(const Array<const FiniteElement*> &el,
                            ElementTransformation &Tr,
                            const Array<const Vector *> &elfun,
                            const Array<const Vector *> &elrate,
                            const Array2D<DenseMatrix *> &elmats) override
   {
      mass.AssembleElementMatrix(*el[0], Tr, M);
      diff.AssembleElementMatrix(*el[0], Tr, K);
      if (!algebraic)
      {
         *elmats(0,0) = M;  elmats(0,0)->Add(dt, K);
         *elmats(0,1) = M;  *elmats(0,1) *= c*dt;
         elmats(1,0)->SetSize(M.Height(), M.Width());
         *elmats(1,0) = 0.0;
         *elmats(1,1) = M;  elmats(1,1)->Add(dt, K);
      }
      else
      {
         *elmats(0,0) = M;  elmats(0,0)->Add(dt, K);
         elmats(0,1)->SetSize(M.Height(), M.Width());
         *elmats(0,1) = 0.0;
         elmats(1,0)->SetSize(M.Height(), M.Width());
         *elmats(1,0) = 0.0;
         *elmats(1,1) = M;  *elmats(1,1) *= dt;
      }
   }
};

constexpr int n = 16;           // elements per direction
constexpr real_t c_coupling = 3.0;

Mesh MakePeriodicSquare()
{
   Mesh mesh = Mesh::MakeCartesian2D(n, n, Element::QUADRILATERAL, false,
                                     1.0, 1.0);
   std::vector<Vector> translations = {Vector({1.0, 0.0}),
                                       Vector({0.0, 1.0})
                                      };
   return Mesh::MakePeriodic(mesh,
                             mesh.CreatePeriodicVertexMapping(translations));
}

// Discrete eigenvalue of M^{-1} K for the mode sin(2 pi m x).
real_t LambdaH(int m)
{
   const real_t h = 1.0/n;
   const real_t theta = 2.0*M_PI*m*h;
   return 6.0*(1.0 - std::cos(theta))/(h*h*(2.0 + std::cos(theta)));
}

real_t Mode1(const Vector &X) { return std::sin(2.0*M_PI*X(0)); }
real_t Mode2(const Vector &X) { return std::sin(4.0*M_PI*X(0)); }

void SetSolvers(NewtonSolver &newton, IterativeSolver &lin)
{
   lin.SetRelTol(1e-12);
   lin.SetAbsTol(0.0);
   lin.SetMaxIter(500);
   lin.SetPrintLevel(-1);
   newton.SetSolver(lin);
   newton.SetRelTol(1e-10);
   newton.SetAbsTol(0.0);
   newton.SetMaxIter(10);
   newton.SetPrintLevel(-1);
}

// Relative error |a - b| / |b|
real_t RelErr(const Vector &a, const Vector &b)
{
   Vector d(a);
   d -= b;
   return d.Norml2()/b.Norml2();
}

#ifdef MFEM_USE_MPI
// Global relative error |a - b| / |b| over all ranks
real_t RelErr(const Vector &a, const Vector &b, MPI_Comm comm)
{
   Vector d(a);
   d -= b;
   return std::sqrt(InnerProduct(comm, d, d)/InnerProduct(comm, b, b));
}
#endif

// Run the generalized-alpha method (rho_inf = 0.5) to time T with N steps.
// Returns the relative error at step 1 and at time T with respect to the
// semi-discrete solution exp(-lambda_h t) x0.
void RunGenAlpha(Evolution &evol, const Vector &x0, real_t lambda,
                 real_t T, int N, real_t &err_step1, real_t &err_T)
{
   GeneralizedAlphaSolver ode(0.5);
   ode.Init(evol);
   Vector x(x0), ex(x0.Size());
   real_t t = 0.0, dt = T/N;
   for (int i = 0; i < N; i++)
   {
      ode.Step(x, t, dt);
      if (i == 0)
      {
         add(std::exp(-lambda*t), x0, 0.0, x0, ex);
         err_step1 = RelErr(x, ex);
      }
   }
   add(std::exp(-lambda*T), x0, 0.0, x0, ex);
   err_T = RelErr(x, ex);
}

} // namespace consistent_start

using namespace consistent_start;

TEST_CASE("Evolution consistent start", "[ConsistentStart]")
{
   Mesh mesh = MakePeriodicSquare();
   H1_FECollection fec(1, 2);
   FiniteElementSpace fes(&mesh, &fec);

   TimeDepNonlinearForm form(&fes);
   form.AddTimeDepDomainIntegrator(new HeatRateIntegrator);

   CGSolver cg;
   NewtonSolver newton;
   SetSolvers(newton, cg);
   Evolution evol(form, newton);

   GridFunction x0(&fes);
   FunctionCoefficient mode(Mode1);
   x0.ProjectCoefficient(mode);
   const real_t lambda = LambdaH(1);

   // Sanity: the discrete eigenvalue is close to the exact (2 pi)^2.
   REQUIRE(lambda == MFEM_Approx(4.0*M_PI*M_PI).epsilon(0.02));

   Vector k(x0.Size());

   SECTION("Default off: Mult returns zero")
   {
      REQUIRE_FALSE(evol.GetConsistentStart());
      k = 1.0;
      evol.SetTime(0.0);
      evol.Mult(x0, k);
      REQUIRE(k.Normlinf() == 0.0);
   }

   SECTION("Consistent rate equals -lambda_h x0")
   {
      evol.SetConsistentStart();
      REQUIRE(evol.GetConsistentStart());
      k = 1.0;
      evol.SetTime(0.0);
      evol.Mult(x0, k);
      REQUIRE(newton.GetConverged());
      Vector expected(x0);
      expected *= -lambda;
      REQUIRE(RelErr(k, expected) < 1e-8);

      // Switching it off again restores the default.
      evol.SetConsistentStart(false);
      evol.Mult(x0, k);
      REQUIRE(k.Normlinf() == 0.0);
   }

   SECTION("Generalized-alpha: consistent vs. zero start")
   {
      const real_t T = 0.1;
      const int nruns = 4;
      real_t e1_cs[nruns], eT_cs[nruns], e1_zs[nruns], eT_zs[nruns];
      for (int r = 0; r < nruns; r++)
      {
         const int N = 10 << r;
         evol.SetConsistentStart(true);
         RunGenAlpha(evol, x0, lambda, T, N, e1_cs[r], eT_cs[r]);
         evol.SetConsistentStart(false);
         RunGenAlpha(evol, x0, lambda, T, N, e1_zs[r], eT_zs[r]);
         INFO("N = " << N
              << ": consistent start err(step 1) = " << e1_cs[r]
              << ", err(T) = " << eT_cs[r]
              << "; zero start err(step 1) = " << e1_zs[r]
              << ", err(T) = " << eT_zs[r]);
         // The zero start has a visible first-step error, the consistent
         // start has none.
         REQUIRE(e1_zs[r] > 10.0*e1_cs[r]);
      }
      for (int r = 1; r < nruns; r++)
      {
         const real_t rate_cs = std::log2(eT_cs[r-1]/eT_cs[r]);
         const real_t rate_zs = std::log2(eT_zs[r-1]/eT_zs[r]);
         INFO("N = " << (10 << r) << ": consistent start rate = " << rate_cs
              << ", zero start rate = " << rate_zs);
         // Clean second-order convergence with the consistent start.
         REQUIRE(rate_cs > 1.9);
         REQUIRE(rate_cs < 2.1);
         // The zero start is not second order. (Its rate tends to one; with
         // these step sizes it is still pre-asymptotic.)
         REQUIRE(rate_zs < 1.5);
      }
      // In the asymptotic range the zero start is clearly less accurate. On
      // the coarsest grids its first-step error can cancel the method's own
      // error by accident (at N = 10 it is smaller than the consistent one),
      // so only the finer grids are compared.
      for (int r = 2; r < nruns; r++)
      {
         INFO("N = " << (10 << r));
         REQUIRE(eT_zs[r] > 2.0*eT_cs[r]);
      }
   }
}

TEST_CASE("BlockEvolution consistent start", "[ConsistentStart]")
{
   Mesh mesh = MakePeriodicSquare();
   H1_FECollection fec(1, 2);
   FiniteElementSpace fes(&mesh, &fec);
   Array<FiniteElementSpace *> spaces({&fes, &fes});

   Array<int> offsets({0, fes.GetTrueVSize(), 2*fes.GetTrueVSize()});
   BlockVector x0(offsets), k(offsets);
   {
      GridFunction u0(&fes, x0.GetBlock(0).GetData());
      GridFunction v0(&fes, x0.GetBlock(1).GetData());
      FunctionCoefficient mode1(Mode1), mode2(Mode2);
      u0.ProjectCoefficient(mode1);
      v0.ProjectCoefficient(mode2);
   }

   SECTION("Coupled heat")
   {
      BlockTimeDepNonlinearForm form(spaces);
      form.AddTimeDepDomainIntegrator(new BlockHeatRateIntegrator(c_coupling));

      GMRESSolver gmres;
      NewtonSolver newton;
      SetSolvers(newton, gmres);
      BlockEvolution evol(form, newton);

      // Default off: Mult returns zero
      REQUIRE_FALSE(evol.GetConsistentStart());
      k = 1.0;
      evol.SetTime(0.0);
      evol.Mult(x0, k);
      REQUIRE(k.Normlinf() == 0.0);

      // Consistent rate: k_u = -lambda_1 u0 - c v0, k_v = -lambda_2 v0
      evol.SetConsistentStart();
      k = 1.0;
      evol.Mult(x0, k);
      REQUIRE(newton.GetConverged());
      BlockVector expected(offsets);
      add(-LambdaH(1), x0.GetBlock(0), -c_coupling, x0.GetBlock(1),
          expected.GetBlock(0));
      expected.GetBlock(1).Set(-LambdaH(2), x0.GetBlock(1));
      REQUIRE(RelErr(k, expected) < 1e-8);
   }

   SECTION("Algebraic block: consistent start must fail")
   {
      BlockTimeDepNonlinearForm form(spaces);
      form.AddTimeDepDomainIntegrator(new BlockHeatRateIntegrator(0.0, true));

      GMRESSolver gmres;
      NewtonSolver newton;
      SetSolvers(newton, gmres);
      gmres.SetMaxIter(50);
      newton.SetMaxIter(3);
      BlockEvolution evol(form, newton);
      evol.SetConsistentStart();
      evol.SetTime(0.0);
#ifdef MFEM_USE_EXCEPTIONS
      // The MFEM_VERIFY in BlockEvolution::Mult must fire (not some other
      // error on the way).
      REQUIRE_THROWS_WITH(evol.Mult(x0, k),
                          Catch::Contains("consistent start did not converge"));
#else
      // MFEM_VERIFY aborts without exceptions; nothing to check here.
      SUCCEED("Skipped: requires MFEM_USE_EXCEPTIONS");
#endif
   }
}

#ifdef MFEM_USE_MPI

// Note: on this branch TimeDepNonlinearForm::GetGradient(dx) ignores dx and
// assembles with the stored state as the rate argument (fixed by L0, see
// reproductions-overview.md section 6). With dt = 0 the state is still x0, and
// the heat integrator's Jacobian does not depend on the rate, so these tests
// (serial and parallel) are not affected by that bug.

TEST_CASE("ParEvolution consistent start", "[ConsistentStart][Parallel]")
{
   MPI_Comm comm = MPI_COMM_WORLD;
   Mesh smesh = MakePeriodicSquare();
   ParMesh pmesh(comm, smesh);
   smesh.Clear();
   H1_FECollection fec(1, 2);
   ParFiniteElementSpace pfes(&pmesh, &fec);

   ParTimeDepNonlinearForm form(&pfes);
   form.AddTimeDepDomainIntegrator(new HeatRateIntegrator);

   CGSolver cg(comm);
   NewtonSolver newton(comm);
   SetSolvers(newton, cg);
   Evolution evol(form, newton);

   ParGridFunction x0gf(&pfes);
   FunctionCoefficient mode(Mode1);
   x0gf.ProjectCoefficient(mode);
   Vector x0;
   x0gf.GetTrueDofs(x0);

   Vector k(x0.Size());

   // Default off
   k = 1.0;
   evol.SetTime(0.0);
   evol.Mult(x0, k);
   REQUIRE(k.Normlinf() == 0.0);

   // Consistent rate
   evol.SetConsistentStart();
   k = 1.0;
   evol.Mult(x0, k);
   REQUIRE(newton.GetConverged());
   Vector expected(x0);
   expected *= -LambdaH(1);
   REQUIRE(RelErr(k, expected, comm) < 1e-8);
}

TEST_CASE("ParBlockEvolution consistent start",
          "[ConsistentStart][Parallel]")
{
   MPI_Comm comm = MPI_COMM_WORLD;
   Mesh smesh = MakePeriodicSquare();
   ParMesh pmesh(comm, smesh);
   smesh.Clear();
   H1_FECollection fec(1, 2);
   ParFiniteElementSpace pfes(&pmesh, &fec);
   Array<ParFiniteElementSpace *> spaces({&pfes, &pfes});

   ParBlockTimeDepNonlinearForm form(spaces);
   form.AddTimeDepDomainIntegrator(new BlockHeatRateIntegrator(c_coupling));

   GMRESSolver gmres(comm);
   NewtonSolver newton(comm);
   SetSolvers(newton, gmres);
   BlockEvolution evol(form, newton);

   const int tsize = pfes.GetTrueVSize();
   Array<int> offsets({0, tsize, 2*tsize});
   BlockVector x0(offsets), k(offsets);
   {
      ParGridFunction u0(&pfes), v0(&pfes);
      FunctionCoefficient mode1(Mode1), mode2(Mode2);
      u0.ProjectCoefficient(mode1);
      v0.ProjectCoefficient(mode2);
      u0.GetTrueDofs(x0.GetBlock(0));
      v0.GetTrueDofs(x0.GetBlock(1));
   }

   // Default off
   k = 1.0;
   evol.SetTime(0.0);
   evol.Mult(x0, k);
   REQUIRE(k.Normlinf() == 0.0);

   // Consistent rate
   evol.SetConsistentStart();
   k = 1.0;
   evol.Mult(x0, k);
   REQUIRE(newton.GetConverged());
   BlockVector expected(offsets);
   add(-LambdaH(1), x0.GetBlock(0), -c_coupling, x0.GetBlock(1),
       expected.GetBlock(0));
   expected.GetBlock(1).Set(-LambdaH(2), x0.GetBlock(1));
   REQUIRE(RelErr(k, expected, comm) < 1e-8);
}

#endif // MFEM_USE_MPI
