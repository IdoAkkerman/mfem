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

using namespace mfem;

/* Tests of the boundary reactions (consistent boundary fluxes) of the
   time-dependent nonlinear forms, tag [BdrReaction].

   The model problem is the Poisson equation -Δu = f on the unit square with
   u = u_exact on the essential boundary, written as a time-dependent form
   whose residual only depends on the state u = x0 + dt*k:

      R_A = (grad N_A, grad u) - (N_A, f).

   One backward-Euler step with x0 = the projection of u_exact and dt = 1
   solves it. The residual with the essential b.c. released is the boundary
   reaction r_A = (grad N_A, grad u_h) - (N_A, f) ≈ ∫_Γ N_A ∂u/∂n, so

    - its sum over all dofs is -(f, 1) to round-off (partition of unity),
      and it vanishes at the free dofs up to the solver tolerance;
    - r_A/∫_Γ N_A converges to ∂u/∂n at the boundary nodes. */
namespace bdr_reaction
{

// Exact solutions, -Δu = f.
// Field 1: u = exp(x + 2y), f = -5 exp(x + 2y).
real_t u1_exact(const Vector &x) { return exp(x(0) + 2.0*x(1)); }
real_t f1_exact(const Vector &x) { return -5.0*exp(x(0) + 2.0*x(1)); }
void grad1_exact(const Vector &x, Vector &g)
{
   g.SetSize(2);
   g(0) = exp(x(0) + 2.0*x(1));
   g(1) = 2.0*exp(x(0) + 2.0*x(1));
}

// Field 2: v = x^3 + y^2 + sin(y), f = -(6x + 2 - sin(y)).
real_t u2_exact(const Vector &x)
{ return x(0)*x(0)*x(0) + x(1)*x(1) + sin(x(1)); }
real_t f2_exact(const Vector &x) { return -(6.0*x(0) + 2.0 - sin(x(1))); }
void grad2_exact(const Vector &x, Vector &g)
{
   g.SetSize(2);
   g(0) = 3.0*x(0)*x(0);
   g(1) = 2.0*x(1) + cos(x(1));
}

/// Quadrature rule shared by the integrators and IntegrateSource().
const IntegrationRule &Rule(const FiniteElement &el)
{
   return IntRules.Get(el.GetGeomType(), 2*el.GetOrder() + 3);
}

/// Steady Poisson residual R_A = (grad N_A, grad u) - (N_A, f), u = state.
class PoissonIntegrator : public TimeDepNonlinearFormIntegrator
{
   Coefficient &f;
   Vector shape, gradu;
   DenseMatrix dshape;

public:
   PoissonIntegrator(Coefficient &f_) : f(f_) { }

   void AssembleElementVector(const FiniteElement &el,
                              ElementTransformation &Tr,
                              const Vector &elfun, const Vector &elrate,
                              Vector &elvect) override
   {
      const int nd = el.GetDof(), dim = Tr.GetSpaceDim();
      shape.SetSize(nd);
      dshape.SetSize(nd, dim);
      gradu.SetSize(dim);
      elvect.SetSize(nd);
      elvect = 0.0;

      const IntegrationRule &ir = Rule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         Tr.SetIntPoint(&ip);
         el.CalcPhysShape(Tr, shape);
         el.CalcPhysDShape(Tr, dshape);
         const real_t w = ip.weight*Tr.Weight();
         dshape.MultTranspose(elfun, gradu);
         dshape.AddMult(gradu, elvect, w);
         elvect.Add(-w*f.Eval(Tr, ip), shape);
      }
   }

   void AssembleElementGrad(const FiniteElement &el,
                            ElementTransformation &Tr,
                            const Vector &elfun, const Vector &elrate,
                            DenseMatrix &elmat) override
   {
      const int nd = el.GetDof(), dim = Tr.GetSpaceDim();
      dshape.SetSize(nd, dim);
      elmat.SetSize(nd);
      elmat = 0.0;

      const IntegrationRule &ir = Rule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         Tr.SetIntPoint(&ip);
         el.CalcPhysDShape(Tr, dshape);
         AddMult_a_AAt(ip.weight*Tr.Weight()*dt, dshape, elmat);
      }
   }
};

/// Neumann boundary residual R_A = -(N_A, g)_Γ.
class NeumannIntegrator : public TimeDepNonlinearFormIntegrator
{
   Coefficient &g;
   Vector shape;

public:
   NeumannIntegrator(Coefficient &g_) : g(g_) { }

   void AssembleElementVector(const FiniteElement &el,
                              ElementTransformation &Tr,
                              const Vector &elfun, const Vector &elrate,
                              Vector &elvect) override
   {
      const int nd = el.GetDof();
      shape.SetSize(nd);
      elvect.SetSize(nd);
      elvect = 0.0;

      const IntegrationRule &ir = Rule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         Tr.SetIntPoint(&ip);
         el.CalcPhysShape(Tr, shape);
         elvect.Add(-ip.weight*Tr.Weight()*g.Eval(Tr, ip), shape);
      }
   }

   void AssembleElementGrad(const FiniteElement &el,
                            ElementTransformation &Tr,
                            const Vector &elfun, const Vector &elrate,
                            DenseMatrix &elmat) override
   {
      elmat.SetSize(el.GetDof());
      elmat = 0.0;
   }
};

/// Two uncoupled Poisson problems as one block integrator.
class BlockPoissonIntegrator : public BlockTimeDepNonlinearFormIntegrator
{
   PoissonIntegrator integ1, integ2;

public:
   BlockPoissonIntegrator(Coefficient &f1, Coefficient &f2)
      : integ1(f1), integ2(f2) { }

   void AssembleElementVector(const Array<const FiniteElement *> &el,
                              ElementTransformation &Tr,
                              const Array<const Vector *> &elfun,
                              const Array<const Vector *> &elrate,
                              const Array<Vector *> &elvec) override
   {
      integ1.AssembleElementVector(*el[0], Tr, *elfun[0], *elrate[0],
                                   *elvec[0]);
      integ2.AssembleElementVector(*el[1], Tr, *elfun[1], *elrate[1],
                                   *elvec[1]);
   }

   void AssembleElementGrad(const Array<const FiniteElement*> &el,
                            ElementTransformation &Tr,
                            const Array<const Vector *> &elfun,
                            const Array<const Vector *> &elrate,
                            const Array2D<DenseMatrix *> &elmats) override
   {
      integ1.SetTimeStep(dt);
      integ2.SetTimeStep(dt);
      integ1.AssembleElementGrad(*el[0], Tr, *elfun[0], *elrate[0],
                                 *elmats(0,0));
      integ2.AssembleElementGrad(*el[1], Tr, *elfun[1], *elrate[1],
                                 *elmats(1,1));
      elmats(0,1)->SetSize(el[0]->GetDof(), el[1]->GetDof());
      *elmats(0,1) = 0.0;
      elmats(1,0)->SetSize(el[1]->GetDof(), el[0]->GetDof());
      *elmats(1,0) = 0.0;
   }
};

/// Block version of NeumannIntegrator.
class BlockNeumannIntegrator : public BlockTimeDepNonlinearFormIntegrator
{
   NeumannIntegrator integ1, integ2;

public:
   BlockNeumannIntegrator(Coefficient &g1, Coefficient &g2)
      : integ1(g1), integ2(g2) { }

   void AssembleElementVector(const Array<const FiniteElement *> &el,
                              ElementTransformation &Tr,
                              const Array<const Vector *> &elfun,
                              const Array<const Vector *> &elrate,
                              const Array<Vector *> &elvec) override
   {
      integ1.AssembleElementVector(*el[0], Tr, *elfun[0], *elrate[0],
                                   *elvec[0]);
      integ2.AssembleElementVector(*el[1], Tr, *elfun[1], *elrate[1],
                                   *elvec[1]);
   }

   void AssembleElementGrad(const Array<const FiniteElement*> &el,
                            ElementTransformation &Tr,
                            const Array<const Vector *> &elfun,
                            const Array<const Vector *> &elrate,
                            const Array2D<DenseMatrix *> &elmats) override
   {
      for (int i = 0; i < 2; i++)
      {
         for (int j = 0; j < 2; j++)
         {
            elmats(i,j)->SetSize(el[i]->GetDof(), el[j]->GetDof());
            *elmats(i,j) = 0.0;
         }
      }
   }
};

/// Normal derivative of the exact solution on the side with attribute @a b.
class NormalDerivative : public Coefficient
{
   void (*grad)(const Vector &, Vector &);
   Vector n, x, g;

public:
   NormalDerivative(void (*grad_)(const Vector &, Vector &), int b)
      : grad(grad_), n(2)
   {
      // Boundary attributes of Mesh::MakeCartesian2D: 1 bottom, 2 right,
      // 3 top, 4 left.
      n = 0.0;
      if (b == 1) { n(1) = -1.0; }
      if (b == 2) { n(0) = 1.0; }
      if (b == 3) { n(1) = 1.0; }
      if (b == 4) { n(0) = -1.0; }
   }

   real_t Eval(ElementTransformation &T, const IntegrationPoint &ip) override
   {
      T.Transform(ip, x);
      grad(x, g);
      return g*n;
   }
};

/// Sum of the true-dof vector @a v over all ranks (or v.Sum() in serial).
real_t GlobalSum(const FiniteElementSpace &fes, const Vector &v)
{
   real_t s = v.Sum();
#ifdef MFEM_USE_MPI
   auto pfes = dynamic_cast<const ParFiniteElementSpace *>(&fes);
   if (pfes)
   {
      MPI_Allreduce(MPI_IN_PLACE, &s, 1, MPITypeMap<real_t>::mpi_type,
                    MPI_SUM, pfes->GetComm());
   }
#endif
   return s;
}

/// Global maximum of @a s over all ranks.
real_t GlobalMax(const FiniteElementSpace &fes, real_t s)
{
#ifdef MFEM_USE_MPI
   auto pfes = dynamic_cast<const ParFiniteElementSpace *>(&fes);
   if (pfes)
   {
      MPI_Allreduce(MPI_IN_PLACE, &s, 1, MPITypeMap<real_t>::mpi_type,
                    MPI_MAX, pfes->GetComm());
   }
#endif
   return s;
}

/// (f, 1) with the quadrature rule of the integrators (global in parallel).
real_t IntegrateSource(FiniteElementSpace &fes, Coefficient &f)
{
   real_t s = 0.0;
   Mesh *mesh = fes.GetMesh();
   for (int e = 0; e < mesh->GetNE(); e++)
   {
      ElementTransformation *T = mesh->GetElementTransformation(e);
      const IntegrationRule &ir = Rule(*fes.GetFE(e));
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         T->SetIntPoint(&ip);
         s += ip.weight*T->Weight()*f.Eval(*T, ip);
      }
   }
   Vector sv(1); sv(0) = s;
   return GlobalSum(fes, sv);
}

/// True-dof projection of @a u.
void ProjectTrue(FiniteElementSpace &fes, Coefficient &u, Vector &tv)
{
   GridFunction gf(&fes);
   gf.ProjectCoefficient(u);
   tv.SetSize(fes.GetTrueVSize());
   gf.GetTrueDofs(tv);
}

/// Newton solver with an unpreconditioned CG, tight tolerances.
struct Solvers
{
   std::unique_ptr<CGSolver> cg;
   std::unique_ptr<NewtonSolver> newton;

   Solvers(const FiniteElementSpace &fes)
   {
#ifdef MFEM_USE_MPI
      auto pfes = dynamic_cast<const ParFiniteElementSpace *>(&fes);
      if (pfes)
      {
         cg.reset(new CGSolver(pfes->GetComm()));
         newton.reset(new NewtonSolver(pfes->GetComm()));
      }
#endif
      if (!cg)
      {
         cg.reset(new CGSolver);
         newton.reset(new NewtonSolver);
      }
      cg->SetRelTol(1e-14);
      cg->SetAbsTol(0.0);
      cg->SetMaxIter(10000);
      cg->SetPrintLevel(-1);
      newton->SetSolver(*cg);
      newton->SetRelTol(1e-10);
      newton->SetAbsTol(1e-12);
      newton->SetMaxIter(5);
      newton->SetPrintLevel(-1);
      newton->iterative_mode = true;
   }
};

/// Essential boundary marker with ones on all attributes.
Array<int> AllBdr(const Mesh &mesh)
{
   Array<int> ess(mesh.bdr_attributes.Max());
   ess = 1;
   return ess;
}

/// Give all boundary elements attribute 1.
void SingleBdrAttribute(Mesh &mesh)
{
   for (int i = 0; i < mesh.GetNBE(); i++) { mesh.SetBdrAttribute(i, 1); }
   mesh.SetAttributes();
}

/** Solve the Poisson problem 1 (all boundaries essential) with a scalar
    form and return the rate @a k and the per-attribute flux. */
void SolveScalar(FiniteElementSpace &fes, TimeDepNonlinearForm &form,
                 Vector &k, DenseMatrix &flux)
{
   FunctionCoefficient u(u1_exact), f(f1_exact);
   form.AddTimeDepDomainIntegrator(new PoissonIntegrator(f));
   Array<int> ess = AllBdr(*fes.GetMesh());
   form.SetEssentialBC(ess, nullptr);

   Vector x0;
   ProjectTrue(fes, u, x0);
   Solvers s(fes);
   Evolution evo(form, *s.newton);
   k.SetSize(form.Width());
   evo.ImplicitSolve(1.0, x0, k);
   CAPTURE(s.newton->GetNumIterations(), s.newton->GetFinalNorm(),
           s.newton->GetFinalRelNorm(), s.cg->GetNumIterations(),
           s.cg->GetFinalRelNorm());
   REQUIRE(s.newton->GetConverged());
   form.ConservativeFlux(k, flux);
}

/** Solve both Poisson problems with a two-block form (u1 in @a fes1, u2 in
    @a fes2) and return the rate @a k and the per-attribute flux. */
void SolveBlock(FiniteElementSpace &fes1, FiniteElementSpace &fes2,
                BlockTimeDepNonlinearForm &form, Vector &k, DenseMatrix &flux)
{
   FunctionCoefficient u1(u1_exact), f1(f1_exact), u2(u2_exact), f2(f2_exact);
   form.AddTimeDepDomainIntegrator(new BlockPoissonIntegrator(f1, f2));
   Array<int> ess = AllBdr(*fes1.GetMesh());
   Array<Array<int> *> ess_bdr({&ess, &ess});
   Array<Vector *> rhs({nullptr, nullptr});
   form.SetEssentialBC(ess_bdr, rhs);

   const Array<int> &toff = form.GetBlockTrueOffsets();
   BlockVector x0(toff);
   ProjectTrue(fes1, u1, x0.GetBlock(0));
   ProjectTrue(fes2, u2, x0.GetBlock(1));
   x0.SyncFromBlocks();

   Solvers s(fes1);
   BlockEvolution evo(form, *s.newton);
   k.SetSize(form.Width());
   evo.ImplicitSolve(1.0, x0, k);
   CAPTURE(s.newton->GetNumIterations(), s.newton->GetFinalNorm(),
           s.newton->GetFinalRelNorm(), s.cg->GetNumIterations(),
           s.cg->GetFinalRelNorm());
   REQUIRE(s.newton->GetConverged());
   form.ConservativeFlux(k, flux);
}

} // namespace bdr_reaction

using namespace bdr_reaction;

TEST_CASE("TimeDepNonlinearForm ConservativeFlux balance", "[BdrReaction]")
{
   const int order = GENERATE(1, 2);
   Mesh mesh = Mesh::MakeCartesian2D(6, 6, Element::QUADRILATERAL);
   SingleBdrAttribute(mesh);
   H1_FECollection fec(order, 2);
   FunctionCoefficient f1(f1_exact), f2(f2_exact);

   SECTION("Scalar")
   {
      FiniteElementSpace fes(&mesh, &fec);
      TimeDepNonlinearForm form(&fes);
      Vector k;
      DenseMatrix flux;
      SolveScalar(fes, form, k, flux);
      REQUIRE(flux.Height() == 1);
      REQUIRE(flux.Width() == 1);
      const real_t F = IntegrateSource(fes, f1);
      REQUIRE(flux(0,0) == MFEM_Approx(-F, 1e-10, 1e-10));
   }

   SECTION("Block")
   {
      FiniteElementSpace fes1(&mesh, &fec);
      H1_FECollection fec2(order + 1, 2);
      FiniteElementSpace fes2(&mesh, &fec2);
      Array<FiniteElementSpace *> fes({&fes1, &fes2});
      BlockTimeDepNonlinearForm form(fes);
      Vector k;
      DenseMatrix flux;
      SolveBlock(fes1, fes2, form, k, flux);
      REQUIRE(flux.Height() == 1);
      REQUIRE(flux.Width() == 2);
      REQUIRE(flux(0,0) == MFEM_Approx(-IntegrateSource(fes1, f1), 1e-10, 1e-10));
      REQUIRE(flux(0,1) == MFEM_Approx(-IntegrateSource(fes2, f2), 1e-10, 1e-10));
   }
}

#ifdef MFEM_USE_MPI

TEST_CASE("ParTimeDepNonlinearForm ConservativeFlux balance",
          "[BdrReaction][Parallel]")
{
   const int order = GENERATE(1, 2);
   Mesh mesh = Mesh::MakeCartesian2D(8, 8, Element::QUADRILATERAL);
   SingleBdrAttribute(mesh);
   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   H1_FECollection fec(order, 2);
   FunctionCoefficient f1(f1_exact), f2(f2_exact);

   SECTION("Scalar")
   {
      ParFiniteElementSpace pfes(&pmesh, &fec);
      ParTimeDepNonlinearForm form(&pfes);
      Vector k;
      DenseMatrix flux;
      SolveScalar(pfes, form, k, flux);
      REQUIRE(flux.Height() == 1);
      REQUIRE(flux(0,0) == MFEM_Approx(-IntegrateSource(pfes, f1), 1e-10, 1e-10));
   }

   SECTION("Block")
   {
      ParFiniteElementSpace pfes1(&pmesh, &fec);
      H1_FECollection fec2(order + 1, 2);
      ParFiniteElementSpace pfes2(&pmesh, &fec2);
      Array<ParFiniteElementSpace *> pfes({&pfes1, &pfes2});
      ParBlockTimeDepNonlinearForm form(pfes);
      Vector k;
      DenseMatrix flux;
      SolveBlock(pfes1, pfes2, form, k, flux);
      REQUIRE(flux.Height() == 1);
      REQUIRE(flux(0,0) == MFEM_Approx(-IntegrateSource(pfes1, f1), 1e-10, 1e-10));
      REQUIRE(flux(0,1) == MFEM_Approx(-IntegrateSource(pfes2, f2), 1e-10, 1e-10));
   }
}

#endif // MFEM_USE_MPI
