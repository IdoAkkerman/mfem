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
#include <cmath>
#include <cstring>
#include <iostream>
using namespace mfem;

namespace
{

// Class for simple linear first order ODE.
//    du/dt  + a u = 0
class ODE : public TimeDependentOperator
{
protected:
   DenseMatrix A,I,T;
   Vector r;
public:
   ODE(real_t a00,real_t a01,real_t a10,real_t a11) :
      TimeDependentOperator(2, (real_t) 0.0)
   {
      A.SetSize(2,2);
      I.SetSize(2,2);
      T.SetSize(2,2);
      r.SetSize(2);

      A(0,0) = a00;
      A(0,1) = a01;
      A(1,0) = a10;
      A(1,1) = a11;

      I =  0.0;
      I(0,0) = I(1,1) = 1.0;
   }

   void Mult(const Vector &u, Vector &dudt)  const override
   {
      A.Mult(u,dudt);
      dudt.Neg();
   }

   void ImplicitSolve(const real_t dt, const Vector &u, Vector &dudt) override
   {
      // Residual
      A.Mult(u,r);
      r.Neg();

      // Jacobian
      Add(I,A,dt,T);

      // Solve
      T.Invert();

      T.Mult(r,dudt);
   }

   ~ODE() override {}
};

} // anonymous namespace


TEST_CASE("First order ODE methods", "[ODE]")
{
   real_t tol = 0.1;

   // Class for checking order of convergence of first order ODE.
   class CheckODE
   {
   protected:
      int ti_steps,levels;
      Vector u0;
      real_t t_final,dt;
      ODE *oper;
   public:
      CheckODE()
      {
         oper = new ODE(0.0, 1.0, -1.0, 0.0);
         ti_steps = 6;
         levels   = 8;

         u0.SetSize(2);
         u0    = 1.0;

         t_final = 3*M_PI;
         dt = t_final/real_t(ti_steps);
      }

      void init_hist(ODESolverWithStates* ode_solver,real_t dt_)
      {
         int nstate = ode_solver->GetState().Size();

         for (int s = 0; s< nstate; s++)
         {
            real_t t = -(s)*dt_;
            Vector uh(2);
            uh[0] = -cos(t) - sin(t);
            uh[1] =  cos(t) - sin(t);
            ode_solver->GetState().Set(s,uh);
         }
      }

      void writeHeader(real_t error)
      {
         mfem::out<<std::setw(12)<<"Error"
                  <<std::setw(12)<<"Ratio"
                  <<std::setw(12)<<"Order"<<std::endl;
         mfem::out<<std::setw(12)<<error<<std::endl;
      }

      real_t writeErrorAndOrder(real_t error0,real_t error1)
      {
         real_t order = log(error0/error1)/log(2);
         mfem::out<<std::setw(12)<<error1             // Absolute Error
                  <<std::setw(12)<<error0/error1      // Relative Error
                  <<std::setw(12)<<order              // Order of Conv
                  <<std::endl;
         return order;
      }

      real_t order_with_restart(ODESolverWithStates* ode_solver)
      {
         real_t dt_order,t,order = -1;
         Vector u(2);
         Vector error(levels);
         int steps = ti_steps;

         t = 0.0;
         dt_order = t_final/real_t(steps);
         u = u0;
         ode_solver->Init(*oper);
         init_hist(ode_solver,dt_order);
         ode_solver->Run(u, t, dt_order, t_final - 1e-12);
         u +=u0;
         error[0] = u.Norml2();

         writeHeader(error[0]);

         std::vector<Vector> uh(ode_solver->GetState().MaxSize());
         for (int l = 1; l < levels; l++)
         {
            int lvl = static_cast<int>(pow(2,l));
            t = 0.0;
            dt_order *= 0.5;
            u = u0;
            ode_solver->Init(*oper);

            // Instead of single run command
            // Chop-up sequence with Get/Set in between
            // in order to test these routines
            for (int ti = 0; ti < steps; ti++)
            {
               ode_solver->Step(u, t, dt_order);
            }
            int nstate = ode_solver->GetState().Size();

            for (int s = 0; s < nstate; s++)
            {
               uh[s] = ode_solver->GetState().Get(s);
            }

            for (int ll = 1; ll < lvl; ll++)
            {
               // Use alternating options for setting the StateVector
               if (ll%2  == 0)
               {
                  for (int s = nstate - 1; s >= 0; s--)
                  {
                     ode_solver->GetState().Append(uh[s]);
                  }
               }
               else
               {
                  for (int s = 0; s < nstate; s++)
                  {
                     uh[s] = ode_solver->GetState().Get(s);
                  }
               }

               for (int ti = 0; ti < steps; ti++)
               {
                  ode_solver->Step(u, t, dt_order);
               }
               nstate = ode_solver->GetState().Size();

               for (int s = 0; s< nstate; s++)
               {
                  uh[s] = ode_solver->GetState().Get(s);
               }
            }

            u += u0;
            error[l] = u.Norml2();
            order = writeErrorAndOrder(error[l-1],error[l]);
            if (error[l] < 1e-10) { break; }
         }
         delete ode_solver;

         return order;
      }

      real_t order(ODESolver* ode_solver)
      {
         real_t dt_order,t,order = -1;
         Vector u(2);
         Vector error(levels);
         int steps = ti_steps;

         t = 0.0;
         dt_order = t_final/real_t(steps);
         u = u0;
         ode_solver->Init(*oper);
         ode_solver->Run(u, t, dt_order, t_final - 1e-12);
         u +=u0;
         error[0] = u.Norml2();

         writeHeader(error[0]);

         for (int l = 1; l < levels; l++)
         {
            t = 0.0;
            dt_order *= 0.5;
            u = u0;
            ode_solver->Init(*oper);
            ode_solver->Run(u, t, dt_order, t_final-1e-12);

            u += u0;
            error[l] = u.Norml2();
            order = writeErrorAndOrder(error[l-1],error[l]);

            if (error[l] < 1e-10) { break; }
         }
         delete ode_solver;

         return order;
      }

      virtual ~CheckODE() {delete oper;}
   };
   CheckODE check;

   // Implicit L-stable methods
   SECTION("BackwardEuler")
   {
      mfem::out<<"BackwardEuler"<<std::endl;
      real_t conv_rate = check.order(new BackwardEulerSolver);
      REQUIRE(conv_rate + tol > 1.0);
   }

   SECTION("SDIRK23Solver(2)")
   {
      mfem::out<<"SDIRK23Solver(2)"<<std::endl;
      real_t conv_rate = check.order(new SDIRK23Solver(2));
      REQUIRE(conv_rate + tol > 2.0);
   }

   SECTION("SDIRK33Solver")
   {
      mfem::out<<"SDIRK33Solver"<<std::endl;
      real_t conv_rate = check.order(new SDIRK33Solver);
      REQUIRE(conv_rate + tol > 3.0);
   }

   SECTION("ForwardEulerSolver")
   {
      mfem::out<<"ForwardEuler"<<std::endl;
      real_t conv_rate = check.order(new ForwardEulerSolver);
      REQUIRE(conv_rate + tol > 1.0);
   }

   SECTION("RK2Solver(0.5)")
   {
      mfem::out<<"RK2Solver"<<std::endl;
      real_t conv_rate = check.order(new RK2Solver(0.5));
      REQUIRE(conv_rate + tol > 2.0);
   }

   SECTION("RK3SSPSolver")
   {
      mfem::out<<"RK3SSPSolver"<<std::endl;
      real_t conv_rate = check.order(new RK3SSPSolver);
      REQUIRE(conv_rate + tol > 3.0);
   }

   SECTION("RK4Solver")
   {
      mfem::out<<"RK4Solver"<<std::endl;
      real_t conv_rate = check.order(new RK4Solver);
      REQUIRE(conv_rate + tol > 4.0);
   }

   SECTION("RK6Solver")
   {
      mfem::out<<"RK6Solver"<<std::endl;
      REQUIRE(check.order(new RK6Solver) + tol > 6.0);
   }

   SECTION("RK8Solver")
   {
      mfem::out<<"RK8Solver"<<std::endl;
      REQUIRE(check.order(new RK8Solver) + tol > 8.0);
   }

   SECTION("ImplicitMidpointSolver")
   {
      mfem::out<<"ImplicitMidpoint"<<std::endl;
      real_t conv_rate = check.order(new ImplicitMidpointSolver);
      REQUIRE(conv_rate + tol > 2.0);
   }

   SECTION("SDIRK23Solver")
   {
      mfem::out<<"SDIRK23Solver"<<std::endl;
      real_t conv_rate = check.order(new SDIRK23Solver);
      REQUIRE(conv_rate + tol > 3.0);
   }

   SECTION("SDIRK34Solver")
   {
      mfem::out<<"SDIRK34Solver"<<std::endl;
      real_t conv_rate = check.order(new SDIRK34Solver);
      REQUIRE(conv_rate + tol > 4.0);
   }

   SECTION("TrapezoidalRuleSolver")
   {
      mfem::out<<"TrapezoidalRule"<<std::endl;
      REQUIRE(check.order(new TrapezoidalRuleSolver) + tol > 2.0 );
   }

   SECTION("ESDIRK32Solver")
   {
      mfem::out<<"ESDIRK32Solver"<<std::endl;
      REQUIRE(check.order(new ESDIRK32Solver) + tol > 2.0 );
   }

   SECTION("ESDIRK33Solver")
   {
      mfem::out<<"ESDIRK33Solver"<<std::endl;
      REQUIRE(check.order(new ESDIRK33Solver) + tol > 3.0 );
   }

   // Generalized-alpha
   SECTION("GeneralizedAlphaSolver(1.0)")
   {
      mfem::out<<"GeneralizedAlphaSolver(1)"<<std::endl;
      real_t conv_rate = check.order(new GeneralizedAlphaSolver(1.0));
      REQUIRE(conv_rate + tol > 2.0);
   }

   SECTION("GeneralizedAlphaSolver(0.5)")
   {
      mfem::out<<"GeneralizedAlphaSolver(0.5)"<<std::endl;
      real_t conv_rate = check.order(new GeneralizedAlphaSolver(0.5));
      REQUIRE(conv_rate + tol > 2.0);
   }

   SECTION("GeneralizedAlphaSolver(0.5) - restart")
   {
      mfem::out<<"GeneralizedAlphaSolver(0.5) - restart"<<std::endl;
      real_t conv_rate = check.order_with_restart(new GeneralizedAlphaSolver(0.5));
      REQUIRE(conv_rate + tol > 2.0);
   }

   SECTION("GeneralizedAlphaSolver(0.0)")
   {
      mfem::out<<"GeneralizedAlphaSolver(0)"<<std::endl;
      real_t conv_rate = check.order(new GeneralizedAlphaSolver(0.0));
      REQUIRE(conv_rate + tol > 2.0);
   }

   // Adams-Bashforth
   SECTION("AB1Solver()")
   {
      mfem::out<<"AB1Solver()"<<std::endl;
      real_t conv_rate = check.order(new AB1Solver());
      REQUIRE(conv_rate + tol > 1.0);
   }

   SECTION("AB2Solver()")
   {
      mfem::out<<"AB2Solver()"<<std::endl;
      real_t conv_rate = check.order(new AB2Solver());
      REQUIRE(conv_rate + tol > 2.0);
   }

   SECTION("AB2Solver() - restart")
   {
      mfem::out<<"AB2Solver() - restart"<<std::endl;
      real_t conv_rate = check.order_with_restart(new AB2Solver());
      REQUIRE(conv_rate + tol > 2.0);
   }

   SECTION("AB3Solver()")
   {
      mfem::out<<"AB3Solver()"<<std::endl;
      real_t conv_rate = check.order(new AB3Solver());
      REQUIRE(conv_rate + tol > 3.0);
   }

   SECTION("AB4Solver()")
   {
      mfem::out<<"AB4Solver()"<<std::endl;
      real_t conv_rate = check.order(new AB4Solver());
      REQUIRE(conv_rate + tol > 4.0);
   }

   SECTION("AB5Solver()")
   {
      mfem::out<<"AB5Solver()"<<std::endl;
      real_t conv_rate = check.order(new AB5Solver());
      REQUIRE(conv_rate + tol > 5.0);
   }

   SECTION("AB5Solver() - restart")
   {
      mfem::out<<"AB5Solver() - restart"<<std::endl;
      real_t conv_rate = check.order_with_restart(new AB5Solver());
      REQUIRE(conv_rate + tol > 5.0);
   }

   // Adams-Moulton
   SECTION("AM1Solver()")
   {
      mfem::out<<"AM1Solver()"<<std::endl;
      real_t conv_rate = check.order(new AM1Solver());
      REQUIRE(conv_rate + tol > 2.0);
   }

   SECTION("AM1Solver() - restart")
   {
      mfem::out<<"AM1Solver() - restart"<<std::endl;
      real_t conv_rate = check.order_with_restart(new AM1Solver());
      REQUIRE(conv_rate + tol > 2.0);
   }

   SECTION("AM2Solver()")
   {
      mfem::out<<"AM2Solver()"<<std::endl;
      real_t conv_rate = check.order(new AM2Solver());
      REQUIRE(conv_rate + tol > 3.0);
   }

   SECTION("AM2Solver() - restart")
   {
      mfem::out<<"AM2Solver() - restart"<<std::endl;
      real_t conv_rate = check.order_with_restart(new AM2Solver());
      REQUIRE(conv_rate + tol > 1.0);
   }

   SECTION("AM3Solver()")
   {
      mfem::out<<"AM3Solver()"<<std::endl;
      real_t conv_rate = check.order(new AM3Solver());
      REQUIRE(conv_rate + tol > 4.0);
   }

   SECTION("AM4Solver()")
   {
      mfem::out<<"AM4Solver()"<<std::endl;
      real_t conv_rate = check.order(new AM4Solver());
      REQUIRE(conv_rate + tol > 5.0);
   }

   SECTION("AM4Solver() - restart")
   {
      mfem::out<<"AM4Solver() - restart"<<std::endl;
      real_t conv_rate = check.order_with_restart(new AM4Solver());
      REQUIRE(conv_rate + tol > 5.0);
   }

}

class TimeSlope : public mfem::TimeDependentOperator
{
public:
   TimeSlope()
      : mfem::TimeDependentOperator(1)
   {
   }

   void Mult(const mfem::Vector &, mfem::Vector &k) const override
   {
      k(0) = GetTime();
   }

   void ImplicitSolve(const mfem::real_t,
                      const mfem::Vector &,
                      mfem::Vector &k) override
   {
      k(0) = GetTime();
   }
};


TEST_CASE("ODE solvers integrate a time-dependent slope",
          "[ODE][TimeDependentOperator]")
{
   constexpr real_t t0 = 2.0;
   constexpr real_t x0 = 0.0;
   constexpr real_t t_final = 3.0;
   constexpr real_t exact = (t_final*t_final  - t0*t0)/2;
   constexpr real_t sol_tol = 100*std::numeric_limits<real_t>::epsilon();
   constexpr real_t time_tol = 10*std::numeric_limits<real_t>::epsilon();
   constexpr int nsteps = 10;
   real_t dt = 1.0/nsteps;

   // The excluded methods are not expected to give the exact answer
   for (const int method :
        {
           2,3,4,6,      // 1
           12,13,14,15,  // 11
           22,23,        // 21
           32,33,34,
           50,           // 40,45
           51,52,53,54
        })
   {
      SECTION("ODE solver method " + std::to_string(method))
      {
         TimeSlope op;
         op.SetTime(t0);

         auto solver = mfem::ODESolver::Select(method);
         REQUIRE(solver != nullptr);

         solver->Init(op);

         Vector x(1);
         x = x0;

         real_t t = t0;

         for (int i = 0; i < nsteps; ++i)
         {
            solver->Step(x, t, dt);
         }

         const real_t error = std::abs(x(0) - exact);
         const real_t time_error = std::abs(t - t_final);

         INFO("ODE solver method = " << method);
         INFO("Computed value = " << x(0));
         INFO("Exact value = " << exact);
         INFO("Absolute error = " << error);
         INFO("Final time = " << t);

         REQUIRE(error < sol_tol);
         REQUIRE(time_error < time_tol);
      }
   }
}


namespace
{

// Exact solution of du/dt = -A u, A = [0 1; -1 0], u(0) = (1,1), i.e. the
// operator ODE(0.0, 1.0, -1.0, 0.0) used in "First order ODE methods".
void AdaptiveExact(real_t t, Vector &u)
{
   u.SetSize(2);
   u[0] = cos(t) - sin(t);
   u[1] = sin(t) + cos(t);
}

// Return true if a and b are bitwise identical.
bool BitwiseEqual(const Vector &a, const Vector &b)
{
   if (a.Size() != b.Size()) { return false; }
   for (int i = 0; i < a.Size(); i++)
   {
      if (std::memcmp(&a[i], &b[i], sizeof(real_t)) != 0) { return false; }
   }
   return true;
}

} // anonymous namespace

TEST_CASE("Adaptive generalized-alpha: accuracy", "[ODE][ODEAdaptive]")
{
   // The final error scales like tol and the number of steps like
   // tol^(-1/2), as expected for a second-order method controlled by a
   // first-order (backward Euler) error estimate.
   ODE oper(0.0, 1.0, -1.0, 0.0);
   const real_t t_final = 2.0*M_PI;
   const real_t tols[3] = {1e-3, 1e-4, 1e-5};
   real_t err[3];
   int steps[3];

   mfem::out << std::setw(12) << "tol" << std::setw(12) << "steps"
             << std::setw(12) << "rejected" << std::setw(14) << "error"
             << std::endl;
   for (int i = 0; i < 3; i++)
   {
      AdaptiveGeneralizedAlphaSolver solver;
      solver.SetTolerance(tols[i]);
      solver.Init(oper);

      Vector u(2), u_ex;
      u = 1.0;
      real_t t = 0.0, dt = 1e-2;
      solver.Run(u, t, dt, t_final);
      REQUIRE(t == t_final);

      AdaptiveExact(t, u_ex);
      u -= u_ex;
      err[i] = u.Norml2();
      steps[i] = solver.GetNumAcceptedSteps();
      REQUIRE(int(solver.GetStepSizeHistory().size()) == steps[i]);
      for (real_t e : solver.GetErrorHistory()) { REQUIRE(e <= tols[i]); }
      mfem::out << std::setw(12) << tols[i] << std::setw(12) << steps[i]
                << std::setw(12) << solver.GetNumRejectedSteps()
                << std::setw(14) << err[i] << std::endl;
   }

   for (int i = 0; i < 2; i++)
   {
      // Ideal values: 1 and 1/2.
      const real_t err_rate = log10(err[i]/err[i+1]);
      const real_t step_rate = log10(real_t(steps[i+1])/steps[i]);
      INFO("tol = " << tols[i+1] << ", error rate = " << err_rate
           << ", step rate = " << step_rate);
      REQUIRE(err_rate > 0.8);
      REQUIRE(err_rate < 1.2);
      REQUIRE(step_rate > 0.4);
      REQUIRE(step_rate < 0.6);
   }
}

TEST_CASE("Adaptive generalized-alpha: rejection restores the state",
          "[ODE][ODEAdaptive]")
{
   // A run in which a step is rejected must be bitwise identical to a run
   // that takes the accepted step size directly. This requires that x and
   // the generalized-alpha rate are restored exactly after a rejection.
   ODE oper(0.0, 1.0, -1.0, 0.0);
   const int n_before = GENERATE(0, 5);
   const int n_after = 20;
   const real_t dt_start = 1e-2, dt_huge = 2.0;
   CAPTURE(n_before);

   // Run A: n_before steps, then a far too large step, then n_after steps.
   AdaptiveGeneralizedAlphaSolver solver_a;
   solver_a.Init(oper);
   Vector u_a(2);
   u_a = 1.0;
   real_t t_a = 0.0, dt_a = dt_start;
   for (int i = 0; i < n_before; i++) { solver_a.Step(u_a, t_a, dt_a); }
   REQUIRE(solver_a.GetNumRejectedSteps() == 0);

   dt_a = dt_huge;
   solver_a.Step(u_a, t_a, dt_a);
   REQUIRE(solver_a.GetNumRejectedSteps() >= 1);
   REQUIRE(solver_a.GetRejectedStepSizeHistory()[0] == dt_huge);
   const real_t dt_accepted = solver_a.GetLastStepSize();
   REQUIRE(dt_accepted < dt_huge);

   // Run B: the same n_before steps, then the accepted step size directly.
   AdaptiveGeneralizedAlphaSolver solver_b;
   solver_b.Init(oper);
   Vector u_b(2);
   u_b = 1.0;
   real_t t_b = 0.0, dt_b = dt_start;
   for (int i = 0; i < n_before; i++) { solver_b.Step(u_b, t_b, dt_b); }
   dt_b = dt_accepted;
   solver_b.Step(u_b, t_b, dt_b);
   REQUIRE(solver_b.GetNumRejectedSteps() == 0);

   REQUIRE(BitwiseEqual(u_a, u_b));
   REQUIRE(BitwiseEqual(solver_a.GetState().Get(0),
                        solver_b.GetState().Get(0)));
   REQUIRE(t_a == t_b);
   REQUIRE(dt_a == dt_b);

   for (int i = 0; i < n_after; i++)
   {
      solver_a.Step(u_a, t_a, dt_a);
      solver_b.Step(u_b, t_b, dt_b);
   }
   REQUIRE(BitwiseEqual(u_a, u_b));
   REQUIRE(BitwiseEqual(solver_a.GetState().Get(0),
                        solver_b.GetState().Get(0)));
   REQUIRE(t_a == t_b);
   REQUIRE(dt_a == dt_b);
   REQUIRE(solver_a.GetNumAcceptedSteps() == solver_b.GetNumAcceptedSteps());
}

TEST_CASE("Adaptive generalized-alpha: reproducibility", "[ODE][ODEAdaptive]")
{
   ODE oper(0.0, 1.0, -1.0, 0.0);
   std::vector<real_t> dts[2], rej[2];
   Vector u[2];
   for (int r = 0; r < 2; r++)
   {
      AdaptiveGeneralizedAlphaSolver solver;
      solver.Init(oper);
      u[r].SetSize(2);
      u[r] = 1.0;
      real_t t = 0.0, dt = 1.0; // large start: includes rejections
      solver.Run(u[r], t, dt, 2.0*M_PI);
      dts[r] = solver.GetStepSizeHistory();
      rej[r] = solver.GetRejectedStepSizeHistory();
   }
   REQUIRE(rej[0].size() > 0);
   REQUIRE(dts[0] == dts[1]);
   REQUIRE(rej[0] == rej[1]);
   REQUIRE(BitwiseEqual(u[0], u[1]));
}

TEST_CASE("Adaptive generalized-alpha: parameters", "[ODE][ODEAdaptive]")
{
   ODE oper(0.0, 1.0, -1.0, 0.0);

   SECTION("tol and rho_s")
   {
      for (real_t tol : {1e-3, 1e-4})
      {
         for (real_t rho_s : {0.5, 0.9})
         {
            CAPTURE(tol, rho_s);
            AdaptiveGeneralizedAlphaSolver solver(0.5, tol, rho_s);
            REQUIRE(solver.GetTolerance() == tol);
            REQUIRE(solver.GetSafetyFactor() == rho_s);
            solver.Init(oper);
            Vector u(2);
            u = 1.0;
            real_t t = 0.0, dt = 1.0;
            for (int i = 0; i < 10; i++)
            {
               const int rejected = solver.GetNumRejectedSteps();
               const real_t dt_in = dt;
               solver.Step(u, t, dt);
               const real_t e = solver.GetLastError();
               const real_t h = solver.GetLastStepSize();
               REQUIRE(e <= tol);
               // F(e, dt) = rho_s (tol/e)^(1/2) dt
               REQUIRE(dt == MFEM_Approx(rho_s*sqrt(tol/e)*h));
               if (solver.GetNumRejectedSteps() == rejected)
               {
                  REQUIRE(h == dt_in);
               }
               else
               {
                  // The last rejected attempt determined the accepted size.
                  REQUIRE(h < dt_in);
               }
            }
         }
      }
   }

   SECTION("Setters")
   {
      AdaptiveGeneralizedAlphaSolver solver;
      solver.SetTolerance(1e-4);
      solver.SetSafetyFactor(0.8);
      REQUIRE(solver.GetTolerance() == 1e-4);
      REQUIRE(solver.GetSafetyFactor() == 0.8);

      // The maximum step size bounds the proposed step size.
      solver.SetMaxStepSize(0.005);
      solver.Init(oper);
      Vector u(2);
      u = 1.0;
      real_t t = 0.0, dt = 1e-3;
      for (int i = 0; i < 50; i++)
      {
         solver.Step(u, t, dt);
         REQUIRE(dt <= 0.005);
      }
      REQUIRE(solver.GetStepSizeHistory().back() == 0.005);
   }

   SECTION("Custom norm")
   {
      int calls = 0;
      AdaptiveGeneralizedAlphaSolver solver, solver_ref;
      solver.SetNorm([&calls](const Vector &v)
      {
         calls++;
         return v.Normlinf();
      });
      solver.Init(oper);
      solver_ref.Init(oper);
      Vector u(2), u_ref(2);
      u = 1.0;
      u_ref = 1.0;
      real_t t = 0.0, dt = 1.0, t_ref = 0.0, dt_ref = 1.0;
      for (int i = 0; i < 10; i++)
      {
         solver.Step(u, t, dt);
         solver_ref.Step(u_ref, t_ref, dt_ref);
      }
      const int attempts = solver.GetNumAcceptedSteps() +
                           solver.GetNumRejectedSteps();
      // Two norm evaluations (difference and solution) per attempt.
      REQUIRE(calls == 2*attempts);
      // The max norm gives a different step size sequence than the default.
      REQUIRE(solver.GetStepSizeHistory() != solver_ref.GetStepSizeHistory());

      // An empty function restores the default norm.
      solver.SetNorm(nullptr);
      solver.Init(oper);
      u = 1.0;
      t = 0.0;
      dt = 1.0;
      calls = 0;
      for (int i = 0; i < 10; i++) { solver.Step(u, t, dt); }
      REQUIRE(calls == 0);
      REQUIRE(solver.GetStepSizeHistory() == solver_ref.GetStepSizeHistory());
   }
}

namespace
{

// A small Cahn-Hilliard-type form in mixed form, for (c, mu) in a vector H1
// space with vdim = 2 (ordered by nodes):
//    (w, c_t) + (grad w, grad mu)                     = 0
//    (v, mu)  - (v, c^3 - c) - eps2 (grad v, grad c)  = 0
// With homogeneous natural boundary conditions the mass of c is conserved
// and the energy E(c) = int (c^2-1)^2/4 + eps2/2 |grad c|^2 decreases.
class CahnHilliardTestIntegrator : public TimeDepNonlinearFormIntegrator
{
   real_t eps2;
   Vector shape, gc, gmu;
   DenseMatrix dshape, mm, kk;

   const IntegrationRule &Rule(const FiniteElement &el)
   {
      return IntRules.Get(el.GetGeomType(), 4*el.GetOrder() + 1);
   }

public:
   CahnHilliardTestIntegrator(real_t eps2_) : eps2(eps2_) { }

   void AssembleElementVector(const FiniteElement &el,
                              ElementTransformation &Tr,
                              const Vector &elfun, const Vector &elrate,
                              Vector &elvect) override
   {
      const int nd = el.GetDof(), dim = el.GetDim();
      shape.SetSize(nd);
      dshape.SetSize(nd, dim);
      gc.SetSize(dim);
      gmu.SetSize(dim);
      elvect.SetSize(2*nd);
      elvect = 0.0;
      const Vector c_e(const_cast<real_t*>(elfun.GetData()), nd);
      const Vector mu_e(const_cast<real_t*>(elfun.GetData()) + nd, nd);
      const Vector cr_e(const_cast<real_t*>(elrate.GetData()), nd);
      Vector r_c(elvect.GetData(), nd), r_mu(elvect.GetData() + nd, nd);

      const IntegrationRule &ir = Rule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         Tr.SetIntPoint(&ip);
         const real_t w = ip.weight*Tr.Weight();
         el.CalcShape(ip, shape);
         el.CalcPhysDShape(Tr, dshape);
         const real_t c = shape*c_e, mu = shape*mu_e, cdot = shape*cr_e;
         dshape.MultTranspose(c_e, gc);
         dshape.MultTranspose(mu_e, gmu);

         r_c.Add(w*cdot, shape);
         dshape.AddMult_a(w, gmu, r_c);
         r_mu.Add(w*(mu - (c*c*c - c)), shape);
         dshape.AddMult_a(-w*eps2, gc, r_mu);
      }
   }

   // Derivative with respect to the rate k, where x = x0 + dt k.
   void AssembleElementGrad(const FiniteElement &el,
                            ElementTransformation &Tr,
                            const Vector &elfun, const Vector &elrate,
                            DenseMatrix &elmat) override
   {
      const int nd = el.GetDof(), dim = el.GetDim();
      shape.SetSize(nd);
      dshape.SetSize(nd, dim);
      mm.SetSize(nd);
      kk.SetSize(nd);
      DenseMatrix mf(nd);
      mm = 0.0;
      kk = 0.0;
      mf = 0.0;
      const Vector c_e(const_cast<real_t*>(elfun.GetData()), nd);

      const IntegrationRule &ir = Rule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         Tr.SetIntPoint(&ip);
         const real_t w = ip.weight*Tr.Weight();
         el.CalcShape(ip, shape);
         el.CalcPhysDShape(Tr, dshape);
         const real_t c = shape*c_e;
         AddMult_a_VVt(w, shape, mm);
         AddMult_a_VVt(w*(3.0*c*c - 1.0), shape, mf);
         AddMult_a_AAt(w, dshape, kk);
      }

      elmat.SetSize(2*nd);
      elmat = 0.0;
      for (int i = 0; i < nd; i++)
      {
         for (int j = 0; j < nd; j++)
         {
            elmat(i, j)           = mm(i, j);
            elmat(i, nd + j)      = dt*kk(i, j);
            elmat(nd + i, j)      = -dt*(mf(i, j) + eps2*kk(i, j));
            elmat(nd + i, nd + j) = dt*mm(i, j);
         }
      }
   }

   real_t Energy(FiniteElementSpace &fes, const Vector &x)
   {
      real_t energy = 0.0;
      Array<int> vdofs;
      Vector el_x;
      for (int e = 0; e < fes.GetNE(); e++)
      {
         const FiniteElement &el = *fes.GetFE(e);
         ElementTransformation &Tr = *fes.GetElementTransformation(e);
         fes.GetElementVDofs(e, vdofs);
         x.GetSubVector(vdofs, el_x);
         const int nd = el.GetDof(), dim = el.GetDim();
         shape.SetSize(nd);
         dshape.SetSize(nd, dim);
         gc.SetSize(dim);
         const Vector c_e(el_x.GetData(), nd);
         const IntegrationRule &ir = Rule(el);
         for (int q = 0; q < ir.GetNPoints(); q++)
         {
            const IntegrationPoint &ip = ir.IntPoint(q);
            Tr.SetIntPoint(&ip);
            el.CalcShape(ip, shape);
            el.CalcPhysDShape(Tr, dshape);
            const real_t c = shape*c_e;
            dshape.MultTranspose(c_e, gc);
            energy += ip.weight*Tr.Weight()*
                      (0.25*(c*c - 1.0)*(c*c - 1.0) + 0.5*eps2*(gc*gc));
         }
      }
      return energy;
   }
};

} // anonymous namespace

TEST_CASE("Adaptive generalized-alpha with Evolution", "[ODE][ODEAdaptive]")
{
   // The start rate comes from the consistent start of Evolution (the
   // solver calls Evolution::Mult for the first rate). The algebraic part of
   // the start (mu) must still be made consistent by hand, see below.
   const int ne = 64, order = 1;
   const real_t eps2 = 1e-3;
   Mesh mesh = Mesh::MakeCartesian1D(ne, 1.0);
   H1_FECollection fec(order, 1);
   FiniteElementSpace fes(&mesh, &fec, 2, Ordering::byNODES);
   const int n = fes.GetNDofs();

   auto integ = new CahnHilliardTestIntegrator(eps2);
   TimeDepNonlinearForm form(&fes);
   form.AddTimeDepDomainIntegrator(integ);

   GMRESSolver gmres;
   gmres.SetKDim(fes.GetVSize() + 1);
   gmres.SetMaxIter(fes.GetVSize() + 1);
   gmres.SetRelTol(1e-12);
   gmres.SetAbsTol(1e-14);
   gmres.SetPrintLevel(-1);

   NewtonSolver newton;
   newton.iterative_mode = true;
   newton.SetSolver(gmres);
   newton.SetRelTol(1e-10);
   newton.SetAbsTol(1e-12);
   newton.SetMaxIter(20);
   newton.SetPrintLevel(-1);

   Evolution evo(form, newton);
   evo.SetConsistentStart(true);

   // Initial condition: c in the spinodal region.
   GridFunction x(&fes);
   x = 0.0;
   for (int i = 0; i < n; i++)
   {
      const real_t xc = mesh.GetVertex(i)[0];
      x(i) = 0.1*cos(2*M_PI*xc) + 0.05*cos(6*M_PI*xc);
   }
   // mu is an algebraic variable: start from the mu that satisfies the second
   // equation, M mu = -r_mu(c, mu = 0). An inconsistent mu (e.g. 0) makes
   // backward Euler and generalized-alpha differ by O(1) for any dt, so no
   // step would be accepted. The consistent start cannot provide this mu: it
   // solves R(x, k) = 0 for the rate k with the state x fixed, and the mu
   // rows of dR/dk vanish (with mu = 0 its Newton solve breaks down with
   // NaN).
   {
      Vector zero(fes.GetVSize()), r(fes.GetVSize());
      zero = 0.0;
      form.SetTimeAndStep(0.0, 0.0);
      form.SetInitialSolution(x);
      form.Mult(zero, r);

      FiniteElementSpace sfes(&mesh, &fec);
      BilinearForm m(&sfes);
      m.AddDomainIntegrator(new MassIntegrator);
      m.Assemble();
      m.Finalize();
      CGSolver cg;
      cg.SetOperator(m.SpMat());
      cg.SetRelTol(1e-14);
      cg.SetAbsTol(0.0);
      cg.SetMaxIter(1000);
      cg.SetPrintLevel(-1);
      Vector r_mu(r.GetData() + n, n), mu(x.GetData() + n, n);
      cg.Mult(r_mu, mu);
      mu.Neg();
   }
   auto mass = [&](const Vector &v)
   {
      real_t m = 0.0;
      for (int i = 0; i < n; i++)
      {
         m += v(i)*((i == 0 || i == n-1) ? 0.5 : 1.0);
      }
      return m/ne;
   };
   const real_t m0 = mass(x);
   const real_t e0 = integ->Energy(fes, x);

   // The consistent start rate: c_t = -M^{-1} K mu, nonzero, with
   // R(x0, k0) = 0 for dt = 0.
   {
      Vector k0(fes.GetVSize()), r(fes.GetVSize());
      evo.SetTime(0.0);
      evo.Mult(x, k0);
      REQUIRE(newton.GetConverged());
      const Vector kc(k0.GetData(), n);
      REQUIRE(kc.Normlinf() > 0.0);
      form.SetTimeAndStep(0.0, 0.0);
      form.SetInitialSolution(x);
      form.Mult(k0, r);
      Vector rk(k0.Size()), zero(k0.Size());
      zero = 0.0;
      form.Mult(zero, rk);   // the residual at k = 0, for the scale
      REQUIRE(r.Normlinf() <= 1e-8*rk.Normlinf());
   }

   AdaptiveGeneralizedAlphaSolver solver;
   solver.Init(evo);
   real_t t = 0.0, dt = 1e-5;
   const real_t t_final = 0.05;
   real_t e_prev = e0;
   while (t < t_final)
   {
      solver.Step(x, t, dt);
      REQUIRE(newton.GetConverged());
      const real_t e = integ->Energy(fes, x);
      REQUIRE(e <= e_prev + 1e-12*std::abs(e0));
      e_prev = e;
   }
   INFO("accepted steps: " << solver.GetNumAcceptedSteps()
        << ", rejected steps: " << solver.GetNumRejectedSteps()
        << ", energy: " << e0 << " -> " << e_prev
        << ", last dt: " << solver.GetLastStepSize());
   REQUIRE(e_prev < e0 - 0.01*std::abs(e0));
   REQUIRE(mass(x) == MFEM_Approx(m0, 1e-10));
   // The step size has grown from the small start value.
   REQUIRE(solver.GetLastStepSize() > 10*1e-5);
}
