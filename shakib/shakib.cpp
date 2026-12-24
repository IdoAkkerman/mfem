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
//
//          shakib: space-time GLS for compressible flow in any variable set
//
// Reproduction of Shakib, Hughes & Johan, CMAME 89 (1991) and Hauke & Hughes,
// CMAME 153 (1998); see PLAN.md. A constant-in-time slab is a conservative
// backward-Euler step (ODE solver 21) of a BlockTimeDepNonlinearForm whose
// integrator rebuilds the old state from (elfun, elrate, dt) (PLAN.md 4.2).
//
// Sample runs:
//   mpirun -np 4 shakib -case S2 -dc quad -cfl 10 -ts 200
//   mpirun -np 4 shakib -case S3 -vars p -dc hm -cfl 10 -ts 300
//   mpirun -np 4 shakib -case S6 -dt 0.05 -tau none

#include "mfem.hpp"
#include "qf_shakib.h"
#include "integrator.hpp"
#include "cases.hpp"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <memory>

using namespace std;
using namespace mfem;
using namespace shakib;

/// Monolithic preconditioner for the 3x3 block Jacobian: merges the blocks
/// into one HypreParMatrix and applies HypreILU or BoomerAMG.
class MonolithicPrec : public Solver
{
   int type;
   int ilu_fill;
   unique_ptr<HypreParMatrix> mono;
   unique_ptr<Solver> inner;
public:
   MonolithicPrec(int type_, int fill) : type(type_), ilu_fill(fill) { }
   void SetOperator(const Operator &op) override
   {
      height = op.Height(); width = op.Width();
      const BlockOperator *bop = dynamic_cast<const BlockOperator*>(&op);
      MFEM_VERIFY(bop, "MonolithicPrec: BlockOperator expected");
      const int nb = bop->NumRowBlocks();
      Array2D<const HypreParMatrix*> blocks(nb, nb);
      for (int i = 0; i < nb; i++)
      {
         for (int j = 0; j < nb; j++)
         {
            blocks(i, j) = bop->IsZeroBlock(i, j) ? nullptr :
                           dynamic_cast<const HypreParMatrix*>(&bop->GetBlock(i, j));
         }
      }
      mono.reset(HypreParMatrixFromBlocks(blocks));
      if (type == 0)
      {
         HypreILU *ilu = new HypreILU();
         ilu->SetLevelOfFill(ilu_fill);
         ilu->SetPrintLevel(0);
         inner.reset(ilu);
      }
      else if (type == 1)
      {
         HypreBoomerAMG *amg = new HypreBoomerAMG();
         amg->SetPrintLevel(0);
         inner.reset(amg);
      }
      else
      {
         HypreSmoother *j = new HypreSmoother();
         j->SetType(HypreSmoother::Jacobi);
         inner.reset(j);
      }
      inner->SetOperator(*mono);
   }
   void Mult(const Vector &x, Vector &y) const override { inner->Mult(x, y); }
};

/** Newton's method (exact Jacobian, Krylov inner solver) that reports a
    non-finite residual through #failed instead of aborting, so that a steady
    pseudo-time step can be retried with a smaller C_tau. In paper mode
    (rel_tol = abs_tol = 0) it performs exactly max_iter passes. */
class SafeNewton : public NewtonSolver
{
public:
   mutable bool failed = false;
   mutable int lin_its = 0;
   SafeNewton(MPI_Comm c) : NewtonSolver(c) { }
   void Mult(const Vector &b, Vector &x) const override
   {
      failed = false;
      lin_its = 0;
      Vector rr(x.Size()), cc(x.Size());
      if (!iterative_mode) { x = 0.0; }
      oper->Mult(x, rr);
      if (b.Size() == rr.Size()) { rr -= b; }
      double norm0 = Norm(rr), norm = norm0;
      if (!IsFinite(norm0)) { failed = true; converged = false; final_iter = 0; return; }
      const double goal = std::max(rel_tol*norm0, abs_tol);
      int it = 0;
      converged = false;
      for (; true; it++)
      {
         if (print_options.iterations)
         {
            mfem::out << "Newton iteration " << setw(2) << it << " : ||r|| = "
                      << norm << (it ? ", ||r||/||r_0|| = " : "");
            if (it) { mfem::out << norm/norm0; }
            mfem::out << endl;
         }
         if (norm <= goal && (rel_tol > 0.0 || abs_tol > 0.0)) { converged = true; break; }
         if (it >= max_iter) { break; }
         prec->SetOperator(oper->GetGradient(x));
         prec->Mult(rr, cc);
         if (IterativeSolver *is = dynamic_cast<IterativeSolver*>(prec))
         {
            lin_its += is->GetNumIterations();
         }
         x -= cc;
         oper->Mult(x, rr);
         if (b.Size() == rr.Size()) { rr -= b; }
         norm = Norm(rr);
         if (!IsFinite(norm)) { failed = true; it++; break; }
      }
      final_iter = it;
      final_norm = norm;
   }
};

static int set_id(const string &s)
{
   if (s == "V") { return SHK_SET_V; }
   if (s == "U") { return SHK_SET_U; }
   if (s == "rho") { return SHK_SET_RHO; }
   if (s == "p") { return SHK_SET_P; }
   MFEM_ABORT("unknown variable set " << s);
   return -1;
}

static int dc_id(const string &s)
{
   if (s == "none") { return SHK_DC_NONE; }
   if (s == "lin") { return SHK_DC_LIN; }
   if (s == "quad") { return SHK_DC_QUAD; }
   if (s == "hm" || s == "mallet") { return SHK_DC_HM; }
   if (s == "min") { return SHK_DC_MIN; }
   MFEM_ABORT("unknown DC " << s);
   return -1;
}

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();
   const int myid = Mpi::WorldRank();

   string case_name = "S2", vars = "V", dc = "quad", tau = "hm", nl = "newton";
   string prefix = "";
   int ser_ref = 0, par_ref = 0, max_steps = 100, ode_type = 21;
   int dc_zeroth = 1, ls = 1, tau_time = -1, qorder = 3;
   int nl_passes = 1, newton_maxit = 10, lin_maxit = 500, kdim = 100;
   int prec_type = 0, ilu_fill = 1, vis_every = 0, print_every = 1;
   int newton_pl = -1, lin_pl = -1, out_noheat = 0, out_novisc = 0;
   double dt = 1.0, cfl = 0.0, tfinal = -1.0, steady_tol = 1e-8;
   double newton_rtol = 1e-6, newton_atol = 1e-14, lin_rtol = 1e-4;
   double dc_scale = 1.0, tau_reg = 1e-12, cfl0 = -1.0, cfl_growth = 1.2;

   double check_tol = 0.0;
   int cons_rows = 1;
   string device_config = "cpu";
   bool use_ceed = false, check_ceed = false;
   OptionsParser args(argc, argv);
   args.AddOption(&case_name, "-case", "--case", "Test case (S2-S7, H1, H1b, H2-H5).");
   args.AddOption(&vars, "-vars", "--variables", "Variable set: V, U, rho, p.");
   args.AddOption(&dc, "-dc", "--dc", "DC operator: none, lin, quad, hm, min.");
   args.AddOption(&dc_zeroth, "-dcz", "--dc-zeroth-order",
                  "1: Shakib's zeroth-order DC term, 0: Hauke H(5).");
   args.AddOption(&dc_scale, "-dcs", "--dc-scale", "Factor on nu.");
   args.AddOption(&tau, "-tau", "--tau", "tau: hm (Hughes-Mallet), none.");
   args.AddOption(&tau_time, "-tt", "--tau-time",
                  "(2/dt)^2 in tau: 1 yes, 0 no, -1 default (no for steady).");
   args.AddOption(&tau_reg, "-treg", "--tau-reg", "Relative eigenvalue floor in tau.");
   args.AddOption(&ls, "-ls", "--least-squares", "Least-squares term on/off.");
   args.AddOption(&ser_ref, "-rs", "--refine-serial", "Uniform serial refinements.");
   args.AddOption(&par_ref, "-rp", "--refine-parallel", "Uniform parallel refinements.");
   args.AddOption(&qorder, "-qo", "--quad-order", "Quadrature order (3: 2x2 Gauss, 1: 1 point).");
   args.AddOption(&ode_type, "-s", "--ode-solver", "ODE solver: must be 21 (backward Euler).");
   args.AddOption(&dt, "-dt", "--time-step", "Time step (nominal dt with -cfl).");
   args.AddOption(&cfl, "-cfl", "--courant", "Local time stepping with this C_tau (<=0: global dt).");
   args.AddOption(&cfl0, "-cfl0", "--courant-start", "Initial C_tau (ramped to -cfl; default -cfl).");
   args.AddOption(&cfl_growth, "-cflg", "--courant-growth", "C_tau growth factor per step.");
   args.AddOption(&max_steps, "-ts", "--max-steps", "Maximum number of time steps.");
   args.AddOption(&tfinal, "-tf", "--final-time", "Final time (transient).");
   args.AddOption(&steady_tol, "-stol", "--steady-tol", "Relative drop of the steady residual.");
   args.AddOption(&nl, "-nl", "--nl", "newton (to convergence) or paper (fixed passes).");
   args.AddOption(&nl_passes, "-nlp", "--nl-passes", "Passes in paper mode.");
   args.AddOption(&newton_rtol, "-nrt", "--newton-rtol", "Newton relative tolerance.");
   args.AddOption(&newton_atol, "-nat", "--newton-atol", "Newton absolute tolerance.");
   args.AddOption(&newton_maxit, "-nit", "--newton-maxit", "Newton maximum iterations.");
   args.AddOption(&lin_rtol, "-lrt", "--linear-rtol", "GMRES relative tolerance.");
   args.AddOption(&lin_maxit, "-lit", "--linear-maxit", "GMRES maximum iterations.");
   args.AddOption(&kdim, "-kdim", "--krylov-dim", "GMRES restart.");
   args.AddOption(&prec_type, "-pc", "--prec",
                  "0: ILU, 1: BoomerAMG, 2: Jacobi, -1: none (needed with -ceed).");
   args.AddOption(&ilu_fill, "-ilu", "--ilu-fill", "ILU level of fill.");
   args.AddOption(&prefix, "-o", "--output", "Output prefix (default: case_vars).");
   args.AddOption(&vis_every, "-vs", "--vis-steps", "ParaView output every n steps (0: end only, <0 never).");
   args.AddOption(&print_every, "-pe", "--print-every", "Print every n steps.");
   args.AddOption(&out_noheat, "-onh", "--outflow-no-heat",
                  "Outflow (attribute 2): zero normal heat flux ([H] U-set flat plate).");
   args.AddOption(&out_novisc, "-onv", "--outflow-no-visc",
                  "Outflow (attribute 2): drop viscous and heat terms ([S] Fig. 5.2.1).");
   args.AddOption(&newton_pl, "-npl", "--newton-print", "Newton print level.");
   args.AddOption(&lin_pl, "-lpl", "--linear-print", "GMRES print level.");
   args.AddOption(&cons_rows, "-crows", "--constraint-rows",
                  "Equations at constrained nodes: 1 raw free rows, 0 S^T R.");
   args.AddOption(&check_tol, "-check", "--check",
                  "Smoke test: exit code 1 unless the final relative residual is finite and below this (>0).");
   args.AddOption(&device_config, "-d", "--device",
                  "Device configuration, e.g. cpu, ceed-cpu, ceed-cuda:/gpu/cuda/gen.");
   args.AddOption(&use_ceed, "-ceed", "--libceed", "-no-ceed", "--no-libceed",
                  "Evaluate the volume integrator with libCEED (needs a ceed "
                  "device and -pc -1).");
   args.AddOption(&check_ceed, "-check-ceed", "--check-ceed", "-no-check-ceed",
                  "--no-check-ceed", "Compare the libCEED and CPU residual and "
                  "Jacobian action at perturbed initial states, then exit.");
   args.Parse();
   if (!args.Good()) { if (myid == 0) { args.PrintUsage(cout); } return 1; }
   if (myid == 0) { args.PrintOptions(cout); }
   Device device(device_config.c_str());
   if (myid == 0) { device.Print(); }
   MFEM_VERIFY(!use_ceed || prec_type == -1, "-ceed needs -pc -1: the "
               "preconditioners need the assembled Jacobian");
   MFEM_VERIFY(ode_type == 21, "the constant-in-time slab is only valid with "
               "backward Euler (ODE solver 21), PLAN.md 4.2");
   if (prefix.empty()) { prefix = case_name + "_" + vars; }

   Case cs = make_case(case_name);
   if (tfinal < 0.0) { tfinal = cs.steady ? 1e300 : cs.tfinal; }
   if (tau_time < 0) { tau_time = cs.steady ? 0 : 1; }

   // Parameters
   ShkParams P;
   P.t = 0.0; P.dt = dt; P.gamma = cs.gamma; P.cv = cs.cv; P.Pr = cs.Pr;
   P.mu0 = cs.mu0; P.suth_S = cs.suth_S; P.lambda_fac = -2.0/3.0;
   P.rho_inc = 1.0; P.dt_tau = dt; P.cfl = cfl; P.dc_scale = dc_scale;
   P.tau_reg = tau_reg; P.set = set_id(vars); P.eos = SHK_EOS_IDEAL;
   P.mu_law = cs.mu_law; P.tau = (tau == "none") ? SHK_TAU_NONE : SHK_TAU_HM;
   P.dc = dc_id(dc); P.dc_zeroth = dc_zeroth; P.tau_time = tau_time;
   P.jump = 1; P.galerkin = 1; P.ls = ls;
   if (P.tau == SHK_TAU_NONE) { P.ls = 0; P.dc = SHK_DC_NONE; }

   // Mesh and spaces
   Mesh *smesh = cs.mesh();
   for (int l = 0; l < ser_ref; l++) { smesh->UniformRefinement(); }
   ParMesh pmesh(MPI_COMM_WORLD, *smesh);
   delete smesh;
   for (int l = 0; l < par_ref; l++) { pmesh.UniformRefinement(); }
   const int dim = pmesh.Dimension();
   MFEM_VERIFY(dim == 2, "2D only");
   H1_FECollection fec(1, dim);
   ParFiniteElementSpace fes_s(&pmesh, &fec);
   ParFiniteElementSpace fes_v(&pmesh, &fec, dim, Ordering::byVDIM);
   Array<ParFiniteElementSpace*> pspaces({&fes_s, &fes_v, &fes_s});
   Array<FiniteElementSpace*> spaces({&fes_s, &fes_v, &fes_s});
   const HYPRE_BigInt gsize = 4*fes_s.GlobalTrueVSize();
   const long long gne = pmesh.GetGlobalNE();
   if (myid == 0)
   {
      cout << "Case " << case_name << ", set " << vars << ", elements "
           << gne << ", unknowns " << gsize << endl;
   }

   // Node coordinates
   ParGridFunction coords(&fes_v);
   {
      VectorFunctionCoefficient xc(dim, [](const Vector &x, Vector &y) { y = x; });
      coords.ProjectCoefficient(xc);
   }
   const int nd = fes_s.GetNDofs();
   auto node_x = [&](int i) { Vector x(2); x[0] = coords(fes_v.DofToVDof(i, 0)); x[1] = coords(fes_v.DofToVDof(i, 1)); return x; };

   // Constraints from the boundary conditions
   Constraints cons(P);
   cons.SetSize(nd);
   cons.rows = cons_rows;
   const int nattr = pmesh.bdr_attributes.Size() ? pmesh.bdr_attributes.Max() : 0;
   for (int be = 0; be < pmesh.GetNBE(); be++)
   {
      const int attr = pmesh.GetBdrAttribute(be);
      for (const BCSpec &b : cs.bcs)
      {
         if (b.attr != attr || b.mask == 0) { continue; }
         Array<int> bd;
         fes_s.GetBdrElementDofs(be, bd);
         for (int i : bd)
         {
            double q[5];
            b.g(node_x(i), 0.0, q);
            cons.Set(i, b.mask, b.prio, q);
         }
      }
   }
   if (cs.all_mask)
   {
      for (int i = 0; i < nd; i++)
      {
         double q[5];
         cs.all_g(node_x(i), 0.0, q);
         cons.Set(i, cs.all_mask, -1, q);
      }
   }
   // all-node constraints combine with boundary ones (lower priority: merge)
   if (cs.all_mask)
   {
      for (int i = 0; i < nd; i++)
      {
         if (!cons.Has(i)) { continue; }
         Constraints::NodeBC b = cons.Get(i);
         if (b.prio >= 0 && !(b.mask & cs.all_mask))
         {
            cons.Set(i, b.mask | cs.all_mask, b.prio, b.g);
         }
      }
   }

   // Block offsets and state
   Array<int> toff(4);
   toff[0] = 0;
   for (int s = 0; s < 3; s++) { toff[s+1] = toff[s] + pspaces[s]->TrueVSize(); }
   BlockVector x(toff);
   ParGridFunction g0(&fes_s), g1(&fes_v), g2(&fes_s);

   auto apply_constraints = [&]()
   {
      g0.HostReadWrite(); g1.HostReadWrite(); g2.HostReadWrite();
      for (int i = 0; i < nd; i++)
      {
         if (!cons.Has(i)) { continue; }
         double Y[4] = { g0(i), g1(fes_v.DofToVDof(i, 0)),
                         g1(fes_v.DofToVDof(i, 1)), g2(i)
                       };
         double S[4][4];
         double Y0[4] = { Y[0], Y[1], Y[2], Y[3] };
         MFEM_VERIFY(cons.Apply(i, Y, S), "constraint failed at node " << i
                     << " x " << node_x(i)[0] << " " << node_x(i)[1]
                     << " mask " << cons.Get(i).mask << " Y " << Y0[0] << " "
                     << Y0[1] << " " << Y0[2] << " " << Y0[3] << " g "
                     << cons.Get(i).g[0] << " " << cons.Get(i).g[1] << " "
                     << cons.Get(i).g[2] << " " << cons.Get(i).g[3] << " "
                     << cons.Get(i).g[4]);
         g0(i) = Y[0]; g1(fes_v.DofToVDof(i, 0)) = Y[1];
         g1(fes_v.DofToVDof(i, 1)) = Y[2]; g2(i) = Y[3];
      }
   };
   // (the block aliases and the grid functions are synchronized explicitly
   // for device runs; no-ops on the host)
   auto to_true = [&]()
   {
      g0.GetTrueDofs(x.GetBlock(0));
      g1.GetTrueDofs(x.GetBlock(1));
      g2.GetTrueDofs(x.GetBlock(2));
      x.SyncFromBlocks();
   };
   auto from_true = [&]()
   {
      x.SyncToBlocks();
      g0.SetFromTrueDofs(x.GetBlock(0));
      g1.SetFromTrueDofs(x.GetBlock(1));
      g2.SetFromTrueDofs(x.GetBlock(2));
      g0.HostReadWrite(); g1.HostReadWrite(); g2.HostReadWrite();
   };
   auto prim_to_nodes = [&](const PrimFun &f, double t)
   {
      g0.HostWrite(); g1.HostWrite(); g2.HostWrite();
      for (int i = 0; i < nd; i++)
      {
         double qv[5];
         f(node_x(i), t, qv);
         ShkPrim<double> q;
         q.rho = qv[0]; q.u[0] = qv[1]; q.u[1] = qv[2]; q.T = qv[3]; q.p = qv[4];
         double Y[4];
         shk_Y_from_prim(&P, q, Y);
         g0(i) = Y[0]; g1(fes_v.DofToVDof(i, 0)) = Y[1];
         g1(fes_v.DofToVDof(i, 1)) = Y[2]; g2(i) = Y[3];
      }
   };
   prim_to_nodes(cs.ic, 0.0);
   apply_constraints();
   to_true();

   // Boundary data and markers of the boundary integrators
   Array<int> bmark_free(nattr), bmark_wall(nattr);
   bmark_free = 0; bmark_wall = 0;
   std::vector<ShkBdrData> bnat(nattr);
   for (int a = 1; a <= nattr; a++)
   {
      ShkBdrData nat = {0, 0, 0, 0, 0.0};
      bool wall = false;
      for (const BCSpec &b : cs.bcs)
      {
         if (b.attr == a) { nat = b.nat; wall = b.wall; }
      }
      if (a == 2 && out_noheat) { nat.no_heat = 1; }
      if (a == 2 && out_novisc) { nat.no_visc = 1; }
      bnat[a-1] = nat;
      if (wall) { bmark_wall[a-1] = 2; } else { bmark_free[a-1] = 1; }
   }
   // Essential dofs = dependent components
   Array<int> m0, m1, m2, l0, l1, l2;
   Array<Array<int>*> marks({&m0, &m1, &m2});
   cons.MarkEssential(spaces, marks);
   Array<Array<int>*> ess({&l0, &l1, &l2});
   for (int s = 0; s < 3; s++)
   {
      pspaces[s]->Synchronize(*marks[s]);
      Array<int> tmark(pspaces[s]->TrueVSize());
      pspaces[s]->GetRestrictionMatrix()->BooleanMult(*marks[s], tmark);
      FiniteElementSpace::MarkerToList(tmark, *ess[s]);
   }
   {
      long long ne[3] = { l0.Size(), l1.Size(), l2.Size() }, nc = 0, gne[3], gnc;
      for (int i = 0; i < nd; i++) { nc += cons.Has(i) && fes_s.GetLocalTDofNumber(i) >= 0; }
      MPI_Allreduce(ne, gne, 3, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(&nc, &gnc, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
      if (myid == 0)
      {
         cout << "constrained nodes " << gnc << ", essential true dofs per block "
              << gne[0] << " " << gne[1] << " " << gne[2] << endl;
      }
   }
   Array<Vector*> rhs({nullptr, nullptr, nullptr});

   // Form and integrators (the volume integrator optionally on libCEED; the
   // boundary integrators always on the CPU)
   auto make_form = [&](bool ceed, SlabConstIntegrator *&vol_)
   {
      ParBlockTimeDepNonlinearForm *f = new ParBlockTimeDepNonlinearForm(pspaces);
      vol_ = new SlabConstIntegrator(P, &fes_s, qorder);
      vol_->SetConstraints(&cons);
      f->AddTimeDepDomainIntegrator(vol_);
      BoundaryIntegrator *bfree = new BoundaryIntegrator(P, &fes_s, nattr);
      BoundaryIntegrator *bwall = new BoundaryIntegrator(P, &fes_s, nattr);
      bfree->SetConstraints(&cons);
      bwall->SetConstraints(&cons);
      for (int a = 1; a <= nattr; a++)
      {
         bfree->Data(a) = bnat[a-1];
         bwall->Data(a) = bnat[a-1];
      }
      if (nattr > 0)
      {
         f->AddTimeDepBdrFaceIntegrator(bfree, bmark_free);
         f->AddTimeDepBdrFaceIntegrator(bwall, bmark_wall);
      }
      else { delete bfree; delete bwall; }
      f->SetEssentialTrueDofs(ess, rhs);
      if (ceed) { f->UseCeed(); }
      return unique_ptr<ParBlockTimeDepNonlinearForm>(f);
   };
   SlabConstIntegrator *vol = nullptr;
   unique_ptr<ParBlockTimeDepNonlinearForm> form_ptr = make_form(use_ceed, vol);
   ParBlockTimeDepNonlinearForm &form = *form_ptr;
   if (myid == 0)
   {
      cout << "volume integrator: " << (use_ceed ? "libCEED" : "CPU") << endl;
   }

   if (check_ceed)
   {
      // libCEED vs CPU at perturbed initial states (the perturbation k moves
      // the free and, through phi, the dependent constrained values)
      SlabConstIntegrator *vc = nullptr, *vg = nullptr;
      unique_ptr<ParBlockTimeDepNonlinearForm> fc = make_form(false, vc),
                                               fg = make_form(true, vg);
      BlockVector k(toff), d(toff), yc(toff), yg(toff);
      double worst[2] = {0.0, 0.0};
      for (int kz = 1; kz >= 0; kz--)
         for (double dtc : {1e-3, 0.1, 1.0})
         {
            P.dt_tau = dtc;
            P.cfl = cfl;
            k.Randomize(1 + myid); d.Randomize(7 + myid);
            // scaled to the state: a perturbation of 1e-2 |Y| per unit time
            // (kz = 0: k = 0, the first Newton iterate)
            for (int i = 0; i < k.Size(); i++)
            {
               k(i) = kz*2e-2*(k(i) - 0.5)*fabs(x(i))/dtc;
               d(i) = (d(i) - 0.5)*fabs(x(i));
            }
            // no direction at the essential dofs (identity rows)
            for (int b = 0; b < 3; b++)
            {
               for (int i : *ess[b]) { d(toff[b] + i) = 0.0; }
            }
         for (auto *f : {fc.get(), fg.get()})
         {
            f->SetTimeAndStep(0.0, dtc);
            f->SetInitialSolution(x);
         }
         fc->Mult(k, yc);
         fg->Mult(k, yg);
         auto reldiff = [&](const Vector &a, const Vector &b)
         {
            Vector e(a);
            e -= b;
            double ne = e.Normlinf(), na = a.Normlinf(), g[2], l[2] = {ne, na};
            MPI_Allreduce(l, g, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            return g[0]/(g[1] > 0.0 ? g[1] : 1.0);
         };
         const double er = reldiff(yc, yg);
         fc->GetGradient(k).Mult(d, yc);
         fg->GetGradient(k).Mult(d, yg);
         const double ej = reldiff(yc, yg);
         if (myid == 0 && ej > 1e-12)
         {
            // location of the largest local difference (diagnostic)
            int im = 0;
            double dm = -1.0;
            for (int i = 0; i < yc.Size(); i++)
            {
               if (fabs(yc(i) - yg(i)) > dm) { dm = fabs(yc(i) - yg(i)); im = i; }
            }
            int b = 0;
            while (im >= toff[b+1]) { b++; }
            const int ti = im - toff[b];
            const int node = (b == 1) ? ti/2 : ti;   // byVDIM (serial numbering)
            const int ld = fes_s.GetLocalTDofNumber(node) == node ? node : -1;
            cout << "   largest Jacobian difference: block " << b << ", true dof "
                 << ti << ", |diff| " << dm << ", CPU value " << yc(im);
            if (ld >= 0)
            {
               Vector xx = node_x(ld);
               cout << ", node (" << xx[0] << ", " << xx[1] << ")"
                    << (cons.Has(ld) ? " constrained" : "");
            }
            cout << endl;
         }
         // k = 0 (a uniform state is a point where the DC nu is not
         // continuous in grad Y): information only, see the report
         if (kz)
         {
            worst[0] = std::max(worst[0], er);
            worst[1] = std::max(worst[1], ej);
         }
         if (myid == 0)
         {
            cout << "check-ceed dt " << dtc << (kz ? "" : " (k = 0)")
                 << ": residual rel. diff " << er
                 << ", Jacobian action rel. diff " << ej << endl;
         }
         {
            // central finite difference of the CPU residual in direction d
            BlockVector kp(toff), km(toff), rp(toff), rm(toff), fd(toff);
            double eps = 1e-6*k.Normlinf(), epsg;
            MPI_Allreduce(&eps, &epsg, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            eps = epsg + 1e-7;
            add(k, eps, d, kp); add(k, -eps, d, km);
            fc->Mult(kp, rp); fc->Mult(km, rm);
            subtract(1.0/(2*eps), rp, rm, fd);
            fc->GetGradient(k).Mult(d, yc);
            const double fc_ = reldiff(fd, yc), fg_ = reldiff(fd, yg);
            if (myid == 0)
            {
               cout << "   central FD of the CPU residual vs CPU Jacobian " << fc_
                    << ", vs libCEED Jacobian " << fg_ << endl;
            }
         }
      }
      {
         // timing of the residual and of the Jacobian action (10 each)
         StopWatch sw;
         double tm[4];
         int ti = 0;
         for (auto *f : {fc.get(), fg.get()})
         {
            sw.Clear(); sw.Start();
            for (int i = 0; i < 10; i++) { f->Mult(k, yc); }
            sw.Stop(); tm[ti++] = sw.RealTime()/10;
            Operator &J = f->GetGradient(k);
            sw.Clear(); sw.Start();
            for (int i = 0; i < 10; i++) { J.Mult(d, yc); }
            sw.Stop(); tm[ti++] = sw.RealTime()/10;
         }
         if (myid == 0)
         {
            cout << "check-ceed timing [s]: CPU residual " << tm[0]
                 << ", CPU Jacobian action (assembled) " << tm[1]
                 << ", libCEED residual " << tm[2]
                 << ", libCEED Jacobian action " << tm[3] << endl;
         }
      }
      const bool ok = worst[0] < 1e-10 && worst[1] < 1e-10;
      if (myid == 0) { cout << "check-ceed " << (ok ? "PASSED" : "FAILED") << endl; }
      return ok ? 0 : 1;
   }

   // Solvers
   MonolithicPrec prec(prec_type, ilu_fill);
   GMRESSolver gmres(MPI_COMM_WORLD);
   gmres.iterative_mode = false;
   gmres.SetRelTol(lin_rtol);
   gmres.SetAbsTol(0.0);
   gmres.SetMaxIter(lin_maxit);
   gmres.SetKDim(kdim);
   gmres.SetPrintLevel(lin_pl);
   if (prec_type >= 0) { gmres.SetPreconditioner(prec); }
   SafeNewton newton(MPI_COMM_WORLD);
   newton.iterative_mode = true;
   newton.SetSolver(gmres);
   newton.SetPrintLevel(newton_pl);
   const bool paper = (nl == "paper");
   newton.SetRelTol(paper ? 0.0 : newton_rtol);
   newton.SetAbsTol(paper ? 0.0 : newton_atol);
   newton.SetMaxIter(paper ? nl_passes : newton_maxit);
   BlockEvolution evo(form, newton);
   evo.SetComputeBoundaryFlux(false);
   BackwardEulerSolver ode;
   ode.Init(evo);

   // Steady residual: residual at k = 0 (the jump vanishes)
   BlockVector zero(toff), res(toff);
   zero = 0.0;
   auto steady_residual = [&](double t)
   {
      form.SetTimeAndStep(t, dt);
      form.SetInitialSolution(x);
      form.Mult(zero, res);
      return sqrt(InnerProduct(MPI_COMM_WORLD, res, res));
   };

   // Output helpers
   auto write_nodes = [&](const string &fname, double t)
   {
      // owned nodes: x, y, rho, u1, u2, T, p, Mach (+ exact rho)
      Array<int> own(nd);
      own = 0;
      for (int i = 0; i < nd; i++) { own[i] = fes_s.GetLocalTDofNumber(i) >= 0; }
      vector<double> buf;
      for (int i = 0; i < nd; i++)
      {
         if (!own[i]) { continue; }
         double Y[4] = { g0(i), g1(fes_v.DofToVDof(i, 0)), g1(fes_v.DofToVDof(i, 1)), g2(i) };
         ShkPrim<double> q;
         shk_prim(&P, Y, q);
         Vector xx = node_x(i);
         double M = sqrt(q.u[0]*q.u[0] + q.u[1]*q.u[1])/shk_sound(&P, q);
         double ex = 0.0;
         if (cs.exact) { double qe[5]; cs.exact(xx, t, qe); ex = qe[0]; }
         double v[9] = { xx[0], xx[1], q.rho, q.u[0], q.u[1], q.T, q.p, M, ex };
         buf.insert(buf.end(), v, v + 9);
      }
      int n = (int) buf.size();
      vector<int> cnt(Mpi::WorldSize()), disp(Mpi::WorldSize());
      MPI_Gather(&n, 1, MPI_INT, cnt.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);
      vector<double> all;
      if (myid == 0)
      {
         int tot = 0;
         for (int r = 0; r < Mpi::WorldSize(); r++) { disp[r] = tot; tot += cnt[r]; }
         all.resize(tot);
      }
      MPI_Gatherv(buf.data(), n, MPI_DOUBLE, all.data(), cnt.data(), disp.data(),
                  MPI_DOUBLE, 0, MPI_COMM_WORLD);
      if (myid == 0)
      {
         ofstream f(fname);
         f << "# x y rho u1 u2 T p Mach rho_exact  (t = " << t << ")\n";
         f << setprecision(12);
         for (size_t k = 0; k < all.size(); k += 9)
         {
            for (int j = 0; j < 9; j++) { f << all[k+j] << (j < 8 ? " " : "\n"); }
         }
      }
   };
   ParGridFunction rho_gf(&fes_s), p_gf(&fes_s), T_gf(&fes_s), M_gf(&fes_s),
                   u_gf(&fes_v);
   ParaViewDataCollection pvdc(prefix, &pmesh);
   pvdc.SetPrefixPath("ParaView");
   pvdc.RegisterField("rho", &rho_gf);
   pvdc.RegisterField("u", &u_gf);
   pvdc.RegisterField("p", &p_gf);
   pvdc.RegisterField("T", &T_gf);
   pvdc.RegisterField("Mach", &M_gf);
   auto vis = [&](int step, double t)
   {
      for (int i = 0; i < nd; i++)
      {
         double Y[4] = { g0(i), g1(fes_v.DofToVDof(i, 0)), g1(fes_v.DofToVDof(i, 1)), g2(i) };
         ShkPrim<double> q;
         shk_prim(&P, Y, q);
         rho_gf(i) = q.rho; p_gf(i) = q.p; T_gf(i) = q.T;
         u_gf(fes_v.DofToVDof(i, 0)) = q.u[0];
         u_gf(fes_v.DofToVDof(i, 1)) = q.u[1];
         M_gf(i) = sqrt(q.u[0]*q.u[0] + q.u[1]*q.u[1])/shk_sound(&P, q);
      }
      pvdc.SetCycle(step);
      pvdc.SetTime(t);
      pvdc.Save();
   };

   // Time loop
   ofstream hist;
   if (myid == 0)
   {
      hist.open(prefix + "_hist.txt");
      hist << "# step t steady_res rel_res newton_its nu_max\n";
   }
   double t = 0.0;
   double r0 = steady_residual(t);
   if (myid == 0) { cout << "initial steady residual " << r0 << endl; }
   int step = 0;
   bool converged = false;
   double rel = 1.0;
   int total_newton = 0;
   if (vis_every > 0) { vis(0, t); }
   const double cfl_target = cfl;
   double cfl_cur = (cfl0 > 0.0) ? cfl0 : cfl;
   int retries = 0;
   BlockVector xsave(toff);
   double r_prev = r0;
   while (step < max_steps && t < tfinal - 1e-12*fabs(tfinal))
   {
      double dts = dt;
      if (!cs.steady && t + dts > tfinal) { dts = tfinal - t; }
      P.dt_tau = dts;
      P.cfl = cfl_target > 0.0 ? cfl_cur : 0.0;
      vol->ResetStats();
      xsave = x;
      const double tsave = t;
      ode.Step(x, t, dts);
      bool blowup = false;
      if (!newton.failed && cs.steady && cfl_target > 0.0)
      {
         // guard against spurious Newton roots in the impulsive start: a
         // pseudo-step that increases the steady residual by more than
         // a factor 100 is repeated with a smaller C_tau
         const double rnew = steady_residual(t);
         blowup = !(rnew < 100.0*r_prev);
      }
      if (newton.failed || blowup)
      {
         x = xsave; t = tsave;
         if (!cs.steady || cfl_target <= 0.0 || ++retries > 20)
         {
            if (myid == 0) { cout << "Newton failed (non-finite residual), stop" << endl; }
            break;
         }
         cfl_cur *= 0.25;
         if (myid == 0)
         {
            cout << (blowup ? "residual increased" : "Newton failed")
                 << ": retry with C_tau = " << cfl_cur << endl;
         }
         continue;
      }
      if (cfl_target > 0.0) { cfl_cur = std::min(cfl_target, cfl_cur*cfl_growth); }
      step++;
      const int nits = newton.GetNumIterations();
      total_newton += nits;
      // write phi into the constrained dofs
      from_true();
      apply_constraints();
      to_true();
      // nu_max: statistics of the CPU integrator only (-1 with libCEED)
      double nu = use_ceed ? -1.0 : vol->NuMax(), nug;
      MPI_Allreduce(&nu, &nug, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      double r = steady_residual(t);
      rel = r/r0;
      r_prev = r;
      if (myid == 0)
      {
         hist << step << " " << t << " " << r << " " << rel << " " << nits
              << " " << nug << "\n";
         hist.flush();
         if (print_every > 0 && step % print_every == 0)
         {
            cout << "step " << setw(5) << step << " t " << setw(10) << t
                 << " res " << setw(12) << r << " rel " << setw(12) << rel
                 << " newton " << nits << (newton.GetConverged() ? "" : "*")
                 << " nu_max " << nug << endl;
         }
      }
      if (!IsFinite(r)) { if (myid == 0) { cout << "residual not finite, stop" << endl; } break; }
      if (vis_every > 0 && step % vis_every == 0) { vis(step, t); }
      if (cs.steady && rel < steady_tol) { converged = true; break; }
   }
   if (myid == 0)
   {
      cout << "finished: steps " << step << " t " << t << " rel_res " << rel
           << " newton_total " << total_newton
           << (cs.steady ? (converged ? " (steady converged)" : " (steady NOT converged)") : "")
           << endl;
   }
   from_true();
   write_nodes(prefix + "_nodes.txt", t);

   // Consistent wall fluxes ([S] 5.3, library item L4): nodal reaction of the
   // released equations divided by the lumped boundary mass, with the wall
   // boundary integrals left out (marker value 2).
   bool have_wall = false;
   Array<int> wmark(nattr);
   wmark = 0;
   for (const BCSpec &b : cs.bcs) { if (b.wall) { wmark[b.attr-1] = 1; have_wall = true; } }
   if (have_wall)
   {
      BlockVector flux(toff);
      Array<Array<int>*> fm({&wmark, &wmark, &wmark});
      form.SetTimeAndStep(t, dt);
      form.SetInitialSolution(x);
      form.GetBoundaryFlux(zero, fm, flux);
      ParGridFunction f0(&fes_s), f1(&fes_v), f2(&fes_s);
      flux.SyncToBlocks();
      f0.SetFromTrueDofs(flux.GetBlock(0));
      f1.SetFromTrueDofs(flux.GetBlock(1));
      f2.SetFromTrueDofs(flux.GetBlock(2));
      f0.HostRead(); f1.HostRead(); f2.HostRead();
      // wall nodes
      Array<int> onwall(nd);
      onwall = 0;
      for (int be = 0; be < pmesh.GetNBE(); be++)
      {
         if (!wmark[pmesh.GetBdrAttribute(be)-1]) { continue; }
         Array<int> bd;
         fes_s.GetBdrElementDofs(be, bd);
         for (int i : bd) { onwall[i] = 1; }
      }
      vector<double> buf;
      for (int i = 0; i < nd; i++)
      {
         if (!onwall[i] || fes_s.GetLocalTDofNumber(i) < 0) { continue; }
         double Y[4] = { g0(i), g1(fes_v.DofToVDof(i, 0)), g1(fes_v.DofToVDof(i, 1)), g2(i) };
         ShkPrim<double> q;
         shk_prim(&P, Y, q);
         Vector xx = node_x(i);
         double v[7] = { xx[0], xx[1], q.p, f0(i), f1(fes_v.DofToVDof(i, 0)),
                         f1(fes_v.DofToVDof(i, 1)), f2(i)
                       };
         buf.insert(buf.end(), v, v + 7);
      }
      int n = (int) buf.size();
      vector<int> cnt(Mpi::WorldSize()), disp(Mpi::WorldSize());
      MPI_Gather(&n, 1, MPI_INT, cnt.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);
      vector<double> all;
      if (myid == 0)
      {
         int tot = 0;
         for (int r = 0; r < Mpi::WorldSize(); r++) { disp[r] = tot; tot += cnt[r]; }
         all.resize(tot);
      }
      MPI_Gatherv(buf.data(), n, MPI_DOUBLE, all.data(), cnt.data(), disp.data(),
                  MPI_DOUBLE, 0, MPI_COMM_WORLD);
      if (myid == 0)
      {
         ofstream f(prefix + "_wall.txt");
         f << "# x y p r_mass r_mom1 r_mom2 r_energy   (r = reaction/lumped mass;"
           << " traction = -r_mom, heat flux q.n = -r_energy)\n";
         f << "# rho_inf " << cs.rho_inf << " u_inf " << cs.u_inf << " p_inf "
           << cs.p_inf << "\n" << setprecision(12);
         for (size_t k = 0; k < all.size(); k += 7)
         {
            for (int j = 0; j < 7; j++) { f << all[k+j] << (j < 6 ? " " : "\n"); }
         }
      }
   }
   if (vis_every >= 0) { vis(step, t); }

   // Error against the exact solution (rho), normalized by the perturbation
   if (cs.exact)
   {
      double e2 = 0.0, n2 = 0.0, ea2 = 0.0, na2 = 0.0;
      for (int e = 0; e < pmesh.GetNE(); e++)
      {
         const FiniteElement *fe = fes_s.GetFE(e);
         ElementTransformation *T = pmesh.GetElementTransformation(e);
         const IntegrationRule &ir = IntRules.Get(fe->GetGeomType(), 7);
         Array<int> dofs;
         fes_s.GetElementDofs(e, dofs);
         Vector sh(fe->GetDof());
         for (int qi = 0; qi < ir.GetNPoints(); qi++)
         {
            const IntegrationPoint &ip = ir.IntPoint(qi);
            T->SetIntPoint(&ip);
            fe->CalcShape(ip, sh);
            double Y[4] = {0, 0, 0, 0};
            for (int a = 0; a < sh.Size(); a++)
            {
               int i = dofs[a];
               Y[0] += sh[a]*g0(i); Y[1] += sh[a]*g1(fes_v.DofToVDof(i, 0));
               Y[2] += sh[a]*g1(fes_v.DofToVDof(i, 1)); Y[3] += sh[a]*g2(i);
            }
            ShkPrim<double> q;
            shk_prim(&P, Y, q);
            Vector xx(2);
            T->Transform(ip, xx);
            double qe[5], q0[5];
            cs.exact(xx, t, qe);
            cs.exact(xx, -1e9, q0); // rest state
            const double w = ip.weight*T->Weight();
            e2 += w*(q.rho - qe[0])*(q.rho - qe[0]);
            n2 += w*(qe[0] - q0[0])*(qe[0] - q0[0]);
            // [S] Fig. 4.3.9 measure: |V^h - V|_A0 / |V|_A0, with
            // e.A0 e ~ (V^h - V).(U^h - U) and A0 V = d/de U(V + e V)
            ShkPrim<double> qx;
            qx.rho = qe[0]; qx.u[0] = qe[1]; qx.u[1] = qe[2]; qx.T = qe[3]; qx.p = qe[4];
            double Vh[4], Vx[4], Uh[4], Ux[4];
            shk_V(&P, q, Vh); shk_V(&P, qx, Vx); shk_U(&P, q, Uh); shk_U(&P, qx, Ux);
            shk_dual<double> Vd[4], Ud[4];
            for (int c = 0; c < 4; c++) { Vd[c] = shk_mk<double>(Vx[c], Vx[c]); }
            ShkPrim<shk_dual<double>> qd;
            shk_prim_from_V(&P, Vd, qd);
            shk_U(&P, qd, Ud);
            for (int c = 0; c < 4; c++)
            {
               ea2 += w*(Vh[c] - Vx[c])*(Uh[c] - Ux[c]);
               na2 += w*Vx[c]*Ud[c].d;
            }
         }
      }
      double loc[4] = { e2, n2, ea2, na2 }, glob[4];
      MPI_Allreduce(loc, glob, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      if (myid == 0)
      {
         cout << "normalized L2 error of rho: " << setprecision(8)
              << sqrt(glob[0]/glob[1]) << endl;
         cout << "relative A0~-norm error of V: " << sqrt(fabs(glob[2])/glob[3]) << endl;
      }
   }
   if (check_tol > 0.0 && !(IsFinite(rel) && rel < check_tol))
   {
      if (myid == 0) { cout << "CHECK FAILED: rel_res " << rel << " >= " << check_tol << endl; }
      return 1;
   }
   return 0;
}
