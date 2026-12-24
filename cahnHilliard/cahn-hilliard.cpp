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
//         --------------------------------------------------------
//         Cahn-Hilliard: reproduction of Gomez, Calo, Bazilevs, Hughes,
//         "Isogeometric analysis of the Cahn-Hilliard phase-field model",
//         CMAME 197 (2008) 4333-4352.
//         --------------------------------------------------------
//
// Dimensionless Cahn-Hilliard equation with degenerate mobility and
// logarithmic free energy, eqs. (9)-(12), primal H^2 weak form (14), periodic
// C^{p-1} B-splines on (0,L)^d, generalized-alpha (rho_inf = 0.5) with the
// adaptive time step of Algorithm 1 (backward-Euler error estimate).
//
// The physics is in qf_cahn_hilliard.h (pointwise), the integrator in
// integrator.cpp, the moments and energy in monitor.cpp.
//
// Sample runs (see the run scripts run_ch*.sh for the paper cases):
//   mpirun -np 4 cahn-hilliard -n 32 -a 3000 -cb 0.63 -tf 1e-5
//   mpirun -np 4 cahn-hilliard -n 16 -a 300 -fixed -dt 1e-6 -ms 20
//   mpirun -np 2 cahn-hilliard -n 8 -a 300 -check-jac
// libCEED path (residual and Jacobian action of the integrator through
// libCEED, matrix-free Jacobian, no preconditioner):
//   mpirun -np 2 cahn-hilliard -n 16 -a 300 -ms 10 -dev ceed-cpu -ceed -pc 0
//   cahn-hilliard -n 16 -a 300 -ms 10 -dev ceed-cuda:/gpu/cuda/ref -ceed -pc 0
//   mpirun -np 2 cahn-hilliard -n 8 -a 300 -dev ceed-cpu -check-ceed

#include "mfem.hpp"
#include "integrator.hpp"
#include "monitor.hpp"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <random>
#include <sstream>
#include <memory>
#include <cmath>
#include <cstring>
#include <limits>

using namespace std;
using namespace mfem;
using namespace mfem::cahnhilliard;

// Single-patch unit square and cube, order 1 geometry (affine).
static const char *square_mesh =
   "MFEM NURBS mesh v1.0\n"
   "dimension\n2\n"
   "elements\n1\n1 3 0 1 2 3\n"
   "boundary\n4\n1 1 0 1\n2 1 2 3\n3 1 3 0\n4 1 1 2\n"
   "edges\n4\n0 0 1\n0 3 2\n1 0 3\n1 1 2\n"
   "vertices\n4\n"
   "knotvectors\n2\n1 2 0 0 1 1\n1 2 0 0 1 1\n"
   "weights\n1\n1\n1\n1\n"
   "FiniteElementSpace\nFiniteElementCollection: NURBS1\nVDim: 2\nOrdering: 1\n"
   "0 0\n1 0\n1 1\n0 1\n";

static const char *cube_mesh =
   "MFEM NURBS mesh v1.0\n"
   "dimension\n3\n"
   "elements\n1\n1 5 0 1 2 3 4 5 6 7\n"
   "boundary\n6\n1 3 3 2 1 0\n2 3 4 5 6 7\n3 3 0 1 5 4\n4 3 1 2 6 5\n"
   "5 3 2 3 7 6\n6 3 3 0 4 7\n"
   "edges\n12\n0 0 1\n0 3 2\n0 4 5\n0 7 6\n1 0 3\n1 1 2\n1 4 7\n1 5 6\n"
   "2 0 4\n2 1 5\n2 2 6\n2 3 7\n"
   "vertices\n8\n"
   "knotvectors\n3\n1 2 0 0 1 1\n1 2 0 0 1 1\n1 2 0 0 1 1\n"
   "weights\n1\n1\n1\n1\n1\n1\n1\n1\n"
   "FiniteElementSpace\nFiniteElementCollection: NURBS1\nVDim: 3\nOrdering: 1\n"
   "0 0 0\n1 0 0\n1 1 0\n0 1 0\n0 0 1\n1 0 1\n1 1 1\n0 1 1\n";

/// Box (0,L)^dim with N uniform elements per direction (single patch).
static Mesh *MakeBox(int dim, int N, real_t L)
{
   istringstream in(dim == 2 ? square_mesh : cube_mesh);
   Mesh *mesh = new Mesh(in, 1, 1);
   *mesh->GetNodes() *= L;
   if (N > 1) { mesh->NURBSUniformRefinement(N); }
   return mesh;
}

/// Periodic master/slave boundary pairs of the boxes above.
static void PeriodicPairs(int dim, Array<int> &master, Array<int> &slave)
{
   if (dim == 2) { master = Array<int>({1, 3}); slave = Array<int>({2, 4}); }
   else { master = Array<int>({1, 3, 6}); slave = Array<int>({2, 5, 4}); }
}

/** Preconditioner wrapper that stops overflow from reaching GMRES. If the
    global sum of squares of the input or the output of the wrapped
    preconditioner is not finite, the output is set to zero and the flag `bad`
    is raised (sticky until reset). GMRES then ends (beta = 0, or a zero Krylov
    direction), and CountingNewton stops the Newton solve as not converged.
    Without this a BoomerAMG overflow on a nearly divergent Newton iterate
    aborts the run in GMRES (MFEM_VERIFY(IsFinite(beta))). */
class GuardedSolver : public Solver
{
   Solver &s;
   MPI_Comm comm;
public:
   mutable bool bad = false;
   mutable int hits = 0;
   GuardedSolver(Solver &s_, MPI_Comm comm_) : Solver(0, false), s(s_), comm(comm_) {}
   void SetOperator(const Operator &op) override
   {
      height = op.Height(); width = op.Width();
      if (!bad) { s.SetOperator(op); }
   }
   void Mult(const Vector &b, Vector &x) const override
   {
      // Global sums of squares of input and output, as in GMRES's Norm():
      // entries can be finite while the sum overflows.
      // (Collective decisions only: BoomerAMG is collective.)
      double ss = bad ? 0.0 : b*b, gss_in = 0.0, gss_out = 0.0;
      MPI_Allreduce(&ss, &gss_in, 1, MPI_DOUBLE, MPI_SUM, comm);
      if (!bad && IsFinite(gss_in))
      {
         s.Mult(b, x);
         ss = x*x;
         MPI_Allreduce(&ss, &gss_out, 1, MPI_DOUBLE, MPI_SUM, comm);
      }
      if (bad || !IsFinite(gss_in) || !IsFinite(gss_out))
      {
         if (!bad) { hits++; }
         bad = true;
         x = 0.0;
      }
   }
};

/// Newton solver that accumulates iteration statistics.
class CountingNewton : public NewtonSolver
{
public:
   mutable int calls = 0, its = 0, fails = 0, diverged = 0;
   real_t div_factor = 1e4;   ///< stop if ||r|| > div_factor*||r_0|| (0: never)
   GuardedSolver *guard = nullptr;   ///< preconditioner overflow flag
   CountingNewton(MPI_Comm comm) : NewtonSolver(comm) {}
   /** Called after each linear solve, before the update: stop (as not
       converged) a solve whose residual or correction is not finite, or whose
       residual has grown by more than div_factor. Such a solve would fail
       anyway; without this check it overflows and aborts GMRES. */
   real_t ComputeScalingFactor(const Vector &x, const Vector &b) const override
   {
      const real_t nr = Norm(r), nc = Norm(c);
      if ((guard && guard->bad) || !IsFinite(nr) || !IsFinite(nc) ||
          (div_factor > 0.0 && nr > div_factor*GetInitialNorm()))
      {
         diverged++;
         return 0.0;
      }
      return 1.0;
   }
   void Mult(const Vector &b, Vector &x) const override
   {
      if (guard) { guard->bad = false; }
      NewtonSolver::Mult(b, x);
      calls++;
      its += GetNumIterations();
      if (!GetConverged()) { fails++; }
   }
};

/// GMRES that accumulates its iteration count into a counter.
class CountingGMRES : public GMRESSolver
{
public:
   mutable int its = 0, fails = 0;
   const GuardedSolver *guard = nullptr;
   CountingGMRES(MPI_Comm comm) : GMRESSolver(comm) {}
   void Mult(const Vector &b, Vector &x) const override
   {
      if (guard && guard->bad) { x = 0.0; fails++; return; }
      GMRESSolver::Mult(b, x);
      if (guard && guard->bad) { x = 0.0; }
      its += GetNumIterations();
      if (!GetConverged()) { fails++; }
   }
};

/** Write c at all knots (corner vertices of the elements) on rank 0:
    "i j [k] x y [z] c". Used for cutlines (Fig. 8, 9) and the topology. */
static void WriteKnotValues(const ParGridFunction &c, int N, real_t L,
                            const string &file, real_t time)
{
   ParFiniteElementSpace *fes = c.ParFESpace();
   ParMesh *pmesh = fes->GetParMesh();
   const int dim = pmesh->Dimension();
   vector<double> loc;   // (flat index, value)
   Vector x;
   const int nc = (dim == 2) ? 4 : 8;
   for (int e = 0; e < pmesh->GetNE(); e++)
   {
      ElementTransformation *Tr = pmesh->GetElementTransformation(e);
      for (int v = 0; v < nc; v++)
      {
         IntegrationPoint ip;
         ip.Set3(v & 1 ? 1.0 : 0.0, v & 2 ? 1.0 : 0.0, v & 4 ? 1.0 : 0.0);
         Tr->SetIntPoint(&ip);
         Tr->Transform(ip, x);
         long idx = 0;
         for (int d = dim - 1; d >= 0; d--)
         {
            idx = idx*(N + 1) + lround(x(d)/L*N);
         }
         loc.push_back(double(idx));
         loc.push_back(c.GetValue(*Tr, ip));
      }
   }
   MPI_Comm comm = fes->GetComm();
   int nloc = int(loc.size()), np, rank;
   MPI_Comm_size(comm, &np);
   MPI_Comm_rank(comm, &rank);
   vector<int> counts(np), displs(np);
   MPI_Gather(&nloc, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);
   int tot = 0;
   if (rank == 0) { for (int r = 0; r < np; r++) { displs[r] = tot; tot += counts[r]; } }
   vector<double> all(rank == 0 ? tot : 0);
   MPI_Gatherv(loc.data(), nloc, MPI_DOUBLE, all.data(), counts.data(),
               displs.data(), MPI_DOUBLE, 0, comm);
   if (rank != 0) { return; }
   long nk = 1;
   for (int d = 0; d < dim; d++) { nk *= (N + 1); }
   vector<double> val(nk, NAN);
   for (int i = 0; i < tot; i += 2) { val[long(all[i])] = all[i + 1]; }
   ofstream out(file);
   out << setprecision(12);
   out << "# knot values, N = " << N << ", L = " << L << ", t = " << time
       << "\n";
   for (long i = 0; i < nk; i++)
   {
      long r = i;
      int ijk[3] = {0, 0, 0};
      for (int d = 0; d < dim; d++) { ijk[d] = int(r % (N + 1)); r /= (N + 1); }
      for (int d = 0; d < dim; d++) { out << ijk[d] << " "; }
      for (int d = 0; d < dim; d++) { out << ijk[d]*L/N << " "; }
      out << val[i] << "\n";
   }
}

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();
   const int myid = Mpi::WorldRank();
   const bool root = (myid == 0);

   // Model and test case
   int dim = 2;
   real_t alpha = 3000.0;
   real_t s_lambda = 0.0;     // > 0: lambda = s h^2 (mesh-dependent alpha)
   int s_N = 0;               // > 0: use h = L/s_N in lambda = s h^2
   real_t theta = 1.5;
   real_t cbar = 0.63;
   real_t amp = 0.05;
   int seed = 1;
   real_t L = 1.0;
   // Discretization
   int N = 32;
   int Nc = 0;                // coarse mesh of the initial condition (0: N)
   int order = 2;
   int nq = 0;                // Gauss points per direction (0: order + 1)
   // Time integration
   bool adaptive = true;
   real_t rho_inf = 0.5;
   real_t tol = 1e-3;
   real_t rho_s = 0.9;
   real_t dt = 1e-9;
   real_t tf = 1e100;
   int max_steps = 1000000;
   bool consistent_start = true;
   // Solvers
   real_t newton_rtol = 1e-4;
   real_t newton_atol = 0.0;
   int newton_maxit = 20;
   real_t newton_div = 1e4;
   real_t lin_rtol = 1e-6;
   int lin_maxit = 1000;
   int kdim = 200;
   int prec = 1;              // 0: none, 1: BoomerAMG, 2: Jacobi
   int print_level = 0;
   int adt_print_level = 0;
   // Output
   const char *out_dir = "ch_out";
   int snaps_per_decade = 4;
   bool paraview = true;
   bool check_jac = false;
   bool shape_cache = true;
   bool reject_nonconv = true;
   real_t max_wall = 0.0;     // > 0: stop after this many seconds
   // Device and libCEED (the defaults keep the CPU path)
   const char *device_config = "cpu";
   bool use_ceed = false;
   bool check_ceed = false;

   OptionsParser args(argc, argv);
   args.AddOption(&dim, "-d", "--dim", "Space dimension (2 or 3).");
   args.AddOption(&alpha, "-a", "--alpha", "Sharpness alpha = L0^2/(3 lambda).");
   args.AddOption(&s_lambda, "-s", "--s-lambda",
                  "If > 0: lambda = s h^2, alpha = 1/(3 s h^2) (eq. (32)).");
   args.AddOption(&s_N, "-sN", "--s-N",
                  "With -s: h = L/sN instead of the mesh size (fixed lambda).");
   args.AddOption(&theta, "-th", "--theta", "Temperature ratio theta.");
   args.AddOption(&cbar, "-cb", "--cbar", "Volume fraction (mean of c0).");
   args.AddOption(&amp, "-L", "--amplitude",
                  "Random perturbation is uniform in [-L, L].");
   args.AddOption(&seed, "-seed", "--seed", "Seed of the mt19937_64 PRNG.");
   args.AddOption(&L, "-dl", "--domain-length", "Domain (0,dl)^d.");
   args.AddOption(&N, "-n", "--elements", "Elements per direction.");
   args.AddOption(&Nc, "-nc", "--coarse-elements",
                  "Elements per direction of the mesh on which the initial "
                  "condition is generated (0: N). N must be a multiple.");
   args.AddOption(&order, "-o", "--order", "B-spline degree (C^{p-1}).");
   args.AddOption(&nq, "-nq", "--quad-points",
                  "Gauss points per direction (0: order + 1).");
   args.AddOption(&adaptive, "-adt", "--adaptive", "-fixed", "--fixed-dt",
                  "Adaptive dt (Algorithm 1) or fixed dt.");
   args.AddOption(&rho_inf, "-ri", "--rho-inf", "Generalized-alpha rho_inf.");
   args.AddOption(&tol, "-tol", "--tolerance", "Algorithm 1 tolerance.");
   args.AddOption(&rho_s, "-rs", "--rho-s", "Algorithm 1 safety factor.");
   args.AddOption(&dt, "-dt", "--time-step", "(Initial) time step.");
   args.AddOption(&tf, "-tf", "--t-final", "Final time.");
   args.AddOption(&max_steps, "-ms", "--max-steps", "Maximum accepted steps.");
   args.AddOption(&consistent_start, "-cs", "--consistent-start", "-zs",
                  "--zero-start", "Initial rate: consistent (L1) or zero.");
   args.AddOption(&newton_rtol, "-nt", "--newton-tol", "Newton rel. tolerance.");
   args.AddOption(&newton_atol, "-nat", "--newton-abs-tol",
                  "Newton abs. tolerance.");
   args.AddOption(&newton_maxit, "-ni", "--newton-maxit", "Newton max its.");
   args.AddOption(&newton_div, "-ndiv", "--newton-divergence",
                  "Stop a Newton solve when ||r|| > ndiv ||r_0|| (0: never).");
   args.AddOption(&lin_rtol, "-lt", "--linear-tol", "GMRES rel. tolerance.");
   args.AddOption(&lin_maxit, "-li", "--linear-maxit", "GMRES max its.");
   args.AddOption(&kdim, "-kd", "--krylov-dim", "GMRES restart.");
   args.AddOption(&prec, "-pc", "--preconditioner",
                  "0: none, 1: BoomerAMG, 2: Jacobi.");
   args.AddOption(&print_level, "-pl", "--print-level", "Solver print level.");
   args.AddOption(&adt_print_level, "-apl", "--adaptive-print-level",
                  "Print level of the adaptive dt driver (1: every attempt).");
   args.AddOption(&out_dir, "-out", "--output", "Output directory/prefix.");
   args.AddOption(&snaps_per_decade, "-spd", "--snaps-per-decade",
                  "ParaView snapshots per decade of t (0: none).");
   args.AddOption(&paraview, "-pv", "--paraview", "-no-pv", "--no-paraview",
                  "ParaView output.");
   args.AddOption(&check_jac, "-check-jac", "--check-jacobian", "-no-check-jac",
                  "--no-check-jacobian",
                  "Finite-difference check of the Jacobian, then exit.");
   args.AddOption(&shape_cache, "-cache", "--shape-cache", "-no-cache",
                  "--no-shape-cache",
                  "Cache the shape data per element (same results, faster).");
   args.AddOption(&reject_nonconv, "-rnf", "--reject-nonconverged", "-no-rnf",
                  "--no-reject-nonconverged",
                  "Reject an adaptive attempt with a non-converged Newton solve.");
   args.AddOption(&max_wall, "-wall", "--max-wall",
                  "Stop after this many seconds of wall time (0: no limit).");
   args.AddOption(&device_config, "-dev", "--device",
                  "Device configuration string, e.g. cpu, ceed-cpu "
                  "(libCEED /cpu/self) or ceed-cuda[:/gpu/cuda/{ref,shared,"
                  "gen}] (see Device::Configure()).");
   args.AddOption(&use_ceed, "-ceed", "--libceed", "-no-ceed", "--no-libceed",
                  "Evaluate the residual and the Jacobian action of the "
                  "integrator with libCEED (needs a ceed device and -pc 0).");
   args.AddOption(&check_ceed, "-check-ceed", "--check-ceed",
                  "-no-check-ceed", "--no-check-ceed",
                  "Compare the libCEED residual and Jacobian action with the "
                  "CPU integrator at the initial condition, then exit (needs "
                  "a ceed device).");
   args.ParseCheck();
   Device device(device_config);
   if (root && strcmp(device_config, "cpu") != 0) { device.Print(); }
   if (use_ceed || check_ceed)
   {
      MFEM_VERIFY(DeviceCanUseCeed(), "-ceed and -check-ceed need a ceed "
                  "device (-dev ceed-cpu or ceed-cuda)");
   }
   if (use_ceed)
   {
      MFEM_VERIFY(prec == 0, "-ceed needs -pc 0 (the libCEED Jacobian is "
                  "matrix-free)");
   }

   if (Nc <= 0) { Nc = N; }
   MFEM_VERIFY(dim == 2 || dim == 3, "dim must be 2 or 3");
   MFEM_VERIFY(N % Nc == 0, "N must be a multiple of the coarse N");
   if (s_lambda > 0.0)
   {
      const real_t h = L/(s_N > 0 ? s_N : N);
      alpha = 1.0/(3.0*s_lambda*h*h);   // L0 = 1
   }
   if (root)
   {
      mfem::out << "Cahn-Hilliard: dim " << dim << ", alpha " << alpha
                << ", theta " << theta << ", cbar " << cbar << ", L " << amp
                << ", seed " << seed << " (mt19937_64), domain (0," << L
                << ")^" << dim << "\n  mesh " << N << "^" << dim << ", p "
                << order << " C^" << order - 1 << " periodic, IC on " << Nc
                << "^" << dim << ", Gauss " << (nq > 0 ? nq : order + 1)
                << "/dir\n  time: " << (adaptive ? "adaptive" : "fixed")
                << " generalized-alpha rho_inf " << rho_inf << ", dt0 " << dt
                << ", tol " << tol << ", rho_s " << rho_s << ", start: "
                << (consistent_start ? "consistent" : "zero")
                << "\n  integrator: " << (use_ceed ? "libCEED" : "CPU")
                << ", device " << device_config << ", preconditioner "
                << (prec == 0 ? "none" : prec == 1 ? "BoomerAMG" : "Jacobi")
                << endl;
   }

   // 1. Meshes and spaces. Coarse (serial) space for the initial condition,
   //    fine parallel space for the computation; both C^{p-1} periodic.
   Array<int> master, slave;
   PeriodicPairs(dim, master, slave);

   unique_ptr<Mesh> cmesh(MakeBox(dim, Nc, L));
   NURBSFECollection cfec(order);
   NURBSExtension *cext = new NURBSExtension(cmesh->NURBSExt(), order);
   cext->ConnectBoundaries(master, slave, true);
   FiniteElementSpace cfes(cmesh.get(), cext, &cfec);

   unique_ptr<Mesh> smesh(MakeBox(dim, N, L));
   ParMesh pmesh(MPI_COMM_WORLD, *smesh);
   smesh.reset();
   NURBSFECollection fec(order);
   NURBSExtension *fext = new NURBSExtension(pmesh.NURBSExt(), order);
   fext->ConnectBoundaries(master, slave, true);
   ParFiniteElementSpace fes(&pmesh, fext, &fec);
   const HYPRE_BigInt ndofs = fes.GlobalTrueVSize();
   if (root) { mfem::out << "  unknowns: " << ndofs << endl; }

   // 2. Initial condition (30): control variables of the coarse space are
   //    cbar + r, r uniform in [-L,L]; exact transfer by knot insertion.
   GridFunction cc(&cfes);
   {
      std::mt19937_64 gen(seed);
      std::uniform_real_distribution<double> uni(-amp, amp);
      for (int i = 0; i < cc.Size(); i++) { cc(i) = cbar + uni(gen); }
   }
   ParGridFunction c(&fes);
   fes.GetNURBSext()->KnotInsertionTransfer(*cext, cc, c);
   Vector X(fes.GetTrueVSize());
   c.GetTrueDofs(X);
   c.SetFromTrueDofs(X);

   // 3. Form, solvers, time integrator
   auto *integ = new CahnHilliardIntegrator(alpha, theta, dim, nq);
   integ->SetCache(shape_cache);
   ParTimeDepNonlinearForm form(&fes);
   form.AddTimeDepDomainIntegrator(integ);
   if (use_ceed) { form.UseCeed(); }

   if (check_ceed)
   {
      // libCEED vs CPU integrator: residual and Jacobian action at the IC,
      // random rates and directions, for several dt
      auto *cinteg = new CahnHilliardIntegrator(alpha, theta, dim, nq);
      ParTimeDepNonlinearForm cform(&fes);
      cform.AddTimeDepDomainIntegrator(cinteg);
      form.UseCeed();
      int fails = 0;
      auto rel = [&](const Vector &a, const Vector &b)
      {
         Vector d(a);
         d -= b;
         return sqrt(InnerProduct(MPI_COMM_WORLD, d, d)/
                     InnerProduct(MPI_COMM_WORLD, a, a));
      };
      for (real_t dtc : {0.0, 1e-6, 1e-3, 1.0})
      {
         Vector k(X.Size()), v(X.Size()), r1(X.Size()), r2(X.Size());
         k.Randomize(seed + 1); k -= 0.5; k *= 10.0;
         v.Randomize(seed + 2); v -= 0.5;
         for (ParTimeDepNonlinearForm *f : {&form, &cform})
         {
            f->SetTimeAndStep(0.0, dtc);
            f->SetInitialSolution(X);
         }
         cform.Mult(k, r1);
         form.Mult(k, r2);
         const real_t er = rel(r1, r2);
         cform.GetGradient(k).Mult(v, r1);
         form.GetGradient(k).Mult(v, r2);
         const real_t ej = rel(r1, r2);
         if (root)
         {
            mfem::out << "libCEED vs CPU, dt = " << dtc
                      << ": residual rel. diff " << er
                      << ", Jacobian action rel. diff " << ej << endl;
         }
         if (!(er < 1e-12 && ej < 1e-12)) { fails++; }
      }
      if (root) { mfem::out << (fails ? "FAILED" : "PASSED") << endl; }
      return fails ? 1 : 0;
   }

   unique_ptr<Solver> pc;
   if (prec == 1)
   {
      auto *amg = new HypreBoomerAMG();
      amg->SetPrintLevel(0);
      pc.reset(amg);
   }
   else if (prec == 2)
   {
      {
         auto *jac = new HypreSmoother();
         jac->SetType(HypreSmoother::Jacobi);
         pc.reset(jac);
      }
   }
   CountingGMRES gmres(MPI_COMM_WORLD);
   gmres.iterative_mode = false;
   gmres.SetRelTol(lin_rtol);
   gmres.SetAbsTol(0.0);
   gmres.SetMaxIter(lin_maxit);
   gmres.SetKDim(kdim);
   gmres.SetPrintLevel(print_level > 1 ? 1 : -1);
   unique_ptr<GuardedSolver> gpc;
   if (pc)
   {
      gpc.reset(new GuardedSolver(*pc, MPI_COMM_WORLD));
      gmres.SetPreconditioner(*gpc);
      gmres.guard = gpc.get();
   }

   CountingNewton newton(MPI_COMM_WORLD);
   newton.iterative_mode = true;
   newton.SetRelTol(newton_rtol);
   newton.SetAbsTol(newton_atol);
   newton.SetMaxIter(newton_maxit);
   newton.SetPrintLevel(print_level > 0 ? 1 : -1);
   newton.SetSolver(gmres);
   newton.div_factor = newton_div;
   newton.guard = gpc.get();

   Evolution evo(form, newton);
   evo.SetConsistentStart(consistent_start);

   if (check_jac)
   {
      // Finite-difference check of the assembled Jacobian (w.r.t. the rate)
      // at the initial condition, random rate k and direction v.
      int fails = 0;
      for (real_t dtc : {1e-6, 1e-3, 1.0})
      {
         form.SetTimeAndStep(0.0, dtc);
         form.SetInitialSolution(X);
         Vector k(X.Size()), v(X.Size()), r1(X.Size()), r2(X.Size()),
                Jv(X.Size());
         k.Randomize(seed + 1); k -= 0.5; k *= 10.0;
         v.Randomize(seed + 2); v -= 0.5;
         Operator &J = form.GetGradient(k);
         J.Mult(v, Jv);
         if (root)
         {
            mfem::out << "Jacobian FD check, dt = " << dtc << endl;
         }
         real_t prev = 0.0, best = 1e300;
         for (real_t eps : {1e-2, 1e-3, 1e-4, 1e-5, 1e-6})
         {
            Vector kp(k), km(k);
            kp.Add(eps, v); km.Add(-eps, v);
            form.Mult(kp, r1);
            form.Mult(km, r2);
            r1 -= r2; r1 /= 2*eps;
            r1 -= Jv;
            const real_t err = sqrt(InnerProduct(MPI_COMM_WORLD, r1, r1))/
                               sqrt(InnerProduct(MPI_COMM_WORLD, Jv, Jv));
            if (root)
            {
               mfem::out << "  eps " << eps << "  |FD - Jv|/|Jv| = " << err;
               if (prev > 0) { mfem::out << "  ratio " << prev/err; }
               mfem::out << endl;
            }
            prev = err;
            best = std::min(best, err);
         }
         // central differences: O(eps^2) until round-off dominates
         if (!(best < 1e-7)) { fails++; }
      }
      if (root) { mfem::out << (fails ? "FAILED" : "PASSED") << endl; }
      return fails ? 1 : 0;
   }

   long norm_calls = 0;
   int fails_seen = 0, accepted_with_fail = 0;
   bool attempt_failed = false;
   real_t last_xnorm = 0.0;
   unique_ptr<ODESolver> ode;
   AdaptiveGeneralizedAlphaSolver *aode = nullptr;
   if (adaptive)
   {
      aode = new AdaptiveGeneralizedAlphaSolver(rho_inf, tol, rho_s);
      aode->SetComm(MPI_COMM_WORLD);
      aode->SetPrintLevel(adt_print_level);
      // Same norm as the default (global l2), plus bookkeeping: the first
      // norm call of an attempt comes after both of its Newton solves, so
      // it records whether one of them did not converge.
      // The second call (the difference x_BE - x_alpha) is floored at
      // machine precision times the norm of x_alpha: an exact zero (Delta t
      // below round-off of x) would make the driver keep Delta t forever.
      aode->SetNorm([&](const Vector &v)
      {
         const real_t nrm = sqrt(InnerProduct(MPI_COMM_WORLD, v, v));
         if (norm_calls++ % 2 == 0)
         {
            attempt_failed = (newton.fails > fails_seen);
            fails_seen = newton.fails;
            last_xnorm = nrm;
            return nrm;
         }
         // An attempt with a non-converged Newton solve is rejected: e is
         // set to 4 tol, so Algorithm 1 retries with 0.9 (1/4)^(1/2) dt.
         if (reject_nonconv && attempt_failed)
         {
            return std::max(nrm, 4.0*tol*last_xnorm);
         }
         return std::max(nrm, std::numeric_limits<real_t>::epsilon()*last_xnorm);
      });
      ode.reset(aode);
   }
   else
   {
      ode.reset(new GeneralizedAlphaSolver(rho_inf));
   }
   ode->Init(evo);

   // 4. Output
   Monitor monitor(c, integ->GetParams(), cbar, nq);
   const string prefix = out_dir;
   monitor.Open(prefix + "_stats.dat");
   unique_ptr<ParaViewDataCollection> pv;
   if (paraview)
   {
      pv.reset(new ParaViewDataCollection(prefix + "_pv", &pmesh));
      pv->SetLevelsOfDetail(order);
      pv->SetHighOrderOutput(true);
      pv->SetDataFormat(VTKFormat::BINARY);
      pv->RegisterField("c", &c);
   }
   int cycle = 0;
   auto save = [&](real_t t)
   {
      if (dim == 2)   // knot values for snapshot images (cheap in 2D)
      {
         ostringstream f;
         f << prefix << "_knots_" << setfill('0') << setw(4) << cycle << ".dat";
         WriteKnotValues(c, N, L, f.str(), t);
      }
      cycle++;
      if (!pv) { return; }
      pv->SetCycle(cycle - 1);
      pv->SetTime(t);
      pv->Save();
   };

   real_t t = 0.0;
   Stats st = monitor.Compute();
   monitor.Write(0, t, 0.0, st, 0, 0, 0, 0);
   save(t);
   if (root)
   {
      mfem::out << "step 0: M2 " << st.M[0] << ", E " << st.E << ", mass "
                << st.mass << ", c in [" << st.cmin << ", " << st.cmax << "]"
                << endl;
   }
   // Snapshots at t = 10^(j/snaps_per_decade)
   real_t next_snap_exp = -12.0;
   auto next_snap = [&]() { return pow(10.0, next_snap_exp); };
   if (snaps_per_decade > 0)
   {
      while (next_snap() <= t) { next_snap_exp += 1.0/snaps_per_decade; }
   }

   tic_toc.Clear();
   tic_toc.Start();
   int step = 0;
   bool energy_increase = false;
   real_t E_prev = st.E;
   int n_increase = 0;
   StopWatch sw_step, sw_mon;
   real_t max_rel_increase = 0.0, t_max_increase = 0.0;
   bool t_stalled = false;
   while (t < tf && step < max_steps)
   {
      real_t dt_in = dt;
      const real_t t_old = t;
      sw_step.Start();
      ode->Step(X, t, dt);
      sw_step.Stop();
      if (t == t_old && !t_stalled && root)
      {
         mfem::out << "Warning: at step " << step + 1 << " the time step "
                   << (adaptive ? aode->GetLastStepSize() : dt_in)
                   << " is below the resolution of t = " << t
                   << "; t no longer advances (the solution still does)."
                   << endl;
      }
      if (t == t_old) { t_stalled = true; }
      if (adaptive && attempt_failed)
      {
         accepted_with_fail++;
         if (root)
         {
            mfem::out << "Warning: step " << step + 1 << " (t = " << t
                      << ") was accepted although a Newton solve did not "
                      "converge." << endl;
         }
      }
      step++;
      const real_t dt_taken = adaptive ? aode->GetLastStepSize() : dt_in;
      c.SetFromTrueDofs(X);
      sw_mon.Start();
      st = monitor.Compute();
      sw_mon.Stop();
      monitor.Write(step, t, dt_taken, st, newton.its, gmres.its,
                    adaptive ? aode->GetNumRejectedSteps() : 0, newton.fails);
      if (!std::isnan(st.E) && !std::isnan(E_prev) && st.E > E_prev)
      {
         n_increase++;
         energy_increase = true;
         const real_t inc = (st.E - E_prev)/fabs(E_prev);
         if (inc > max_rel_increase) { max_rel_increase = inc; t_max_increase = t; }
      }
      E_prev = st.E;
      if (root && (step % 100 == 0 || print_level > 0))
      {
         mfem::out << "step " << step << ": t " << t << ", dt " << dt_taken
                   << ", E " << st.E << ", M2 " << st.M[0] << ", newton "
                   << newton.its << " (" << newton.fails << " fails), gmres "
                   << gmres.its << ", rejected "
                   << (adaptive ? aode->GetNumRejectedSteps() : 0) << ", wall "
                   << tic_toc.RealTime() << " s" << endl;
      }
      if (snaps_per_decade > 0 && t >= next_snap())
      {
         save(t);
         while (next_snap() <= t) { next_snap_exp += 1.0/snaps_per_decade; }
      }
      if (max_wall > 0.0 && tic_toc.RealTime() > max_wall)
      {
         if (root) { mfem::out << "Wall-time limit reached." << endl; }
         break;
      }
      // Graceful stop: create the file <out>_STOP
      int stop = 0;
      if (root && step % 10 == 0) { stop = ifstream(prefix + "_STOP").good(); }
      MPI_Bcast(&stop, 1, MPI_INT, 0, MPI_COMM_WORLD);
      if (stop)
      {
         if (root) { mfem::out << "Stop file found." << endl; }
         break;
      }
   }
   save(t);
   WriteKnotValues(c, N, L, prefix + "_knots_final.dat", t);

   if (root)
   {
      mfem::out << "Done: " << step << " accepted steps";
      if (adaptive)
      {
         mfem::out << ", " << aode->GetNumRejectedSteps() << " rejected";
      }
      mfem::out << ", t = " << t << ", wall " << tic_toc.RealTime() << " s"
                << " (steps " << sw_step.RealTime() << " s, monitor "
                << sw_mon.RealTime() << " s)\n"
                << "  Newton: " << newton.calls << " solves, " << newton.its
                << " iterations, " << newton.fails << " not converged ("
                << newton.diverged << " stopped as diverging); GMRES: "
                << gmres.its << " iterations ("
                << (newton.its ? real_t(gmres.its)/newton.its : 0.0)
                << " per Newton it), " << gmres.fails << " not converged; "
                << "preconditioner overflow stops: " << (gpc ? gpc->hits : 0) << "\n"
                << "  accepted steps with a non-converged Newton solve: "
                << accepted_with_fail << "\n"
                << "  final: E " << st.E << ", M2 " << st.M[0] << ", M3 "
                << st.M[1] << ", M10 " << st.M[4] << ", mass " << st.mass
                << ", c in [" << st.cmin << ", " << st.cmax << "]\n"
                << "  energy increased in " << n_increase << " steps"
                << (energy_increase ? "" : " (monotone decay)");
      if (energy_increase)
      {
         mfem::out << ", max relative increase " << max_rel_increase
                   << " at t = " << t_max_increase;
      }
      mfem::out << endl;
   }
   return 0;
}
