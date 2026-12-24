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
//         kdvns: reproduction of Gomez, Hughes, Nogueira, Calo,
//         "Isogeometric analysis of the isothermal Navier-Stokes-Korteweg
//         equations", CMAME 199 (2010) 1828-1840.
//         --------------------------------------------------------
//
// Dimensionless isothermal NSK equations (34) in primitive variables
// {rho, u}, Galerkin weak form (19), periodic quadratic C^1 B-splines on the
// unit square/cube, generalized-alpha (rho_inf = 0.5) with the adaptive time
// step of Algorithm 1 of the Cahn-Hilliard paper. Mesh-scaled parameters
// Ca = h/L0 (38), Re = alpha/Ca (39), alpha = 2 (41), h = max V_i^{1/d} (43).
//
// The physics is in qf_kdvns.h (pointwise), the integrator in
// integrator.cpp, the free energy and extrema in monitor.cpp.
//
// Test cases (-ic): 1 three bubbles (44), 2 two bubbles (45), 3 three bubbles
// in 3D (48), 4 two bubbles in 3D (49).
//
// Sample runs (see the run scripts run_k*.sh for the paper cases):
//   mpirun -np 4 kdvns -ic 1 -n 32 -tf 1
//   mpirun -np 2 kdvns -ic 1 -n 8 -check-jac
// libCEED path (residual and Jacobian action of the integrator through
// libCEED, matrix-free Jacobian, no preconditioner):
//   mpirun -np 2 kdvns -ic 1 -n 16 -ms 10 -dev ceed-cpu -ceed -pc 0
//   kdvns -ic 1 -n 16 -ms 10 -dev ceed-cuda:/gpu/cuda/gen -ceed -pc 0
//   mpirun -np 2 kdvns -ic 1 -n 8 -dev ceed-cpu -check-ceed

#include "mfem.hpp"
#include "integrator.hpp"
#include "monitor.hpp"
#include "solvers.hpp"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <memory>
#include <cmath>
#include <cstring>
#include <limits>
#include <array>
#include <vector>

using namespace std;
using namespace mfem;
using namespace mfem::kdvns;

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

/// Box (0,1)^dim with N uniform elements per direction (single patch).
static Mesh *MakeBox(int dim, int N)
{
   istringstream in(dim == 2 ? square_mesh : cube_mesh);
   Mesh *mesh = new Mesh(in, 1, 1);
   if (N > 1) { mesh->NURBSUniformRefinement(N); }
   return mesh;
}

/// Periodic master/slave boundary pairs of the boxes above.
static void PeriodicPairs(int dim, Array<int> &master, Array<int> &slave)
{
   if (dim == 2) { master = Array<int>({1, 3}); slave = Array<int>({2, 4}); }
   else { master = Array<int>({1, 3, 6}); slave = Array<int>({2, 5, 4}); }
}

/** Initial density of the paper's examples: rho0 = base + 0.25 sum_i
    tanh((d_i - R_i)/(2 Ca)), eqs. (44), (45), (48), (49). d_i is the distance
    to the centre C_i; we take the distance to the nearest periodic image of
    C_i, which equals the Euclidean distance wherever the tanh is not
    saturated on the paper's meshes (see the report). */
struct BubbleIC
{
   int dim = 2;
   real_t base = 0.0, Ca = 0.0;
   vector<array<real_t, 3>> C;
   vector<real_t> R;

   real_t operator()(const Vector &x) const
   {
      real_t s = 0.0;
      for (size_t i = 0; i < C.size(); i++)
      {
         real_t d2 = 0.0;
         for (int k = 0; k < dim; k++)
         {
            real_t dx = x(k) - C[i][k];
            dx -= std::round(dx);   // nearest periodic image, period 1
            d2 += dx*dx;
         }
         s += tanh((sqrt(d2) - R[i])/(2.0*Ca));
      }
      return base + 0.25*s;
   }
};

static BubbleIC MakeIC(int ic, real_t Ca, int &dim)
{
   BubbleIC b;
   b.Ca = Ca;
   switch (ic)
   {
      case 1:   // (44), Section 5.1
         dim = 2; b.base = -0.15;
         b.C = {{0.75, 0.50, 0}, {0.25, 0.50, 0}, {0.40, 0.75, 0}};
         b.R = {0.10, 0.15, 0.08};
         break;
      case 2:   // (45), Section 5.2
         dim = 2; b.base = 0.10;
         b.C = {{0.40, 0.50, 0}, {0.78, 0.50, 0}};
         b.R = {0.25, 0.10};
         break;
      case 3:   // (48), Section 5.3
         dim = 3; b.base = -0.15;
         b.C = {{0.75, 0.50, 0.25}, {0.30, 0.50, 0.50}, {0.40, 0.75, 0.70}};
         b.R = {0.10, 0.20, 0.08};
         break;
      case 4:   // (49), Section 5.4
         dim = 3; b.base = 0.10;
         b.C = {{0.40, 0.50, 0.60}, {0.75, 0.50, 0.50}};
         b.R = {0.25, 0.10};
         break;
      default: MFEM_ABORT("unknown initial condition " << ic);
   }
   b.dim = dim;
   return b;
}

/** Write rho, u and p(rho) at all knots (corner vertices of the elements) on
    rank 0: "i j [k] x y [z] rho u_1 .. u_d p". Used for cutlines (Figs. 4, 5),
    the pressure inside/outside the bubbles and the circle fit (46)-(47). */
static void WriteKnotValues(const ParGridFunction &U, const KDParams &par,
                            int N, const string &file, real_t time)
{
   ParFiniteElementSpace *fes = U.ParFESpace();
   ParMesh *pmesh = fes->GetParMesh();
   const int dim = pmesh->Dimension(), nv = dim + 2;
   U.HostRead();   // device runs: the values are read on the host
   vector<double> loc;   // (flat index, values)
   Vector x, val;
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
         for (int d = dim - 1; d >= 0; d--) { idx = idx*(N + 1) + lround(x(d)*N); }
         U.GetVectorValue(*Tr, ip, val);
         loc.push_back(double(idx));
         for (int k = 0; k < dim + 1; k++) { loc.push_back(val(k)); }
         loc.push_back(kdvns_pressure(&par, val(0)));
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
   vector<double> vals(nk*nv, NAN);
   for (int i = 0; i < tot; i += nv + 1)
   {
      for (int k = 0; k < nv; k++) { vals[long(all[i])*nv + k] = all[i + 1 + k]; }
   }
   ofstream out(file);
   out << setprecision(12);
   out << "# knot values, N = " << N << ", t = " << time
       << ", columns: index, x, rho, u, p\n";
   for (long i = 0; i < nk; i++)
   {
      long r = i;
      int ijk[3] = {0, 0, 0};
      for (int d = 0; d < dim; d++) { ijk[d] = int(r % (N + 1)); r /= (N + 1); }
      for (int d = 0; d < dim; d++) { out << ijk[d] << " "; }
      for (int d = 0; d < dim; d++) { out << real_t(ijk[d])/N << " "; }
      for (int k = 0; k < nv; k++) { out << vals[i*nv + k] << (k + 1 < nv ? " " : ""); }
      out << "\n";
   }
}

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();
   const int myid = Mpi::WorldRank();
   const bool root = (myid == 0);

   // Model and test case
   int ic = 1;
   real_t theta = 0.85;
   real_t alpha = 2.0;        // Re = alpha/Ca (39), (41)
   int hN = 0;                // > 0: Ca, Re of a hN^d mesh (fixed parameters)
   real_t hfac = 1.0;         // h = hfac * max V^{1/d}; (43): 1, (42): 0.5
   real_t Ca_in = 0.0, Re_in = 0.0;   // > 0: override Ca, Re
   // Discretization
   int N = 64;
   int order = 2;
   int nq = 0;                // Gauss points per direction (0: order + 1)
   // Time integration
   bool adaptive = true;
   real_t rho_inf = 0.5;
   real_t tol = 1e-3;
   real_t rho_s = 0.9;
   real_t dt = 1e-4;
   real_t dt_max = 0.0;
   real_t tf = 1e3;
   int max_steps = 1000000;
   bool consistent_start = true;
   // Solvers
   real_t newton_rtol = 1e-4;
   real_t newton_floor = 1e-3;
   int newton_maxit = 20;
   real_t newton_div = 1e4;
   real_t lin_rtol = 1e-6;
   int lin_maxit = 1000;
   int kdim = 200;
   int prec = 5;              // 0 none, 1 AMG systems, 2 Jacobi, 3-6 block AMG
   int print_level = 0;
   int adt_print_level = 0;
   // Output
   const char *out_dir = "kd_out";
   int snaps_per_decade = 4;
   bool paraview = true;
   bool check_jac = false;
   bool shape_cache = true;
   bool reject_nonconv = true;
   real_t max_wall = 0.0;
   real_t ekin_stop = 0.0;    // > 0: stop when Ekin < ekin_stop and t > 1
   // Device and libCEED (the defaults keep the CPU path)
   const char *device_config = "cpu";
   bool use_ceed = false;
   bool check_ceed = false;

   OptionsParser args(argc, argv);
   args.AddOption(&ic, "-ic", "--initial-condition",
                  "1: (44) three bubbles 2D, 2: (45) two bubbles 2D, "
                  "3: (48) three bubbles 3D, 4: (49) two bubbles 3D.");
   args.AddOption(&theta, "-th", "--theta", "Temperature theta/theta_c.");
   args.AddOption(&alpha, "-al", "--alpha", "Re = alpha/Ca (39).");
   args.AddOption(&hN, "-hN", "--h-elements",
                  "If > 0: Ca and Re for h of a hN^d mesh (fixed parameters).");
   args.AddOption(&hfac, "-hf", "--h-factor",
                  "h = hf * max V^{1/d}: 1 for (43), 0.5 for (42).");
   args.AddOption(&Ca_in, "-Ca", "--capillarity", "Override Ca (> 0).");
   args.AddOption(&Re_in, "-Re", "--reynolds", "Override Re (> 0).");
   args.AddOption(&N, "-n", "--elements", "Elements per direction.");
   args.AddOption(&order, "-o", "--order", "B-spline degree (C^{p-1}).");
   args.AddOption(&nq, "-nq", "--quad-points",
                  "Gauss points per direction (0: order + 1).");
   args.AddOption(&adaptive, "-adt", "--adaptive", "-fixed", "--fixed-dt",
                  "Adaptive dt (Algorithm 1) or fixed dt.");
   args.AddOption(&rho_inf, "-ri", "--rho-inf", "Generalized-alpha rho_inf.");
   args.AddOption(&tol, "-tol", "--tolerance", "Algorithm 1 tolerance.");
   args.AddOption(&rho_s, "-rs", "--rho-s", "Algorithm 1 safety factor.");
   args.AddOption(&dt, "-dt", "--time-step", "(Initial) time step.");
   args.AddOption(&dt_max, "-dtmax", "--max-time-step",
                  "Upper bound of the adaptive time step (0: none).");
   args.AddOption(&tf, "-tf", "--t-final", "Final time.");
   args.AddOption(&max_steps, "-ms", "--max-steps", "Maximum accepted steps.");
   args.AddOption(&consistent_start, "-cs", "--consistent-start", "-zs",
                  "--zero-start", "Initial rate: consistent (L1) or zero.");
   args.AddOption(&newton_rtol, "-nt", "--newton-tol",
                  "Newton rel. tolerance, per equation (R^C, R^M).");
   args.AddOption(&newton_floor, "-nfl", "--newton-floor",
                  "Reference of a block with ~zero initial residual: "
                  "nfl*||R_0||.");
   args.AddOption(&newton_maxit, "-ni", "--newton-maxit", "Newton max its.");
   args.AddOption(&newton_div, "-ndiv", "--newton-divergence",
                  "Stop a Newton solve when ||r|| > ndiv ||r_0|| (0: never).");
   args.AddOption(&lin_rtol, "-lt", "--linear-tol", "GMRES rel. tolerance.");
   args.AddOption(&lin_maxit, "-li", "--linear-maxit", "GMRES max its.");
   args.AddOption(&kdim, "-kd", "--krylov-dim", "GMRES restart.");
   args.AddOption(&prec, "-pc", "--preconditioner",
                  "0: none, 1: BoomerAMG (systems), 2: Jacobi, "
                  "3: BoomerAMG per field (block diagonal), 4: same, block "
                  "lower Gauss-Seidel, 5: block upper GS, 6: symmetric GS.");
   args.AddOption(&print_level, "-pl", "--print-level", "Solver print level.");
   args.AddOption(&adt_print_level, "-apl", "--adaptive-print-level",
                  "Print level of the adaptive dt driver (1: every attempt).");
   args.AddOption(&out_dir, "-out", "--output", "Output prefix.");
   args.AddOption(&snaps_per_decade, "-spd", "--snaps-per-decade",
                  "Snapshots per decade of t (0: none).");
   args.AddOption(&paraview, "-pv", "--paraview", "-no-pv", "--no-paraview",
                  "ParaView output.");
   args.AddOption(&check_jac, "-check-jac", "--check-jacobian", "-no-check-jac",
                  "--no-check-jacobian",
                  "Finite-difference check of the Jacobian, then exit.");
   args.AddOption(&shape_cache, "-cache", "--shape-cache", "-no-cache",
                  "--no-shape-cache", "Cache the shape data per element.");
   args.AddOption(&reject_nonconv, "-rnf", "--reject-nonconverged", "-no-rnf",
                  "--no-reject-nonconverged",
                  "Reject an adaptive attempt with a non-converged Newton solve.");
   args.AddOption(&max_wall, "-wall", "--max-wall",
                  "Stop after this many seconds of wall time (0: no limit).");
   args.AddOption(&ekin_stop, "-ekin", "--ekin-stop",
                  "If > 0: stop when the kinetic energy drops below this "
                  "value (after t = 1).");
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
                  "CPU integrator at the initial condition (with a random "
                  "velocity), then exit (needs a ceed device).");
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

   int dim = 2;
   {
      int d; MakeIC(ic, 1.0, d); dim = d;
   }
   // Interface scaling (38)-(43), L0 = 1: h = hfac * max V^{1/d} = hfac/N.
   const real_t h = hfac/(hN > 0 ? hN : N);
   const real_t Ca = Ca_in > 0.0 ? Ca_in : h;
   const real_t Re = Re_in > 0.0 ? Re_in : alpha/Ca;
   BubbleIC rho0 = MakeIC(ic, Ca, dim);
   const int nf = dim + 1;
   if (root)
   {
      mfem::out << "kdvns: case " << ic << ", dim " << dim << ", theta " << theta
                << ", Ca " << Ca << ", Re " << Re << " (h " << h << ")\n"
                << "  mesh " << N << "^" << dim << ", p " << order << " C^"
                << order - 1 << " periodic, Gauss " << (nq > 0 ? nq : order + 1)
                << "/dir\n  time: " << (adaptive ? "adaptive" : "fixed")
                << " generalized-alpha rho_inf " << rho_inf << ", dt0 " << dt
                << ", tol " << tol << ", rho_s " << rho_s << ", start: "
                << (consistent_start ? "consistent" : "zero") << "\n  Newton: "
                << "R^C and R^M to " << newton_rtol << " of initial; GMRES("
                << kdim << ") " << lin_rtol << ", preconditioner " << prec
                << "\n  integrator: " << (use_ceed ? "libCEED" : "CPU")
                << ", device " << device_config << endl;
   }

   // 1. Mesh and spaces: C^{p-1} periodic B-splines; scalar space (rho, IC)
   //    and the vector space {rho, u} with vdim = dim + 1, ordered by nodes.
   Array<int> master, slave;
   PeriodicPairs(dim, master, slave);
   unique_ptr<Mesh> smesh(MakeBox(dim, N));
   ParMesh pmesh(MPI_COMM_WORLD, *smesh);
   smesh.reset();
   NURBSFECollection fec(order);
   NURBSExtension *sext = new NURBSExtension(pmesh.NURBSExt(), order);
   sext->ConnectBoundaries(master, slave, true);
   ParFiniteElementSpace sfes(&pmesh, sext, &fec);
   NURBSExtension *vext = new NURBSExtension(pmesh.NURBSExt(), order);
   vext->ConnectBoundaries(master, slave, true);
   ParFiniteElementSpace fes(&pmesh, vext, &fec, nf, Ordering::byNODES);
   const HYPRE_BigInt ndofs = fes.GlobalTrueVSize();
   MFEM_VERIFY(fes.GetTrueVSize() == nf*sfes.GetTrueVSize() &&
               fes.GetVSize() == nf*sfes.GetVSize(), "unexpected space sizes");
   if (root)
   {
      mfem::out << "  unknowns: " << ndofs << " (" << sfes.GlobalTrueVSize()
                << " per field)" << endl;
   }

   // 2. Initial condition: L2 projection of rho0 onto the periodic space;
   //    zero velocity.
   ParGridFunction U(&fes);
   U = 0.0;
   Vector X(fes.GetTrueVSize());
   {
      FunctionCoefficient rc([&](const Vector &x) { return rho0(x); });
      const int nqi = (nq > 0 ? nq : order + 1) + 2;
      const IntegrationRule &ir = GaussRule(pmesh.GetElementBaseGeometry(0), nqi);
      ParBilinearForm m(&sfes);
      auto *mi = new MassIntegrator;
      mi->SetIntRule(&ir);
      m.AddDomainIntegrator(mi);
      m.Assemble();
      m.Finalize();
      unique_ptr<HypreParMatrix> M(m.ParallelAssemble());
      ParLinearForm b(&sfes);
      auto *bi = new DomainLFIntegrator(rc);
      bi->SetIntRule(&ir);
      b.AddDomainIntegrator(bi);
      b.Assemble();
      unique_ptr<HypreParVector> B(b.ParallelAssemble());
      HypreSmoother jac(*M, HypreSmoother::Jacobi);
      CGSolver cg(MPI_COMM_WORLD);
      cg.SetOperator(*M);
      cg.SetPreconditioner(jac);
      cg.SetRelTol(1e-14);
      cg.SetAbsTol(0.0);
      cg.SetMaxIter(2000);
      cg.SetPrintLevel(-1);
      Vector R(sfes.GetTrueVSize());
      R = 0.0;
      cg.Mult(*B, R);
      MFEM_VERIFY(cg.GetConverged(), "IC projection did not converge");
      X = 0.0;
      // true dofs are ordered by nodes: [rho | u_1 | ...]
      X.HostReadWrite(); R.HostRead();   // device runs: host loop
      for (int i = 0; i < R.Size(); i++) { X(i) = R(i); }
      U.SetFromTrueDofs(X);
      // check the ordering assumption: the rho component of U equals R
      ParGridFunction r1(&sfes);
      r1.SetFromTrueDofs(R);
      r1.HostRead(); U.HostRead();
      real_t err = 0.0;
      for (int i = 0; i < r1.Size(); i++) { err = max(err, fabs(r1(i) - U(i))); }
      MFEM_VERIFY(err == 0.0, "true-dof ordering is not by fields");
   }

   // 3. Form, solvers, time integrator
   auto *integ = new KdvnsIntegrator(Ca, Re, theta, dim, nq);
   integ->SetCache(shape_cache);
   ParTimeDepNonlinearForm form(&fes);
   form.AddTimeDepDomainIntegrator(integ);
   if (use_ceed) { form.UseCeed(); }

   if (check_ceed)
   {
      // libCEED vs CPU integrator: residual and Jacobian action at the IC
      // density with a random velocity (as -check-jac), random rates and
      // directions, for several dt
      auto *cinteg = new KdvnsIntegrator(Ca, Re, theta, dim, nq);
      cinteg->SetCache(shape_cache);
      ParTimeDepNonlinearForm cform(&fes);
      cform.AddTimeDepDomainIntegrator(cinteg);
      form.UseCeed();
      Vector X1(X), noise(X.Size());
      noise.Randomize(7);
      noise -= 0.5;
      X1.HostReadWrite(); noise.HostRead();   // host loops below
      const int n = X.Size()/nf;
      for (int i = n; i < X.Size(); i++) { X1(i) = 0.2*noise(i); }
      for (int i = 0; i < n; i++) { X1(i) += 0.01*noise(i); }
      int fails = 0;
      auto rel = [&](const Vector &a, const Vector &b)
      {
         Vector d(a);
         d -= b;
         return sqrt(InnerProduct(MPI_COMM_WORLD, d, d)/
                     InnerProduct(MPI_COMM_WORLD, a, a));
      };
      for (real_t dtc : {0.0, 1e-6, 1e-3, 1e-1, 1.0})
      {
         Vector k(X.Size()), v(X.Size()), r1(X.Size()), r2(X.Size());
         k.Randomize(11); k -= 0.5;
         v.Randomize(12); v -= 0.5;
         for (ParTimeDepNonlinearForm *f : {&form, &cform})
         {
            f->SetTimeAndStep(0.0, dtc);
            f->SetInitialSolution(X1);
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
      if (root)
      {
         mfem::out << "libCEED element groups: "
                   << form.GetCeedOperator(0)->GetNumGroups() << endl;
         mfem::out << (fails ? "FAILED" : "PASSED") << endl;
      }
      return fails ? 1 : 0;
   }

   unique_ptr<Solver> pc;
   if (prec == 1)
   {
      auto *amg = new HypreBoomerAMG();
      amg->SetSystemsOptions(nf, true);
      amg->SetPrintLevel(0);
      pc.reset(amg);
   }
   else if (prec == 2)
   {
      auto *j = new HypreSmoother();
      j->SetType(HypreSmoother::Jacobi);
      pc.reset(j);
   }
   else if (prec >= 3 && prec <= 6)
   {
      pc.reset(new BlockAMG(nf, prec - 3));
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

   BlockNewton newton(MPI_COMM_WORLD, nf);
   newton.iterative_mode = true;
   newton.SetRelTol(newton_rtol);
   newton.SetAbsTol(0.0);
   newton.SetMaxIter(newton_maxit);
   newton.SetPrintLevel(print_level > 0 ? 1 : -1);
   newton.SetSolver(gmres);
   newton.floor = newton_floor;
   newton.div_factor = newton_div;
   newton.guard = gpc.get();

   Evolution evo(form, newton);
   evo.SetConsistentStart(consistent_start);

   if (check_jac)
   {
      // Finite-difference check of the assembled Jacobian (w.r.t. the rate)
      // at the initial density with a random velocity, random rate k and
      // direction v.
      Vector X1(X), noise(X.Size());
      noise.Randomize(7);
      noise -= 0.5;
      X1.HostReadWrite(); noise.HostRead();   // host loops below
      const int n = X.Size()/nf;
      for (int i = n; i < X.Size(); i++) { X1(i) = 0.2*noise(i); }
      for (int i = 0; i < n; i++) { X1(i) += 0.01*noise(i); }
      int fails = 0;
      for (real_t dtc : {1e-6, 1e-3, 1e-1})
      {
         form.SetTimeAndStep(0.0, dtc);
         form.SetInitialSolution(X1);
         Vector k(X.Size()), v(X.Size()), r1(X.Size()), r2(X.Size()),
                Jv(X.Size());
         k.Randomize(11); k -= 0.5;
         v.Randomize(12); v -= 0.5;
         Operator &J = form.GetGradient(k);
         J.Mult(v, Jv);
         if (root) { mfem::out << "Jacobian FD check, dt = " << dtc << endl; }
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
      if (dt_max > 0.0) { aode->SetMaxStepSize(dt_max); }
      // Global l2 norm of the full vector {rho, u} (the default), plus
      // bookkeeping as in the cahnHilliard driver: the first norm call of an
      // attempt comes after both of its Newton solves and records whether
      // one did not converge; the second (x_BE - x_alpha) is floored at
      // round-off, and set to 4 tol (reject) after a failed Newton solve.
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
   Monitor monitor(U, integ->GetParams(), nq);
   const string prefix = out_dir;
   monitor.Open(prefix + "_stats.dat");
   ParGridFunction rho_gf(&sfes, U.GetData());
   unique_ptr<ParGridFunction> vel;
   unique_ptr<ParFiniteElementSpace> ufes;
   unique_ptr<ParaViewDataCollection> pv;
   if (paraview)
   {
      NURBSExtension *uext = new NURBSExtension(pmesh.NURBSExt(), order);
      uext->ConnectBoundaries(master, slave, true);
      ufes.reset(new ParFiniteElementSpace(&pmesh, uext, &fec, dim,
                                           Ordering::byNODES));
      vel.reset(new ParGridFunction(ufes.get(), U.GetData() + sfes.GetVSize()));
      pv.reset(new ParaViewDataCollection(prefix + "_pv", &pmesh));
      pv->SetLevelsOfDetail(order);
      pv->SetHighOrderOutput(true);
      pv->SetDataFormat(VTKFormat::BINARY);
      pv->RegisterField("rho", &rho_gf);
      pv->RegisterField("u", vel.get());
   }
   int cycle = 0;
   auto save = [&](real_t t)
   {
      if (dim == 2)
      {
         ostringstream f;
         f << prefix << "_knots_" << setfill('0') << setw(4) << cycle << ".dat";
         WriteKnotValues(U, integ->GetParams(), N, f.str(), t);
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
      mfem::out << "step 0: E " << setprecision(10) << st.E << ", mass "
                << st.mass << ", rho in [" << st.rmin << ", " << st.rmax << "]"
                << setprecision(6) << endl;
   }
   real_t next_snap_exp = -6.0;
   auto next_snap = [&]() { return pow(10.0, next_snap_exp); };

   tic_toc.Clear();
   tic_toc.Start();
   int step = 0;
   real_t E_prev = st.E, E0 = st.E;
   int n_increase = 0;
   real_t max_rel_increase = 0.0, t_max_increase = 0.0;
   real_t max_mom = 0.0, max_mass_dev = 0.0;
   const real_t mass0 = st.mass;
   StopWatch sw_step, sw_mon;
   while (t < tf && step < max_steps)
   {
      const real_t dt_in = dt;
      sw_step.Start();
      ode->Step(X, t, dt);
      sw_step.Stop();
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
      U.SetFromTrueDofs(X);
      sw_mon.Start();
      st = monitor.Compute();
      sw_mon.Stop();
      monitor.Write(step, t, dt_taken, st, newton.its, gmres.its,
                    adaptive ? aode->GetNumRejectedSteps() : 0, newton.fails);
      for (int c = 0; c < dim; c++) { max_mom = max(max_mom, fabs(st.mom[c])); }
      max_mass_dev = max(max_mass_dev, fabs(st.mass - mass0)/mass0);
      if (!std::isnan(st.E) && !std::isnan(E_prev) && st.E > E_prev)
      {
         n_increase++;
         const real_t inc = (st.E - E_prev)/fabs(E0);
         if (inc > max_rel_increase) { max_rel_increase = inc; t_max_increase = t; }
      }
      E_prev = st.E;
      if (root && (step % 20 == 0 || print_level > 0))
      {
         mfem::out << "step " << step << ": t " << t << ", dt " << dt_taken
                   << ", E " << setprecision(10) << st.E << setprecision(6)
                   << ", Ekin " << st.Ekin << ", rho [" << st.rmin << ", "
                   << st.rmax << "], newton " << newton.its << " ("
                   << newton.fails << " fails), gmres " << gmres.its
                   << ", rejected " << (adaptive ? aode->GetNumRejectedSteps() : 0)
                   << ", wall " << tic_toc.RealTime() << " s" << endl;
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
      if (ekin_stop > 0.0 && t > 1.0 && st.Ekin < ekin_stop)
      {
         if (root) { mfem::out << "Kinetic energy below " << ekin_stop << "." << endl; }
         break;
      }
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
   if (dim == 2)
   {
      WriteKnotValues(U, integ->GetParams(), N, prefix + "_knots_final.dat", t);
   }

   if (root)
   {
      mfem::out << "Done: " << step << " accepted steps";
      if (adaptive) { mfem::out << ", " << aode->GetNumRejectedSteps() << " rejected"; }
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
                << setprecision(10)
                << "  final: E " << st.E << ", Ekin " << st.Ekin << ", mass "
                << st.mass << " (max rel. change " << max_mass_dev
                << "), max |momentum| " << max_mom << ", rho in [" << st.rmin
                << ", " << st.rmax << "], p in [" << st.pmin << ", " << st.pmax
                << "], max |u| " << st.umax << setprecision(6) << "\n"
                << "  energy increased in " << n_increase << " steps"
                << (n_increase ? "" : " (monotone decay)");
      if (n_increase)
      {
         mfem::out << ", max increase " << max_rel_increase
                   << " of |E(0)| at t = " << t_max_increase;
      }
      mfem::out << endl;
   }
   return 0;
}
