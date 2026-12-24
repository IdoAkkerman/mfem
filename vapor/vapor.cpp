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
//         --------------------------------------------------------------
//         vapor: reproduction of Liu, Landis, Gomez, Hughes, "Liquid-vapor
//         phase transition: thermomechanical theory, entropy stable
//         numerical formulation, and boiling simulations",
//         CMAME 297 (2015) 476-553.
//         --------------------------------------------------------------
//
// Thermal Navier-Stokes-Korteweg equations (van der Waals fluid) in the
// variables (rho, u/theta, -1/theta, V), C^1 quadratic NURBS, entropy-stable
// fully discrete scheme (152)-(155), run under MFEM's implicit midpoint rule
// (ODE type 32), see PLAN.md 4b. Fixed time step.
//
// The physics is in qf_vapor.h (pointwise), the element loop in
// integrator.cpp, entropy/mass/energy in monitor.cpp. Problems:
//   mms      Section 4.1  manufactured solution, 1D, periodic (B1)
//   bubbles  Section 4.2  two vapor bubbles merging, 1D, periodic (B2)
//   evap     Section 5.1  evaporation/condensation of a bubble, 2D (B3)
//   tgrad    Section 5.2.1 bubble in a temperature gradient, 2D (B4)
//   boil     Section 5.3.1 boiling, mesh sensitivity case, 2D (B6)
//   nucleate Section 5.3.2 nucleate boiling, 2D (B7)
//   film     Section 5.3.3 film boiling, 2D (B8)
//
// Sample runs (see the run scripts run_b*.sh for the paper cases):
//   mpirun -np 4 vapor -p mms -n 200 -dt 1e-2 -tf 0.5
//   mpirun -np 4 vapor -p bubbles -n 1000 -dt 1e-3 -tf 0.1
//   mpirun -np 2 vapor -p bubbles -n 64 -check-jac
//   mpirun -np 2 vapor -p evap -n 16 -check-jac
// libCEED path (residual and Jacobian action of the integrator through
// libCEED, matrix-free Jacobian, no preconditioner):
//   mpirun -np 2 vapor -p bubbles -n 64 -dev ceed-cpu -ceed -pc 0 -ms 5
//   vapor -p evap0.80 -n 16 -dev ceed-cuda:/gpu/cuda/gen -ceed -pc 0 -ms 2
//   mpirun -np 2 vapor -p boil -n 8 -dev ceed-cpu -check-ceed

#include "mfem.hpp"
#include "integrator.hpp"
#include "monitor.hpp"
#include "mms.hpp"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <memory>
#include <cmath>
#include <cstdint>
#include <cstring>

using namespace std;
using namespace mfem;
using namespace mfem::vapor;

// ---------------------------------------------------------------------------
// Meshes: single-patch boxes with the identity geometry, order 1.
// Boundary attributes: 1D 1 (x=0), 2 (x=1); 2D 1 (y=0), 2 (y=1), 3 (x=0),
// 4 (x=1); 3D 1 (z=0), 2 (z=1), 3 (y=0), 5 (y=1), 4 (x=1), 6 (x=0).
// ---------------------------------------------------------------------------
static const char *segment_mesh =
   "MFEM NURBS mesh v1.0\n"
   "dimension\n1\n"
   "elements\n1\n1 1 0 1\n"
   "boundary\n2\n1 0 0\n2 0 1\n"
   "edges\n1\n0 0 1\n"
   "vertices\n2\n"
   "knotvectors\n1\n1 2 0 0 1 1\n"
   "weights\n1\n1\n"
   "FiniteElementSpace\nFiniteElementCollection: NURBS1\nVDim: 1\nOrdering: 1\n"
   "0\n1\n";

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

/// Box (0,L0)x(0,L1)x(0,L2) with N[d] uniform elements in direction d.
static Mesh *MakeBox(int dim, const int *N, const real_t *L)
{
   istringstream in(dim == 1 ? segment_mesh :
                    (dim == 2 ? square_mesh : cube_mesh));
   Mesh *mesh = new Mesh(in, 1, 1);
   Array<int> rf(dim);
   for (int d = 0; d < dim; d++) { rf[d] = N[d]; }
   mesh->NURBSUniformRefinement(rf);
   GridFunction &nodes = *mesh->GetNodes();
   const int nn = nodes.Size()/dim;   // Ordering: byVDIM
   for (int i = 0; i < nn; i++)
      for (int d = 0; d < dim; d++) { nodes(i*dim + d) *= L[d]; }
   // The patch directions are the physical directions here: check it.
   real_t ne = 1;
   for (int d = 0; d < dim; d++) { ne *= N[d]; }
   MFEM_VERIFY(mesh->GetNE() == (int) ne, "unexpected number of elements");
   {
      Vector lo, hi;
      mesh->GetBoundingBox(lo, hi, 1);
      for (int d = 0; d < dim; d++)
      {
         MFEM_VERIFY(fabs(hi(d) - lo(d) - L[d]) < 1e-12, "bounding box");
      }
      ElementTransformation *T = mesh->GetElementTransformation(0);
      IntegrationPoint a, b;
      a.Set3(0.0, 0.0, 0.0);
      b.Set3(1.0, 1.0, 1.0);
      Vector xa, xb;
      T->Transform(a, xa);
      T->Transform(b, xb);
      for (int d = 0; d < dim; d++)
      {
         MFEM_VERIFY(fabs(fabs(xb(d) - xa(d)) - L[d]/N[d]) < 1e-12,
                     "element size in direction " << d);
      }
   }
   return mesh;
}

/// Normal direction of boundary attribute @a a of the boxes above.
static int NormalDir(int dim, int a)
{
   if (dim == 1) { return 0; }
   if (dim == 2) { return (a <= 2) ? 1 : 0; }
   return (a <= 2) ? 2 : ((a == 3 || a == 5) ? 1 : 0);
}

/// Deterministic uniform number in [-1,1] from a seed and a position.
static real_t HashUniform(uint64_t seed, const Vector &x)
{
   uint64_t h = 0x9E3779B97F4A7C15ULL ^ seed;
   for (int d = 0; d < x.Size(); d++)
   {
      uint64_t k = (uint64_t) llround(x(d)*1e9) + 0x632BE59BD9B4E019ULL*(d + 1);
      h ^= k + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2);
      h ^= h >> 31; h *= 0x7FB5D329728EA185ULL; h ^= h >> 27;
      h *= 0x81DADEF4BC2DD44DULL; h ^= h >> 33;
   }
   return 2.0*((h >> 11)*(1.0/9007199254740992.0)) - 1.0;
}

// ---------------------------------------------------------------------------
// Problems
// ---------------------------------------------------------------------------
struct Problem
{
   string name;
   int dim = 1;
   real_t L[3] = {1, 1, 1};
   int N[3] = {0, 0, 0};          ///< paper mesh
   bool periodic = false;
   int wall = 0;                  ///< 0 none (periodic), 1 no-slip, 2 slip
   VaporParams prm;
   real_t dt = 1e-3, tf = 1.0;
   /// Initial density; the interface width scales with the active We.
   function<real_t(const Vector &, real_t We)> rho0;
   function<real_t(const Vector &)> theta0;
   function<void(const Vector &, Vector &)> u0;
   /// Dirichlet data of Y5 = -1/theta per boundary attribute.
   vector<pair<int, function<real_t(const Vector &)>>> y5_bc;
};

static void InitParams(VaporParams &p, int dim)
{
   p.t = 0.0; p.dt = 0.0;
   p.mu0 = 0.0; p.mu1 = 0.0; p.k0 = 0.0; p.k1 = 0.0;
   p.We = 1.0; p.gamma = 1.333;
   for (int i = 0; i < VAPOR_MAX_DIM; i++) { p.b[i] = 0.0; }
   p.dim = dim; p.pad = 0;
}

static Problem SetupProblem(const string &name, int seed)
{
   Problem pb;
   pb.name = name;
   auto zero_u = [](const Vector &, Vector &u) { u = 0.0; };
   pb.u0 = zero_u;
   if (name == "mms")   // Section 4.1
   {
      pb.dim = 1; pb.periodic = true; pb.N[0] = 1000;
      InitParams(pb.prm, 1);
      pb.prm.mu0 = 1.0; pb.prm.We = 1.0; pb.prm.k0 = 1.0;
      pb.dt = 1e-2; pb.tf = 0.5;
      pb.rho0 = [](const Vector &x, real_t) { return mms_rho(x(0), 0.0); };
      pb.theta0 = [](const Vector &x) { return mms_theta(x(0), 0.0); };
      pb.u0 = [](const Vector &x, Vector &u) { u(0) = mms_u(x(0), 0.0); };
   }
   else if (name == "bubbles")   // Section 4.2
   {
      pb.dim = 1; pb.periodic = true; pb.N[0] = 10000;
      InitParams(pb.prm, 1);
      pb.prm.mu0 = 1.0/400.0; pb.prm.We = 1.6e5; pb.prm.k0 = 1.0;
      pb.dt = 1e-3; pb.tf = 10.0;
      pb.rho0 = [](const Vector &x, real_t We)
      {
         const real_t sw = sqrt(We);
         const real_t d1 = fabs(x(0) - 0.39), d2 = fabs(x(0) - 0.61);
         return 0.1 + 0.25*(tanh((d1 - 0.1)/2*sw) + tanh((d2 - 0.1)/2*sw));
      };
      pb.theta0 = [](const Vector &) { return 0.95; };
   }
   else if (name.rfind("evap", 0) == 0)   // Section 5.1, evap<theta_bc>
   {
      real_t thbc = 0.85;
      if (name.size() > 4) { thbc = stod(name.substr(4)); }
      pb.dim = 2; pb.wall = 1; pb.N[0] = pb.N[1] = 512;
      InitParams(pb.prm, 2);
      pb.prm.mu0 = 1.0/1.451e3; pb.prm.We = 5.263e5; pb.prm.k0 = 1.378e-3;
      pb.dt = 1e-3; pb.tf = 200.0;
      pb.rho0 = [](const Vector &x, real_t We)
      {
         const real_t sw = sqrt(We);
         const real_t d = hypot(x(0) - 0.5, x(1) - 0.5);
         return 0.3545 + 0.2479*tanh((d - 0.25)/2*sw);
      };
      pb.theta0 = [](const Vector &) { return 0.85; };
      for (int a = 1; a <= 4; a++)
      {
         pb.y5_bc.push_back({a, [thbc](const Vector &) { return -1.0/thbc; }});
      }
   }
   else if (name == "tgrad")   // Section 5.2.1
   {
      pb.dim = 2; pb.wall = 1; pb.N[0] = pb.N[1] = 1024;
      InitParams(pb.prm, 2);
      pb.prm.mu0 = 1.0/1.738e4; pb.prm.We = 3.277e6; pb.prm.k0 = 3.453e-3;
      pb.dt = 5e-4; pb.tf = 500.0;
      pb.rho0 = [](const Vector &x, real_t We)
      {
         const real_t sw = sqrt(We);
         const real_t d = hypot(x(0) - 0.5, x(1) - 0.5);
         return 0.35 + 0.25*tanh((d - 0.2)/2*sw);
      };
      pb.theta0 = [](const Vector &) { return 0.85; };
      pb.y5_bc.push_back({1, [](const Vector &) { return -1.0/0.85; }});
      pb.y5_bc.push_back({2, [](const Vector &) { return -1.0/0.87; }});
   }
   else if (name == "boil" || name == "nucleate" || name == "film")
   {
      // Section 5.3.1 (boil), 5.3.2 (nucleate), 5.3.3 (film)
      pb.dim = 2; pb.wall = 2;
      pb.L[0] = 1.0; pb.L[1] = 0.5;
      InitParams(pb.prm, 2);
      pb.prm.b[1] = -0.025;
      if (name == "boil")
      {
         pb.N[0] = 800; pb.N[1] = 400;
         pb.prm.We = 2.103e6; pb.prm.mu1 = 2.298e-4; pb.prm.k1 = 3.448e-5;
         pb.dt = 1e-4; pb.tf = 35.0;
      }
      else
      {
         pb.N[0] = 2048; pb.N[1] = 1024;
         pb.prm.We = 8.401e6;
         pb.prm.mu1 = (name == "film") ? 4.600e-4 : 1.150e-4;
         pb.prm.k1 = 1.725e-5;
         pb.dt = 5e-4; pb.tf = (name == "film") ? 500.0 : 100.0;
      }
      pb.rho0 = [](const Vector &x, real_t We)
      { return 0.3660 - 0.2971*tanh((x(1) - 0.35)/2*sqrt(We)); };
      pb.theta0 = [](const Vector &) { return 0.775; };
      if (name == "boil")
      {
         pb.y5_bc.push_back({1, [](const Vector &x)
         { return -1.0/0.950 + 5e-2*sin(10*M_PI*x(0)); }});
         pb.y5_bc.push_back({2, [](const Vector &x)
         { return -1.0/0.775 + 5e-3*sin(10*M_PI*x(0)); }});
      }
      else
      {
         // uniform random perturbations per boundary control point
         const uint64_t s = (uint64_t) seed;
         pb.y5_bc.push_back({1, [s](const Vector &x)
         { return -1.0/0.950 + 5e-2*HashUniform(2*s, x); }});
         pb.y5_bc.push_back({2, [s](const Vector &x)
         { return -1.0/0.775 + 5e-3*HashUniform(2*s + 1, x); }});
      }
   }
   else
   {
      MFEM_ABORT("unknown problem " << name);
   }
   return pb;
}

// ---------------------------------------------------------------------------
// Solvers
// ---------------------------------------------------------------------------

/** Preconditioner on the monolithic matrix of the block Jacobian:
    0 none, 1 Jacobi, 2 hypre ILU(k), 3 BoomerAMG. */
class MonolithicPreconditioner : public Solver
{
   int type, ilu_k;
   unique_ptr<HypreParMatrix> A;
   unique_ptr<Solver> s;
public:
   StopWatch sw_setup;   ///< time in SetOperator (matrix merge + setup)
   MonolithicPreconditioner(int type_, int ilu_k_)
      : Solver(0, false), type(type_), ilu_k(ilu_k_) { }
   void SetOperator(const Operator &op) override
   {
      height = op.Height(); width = op.Width();
      if (type == 0) { return; }
      sw_setup.Start();
      const BlockOperator *B = dynamic_cast<const BlockOperator *>(&op);
      MFEM_VERIFY(B, "expected a BlockOperator");
      const int nb = B->NumRowBlocks();
      Array2D<const HypreParMatrix *> blocks(nb, nb);
      for (int i = 0; i < nb; i++)
         for (int j = 0; j < nb; j++)
         {
            blocks(i, j) = B->IsZeroBlock(i, j) ? nullptr :
                           dynamic_cast<const HypreParMatrix *>(&B->GetBlock(i, j));
         }
      A.reset(HypreParMatrixFromBlocks(blocks));
      if (type == 1)
      {
         auto *j = new HypreSmoother(*A, HypreSmoother::Jacobi);
         s.reset(j);
      }
      else if (type == 2)
      {
         auto *ilu = new HypreILU();
         ilu->SetLevelOfFill(ilu_k);
         ilu->SetPrintLevel(0);
         ilu->SetOperator(*A);
         s.reset(ilu);
      }
      else
      {
         auto *amg = new HypreBoomerAMG(*A);
         amg->SetPrintLevel(0);
         s.reset(amg);
      }
      sw_setup.Stop();
   }
   void Mult(const Vector &b, Vector &x) const override
   {
      if (type == 0) { x = b; return; }
      s->Mult(b, x);
   }
};

/// Newton solver with iteration statistics and a stop on non-finite values.
class CountingNewton : public NewtonSolver
{
public:
   mutable int calls = 0, its = 0, fails = 0, last_its = 0;
   CountingNewton(MPI_Comm comm) : NewtonSolver(comm) {}
   real_t ComputeScalingFactor(const Vector &x, const Vector &b) const override
   {
      // A non-finite residual or update (rho outside (0,1) or theta <= 0 in
      // a logarithm) ends the solve as not converged.
      const real_t nr = Norm(r), nc = Norm(c);
      if (!IsFinite(nr) || !IsFinite(nc)) { return 0.0; }
      return 1.0;
   }
   void Mult(const Vector &b, Vector &x) const override
   {
      NewtonSolver::Mult(b, x);
      calls++;
      last_its = GetNumIterations();
      its += last_its;
      if (!GetConverged()) { fails++; }
   }
};

/** FGMRES (right preconditioning: the stopping test uses the true residual,
    so a poor preconditioner cannot give a false convergence) that
    accumulates its iteration count. */
class CountingGMRES : public FGMRESSolver
{
public:
   mutable int its = 0, fails = 0;
   mutable StopWatch sw;
   CountingGMRES(MPI_Comm comm) : FGMRESSolver(comm) {}
   void Mult(const Vector &b, Vector &x) const override
   {
      sw.Start();
      FGMRESSolver::Mult(b, x);
      sw.Stop();
      its += GetNumIterations();
      if (!GetConverged()) { fails++; }
   }
};

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

/// L2 projection onto the (scalar) space, true dofs.
class L2Projector
{
   ParFiniteElementSpace &fes;
   unique_ptr<HypreParMatrix> M;
   unique_ptr<HypreSmoother> prec;
   unique_ptr<CGSolver> cg;
   int qorder;
public:
   L2Projector(ParFiniteElementSpace &f, int qorder_) : fes(f), qorder(qorder_)
   {
      ParBilinearForm m(&fes);
      auto *mi = new MassIntegrator;
      mi->SetIntRule(&IntRules.Get(fes.GetFE(0)->GetGeomType(), qorder));
      m.AddDomainIntegrator(mi);
      m.Assemble();
      m.Finalize();
      M.reset(m.ParallelAssemble());
      prec.reset(new HypreSmoother(*M, HypreSmoother::Jacobi));
      cg.reset(new CGSolver(fes.GetComm()));
      cg->SetOperator(*M);
      cg->SetPreconditioner(*prec);
      cg->SetRelTol(1e-15);
      cg->SetAbsTol(1e-16);
      cg->SetMaxIter(2000);
      cg->SetPrintLevel(-1);
   }
   const HypreParMatrix &Mass() const { return *M; }
   void Project(Coefficient &c, Vector &X) const
   {
      ParLinearForm b(&fes);
      auto *di = new DomainLFIntegrator(c);
      di->SetIntRule(&IntRules.Get(fes.GetFE(0)->GetGeomType(), qorder));
      b.AddDomainIntegrator(di);
      b.Assemble();
      unique_ptr<HypreParVector> B(b.ParallelAssemble());
      X.SetSize(fes.GetTrueVSize());
      X = 0.0;
      cg->Mult(*B, X);
   }
   /// Solve M X = B.
   void Solve(const Vector &B, Vector &X) const
   {
      X.SetSize(B.Size());
      X = 0.0;
      cg->Mult(B, X);
   }
};

/** Sample a field at the points of a line on rank 0; @a vals gets NaN where
    no rank found the point. */
static void SampleLine(ParMesh &pmesh, const Array<ParGridFunction *> &Y,
                       const DenseMatrix &pts, DenseMatrix &vals)
{
   const int np = pts.Width(), nf = Y.Size();
   Array<int> elem;
   Array<IntegrationPoint> ips;
   DenseMatrix P(pts);
   pmesh.FindPoints(P, elem, ips, false);
   vals.SetSize(nf, np);
   DenseMatrix loc(nf + 1, np);
   loc = 0.0;
   for (int i = 0; i < np; i++)
   {
      if (elem[i] < 0) { continue; }
      loc(nf, i) = 1.0;
      for (int f = 0; f < nf; f++) { loc(f, i) = Y[f]->GetValue(elem[i], ips[i]); }
   }
   DenseMatrix glob(nf + 1, np);
   MPI_Allreduce(loc.GetData(), glob.GetData(), (nf + 1)*np, MPI_DOUBLE,
                 MPI_SUM, pmesh.GetComm());
   for (int i = 0; i < np; i++)
      for (int f = 0; f < nf; f++)
      {
         vals(f, i) = glob(nf, i) > 0 ? glob(f, i)/glob(nf, i) : NAN;
      }
}

/** Write rho and theta at the element corners (knots) of a 2D/3D box on
    rank 0: "i j [k] x y [z] rho theta". */
static void WriteKnotValues(const Array<ParGridFunction *> &Y, const int *N,
                            const real_t *L, const string &file, real_t time)
{
   ParFiniteElementSpace *fes = Y[0]->ParFESpace();
   ParMesh *pmesh = fes->GetParMesh();
   const int dim = pmesh->Dimension();
   if (dim == 1) { return; }
   vector<double> loc;   // (flat index, rho, theta)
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
            idx = idx*(N[d] + 1) + lround(x(d)/L[d]*N[d]);
         }
         loc.push_back(double(idx));
         loc.push_back(Y[0]->GetValue(*Tr, ip));
         loc.push_back(-1.0/Y[dim + 1]->GetValue(*Tr, ip));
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
   for (int d = 0; d < dim; d++) { nk *= (N[d] + 1); }
   vector<double> rho(nk, NAN), th(nk, NAN);
   for (int i = 0; i < tot; i += 3)
   {
      rho[long(all[i])] = all[i + 1];
      th[long(all[i])] = all[i + 2];
   }
   ofstream out(file);
   out << setprecision(10);
   out << "# knot values, N = " << N[0] << " " << N[1] << ", t = " << time
       << "\n# i j [k] x y [z] rho theta\n";
   for (long i = 0; i < nk; i++)
   {
      long r = i;
      int ijk[3] = {0, 0, 0};
      for (int d = 0; d < dim; d++) { ijk[d] = int(r % (N[d] + 1)); r /= (N[d] + 1); }
      for (int d = 0; d < dim; d++) { out << ijk[d] << " "; }
      for (int d = 0; d < dim; d++) { out << ijk[d]*L[d]/N[d] << " "; }
      out << rho[i] << " " << th[i] << "\n";
   }
}

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();
   const int myid = Mpi::WorldRank();
   const bool root = (myid == 0);

   const char *problem = "bubbles";
   int n = 0, nx = 0, ny = 0;
   int order = 2;
   int nq = 0;
   real_t dt = -1.0, tf = -1.0;
   int max_steps = -1;
   int ode_type = 32;
   int seed = 1;
   int src_quad = 0;
   bool adiabatic = false;
   real_t Re = -1, We = -1, kappa = -1, Cmu = -1, Ck = -1, gamma = -1;
   // Solvers
   real_t newton_rtol = 1e-6, newton_atol = 1e-12;
   int newton_maxit = 20;
   real_t lin_rtol = 1e-10, lin_atol = 0.0;
   int lin_maxit = 1000, kdim = 200;
   int prec = 2, ilu_k = 1;
   int print_level = 0;
   bool stop_on_fail = true;
   // Output
   const char *out_prefix = "vapor_out";
   int vis_every = 0;
   real_t snap_dt = 0.0;
   bool paraview = false;
   bool check_jac = false;
   bool shape_cache = true;
   const char *save_file = "";
   const char *ref_file = "";
   const char *load_file = "";
   real_t max_wall = 0.0;
   // Device and libCEED (the defaults keep the CPU path)
   const char *device_config = "cpu";
   bool use_ceed = false;
   bool check_ceed = false;

   OptionsParser args(argc, argv);
   args.AddOption(&problem, "-p", "--problem",
                  "mms, bubbles, evap<theta_bc> (e.g. evap0.80), tgrad, boil, "
                  "nucleate, film.");
   args.AddOption(&n, "-n", "--elements",
                  "Elements in x (and y, scaled with the aspect ratio of the "
                  "paper mesh); 0: the paper mesh.");
   args.AddOption(&nx, "-nx", "--elements-x", "Elements in x (overrides -n).");
   args.AddOption(&ny, "-ny", "--elements-y", "Elements in y (overrides -n).");
   args.AddOption(&order, "-o", "--order", "NURBS degree (C^{p-1}).");
   args.AddOption(&nq, "-nq", "--quad-points",
                  "Gauss points per direction (0: order + 1).");
   args.AddOption(&dt, "-dt", "--time-step", "Time step (<0: paper value).");
   args.AddOption(&tf, "-tf", "--t-final", "Final time (<0: paper value).");
   args.AddOption(&max_steps, "-ms", "--max-steps", "Maximum steps (<0: none).");
   args.AddOption(&ode_type, "-s", "--ode-solver",
                  "ODE solver: 32 implicit midpoint (or 50 = generalized-alpha "
                  "rho_inf = 1, algebraically the same). Others are invalid.");
   args.AddOption(&seed, "-seed", "--seed", "Seed of the random perturbations.");
   args.AddOption(&src_quad, "-srcq", "--source-quadrature",
                  "Manufactured forcing: 0 at t_{n+1/2}, 1 average of t_n and "
                  "t_{n+1} (diagnostic).");
   args.AddOption(&adiabatic, "-adiab", "--adiabatic", "-no-adiab",
                  "--no-adiabatic",
                  "Drop the temperature Dirichlet data (all walls adiabatic): "
                  "a closed system whose entropy must decrease (check).");
   args.AddOption(&Re, "-Re", "--reynolds", "Override Re (constant viscosity).");
   args.AddOption(&We, "-We", "--weber", "Override We.");
   args.AddOption(&kappa, "-kappa", "--kappa", "Override kappa (constant).");
   args.AddOption(&Cmu, "-Cmu", "--C-mu", "Override C_mu (viscosity C_mu rho).");
   args.AddOption(&Ck, "-Ck", "--C-kappa",
                  "Override C_kappa (kappa = C_kappa rho).");
   args.AddOption(&gamma, "-gamma", "--gamma", "Override gamma.");
   args.AddOption(&newton_rtol, "-nt", "--newton-tol", "Newton rel. tolerance.");
   args.AddOption(&newton_atol, "-nat", "--newton-abs-tol",
                  "Newton abs. tolerance.");
   args.AddOption(&newton_maxit, "-ni", "--newton-maxit", "Newton max its.");
   args.AddOption(&lin_rtol, "-lt", "--linear-tol", "GMRES rel. tolerance.");
   args.AddOption(&lin_atol, "-lat", "--linear-abs-tol", "GMRES abs. tolerance.");
   args.AddOption(&lin_maxit, "-li", "--linear-maxit", "GMRES max its.");
   args.AddOption(&kdim, "-kd", "--krylov-dim", "GMRES restart.");
   args.AddOption(&prec, "-pc", "--preconditioner",
                  "Monolithic: 0 none, 1 Jacobi, 2 ILU(k), 3 BoomerAMG.");
   args.AddOption(&ilu_k, "-iluk", "--ilu-level", "ILU level of fill.");
   args.AddOption(&print_level, "-pl", "--print-level", "Solver print level.");
   args.AddOption(&stop_on_fail, "-sf", "--stop-on-fail", "-no-sf",
                  "--no-stop-on-fail", "Stop when a Newton solve fails.");
   args.AddOption(&out_prefix, "-out", "--output", "Output prefix.");
   args.AddOption(&vis_every, "-ve", "--vis-every",
                  "ParaView/knot output every n steps (0: start and end).");
   args.AddOption(&snap_dt, "-sdt", "--snap-dt",
                  "ParaView/knot output every snap_dt in time (overrides -ve).");
   args.AddOption(&paraview, "-pv", "--paraview", "-no-pv", "--no-paraview",
                  "ParaView output.");
   args.AddOption(&check_jac, "-check-jac", "--check-jacobian", "-no-check-jac",
                  "--no-check-jacobian",
                  "Finite-difference check of the Jacobian, then exit.");
   args.AddOption(&shape_cache, "-cache", "--shape-cache", "-no-cache",
                  "--no-shape-cache", "Cache the shape data per element.");
   args.AddOption(&save_file, "-save", "--save",
                  "Save the final true-dof vector to <file>.<rank>.");
   args.AddOption(&ref_file, "-ref", "--reference",
                  "Compare the final solution with <file>.<rank> (same mesh "
                  "and number of ranks): L2 norms of the differences.");
   args.AddOption(&load_file, "-load", "--load",
                  "Start from the true-dof vector in <file>.<rank> (written by "
                  "-save with the same mesh and number of ranks) instead of the "
                  "initial condition. With -tf 0 and -ref: compare two files.");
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

   MFEM_VERIFY(ode_type == 32 || ode_type == 50,
               "the vapor integrator is valid only under the implicit midpoint "
               "rule (-s 32) or generalized-alpha rho_inf = 1 (-s 50), see "
               "PLAN.md 4b");

   Problem pb = SetupProblem(problem, seed);
   const int dim = pb.dim, nf = dim + 3;
   if (dt > 0) { pb.dt = dt; }
   if (tf >= 0) { pb.tf = tf; }
   if (Re > 0) { pb.prm.mu0 = 1.0/Re; pb.prm.mu1 = 0.0; }
   if (Cmu >= 0) { pb.prm.mu1 = Cmu; pb.prm.mu0 = 0.0; }
   if (kappa >= 0) { pb.prm.k0 = kappa; pb.prm.k1 = 0.0; }
   if (Ck >= 0) { pb.prm.k1 = Ck; pb.prm.k0 = 0.0; }
   if (We > 0) { pb.prm.We = We; }
   if (adiabatic) { pb.y5_bc.clear(); }
   if (gamma > 0) { pb.prm.gamma = gamma; }
   int N[3] = {pb.N[0], pb.N[1], pb.N[2]};
   if (n > 0)
   {
      for (int d = 1; d < dim; d++) { N[d] = std::max(1, int(lround(real_t(n)*pb.N[d]/pb.N[0]))); }
      N[0] = n;
   }
   if (nx > 0) { N[0] = nx; }
   if (ny > 0 && dim > 1) { N[1] = ny; }
   const long nsteps_req = lround(pb.tf/pb.dt);
   long nsteps = (max_steps >= 0) ? std::min<long>(max_steps, nsteps_req)
                 : nsteps_req;

   if (root)
   {
      mfem::out << "vapor: problem " << pb.name << ", dim " << dim << ", mesh "
                << N[0];
      for (int d = 1; d < dim; d++) { mfem::out << " x " << N[d]; }
      mfem::out << ", domain (0," << pb.L[0] << ")";
      for (int d = 1; d < dim; d++) { mfem::out << "x(0," << pb.L[d] << ")"; }
      mfem::out << ", p " << order << " C^" << order - 1 << ", Gauss "
                << (nq > 0 ? nq : order + 1) << "/dir\n"
                << "  1/Re = " << pb.prm.mu0 << " + " << pb.prm.mu1
                << " rho, kappa = " << pb.prm.k0 << " + " << pb.prm.k1
                << " rho, We " << pb.prm.We << ", gamma " << pb.prm.gamma
                << ", b = (" << pb.prm.b[0] << "," << pb.prm.b[1] << ","
                << pb.prm.b[2] << ")\n"
                << "  " << (pb.periodic ? "periodic" :
                            (pb.wall == 1 ? "no-slip walls" : "slip walls"))
                << ", dt " << pb.dt << ", t_f " << pb.tf << " (" << nsteps
                << " steps), ODE " << ode_type << endl;
      if (use_ceed || strcmp(device_config, "cpu") != 0)
      {
         mfem::out << "  integrator: " << (use_ceed ? "libCEED" : "CPU")
                   << ", device " << device_config << endl;
      }
   }

   // 1. Mesh and space (C^{p-1} NURBS, periodic if requested)
   unique_ptr<Mesh> smesh(MakeBox(dim, N, pb.L));
   ParMesh pmesh(MPI_COMM_WORLD, *smesh);
   smesh.reset();
   NURBSFECollection fec(order);
   NURBSExtension *ext = new NURBSExtension(pmesh.NURBSExt(), order);
   if (pb.periodic)
   {
      MFEM_VERIFY(dim == 1, "periodic only in 1D here");
      Array<int> master({1}), slave({2});
      ext->ConnectBoundaries(master, slave, true);
   }
   ParFiniteElementSpace fes(&pmesh, ext, &fec);
   const HYPRE_BigInt ndofs = fes.GlobalTrueVSize();
   if (root)
   {
      mfem::out << "  scalar dofs " << ndofs << ", unknowns " << nf*ndofs
                << endl;
   }

   const int qorder = 2*(nq > 0 ? nq : order + 1) - 1;
   L2Projector proj(fes, std::max(qorder, 2*order + 3));

   // Greville coordinates: coefficients of the projected coordinates
   vector<Vector> gc(dim);
   for (int d = 0; d < dim; d++)
   {
      FunctionCoefficient xc([d](const Vector &x) { return x(d); });
      proj.Project(xc, gc[d]);
      gc[d].HostRead();   // read entry-wise below (device runs)
   }

   // 2. Boundary conditions
   const int nbdr = pmesh.bdr_attributes.Size() ? pmesh.bdr_attributes.Max() : 0;
   vector<Array<int>> ess_marker(nf);
   for (int f = 0; f < nf; f++) { ess_marker[f].SetSize(nbdr); ess_marker[f] = 0; }
   if (!pb.periodic)
   {
      for (int a = 1; a <= nbdr; a++)
      {
         for (int i = 0; i < dim; i++)
         {
            if (pb.wall == 1 || NormalDir(dim, a) == i) { ess_marker[1 + i][a - 1] = 1; }
         }
      }
      for (auto &bc : pb.y5_bc) { ess_marker[dim + 1][bc.first - 1] = 1; }
   }

   // 3. Initial condition: L2 projection of rho0, u0/theta0, -1/theta0, then
   //    the Dirichlet values on the boundary control points.
   Array<int> offsets(nf + 1);
   offsets[0] = 0;
   for (int f = 0; f < nf; f++) { offsets[f + 1] = offsets[f] + fes.GetTrueVSize(); }
   BlockVector X(offsets);
   X = 0.0;
   {
      Vector tmp;
      FunctionCoefficient rc([&](const Vector &x) { return pb.rho0(x, pb.prm.We); });
      proj.Project(rc, tmp);
      X.GetBlock(0) = tmp;
      for (int i = 0; i < dim; i++)
      {
         FunctionCoefficient uc([&, i](const Vector &x)
         {
            Vector u(dim);
            pb.u0(x, u);
            return u(i)/pb.theta0(x);
         });
         proj.Project(uc, tmp);
         X.GetBlock(1 + i) = tmp;
      }
      FunctionCoefficient yc([&](const Vector &x) { return -1.0/pb.theta0(x); });
      proj.Project(yc, tmp);
      X.GetBlock(dim + 1) = tmp;
      // Device runs: the blocks were written through aliases (no-op on the
      // host)
      X.SyncFromBlocks();
   }
   // Dirichlet values (u = 0 or u.n = 0, Y5 data) on the boundary dofs
   if (!pb.periodic)
   {
      for (int i = 0; i < dim; i++)
      {
         Array<int> list;
         fes.GetEssentialTrueDofs(ess_marker[1 + i], list);
         for (int j : list) { X.GetBlock(1 + i)(j) = 0.0; }
      }
      for (auto &bc : pb.y5_bc)
      {
         Array<int> mk(nbdr), list;
         mk = 0;
         mk[bc.first - 1] = 1;
         fes.GetEssentialTrueDofs(mk, list);
         Vector x(dim);
         for (int j : list)
         {
            for (int d = 0; d < dim; d++) { x(d) = gc[d](j); }
            X.GetBlock(dim + 1)(j) = bc.second(x);
         }
      }
   }

   // 4. Form and integrator
   auto make_integrator = [&]()
   {
      VaporIntegrator *integ = new VaporIntegrator(pb.prm, nq);
      integ->SetCache(shape_cache);
      if (pb.name == "mms")
      {
         const VaporParams &p = integ->GetParams();
         // t is t_{n+1/2} and p.dt = Dt/2. Default: forcing at t_{n+1/2};
         // -srcq 1: trapezoidal average of t_n and t_{n+1} (diagnostic).
         integ->SetSource([&p, src_quad](const Vector &x, real_t t, double *src)
         {
            double f[3], g[3];
            if (src_quad == 0)
            {
               mms_forcing(x(0), t, p.mu0, p.We, p.k0, p.gamma, f);
            }
            else
            {
               mms_forcing(x(0), t - p.dt, p.mu0, p.We, p.k0, p.gamma, f);
               mms_forcing(x(0), t + p.dt, p.mu0, p.We, p.k0, p.gamma, g);
               for (int i = 0; i < 3; i++) { f[i] = 0.5*(f[i] + g[i]); }
            }
            src[0] = f[0]; src[1] = f[1]; src[2] = f[2];
         });
      }
      return integ;
   };
   VaporIntegrator *integ = make_integrator();
   Array<ParFiniteElementSpace *> spaces(nf);
   spaces = &fes;
   ParBlockTimeDepNonlinearForm form(spaces);
   form.AddTimeDepDomainIntegrator(integ);
   Array<Array<int> *> markers(nf);
   Array<Vector *> rhs(nf);
   for (int f = 0; f < nf; f++) { markers[f] = &ess_marker[f]; rhs[f] = nullptr; }
   form.SetEssentialBC(markers, rhs);
   if (use_ceed || check_ceed) { form.UseCeed(); }

   // 5. V_0 from (155) at Y_{n+1} = Y_n = Y_0: the auxiliary residual is
   //    M V - rhs(Y_0), so with V = 0 and k = 0, M V_0 = -R_V.
   {
      X.GetBlock(nf - 1) = 0.0;
      form.SetTimeAndStep(0.0, 1.0);
      form.SetInitialSolution(X);
      BlockVector k(offsets), R(offsets);
      k = 0.0;
      form.Mult(k, R);
      R.SyncToBlocks();
      Vector b(R.GetBlock(nf - 1));
      b.Neg();
      Vector V0;
      proj.Solve(b, V0);
      X.GetBlock(nf - 1) = V0;
      X.SyncFromBlocks();
   }

   if (strlen(load_file))
   {
      ifstream in(string(load_file) + "." + to_string(myid), ios::binary);
      MFEM_VERIFY(in.good(), "cannot open " << load_file);
      int sz = 0;
      in.read((char *) &sz, sizeof(int));
      MFEM_VERIFY(sz == X.Size(), "size mismatch in " << load_file);
      in.read((char *) X.HostWrite(), sizeof(real_t)*sz);
      X.SyncToBlocks();
   }

   // 6. Solvers
   MonolithicPreconditioner mpc(prec, ilu_k);
   CountingGMRES gmres(MPI_COMM_WORLD);
   gmres.iterative_mode = false;
   gmres.SetRelTol(lin_rtol);
   gmres.SetAbsTol(lin_atol);
   gmres.SetMaxIter(lin_maxit);
   gmres.SetKDim(kdim);
   gmres.SetPrintLevel(print_level > 1 ? 1 : -1);
   gmres.SetPreconditioner(mpc);

   CountingNewton newton(MPI_COMM_WORLD);
   newton.iterative_mode = true;
   newton.SetRelTol(newton_rtol);
   newton.SetAbsTol(newton_atol);
   newton.SetMaxIter(newton_maxit);
   newton.SetPrintLevel(print_level > 0 ? 1 : -1);
   newton.SetSolver(gmres);

   BlockEvolution evo(form, newton);
   evo.SetComputeBoundaryFlux(false);

   if (check_ceed)
   {
      // libCEED vs CPU integrator: residual and Jacobian action at the IC
      // (with V0), random rates and directions, for several dt
      ParBlockTimeDepNonlinearForm cform(spaces);
      cform.AddTimeDepDomainIntegrator(make_integrator());
      cform.SetEssentialBC(markers, rhs);
      int fails = 0;
      auto rel = [&](const Vector &a, const Vector &b)
      {
         Vector d(a);
         d -= b;
         return sqrt(InnerProduct(MPI_COMM_WORLD, d, d)/
                     InnerProduct(MPI_COMM_WORLD, a, a));
      };
      if (root)
      {
         mfem::out << "libCEED operator groups: "
                   << form.GetCeedOperator(0)->GetNumGroups() << endl;
      }
      for (real_t dtc : {1e-3, 0.1, 1.0})
      {
         BlockVector k(offsets), v(offsets), r1(offsets), r2(offsets);
         // Rates small enough to keep the levels n, n+1 admissible
         k.Randomize(seed + 1 + myid); k -= 0.5; k *= 0.01/dtc;
         v.Randomize(seed + 2 + myid); v -= 0.5;
         for (int f = 0; f < nf; f++)
         {
            Array<int> list;
            fes.GetEssentialTrueDofs(ess_marker[f], list);
            for (int j : list) { k.GetBlock(f)(j) = 0.0; v.GetBlock(f)(j) = 0.0; }
         }
         for (ParBlockTimeDepNonlinearForm *fm : {&form, &cform})
         {
            fm->SetTimeAndStep(0.3, dtc);
            fm->SetInitialSolution(X);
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

   if (check_jac)
   {
      // Finite-difference check of the assembled Jacobian (w.r.t. the rate)
      // at the initial condition, random rate k and direction v.
      int fails = 0;
      for (real_t dtc : {1e-3, 0.1})
      {
         form.SetTimeAndStep(0.3, dtc);
         form.SetInitialSolution(X);
         BlockVector k(offsets), v(offsets), r1(offsets), r2(offsets),
                     Jv(offsets);
         // Rates small enough to keep the levels n, n+1 admissible
         k.Randomize(seed + 1 + myid); k -= 0.5; k *= 0.01/dtc;
         v.Randomize(seed + 2 + myid); v -= 0.5;
         // Zero the essential entries (the form keeps them fixed)
         for (int f = 0; f < nf; f++)
         {
            Array<int> list;
            fes.GetEssentialTrueDofs(ess_marker[f], list);
            for (int j : list) { k.GetBlock(f)(j) = 0.0; v.GetBlock(f)(j) = 0.0; }
         }
         Operator &J = form.GetGradient(k);
         J.Mult(v, Jv);
         if (root) { mfem::out << "Jacobian FD check, dt = " << dtc << endl; }
         real_t prev = 0.0, best = 1e300;
         for (real_t eps : {1e-3, 1e-4, 1e-5, 1e-6, 1e-7})
         {
            BlockVector kp(k), km(k);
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

   unique_ptr<ODESolver> ode(ODESolver::Select(ode_type));
   ode->Init(evo);

   // 7. Output
   Array<ParGridFunction *> Y(nf);
   const char *fname[] = {"Y1_rho", "Y2", "Y3", "Y4", "Y5", "V"};
   vector<string> names;
   for (int f = 0; f < nf; f++)
   {
      Y[f] = new ParGridFunction(&fes);
      if (f == 0) { names.push_back("rho"); }
      else if (f <= dim) { names.push_back(string("u_over_theta_") + char('x' + f - 1)); }
      else if (f == dim + 1) { names.push_back("minus_inv_theta"); }
      else { names.push_back("V"); }
   }
   (void) fname;
   auto update_fields = [&]()
   {
      for (int f = 0; f < nf; f++) { Y[f]->SetFromTrueDofs(X.GetBlock(f)); }
   };
   update_fields();
   ParGridFunction theta_gf(&fes);
   unique_ptr<ParaViewDataCollection> pv;
   if (paraview)
   {
      pv.reset(new ParaViewDataCollection(string(out_prefix) + "_pv", &pmesh));
      pv->SetLevelsOfDetail(order);
      pv->SetHighOrderOutput(true);
      pv->SetDataFormat(VTKFormat::BINARY);
      for (int f = 0; f < nf; f++) { pv->RegisterField(names[f], Y[f]); }
      pv->RegisterField("theta_cp", &theta_gf);
   }
   int cycle = 0;
   auto save = [&](real_t t)
   {
      if (dim >= 2)
      {
         ostringstream f;
         f << out_prefix << "_knots_" << setfill('0') << setw(4) << cycle << ".dat";
         WriteKnotValues(Y, N, pb.L, f.str(), t);
      }
      if (dim == 2)
      {
         // Line sample through the centre, y = 0.5 L1 (Fig. 12)
         const int np = 4001;
         DenseMatrix pts(2, np), vals;
         for (int i = 0; i < np; i++)
         {
            pts(0, i) = std::min(i*pb.L[0]/(np - 1), pb.L[0]*(1 - 1e-12));
            pts(1, i) = 0.5*pb.L[1];
         }
         SampleLine(pmesh, Y, pts, vals);
         if (root)
         {
            ostringstream f;
            f << out_prefix << "_line_" << setfill('0') << setw(4) << cycle << ".dat";
            ofstream o(f.str());
            o << setprecision(12) << "# t = " << t << ", y = " << 0.5*pb.L[1]
              << "\n# x rho theta\n";
            for (int i = 0; i < np; i++)
            {
               o << pts(0, i) << " " << vals(0, i) << " " << -1.0/vals(dim + 1, i)
                 << "\n";
            }
         }
      }
      if (dim == 1)
      {
         // 1D profiles at the knots
         const int np = N[0] + 1;
         DenseMatrix pts(1, np), vals;
         for (int i = 0; i < np; i++) { pts(0, i) = std::min(i*pb.L[0]/N[0], pb.L[0]*(1 - 1e-12)); }
         SampleLine(pmesh, Y, pts, vals);
         if (root)
         {
            ostringstream f;
            f << out_prefix << "_profile_" << setfill('0') << setw(4) << cycle << ".dat";
            ofstream o(f.str());
            o << setprecision(12) << "# t = " << t << "\n# x rho u theta V\n";
            for (int i = 0; i < np; i++)
            {
               const real_t th = -1.0/vals(2, i);
               o << pts(0, i) << " " << vals(0, i) << " " << th*vals(1, i)
                 << " " << th << " " << vals(3, i) << "\n";
            }
         }
      }
      if (pv)
      {
         const real_t *y5 = Y[dim + 1]->HostRead();
         real_t *th = theta_gf.HostWrite();
         for (int i = 0; i < theta_gf.Size(); i++) { th[i] = -1.0/y5[i]; }
         pv->SetCycle(cycle);
         pv->SetTime(t);
         pv->Save();
      }
      cycle++;
   };

   Monitor monitor(fes, integ->GetParams(), nq);
   monitor.Open(string(out_prefix) + "_stats.dat");
   real_t t = 0.0;
   Stats st = monitor.Compute(Y);
   monitor.Write(0, t, st, 0, 0);
   save(t);
   const Stats st0 = st;
   if (root)
   {
      mfem::out << "step 0: H " << setprecision(12) << st.H << ", E " << st.E
                << ", mass " << st.mass << ", rho in [" << setprecision(6)
                << st.rmin << ", " << st.rmax << "], theta in [" << st.tmin
                << ", " << st.tmax << "]" << endl;
   }

   tic_toc.Clear();
   tic_toc.Start();
   int n_increase = 0;
   real_t max_rel_increase = 0.0;
   real_t max_mass_dev = 0.0, max_mom_dev = 0.0;
   bool failed = false;
   long step = 0;
   real_t next_snap = snap_dt;
   Vector Vold;
   StopWatch sw_mon;
   for (step = 1; step <= nsteps; step++)
   {
      Vold = X.GetBlock(nf - 1);
      ode->Step(X, t, pb.dt);
      X.SyncToBlocks();   // device runs: X may have changed on the device
      // V lives at n+1/2: x holds 2 V_{n+1/2} - V_n after the step.
      Vector &Vb = X.GetBlock(nf - 1);
      Vb += Vold;
      Vb *= 0.5;
      X.SyncFromBlocks();
      t = step*pb.dt;   // no accumulated round-off in t
      const bool conv = newton.GetConverged();
      update_fields();
      const real_t H_prev = st.H;
      sw_mon.Start();
      st = monitor.Compute(Y);
      sw_mon.Stop();
      monitor.Write(int(step), t, st, newton.last_its, gmres.its);
      if (st.H > H_prev)
      {
         n_increase++;
         max_rel_increase = std::max(max_rel_increase, (st.H - H_prev)/fabs(H_prev));
      }
      max_mass_dev = std::max(max_mass_dev, fabs(st.mass - st0.mass));
      for (int i = 0; i < dim; i++)
      {
         max_mom_dev = std::max(max_mom_dev, fabs(st.mom[i] - st0.mom[i]));
      }
      if (root && (step % 100 == 0 || print_level > 0 || !conv))
      {
         mfem::out << "step " << step << ": t " << t << ", H " << setprecision(12)
                   << st.H << ", E " << st.E << setprecision(6) << ", rho in ["
                   << st.rmin << ", " << st.rmax << "], theta in [" << st.tmin
                   << ", " << st.tmax << "], |u|max " << st.umax << ", newton "
                   << newton.last_its << " (total " << newton.its << "), gmres "
                   << gmres.its << ", wall " << tic_toc.RealTime() << " s"
                   << endl;
      }
      if (!conv)
      {
         if (root)
         {
            mfem::out << "Newton did not converge at step " << step << " (t = "
                      << t << ")" << endl;
         }
         if (stop_on_fail) { failed = true; break; }
      }
      if ((snap_dt > 0 && t >= next_snap - 1e-12*pb.dt) ||
          (snap_dt <= 0 && vis_every > 0 && step % vis_every == 0))
      {
         save(t);
         if (snap_dt > 0) { while (next_snap <= t + 1e-12*pb.dt) { next_snap += snap_dt; } }
      }
      if (max_wall > 0.0 && tic_toc.RealTime() > max_wall)
      {
         if (root) { mfem::out << "Wall-time limit reached." << endl; }
         break;
      }
      int stop = 0;
      if (root && step % 10 == 0) { stop = ifstream(string(out_prefix) + "_STOP").good(); }
      MPI_Bcast(&stop, 1, MPI_INT, 0, MPI_COMM_WORLD);
      if (stop)
      {
         if (root) { mfem::out << "Stop file found." << endl; }
         break;
      }
   }
   const long steps_done = std::min(step, nsteps);
   save(t);

   // 9. Errors
   if (pb.name == "mms")
   {
      const real_t te = t;
      FunctionCoefficient e1([te](const Vector &x) { return mms_rho(x(0), te); });
      FunctionCoefficient e2([te](const Vector &x)
      { return mms_u(x(0), te)/mms_theta(x(0), te); });
      FunctionCoefficient e3([te](const Vector &x) { return -1.0/mms_theta(x(0), te); });
      VectorFunctionCoefficient g1(1, [te](const Vector &x, Vector &g)
      { g(0) = mms_rho_x(x(0), te); });
      VectorFunctionCoefficient g2(1, [te](const Vector &x, Vector &g)
      {
         const real_t th = mms_theta(x(0), te);
         g(0) = mms_u_x(x(0), te)/th - mms_u(x(0), te)*mms_theta_x(x(0), te)/(th*th);
      });
      VectorFunctionCoefficient g3(1, [te](const Vector &x, Vector &g)
      {
         const real_t th = mms_theta(x(0), te);
         g(0) = mms_theta_x(x(0), te)/(th*th);
      });
      const IntegrationRule *irs[Geometry::NumGeom];
      for (int i = 0; i < Geometry::NumGeom; i++)
      {
         irs[i] = &IntRules.Get(i, 2*order + 6);
      }
      const real_t l2[3] = {Y[0]->ComputeL2Error(e1, irs), Y[1]->ComputeL2Error(e2, irs),
                            Y[2]->ComputeL2Error(e3, irs)
                           };
      const real_t h1[3] = {Y[0]->ComputeGradError(&g1, irs),
                            Y[1]->ComputeGradError(&g2, irs),
                            Y[2]->ComputeGradError(&g3, irs)
                           };
      if (root)
      {
         mfem::out << setprecision(6) << "MMS errors at t = " << te << ": L2 "
                   << l2[0] << " " << l2[1] << " " << l2[2] << ", H1-semi "
                   << h1[0] << " " << h1[1] << " " << h1[2] << endl;
         ofstream o(string(out_prefix) + "_errors.dat");
         o << setprecision(12) << pb.dt << " " << l2[0] << " " << l2[1] << " "
           << l2[2] << " " << h1[0] << " " << h1[1] << " " << h1[2] << "\n";
      }
   }
   if (strlen(save_file))
   {
      ofstream o(string(save_file) + "." + to_string(myid), ios::binary);
      const int sz = X.Size();
      o.write((const char *) &sz, sizeof(int));
      o.write((const char *) X.HostRead(), sizeof(real_t)*sz);
   }
   if (strlen(ref_file))
   {
      ifstream in(string(ref_file) + "." + to_string(myid), ios::binary);
      MFEM_VERIFY(in.good(), "cannot open the reference file");
      int sz = 0;
      in.read((char *) &sz, sizeof(int));
      MFEM_VERIFY(sz == X.Size(), "reference size mismatch");
      Vector Xr(sz);
      in.read((char *) Xr.GetData(), sizeof(real_t)*sz);
      BlockVector D(offsets);
      subtract(X, Xr, D);
      D.SyncToBlocks();
      real_t err[VAPOR_MAX_NF];
      Vector MD(fes.GetTrueVSize());
      for (int f = 0; f < nf; f++)
      {
         proj.Mass().Mult(D.GetBlock(f), MD);
         err[f] = sqrt(fabs(InnerProduct(MPI_COMM_WORLD, MD, D.GetBlock(f))));
      }
      if (root)
      {
         mfem::out << setprecision(6) << "L2 difference to the reference at t = "
                   << t << ":";
         for (int f = 0; f < nf; f++) { mfem::out << " " << err[f]; }
         mfem::out << endl;
         ofstream o(string(out_prefix) + "_refdiff.dat");
         o << setprecision(12) << pb.dt;
         for (int f = 0; f < nf; f++) { o << " " << err[f]; }
         o << "\n";
      }
   }

   if (root)
   {
      mfem::out << setprecision(10) << "Done: " << steps_done << " steps, t = "
                << t << ", wall " << tic_toc.RealTime() << " s\n"
                << "  Newton: " << newton.calls << " solves, " << newton.its
                << " iterations (" << (newton.calls ? real_t(newton.its)/newton.calls : 0)
                << " per step), " << newton.fails << " not converged; GMRES: "
                << gmres.its << " iterations ("
                << (newton.its ? real_t(gmres.its)/newton.its : 0.0)
                << " per Newton it), " << gmres.fails << " not converged\n"
                << "  time: GMRES " << gmres.sw.RealTime()
                << " s (incl. preconditioner application), preconditioner "
                << "setup " << mpc.sw_setup.RealTime() << " s, monitor "
                << sw_mon.RealTime() << " s\n"
                << "  final: H " << st.H << ", E " << st.E << " (E - E0 = "
                << st.E - st0.E << "), mass " << st.mass << ", rho in ["
                << st.rmin << ", " << st.rmax << "], theta in [" << st.tmin
                << ", " << st.tmax << "]\n"
                << "  max |mass - mass0| = " << max_mass_dev
                << ", max |mom - mom0| = " << max_mom_dev << "\n"
                << "  entropy increased in " << n_increase << " steps"
                << (n_increase ? "" : " (monotone entropy decay)");
      if (n_increase) { mfem::out << ", max relative increase " << max_rel_increase; }
      mfem::out << endl;
   }
   for (int f = 0; f < nf; f++) { delete Y[f]; }
   return failed ? 2 : 0;
}
