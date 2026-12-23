// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
//   _____  ______      ____  __  _____
//   |  __ \|  _ \ \    / /  \/  |/ ____|
//   | |__) | |_) \ \  / /| \  / | (___
//   |  _  /|  _ < \ \/ / | |\/| |\___ \
//   | | \ \| |_) | \  /  | |  | |____) |
//   |_|  \_\____/   \/   |_|  |_|_____/
//
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------
//
// Single-phase RBVMS solver with an H(div) velocity on single-patch NURBS
// meshes.
//
// The method is the RBVMS formulation of miniapps/fluids/rbvms; the velocity
// is in NURBS_HDivFECollection(p) and the pressure in the compatible
// NURBSFECollection(p), as in miniapps/nurbs/nurbs_stokes.cpp and
// rbvms-ls/rbvms-ls-hdiv.cpp, so that div(V_h) = Q_h and the discrete
// velocity is exactly divergence free. Differences with rbvms:
//  - No PSPG: the continuity equation is plain Galerkin.
//  - The normal velocity is strong on all boundaries and keeps its initial
//    value. The tangential velocity is imposed weakly (Nitsche, --weak-bdr)
//    or free (slip, --slip-bdr).
//  - Block LU preconditioner with a scaled pressure mass matrix for the Schur
//    complement (rbvms-ls-hdiv).
// The physics is in qf_rbvms_hdiv.h (pointwise, shared with libCEED).
//
// Sample runs: see README.md.

#include "mfem.hpp"
#include "integrator.hpp"
#include "problems.hpp"
#include "mesh_util.hpp"
#include "tudship-util.hpp"

#include <fstream>
#include <memory>

using namespace std;
using namespace mfem;
using namespace rbvms_hdiv;

namespace
{

// Check the boundary lists: in range and at most once
void CheckBoundaries(Array<bool> &bnd_flags, const Array<int> &bc_bnds)
{
   for (int b = 0; b < bc_bnds.Size(); b++)
   {
      const int bnd = bc_bnds[b];
      MFEM_VERIFY(bnd > 0 && bnd < bnd_flags.Size(), "Boundary out of range.");
      MFEM_VERIFY(!bnd_flags[bnd], "Boundary specified more than once.");
      bnd_flags[bnd] = true;
   }
}

// Residual monitor that also counts the iterations of all solves
class CountingResidualMonitor : public GeneralResidualMonitor
{
public:
   int total_its = 0;
   CountingResidualMonitor(const std::string &prefix_, int print_iv)
      : GeneralResidualMonitor(prefix_, print_iv) { }
   void MonitorResidual(int it, real_t norm, const Vector &r,
                        bool final) override
   {
      GeneralResidualMonitor::MonitorResidual(it, norm, r, final);
      if (final) { total_its += it; }
   }
};

/** Errors of the velocity (L2, H1 seminorm) and of the pressure (L2, after
    removing the mean of both) with respect to the exact solution of
    @a problem, with a rule of order 2p+4. */
void ComputeErrors(const ParGridFunction &x_u, const ParGridFunction &x_p,
                   const Problem &problem, real_t &err_u, real_t &err_gu,
                   real_t &err_p)
{
   ParFiniteElementSpace &u_space = *x_u.ParFESpace();
   ParFiniteElementSpace &p_space = *x_p.ParFESpace();
   ParMesh &pmesh = *u_space.GetParMesh();
   const int dim = pmesh.Dimension();
   Array<int> dofs;
   Vector el_u, el_p, sh_p, x(dim), u(dim), ue(dim);
   DenseMatrix shu, gu(dim), ge(dim);
   DenseTensor dshu;

   // Means of p_h and p_exact, area
   real_t loc[3] = {0.0, 0.0, 0.0}, glob[3];
   for (int pass = 0; pass < 2; pass++)
   {
      real_t eu = 0.0, egu = 0.0, ep = 0.0;
      const real_t pm = pass ? glob[0]/glob[2] : 0.0;
      const real_t pe = pass ? glob[1]/glob[2] : 0.0;
      for (int e = 0; e < pmesh.GetNE(); e++)
      {
         const FiniteElement &fu = *u_space.GetFE(e);
         const FiniteElement &fp = *p_space.GetFE(e);
         ElementTransformation &T = *pmesh.GetElementTransformation(e);
         u_space.GetElementVDofs(e, dofs);
         x_u.GetSubVector(dofs, el_u);
         p_space.GetElementVDofs(e, dofs);
         x_p.GetSubVector(dofs, el_p);
         shu.SetSize(fu.GetDof(), dim);
         dshu.SetSize(fu.GetDof(), dim, dim);
         sh_p.SetSize(fp.GetDof());
         const IntegrationRule &ir =
            IntRules.Get(fu.GetGeomType(), 2*fu.GetOrder() + 4);
         for (int q = 0; q < ir.GetNPoints(); q++)
         {
            const IntegrationPoint &ip = ir.IntPoint(q);
            T.SetIntPoint(&ip);
            const real_t w = ip.weight*T.Weight();
            T.Transform(ip, x);
            fp.CalcPhysShape(T, sh_p);
            const real_t ph = sh_p*el_p, px = problem.Pressure(x);
            if (pass == 0)
            {
               loc[0] += w*ph; loc[1] += w*px; loc[2] += w;
               continue;
            }
            fu.CalcPhysVShape(T, shu);
            fu.CalcPhysDVShape(T, dshu);
            shu.MultTranspose(el_u, u);
            gu = 0.0;
            for (int a = 0; a < fu.GetDof(); a++)
               for (int i = 0; i < dim; i++)
                  for (int j = 0; j < dim; j++)
                  {
                     gu(i,j) += el_u(a)*dshu(a,i,j);
                  }
            problem.Velocity(x, 0.0, ue);
            problem.VelocityGradient(x, ge);
            u -= ue;
            gu -= ge;
            eu += w*(u*u);
            egu += w*gu.FNorm2();
            ep += w*pow((ph - pm) - (px - pe), 2);
         }
      }
      if (pass == 0)
      {
         MPI_Allreduce(loc, glob, 3, MPITypeMap<real_t>::mpi_type, MPI_SUM,
                       pmesh.GetComm());
      }
      else
      {
         real_t l[3] = {eu, egu, ep}, g[3];
         MPI_Allreduce(l, g, 3, MPITypeMap<real_t>::mpi_type, MPI_SUM,
                       pmesh.GetComm());
         err_u = sqrt(g[0]); err_gu = sqrt(g[1]); err_p = sqrt(g[2]);
      }
   }
}

/** Maximum of |div u_h| over the points of a rule of order 2p+2 (in
    addition to the L2 norm from GridFunction::ComputeDivError). */
real_t MaxDiv(const ParGridFunction &x_u)
{
   ParFiniteElementSpace &fes = *x_u.ParFESpace();
   ParMesh &pmesh = *fes.GetParMesh();
   Array<int> dofs;
   Vector el, div;
   real_t m = 0.0;
   for (int e = 0; e < pmesh.GetNE(); e++)
   {
      const FiniteElement &fe = *fes.GetFE(e);
      ElementTransformation &T = *pmesh.GetElementTransformation(e);
      fes.GetElementVDofs(e, dofs);
      x_u.GetSubVector(dofs, el);
      div.SetSize(fe.GetDof());
      const IntegrationRule &ir = GetRule(fe.GetGeomType(), fe.GetOrder());
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         T.SetIntPoint(&ir.IntPoint(q));
         fe.CalcPhysDivShape(T, div);
         m = std::max(m, std::abs(div*el));
      }
   }
   real_t g;
   MPI_Allreduce(&m, &g, 1, MPITypeMap<real_t>::mpi_type, MPI_MAX,
                 pmesh.GetComm());
   return g;
}

/** Check the Jacobian of @a form at the rate @a k against central finite
    differences of the residual, in a random direction (zero at the
    essential dofs). Returns the relative difference. */
real_t CheckJacobian(ParBlockTimeDepNonlinearForm &form, const Vector &k,
                     const Array<int> &ess_tdofs, real_t eps)
{
   const int n = k.Size();
   Vector d(n), kp(n), km(n), rp(n), rm(n), jd(n), fd(n);
   d.Randomize(1 + Mpi::WorldRank());
   d -= 0.5;
   for (int i = 0; i < ess_tdofs.Size(); i++) { d(ess_tdofs[i]) = 0.0; }
   add(k, eps, d, kp);
   add(k, -eps, d, km);
   form.Mult(kp, rp);
   form.Mult(km, rm);
   subtract(1.0/(2*eps), rp, rm, fd);
   form.GetGradient(k).Mult(d, jd);
   for (int i = 0; i < ess_tdofs.Size(); i++)
   {
      jd(ess_tdofs[i]) = fd(ess_tdofs[i]) = 0.0;
   }
   const real_t nfd = sqrt(InnerProduct(MPI_COMM_WORLD, fd, fd));
   jd -= fd;
   const real_t nd = sqrt(InnerProduct(MPI_COMM_WORLD, jd, jd));
   return nd/nfd;
}

/** Compare the residual and the Jacobian action of @a form_a and @a form_b
    (the libCEED and the CPU evaluation) at the rate @a k in a random
    direction. Returns the relative differences in @a res and @a jac. */
void CompareForms(ParBlockTimeDepNonlinearForm &form_a,
                  ParBlockTimeDepNonlinearForm &form_b, const Vector &k,
                  real_t &res, real_t &jac)
{
   const int n = k.Size();
   Vector d(n), ra(n), rb(n);
   d.Randomize(3 + Mpi::WorldRank());
   d -= 0.5;
   auto rel = [](Vector &a, const Vector &b)
   {
      const real_t nb = sqrt(InnerProduct(MPI_COMM_WORLD, b, b));
      a -= b;
      return sqrt(InnerProduct(MPI_COMM_WORLD, a, a))/nb;
   };
   form_a.Mult(k, ra);
   form_b.Mult(k, rb);
   res = rel(ra, rb);
   form_a.GetGradient(k).Mult(d, ra);
   form_b.GetGradient(k).Mult(d, rb);
   jac = rel(ra, rb);
}

} // anonymous namespace

int main(int argc, char *argv[])
{
   // Initialize MPI and HYPRE and print info
   Mpi::Init(argc, argv);
   Hypre::Init();
   printParallelInfo();

   // Parse command-line options.
   OptionsParser args(argc, argv);

   // Mesh and discretization parameters
   const char *mesh_file = "../data/square-nurbs.mesh";
   const char *ref_file  = "";
   int order = 1;
   int ref_levels = 0;
   real_t distort = 0.0;
   args.AddOption(&mesh_file, "-m", "--mesh",
                  "Single-patch NURBS mesh file to use.");
   args.AddOption(&ref_file, "-rf", "--ref-file",
                  "File with refinement data");
   args.AddOption(&ref_levels, "-r", "--refine",
                  "Number of times to refine the mesh uniformly.");
   args.AddOption(&distort, "-dist", "--distort",
                  "Curve a 2D unit-square NURBS mesh before refining: the\n\t"
                  "geometry is raised to order 2 and the control points are\n\t"
                  "moved by a (sin(pi X) sin(pi Y), sin(pi X) sin(2 pi Y)).");
   args.AddOption(&order, "-o", "--order",
                  "Order of the pressure NURBS space; the H(div) velocity\n\t"
                  "space is one order higher in its own direction.");

   // Problem and physical parameters
   int problem_type = 1;
   real_t rho = 1.0, mu = 0.01;
   Array<int> weak_bdr, slip_bdr;
   args.AddOption(&problem_type, "-p", "--problem",
                  "Problem:\n\t"
                  " 1: lid-driven cavity (unit square)\n\t"
                  " 2: manufactured steady solution (2D)\n\t"
                  " 3: lid-driven cavity, regularized lid 16 x^2 (1-x)^2");
   args.AddOption(&rho, "-rho", "--density", "Density.");
   args.AddOption(&mu, "-mu", "--viscosity", "Dynamic viscosity.");
   args.AddOption(&weak_bdr, "-wbc", "--weak-bdr",
                  "Boundaries where the tangential velocity is imposed\n\t"
                  "weakly (Nitsche). The normal velocity is strong on all\n\t"
                  "boundaries and keeps its initial value.");
   args.AddOption(&slip_bdr, "-slip", "--slip-bdr",
                  "Boundaries where the tangential velocity is free (slip).");

   // Formulation
   HdivParams prm;
   prm.dt = 0.0; prm.rho = 1.0; prm.mu = 0.01;
   prm.Cd = 24.0; prm.Ct = 1.0; prm.Cb = 8.0;
   prm.dim = 0; prm.hess = 1; prm.form = 0; prm.pad = 0;
   bool hess = true;
   args.AddOption(&prm.form, "-form", "--formulation",
                  "0: RBVMS of miniapps/fluids/rbvms (default),\n\t"
                  "1: SUPG form of rbvms-ls-hdiv (use with -no-hess -cd 6\n\t"
                  "   -cb 12 to reproduce rbvms-ls-hdiv).");
   args.AddOption(&prm.Cd, "-cd", "--tau-cd",
                  "Diffusive constant of tau_m (rbvms: 24).");
   args.AddOption(&prm.Ct, "-ct", "--tau-ct",
                  "Temporal constant of tau_m (rbvms: 1).");
   args.AddOption(&prm.Cb, "-cb", "--weak-penalty",
                  "Penalty constant of the weak boundary condition "
                  "(rbvms: 8).");
   args.AddOption(&hess, "-hess", "--hessian", "-no-hess", "--no-hessian",
                  "Viscous term (velocity Hessian) in the strong residual.");

   // Time stepping params
   int ode_solver_type = 21;
   real_t t_final = 10.0;
   real_t dt = 0.01;
   args.AddOption(&ode_solver_type, "-s", "--ode-solver",
                  ODESolver::ImplicitTypes.c_str());
   args.AddOption(&t_final, "-tf", "--t-final",
                  "Final time; start time is 0.");
   args.AddOption(&dt, "-dt", "--dt", "Time step.");

   // Solver parameters
   real_t GMRES_RelTol = 1e-6;
   int    GMRES_MaxIter = 500;
   real_t Newton_RelTol = 1e-3;
   real_t Newton_AbsTol = 1e-10;
   int    Newton_MaxIter = 10;
   int    precond = 1;
   int    Mom_Prec = 0;
   int    Schur_Scaling = 1;
   real_t Schur_RelTol = 1e-4;
   int    Schur_MaxIter = 100;
   args.AddOption(&GMRES_RelTol, "-lt", "--linear-tolerance",
                  "Relative tolerance for the FGMRES solver.");
   args.AddOption(&GMRES_MaxIter, "-li", "--linear-itermax",
                  "Maximum iteration count for the FGMRES solver.");
   args.AddOption(&Newton_RelTol, "-nt", "--newton-tolerance",
                  "Relative tolerance for the Newton solver, per block.");
   args.AddOption(&Newton_AbsTol, "-nat", "--newton-abs-tolerance",
                  "Absolute tolerance for the Newton solver, per block.");
   args.AddOption(&Newton_MaxIter, "-ni", "--newton-itermax",
                  "Maximum iteration count for the Newton solver.");
   args.AddOption(&precond, "-pc", "--preconditioner",
                  "Preconditioner of FGMRES: 1 block LU (default), 0 none.");
   args.AddOption(&Mom_Prec, "-mpc", "--momentum-prec",
                  "Preconditioner of the momentum block:\n\t"
                  " 0 = ILU (hypre)\n\t"
                  " 1 = AMG (hypre BoomerAMG)");
   args.AddOption(&Schur_Scaling, "-sc", "--schur-scaling",
                  "Scaling c of the pressure mass matrix M_p(c) that\n\t"
                  "approximates the Schur complement:\n\t"
                  " 0 = dt/mu (Stokes)\n\t"
                  " 1 = dt/(mu + rho h^2/dt) (Stokes + inertia)");
   args.AddOption(&Schur_RelTol, "-slt", "--schur-linear-tolerance",
                  "Relative tolerance for the CG solver of M_p(c).");
   args.AddOption(&Schur_MaxIter, "-sli", "--schur-linear-itermax",
                  "Maximum iteration count for the CG solver of M_p(c).");

   // Device and libCEED
   const char *device_config = "cpu";
   bool use_ceed = false;
   args.AddOption(&device_config, "-d", "--device",
                  "Device configuration string, e.g. cpu, ceed-cpu or "
                  "ceed-cuda (see Device::Configure()).");
   args.AddOption(&use_ceed, "-ceed", "--libceed", "-no-ceed",
                  "--no-libceed",
                  "Evaluate the interior integrator with libCEED (needs a\n\t"
                  "ceed device and -pc 0).");

   // Checks and output
   real_t fd_check = 0.0;
   bool ceed_check = false;
   bool zero_ic = false;
   args.AddOption(&zero_ic, "-zic", "--zero-ic", "-no-zic", "--no-zero-ic",
                  "Start from zero velocity and pressure except for the\n\t"
                  "essential (normal) velocity dofs (to check that the\n\t"
                  "steady state does not depend on the start).");
   real_t dt_vis = -1.0;
   const char *vis_dir = "solution";
   int print_digits = 6;
   args.AddOption(&fd_check, "-fdc", "--fd-check",
                  "If > 0: before each step, check the Jacobian against\n\t"
                  "central differences with this step size.");
   args.AddOption(&ceed_check, "-cc", "--ceed-check", "-no-cc",
                  "--no-ceed-check",
                  "With -ceed: before each step, compare the residual and\n\t"
                  "the Jacobian action with the CPU evaluation (exit code 2\n\t"
                  "if a relative difference exceeds 1e-10).");
   args.AddOption(&dt_vis, "-dtv", "--dt_vis",
                  "Time interval between VisIt outputs (<= 0: only the\n\t"
                  "final solution).");
   args.AddOption(&vis_dir, "-vd", "--vis-dir",
                  "Directory for visualization files.");
   args.AddOption(&print_digits, "-pd", "--print-digits",
                  "Digits of the Newton and FGMRES residual output.");

   args.Parse();
   if (!args.Good())
   {
      if (Mpi::Root()) { args.PrintUsage(cout); }
      return 1;
   }
   if (Mpi::Root()) { args.PrintOptions(cout); }
   MFEM_VERIFY(Mom_Prec == 0 || Mom_Prec == 1,
               "Unknown momentum preconditioner " << Mom_Prec);
   MFEM_VERIFY(Schur_Scaling == 0 || Schur_Scaling == 1,
               "Unknown Schur complement scaling " << Schur_Scaling);
   MFEM_VERIFY(!use_ceed || precond == 0, "-ceed needs -pc 0");
   prm.rho = rho;
   prm.mu = mu;
   prm.hess = hess ? 1 : 0;

   Device device(device_config);
   if (Mpi::Root() && strcmp(device_config, "cpu") != 0) { device.Print(); }

   // Problem
   unique_ptr<Problem> problem;
   switch (problem_type)
   {
      case 1: problem.reset(new LidDrivenCavity); break;
      case 2: problem.reset(new Manufactured); break;
      case 3: problem.reset(new RegularizedCavity); break;
      default: MFEM_ABORT("Unknown problem " << problem_type);
   }
   problem->rho = rho;
   problem->mu = mu;

   // Read the mesh from the given mesh file.
   Mesh mesh(mesh_file, 1, 1);
   const int dim = mesh.Dimension();
   MFEM_VERIFY(mesh.NURBSExt() && mesh.NURBSExt()->GetNP() == 1,
               "rbvms-hdiv needs a single-patch NURBS mesh: NURBS H(div)"
               " spaces support only single patches.");
   MFEM_VERIFY(problem_type != 2 || dim == 2,
               "The manufactured solution is 2D");
   if (distort != 0.0) { DistortNURBSMesh(mesh, distort); }
   if (strlen(ref_file) != 0) { mesh.RefineNURBSFromFile(ref_file); }
   for (int l = 0; l < ref_levels; l++) { mesh.UniformRefinement(); }
   if (Mpi::Root()) { mesh.PrintInfo(); }

   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   mesh.Clear();

   // Boundary conditions
   if (Mpi::Root())
   {
      if (weak_bdr.Size() > 0) { cout << "Weak    = "; weak_bdr.Print(); }
      if (slip_bdr.Size() > 0) { cout << "Slip    = "; slip_bdr.Print(); }
   }
   const int nbdr = pmesh.bdr_attributes.Max();
   Array<bool> bnd_flag(nbdr + 1);
   bnd_flag = true;
   for (int b = 0; b < pmesh.bdr_attributes.Size(); b++)
   {
      bnd_flag[pmesh.bdr_attributes[b]] = false;
   }
   CheckBoundaries(bnd_flag, weak_bdr);
   CheckBoundaries(bnd_flag, slip_bdr);
   for (int b = 0; b < bnd_flag.Size(); b++)
   {
      MFEM_VERIFY(bnd_flag[b],
                  "Not all boundaries have a boundary condition set.");
   }

   // Time integrator
   unique_ptr<ODESolver> ode_solver = ODESolver::Select(ode_solver_type);

   // H(div) velocity and compatible pressure as in nurbs_stokes
   NURBSFECollection p_fec(order);
   NURBS_HDivFECollection u_fec(order, dim);
   ParFiniteElementSpace p_space(&pmesh,
                                 new NURBSExtension(pmesh.NURBSExt(), order),
                                 &p_fec);
   ParFiniteElementSpace u_space(&pmesh, p_space.StealNURBSext(), &u_fec);
   Array<ParFiniteElementSpace *> spaces({&u_space, &p_space});

   const HYPRE_BigInt u_size = u_space.GlobalTrueVSize();
   const HYPRE_BigInt p_size = p_space.GlobalTrueVSize();
   if (Mpi::Root())
   {
      mfem::out << "Number of finite element unknowns:\n";
      mfem::out << "\tVelocity  = " << u_size << endl;
      mfem::out << "\tPressure  = " << p_size << endl;
   }

   Array<int> bOffsets(3);
   bOffsets[0] = 0;
   bOffsets[1] = u_space.GetTrueVSize();
   bOffsets[2] = p_space.GetTrueVSize();
   bOffsets.PartialSum();

   BlockVector xp(bOffsets), xp0(bOffsets);
   ParGridFunction x_u(&u_space), x_p(&p_space);

   // Coefficients
   VectorFunctionCoefficient sol_u(dim, [&](const Vector &x, real_t t,
                                            Vector &u)
   { problem->Velocity(x, t, u); });
   FunctionCoefficient sol_p([&](const Vector &x)
   { return problem->Pressure(x); });
   VectorFunctionCoefficient force(dim, [&](const Vector &x, real_t t,
                                            Vector &f)
   { problem->Force(x, t, f); });

   // Initial condition (t < 0)
   real_t t = 0.0;
   sol_u.SetTime(-1.0);
   x_u.ProjectCoefficient(sol_u);
   x_p.ProjectCoefficient(sol_p);
   x_u.GetTrueDofs(xp.GetBlock(0));
   x_p.GetTrueDofs(xp.GetBlock(1));
   xp.SyncFromBlocks();

   // Visualisation output
   VisItDataCollection vdc("step", &pmesh);
   vdc.SetPrefixPath(vis_dir);
   vdc.SetPrecision(16);
   vdc.RegisterField("u", &x_u);
   vdc.RegisterField("p", &x_p);
   if (dt_vis > 0.0)
   {
      vdc.SetCycle(0);
      vdc.SetTime(0.0);
      vdc.Save();
   }

   // Weak form and evolution
   ParBlockTimeDepNonlinearForm form(spaces);
   RBVMSIntegrator *interior_int = new RBVMSIntegrator(force, prm);
   form.AddTimeDepDomainIntegrator(interior_int);
   if (use_ceed) { form.UseCeed(); }

   // CPU copy of the form for -cc
   ParBlockTimeDepNonlinearForm *form_cpu = nullptr;
   RBVMSIntegrator *cpu_int = nullptr;
   if (use_ceed && ceed_check)
   {
      form_cpu = new ParBlockTimeDepNonlinearForm(spaces);
      cpu_int = new RBVMSIntegrator(force, prm);
      form_cpu->AddTimeDepDomainIntegrator(cpu_int);
   }

   Array<int> weak_marker(nbdr);
   weak_marker = 0;
   for (int b = 0; b < weak_bdr.Size(); b++) { weak_marker[weak_bdr[b]-1] = 1; }
   if (weak_bdr.Size() > 0)
   {
      form.AddTimeDepBdrFaceIntegrator(new WeakBCIntegrator(sol_u, prm),
                                       weak_marker);
   }

   // Normal velocity strong on all boundaries
   Array<int> normal_marker(nbdr), none_marker(nbdr);
   normal_marker = 1;
   none_marker = 0;
   Array<Array<int>*> marker({&normal_marker, &none_marker});
   Array<Vector*> rhs(2);
   rhs = nullptr;
   form.SetEssentialBC(marker, rhs);
   if (form_cpu)
   {
      if (weak_bdr.Size() > 0)
      {
         form_cpu->AddTimeDepBdrFaceIntegrator(new WeakBCIntegrator(sol_u, prm),
                                               weak_marker);
      }
      form_cpu->SetEssentialBC(marker, rhs);
   }
   Array<int> ess_tdofs;
   u_space.GetEssentialTrueDofs(normal_marker, ess_tdofs);
   if (zero_ic)
   {
      Vector xu0(xp.GetBlock(0));
      xp = 0.0;
      for (int i = 0; i < ess_tdofs.Size(); i++)
      {
         xp.GetBlock(0)(ess_tdofs[i]) = xu0(ess_tdofs[i]);
      }
      xp.SyncFromBlocks();
   }

   // Preconditioner
   Solver *pc_mom;
   if (Mom_Prec == 0) { pc_mom = new HypreILU(); }
   else
   {
      HypreBoomerAMG *amg = new HypreBoomerAMG();
      amg->SetPrintLevel(0);
      pc_mom = amg;
   }
   using SchurType = SchurScaleCoefficient::Type;
   SchurScaleCoefficient schur_scale(rho, mu, *interior_int,
                                     Schur_Scaling == 0 ? SchurType::STOKES :
                                     SchurType::INERTIA);
   rbvms_hdiv::JacobianPreconditioner jac_prec(bOffsets, pc_mom, p_space,
                                               schur_scale);
   jac_prec.SetSchurTolerance(Schur_RelTol, Schur_MaxIter);

   // Jacobian solver
   const int print_interval = Mpi::Root() ? 50 : -1;
   CountingResidualMonitor j_monitor("\t\tFGMRES", print_interval);
   FGMRESSolver gmres(MPI_COMM_WORLD);
   gmres.iterative_mode = false;
   gmres.SetRelTol(GMRES_RelTol);
   gmres.SetAbsTol(1e-14);
   gmres.SetMaxIter(GMRES_MaxIter);
   gmres.SetPrintLevel(-1);
   gmres.SetMonitor(j_monitor);
   if (precond) { gmres.SetPreconditioner(jac_prec); }

   // Newton solver
   NewtonSystemSolver newton_solver(MPI_COMM_WORLD, bOffsets);
   newton_solver.iterative_mode = true;
   newton_solver.SetPrintLevel(1);
   newton_solver.SetRelTol(Newton_RelTol);
   newton_solver.SetAbsTol(Newton_AbsTol);
   newton_solver.SetMaxIter(Newton_MaxIter);
   newton_solver.SetSolver(gmres);

   BlockEvolution evo(form, newton_solver);
   evo.SetTime(t);
   ode_solver->Init(evo);
   mfem::out << std::setprecision(print_digits);

   ConstantCoefficient zero(0.0);
   int si = 0, vi = 1;
   int total_newton = 0, total_gmres = 0;
   bool ceed_check_failed = false;
   bool converged = true;
   while (t < t_final - 1e-12*dt)
   {
      if (Mpi::Root())
      {
         line(80);
         cout << std::defaultfloat << std::setprecision(4);
         cout << " step = " << si << endl;
         cout << "   dt = " << dt << endl;
         cout << std::defaultfloat << std::setprecision(6);
         cout << " time = [" << t << ", " << t+dt << "]" << endl;
         line(80);
         cout << std::setprecision(print_digits);
      }

      // Finite-difference check of the Jacobian at the start state, at a
      // random rate (all integrators, essential rows excluded)
      if (fd_check > 0.0)
      {
         interior_int->SetTimeStep(dt);
         form.SetTimeAndStep(t, dt);
         form.SetInitialSolution(xp);
         Vector k(xp.Size());
         k.Randomize(7 + Mpi::WorldRank());
         k -= 0.5;
         for (int i = 0; i < ess_tdofs.Size(); i++) { k(ess_tdofs[i]) = 0.0; }
         const real_t e = CheckJacobian(form, k, ess_tdofs, fd_check);
         if (Mpi::Root())
         {
            cout << std::scientific << std::setprecision(3)
                 << " FD Jacobian check: |J d - FD| / |FD| = " << e << endl
                 << std::defaultfloat << std::setprecision(print_digits);
         }
      }

      // libCEED against CPU at the start state, at a random rate
      if (form_cpu)
      {
         interior_int->SetTimeStep(dt);
         cpu_int->SetTimeStep(dt);
         form.SetTimeAndStep(t, dt);
         form.SetInitialSolution(xp);
         form_cpu->SetTimeAndStep(t, dt);
         form_cpu->SetInitialSolution(xp);
         Vector k(xp.Size());
         k.Randomize(11 + Mpi::WorldRank());
         k -= 0.5;
         for (int i = 0; i < ess_tdofs.Size(); i++) { k(ess_tdofs[i]) = 0.0; }
         real_t er, ej;
         CompareForms(form, *form_cpu, k, er, ej);
         if (!(er < 1e-10 && ej < 1e-10)) { ceed_check_failed = true; }
         if (Mpi::Root())
         {
            cout << std::scientific << std::setprecision(3)
                 << " libCEED check: residual rel diff = " << er
                 << ", Jacobian action rel diff = " << ej << endl
                 << std::defaultfloat << std::setprecision(print_digits);
         }
      }

      xp0 = xp;
      j_monitor.total_its = 0;
      evo.SetTime(t);
      ode_solver->Step(xp, t, dt);
      xp.SyncToBlocks();
      si++;
      const int newton_its = newton_solver.GetNumIterations();
      converged = converged && newton_solver.GetConverged();
      total_newton += newton_its;
      total_gmres += j_monitor.total_its;

      x_u.SetFromTrueDofs(xp.GetBlock(0));
      x_p.SetFromTrueDofs(xp.GetBlock(1));
      const real_t div_u = x_u.ComputeDivError(&zero);
      const real_t max_div = MaxDiv(x_u);
      const real_t cfl = interior_int->GetCFL();

      if (Mpi::Root())
      {
         line(80);
         cout << std::scientific << std::setprecision(6);
         cout << " ||div u||_L2           = " << div_u << endl;
         cout << " max |div u| (qp)       = " << max_div << endl;
         cout << " Newton/FGMRES its      = " << newton_its << " / "
              << j_monitor.total_its
              << (newton_solver.GetConverged() ? "" : " (NOT CONVERGED)")
              << endl;
         cout << " CFL (rank 0)           = " << cfl << endl;
         cout << std::defaultfloat << std::setprecision(print_digits);
         line(80);
      }

      if (dt_vis > 0.0 && t >= dt_vis*vi - 1e-12*dt)
      {
         vdc.SetCycle(vi);
         vdc.SetTime(t);
         vdc.Save();
         vi++;
      }
   }

   // Final output
   x_u.SetFromTrueDofs(xp.GetBlock(0));
   x_p.SetFromTrueDofs(xp.GetBlock(1));
   if (dt_vis <= 0.0)
   {
      vdc.SetCycle(si);
      vdc.SetTime(t);
      vdc.Save();
   }
   const real_t div_u = x_u.ComputeDivError(&zero);
   Vector zv(dim);
   zv = 0.0;
   VectorConstantCoefficient zvec(zv);
   const real_t norm_u = x_u.ComputeL2Error(zvec);
   if (Mpi::Root())
   {
      line(80);
      cout << std::scientific << std::setprecision(6);
      cout << " Final: steps " << si << ", Newton " << total_newton
           << ", FGMRES " << total_gmres
           << (converged ? "" : ", some Newton solves NOT CONVERGED") << endl;
      cout << " Final: ||div u||_L2 = " << div_u << endl;
      cout << " Final: ||u||_L2 = " << norm_u << endl;
   }
   if (problem->HasExact())
   {
      real_t eu, egu, ep;
      ComputeErrors(x_u, x_p, *problem, eu, egu, ep);
      const long long ne = pmesh.GetGlobalNE();
      if (Mpi::Root())
      {
         cout << " Final: NE = " << ne << std::scientific
              << " ||u - u_ex||_L2 = " << eu
              << " |u - u_ex|_H1 = " << egu
              << " ||p - p_ex||_L2 = " << ep << endl;
      }
   }
   delete form_cpu;
   if (ceed_check_failed)
   {
      if (Mpi::Root()) { cout << " libCEED check FAILED (> 1e-10)" << endl; }
      return 2;
   }
   return 0;
}
