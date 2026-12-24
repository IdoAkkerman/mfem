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
// Level set RBVMS solver with an H(div) velocity on single-patch NURBS meshes.
//
// This is a version of rbvms-ls with the velocity in NURBS_HDivFECollection
// and the pressure in the compatible NURBSFECollection, as in
// miniapps/nurbs/nurbs_stokes.cpp, so that div(V_h) = Q_h and the discrete
// velocity is exactly divergence free. Differences with rbvms-ls:
//  - No PSPG: the continuity equation is plain Galerkin.
//  - The normal velocity is imposed strongly on all boundaries; it keeps its
//    initial value. The tangential velocity is free (slip, --slip-bdr) or
//    imposed weakly with Nitsche (--weak-bdr).
//  - Block lower triangular preconditioner with a scaled pressure mass matrix
//    for the Schur complement (--schur-scaling).
//
// The physics is in qf_rbvms_ls_hdiv.h (pointwise, shared with libCEED). With
// -d ceed-cpu or -d ceed-cuda and -ceed -pc 0, the interior integrator is
// evaluated with libCEED (BlockTimeDepNonlinearForm::UseCeed()).
//
// Sample runs: see README.md.

#include "mfem.hpp"

#include "dist_solver.hpp"
#include "integrator_hdiv.hpp"

#include "tudship-util.hpp"

using namespace std;
using namespace mfem;

// Routine for checking duplicity of boundary conditions
void CheckBoundaries(Array<bool> &bnd_flags,
                     Array<int> &bc_bnds)
{
   int amax = bnd_flags.Size();
   for (int b = 0; b < bc_bnds.Size(); b++)
   {
      int bnd = bc_bnds[b];
      if ( bnd < 0 || bnd >= amax )
      {
         mfem_error("Boundary out of range.");
      }
      if (bnd_flags[bnd])
      {
         mfem_error("Boundary specified more than once.");
      }
      bnd_flags[bnd] = true;
   }
}

// Helper class for writing global data to file
class OutputData
{
private:
   std::ofstream os;
   bool print;

public:
   // Constructor
   OutputData(bool prt, int si) : print(prt)
   {
      if (!print) { return; }

      std::ostringstream filename;
      filename << "output_"<<std::setw(6)<<setfill('0')<<si<< ".dat";
      os.open(filename.str().c_str());

      // Header
      os <<"# 1: step"<<"\t"<<"2: time"<<"\t"<<"3: dt"<<"\t"
         <<"4: vol flow"<<"\t"<<"5: vol redist"<<"\t"<<"6: vol corr"<<"\t"
         <<"7: vol correction"<<"\t"<<"8: |div u|"<<"\t"
         <<"9: Newton its"<<"\t"<<"10: FGMRES its"<<endl;
   };

   // Print to file
   void Print(int si, real_t t, real_t dt, real_t vol_flow,
              real_t vol_redist, real_t vol_corr, real_t div_u,
              int newton_its, int fgmres_its)
   {
      if (!print) { return; }

      os<<std::setprecision(12);
      os<<si<<"\t"<<t<<"\t"<<dt<<"\t";
      os<<vol_flow<<"\t"<<vol_redist<<"\t"<<vol_corr<<"\t"
        <<vol_corr - vol_redist<<"\t"<<div_u<<"\t";
      os<<newton_its<<"\t"<<fgmres_its<<"\n"<< std::flush;
   };
};

// Residual monitor that also counts the iterations of all solves
class CountingResidualMonitor : public GeneralResidualMonitor
{
public:
   int total_its = 0;

   CountingResidualMonitor(const std::string& prefix_, int print_iv)
      : GeneralResidualMonitor(prefix_, print_iv) { }

   void MonitorResidual(int it, real_t norm, const Vector &r,
                        bool final) override
   {
      GeneralResidualMonitor::MonitorResidual(it, norm, r, final);
      if (final) { total_its += it; }
   }
};

/** Compare the residual and the Jacobian action of @a form_a and @a form_b
    (the libCEED and the CPU evaluation) at the rate @a k in a random
    direction (zero on @a ess_tdofs). Returns the relative differences in
    @a res and @a jac. */
void CompareForms(ParBlockTimeDepNonlinearForm &form_a,
                  ParBlockTimeDepNonlinearForm &form_b, const Vector &k,
                  const Array<int> &ess_tdofs, real_t &res, real_t &jac)
{
   const int n = k.Size();
   Vector d(n), ra(n), rb(n);
   d.Randomize(3 + Mpi::WorldRank());
   d -= 0.5;
   for (int i = 0; i < ess_tdofs.Size(); i++) { d(ess_tdofs[i]) = 0.0; }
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

int main(int argc, char *argv[])
{
   // Initialize MPI and HYPRE and print info
   Mpi::Init(argc, argv);
   Hypre::Init();
   printParallelInfo();

   // Parse command-line options.
   OptionsParser args(argc, argv);

   // Mesh and discretization parameters
   const char *mesh_file = "../../mfem/data/square-nurbs.mesh";
   const char *ref_file  = "";
   int order = 1;
   int ref_levels = 0;
   args.AddOption(&mesh_file, "-m", "--mesh",
                  "Single-patch NURBS mesh file to use.");
   args.AddOption(&ref_file, "-rf", "--ref-file",
                  "File with refinement data");
   args.AddOption(&ref_levels, "-r", "--refine",
                  "Number of times to refine the mesh.");
   args.AddOption(&order, "-o", "--order",
                  "Order of the pressure and level set NURBS spaces; the\n\t"
                  "H(div) velocity space is one order higher in its\n\t"
                  "own direction.");

   // Problem parameters
   Array<int> weak_bdr;
   Array<int> slip_bdr;
   const char *lib_file = "libfun.so";
   RBVMS_HDiv::FluidProperties fluid;
   real_t Weak_Penalty = 12.0;

   args.AddOption(&weak_bdr, "-wbc", "--weak-bdr",
                  "Boundaries where the tangential velocity is imposed\n\t"
                  "weakly (Nitsche). The normal velocity is strong on all\n\t"
                  "boundaries and keeps its initial value; sol_u must\n\t"
                  "have the same normal component.");
   args.AddOption(&slip_bdr, "-slip", "--slip-bdr",
                  "Boundaries where the tangential velocity is free (slip).");
   args.AddOption(&Weak_Penalty, "-wp", "--weak-penalty",
                  "Penalty parameter of the weak boundary conditions.");
   args.AddOption(&lib_file, "-l", "--lib",
                  "Library file for case specific function definitions:\n\t"
                  " - Initial condition (sol_u, sol_p, sol_phi at t = -1)\n\t"
                  " - Boundary condition (sol_u)\n\t"
                  " - Forcing (force)\n\t");
   args.AddOption(&fluid.rho0, "-rho0", "--density0",
                  "Density of the fluid where the level set is negative.");
   args.AddOption(&fluid.rho1, "-rho1", "--density1",
                  "Density of the fluid where the level set is positive.");
   args.AddOption(&fluid.mu0, "-mu0", "--viscosity0",
                  "Viscosity of the fluid where the level set is negative.");
   args.AddOption(&fluid.mu1, "-mu1", "--viscosity1",
                  "Viscosity of the fluid where the level set is positive.");

   // Time stepping params
   int ode_solver_type = 45;
   real_t t_final = 10.0;
   real_t dt = 0.01;

   args.AddOption(&ode_solver_type, "-s", "--ode-solver",
                  ODESolver::ImplicitTypes.c_str());
   args.AddOption(&t_final, "-tf", "--t-final",
                  "Final time; start time is 0.");
   args.AddOption(&dt, "-dt", "--dt",
                  "Time step.");

   // Navier-Stokes formulation parameters
   // The consistent discontinuity capturing is off by default: its viscosity
   // kdc1 h |res|/|grad u| is huge for a fluid at rest, and its derivative is
   // not in the Jacobian, so Newton stalls in the first steps of a dambreak.
   real_t NavSto_kdc0 = 0.0;
   real_t NavSto_kdc1 = 0.0;

   args.AddOption(&NavSto_kdc0, "-nsk0", "--navsto-kdc0",
                  "Inconsistent diffusion parameter of the NS formulation.");

   args.AddOption(&NavSto_kdc1, "-nsk1", "--navsto-kdc1",
                  "Consistent diffusion parameter of the NS formulation.");

   // RBVMS Solver parameters. The continuity residual is small compared with
   // the momentum residual, so the linear solves need a tight tolerance to
   // reduce it.
   real_t GMRES_RelTol = 1e-6;
   int    GMRES_MaxIter = 500;
   real_t Newton_RelTol = 1e-3;
   real_t Newton_AbsTol = 1e-8;
   int    Newton_MaxIter = 10;
   int    Mom_Prec = 0;
   int    Schur_Scaling = 1;
   real_t Schur_RelTol = 1e-4;
   int    Schur_MaxIter = 100;

   args.AddOption(&GMRES_RelTol, "-lt", "--linear-tolerance",
                  "Relative tolerance for the GMRES solver.");
   args.AddOption(&GMRES_MaxIter, "-li", "--linear-itermax",
                  "Maximum iteration count for the GMRES solver.");
   args.AddOption(&Newton_RelTol, "-nt", "--newton-tolerance",
                  "Relative tolerance for the Newton solver.");
   args.AddOption(&Newton_AbsTol, "-nat", "--newton-abs-tolerance",
                  "Absolute tolerance for the Newton solver, per block.\n\t"
                  "Needed for blocks with a zero initial residual.");
   args.AddOption(&Newton_MaxIter, "-ni", "--newton-itermax",
                  "Maximum iteration count for the Newton solver.");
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
   int GMRES_KDim = 50;
   args.AddOption(&GMRES_KDim, "-kd", "--krylov-dim",
                  "Krylov dimension (restart length) of the FGMRES solver.");

   // Device, libCEED and Jacobian options (the defaults keep the original
   // behaviour)
   const char *device_config = "cpu";
   bool use_ceed = false;
   bool ceed_check = false;
   int jacobian = 0;
   int precond = 1;
   args.AddOption(&device_config, "-d", "--device",
                  "Device configuration string, e.g. cpu, ceed-cpu or "
                  "ceed-cuda (see Device::Configure()).");
   args.AddOption(&use_ceed, "-ceed", "--libceed", "-no-ceed",
                  "--no-libceed",
                  "Evaluate the interior integrator with libCEED (needs a\n\t"
                  "ceed device and -pc 0). The weak boundary condition and\n\t"
                  "the redistancing stay on the CPU.");
   args.AddOption(&ceed_check, "-cc", "--ceed-check", "-no-cc",
                  "--no-ceed-check",
                  "With -ceed: before each step, compare the residual and\n\t"
                  "the Jacobian action with a CPU copy of the form (exit\n\t"
                  "code 2 if a relative difference exceeds 1e-10).");
   args.AddOption(&jacobian, "-jac", "--jacobian",
                  "Tangent of the Jacobian: 0 legacy (original), 1 exact.");
   args.AddOption(&precond, "-pc", "--preconditioner",
                  "Preconditioner of FGMRES: 1 block lower triangular\n\t"
                  "(default), 0 none.");

   // Redistancing formulation parameters
   real_t Redist_Lambda = 1.0;
   real_t Redist_kdc0 = 0.01;
   real_t Redist_kdc1 = 0.25;

   args.AddOption(&Redist_Lambda, "-rl", "--redist-penalty",
                  "Interface pinning penalty of the Redistancing formulation.");

   args.AddOption(&Redist_kdc0, "-rk0", "--redist-kdc0",
                  "Inconsistent diffusion parameter of Redistancing formulation.");

   args.AddOption(&Redist_kdc1, "-rk1", "--redist-kdc1",
                  "Consistent diffusion parameter of Redistancing formulation.");

   // Redistancing solver parameters
   real_t Redist_GMRES_RelTol = 1e-3;
   int Redist_GMRES_MaxIter = 100;
   real_t Redist_Newton_RelTol = 1e-3;
   int Redist_Newton_MaxIter = 5;

   args.AddOption(&Redist_GMRES_RelTol, "-rlt", "--redist-linear-tolerance",
                  "Relative tolerance for the Redistancing GMRES solver.");
   args.AddOption(&Redist_GMRES_MaxIter, "-rli", "--redist-linear-itermax",
                  "Maximum iteration count for the Redistancing GMRES solver.");
   args.AddOption(&Redist_Newton_RelTol, "-rnt", "--redist-newton-tolerance",
                  "Relative tolerance for the Redistancing Newton solver.");
   args.AddOption(&Redist_Newton_MaxIter, "-rni", "--redist-newton-itermax",
                  "Maximum iteration count for the Redistancing Newton solver.");

   // Volume conservation solver parameters
   bool VolCons = true;
   int VolCons_MaxIter = 10;
   real_t VolCons_RelTol = 1e-12;
   real_t VolCons_JacEps = 1e-6;

   args.AddOption(&VolCons, "-vc", "--volume-correction",
                  "-nvc", "--no-volume-correction",
                  "Correct the level set volume after redistancing.");
   args.AddOption(&VolCons_MaxIter, "-vci", "--volcons-newton-itermax",
                  "Maximum iteration count for the volume conservation solver.");
   args.AddOption(&VolCons_RelTol, "-vct", "--volcons-newton-tolerance",
                  "Relative tolerance for the volume conservation solver.");
   args.AddOption(&VolCons_JacEps, "-vce", "--volcons-jac-eps",
                  "Finite-difference perturbation for obtaining the Jacobian\n\t"
                  "for the volume conservation solver.");

   // Solution output params
   real_t dt_vis = 10*dt;
   const char *vis_dir = "solution";
   args.AddOption(&dt_vis, "-dtv", "--dt_vis",
                  "Time interval between visualization points.");
   args.AddOption(&vis_dir, "-vd", "--vis-dir",
                  "Directory for visualization files.\n\t");

   // Parse parameters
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
   MFEM_VERIFY(jacobian == 0 || jacobian == 1, "Unknown -jac " << jacobian);
   MFEM_VERIFY(!use_ceed || precond == 0, "-ceed needs -pc 0");
   Device device(device_config);
   if (Mpi::Root() && strcmp(device_config, "cpu") != 0) { device.Print(); }

   // Read the mesh from the given mesh file.
   Mesh mesh(mesh_file, 1, 1);
   int dim = mesh.Dimension();
   MFEM_VERIFY(mesh.NURBSExt() && mesh.NURBSExt()->GetNP() == 1,
               "rbvms-ls-hdiv needs a single-patch NURBS mesh: NURBS H(div)"
               " spaces support only single patches.");

   // Refine mesh
   {
      if (strlen(ref_file) != 0)
      {
         mesh.RefineNURBSFromFile(ref_file);
      }

      for (int l = 0; l < ref_levels; l++)
      {
         mesh.UniformRefinement();
      }
      if (Mpi::Root()) { mesh.PrintInfo(); }
   }

   // Partition mesh
   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   mesh.Clear();

   // Boundary conditions
   if (Mpi::Root())
   {
      if (weak_bdr.Size()>0) {cout<<"Weak    = "; weak_bdr.Print();}
      if (slip_bdr.Size()>0) {cout<<"Slip    = "; slip_bdr.Print();}
   }

   Array<bool> bnd_flag(pmesh.bdr_attributes.Max()+1);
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

   // Select the time integrator
   unique_ptr<ODESolver> ode_solver = ODESolver::Select(ode_solver_type);

   // Define the finite element spaces: H(div) velocity and compatible
   // pressure as in nurbs_stokes, level set in a NURBS space of the same order
   NURBSFECollection p_fec(order);
   NURBS_HDivFECollection u_fec(order, dim);
   NURBSFECollection phi_fec(order);

   ParFiniteElementSpace p_space(&pmesh,
                                 new NURBSExtension(pmesh.NURBSExt(), order),
                                 &p_fec);
   ParFiniteElementSpace u_space(&pmesh, p_space.StealNURBSext(), &u_fec);
   ParFiniteElementSpace phi_space(&pmesh,
                                   new NURBSExtension(pmesh.NURBSExt(), order),
                                   &phi_fec);

   Array<ParFiniteElementSpace *> spaces({&u_space, &p_space, &phi_space});

   // Report the degrees of freedom used
   const HYPRE_BigInt u_size = u_space.GlobalTrueVSize();
   const HYPRE_BigInt p_size = p_space.GlobalTrueVSize();
   const HYPRE_BigInt phi_size = phi_space.GlobalTrueVSize();
   if (Mpi::Root())
   {
      mfem::out << "Number of finite element unknowns:\n";
      mfem::out << "\tVelocity  = "<< u_size << endl;
      mfem::out << "\tPressure  = "<< p_size << endl;
      mfem::out << "\tLevel-set = "<< phi_size << endl;
   }

   // Get vector offsets
   Array<int> bOffsets(4);
   bOffsets[0] = 0;
   bOffsets[1] = u_space.GetTrueVSize();
   bOffsets[2] = p_space.GetTrueVSize();
   bOffsets[3] = phi_space.GetTrueVSize();
   bOffsets.PartialSum();

   // Define the solution vector, grid function and output
   BlockVector xp(bOffsets);
   BlockVector xp0(bOffsets);
   BlockVector xpi(bOffsets);

   // Define the gridfunctions
   ParGridFunction x_u(&u_space);
   ParGridFunction x_p(&p_space);
   ParGridFunction x_phi(&phi_space);
   ParGridFunction x_ref(&phi_space);
   ParGridFunction x_phi_start(&phi_space);

   // Define the visualisation output
   VisItDataCollection vdc("step", &pmesh);
   vdc.SetPrefixPath(vis_dir);
   vdc.RegisterField("u", &x_u);
   vdc.RegisterField("p", &x_p);
   vdc.RegisterField("phi", &x_phi);

   // Define initial condition from file
   real_t t = 0.0;
   int si = 0, vi = 1;
   {
      LibVectorCoefficient sol_u(dim, lib_file, "sol_u");
      LibCoefficient sol_p(lib_file, "sol_p");
      LibCoefficient sol_phi(lib_file, "sol_phi");
      sol_u.SetTime(-1.0);
      sol_p.SetTime(-1.0);
      sol_phi.SetTime(-1.0);
      x_u.ProjectCoefficient(sol_u);
      x_p.ProjectCoefficient(sol_p);
      x_phi.ProjectCoefficient(sol_phi);

      x_u.GetTrueDofs(xp.GetBlock(0));
      x_p.GetTrueDofs(xp.GetBlock(1));
      x_phi.GetTrueDofs(xp.GetBlock(2));
      xp.SyncFromBlocks();

      x_phi_start = x_phi;

      // Visualize initial condition
      vdc.SetCycle(0);
      vdc.SetTime(0.0);
      vdc.Save();
   }

   // Define the physical parameters
   LibVectorCoefficient sol_u(dim, lib_file, "sol_u");
   LibVectorCoefficient force(dim, lib_file, "force");
   ConstantCoefficient zero(0.0);

   // Define weak form and evolution
   ParBlockTimeDepNonlinearForm form(spaces);

   RBVMS_HDiv::RBVMSIntegrator *interior_int =
      new RBVMS_HDiv::RBVMSIntegrator(force, fluid);
   interior_int->SetInconsistentDC(NavSto_kdc0);
   interior_int->SetConsistentDC(NavSto_kdc1);
   interior_int->SetJacobianType(jacobian);
   form.AddTimeDepDomainIntegrator(interior_int);
   if (use_ceed) { form.UseCeed(); }

   // CPU copy of the form for -cc
   unique_ptr<ParBlockTimeDepNonlinearForm> form_cpu;
   RBVMS_HDiv::RBVMSIntegrator *cpu_int = nullptr;
   if (use_ceed && ceed_check)
   {
      form_cpu.reset(new ParBlockTimeDepNonlinearForm(spaces));
      cpu_int = new RBVMS_HDiv::RBVMSIntegrator(force, fluid);
      cpu_int->SetInconsistentDC(NavSto_kdc0);
      cpu_int->SetConsistentDC(NavSto_kdc1);
      cpu_int->SetJacobianType(jacobian);
      form_cpu->AddTimeDepDomainIntegrator(cpu_int);
   }

   Array<int> weak_marker(pmesh.bdr_attributes.Max());
   weak_marker = 0;
   for (int b = 0; b < weak_bdr.Size(); b++) { weak_marker[weak_bdr[b]-1] = 1; }
   if (weak_bdr.Size() > 0)
   {
      RBVMS_HDiv::WeakBCIntegrator *weak_int =
         new RBVMS_HDiv::WeakBCIntegrator(sol_u, fluid);
      weak_int->SetPenalty(Weak_Penalty);
      weak_int->SetJacobianType(jacobian);
      form.AddTimeDepBdrFaceIntegrator(weak_int, weak_marker);
      if (form_cpu)
      {
         RBVMS_HDiv::WeakBCIntegrator *w2 =
            new RBVMS_HDiv::WeakBCIntegrator(sol_u, fluid);
         w2->SetPenalty(Weak_Penalty);
         w2->SetJacobianType(jacobian);
         form_cpu->AddTimeDepBdrFaceIntegrator(w2, weak_marker);
      }
   }

   // Normal velocity strong on all boundaries
   Array<int> normal_marker(pmesh.bdr_attributes.Max());
   normal_marker = 1;
   Array<int> none_marker(pmesh.bdr_attributes.Max());
   none_marker = 0;
   Array<Array<int>*> marker({&normal_marker, &none_marker, &none_marker});
   Array<Vector*> rhs(3);
   rhs = nullptr;
   form.SetEssentialBC(marker, rhs);
   if (form_cpu) { form_cpu->SetEssentialBC(marker, rhs); }
   Array<int> ess_tdofs;
   u_space.GetEssentialTrueDofs(normal_marker, ess_tdofs);

   // Set up the preconditioner
   Solver *pc_mom;
   if (Mom_Prec == 0)
   {
      pc_mom = new HypreILU();
   }
   else
   {
      HypreBoomerAMG *amg = new HypreBoomerAMG();
      amg->SetPrintLevel(0);
      pc_mom = amg;
   }
   Solver *pc_ls = new HypreILU();

   using SchurType = RBVMS_HDiv::SchurScaleCoefficient::Type;
   RBVMS_HDiv::SchurScaleCoefficient schur_scale(
      fluid, x_phi_start, *interior_int,
      Schur_Scaling == 0 ? SchurType::STOKES : SchurType::INERTIA);

   RBVMS_HDiv::JacobianPreconditioner jac_prec(bOffsets, pc_mom, pc_ls,
                                               p_space, schur_scale);
   jac_prec.SetSchurTolerance(Schur_RelTol, Schur_MaxIter);

   // Set up the Jacobian solver
   const int print_interval = Mpi::Root() ? 50 : -1;
   CountingResidualMonitor j_monitor("\t\tFGMRES", print_interval);
   FGMRESSolver gmres(MPI_COMM_WORLD);
   gmres.iterative_mode = false;
   gmres.SetRelTol(GMRES_RelTol);
   gmres.SetMaxIter(GMRES_MaxIter);
   gmres.SetKDim(GMRES_KDim);
   gmres.SetPrintLevel(-1);
   gmres.SetMonitor(j_monitor);
   if (precond) { gmres.SetPreconditioner(jac_prec); }

   // Set up the Newton solver
   NewtonSystemSolver newton_solver(MPI_COMM_WORLD, bOffsets);
   newton_solver.iterative_mode = true;
   newton_solver.SetPrintLevel(1);
   newton_solver.SetRelTol(Newton_RelTol);
   newton_solver.SetAbsTol(Newton_AbsTol);
   newton_solver.SetMaxIter(Newton_MaxIter);
   newton_solver.SetSolver(gmres);

   BlockEvolution evo(form, newton_solver);
   ode_solver->Init(evo);

   // Redistancing and volume correction
   ConvectionDistanceSolver dist_solver(phi_space);
   dist_solver.SetPenalty(Redist_Lambda);
   dist_solver.SetInconsistentDC(Redist_kdc0);
   dist_solver.SetConsistentDC(Redist_kdc1);

   dist_solver.SetLinearRelTol(Redist_GMRES_RelTol);
   dist_solver.SetLinearMaxIter(Redist_GMRES_MaxIter);
   dist_solver.SetNonlinearRelTol(Redist_Newton_RelTol);
   dist_solver.SetNonlinearMaxIter(Redist_Newton_MaxIter);

   dist_solver.SetVolumeConservationMaxIter(VolCons_MaxIter);
   dist_solver.SetVolumeConservationRelTol(VolCons_RelTol);
   dist_solver.SetVolumeConservationJacEps(VolCons_JacEps);

   // Open output file
   OutputData output(Mpi::Root(), si);
   const real_t vol_init = dist_solver.ComputeVolume(x_phi);

   // Loop till final time reached
   bool ceed_check_failed = false;
   while (t < t_final)
   {
      // Print header
      if (Mpi::Root())
      {
         line(80);
         cout<<std::defaultfloat<<std::setprecision(4);
         cout<<" step = " << si << endl;
         cout<<"   dt = " << dt << endl;
         cout<<std::defaultfloat<<std::setprecision(6);
         cout<<" time = [" << t << ", " << t+dt <<"]"<< endl;
         cout<<std::defaultfloat<<std::setprecision(4);
         line(80);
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
         CompareForms(form, *form_cpu, k, ess_tdofs, er, ej);
         if (!(er < 1e-10 && ej < 1e-10)) { ceed_check_failed = true; }
         if (Mpi::Root())
         {
            cout << std::scientific << std::setprecision(3)
                 << " libCEED check: residual rel diff = " << er
                 << ", Jacobian action rel diff = " << ej << endl
                 << std::defaultfloat << std::setprecision(4);
         }
      }

      // Actual time step
      xp0 = xp;
      x_phi_start.SetFromTrueDofs(xp.GetBlock(2));
      j_monitor.total_its = 0;
      evo.SetTime(t);
      ode_solver->Step(xp, t, dt);
      xp.SyncToBlocks();
      xp0.SyncToBlocks();
      const int newton_its = newton_solver.GetNumIterations();

      // Redistance and correct the volume
      x_ref.SetFromTrueDofs(xp.GetBlock(2));
      const real_t vol_flow = dist_solver.ComputeVolume(x_ref);
      x_phi = x_ref;
      dist_solver.ComputeScalarDistance(x_ref, x_phi);
      const real_t vol_redist = dist_solver.ComputeVolume(x_phi);

      if (VolCons)
      {
         x_ref.SetFromTrueDofs(xp0.GetBlock(2));
         dist_solver.CorrectVolume(x_ref, x_phi);
      }
      const real_t vol_corr = dist_solver.ComputeVolume(x_phi);
      x_phi.GetTrueDofs(xp.GetBlock(2));
      xp.SyncFromBlocks();

      // Divergence of the velocity
      x_u.SetFromTrueDofs(xp.GetBlock(0));
      const real_t div_u = x_u.ComputeDivError(&zero);

      si++;

      // Report to file and screen
      output.Print(si, t, dt, vol_flow, vol_redist, vol_corr, div_u,
                   newton_its, j_monitor.total_its);
      if (Mpi::Root())
      {
         line(80);
         cout<<std::scientific<<std::setprecision(6);
         cout<<" Volume after flow       = "<<vol_flow<<endl;
         cout<<" Volume after redistance = "<<vol_redist<<endl;
         cout<<" Volume after correction = "<<vol_corr<<endl;
         cout<<" Volume drift (V - V0)   = "<<vol_corr - vol_init<<endl;
         cout<<" ||div u||               = "<<div_u<<endl;
         cout<<" Newton/FGMRES its       = "<<newton_its<<" / "
             <<j_monitor.total_its<<endl;
         cout<<std::defaultfloat;
         line(80);
      }

      // Write visualization files
      while (t >= dt_vis*vi)
      {
         // Interpolate solution
         real_t fac = (t-dt_vis*vi)/dt;

         // Report to screen
         if (Mpi::Root())
         {
            line(80);
            cout << "Visit output: " <<vi << endl;
            cout << "        Time: " <<t-dt<<" "<<t-fac*dt<<" "<<t<<endl;
            line(80);
         }

         // Copy solution in grid functions
         add (fac, xp0.GetBlock(0), (1.0-fac), xp.GetBlock(0), xpi.GetBlock(0));
         x_u.SetFromTrueDofs(xpi.GetBlock(0));

         add (-1.0/dt, xp0.GetBlock(1), 1.0/dt, xp.GetBlock(1), xpi.GetBlock(1));
         x_p.SetFromTrueDofs(xpi.GetBlock(1));

         add (fac, xp0.GetBlock(2), (1.0-fac), xp.GetBlock(2), xpi.GetBlock(2));
         x_phi.SetFromTrueDofs(xpi.GetBlock(2));

         // Actually write to file
         vdc.SetCycle(vi);
         vdc.SetTime(dt_vis*vi);
         vdc.Save();
         vi++;
      }
   }

   // Velocity error with respect to sol_u, for manufactured solutions
   x_u.SetFromTrueDofs(xp.GetBlock(0));
   sol_u.SetTime(t);
   const real_t err_u = x_u.ComputeL2Error(sol_u);
   if (Mpi::Root())
   {
      cout<<std::scientific<<std::setprecision(6);
      cout<<" ||u_h - sol_u|| = "<<err_u<<endl;
   }

   if (ceed_check_failed)
   {
      if (Mpi::Root()) { cout << " libCEED check FAILED (> 1e-10)" << endl; }
      return 2;
   }

   return 0;
}
