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
// Level set RBVMS solver with an H(div) velocity on single-patch NURBS meshes
// and the level set in a split linear space.
//
// This is a version of rbvms-ls-hdiv with the level set in a split linear
// space: H1Split_FECollection (default) or H1SplitReduced_FECollection
// (--reduced), which is linear on each simplex of a fixed split of every
// element. The level set space is element based (not NURBS); it shares the
// elements and reference coordinates with the NURBS velocity and pressure.
// The residual and Jacobian integrals, and the redistancing and volume
// integrals, use IntRules.GetSplitRule(); the Schur complement preconditioner
// and the error norms keep the standard rules. Everything else is as in
// rbvms-ls-hdiv, including the smoothed Heaviside for the density and
// viscosity, and the redistancing and volume correction (dist_solver):
//  - No PSPG: the continuity equation is plain Galerkin.
//  - The normal velocity is imposed strongly on all boundaries; it keeps its
//    initial value. The tangential velocity is free (slip, --slip-bdr) or
//    imposed weakly with Nitsche (--weak-bdr).
//  - Block lower triangular preconditioner with a scaled pressure mass matrix
//    for the Schur complement (--schur-scaling).
//  - Serial only: parallel NURBS H(div) spaces are not supported by
//    ParFiniteElementSpace. The level set is mirrored in a ParGridFunction
//    on one rank for the redistancing and volume correction (dist_solver).
//
// Sample runs: see README.md.

#include "mfem.hpp"

#include "dist_solver.hpp"
#include "integrator_hdiv.hpp"
#include "split_output.hpp"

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

int main(int argc, char *argv[])
{
   // Initialize MPI and HYPRE and print info
   Mpi::Init(argc, argv);
   Hypre::Init();
   printParallelInfo();
   MFEM_VERIFY(Mpi::WorldSize() == 1,
               "rbvms-ls-hdiv-split runs on one MPI rank only: parallel NURBS"
               " H(div) spaces are not supported.");

   // Parse command-line options.
   OptionsParser args(argc, argv);

   // Mesh and discretization parameters
   const char *mesh_file = "../../mfem/data/square-nurbs.mesh";
   const char *ref_file  = "";
   int order = 1;
   int ref_levels = 0;
   bool reduced = false;
   args.AddOption(&mesh_file, "-m", "--mesh",
                  "Single-patch NURBS mesh file to use.");
   args.AddOption(&ref_file, "-rf", "--ref-file",
                  "File with refinement data");
   args.AddOption(&ref_levels, "-r", "--refine",
                  "Number of times to refine the mesh.");
   args.AddOption(&order, "-o", "--order",
                  "Order of the pressure NURBS space; the H(div) velocity\n\t"
                  "space is one order higher in its own direction. The\n\t"
                  "level set is split linear for any order.");
   args.AddOption(&reduced, "-reduced", "--reduced", "-split", "--split",
                  "Level set space: H1SplitReduced (vertex dofs only) or\n\t"
                  "H1Split (also the element centers, and the face\n\t"
                  "centers in 3D).");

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

   // Read the mesh from the given mesh file.
   Mesh mesh(mesh_file, 1, 1);
   int dim = mesh.Dimension();
   MFEM_VERIFY(mesh.NURBSExt() && mesh.NURBSExt()->GetNP() == 1,
               "rbvms-ls-hdiv-split needs a single-patch NURBS mesh: NURBS"
               " H(div) spaces support only single patches.");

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
      mesh.PrintInfo();
   }

   // The parallel mesh (one rank) is needed by the redistancing solver
   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   mesh.Clear();

   // Boundary conditions
   if (weak_bdr.Size()>0) {cout<<"Weak    = "; weak_bdr.Print();}
   if (slip_bdr.Size()>0) {cout<<"Slip    = "; slip_bdr.Print();}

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
   // pressure as in nurbs_stokes, level set in a split linear space. The
   // split space is element based, as a non-NURBS collection on a NURBS mesh.
   NURBSFECollection p_fec(order);
   NURBS_HDivFECollection u_fec(order, dim);
   unique_ptr<FiniteElementCollection> phi_fec;
   if (reduced) { phi_fec.reset(new H1SplitReduced_FECollection()); }
   else { phi_fec.reset(new H1Split_FECollection(dim)); }

   FiniteElementSpace p_space(&pmesh,
                              new NURBSExtension(pmesh.NURBSExt(), order),
                              &p_fec);
   FiniteElementSpace u_space(&pmesh, p_space.StealNURBSext(), &u_fec);
   FiniteElementSpace phi_space(&pmesh, phi_fec.get());

   // The same level set space as a parallel space on one rank, for dist_solver.
   // On one rank its true dofs are the dofs of phi_space, in the same order.
   ParFiniteElementSpace phi_pspace(&pmesh, phi_fec.get());
   MFEM_VERIFY(phi_pspace.GetTrueVSize() == phi_space.GetTrueVSize(),
               "Serial and parallel level set spaces do not match.");

   // Split rule for the redistancing and volume integrals, of the order of
   // the standard rule it replaces. The mesh has one element geometry (one
   // patch).
   const Geometry::Type geom = pmesh.GetTypicalElementGeometry();
   const IntegrationRule &dist_ir =
      IntRules.GetSplitRule(geom, 2*phi_pspace.GetMaxElementOrder());

   Array<FiniteElementSpace *> spaces({&u_space, &p_space, &phi_space});

   // Report the degrees of freedom used
   mfem::out << "Number of finite element unknowns:\n";
   mfem::out << "\tVelocity  = "<< u_space.GetTrueVSize() << endl;
   mfem::out << "\tPressure  = "<< p_space.GetTrueVSize() << endl;
   mfem::out << "\tLevel-set = "<< phi_space.GetTrueVSize() << endl;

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
   GridFunction x_u(&u_space);
   GridFunction x_p(&p_space);
   ParGridFunction x_phi(&phi_pspace);
   ParGridFunction x_ref(&phi_pspace);
   GridFunction x_phi_start(&phi_space);

   // Define the visualisation output
   VisItDataCollection vdc("step", &pmesh);
   vdc.SetPrefixPath(vis_dir);
   vdc.RegisterField("u", &x_u);
   vdc.RegisterField("p", &x_p);
   vdc.RegisterField("phi", &x_phi);

   // VisIt cannot read the split space of phi: write phi also as a standard
   // linear field, on the mesh of the simplices of the split
   SplitVisItOutput split_vdc(MPI_COMM_WORLD, "step_split", pmesh, vis_dir);
   split_vdc.RegisterField("phi", x_phi);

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

      // Check that the serial and parallel level set dofs have the same order
      x_phi_start.ProjectCoefficient(sol_phi);
      x_phi_start -= xp.GetBlock(2);
      MFEM_VERIFY(x_phi_start.Normlinf() <= 1e-12*xp.GetBlock(2).Normlinf(),
                  "Serial and parallel level set dofs differ.");

      // Visualize initial condition
      vdc.SetCycle(0);
      vdc.SetTime(0.0);
      vdc.Save();
      split_vdc.Save(0, 0.0);
   }

   // Define the physical parameters
   LibVectorCoefficient sol_u(dim, lib_file, "sol_u");
   LibVectorCoefficient force(dim, lib_file, "force");
   ConstantCoefficient zero(0.0);

   // Define weak form and evolution
   BlockTimeDepNonlinearForm form(spaces);

   RBVMS_HDiv::RBVMSIntegrator *interior_int =
      new RBVMS_HDiv::RBVMSIntegrator(force, fluid);
   interior_int->SetInconsistentDC(NavSto_kdc0);
   interior_int->SetConsistentDC(NavSto_kdc1);
   interior_int->UseSplitRule(true);
   form.AddTimeDepDomainIntegrator(interior_int);

   Array<int> weak_marker(pmesh.bdr_attributes.Max());
   weak_marker = 0;
   for (int b = 0; b < weak_bdr.Size(); b++) { weak_marker[weak_bdr[b]-1] = 1; }
   if (weak_bdr.Size() > 0)
   {
      RBVMS_HDiv::WeakBCIntegrator *weak_int =
         new RBVMS_HDiv::WeakBCIntegrator(sol_u, fluid);
      weak_int->SetPenalty(Weak_Penalty);
      weak_int->UseSplitRule(true);
      form.AddTimeDepBdrFaceIntegrator(weak_int, weak_marker);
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

   // Set up the preconditioner
   Solver *pc_mom;
   if (Mom_Prec == 0)
   {
      pc_mom = new RBVMS_HDiv::SerialHypreSolver(new HypreILU());
   }
   else
   {
      HypreBoomerAMG *amg = new HypreBoomerAMG();
      amg->SetPrintLevel(0);
      pc_mom = new RBVMS_HDiv::SerialHypreSolver(amg);
   }
   Solver *pc_ls = new RBVMS_HDiv::SerialHypreSolver(new HypreILU());

   using SchurType = RBVMS_HDiv::SchurScaleCoefficient::Type;
   RBVMS_HDiv::SchurScaleCoefficient schur_scale(
      fluid, x_phi_start, *interior_int,
      Schur_Scaling == 0 ? SchurType::STOKES : SchurType::INERTIA);

   RBVMS_HDiv::JacobianPreconditioner jac_prec(bOffsets, pc_mom, pc_ls,
                                               p_space, schur_scale);
   jac_prec.SetSchurTolerance(Schur_RelTol, Schur_MaxIter);

   // Set up the Jacobian solver
   CountingResidualMonitor j_monitor("\t\tFGMRES", 50);
   FGMRESSolver gmres(MPI_COMM_WORLD);
   gmres.iterative_mode = false;
   gmres.SetRelTol(GMRES_RelTol);
   gmres.SetMaxIter(GMRES_MaxIter);
   gmres.SetPrintLevel(-1);
   gmres.SetMonitor(j_monitor);
   gmres.SetPreconditioner(jac_prec);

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
   ConvectionDistanceSolver dist_solver(phi_pspace);
   dist_solver.SetPenalty(Redist_Lambda);
   dist_solver.SetInconsistentDC(Redist_kdc0);
   dist_solver.SetConsistentDC(Redist_kdc1);
   dist_solver.SetIntRule(&dist_ir);

   dist_solver.SetLinearRelTol(Redist_GMRES_RelTol);
   dist_solver.SetLinearMaxIter(Redist_GMRES_MaxIter);
   dist_solver.SetNonlinearRelTol(Redist_Newton_RelTol);
   dist_solver.SetNonlinearMaxIter(Redist_Newton_MaxIter);

   dist_solver.SetVolumeConservationMaxIter(VolCons_MaxIter);
   dist_solver.SetVolumeConservationRelTol(VolCons_RelTol);
   dist_solver.SetVolumeConservationJacEps(VolCons_JacEps);

   // Open output file
   OutputData output(true, si);
   const real_t vol_init = dist_solver.ComputeVolume(x_phi);

   // Loop till final time reached
   while (t < t_final)
   {
      // Print header
      line(80);
      cout<<std::defaultfloat<<std::setprecision(4);
      cout<<" step = " << si << endl;
      cout<<"   dt = " << dt << endl;
      cout<<std::defaultfloat<<std::setprecision(6);
      cout<<" time = [" << t << ", " << t+dt <<"]"<< endl;
      cout<<std::defaultfloat<<std::setprecision(4);
      line(80);

      // Actual time step
      xp0 = xp;
      x_phi_start.SetFromTrueDofs(xp.GetBlock(2));
      j_monitor.total_its = 0;
      evo.SetTime(t);
      ode_solver->Step(xp, t, dt);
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

      // Divergence of the velocity
      x_u.SetFromTrueDofs(xp.GetBlock(0));
      const real_t div_u = x_u.ComputeDivError(&zero);

      si++;

      // Report to file and screen
      output.Print(si, t, dt, vol_flow, vol_redist, vol_corr, div_u,
                   newton_its, j_monitor.total_its);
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

      // Write visualization files
      while (t >= dt_vis*vi)
      {
         // Interpolate solution
         real_t fac = (t-dt_vis*vi)/dt;

         // Report to screen
         line(80);
         cout << "Visit output: " <<vi << endl;
         cout << "        Time: " <<t-dt<<" "<<t-fac*dt<<" "<<t<<endl;
         line(80);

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
         split_vdc.Save(vi, dt_vis*vi);
         vi++;
      }
   }

   // Velocity error with respect to sol_u, for manufactured solutions
   x_u.SetFromTrueDofs(xp.GetBlock(0));
   sol_u.SetTime(t);
   cout<<std::scientific<<std::setprecision(6);
   cout<<" ||u_h - sol_u|| = "<<x_u.ComputeL2Error(sol_u)<<endl;

   return 0;
}
