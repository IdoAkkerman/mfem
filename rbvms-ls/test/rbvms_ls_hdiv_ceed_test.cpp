// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------
//
//    rbvms_ls_hdiv_ceed_test: libCEED path of rbvms-ls-hdiv vs the CPU path
//
// Builds the rbvms-ls-hdiv form (RBVMS_HDiv::RBVMSIntegrator in the domain,
// WeakBCIntegrator on the whole boundary, the normal velocity essential, as
// the driver with --weak-bdr) twice: on the CPU and with UseCeed() (interior
// integrator through libCEED, boundary on the CPU). Velocity in
// NURBS_HDivFECollection, pressure and level set in NURBSFECollection. For
// random states and rates (level set inside the interface band), and for the
// initial state of the dambreak, it compares the residual and the action of
// the Jacobian, block by block, for the legacy and the exact tangent. Meshes:
// square-nurbs (orders 1, 2), pipe-nurbs-2d (curved, rational, order 2). 3D
// is not run: the operator has 10 inputs and 7 outputs, above the 16 fields
// of libCEED 1.1.2.
//
// Returns 0 if all relative differences are below 1e-11, 1 otherwise.
//
// Sample runs: rbvms_ls_hdiv_ceed_test -d ceed-cpu
//              mpirun -np 2 rbvms_ls_hdiv_ceed_test -d ceed-cpu
//              rbvms_ls_hdiv_ceed_test -d ceed-cuda:/gpu/cuda/ref

#include "mfem.hpp"
#include "../integrator_hdiv.hpp"

using namespace mfem;

static void Force(const Vector &x, real_t t, Vector &f)
{
   f = 0.0;
   f(f.Size()-1) = -9.81;
}

static void SolU(const Vector &x, real_t t, Vector &u)
{
   for (int i = 0; i < u.Size(); i++) { u(i) = 0.1*sin(3*x(i) + i); }
}

// Max-norm difference relative to the max norm of a (global)
static real_t ParRelDiff(const Vector &a, const Vector &b)
{
   Vector d(a);
   d -= b;
   real_t loc[2] = {d.Normlinf(), a.Normlinf()}, glob[2];
   MPI_Allreduce(loc, glob, 2, MPITypeMap<real_t>::mpi_type, MPI_MAX,
                 MPI_COMM_WORLD);
   return glob[0]/(glob[1] > 0.0 ? glob[1] : 1.0);
}

static real_t BlockRelDiff(const Array<int> &off, const Vector &a,
                           const Vector &b, real_t *blk)
{
   real_t worst = 0.0;
   for (int s = 0; s < off.Size()-1; s++)
   {
      Vector as(const_cast<Vector&>(a), off[s], off[s+1]-off[s]);
      Vector bs(const_cast<Vector&>(b), off[s], off[s+1]-off[s]);
      blk[s] = ParRelDiff(as, bs);
      worst = std::max(worst, blk[s]);
   }
   return worst;
}

// Random true-dof vector with block scales, different on each rank
static void RandomState(const Array<int> &off, const real_t *scale, int seed,
                        Vector &v)
{
   v.Randomize(seed + 17*Mpi::WorldRank());
   v -= 0.5;
   for (int s = 0; s < off.Size()-1; s++)
   {
      for (int i = off[s]; i < off[s+1]; i++) { v(i) *= scale[s]; }
   }
}

static int failures = 0;

static void Compare(const char *mesh_file, int ref, int order, bool ic)
{
   Mesh mesh(mesh_file, 1, 1);
   for (int l = 0; l < ref; l++) { mesh.UniformRefinement(); }
   const int dim = mesh.Dimension();
   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   mesh.Clear();

   NURBSFECollection p_fec(order), l_fec(order);
   NURBS_HDivFECollection u_fec(order, dim);
   ParFiniteElementSpace fes_p(&pmesh, new NURBSExtension(pmesh.NURBSExt(), order),
                               &p_fec);
   ParFiniteElementSpace fes_u(&pmesh, fes_p.StealNURBSext(), &u_fec);
   ParFiniteElementSpace fes_l(&pmesh, new NURBSExtension(pmesh.NURBSExt(), order),
                               &l_fec);
   Array<ParFiniteElementSpace *> spaces({&fes_u, &fes_p, &fes_l});
   Array<int> off({0, fes_u.GetTrueVSize(), fes_p.GetTrueVSize(),
                   fes_l.GetTrueVSize()});
   off.PartialSum();

   VectorFunctionCoefficient force(dim, Force), sol_u(dim, SolU);
   RBVMS_HDiv::FluidProperties fluid;

   // State: random velocity and pressure, a level set through the domain
   // (with noise) so that elements are inside the interface band
   const real_t sx[3] = {1.0, 100.0, 0.0}, sk[3] = {5.0, 1000.0, 1.0};
   Vector x0(off.Last()), k(off.Last()), d(off.Last());
   RandomState(off, sx, 1, x0);
   RandomState(off, sk, 2, k);
   const real_t sd[3] = {1.0, 1.0, 1.0};
   RandomState(off, sd, 3, d);
   if (!ic)
   {
      ParGridFunction phi(&fes_l);
      FunctionCoefficient c([](const Vector &x) { return 0.5 - x(0) + 0.1*x(1); });
      phi.ProjectCoefficient(c);
      Vector tphi(x0, off[2], off[3]-off[2]);
      phi.GetTrueDofs(tphi);
      for (int i = 0; i < tphi.Size(); i++) { tphi(i) += 0.01*sin(1.0 + i); }
   }
   else
   {
      // Initial state of the dambreak (dambreak.c): fluid at rest, zero
      // rate, the water column as level set
      x0 = 0.0;
      k = 0.0;
      ParGridFunction phi(&fes_l);
      FunctionCoefficient c([](const Vector &X)
      {
         const real_t x = X(0) - 0.3, y = X(1) - 0.7, r = sqrt(x*x + y*y);
         return ((x > 0) && (y > 0)) ? -r : fmin(-x, -y);
      });
      phi.ProjectCoefficient(c);
      Vector tphi(x0, off[2], off[3]-off[2]);
      phi.GetTrueDofs(tphi);
   }

   Array<int> all(pmesh.bdr_attributes.Max()), none(pmesh.bdr_attributes.Max());
   all = 1; none = 0;
   Array<int> ess;
   fes_u.GetEssentialTrueDofs(all, ess);
   for (int i = 0; i < ess.Size(); i++) { k(ess[i]) = 0.0; d(ess[i]) = 0.0; }

   for (int jac = 0; jac <= 1; jac++)
   {
      ParBlockTimeDepNonlinearForm cpu(spaces), gpu(spaces);
      for (ParBlockTimeDepNonlinearForm *f : {&cpu, &gpu})
      {
         RBVMS_HDiv::RBVMSIntegrator *in =
            new RBVMS_HDiv::RBVMSIntegrator(force, fluid);
         in->SetInconsistentDC(1.0);
         in->SetConsistentDC(0.1);
         in->SetJacobianType(jac);
         RBVMS_HDiv::WeakBCIntegrator *bc =
            new RBVMS_HDiv::WeakBCIntegrator(sol_u, fluid);
         bc->SetJacobianType(jac);
         f->AddTimeDepDomainIntegrator(in);
         f->AddTimeDepBdrFaceIntegrator(bc, all);
      }
      gpu.UseCeed();
      Array<Array<int> *> markers({&all, &none, &none});
      Array<Vector *> rhs({nullptr, nullptr, nullptr});
      cpu.SetEssentialBC(markers, rhs);
      gpu.SetEssentialBC(markers, rhs);

      const real_t t = 0.3, dt = 0.01;
      for (ParBlockTimeDepNonlinearForm *f : {&cpu, &gpu})
      {
         f->SetTimeAndStep(t, dt);
         f->SetInitialSolution(x0);
      }
      Vector y_cpu(off.Last()), y_gpu(off.Last());
      cpu.Mult(k, y_cpu);
      gpu.Mult(k, y_gpu);
      y_cpu.HostRead(); y_gpu.HostRead();
      real_t rb[3], jb[3];
      const real_t res_err = BlockRelDiff(off, y_cpu, y_gpu, rb);

      Operator &J_cpu = cpu.GetGradient(k);
      Operator &J_gpu = gpu.GetGradient(k);
      J_cpu.Mult(d, y_cpu);
      J_gpu.Mult(d, y_gpu);
      y_cpu.HostRead(); y_gpu.HostRead();
      const real_t jac_err = BlockRelDiff(off, y_cpu, y_gpu, jb);

      const long long ne = pmesh.GetGlobalNE();
      if (Mpi::Root())
      {
         mfem::out << mesh_file << (ic ? " (dambreak initial state)" : "")
                   << ": NE = " << ne << ", order " << order
                   << ", tangent " << (jac == 1 ? "exact " : "legacy")
                   << ": residual diff (u, p, phi) = " << rb[0] << " " << rb[1]
                   << " " << rb[2] << "; Jacobian diff = " << jb[0] << " "
                   << jb[1] << " " << jb[2] << '\n';
      }
      if (!(res_err < 1e-11) || !(jac_err < 1e-11)) { failures++; }
   }
}

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();
   const char *device_config = "ceed-cpu";
   const char *data_dir = "../data";
   OptionsParser args(argc, argv);
   args.AddOption(&device_config, "-d", "--device", "Device (a ceed device).");
   args.AddOption(&data_dir, "-dd", "--data", "MFEM data directory.");
   args.Parse();
   if (!args.Good())
   {
      if (Mpi::Root()) { args.PrintUsage(mfem::out); }
      return 1;
   }
   Device device(device_config);
   if (Mpi::Root()) { device.Print(); }

   struct Case { const char *mesh; int ref, order; bool ic; };
   const Case cases[] =
   {
      {"square-nurbs.mesh", 2, 1, true}, {"square-nurbs.mesh", 1, 2, true},
      {"pipe-nurbs-2d.mesh", 1, 2, false}
   };
   for (const Case &c : cases)
   {
      std::string file = std::string(data_dir) + "/" + c.mesh;
      Compare(file.c_str(), c.ref, c.order, false);
      if (c.ic) { Compare(file.c_str(), c.ref, c.order, true); }
   }
   if (Mpi::Root())
   {
      mfem::out << (failures ? "FAILED" : "PASSED") << " (" << failures
                << " failures)\n";
   }
   return failures ? 1 : 0;
}
