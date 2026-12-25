//                MFEM NURBS Interior Penalty DG Miniapp - Parallel Version
//
// Compile with: make nurbs_dgp
//
// Sample runs:  mpirun -np 4 nurbs_dgp
//               mpirun -np 2 nurbs_dgp -m meshes/two-squares-nurbs-rot.mesh
//                        -part 1 -c 3
//               mpirun -np 4 nurbs_dgp -m ../../data/square-disc-nurbs.mesh
//                        -o 2 -p0r 2 -p0o 3 -p0g 3 -c 3
//               mpirun -np 4 nurbs_dgp -m ../../data/square-disc-nurbs.mesh
//                        -mode 1 -di "8 10" -c 3
//               mpirun -np 4 nurbs_dgp -m meshes/two-cubes-nurbs-rot.mesh
//                        -o 2 -sr 0 -pr 1 -p0r 2 -c 2
//
// Description:  The parallel version of nurbs_dg: the Poisson problem
//               -Delta u = f, u = g on the boundary (Nitsche), on a
//               multi-patch NURBS mesh with the patches coupled by symmetric
//               interior penalty (SIPG) across detached interfaces, as in
//               example 14p.
//
//               The mesh is prepared in serial (detaching, nonmatching sides
//               with -p0r/-p0o/-p0g, -sr refinements; see nurbs_dg) and then
//               distributed: -part 0 partitions the elements (METIS, patches
//               may be split), -part 1 gives whole patches to ranks. An
//               interface between elements on two ranks is a shared
//               interface cell: the remote element's geometry and DOF
//               numbers are exchanged (ParMesh/ParFiniteElementSpace::
//               ExchangeNURBSInterfaceData) and its DOFs become off-rank
//               columns of the matrix. The result does not depend on the
//               number of ranks (up to the solver tolerance).
//
//               NOTE: in an H1 problem (-mode 1), a DG-coupled interface is
//               a stopgap, used where the two sides cannot be matched. It is
//               not the desired result; conforming coupling across such
//               interfaces needs further research.

#include "mfem.hpp"
#include <fstream>
#include <iostream>
#include <sstream>

using namespace std;
using namespace mfem;

// The exact solution u = sin(pi x + 0.3) cos(0.8 pi y) (1 + 0.5 z), with
// -Delta u = (pi^2 + 0.64 pi^2) u.
real_t ExactU(const Vector &x)
{
   real_t u = sin(M_PI*x(0) + 0.3);
   if (x.Size() > 1) { u *= cos(0.8*M_PI*x(1)); }
   if (x.Size() > 2) { u *= 1.0 + 0.5*x(2); }
   return u;
}

void ExactGradU(const Vector &x, Vector &g)
{
   const int d = x.Size();
   g.SetSize(d);
   const real_t sx = sin(M_PI*x(0) + 0.3), cx = cos(M_PI*x(0) + 0.3);
   const real_t cy = (d > 1) ? cos(0.8*M_PI*x(1)) : 1.0;
   const real_t sy = (d > 1) ? sin(0.8*M_PI*x(1)) : 0.0;
   const real_t fz = (d > 2) ? 1.0 + 0.5*x(2) : 1.0;
   g(0) = M_PI*cx*cy*fz;
   if (d > 1) { g(1) = -0.8*M_PI*sx*sy*fz; }
   if (d > 2) { g(2) = 0.5*sx*cy; }
}

real_t RhsF(const Vector &x)
{
   const real_t k2 = (x.Size() > 1) ? 1.64*M_PI*M_PI : M_PI*M_PI;
   return k2*ExactU(x);
}

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   const int num_procs = Mpi::WorldSize();
   const int myid = Mpi::WorldRank();
   Hypre::Init();

   const char *mesh_file = "../../data/square-disc-nurbs.mesh";
   int order = 2;
   int sref = 1;
   int pref = 1;
   int part_type = 0;
   int mode = 0;
   const char *detach = "";
   int p0r = 1;
   int p0o = -1;
   int p0g = -1;
   real_t sigma = -1.0;
   real_t kappa = -1.0;
   int levels = 1;
   bool interior = false;
   bool visualization = true;

   OptionsParser args(argc, argv);
   args.AddOption(&mesh_file, "-m", "--mesh", "NURBS mesh file.");
   args.AddOption(&order, "-o", "--order", "NURBS degree (>= 1).");
   args.AddOption(&sref, "-sr", "--serial-refine", "Serial uniform "
                  "refinements.");
   args.AddOption(&pref, "-pr", "--parallel-refine", "Parallel uniform "
                  "refinements.");
   args.AddOption(&part_type, "-part", "--partition", "0: element "
                  "partitioning (METIS), 1: whole patches per rank.");
   args.AddOption(&mode, "-mode", "--mode", "0: every interface detached "
                  "(L2 NURBS space), 1: the interfaces -di detached (H1 with "
                  "DG interfaces), 2: nothing detached (H1).");
   args.AddOption(&detach, "-di", "--detach", "Mode 1: the topology faces to "
                  "detach, e.g. \"8 10\" (default: the first interior face).");
   args.AddOption(&p0r, "-p0r", "--patch0-refine", "Split every knot span of "
                  "the knot classes of patch 0 into this many parts.");
   args.AddOption(&p0o, "-p0o", "--patch0-order", "Degree of the knot classes "
                  "of patch 0 (default: -o).");
   args.AddOption(&p0g, "-p0g", "--patch0-geometry", "Raise the degree of "
                  "the geometry in the knot classes of patch 0 to this value "
                  "(exact; the weights change).");
   args.AddOption(&sigma, "-s", "--sigma", "-1: SIPG, 0: IIPG, 1: NIPG.");
   args.AddOption(&kappa, "-k", "--kappa", "Penalty (default (p_max+1)^2).");
   args.AddOption(&levels, "-c", "--levels", "Number of refinement levels "
                  "for the convergence table.");
   args.AddOption(&interior, "-int", "--interior", "-no-int", "--no-interior",
                  "Add the face terms with AddInteriorFaceIntegrator instead "
                  "of AddInterfaceFaceIntegrator.");
   args.AddOption(&visualization, "-vis", "--visualization", "-no-vis",
                  "--no-visualization", "Enable or disable GLVis.");
   args.Parse();
   if (!args.Good())
   {
      if (myid == 0) { args.PrintUsage(cout); }
      return 1;
   }
   if (myid == 0) { args.PrintOptions(cout); }

   Mesh mesh(mesh_file, 1, 1);
   MFEM_VERIFY(mesh.HasNURBSCore(), "a NURBS mesh on the new core is needed");
   const int dim = mesh.Dimension();

   // 1. Detach the interfaces.
   if (mode == 0) { mesh.DetachNURBSInterfaces(); }
   else if (mode == 1)
   {
      Array<int> faces;
      istringstream is(detach);
      int f;
      while (is >> f) { faces.Append(f); }
      const Mesh &topo = mesh.GetNURBSCore()->Topology();
      for (f = 0; faces.Size() == 0 && f < topo.GetNumFaces(); f++)
      {
         int e1, e2;
         topo.GetFaceElements(f, &e1, &e2);
         if (e2 >= 0) { faces.Append(f); }
      }
      mesh.DetachNURBSInterfaces(faces);
   }
   const nurbs::MeshExtension *mext = mesh.GetNURBSCore();
   {
      Array<int> det;
      mext->GetDetachedFaces(det);
      if (myid == 0)
      {
         cout << "Detached topology faces:";
         for (int f : det) { cout << ' ' << f; }
         cout << (det.Size() ? "" : " none") << '\n';
      }
   }

   // 2. Nonmatching sides: refine the classes of patch 0 further.
   if (p0r > 1)
   {
      Array<int> cls;
      for (int d = 0; d < dim; d++)
      {
         cls.Append(mext->PatchDirection(0, d).kclass);
      }
      cls.Sort();
      cls.Unique();
      for (int c : cls)
      {
         const Vector &v = mesh.GetNURBSCore()->GetBreakpoints(c).values;
         Vector add((v.Size() - 1)*(p0r - 1));
         for (int i = 0, k = 0; i < v.Size() - 1; i++)
         {
            for (int j = 1; j < p0r; j++)
            {
               add(k++) = v(i) + (v(i + 1) - v(i))*j/p0r;
            }
         }
         mesh.InsertNURBSBreakpoints(c, add);
      }
   }
   if (p0g > 0)
   {
      mext = mesh.GetNURBSCore();
      Array<int> degrees(mext->NumClasses());
      for (int c = 0; c < degrees.Size(); c++)
      {
         degrees[c] = mesh.GetNURBSGeometrySpec().cls[c].degree;
      }
      for (int d = 0; d < dim; d++)
      {
         const int c = mext->PatchDirection(0, d).kclass;
         degrees[c] = std::max(degrees[c], p0g);
      }
      mesh.ElevateNURBSGeometry(degrees);
   }
   for (int l = 0; l < sref; l++) { mesh.UniformRefinement(); }


   // 3. Distribute the mesh.
   Array<int> part;
   if (part_type == 1)
   {
      const int np = mesh.GetNURBSCore()->NumPatches();
      part.SetSize(mesh.GetNE());
      for (int e = 0; e < mesh.GetNE(); e++)
      {
         int ijk[3];
         const int p = mesh.GetNURBSCore()->GetElementPatch(e, ijk);
         part[e] = (int) ((long long) p*num_procs/np);
      }
   }
   ParMesh pmesh(MPI_COMM_WORLD, mesh, part_type == 1 ? part.GetData()
                 : nullptr);
   mesh.Clear();
   for (int l = 0; l < pref; l++) { pmesh.UniformRefinement(); }

   FunctionCoefficient u_ex(ExactU), f(RhsF);
   VectorFunctionCoefficient grad_ex(dim, ExactGradU);
   ConstantCoefficient one(1.0);

   real_t l2_prev = 0.0, h1_prev = 0.0;
   if (myid == 0)
   {
      cout << "\nlevel  elements    dofs   cells shared       L2 error  rate  "
           << "H1 error  rate     gap\n";
   }
   for (int level = 0; level < levels; level++)
   {
      if (level > 0) { pmesh.UniformRefinement(); }
      mext = pmesh.GetNURBSCore();

      // 4. The space: degree -o, and -p0o in the classes of patch 0.
      Array<int> degrees(mext->NumClasses());
      degrees = order;
      if (p0o > 0)
      {
         for (int d = 0; d < dim; d++)
         {
            degrees[mext->PatchDirection(0, d).kclass] = p0o;
         }
      }
      const int pmax = degrees.Max();
      auto *sext = new nurbs::SpaceExtension(
         *mext, nurbs::SpaceExtension::GeometryRespectingSpec(
            *mext, pmesh.GetNURBSGeometrySpec(), degrees), true);
      NURBSFECollection fec(pmax);
      ParFiniteElementSpace fes(&pmesh, sext, &fec);
      const HYPRE_BigInt size = fes.GlobalTrueVSize();

      const real_t k = (kappa < 0.0) ? (pmax + 1.0)*(pmax + 1.0) : kappa;

      // 5. SIPG: interior penalty on the interface cells (shared ones
      //    included) and Nitsche on the boundary.
      ParLinearForm b(&fes);
      b.AddDomainIntegrator(new DomainLFIntegrator(f));
      b.AddBdrFaceIntegrator(new DGDirichletLFIntegrator(u_ex, one, sigma, k));
      b.Assemble();

      ParBilinearForm a(&fes);
      a.AddDomainIntegrator(new DiffusionIntegrator(one));
      if (interior)
      {
         a.AddInteriorFaceIntegrator(new DGDiffusionIntegrator(one, sigma, k));
      }
      else
      {
         a.AddInterfaceFaceIntegrator(new DGDiffusionIntegrator(one, sigma, k));
      }
      a.AddBdrFaceIntegrator(new DGDiffusionIntegrator(one, sigma, k));
      a.Assemble();
      a.Finalize();

      ParGridFunction x(&fes);
      x = 0.0;
      HypreParMatrix *A = a.ParallelAssemble();
      HypreParVector *B = b.ParallelAssemble();
      HypreParVector X(A->GetComm(), A->GetGlobalNumCols(),
                       A->GetColStarts());
      X = 0.0;
      HypreBoomerAMG amg(*A);
      amg.SetPrintLevel(0);
      if (sigma == -1.0)
      {
         HyprePCG pcg(*A);
         pcg.SetTol(1e-12);
         pcg.SetMaxIter(2000);
         pcg.SetPrintLevel(0);
         pcg.SetPreconditioner(amg);
         pcg.Mult(*B, X);
      }
      else
      {
         GMRESSolver gmres(MPI_COMM_WORLD);
         gmres.SetAbsTol(0.0);
         gmres.SetRelTol(1e-12);
         gmres.SetMaxIter(2000);
         gmres.SetKDim(200);
         gmres.SetPrintLevel(0);
         gmres.SetOperator(*A);
         gmres.SetPreconditioner(amg);
         gmres.Mult(*B, X);
      }
      x.Distribute(X);
      delete A;
      delete B;

      const real_t l2 = x.ComputeL2Error(u_ex);
      const real_t h1 = x.ComputeGradError(&grad_ex);
      const real_t gap = pmesh.GlobalNURBSInterfaceGap();
      const nurbs::InterfaceCells *ic = pmesh.GetNURBSInterfaceCells();
      int nshared = pmesh.GetNSharedNURBSInterfaceFaces(), gshared;
      MPI_Allreduce(&nshared, &gshared, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      if (myid == 0)
      {
         cout << setw(5) << level << setw(10) << mext->GetNE() << setw(8)
              << size << setw(8) << (ic ? ic->Size() : 0) << setw(7)
              << gshared/2 << scientific << setprecision(3) << setw(15) << l2;
         cout << fixed << setprecision(2) << setw(6)
              << ((level > 0) ? log2(l2_prev/l2) : 0.0);
         cout << scientific << setprecision(3) << setw(10) << h1;
         cout << fixed << setprecision(2) << setw(6)
              << ((level > 0) ? log2(h1_prev/h1) : 0.0);
         cout << scientific << setprecision(1) << setw(9) << gap << '\n';
         cout.unsetf(ios::floatfield);
      }
      l2_prev = l2;
      h1_prev = h1;

      // (a mesh with detached interfaces cannot be written yet)
      if (visualization && level == levels - 1 && !mext->HasDetachedFaces())
      {
         char vishost[] = "localhost";
         int visport = 19916;
         socketstream sol_sock(vishost, visport);
         if (sol_sock.is_open())
         {
            sol_sock << "parallel " << num_procs << " " << myid << "\n";
            sol_sock.precision(8);
            sol_sock << "solution\n" << pmesh << x << flush;
         }
      }
   }

   return 0;
}
