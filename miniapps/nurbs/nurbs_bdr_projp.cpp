//             MFEM NURBS Boundary Projection Miniapp - Parallel Version
//
// Compile with: make nurbs_bdr_projp
//
// Sample runs:  mpirun -np 4 nurbs_bdr_projp
//               mpirun -np 4 nurbs_bdr_projp -m ../../data/square-disc-nurbs.mesh -o 3 -r 2 -l2
//               mpirun -np 4 nurbs_bdr_projp -m ../../data/beam-hex-nurbs.mesh -a 3 -o 2 -r 2 -l2
//               mpirun -np 4 nurbs_bdr_projp -m ../../data/beam-hex-nurbs.mesh -d -a 2 -o 3 -r 1 -l2
//               mpirun -np 4 nurbs_bdr_projp -m ../../data/cube-nurbs.mesh -o 3 -r 1 -pts 1
//
// Description:  Parallel version of nurbs_bdr_proj: a high-order NURBS field
//               on a parallel NURBS mesh is restricted to the NURBS submesh of
//               whole boundary patches (or, with -d, of whole patches) given
//               by attributes, and projected onto a linear NURBS space on the
//               submesh.
//
//               1. ParNURBSSubMesh creates the global NURBS submesh and
//                  partitions it (independently of the parent partition);
//                  ParNURBSSubMesh::Transfer() computes the exact trace.
//               2. The linear NURBS mesh is created from the serial submesh,
//                  ParNURBSSubMesh::GetSerialMesh(), with
//                  Mesh::GetLinearNURBSMesh(), and partitioned such that its
//                  true DOFs are distributed as those of the submesh space,
//                  see ParMesh(const ParFiniteElementSpace&, Mesh&).
//               3. NURBSGridTransfer maps the trace to the linear space by
//                  interpolation (default) or L2 projection (-l2), and back.
//
//               The errors are the same as in the serial version, up to
//               round-off and the parallel solver tolerance.

#include "mfem.hpp"
#include <fstream>
#include <iostream>
#include <memory>

using namespace std;
using namespace mfem;

// The exact field.
real_t ExactField(const Vector &x)
{
   real_t f = sin(M_PI*x(0) + 0.3);
   if (x.Size() > 1) { f *= cos(0.8*M_PI*x(1)); }
   if (x.Size() > 2) { f *= 1.0 + 0.5*x(2); }
   return f;
}

int main(int argc, char *argv[])
{
   // 1. Initialize MPI and HYPRE.
   Mpi::Init(argc, argv);
   const int myid = Mpi::WorldRank();
   Hypre::Init();

   // 2. Parse command-line options.
   const char *mesh_file = "../../data/square-disc-nurbs.mesh";
   int ref_levels = 1;
   int order = -1;
   Array<int> attributes;
   bool domain = false;
   bool l2_projection = false;
   int point_set = 0;
   bool visualization = true;
   bool visit = false;

   OptionsParser args(argc, argv);
   args.AddOption(&mesh_file, "-m", "--mesh", "NURBS mesh file to use.");
   args.AddOption(&ref_levels, "-r", "--refine",
                  "Number of uniform (knot insertion) refinements.");
   args.AddOption(&order, "-o", "--order",
                  "Order (degree) of the NURBS mesh and field; -1 keeps the "
                  "order of the mesh.");
   args.AddOption(&attributes, "-a", "--attributes",
                  "Boundary (or, with -d, domain) attributes of the part; "
                  "default: all.");
   args.AddOption(&domain, "-d", "--domain", "-b", "--boundary",
                  "Select a part of the domain, or of the boundary.");
   args.AddOption(&l2_projection, "-l2", "--l2-projection", "-int",
                  "--interpolation",
                  "Map to the linear space by L2 projection or interpolation.");
   args.AddOption(&point_set, "-pts", "--points",
                  "Vertices of the linear mesh: 0 - Demko, 1 - Greville, "
                  "2 - Botella.");
   args.AddOption(&visualization, "-vis", "--visualization", "-no-vis",
                  "--no-visualization",
                  "Enable or disable GLVis visualization.");
   args.AddOption(&visit, "-visit", "--visit-datafiles", "-no-visit",
                  "--no-visit-datafiles",
                  "Save data files for VisIt (visit.llnl.gov) visualization.");
   args.ParseCheck();
   MFEM_VERIFY(0 <= point_set && point_set <= 2, "Invalid point set.");
   const NURBSPointSet pset = (point_set == 0) ? NURBSPointSet::DEMKO :
                              (point_set == 1) ? NURBSPointSet::GREVILLE :
                              NURBSPointSet::BOTELLA;

   // 3. Read, refine and (optionally) elevate the serial NURBS mesh, then
   //    partition it.
   Mesh mesh(mesh_file, 1, 1);
   MFEM_VERIFY(mesh.IsNURBS(), "The mesh must be a NURBS mesh.");
   for (int l = 0; l < ref_levels; l++) { mesh.UniformRefinement(); }
   if (order > 0) { mesh.DegreeElevate(order, order); }
   order = mesh.NURBSExt()->GetOrder();
   MFEM_VERIFY(order != NURBSFECollection::VariableOrder,
               "Meshes with variable order are not supported.");
   if (attributes.Size() == 0)
   {
      attributes = domain ? mesh.attributes : mesh.bdr_attributes;
   }
   ParMesh pmesh(MPI_COMM_WORLD, mesh);

   // 4. A high-order field: the L2 projection of the exact function.
   NURBSFECollection fec(order);
   ParFiniteElementSpace fes(&pmesh, nullptr, &fec);
   FunctionCoefficient exact(ExactField);
   ParGridFunction u(&fes);
   {
      ParBilinearForm m(&fes);
      m.AddDomainIntegrator(new MassIntegrator);
      m.Assemble();
      m.Finalize();
      std::unique_ptr<HypreParMatrix> M(m.ParallelAssemble());
      ParLinearForm b(&fes);
      b.AddDomainIntegrator(new DomainLFIntegrator(exact));
      b.Assemble();
      std::unique_ptr<HypreParVector> B(b.ParallelAssemble());
      HypreParVector X(*B);
      X = 0.0;
      HypreDiagScale prec(*M);
      CGSolver cg(MPI_COMM_WORLD);
      cg.SetRelTol(1e-12);
      cg.SetMaxIter(2000);
      cg.SetPreconditioner(prec);
      cg.SetOperator(*M);
      cg.Mult(*B, X);
      u.SetFromTrueDofs(X);
   }
   // GetGlobalNE() and GlobalTrueVSize() are collective.
   const long long ne = pmesh.GetGlobalNE();
   const HYPRE_BigInt ndofs = fes.GlobalTrueVSize();
   if (myid == 0)
   {
      cout << "Parent mesh: " << ne << " elements, order " << order << ", "
           << ndofs << " DOFs." << endl;
   }

   // 5. The parallel NURBS submesh and the trace of the field.
   const auto from = domain ? SubMesh::From::Domain : SubMesh::From::Boundary;
   ParNURBSSubMesh sub(pmesh, from, attributes);
   // Use a separate collection: NURBS finite elements keep the knot vectors
   // of the patch they were last used on.
   NURBSFECollection sub_fec(order);
   ParFiniteElementSpace sub_fes(&sub, nullptr, &sub_fec);
   ParGridFunction u_sub(&sub_fes);
   ParNURBSSubMesh::Transfer(u, u_sub);
   const long long sub_ne = sub.GetGlobalNE();
   const HYPRE_BigInt sub_ndofs = sub_fes.GlobalTrueVSize();
   if (myid == 0)
   {
      cout << "NURBS submesh: dimension " << sub.Dimension() << ", "
           << sub_ne << " elements, " << sub_ndofs << " DOFs." << endl;
   }

   // 6. The linear NURBS mesh, partitioned compatibly with the submesh
   //    space, and the projection of the trace.
   Mesh lo_serial = sub.GetSerialMesh().GetLinearNURBSMesh(
                       *sub_fes.GetNURBSext(), pset);
   ParMesh lo_mesh(sub_fes, lo_serial);
   NURBSFECollection lo_fec(1);
   ParFiniteElementSpace lo_fes(&lo_mesh, &lo_fec);
   const auto method = l2_projection ?
                       NURBSGridTransfer::Method::L2_PROJECTION :
                       NURBSGridTransfer::Method::INTERPOLATION;
   NURBSGridTransfer transfer(sub_fes, lo_fes, method);
   ParGridFunction u_lo(&lo_fes), u_back(&sub_fes);
   transfer.ForwardOperator().Mult(u_sub, u_lo);
   transfer.BackwardOperator().Mult(u_lo, u_back);
   const long long lo_ne = lo_mesh.GetGlobalNE();
   const HYPRE_BigInt lo_ndofs = lo_fes.GlobalTrueVSize();
   if (myid == 0)
   {
      cout << "Linear NURBS mesh: " << lo_ne << " elements, " << lo_ndofs
           << " DOFs." << endl;
   }

   // 7. Relative L2 errors, ||u_h - u||/||u|| on the respective mesh.
   auto rel_error = [&](ParGridFunction &x)
   {
      ParGridFunction z(x.ParFESpace());
      z = 0.0;
      return x.ComputeL2Error(exact)/z.ComputeL2Error(exact);
   };
   const real_t err_parent = rel_error(u);
   const real_t err_sub = rel_error(u_sub);
   const real_t err_lo = rel_error(u_lo);
   ParGridFunction diff(u_back);
   diff -= u_sub;
   real_t umax = u_sub.Normlinf();
   MPI_Allreduce(MPI_IN_PLACE, &umax, 1, MPITypeMap<real_t>::mpi_type,
                 MPI_MAX, MPI_COMM_WORLD);
   real_t lmax = diff.Normlinf();
   MPI_Allreduce(MPI_IN_PLACE, &lmax, 1, MPITypeMap<real_t>::mpi_type,
                 MPI_MAX, MPI_COMM_WORLD);
   const real_t err_back = lmax/std::max(umax, real_t(1e-300));
   if (myid == 0)
   {
      cout << "Relative L2 errors:\n"
           << "   high-order field:                " << err_parent << '\n'
           << "   trace on the part:               " << err_sub << '\n'
           << "   linear field on the part:        " << err_lo << '\n'
           << "Round trip high -> linear -> high:  " << err_back
           << " (relative max norm)" << endl;
   }
   MFEM_VERIFY(err_back < 1e-6, "The round trip failed.");

   // 8. Save and visualize.
   if (visit)
   {
      VisItDataCollection sub_dc("NURBS-Bdr-Proj-Parallel-trace", &sub);
      sub_dc.RegisterField("u", &u_sub);
      sub_dc.Save();
      VisItDataCollection lo_dc("NURBS-Bdr-Proj-Parallel-linear", &lo_mesh);
      lo_dc.RegisterField("u", &u_lo);
      lo_dc.Save();
   }
   if (visualization)
   {
      char vishost[] = "localhost";
      int visport = 19916;
      socketstream sol_sock(vishost, visport);
      sol_sock << "parallel " << Mpi::WorldSize() << " " << myid << "\n";
      sol_sock.precision(8);
      sol_sock << "solution\n" << lo_mesh << u_lo
               << "window_title 'Linear NURBS field'" << flush;
   }

   return 0;
}
