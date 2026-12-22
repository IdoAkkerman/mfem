//                  MFEM NURBS Boundary Projection Miniapp
//
// Compile with: make nurbs_bdr_proj
//
// Sample runs:  nurbs_bdr_proj
//               nurbs_bdr_proj -m ../../data/square-disc-nurbs.mesh -o 3 -r 2 -l2
//               nurbs_bdr_proj -m ../../data/beam-hex-nurbs.mesh -a 3 -o 2 -r 2 -l2
//               nurbs_bdr_proj -m ../../data/cube-nurbs.mesh -o 3 -r 1 -pts 1
//               nurbs_bdr_proj -m ../../data/beam-hex-nurbs.mesh -d -a 2 -o 3 -r 1 -l2
//
// Description:  This miniapp restricts a high-order NURBS field to a part of
//               the boundary (or of the domain) of a NURBS mesh, and projects
//               the restriction onto a linear NURBS space on that part, e.g.
//               to export boundary data of an isogeometric simulation to a
//               code or file format that needs linear (vertex) data.
//
//               The part is given by boundary attributes (or, with -d, by
//               domain attributes) and must consist of whole patch faces (or
//               whole patches). The steps are:
//
//               1. NURBSSubMesh::CreateFromBoundary() creates a NURBS mesh of
//                  dimension dim-1 from the boundary patches, with the knot
//                  vectors, control points and weights of the parent, and
//                  NURBSSubMesh::Transfer() copies the DOFs of the parent
//                  field on these patches: the exact trace.
//               2. Mesh::GetLinearNURBSMesh() creates a linear NURBS mesh
//                  whose vertices (control points) are the Demko (default),
//                  Greville or Botella points of the submesh space, with the
//                  same number of DOFs.
//               3. NURBSGridTransfer maps the trace to the linear space, by
//                  interpolation at these points (default) or by L2
//                  projection (-l2), and back (a left inverse).
//
//               The miniapp prints the relative L2 errors of the trace and of the
//               linear field with respect to the exact function, and the
//               error of the round trip high-order -> linear -> high-order.
//               See nurbs_bdr_projp.cpp for the parallel version.

#include "mfem.hpp"
#include <fstream>
#include <iostream>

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
   // 1. Parse command-line options.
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
   args.Parse();
   if (!args.Good())
   {
      args.PrintUsage(cout);
      return 1;
   }
   args.PrintOptions(cout);
   MFEM_VERIFY(0 <= point_set && point_set <= 2, "Invalid point set.");
   const NURBSPointSet pset = (point_set == 0) ? NURBSPointSet::DEMKO :
                              (point_set == 1) ? NURBSPointSet::GREVILLE :
                              NURBSPointSet::BOTELLA;

   // 2. Read, refine and (optionally) elevate the NURBS mesh.
   Mesh mesh(mesh_file, 1, 1);
   MFEM_VERIFY(mesh.IsNURBS(), "The mesh must be a NURBS mesh.");
   for (int l = 0; l < ref_levels; l++) { mesh.UniformRefinement(); }
   if (order > 0) { mesh.DegreeElevate(order, order); }
   order = mesh.NURBSExt()->GetOrder();
   MFEM_VERIFY(order != NURBSFECollection::VariableOrder,
               "Meshes with variable order are not supported.");

   // 3. A high-order field: the L2 projection of the exact function.
   NURBSFECollection fec(order);
   FiniteElementSpace fes(&mesh, nullptr, &fec);
   FunctionCoefficient exact(ExactField);
   GridFunction u(&fes);
   {
      BilinearForm m(&fes);
      m.AddDomainIntegrator(new MassIntegrator);
      m.Assemble();
      m.Finalize();
      LinearForm b(&fes);
      b.AddDomainIntegrator(new DomainLFIntegrator(exact));
      b.Assemble();
      DSmoother prec(m.SpMat());
      u = 0.0;
      PCG(m.SpMat(), prec, b, u, 0, 2000, 1e-24, 0.0);
   }
   cout << "Parent mesh: " << mesh.GetNE() << " elements, "
        << mesh.NURBSExt()->GetNP() << " patches, order " << order << ", "
        << fes.GetTrueVSize() << " DOFs." << endl;

   // 4. The NURBS submesh and the trace (restriction) of the field.
   if (attributes.Size() == 0)
   {
      attributes = domain ? mesh.attributes : mesh.bdr_attributes;
   }
   NURBSSubMesh sub = domain ? NURBSSubMesh::CreateFromDomain(mesh, attributes)
                      : NURBSSubMesh::CreateFromBoundary(mesh, attributes);
   // Use a separate collection: NURBS finite elements keep the knot vectors
   // of the patch they were last used on.
   NURBSFECollection sub_fec(order);
   FiniteElementSpace sub_fes(&sub, nullptr, &sub_fec);
   GridFunction u_sub(&sub_fes);
   NURBSSubMesh::Transfer(u, u_sub);
   cout << "NURBS submesh: dimension " << sub.Dimension() << ", "
        << sub.GetNE() << " elements, " << sub.NURBSExt()->GetNP()
        << " patches, " << sub_fes.GetTrueVSize() << " DOFs." << endl;

   // 5. The linear NURBS mesh and the projection of the trace.
   Mesh lo_mesh = sub.GetLinearNURBSMesh(*sub_fes.GetNURBSext(), pset);
   NURBSFECollection lo_fec(1);
   FiniteElementSpace lo_fes(&lo_mesh, &lo_fec);
   const auto method = l2_projection ?
                       NURBSGridTransfer::Method::L2_PROJECTION :
                       NURBSGridTransfer::Method::INTERPOLATION;
   NURBSGridTransfer transfer(sub_fes, lo_fes, method);
   GridFunction u_lo(&lo_fes), u_back(&sub_fes);
   transfer.ForwardOperator().Mult(u_sub, u_lo);
   transfer.BackwardOperator().Mult(u_lo, u_back);
   cout << "Linear NURBS mesh: " << lo_mesh.GetNE() << " elements, "
        << lo_fes.GetTrueVSize() << " DOFs." << endl;

   // 6. Relative L2 errors, ||u_h - u||/||u|| on the respective mesh.
   auto rel_error = [&](GridFunction &x)
   {
      GridFunction z(x.FESpace());
      z = 0.0;
      return x.ComputeL2Error(exact)/z.ComputeL2Error(exact);
   };
   const real_t err_parent = rel_error(u);
   const real_t err_sub = rel_error(u_sub);
   const real_t err_lo = rel_error(u_lo);
   GridFunction diff(u_back);
   diff -= u_sub;
   const real_t err_back = diff.Normlinf()/std::max(u_sub.Normlinf(),
                                                    real_t(1e-300));
   cout << "Relative L2 errors:\n"
        << "   high-order field:                " << err_parent << '\n'
        << "   trace on the part:               " << err_sub << '\n'
        << "   linear field on the part:        " << err_lo << '\n'
        << "Round trip high -> linear -> high:  " << err_back
        << " (relative max norm)" << endl;
   MFEM_VERIFY(err_back < 1e-6, "The round trip failed.");

   // 7. Save and visualize.
   if (visit)
   {
      VisItDataCollection sub_dc("NURBS-Bdr-Proj-trace", &sub);
      sub_dc.RegisterField("u", &u_sub);
      sub_dc.Save();
      VisItDataCollection lo_dc("NURBS-Bdr-Proj-linear", &lo_mesh);
      lo_dc.RegisterField("u", &u_lo);
      lo_dc.Save();
   }
   if (visualization)
   {
      char vishost[] = "localhost";
      int visport = 19916;
      socketstream sol_sock(vishost, visport);
      if (sol_sock.is_open())
      {
         sol_sock.precision(8);
         sol_sock << "solution\n" << lo_mesh << u_lo
                  << "window_title 'Linear NURBS field'" << flush;
      }
   }
   return 0;
}
