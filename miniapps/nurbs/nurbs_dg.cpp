//                    MFEM NURBS Interior Penalty DG Miniapp
//
// Compile with: make nurbs_dg
//
// Sample runs:  nurbs_dg
//               nurbs_dg -m ../../data/square-disc-nurbs.mesh -o 3 -r 2 -c 3
//               nurbs_dg -m meshes/two-squares-nurbs-rot.mesh -o 2 -r 1 -c 3
//               nurbs_dg -m ../../data/beam-quad-nurbs.mesh -o 2 -r 1 -p0r 3
//                        -p0o 3 -c 3
//               nurbs_dg -m ../../data/square-disc-nurbs.mesh -o 2 -p0r 2
//                        -p0o 4 -p0g 3 -c 3
//               nurbs_dg -m ../../data/square-disc-nurbs.mesh -mode 1 -di "8"
//               nurbs_dg -m ../../data/beam-hex-nurbs.mesh -o 2 -r 1 -c 2
//               nurbs_dg -m meshes/two-cubes-nurbs-rot.mesh -o 2 -p0r 2 -c 2
//
// Description:  This miniapp solves the Poisson problem -Delta u = f with the
//               Dirichlet condition u = g on a multi-patch NURBS mesh, with
//               the patches coupled by symmetric interior penalty (SIPG).
//               The boundary condition is imposed weakly (Nitsche), with the
//               same face terms, as in example 14.
//
//               The interfaces between the patches are detached
//               (Mesh::DetachNURBSInterfaces): the knot classes, the mesh
//               and every space are split across them, and the two sides are
//               coupled only by the face terms, integrated on the overlay of
//               the two sides' knot spans (the interface cells).
//
//               -mode 0: every interface is detached. The natural NURBS space
//                        is then smooth inside every patch and discontinuous
//                        between patches (an L2 NURBS space).
//               -mode 1: the interfaces -di (topology faces) are detached:
//                        an H1 space that is discontinuous only there.
//               -mode 2: nothing is detached: the ordinary H1 space.
//
//               After detaching, the two sides of an interface may differ:
//               -p0r n splits every knot span of the knot classes of patch 0
//               into n parts, -p0o q gives these classes degree q in the
//               solution space, and -p0g q raises the degree of the geometry
//               there (exactly; the weights change), so the interfaces of
//               patch 0 become nonmatching.
//
//               NOTE: in an H1 problem (-mode 1), a DG-coupled interface is
//               a stopgap, used where the two sides cannot be matched. It is
//               not the desired result; conforming coupling across such
//               interfaces needs further research.
//
//               With -c n the miniapp refines n - 1 more times and prints
//               the L2 error and the broken H1 seminorm error with their
//               rates (optimal: p + 1 and p for degree p).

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
   const char *mesh_file = "../../data/square-disc-nurbs.mesh";
   int order = 2;
   int ref = 2;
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
   args.AddOption(&ref, "-r", "--refine", "Uniform refinements.");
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
                  "Add the face terms with AddInteriorFaceIntegrator (all "
                  "interior faces, where inside a patch they vanish) instead "
                  "of AddInterfaceFaceIntegrator (interface cells only).");
   args.AddOption(&visualization, "-vis", "--visualization", "-no-vis",
                  "--no-visualization", "Enable or disable GLVis.");
   args.Parse();
   if (!args.Good()) { args.PrintUsage(cout); return 1; }
   args.PrintOptions(cout);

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
      cout << "Detached topology faces:";
      for (int f : det) { cout << ' ' << f; }
      cout << (det.Size() ? "" : " none") << '\n';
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
   for (int l = 0; l < ref; l++) { mesh.UniformRefinement(); }

   FunctionCoefficient u_ex(ExactU), f(RhsF);
   VectorFunctionCoefficient grad_ex(dim, ExactGradU);
   ConstantCoefficient one(1.0);

   real_t l2_prev = 0.0, h1_prev = 0.0;
   cout << "\nlevel  elements   dofs   cells       L2 error  rate  "
        << "H1 error  rate     gap\n";
   for (int level = 0; level < levels; level++)
   {
      if (level > 0) { mesh.UniformRefinement(); }
      mext = mesh.GetNURBSCore();

      // 3. The space: degree -o, and -p0o in the classes of patch 0.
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
            *mext, mesh.GetNURBSGeometrySpec(), degrees), true);
      NURBSFECollection fec(pmax);
      FiniteElementSpace fes(&mesh, sext, &fec);

      const real_t k = (kappa < 0.0) ? (pmax + 1.0)*(pmax + 1.0) : kappa;

      // 4. SIPG: interior penalty on the interface cells (or all interior
      //    faces with -int) and Nitsche on the boundary.
      LinearForm b(&fes);
      b.AddDomainIntegrator(new DomainLFIntegrator(f));
      b.AddBdrFaceIntegrator(new DGDirichletLFIntegrator(u_ex, one, sigma, k));
      b.Assemble();

      BilinearForm a(&fes);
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
      const SparseMatrix &A = a.SpMat();

      GridFunction x(&fes);
      x = 0.0;
#ifdef MFEM_USE_SUITESPARSE
      UMFPackSolver solver;
      solver.SetOperator(A);
      solver.Mult(b, x);
#else
      GSSmoother M(A);
      if (sigma == -1.0)
      {
         PCG(A, M, b, x, 0, 20000, 1e-24, 0.0);
      }
      else
      {
         GMRES(A, M, b, x, 0, 20000, 200, 1e-24, 0.0);
      }
#endif

      const real_t l2 = x.ComputeL2Error(u_ex);
      const real_t h1 = x.ComputeGradError(&grad_ex);
      const real_t gap = mesh.NURBSInterfaceGap();
      cout << setw(5) << level << setw(10) << mesh.GetNE() << setw(7)
           << fes.GetVSize() << setw(8) << mesh.GetNumNURBSInterfaceFaces()
           << scientific << setprecision(3) << setw(15) << l2;
      cout << fixed << setprecision(2) << setw(6)
           << ((level > 0) ? log2(l2_prev/l2) : 0.0);
      cout << scientific << setprecision(3) << setw(10) << h1;
      cout << fixed << setprecision(2) << setw(6)
           << ((level > 0) ? log2(h1_prev/h1) : 0.0);
      cout << scientific << setprecision(1) << setw(9) << gap << '\n';
      cout.unsetf(ios::floatfield);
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
            sol_sock.precision(8);
            sol_sock << "solution\n" << mesh << x << flush;
         }
      }
   }

   return 0;
}
