//                    MFEM NURBS n-gon patches: convergence miniapp
//
// Compile with: make nurbs_ngon
//
// Sample runs:
//    nurbs_ngon -m tri -o 2 -r 3
//    nurbs_ngon -m mixed -o 3 -q 3 -r 3
//    nurbs_ngon -m tri -o 4 -prob n -r 3
//    nurbs_ngon -m tri -o 3 -q 2 -r 1 -prob l
//
// Description: Builds a NURBS mesh with triangular or polygonal patches with
//              the n-gon generator of the new NURBS core
//              (ngon/IMPLEMENTATION.md), and solves a Poisson problem with a
//              smooth exact solution on a sequence of uniformly refined
//              meshes. The space is the natural NURBS space of order p
//              (Mesh::NewNaturalFECollection, as ex1 -o p): C0 between the
//              blocks of a cell, made smooth across the cuts by the
//              prolongation P of the space, which FormLinearSystem applies.
//              Prints the L2 and H1 errors and the rates.
//
//              Problems: -prob d: -Delta u = f, u = 0 on the boundary
//              (u = B s with B vanishing on the boundary, the ex1 path);
//              -prob n: -Delta u + u = f with the exact normal derivative
//              (no essential conditions).

#include "mfem.hpp"
#include <fstream>
#include <iostream>

using namespace std;
using namespace mfem;

// Boundary lines a.x + b = 0 of the domain (polygonal domains); empty: unit
// disc (B = 1 - |x|^2).
static vector<array<real_t, 3>> lines;

static real_t S(const Vector &x) { return sin(x(0) + 1.0)*cos(2.0*x(1)) + 1.5; }
static void GradS(const Vector &x, Vector &g)
{
   g.SetSize(2);
   g(0) = cos(x(0) + 1.0)*cos(2.0*x(1));
   g(1) = -2.0*sin(x(0) + 1.0)*sin(2.0*x(1));
}
static real_t LapS(const Vector &x)
{
   return -5.0*sin(x(0) + 1.0)*cos(2.0*x(1));
}

// B, grad B, Laplacian of B
static void Bfun(const Vector &x, real_t &B, Vector &gB, real_t &lB)
{
   gB.SetSize(2);
   if (lines.empty())
   {
      B = 1.0 - x*x;
      gB(0) = -2.0*x(0);
      gB(1) = -2.0*x(1);
      lB = -4.0;
      return;
   }
   const int n = static_cast<int>(lines.size());
   vector<real_t> l(n);
   for (int i = 0; i < n; i++)
   {
      l[i] = lines[i][0]*x(0) + lines[i][1]*x(1) + lines[i][2];
   }
   B = 1.0;
   for (int i = 0; i < n; i++) { B *= l[i]; }
   gB = 0.0;
   lB = 0.0;
   for (int i = 0; i < n; i++)
   {
      real_t pi = 1.0;
      for (int j = 0; j < n; j++) { if (j != i) { pi *= l[j]; } }
      gB(0) += lines[i][0]*pi;
      gB(1) += lines[i][1]*pi;
      for (int k = 0; k < n; k++)
      {
         if (k == i) { continue; }
         real_t pik = 1.0;
         for (int j = 0; j < n; j++) { if (j != i && j != k) { pik *= l[j]; } }
         lB += (lines[i][0]*lines[k][0] + lines[i][1]*lines[k][1])*pik;
      }
   }
}

static bool dirichlet = true;
static bool linear = false; // patch test: u = 1 + x + 2 y

static real_t Exact(const Vector &x)
{
   if (linear) { return 1.0 + x(0) + 2.0*x(1); }
   if (!dirichlet) { return S(x); }
   real_t B, lB;
   Vector gB;
   Bfun(x, B, gB, lB);
   return B*S(x);
}

static void ExactGrad(const Vector &x, Vector &g)
{
   if (linear) { g.SetSize(2); g(0) = 1.0; g(1) = 2.0; return; }
   GradS(x, g);
   if (!dirichlet) { return; }
   real_t B, lB;
   Vector gB;
   Bfun(x, B, gB, lB);
   const real_t s = S(x);
   g *= B;
   g.Add(s, gB);
}

static real_t Rhs(const Vector &x)
{
   if (linear) { return Exact(x); }
   if (!dirichlet) { return -LapS(x) + S(x); }
   real_t B, lB;
   Vector gB, gS;
   Bfun(x, B, gB, lB);
   GradS(x, gS);
   return -(lB*S(x) + 2.0*(gB*gS) + B*LapS(x));
}

// The test meshes. Each sets the boundary lines of the domain.
static Mesh *MakeMesh(const string &name, int q, int spans, real_t cap,
                      string &report)
{
   nurbs::NGonMeshBuilder b(2);
   b.SetDegree(q);
   b.SetCapSize(cap);
   b.SetDefaultSpans(spans);
   lines.clear();
   auto Line = [&](real_t x0, real_t y0, real_t x1, real_t y1)
   {
      // a.x + b = 0 through the two points
      const real_t a0 = y1 - y0, a1 = x0 - x1;
      lines.push_back({a0, a1, -(a0*x0 + a1*y0)});
   };
   if (name == "tri")
   {
      b.AddVertex(0.0, 0.0);
      b.AddVertex(1.0, 0.0);
      b.AddVertex(0.3, 0.9);
      b.AddPolygon({0, 1, 2});
      Line(0, 0, 1, 0);
      Line(1, 0, 0.3, 0.9);
      Line(0.3, 0.9, 0, 0);
   }
   else if (name == "mixed")
   {
      // a triangle with a quadrilateral on every edge
      const real_t X[9][2] = {{0, 0}, {1, 0}, {0.5, 0.8}, {0, -0.6}, {1, -0.6},
         {1.6, 0.3}, {1.1, 1.1}, {-0.1, 1.1}, {-0.6, 0.3}
      };
      for (int i = 0; i < 9; i++) { b.AddVertex(X[i][0], X[i][1]); }
      b.AddPolygon({0, 1, 2});
      b.AddPolygon({3, 4, 1, 0});
      b.AddPolygon({1, 5, 6, 2});
      b.AddPolygon({2, 7, 8, 0});
      const int outline[9] = {3, 4, 1, 5, 6, 2, 7, 8, 0};
      for (int i = 0; i < 9; i++)
      {
         const int a = outline[i], c = outline[(i + 1) % 9];
         Line(X[a][0], X[a][1], X[c][0], X[c][1]);
      }
   }
   else
   {
      MFEM_ABORT("unknown mesh " << name);
   }
   Mesh *mesh = b.Build();
   report = b.Report();
   return mesh;
}

int main(int argc, char *argv[])
{
   string mesh_name = "tri";
   int order = 2;
   int q = 2;
   int spans = 6;
   real_t cap = 0.25;
   int ref_levels = 3;
   string prob = "d";
   bool print_mesh = false;
   bool visualization = false;

   OptionsParser args(argc, argv);
   args.AddOption(&mesh_name, "-m", "--mesh", "Mesh: tri, mixed.");
   args.AddOption(&order, "-o", "--order", "Order p of the space.");
   args.AddOption(&q, "-q", "--geometry-degree", "Degree of the geometry.");
   args.AddOption(&spans, "-s", "--spans", "Knot spans per edge.");
   args.AddOption(&cap, "-cap", "--cap", "Relative size of the C0 cap.");
   args.AddOption(&ref_levels, "-r", "--refine", "Refinement levels.");
   args.AddOption(&prob, "-prob", "--problem",
                  "d: Dirichlet Poisson, n: Neumann reaction-diffusion, "
                  "l: linear patch test (Neumann, exact in the space).");
   args.AddOption(&print_mesh, "-pm", "--print-mesh", "-no-pm",
                  "--no-print-mesh", "Save the coarse mesh (ngon.mesh).");
   args.AddOption(&visualization, "-vis", "--visualization", "-no-vis",
                  "--no-visualization", "Enable or disable GLVis "
                  "visualization (not available yet: GLVis cannot read "
                  "NURBS mesh v1.3).");
   args.ParseCheck();
   if (visualization)
   {
      cout << "Note: no visualization, GLVis cannot read NURBS mesh v1.3 "
           "(n-gon cells) yet.\n";
   }
   dirichlet = (prob == "d");
   linear = (prob == "l");

   string report;
   Mesh *mesh = MakeMesh(mesh_name, q, spans, cap, report);
   cout << report;
   cout << "geometry in the smooth space: " << mesh->NURBSNGonGeometryError()
        << '\n';
   if (print_mesh)
   {
      ofstream os("ngon.mesh");
      os.precision(17);
      mesh->Print(os);
   }

   FunctionCoefficient u(Exact), f(Rhs);
   VectorFunctionCoefficient gu(2, ExactGrad);
   real_t l2_old = 0.0, h1_old = 0.0;
   cout << "level  true dofs     L2 error  rate     H1 error  rate\n";
   for (int l = 0; l <= ref_levels; l++)
   {
      if (l > 0) { mesh->UniformRefinement(); }
      FiniteElementCollection *fec = mesh->NewNaturalFECollection(order);
      FiniteElementSpace fes(mesh, fec);
      {
         // check: the geometry lies in the smooth space of order p (exact
         // transfer into the C0 space, then x = P R x)
         const FiniteElementSpace *nfes = mesh->GetNodes()->FESpace();
         FiniteElementSpace vfes(mesh, fec, 2, Ordering::byVDIM);
         nurbs::TransferOperator T(*nfes->GetNURBSCore(),
                                   *vfes.GetNURBSCore(), 2, Ordering::byVDIM);
         Vector xg(vfes.GetVSize()), t(vfes.GetTrueVSize()), y(xg.Size());
         T.Mult(*mesh->GetNodes(), xg);
         vfes.GetConformingRestriction()->Mult(xg, t);
         vfes.GetConformingProlongation()->Mult(t, y);
         y -= xg;
         MFEM_VERIFY(y.Normlinf() <= 1e-10*xg.Normlinf(),
                     "the geometry is not in the space of order " << order
                     << ": |PRx - x|/|x| = " << y.Normlinf()/xg.Normlinf());
      }

      Array<int> ess_tdof_list;
      if (dirichlet && mesh->bdr_attributes.Size())
      {
         Array<int> ess_bdr(mesh->bdr_attributes.Max());
         ess_bdr = 1;
         fes.GetEssentialTrueDofs(ess_bdr, ess_tdof_list);
      }
      LinearForm b(&fes);
      b.AddDomainIntegrator(new DomainLFIntegrator(f));
      if (!dirichlet)
      {
         b.AddBoundaryIntegrator(new BoundaryNormalLFIntegrator(gu));
      }
      b.Assemble();
      GridFunction x(&fes);
      x = 0.0;
      BilinearForm a(&fes);
      a.AddDomainIntegrator(new DiffusionIntegrator);
      ConstantCoefficient one(1.0);
      if (!dirichlet) { a.AddDomainIntegrator(new MassIntegrator(one)); }
      a.Assemble();
      OperatorPtr A;
      Vector B, X;
      a.FormLinearSystem(ess_tdof_list, x, b, A, X, B);
#ifdef MFEM_USE_SUITESPARSE
      UMFPackSolver solver;
      solver.SetOperator(*A);
      solver.Mult(B, X);
#else
      GSSmoother M((SparseMatrix&)(*A));
      CGSolver cg;
      cg.SetOperator(*A);
      cg.SetPreconditioner(M);
      cg.SetRelTol(1e-14);
      cg.SetAbsTol(0.0);
      cg.SetMaxIter(100000);
      cg.SetPrintLevel(0);
      cg.Mult(B, X);
      MFEM_VERIFY(cg.GetConverged(), "CG did not converge ("
                  << cg.GetNumIterations() << " iterations, relative "
                  "residual " << cg.GetFinalRelNorm() << ")");
#endif
      a.RecoverFEMSolution(X, b, x);

      const real_t l2 = x.ComputeL2Error(u);
      const real_t h1 = x.ComputeGradError(&gu);
      cout << setw(5) << l << setw(11) << fes.GetTrueVSize() << "  "
           << scientific << setprecision(3) << l2 << "  ";
      if (l > 0) { cout << fixed << setprecision(2) << log2(l2_old/l2); }
      else { cout << "    "; }
      cout << "  " << scientific << setprecision(3) << h1 << "  ";
      if (l > 0) { cout << fixed << setprecision(2) << log2(h1_old/h1); }
      cout << '\n' << defaultfloat;
      if (linear)
      {
         // the linear function is in the space: exact up to quadrature
         MFEM_VERIFY(l2 < 1e-9 && h1 < 1e-8, "patch test failed");
      }
      l2_old = l2;
      h1_old = h1;
      delete fec;
   }
   delete mesh;
   return 0;
}
