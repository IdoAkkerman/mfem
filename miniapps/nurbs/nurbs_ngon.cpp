//                    MFEM NURBS n-gon patches: convergence miniapp
//
// Compile with: make nurbs_ngon
//
// Sample runs:
//    nurbs_ngon -m tri -o 2 -r 3
//    nurbs_ngon -m mixed -o 3 -q 3 -r 3
//    nurbs_ngon -m tri -o 4 -prob n -r 3
//    nurbs_ngon -m tri -o 3 -q 2 -r 1 -prob l
//    nurbs_ngon -m mixed -ez 2 -o 2 -r 2
//    nurbs_ngon -m poly -ez 1 -o 2 -r 1 -prob l
//    nurbs_ngon -m square2 -o 2 -r 2
//    nurbs_ngon -m mixed -dg -o 2 -r 2
//    nurbs_ngon -m tet -prob n -o 2 -r 1
//    nurbs_ngon -m pyr -s 2 -prob n -o 2 -r 1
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
//
//              -ez N extrudes the 2D mesh into N layers over 0 <= z <= 1
//              (prisms, extruded polygons and hexahedra,
//              nurbs::ExtrudeNGonMesh); the exact solutions then also depend
//              on z, and B has the factor z (1 - z). The meshes tet (a
//              tetrahedron) and hpt (a hexahedron, a prism and a
//              tetrahedron) and pyr (a pyramid and a tetrahedron) are 3D
//              cells of the generator (-prob n and l).
//
//              DG interfaces: the mesh square2 (two triangles whose cuts of
//              the shared edge differ) has a DG composite interface; -dg is
//              the DG mode (Mesh::DetachNURBSInterfaces: every interface
//              between blocks DG). The DG interfaces get symmetric interior
//              penalty terms. In H1 the DG coupling of a composite
//              interface is a stopgap, not the desired result, and needs
//              further research.

#include "mfem.hpp"
#include <array>
#include <cmath>
#include <vector>
#include <fstream>
#include <iostream>

using namespace std;
using namespace mfem;

// Boundary lines a.x + b = 0 of the domain, and whether the unit circle is
// part of the boundary: B = (1 - |x|^2)^circle prod_i (a_i.x + b_i).
static vector<array<real_t, 3>> lines;
static bool circle = false;

// In 3D (extruded meshes) S has the factor cos(z) and B the factor z (1-z).
static real_t Cz(const Vector &x) { return (x.Size() == 3) ? cos(x(2)) : 1.0; }
static real_t S(const Vector &x)
{
   return sin(x(0) + 1.0)*cos(2.0*x(1))*Cz(x) + 1.5;
}
static void GradS(const Vector &x, Vector &g)
{
   g.SetSize(x.Size());
   g(0) = cos(x(0) + 1.0)*cos(2.0*x(1))*Cz(x);
   g(1) = -2.0*sin(x(0) + 1.0)*sin(2.0*x(1))*Cz(x);
   if (x.Size() == 3) { g(2) = -sin(x(0) + 1.0)*cos(2.0*x(1))*sin(x(2)); }
}
static real_t LapS(const Vector &x)
{
   return -(x.Size() == 3 ? 6.0 : 5.0)*sin(x(0) + 1.0)*cos(2.0*x(1))*Cz(x);
}

// The product of the lines: value, gradient, Laplacian
static void Lfun(const Vector &x, real_t &B, Vector &gB, real_t &lB);

// B, grad B, Laplacian of B
static void Bfun(const Vector &x, real_t &B, Vector &gB, real_t &lB)
{
   Lfun(x, B, gB, lB);
   if (circle)
   {
      const real_t C = 1.0 - (x(0)*x(0) + x(1)*x(1)), lC = -4.0;
      Vector gC(2);
      gC(0) = -2.0*x(0);
      gC(1) = -2.0*x(1);
      lB = C*lB + 2.0*(gC*gB) + B*lC;
      gB *= C;
      gB.Add(B, gC);
      B *= C;
   }
   if (x.Size() == 3)
   {
      const real_t z = x(2), Z = z*(1.0 - z), dZ = 1.0 - 2.0*z, lZ = -2.0;
      lB = lB*Z + B*lZ;
      const real_t g0 = gB(0), g1 = gB(1);
      gB.SetSize(3); // (does not keep the values)
      gB(0) = g0*Z;
      gB(1) = g1*Z;
      gB(2) = B*dZ;
      B *= Z;
   }
}

static void Lfun(const Vector &x, real_t &B, Vector &gB, real_t &lB)
{
   gB.SetSize(2);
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
   if (linear)
   {
      return 1.0 + x(0) + 2.0*x(1) - ((x.Size() == 3) ? 0.5*x(2) : 0.0);
   }
   if (!dirichlet) { return S(x); }
   real_t B, lB;
   Vector gB;
   Bfun(x, B, gB, lB);
   return B*S(x);
}

static void ExactGrad(const Vector &x, Vector &g)
{
   if (linear)
   {
      g.SetSize(x.Size());
      g(0) = 1.0;
      g(1) = 2.0;
      if (x.Size() == 3) { g(2) = -0.5; }
      return;
   }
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
   circle = false;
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
   else if (name == "pent" || name == "hex" || name == "hept" ||
            name == "oct")
   {
      // a regular polygon
      const int n = (name == "pent") ? 5 : (name == "hex") ? 6 :
                    (name == "hept") ? 7 : 8;
      Array<int> v(n);
      for (int i = 0; i < n; i++)
      {
         const real_t t = 2*M_PI*i/n + 0.1;
         v[i] = b.AddVertex(std::cos(t), std::sin(t));
      }
      b.AddPolygon(v);
      for (int i = 0; i < n; i++)
      {
         const real_t t0 = 2*M_PI*i/n + 0.1, t1 = 2*M_PI*(i + 1)/n + 0.1;
         Line(std::cos(t0), std::sin(t0), std::cos(t1), std::sin(t1));
      }
   }
   else if (name == "poly")
   {
      // a hexagon with a quadrilateral, a triangle and a pentagon on three
      // of its edges
      std::vector<std::array<real_t, 2>> X;
      for (int i = 0; i < 6; i++)
      {
         const real_t t = M_PI*i/3;
         X.push_back({std::cos(t), std::sin(t)});
      }
      auto out = [&](int a, int c, real_t s, real_t h)
      {
         // the point at fraction s along edge (a, c), pushed out by h
         const real_t dx = X[c][0] - X[a][0], dy = X[c][1] - X[a][1];
         return std::array<real_t, 2> {X[a][0] + s*dx + h*dy,
                                       X[a][1] + s*dy - h*dx
                                      };
      };
      X.push_back(out(0, 1, 0.0, 0.8));  // 6  quad on edge (0, 1)
      X.push_back(out(0, 1, 1.0, 0.8));  // 7
      X.push_back(out(2, 3, 0.5, 0.9));  // 8  triangle on edge (2, 3)
      X.push_back(out(4, 5, -0.1, 0.5)); // 9  pentagon on edge (4, 5)
      X.push_back(out(4, 5, 0.5, 1.0));  // 10
      X.push_back(out(4, 5, 1.1, 0.5));  // 11
      for (auto &x : X) { b.AddVertex(x[0], x[1]); }
      b.AddPolygon({0, 1, 2, 3, 4, 5});
      b.AddPolygon({0, 6, 7, 1});
      b.AddPolygon({2, 8, 3});
      b.AddPolygon({4, 9, 10, 11, 5});
      const int outline[12] = {0, 6, 7, 1, 2, 8, 3, 4, 9, 10, 11, 5};
      for (int i = 0; i < 12; i++)
      {
         const int a = outline[i], c = outline[(i + 1) % 12];
         Line(X[a][0], X[a][1], X[c][0], X[c][1]);
      }
   }
   else if (name == "disc" || name == "disc5" || name == "sector")
   {
      // the unit disc as a triangle (pentagon) with circular-arc edges, or
      // the quarter disc as a triangle with one arc: rational quadratic
      // arcs, one span each (exact geometry)
      circle = true;
      auto Arc = [&](int v0, int v1, real_t t0, real_t t1)
      {
         const real_t h = 0.5*(t1 - t0), w = std::cos(h), tm = 0.5*(t0 + t1);
         DenseMatrix cp(3, 3);
         const real_t X[3][2] = {{std::cos(t0), std::sin(t0)},
            {std::cos(tm)/w, std::sin(tm)/w}, {std::cos(t1), std::sin(t1)}
         };
         const real_t W[3] = {1.0, w, 1.0};
         for (int j = 0; j < 3; j++)
         {
            cp(0, j) = W[j]*X[j][0];
            cp(1, j) = W[j]*X[j][1];
            cp(2, j) = W[j];
         }
         Vector k({0.0, 0.0, 0.0, 1.0, 1.0, 1.0});
         b.SetEdgeCurve(v0, v1, nurbs::Knots(2, k), cp);
      };
      if (name == "sector")
      {
         b.AddVertex(0.0, 0.0);
         b.AddVertex(1.0, 0.0);
         b.AddVertex(0.0, 1.0);
         b.AddPolygon({0, 1, 2});
         Arc(1, 2, 0.0, 0.5*M_PI);
         Line(0, 0, 1, 0);
         Line(0, 1, 0, 0);
      }
      else
      {
         const int n = (name == "disc") ? 3 : 5;
         Array<int> v(n);
         for (int i = 0; i < n; i++)
         {
            const real_t t = 2*M_PI*i/n;
            v[i] = b.AddVertex(std::cos(t), std::sin(t));
         }
         b.AddPolygon(v);
         for (int i = 0; i < n; i++)
         {
            Arc(v[i], v[(i + 1) % n], 2*M_PI*i/n, 2*M_PI*(i + 1)/n);
         }
      }
   }
   else if (name == "square2")
   {
      // the unit square as two triangles; the halves put the cut of the
      // diagonal at different points on the two sides: a DG composite
      const real_t X[4][2] = {{0, 0}, {1, 1}, {0, 1}, {1, 0}};
      for (auto &x : X) { b.AddVertex(x[0], x[1]); }
      b.AddPolygon({0, 1, 2});
      b.AddPolygon({1, 0, 3});
      const int s1 = std::max(1, spans/3);
      b.SetEdgeSpans(0, 1, 3*s1);
      b.SetEdgeSpans(1, 2, 3*s1);
      b.SetEdgeSpans(2, 0, 2*s1);
      b.SetEdgeSpans(0, 3, 3*s1);
      b.SetEdgeSpans(3, 1, 2*s1);
      Line(0, 0, 1, 0);
      Line(1, 0, 1, 1);
      Line(1, 1, 0, 1);
      Line(0, 1, 0, 0);
   }
   else if (name == "tet" || name == "hpt" || name == "pyr")
   {
      MFEM_VERIFY(!dirichlet, "the 3D cells support -prob n and -prob l");
      nurbs::NGonMeshBuilder b3(3);
      b3.SetDegree(q);
      b3.SetCapSize(cap);
      b3.SetDefaultSpans(spans);
      if (name == "tet")
      {
         b3.AddVertex(0.0, 0.0, 0.0);
         b3.AddVertex(1.2, 0.0, 0.0);
         b3.AddVertex(0.3, 1.0, 0.0);
         b3.AddVertex(0.4, 0.3, 1.1);
         b3.AddTet(Array<int>({0, 1, 2, 3}));
      }
      else if (name == "pyr")
      {
         // a pyramid (two tets) and a tetrahedron on a lateral face
         b3.AddVertex(0.0, 0.0, 0.0);
         b3.AddVertex(1.0, 0.0, 0.0);
         b3.AddVertex(1.0, 1.0, 0.0);
         b3.AddVertex(0.0, 1.0, 0.0);
         b3.AddVertex(0.4, 0.45, 0.8);
         b3.AddVertex(1.5, 0.5, 0.6);
         b3.AddPyramid(Array<int>({0, 1, 2, 3, 4}));
         b3.AddTet(Array<int>({1, 5, 2, 4}));
      }
      else
      {
         const real_t X[11][3] =
         {
            {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1},
            {1, 1, 1}, {0, 1, 1}, {2, 0.5, 0}, {2, 0.5, 1}, {1.5, 0.5, 1.8}
         };
         for (auto &x : X) { b3.AddVertex(x[0], x[1], x[2]); }
         b3.AddHex(Array<int>({0, 1, 2, 3, 4, 5, 6, 7}));
         b3.AddPrism(Array<int>({1, 8, 2, 5, 9, 6}));
         b3.AddTet(Array<int>({9, 6, 5, 10}));
      }
      Mesh *mesh = b3.Build();
      report = b3.Report();
      return mesh;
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
   int qorder = -1;
   int layers = 0;
   int zspans = 2;
   bool dg_mode = false;

   OptionsParser args(argc, argv);
   args.AddOption(&mesh_name, "-m", "--mesh",
                  "Mesh: tri, mixed (triangle + 3 quads), pent, hex, hept, oct (regular "
                  "polygons), poly (hexagon + quad + triangle + pentagon), disc, disc5 (unit disc "
                  "as a triangle/pentagon with arcs), sector (quarter disc), square2 (two "
                  "triangles, DG composite interface), tet, hpt, pyr (3D: tetrahedron; "
                  "hexahedron + prism + tetrahedron; pyramid + tetrahedron).");
   args.AddOption(&order, "-o", "--order", "Order p of the space.");
   args.AddOption(&q, "-q", "--geometry-degree", "Degree of the geometry.");
   args.AddOption(&spans, "-s", "--spans", "Knot spans per edge.");
   args.AddOption(&cap, "-cap", "--cap", "Relative size of the C0 cap.");
   args.AddOption(&ref_levels, "-r", "--refine", "Refinement levels.");
   args.AddOption(&layers, "-ez", "--extrude",
                  "Extrude the mesh into this many layers over 0 <= z <= 1 "
                  "(0: 2D).");
   args.AddOption(&zspans, "-es", "--extrude-spans",
                  "Knot spans in z per layer.");
   args.AddOption(&dg_mode, "-dg", "--dg-mode", "-no-dg", "--no-dg-mode",
                  "DG mode: every interface between blocks DG coupled.");
   args.AddOption(&prob, "-prob", "--problem",
                  "d: Dirichlet Poisson, n: Neumann reaction-diffusion, "
                  "l: linear patch test (Neumann, exact in the space).");
   args.AddOption(&print_mesh, "-pm", "--print-mesh", "-no-pm",
                  "--no-print-mesh", "Save the coarse mesh (ngon.mesh).");
   args.AddOption(&qorder, "-qo", "--quadrature-order",
                  "Quadrature order (default: the integrators' choice).");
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
   if (layers > 0)
   {
      Vector levels(layers + 1);
      for (int l = 0; l <= layers; l++) { levels(l) = real_t(l)/layers; }
      Array<int> zs(layers);
      zs = zspans;
      Mesh *m3 = nurbs::ExtrudeNGonMesh(*mesh, levels, zs);
      delete mesh;
      mesh = m3;
      report += "extruded into " + to_string(layers) + " layers\n";
   }
   if (dg_mode)
   {
      mesh->DetachNURBSInterfaces();
      report += "DG mode: every interface between blocks is DG coupled\n";
   }
   const int dim = mesh->Dimension();
   const Geometry::Type egeom = (dim == 3) ? Geometry::CUBE : Geometry::SQUARE;
   const Geometry::Type bgeom = (dim == 3) ? Geometry::SQUARE :
                                Geometry::SEGMENT;
   // the patch test is exact only with accurate quadrature (the default
   // rule of the integrators is too low on distorted blocks)
   // (rational geometries need more points)
   if (linear && qorder < 0) { qorder = 2*order + 4 + (circle ? 8 : 0); }
   cout << report;
   cout << "geometry in the smooth space: " << mesh->NURBSNGonGeometryError()
        << '\n';
   {
      // the boundary is exact: B = 0 on it (B vanishes on the boundary
      // lines and the unit circle); and the area
      real_t bmax = 0.0, area = 0.0;
      Vector xp, gB;
      for (int be = 0; be < mesh->GetNBE(); be++)
      {
         ElementTransformation *T = mesh->GetBdrElementTransformation(be);
         const IntegrationRule &ir = IntRules.Get(bgeom, 10);
         for (int i = 0; i < ir.GetNPoints(); i++)
         {
            T->Transform(ir.IntPoint(i), xp);
            real_t B, lB;
            Bfun(xp, B, gB, lB);
            bmax = max(bmax, std::abs(B));
         }
      }
      for (int e = 0; e < mesh->GetNE(); e++)
      {
         ElementTransformation *T = mesh->GetElementTransformation(e);
         const IntegrationRule &ir = IntRules.Get(egeom, 16);
         for (int i = 0; i < ir.GetNPoints(); i++)
         {
            T->SetIntPoint(&ir.IntPoint(i));
            area += ir.IntPoint(i).weight*T->Weight();
         }
      }
      cout << "max |B| on the boundary: " << bmax << ", "
           << (dim == 3 ? "volume" : "area") << ": "
           << setprecision(15) << area << setprecision(6) << '\n';
   }
   if (print_mesh)
   {
      ofstream os("ngon.mesh");
      os.precision(17);
      mesh->Print(os);
   }

   FunctionCoefficient u(Exact), f(Rhs);
   VectorFunctionCoefficient gu(dim, ExactGrad);
   real_t l2_old = 0.0, h1_old = 0.0;
   cout << "level  true dofs     L2 error  rate     H1 error  rate\n";
   for (int l = 0; l <= ref_levels; l++)
   {
      if (l > 0) { mesh->UniformRefinement(); }
      FiniteElementCollection *fec = mesh->NewNaturalFECollection(order);
      FiniteElementSpace fes(mesh, fec);
      if (fes.GetConformingProlongation()) // not in the DG mode
      {
         // check: the geometry lies in the smooth space of order p (exact
         // transfer into the C0 space, then x = P R x)
         const FiniteElementSpace *nfes = mesh->GetNodes()->FESpace();
         FiniteElementSpace vfes(mesh, fec, dim, Ordering::byVDIM);
         nurbs::TransferOperator T(*nfes->GetNURBSCore(),
                                   *vfes.GetNURBSCore(), dim,
                                   Ordering::byVDIM);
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
      const IntegrationRule *ir = (qorder > 0) ?
                                  &IntRules.Get(egeom, qorder) : nullptr;
      const IntegrationRule *irb = (qorder > 0) ?
                                   &IntRules.Get(bgeom, qorder) : nullptr;
      b.AddDomainIntegrator(new DomainLFIntegrator(f, ir));
      if (!dirichlet)
      {
         auto *bn = new BoundaryNormalLFIntegrator(gu);
         if (irb) { bn->SetIntRule(irb); }
         b.AddBoundaryIntegrator(bn);
      }
      b.Assemble();
      GridFunction x(&fes);
      x = 0.0;
      BilinearForm a(&fes);
      a.AddDomainIntegrator(new DiffusionIntegrator(ir));
      ConstantCoefficient one(1.0);
      if (!dirichlet) { a.AddDomainIntegrator(new MassIntegrator(one, ir)); }
      if (mesh->GetNumNURBSInterfaceFaces() > 0)
      {
         // DG interfaces: symmetric interior penalty
         const real_t kappa = 2.0*(order + 1)*(order + 1);
         auto *dg = new DGDiffusionIntegrator(one, -1.0, kappa);
         if (irb) { dg->SetIntRule(irb); }
         a.AddInterfaceFaceIntegrator(dg);
      }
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

      const IntegrationRule *irs[Geometry::NumGeom] = {};
      irs[egeom] = ir;
      const real_t l2 = x.ComputeL2Error(u, ir ? irs : nullptr);
      const real_t h1 = x.ComputeGradError(&gu, ir ? irs : nullptr);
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
