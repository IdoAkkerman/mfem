//                 MFEM NURBS Lagrange Multiplier Miniapp
//
// Compile with: make nurbs_lagrange
//
// Sample runs:  nurbs_lagrange
//               nurbs_lagrange -m ../../data/square-disc-nurbs.mesh -o 3 -r 2
//               nurbs_lagrange -m ../../data/ball-nurbs.mesh -o 2 -r 1
//               nurbs_lagrange -m ../../data/beam-hex-nurbs.mesh -o 2 -r 1 -a 1
//               nurbs_lagrange -m ../../data/cube-nurbs.mesh -o 3 -r 2
//               nurbs_lagrange -m meshes/two-squares-nurbs-rot.mesh -o 2 -r 2
//
// Description:  This miniapp solves the Poisson problem -Delta u = f with the
//               Dirichlet condition u = g imposed weakly by a Lagrange
//               multiplier on (a part of) the boundary of a NURBS mesh. It
//               shows the NURBS SubMesh of the new NURBS core (DESIGN.md,
//               "NURBS submesh"):
//
//               1. SubMesh::CreateFromBoundary() gives a NURBS mesh of the
//                  boundary patches with the boundary attributes -a (default:
//                  all), with the exact geometry of the parent.
//               2. On it, the trace space T of the primal space V (the same
//                  degree and multiplicities) and the multiplier space Q of
//                  degree -lo (default order - 2, see below).
//               3. The coupling matrix is B = M S: S (TransferMap::
//                  GetCopyMatrix) copies the parent DOFs of V to their trace
//                  in T, and M is the mixed mass matrix between T and Q on
//                  the submesh. T and Q live on the same elements, so M is a
//                  standard mixed mass matrix.
//
//               The saddle point system
//
//                  [ A  B^T ] [ u      ]   [ (f, v)    ]
//                  [ B   0  ] [ lambda ] = [ (g, mu)_G ]
//
//               is solved with MINRES and a block-diagonal preconditioner
//               (as in example 5). The multiplier approximates the outward
//               flux -du/dn; the miniapp prints the L2 errors of u and of
//               lambda.
//
//               For stability, Brivadis, Buffa, Wohlmuth and Wunderlich
//               (2015, https://arxiv.org/abs/1407.8313) give two choices for
//               a primal space of degree p: multipliers of degree p - 2, or
//               of degree p with a modification at the cross points (corners
//               where boundary patches meet), which is not done here. The
//               default is p - 2. The multiplier space is the NURBS L2 space
//               of degree -lo on the submesh: splines of that degree on each
//               boundary patch (degree 0: constant per knot span),
//               discontinuous between boundary patches, so the multiplier
//               can jump where the normal does (e.g. at the corners of a
//               square). A continuous multiplier space (the natural H1 NURBS
//               space of the submesh) cannot, and converges only like
//               h^(1/2) in L2 on such boundaries.

#include "mfem.hpp"
#include <fstream>
#include <iostream>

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
   const real_t k2 = (x.Size() > 1) ? (1.0 + 0.64)*M_PI*M_PI : M_PI*M_PI;
   return k2*ExactU(x);
}

// The exact multiplier -du/dn on the boundary submesh: the normal of a
// boundary element (and of the submesh element) points out of the domain.
class ExactLambda : public Coefficient
{
public:
   real_t Eval(ElementTransformation &T, const IntegrationPoint &ip) override
   {
      Vector x, g, n(T.GetSpaceDim());
      T.Transform(ip, x);
      ExactGradU(x, g);
      CalcOrtho(T.Jacobian(), n);
      n /= n.Norml2();
      return -(g*n);
   }
};

int main(int argc, char *argv[])
{
   // 1. Parse command-line options.
   const char *mesh_file = "../../data/square-disc-nurbs.mesh";
   int ref_levels = 1;
   int order = 2;
   int lm_order = -1;
   Array<int> bdr_attr;
   bool visualization = false;

   OptionsParser args(argc, argv);
   args.AddOption(&mesh_file, "-m", "--mesh", "Mesh file to use.");
   args.AddOption(&ref_levels, "-r", "--refine",
                  "Number of uniform refinements.");
   args.AddOption(&order, "-o", "--order",
                  "Degree of the primal NURBS space (natural space of this "
                  "degree, see examples/ex1.cpp).");
   args.AddOption(&lm_order, "-lo", "--lm-order",
                  "Degree of the multiplier space (default: order - 2, at "
                  "least 0).");
   args.AddOption(&bdr_attr, "-a", "--attributes",
                  "Boundary attributes with the multiplier (default: all); "
                  "the other boundaries get the exact Neumann data.");
   args.AddOption(&visualization, "-vis", "--visualization", "-no-vis",
                  "--no-visualization",
                  "Enable or disable GLVis visualization.");
   args.Parse();
   if (!args.Good())
   {
      args.PrintUsage(cout);
      return 1;
   }
   if (lm_order < 0)
   {
      if (order < 2)
      {
         cout << "The default multiplier degree order - 2 needs order >= 2."
              << endl;
         return 1;
      }
      lm_order = order - 2;
   }
   args.PrintOptions(cout);
   if (lm_order > order - 2)
   {
      // more multipliers than traces at the cross points: B is rank
      // deficient there and lambda is not unique (u still is)
      cout << "Warning: multipliers of degree > order - 2 without the "
           << "cross point modification are not stable where boundary "
           << "patches meet; lambda is not unique there." << endl;
   }

   // 2. Read the NURBS mesh (new NURBS core) and refine it.
   Mesh mesh(mesh_file, 1, 1);
   MFEM_VERIFY(mesh.HasNURBSCore(), "a NURBS mesh is required");
   for (int l = 0; l < ref_levels; l++) { mesh.UniformRefinement(); }
   const int dim = mesh.Dimension();
   if (bdr_attr.Size() == 0) { bdr_attr = mesh.bdr_attributes; }

   // 3. The boundary submesh: a NURBS mesh of the selected boundary patches.
   SubMesh bdr = SubMesh::CreateFromBoundary(mesh, bdr_attr);
   cout << "Mesh: " << mesh.GetNE() << " elements, boundary submesh: "
        << bdr.GetNE() << " elements" << endl;

   // 4. The spaces: primal V, its trace T and the multipliers Q.
   NURBSFECollection fec(order);
   FiniteElementSpace V(&mesh, &fec);
   FiniteElementSpace T(&bdr, &fec);
   NURBS_L2FECollection qfec(lm_order);
   FiniteElementSpace Q(&bdr, &qfec);
   cout << "Unknowns: u " << V.GetVSize() << ", trace " << T.GetVSize()
        << ", lambda " << Q.GetVSize() << endl;

   // 5. The blocks. A and b on the domain; the exact Neumann data on the
   //    boundaries without multiplier.
   FunctionCoefficient f(RhsF), g(ExactU);
   VectorFunctionCoefficient grad_u(dim, ExactGradU);
   BilinearForm a(&V);
   a.AddDomainIntegrator(new DiffusionIntegrator);
   a.Assemble();
   a.Finalize();
   LinearForm b(&V);
   b.AddDomainIntegrator(new DomainLFIntegrator(f));
   Array<int> neumann(mesh.bdr_attributes.Max());
   neumann = 1;
   for (int at : bdr_attr) { neumann[at - 1] = 0; }
   b.AddBoundaryIntegrator(new BoundaryNormalLFIntegrator(grad_u), neumann);
   b.Assemble();

   // B = M S: S copies V to its trace T, M is the mixed mass T -> Q.
   SparseMatrix S;
   {
      GridFunction u0(&V), t0(&T);
      TransferMap(u0, t0).GetCopyMatrix(S);
   }
   MixedBilinearForm m(&T, &Q);
   m.AddDomainIntegrator(new MixedScalarMassIntegrator);
   m.Assemble();
   m.Finalize();
   unique_ptr<SparseMatrix> B(mfem::Mult(m.SpMat(), S));
   unique_ptr<SparseMatrix> Bt(Transpose(*B));
   LinearForm gq(&Q);
   gq.AddDomainIntegrator(new DomainLFIntegrator(g));
   gq.Assemble();

   // 6. The saddle point system, MINRES with the block-diagonal
   //    preconditioner diag(A, B diag(A)^-1 B^T) (symmetric Gauss-Seidel).
   Array<int> offsets({0, V.GetVSize(), V.GetVSize() + Q.GetVSize()});
   BlockOperator K(offsets);
   K.SetBlock(0, 0, &a.SpMat());
   K.SetBlock(0, 1, Bt.get());
   K.SetBlock(1, 0, B.get());
   BlockVector rhs(offsets), x(offsets);
   rhs.GetBlock(0) = b;
   rhs.GetBlock(1) = gq;
   x = 0.0;

   Vector Ad;
   a.SpMat().GetDiag(Ad);
   unique_ptr<SparseMatrix> BAinvBt;
   {
      SparseMatrix BAinv(*B);
      Vector inv(Ad.Size());
      for (int i = 0; i < Ad.Size(); i++) { inv(i) = 1.0/Ad(i); }
      BAinv.ScaleColumns(inv);
      BAinvBt.reset(mfem::Mult(BAinv, *Bt));
   }
   GSSmoother P0(a.SpMat()), P1(*BAinvBt);
   BlockDiagonalPreconditioner P(offsets);
   P.SetDiagonalBlock(0, &P0);
   P.SetDiagonalBlock(1, &P1);

   MINRESSolver solver;
   solver.SetOperator(K);
   solver.SetPreconditioner(P);
   solver.SetRelTol(1e-12);
   solver.SetAbsTol(0.0);
   solver.SetMaxIter(20000);
   solver.SetPrintLevel(IterativeSolver::PrintLevel().Summary());
   solver.Mult(rhs, x);

   // 7. The errors of u (domain) and lambda (multiplier boundary).
   GridFunction u(&V, x.GetBlock(0).GetData());
   GridFunction lambda(&Q, x.GetBlock(1).GetData());
   const int qorder = 2*order + 4;
   const IntegrationRule *irs[Geometry::NumGeom];
   for (int i = 0; i < Geometry::NumGeom; i++)
   {
      irs[i] = &IntRules.Get(i, qorder);
   }
   ExactLambda lambda_ex;
   ConstantCoefficient zero(0.0);
   const real_t err_u = u.ComputeL2Error(g, irs);
   const real_t norm_u = ComputeLpNorm(2.0, g, mesh, irs);
   const real_t err_l = lambda.ComputeL2Error(lambda_ex, irs);
   const real_t norm_l = lambda.ComputeL2Error(zero, irs);
   cout << "|| u - u_ex ||_L2 / || u_ex ||_L2 = " << err_u/norm_u << endl;
   cout << "|| lambda - (-du/dn) ||_L2(G) / || lambda ||_L2(G) = "
        << err_l/norm_l << endl;

   // 8. Save and visualize.
   {
      ofstream mesh_ofs("refined.mesh");
      mesh_ofs.precision(8);
      mesh.Print(mesh_ofs);
      ofstream sol_ofs("sol.gf");
      sol_ofs.precision(8);
      u.Save(sol_ofs);
   }
   if (visualization)
   {
      char vishost[] = "localhost";
      socketstream sol_sock(vishost, 19916);
      sol_sock.precision(8);
      sol_sock << "solution\n" << mesh << u << flush;
   }
   return solver.GetConverged() ? 0 : 2;
}
