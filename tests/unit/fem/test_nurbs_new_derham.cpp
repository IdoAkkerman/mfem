// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC. Produced
// at the Lawrence Livermore National Laboratory. All Rights reserved. See files
// LICENSE and NOTICE for details. LLNL-CODE-806117.
//
// This file is part of the MFEM library. For more information and source code
// availability visit https://mfem.org.
//
// MFEM is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license. We welcome feedback and contributions, see file
// CONTRIBUTING.md for details.

// Tests of the de Rham spaces H(curl), H(div) and L2 on the new NURBS core
// (milestone 5 of nurbs-redesign/IMPLEMENTATION.md): the ex3/ex4/ex5
// problems agree with the old core for the same discrete space, the spaces
// form an exact sequence on multi-patch meshes whose patches are rotated
// against each other (u on one side is v on the other) and on non-uniform
// knots, the refinement transfer is exact, and the thin elements.

#include "mfem.hpp"
#include "unit_tests.hpp"

#include <algorithm>
#include <memory>
#include <sstream>
#include <tuple>
#include <vector>

using namespace mfem;

namespace
{

// two-squares-nurbs-rot.mesh with non-uniform knots and a boundary; the
// geometry is the identity map of the knot values (degree 1).
const char *two_squares_nonuniform =
   R"(MFEM NURBS mesh v1.0

dimension
2

elements
2
1 3 0 1 4 3
1 3 5 4 1 2

boundary
6
1 1 0 1
2 1 4 3
3 1 3 0
4 1 5 4
5 1 1 2
6 1 2 5

edges
7
0 0 1
1 1 4
0 3 4
1 0 3
2 1 2
1 2 5
2 4 5

vertices
6

patches

knotvectors
2
1 3 0 0 0.25 1 1
1 3 0 0 0.3 1 1

dimension
2

controlpoints
0 0 1
0.25 0 1
1 0 1
0 0.3 1
0.25 0.3 1
1 0.3 1
0 1 1
0.25 1 1
1 1 1

knotvectors
2
1 3 0 0 0.6 1 1
1 3 0 0 0.7 1 1

dimension
2

controlpoints
2 1 1
1.4 1 1
1 1 1
2 0.3 1
1.4 0.3 1
1 0.3 1
2 0 1
1.4 0 1
1 0 1
)";

Mesh LoadMesh(const char *fname, NURBSCoreType core = NURBSCoreType::New)
{
   if (std::string(fname) == "two-squares-nonuniform")
   {
      std::istringstream is(two_squares_nonuniform);
      return Mesh(is, 1, 1, true, core);
   }
   return Mesh(fname, 1, 1, true, core);
}

void F(const Vector &x, Vector &f)
{
   f.SetSize(x.Size());
   f(0) = 1 + sin(2*x(1)) + x(0)*x(1);
   f(1) = cos(3*x(0)) - x(0)*x(0);
   if (x.Size() == 3) { f(2) = x(1)*x(2) + sin(x(0)); }
}

real_t G(const Vector &x) { return x(0)*x(0) - x(1) + 0.3; }

// Dense solve of A x = b with homogeneous essential DOFs @a ess.
void DenseSolve(const SparseMatrix &A0, const Vector &b0,
                const Array<int> &ess, Vector &x)
{
   DenseMatrix A;
   A0.ToDenseMatrix(A);
   Vector b(b0);
   for (int i : ess)
   {
      for (int j = 0; j < A.Width(); j++) { A(i, j) = A(j, i) = 0.0; }
      A(i, i) = 1.0;
      b(i) = 0.0;
   }
   DenseMatrixInverse inv(A);
   x.SetSize(b.Size());
   inv.Mult(b, x);
}

// L2 difference of two grid functions on meshes with the same elements (the
// same element numbering and reference coordinates); @a na is the L2 norm
// of @a a.
real_t Difference(const GridFunction &a, const GridFunction &b, real_t &na)
{
   Mesh &ma = *a.FESpace()->GetMesh(), &mb = *b.FESpace()->GetMesh();
   REQUIRE(ma.GetNE() == mb.GetNE());
   const bool vec = a.VectorDim() > 1;
   real_t d2 = 0.0, n2 = 0.0;
   Vector xa, xb, va, vb;
   for (int e = 0; e < ma.GetNE(); e++)
   {
      ElementTransformation *Ta = ma.GetElementTransformation(e);
      ElementTransformation *Tb = mb.GetElementTransformation(e);
      const IntegrationRule &ir = IntRules.Get(ma.GetElementGeometry(e), 10);
      for (int i = 0; i < ir.GetNPoints(); i++)
      {
         const IntegrationPoint &ip = ir.IntPoint(i);
         Ta->SetIntPoint(&ip);
         Tb->SetIntPoint(&ip);
         Ta->Transform(ip, xa);
         Tb->Transform(ip, xb);
         xa -= xb;
         REQUIRE(xa.Normlinf() < 1e-12);
         if (vec)
         {
            a.GetVectorValue(*Ta, ip, va);
            b.GetVectorValue(*Tb, ip, vb);
         }
         else
         {
            va.SetSize(1);
            vb.SetSize(1);
            va(0) = a.GetValue(*Ta, ip);
            vb(0) = b.GetValue(*Tb, ip);
         }
         const real_t w = ip.weight*Ta->Weight();
         n2 += w*(va*va);
         va -= vb;
         d2 += w*(va*va);
      }
   }
   na = sqrt(n2);
   return sqrt(d2);
}

// Relative L2 error of the L2 projection of @a sc or @a vc onto @a fes; all
// integrals with the quadrature order @a qo (the projection of a function in
// the space is then exact up to round-off also with rational geometry,
// where the integrands are not polynomials).
real_t ProjectionError(FiniteElementSpace &fes, Coefficient *sc,
                       VectorCoefficient *vc, int qo)
{
   Mesh &mesh = *fes.GetMesh();
   const IntegrationRule &ir = IntRules.Get(mesh.GetElementGeometry(0), qo);
   BilinearForm m(&fes);
   LinearForm b(&fes);
   if (sc)
   {
      m.AddDomainIntegrator(new MassIntegrator(&ir));
      b.AddDomainIntegrator(new DomainLFIntegrator(*sc));
   }
   else
   {
      m.AddDomainIntegrator(new VectorFEMassIntegrator);
      b.AddDomainIntegrator(new VectorFEDomainLFIntegrator(*vc));
   }
   (*m.GetDBFI())[0]->SetIntRule(&ir);
   (*b.GetDLFI())[0]->SetIntRule(&ir);
   m.Assemble();
   m.Finalize();
   b.Assemble();
   GridFunction x(&fes);
   x = 0.0;
   GSSmoother S(m.SpMat());
   PCG(m.SpMat(), S, b, x, 0, 4000, 1e-28, 0.0);
   const IntegrationRule *irs[Geometry::NumGeom] = {};
   irs[mesh.GetElementGeometry(0)] = &ir;
   GridFunction z(&fes);
   z = 0.0;
   if (sc) { return x.ComputeL2Error(*sc, irs)/z.ComputeL2Error(*sc, irs); }
   return x.ComputeL2Error(*vc, irs)/z.ComputeL2Error(*vc, irs);
}

// The scalar curl of a 2D H(curl) function as a Coefficient.
class ScalarCurlCoefficient : public Coefficient
{
   CurlGridFunctionCoefficient curl;
   Vector v;
public:
   explicit ScalarCurlCoefficient(const GridFunction *gf) : curl(gf) {}
   real_t Eval(ElementTransformation &T, const IntegrationPoint &ip) override
   {
      curl.Eval(v, T, ip);
      return v(0);
   }
};

real_t Integrate(Mesh &mesh, Coefficient &c, int qo)
{
   real_t s = 0.0;
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      ElementTransformation *T = mesh.GetElementTransformation(e);
      const IntegrationRule &ir = IntRules.Get(mesh.GetElementGeometry(e), qo);
      for (int i = 0; i < ir.GetNPoints(); i++)
      {
         T->SetIntPoint(&ir.IntPoint(i));
         s += ir.IntPoint(i).weight*T->Weight()*c.Eval(*T, ir.IntPoint(i));
      }
   }
   return s;
}

} // namespace

TEST_CASE("NURBSNew de Rham: ex3, ex4, ex5 equal the old core",
          "[NURBSNew][NURBS]")
{
   // On a single patch without weights the old NURBS_HCurl/HDiv(p) with
   // NURBSExtension(mesh, p) are the de Rham spaces of base degree p (the
   // old KnotVector::DegreeElevate() keeps the interior multiplicities),
   // and the old L2 stand-in NURBSFECollection(p) on that extension is the
   // NURBS_L2 space with map VALUE. Same discrete problems, same solutions.
   auto c = GENERATE(std::make_tuple("../../data/square-nurbs.mesh", 2, 1),
                     std::make_tuple("../../data/square-nurbs.mesh", 2, 2),
                     std::make_tuple("../../data/square-nurbs.mesh", 1, 3),
                     std::make_tuple("../../data/cube-nurbs.mesh", 1, 1));
   const char *fname = std::get<0>(c);
   const int ref = std::get<1>(c), p = std::get<2>(c);
   CAPTURE(fname, ref, p);
   Mesh mo = LoadMesh(fname, NURBSCoreType::Old);
   Mesh mn = LoadMesh(fname);
   for (int r = 0; r < ref; r++)
   {
      mo.UniformRefinement();
      mn.UniformRefinement();
   }
   const int dim = mn.Dimension();
   VectorFunctionCoefficient f(dim, F);
   FunctionCoefficient g(G);
   ConstantCoefficient one(1.0);

   for (int prob = 0; prob < 3; prob++)
   {
      CAPTURE(prob);
      std::unique_ptr<FiniteElementCollection> fec[2], lfec[2];
      std::unique_ptr<FiniteElementSpace> fes[2], l2[2];
      std::unique_ptr<GridFunction> u[2], q[2];
      for (int core = 0; core < 2; core++)
      {
         Mesh &m = core ? mn : mo;
         if (prob == 0) { fec[core].reset(new NURBS_HCurlFECollection(p, dim)); }
         else { fec[core].reset(new NURBS_HDivFECollection(p, dim)); }
         fes[core].reset(core ? new FiniteElementSpace(&m, fec[core].get()) :
                         new FiniteElementSpace(
                            &m, new NURBSExtension(m.NURBSExt(), p),
                            fec[core].get()));
         FiniteElementSpace &V = *fes[core];
         BilinearForm a(&V);
         a.AddDomainIntegrator(new VectorFEMassIntegrator(one));
         if (prob == 0) { a.AddDomainIntegrator(new CurlCurlIntegrator(one)); }
         if (prob == 1) { a.AddDomainIntegrator(new DivDivIntegrator(one)); }
         a.Assemble();
         a.Finalize();
         LinearForm b(&V);
         b.AddDomainIntegrator(new VectorFEDomainLFIntegrator(f));
         b.Assemble();
         u[core].reset(new GridFunction(&V));
         if (prob < 2)
         {
            // ex3, ex4: essential (tangential, normal) boundary conditions
            Array<int> ess, bdr(m.bdr_attributes.Max());
            bdr = 1;
            V.GetEssentialTrueDofs(bdr, ess);
            REQUIRE(ess.Size() > 0);
            DenseSolve(a.SpMat(), b, ess, *u[core]);
            continue;
         }
         // ex5: Darcy, natural boundary conditions
         if (core) { lfec[core].reset(new NURBS_L2FECollection(p)); }
         else { lfec[core].reset(new NURBSFECollection(p)); }
         l2[core].reset(core ? new FiniteElementSpace(&m, lfec[core].get()) :
                        new FiniteElementSpace(
                           &m, new NURBSExtension(m.NURBSExt(), p),
                           lfec[core].get()));
         FiniteElementSpace &W = *l2[core];
         MixedBilinearForm B(&V, &W);
         B.AddDomainIntegrator(new VectorFEDivergenceIntegrator);
         B.Assemble();
         B.Finalize();
         LinearForm cf(&W);
         cf.AddDomainIntegrator(new DomainLFIntegrator(g));
         cf.Assemble();
         const int n = V.GetVSize(), k = W.GetVSize();
         DenseMatrix M(n + k), A, Bd;
         M = 0.0;
         a.SpMat().ToDenseMatrix(A);
         B.SpMat().ToDenseMatrix(Bd);
         M.CopyMN(A, 0, 0);
         M.CopyMN(Bd, n, 0);
         Bd.Transpose();
         M.CopyMN(Bd, 0, n);
         Vector rhs(n + k), x(n + k);
         for (int i = 0; i < n; i++) { rhs(i) = b[i]; }
         for (int i = 0; i < k; i++) { rhs(n + i) = -cf[i]; }
         DenseMatrixInverse inv(M);
         inv.Mult(rhs, x);
         for (int i = 0; i < n; i++) { (*u[core])(i) = x(i); }
         q[core].reset(new GridFunction(&W));
         for (int i = 0; i < k; i++) { (*q[core])(i) = x(n + i); }
      }
      REQUIRE(fes[0]->GetVSize() == fes[1]->GetVSize());
      real_t nu, nq;
      const real_t du = Difference(*u[0], *u[1], nu);
      CAPTURE(du, nu);
      REQUIRE(nu > 1e-3);
      REQUIRE(du <= 1e-10*nu);
      if (prob == 2)
      {
         REQUIRE(l2[0]->GetVSize() == l2[1]->GetVSize());
         const real_t dq = Difference(*q[0], *q[1], nq);
         CAPTURE(dq, nq);
         REQUIRE(nq > 1e-3);
         REQUIRE(dq <= 1e-10*nq);
      }
   }
}

TEST_CASE("NURBSNew de Rham: exact sequence", "[NURBSNew][NURBS]")
{
   // H1 (degree p + 1, without weights: the pushforward of the B-splines)
   // -> H(curl) -> H(div) -> L2 (map INTEGRAL), base degree p. The
   // alternating sum of the dimensions is the Euler characteristic of the
   // domain, and the derivative of a function of one space is in the next
   // space: its L2 projection reproduces it (to round-off). Wrong stitching
   // or signs between patches (rotated patches, u on one side is v on the
   // other), or a wrong span scaling (non-uniform knots) break this.
   auto c = GENERATE(
               std::make_tuple("../../miniapps/nurbs/meshes/two-squares-nurbs-rot.mesh", 1),
               std::make_tuple("two-squares-nonuniform", 1),
               std::make_tuple("../../data/disc-nurbs.mesh", 1),
               std::make_tuple("../../data/square-disc-nurbs-patch.mesh", 0),
               std::make_tuple("../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh", 1),
               std::make_tuple("../../data/pipe-nurbs.mesh", 0));
   const char *fname = std::get<0>(c);
   const int euler = std::get<1>(c);
   const int p = GENERATE(0, 1, 2);
   CAPTURE(fname, p);
   Mesh mesh = LoadMesh(fname);
   if (mesh.Dimension() == 2) { mesh.UniformRefinement(); }
   const int dim = mesh.Dimension();
   if (dim == 3 && p == 2) { return; } // runtime

   const nurbs::MeshExtension &mext = *mesh.GetNURBSCore();
   nurbs::SpaceExtension *h1s = new nurbs::SpaceExtension(
      mext, nurbs::SpaceExtension::GeometryRespectingSpec(
         mext, mesh.GetNURBSGeometrySpec(), p + 1), false);
   NURBSFECollection h1c(p + 1);
   NURBS_HCurlFECollection ndc(p, dim);
   NURBS_HDivFECollection rtc(p, dim);
   NURBS_L2FECollection l2c(p, FiniteElement::INTEGRAL);
   FiniteElementSpace h1(&mesh, h1s, &h1c), nd(&mesh, &ndc), rt(&mesh, &rtc),
                      l2(&mesh, &l2c);
   if (dim == 3)
   {
      REQUIRE(h1.GetNDofs() - nd.GetNDofs() + rt.GetNDofs() - l2.GetNDofs() ==
              euler);
   }
   else
   {
      REQUIRE(h1.GetNDofs() - nd.GetNDofs() + l2.GetNDofs() == euler);
      REQUIRE(h1.GetNDofs() - rt.GetNDofs() + l2.GetNDofs() == euler);
   }

   const int qo = 2*p + 8;
   const real_t tol = 1e-10;
   GridFunction u(&h1), E(&nd), B(&rt);
   u.Randomize(1);
   E.Randomize(2);
   B.Randomize(3);
   GradientGridFunctionCoefficient grad_u(&u);
   REQUIRE(ProjectionError(nd, nullptr, &grad_u, qo) < tol);
   if (dim == 3)
   {
      CurlGridFunctionCoefficient curl_E(&E);
      REQUIRE(ProjectionError(rt, nullptr, &curl_E, qo) < tol);
   }
   else
   {
      ScalarCurlCoefficient curl_E(&E);
      REQUIRE(ProjectionError(l2, &curl_E, nullptr, qo) < tol);
   }
   DivergenceGridFunctionCoefficient div_B(&B);
   REQUIRE(ProjectionError(l2, &div_B, nullptr, qo) < tol);
}

TEST_CASE("NURBSNew de Rham: refinement transfer", "[NURBSNew][NURBS]")
{
   // GridFunction::Update() after uniform refinement keeps the function:
   // integrals against fixed functions do not change (rational geometry:
   // up to the quadrature error of the rational integrands).
   auto c = GENERATE(std::make_tuple("two-squares-nonuniform", 1e-12),
                     std::make_tuple("../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh", 1e-12),
                     std::make_tuple("../../data/disc-nurbs.mesh", 1e-8));
   const char *fname = std::get<0>(c);
   const real_t tol = std::get<1>(c);
   const int p = GENERATE(0, 1, 2);
   CAPTURE(fname, p);
   Mesh mesh = LoadMesh(fname);
   const int dim = mesh.Dimension();
   if (dim == 3 && p == 2) { return; } // runtime
   if (dim == 2) { mesh.UniformRefinement(); }
   VectorFunctionCoefficient f(dim, F);
   FunctionCoefficient g(G);
   NURBS_HCurlFECollection ndc(p, dim);
   NURBS_HDivFECollection rtc(p, dim);
   NURBS_L2FECollection l2v(p, FiniteElement::VALUE);
   NURBS_L2FECollection l2i(p, FiniteElement::INTEGRAL);
   FiniteElementSpace nd(&mesh, &ndc), rt(&mesh, &rtc), lv(&mesh, &l2v),
                      li(&mesh, &l2i);
   GridFunction E(&nd), B(&rt), qv(&lv), qi(&li);
   E.Randomize(1);
   B.Randomize(2);
   qv.Randomize(3);
   qi.Randomize(4);
   const int qo = 16;
   auto Functionals = [&](std::vector<real_t> &r)
   {
      VectorGridFunctionCoefficient Ec(&E), Bc(&B);
      InnerProductCoefficient Ef(Ec, f), Bf(Bc, f);
      DivergenceGridFunctionCoefficient divB(&B);
      GridFunctionCoefficient qvc(&qv), qic(&qi);
      ProductCoefficient divBg(divB, g), qvg(qvc, g), qig(qic, g);
      r = { Integrate(mesh, Ef, qo), Integrate(mesh, Bf, qo),
            Integrate(mesh, divBg, qo), Integrate(mesh, qvg, qo),
            Integrate(mesh, qig, qo)
          };
   };
   std::vector<real_t> r0, r1;
   Functionals(r0);
   mesh.UniformRefinement();
   for (FiniteElementSpace *fes : {&nd, &rt, &lv, &li}) { fes->Update(); }
   for (GridFunction *gf : {&E, &B, &qv, &qi}) { gf->Update(); }
   Functionals(r1);
   for (size_t i = 0; i < r0.size(); i++)
   {
      CAPTURE(i, r0[i], r1[i]);
      REQUIRE(std::abs(r0[i] - r1[i]) <= tol*std::max(real_t(1), std::abs(r0[i])));
   }
}

TEST_CASE("NURBSNew de Rham: thin elements", "[NURBSNew][NURBS]")
{
   // The elements are immutable views: two held at once, evaluated in any
   // order, give the same shapes.
   Mesh mesh = LoadMesh("../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh");
   const int dim = mesh.Dimension();
   NURBS_HCurlFECollection ndc(1, dim);
   NURBS_HDivFECollection rtc(1, dim);
   NURBS_L2FECollection l2c(1, FiniteElement::INTEGRAL);
   FiniteElementSpace nd(&mesh, &ndc), rt(&mesh, &rtc), l2(&mesh, &l2c);
   const IntegrationRule &ir = IntRules.Get(Geometry::CUBE, 3);
   for (FiniteElementSpace *fes : {&nd, &rt, &l2})
   {
      const int ne = mesh.GetNE();
      auto Shapes = [&](int e, DenseMatrix &s)
      {
         const FiniteElement *fe = fes->GetFE(e);
         ElementTransformation *T = mesh.GetElementTransformation(e);
         const int nd_e = fe->GetDof();
         const bool vec = fe->GetRangeType() == FiniteElement::VECTOR;
         s.SetSize(nd_e*(vec ? dim : 1), ir.GetNPoints());
         DenseMatrix vs(nd_e, dim);
         Vector ss(nd_e);
         for (int i = 0; i < ir.GetNPoints(); i++)
         {
            T->SetIntPoint(&ir.IntPoint(i));
            if (vec)
            {
               fe->CalcPhysVShape(*T, vs);
               for (int k = 0; k < nd_e*dim; k++) { s(k, i) = vs.GetData()[k]; }
            }
            else
            {
               fe->CalcPhysShape(*T, ss);
               for (int k = 0; k < nd_e; k++) { s(k, i) = ss(k); }
            }
         }
      };
      std::vector<DenseMatrix> fwd(ne), bwd(ne);
      for (int e = 0; e < ne; e++) { Shapes(e, fwd[e]); }
      for (int e = ne - 1; e >= 0; e--) { Shapes(e, bwd[e]); }
      const FiniteElement *a = fes->GetFE(0), *b = fes->GetFE(ne - 1);
      DenseMatrix s0;
      Shapes(0, s0);
      REQUIRE(fes->GetFE(0) == a);
      REQUIRE(fes->GetFE(ne - 1) == b);
      for (int e = 0; e < ne; e++)
      {
         fwd[e] -= bwd[e];
         REQUIRE(fwd[e].MaxMaxNorm() == 0.0);
      }
      s0 -= bwd[0];
      REQUIRE(s0.MaxMaxNorm() == 0.0);
   }
}

TEST_CASE("NURBSNew Transfer1D across a discontinuity", "[NURBSNew][NURBS]")
{
   // Interior knots of multiplicity p + 1: two Greville points coincide; the
   // collocation is one-sided there. Knot insertion stays exact.
   for (int p = 1; p <= 4; p++)
   {
      CAPTURE(p);
      Vector tc(2*(p + 1) + (p + 1)), tf;
      int k = 0;
      for (int i = 0; i <= p; i++) { tc(k++) = 0.0; }
      for (int i = 0; i <= p; i++) { tc(k++) = 0.3; }
      for (int i = 0; i <= p; i++) { tc(k++) = 1.0; }
      nurbs::Knots kc(p, tc);
      tf.SetSize(tc.Size() + 3);
      // fine: insert 0.1, 0.2 and 0.65 once (0.3 is already full)
      std::vector<real_t> v;
      for (int i = 0; i < tc.Size(); i++) { v.push_back(tc(i)); }
      v.push_back(0.1);
      v.push_back(0.2);
      v.push_back(0.65);
      std::sort(v.begin(), v.end());
      for (int i = 0; i < tf.Size(); i++) { tf(i) = v[i]; }
      nurbs::Knots kf(p, tf);
      SparseMatrix T;
      nurbs::Transfer1D(kc, kf, T);
      REQUIRE(T.Height() == kf.NumBasis());
      REQUIRE(T.Width() == kc.NumBasis());
      Vector a(kc.NumBasis()), b(kf.NumBasis());
      a.Randomize(5);
      T.Mult(a, b);
      // compare at points inside the spans, both sides of 0.3
      for (real_t x : {0.05, 0.15, 0.29999, 0.30001, 0.5, 0.9})
      {
         Vector Nc, Nf;
         const int sc = kc.FindSpan(x), sf = kf.FindSpan(x);
         kc.EvalBasis(sc, x, Nc);
         kf.EvalBasis(sf, x, Nf);
         real_t uc = 0.0, uf = 0.0;
         for (int j = 0; j <= p; j++)
         {
            uc += Nc(j)*a(sc - p + j);
            uf += Nf(j)*b(sf - p + j);
         }
         CAPTURE(x);
         REQUIRE(uc == MFEM_Approx(uf, 1e-12));
      }
   }
}

#ifdef MFEM_USE_MPI

namespace
{

// The ex3 (prob 0) or ex4 (prob 1) problem with homogeneous essential
// boundary conditions, or the L2 projection of G (prob 2).
void SolveVectorProblem(FiniteElementSpace &fes, int prob, GridFunction &x)
{
   Mesh &mesh = *fes.GetMesh();
   const int dim = mesh.Dimension();
   ConstantCoefficient one(1.0);
   VectorFunctionCoefficient f(dim, F);
   FunctionCoefficient g(G);
   Array<int> ess;
   if (prob < 2)
   {
      Array<int> bdr(mesh.bdr_attributes.Max());
      bdr = 1;
      fes.GetEssentialTrueDofs(bdr, ess);
   }
   std::unique_ptr<BilinearForm> a;
   std::unique_ptr<LinearForm> b;
   auto *pfes = dynamic_cast<ParFiniteElementSpace*>(&fes);
   if (pfes)
   {
      a.reset(new ParBilinearForm(pfes));
      b.reset(new ParLinearForm(pfes));
   }
   else
   {
      a.reset(new BilinearForm(&fes));
      b.reset(new LinearForm(&fes));
   }
   if (prob < 2)
   {
      a->AddDomainIntegrator(new VectorFEMassIntegrator(one));
      if (prob == 0) { a->AddDomainIntegrator(new CurlCurlIntegrator(one)); }
      else { a->AddDomainIntegrator(new DivDivIntegrator(one)); }
      b->AddDomainIntegrator(new VectorFEDomainLFIntegrator(f));
   }
   else
   {
      a->AddDomainIntegrator(new MassIntegrator(one));
      b->AddDomainIntegrator(new DomainLFIntegrator(g));
   }
   a->Assemble();
   b->Assemble();
   x = 0.0;
   Vector B, X;
   if (pfes)
   {
      HypreParMatrix A;
      a->FormLinearSystem(ess, x, *b, A, X, B);
      HypreDiagScale M(A);
      CGSolver cg(pfes->GetComm());
      cg.SetRelTol(1e-14);
      cg.SetMaxIter(20000);
      cg.SetPreconditioner(M);
      cg.SetOperator(A);
      cg.Mult(B, X);
      REQUIRE(cg.GetConverged());
   }
   else
   {
      SparseMatrix A;
      a->FormLinearSystem(ess, x, *b, A, X, B);
      DSmoother M(A);
      CGSolver cg;
      cg.SetRelTol(1e-14);
      cg.SetMaxIter(20000);
      cg.SetPreconditioner(M);
      cg.SetOperator(A);
      cg.Mult(B, X);
      REQUIRE(cg.GetConverged());
   }
   a->RecoverFEMSolution(X, *b, x);
}

// max |x_par - x_ser| and max |x_ser| over the local elements (MPI max).
void CompareVectorParSer(ParMesh &pmesh, const GridFunction &up, Mesh &smesh,
                         const GridFunction &us, real_t &d, real_t &umax)
{
   const Array<int> &emap = pmesh.GetNURBSCoreElementMap();
   REQUIRE(emap.Size() == pmesh.GetNE());
   const IntegrationRule &ir = IntRules.Get(smesh.GetElementGeometry(0), 4);
   real_t loc[3] = {0.0, 0.0, 0.0}, glob[3];
   Vector x1, x2, v1, v2;
   for (int e = 0; e < pmesh.GetNE(); e++)
   {
      ElementTransformation *T1 = pmesh.GetElementTransformation(e);
      ElementTransformation *T2 = smesh.GetElementTransformation(emap[e]);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         T1->SetIntPoint(&ip);
         T2->SetIntPoint(&ip);
         T1->Transform(ip, x1);
         T2->Transform(ip, x2);
         x1 -= x2;
         loc[2] = std::max(loc[2], x1.Normlinf());
         up.GetVectorValue(*T1, ip, v1);
         us.GetVectorValue(*T2, ip, v2);
         loc[1] = std::max(loc[1], v2.Normlinf());
         v1 -= v2;
         loc[0] = std::max(loc[0], v1.Normlinf());
      }
   }
   MPI_Allreduce(loc, glob, 3, MPITypeMap<real_t>::mpi_type, MPI_MAX,
                 pmesh.GetComm());
   REQUIRE(glob[2] < 1e-12);
   d = glob[0];
   umax = glob[1];
}

} // namespace

TEST_CASE("NURBSNew de Rham parallel equals serial", "[NURBSNew][Parallel]")
{
   // H(curl) and H(div) (ex3, ex4 problems) and L2 on whole patches or
   // boxes per rank: the parallel solution is the serial one, also after
   // refinement of both (the parallel transfer of the signed DOFs).
   int nranks;
   MPI_Comm_size(MPI_COMM_WORLD, &nranks);
   const char *fname = GENERATE("../../data/square-disc-nurbs.mesh",
                                "../../data/square-disc-nurbs-patch.mesh",
                                "../../miniapps/nurbs/meshes/two-squares-nurbs-rot.mesh",
                                "../../data/ball-nurbs.mesh");
   const int prob = GENERATE(0, 1, 2);
   const int p = 1;
   INFO("mesh: " << fname << ", problem " << prob << ", ranks " << nranks);
   Mesh smesh(fname, 1, 1);
   REQUIRE(smesh.HasNURBSCore());
   const int dim = smesh.Dimension();
   // whole patches, or boxes with fewer patches than ranks
   std::unique_ptr<int[]> part(smesh.GenerateNURBSCorePartitioning(nranks));
   ParMesh pmesh(MPI_COMM_WORLD, smesh, part.get());
   REQUIRE(pmesh.HasNURBSCore());
   if (dim == 2)
   {
      pmesh.UniformRefinement();
      smesh.UniformRefinement();
   }
   std::unique_ptr<FiniteElementCollection> fec;
   if (prob == 0) { fec.reset(new NURBS_HCurlFECollection(p, dim)); }
   else if (prob == 1) { fec.reset(new NURBS_HDivFECollection(p, dim)); }
   else { fec.reset(new NURBS_L2FECollection(p, FiniteElement::INTEGRAL)); }
   FiniteElementSpace sfes(&smesh, fec.get());
   ParFiniteElementSpace pfes(&pmesh, fec.get());
   REQUIRE(pfes.GlobalTrueVSize() == sfes.GetTrueVSize());
   GridFunction us(&sfes);
   ParGridFunction up(&pfes);
   SolveVectorProblem(sfes, prob, us);
   SolveVectorProblem(pfes, prob, up);
   real_t d, umax;
   CompareVectorParSer(pmesh, up, smesh, us, d, umax);
   REQUIRE(umax > 1e-3);
   REQUIRE(d < 1e-8*umax);

   if (dim == 3) { return; } // runtime
   pmesh.UniformRefinement();
   smesh.UniformRefinement();
   sfes.Update();
   pfes.Update();
   us.Update();
   up.Update();
   CompareVectorParSer(pmesh, up, smesh, us, d, umax);
   REQUIRE(d < 1e-8*umax);
}

#endif // MFEM_USE_MPI
