// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------
//
//    rbvms_ls_hdiv_test: checks of the pointwise physics of the H(div)
//    level-set solvers (G1): rbvms-ls-hdiv, -split and -sharp
//
// A. Pointwise (qf_rbvms_ls_hdiv.h), random states in 2D and 3D, inside and
//    outside the interface band, smoothed and sharp properties:
//    - lsh_jvp_exact and lsh_weakbc_jvp_exact against central finite
//      differences of the pointwise residuals, all unit directions;
//    - lsh_jvp_legacy and lsh_weakbc_jvp_legacy: the entries that are exact
//      by design (interior: qv and lv for all directions, rdiv for the
//      pressure and divergence directions; boundary: all outputs for the
//      velocity directions). The other legacy entries are approximations by
//      design and are checked in B.
// B. Element level: the refactored integrators against the frozen original
//    code (test/ref_integrator_hdiv*): element residuals and element
//    Jacobians (legacy tangent) for random states, interior and weak BC:
//    - RBVMSIntegrator / WeakBCIntegrator with a NURBS level set
//      (rbvms-ls-hdiv);
//    - the same with a split linear level set and the split rule
//      (rbvms-ls-hdiv-split);
//    - SharpRBVMSIntegrator / SharpWeakBCIntegrator (rbvms-ls-hdiv-sharp).
//    Meshes: square-nurbs o1/o2, pipe-nurbs-2d o2 (curved, rational),
//    cube-nurbs o1.
// C. Element level, smoothed properties: the element Jacobian with the exact
//    tangent against central finite differences of the element residual.
//
// Returns 0 on success, 1 on failure.
//
// Sample run: rbvms_ls_hdiv_test [-d <data dir>]

#include "mfem.hpp"
#include "../integrator_hdiv.hpp"
#include "../integrator_hdiv_sharp.hpp"
#include "../dist_solver.hpp"
#include "ref_integrator_hdiv.hpp"
#include "ref_integrator_hdiv_sharp.hpp"
#include <cstdio>
#include <random>

using namespace mfem;

static std::mt19937 gen(4321);
static double rnd() { return std::uniform_real_distribution<double>(-1.0,1.0)(gen); }

static int failures = 0;
static int checks = 0;

static void check(const char *what, double a, double b, double tol,
                  double scale)
{
   checks++;
   const double err = fabs(a - b);
   if (!(err <= tol*(scale + fabs(a) + fabs(b))))
   {
      failures++;
      if (failures < 50)
      {
         printf("FAIL %s: %.12e vs %.12e, err = %.3e\n", what, a, b, err);
      }
   }
}

// Check a derivative against its finite difference: relative 1e-6, plus the
// absolute bound @a abs
static void check_fd(const char *what, double a, double fd, double abs)
{
   checks++;
   const double err = fabs(a - fd);
   if (!(err <= 1e-6*(fabs(a) + fabs(fd)) + abs))
   {
      failures++;
      if (failures < 50)
      {
         printf("FAIL %s: %.12e vs %.12e, err = %.3e\n", what, a, fd, err);
      }
   }
}

// Check that a (relative) difference is below tol
static void check_small(const char *what, double v, double tol)
{
   checks++;
   if (!(v <= tol))
   {
      failures++;
      printf("FAIL %s: %.3e > %.1e\n", what, v, tol);
   }
}

// ---------------------------------------------------------------------------
// A. Pointwise checks
// ---------------------------------------------------------------------------

static LSHParams TestParams(int dim, bool sharp)
{
   LSHParams prm = {};
   prm.dt = 0.01;
   prm.rho0 = 1.2; prm.rho1 = 998.2; prm.mu0 = 1.82e-5; prm.mu1 = 1e-3;
   prm.Cd = 6.0; prm.Ct = 1.0; prm.kdc0 = 1.0; prm.kdc1 = 0.1;
   prm.Cb = 12.0;
   prm.hv_eps = 2.0; prm.hv_tiny = 1e-10;
   prm.dim = dim;
   prm.sharp = sharp ? 1 : 0;
   return prm;
}

// Random symmetric positive definite metric, of an element of size ~0.1
static void RandomMetric(int dim, double G[LSH_MAX_DIM][LSH_MAX_DIM])
{
   double A[LSH_MAX_DIM][LSH_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++) { A[i][j] = (i == j ? 10.0 : 0.0) + 2.0*rnd(); }
   }
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++)
      {
         G[i][j] = 0.0;
         for (int k = 0; k < dim; k++) { G[i][j] += A[k][i]*A[k][j]; }
      }
   }
}

// Level set value at the relative distance rband from the interface
static double LevelSet(const LSHParams &prm, int dim, const double *g,
                       const double G[LSH_MAX_DIM][LSH_MAX_DIM], double rband)
{
   const RBVMSLSParams hv = lsh_hv_params(&prm);
   return rband*prm.hv_eps*rls_hv_h(&hv, dim, g, G);
}

static int Flatten(int dim, const LSHResidual &r, double *v)
{
   int n = 0;
   for (int i = 0; i < dim; i++) { v[n++] = r.rv[i]; }
   for (int i = 0; i < dim; i++) { for (int j = 0; j < dim; j++) { v[n++] = r.rg[i][j]; } }
   v[n++] = r.rdiv;
   v[n++] = r.qv;
   v[n++] = r.lv;
   for (int i = 0; i < dim; i++) { v[n++] = r.lg[i]; }
   return n;
}

static int Flatten(int dim, const LSHBdrResidual &r, double *v)
{
   int n = 0;
   for (int i = 0; i < dim; i++) { v[n++] = r.rv[i]; }
   for (int i = 0; i < dim; i++) { for (int j = 0; j < dim; j++) { v[n++] = r.rg[i][j]; } }
   return n;
}

// Interior state moved by eps in the rate direction d
static LSHPoint Move(const LSHParams &prm, const LSHPoint &s,
                     const LSHDirection &d, double eps)
{
   const int dim = prm.dim;
   const double dt = prm.dt;
   LSHPoint m = s;
   for (int i = 0; i < dim; i++)
   {
      m.u[i] += dt*eps*d.k[i];
      m.k[i] += eps*d.k[i];
      m.gp[i] += dt*eps*d.gkp[i];
      m.gphi[i] += dt*eps*d.gkphi[i];
      for (int j = 0; j < dim; j++) { m.gu[i][j] += dt*eps*d.gk[i][j]; }
   }
   m.divu += dt*eps*d.divk;
   m.p += dt*eps*d.kp;
   m.phi += dt*eps*d.kphi;
   m.kphi += eps*d.kphi;
   return m;
}

// Unit direction m of the interior quantities; kind: 0 velocity value,
// 1 velocity gradient, 2 divergence, 3 pressure, 4 pressure gradient,
// 5 level set, 6 level-set gradient
static int NumDirections(int dim) { return 2*dim + dim*dim + 4; }
static void UnitDirection(int dim, int m, LSHDirection &d, int &kind)
{
   d = LSHDirection();
   if (m < dim) { d.k[m] = 1.0; kind = 0; return; }
   m -= dim;
   if (m < dim*dim) { d.gk[m/dim][m%dim] = 1.0; kind = 1; return; }
   m -= dim*dim;
   if (m == 0) { d.divk = 1.0; kind = 2; return; }
   if (m == 1) { d.kp = 1.0; kind = 3; return; }
   m -= 2;
   if (m < dim) { d.gkp[m] = 1.0; kind = 4; return; }
   m -= dim;
   if (m == 0) { d.kphi = 1.0; kind = 5; return; }
   d.gkphi[m-1] = 1.0; kind = 6;
}

static void PointwiseInterior(int dim, double rband, bool sharp)
{
   LSHParams prm = TestParams(dim, sharp);
   double G[LSH_MAX_DIM][LSH_MAX_DIM], f[LSH_MAX_DIM];
   RandomMetric(dim, G);
   LSHPoint s;
   for (int i = 0; i < dim; i++)
   {
      s.u[i] = rnd(); s.k[i] = 5.0*rnd(); s.gp[i] = 100.0*rnd();
      s.gphi[i] = rnd(); f[i] = (i == dim-1) ? -9.81 : 0.0;
      for (int j = 0; j < dim; j++) { s.gu[i][j] = 3.0*rnd(); }
   }
   s.divu = 0.0;
   for (int i = 0; i < dim; i++) { s.divu += s.gu[i][i]; }
   s.p = 100.0*rnd();
   s.phi = LevelSet(prm, dim, s.gphi, G, rband);
   s.kphi = rnd();

   const int nd = NumDirections(dim);
   for (int m = 0; m < nd; m++)
   {
      LSHDirection d;
      int kind;
      UnitDirection(dim, m, d, kind);
      // Sharp: a level-set step across the interface is a jump, skip it
      if (sharp && kind >= 5 && fabs(rband) < 0.05) { continue; }

      LSHResidual je, jl, rp, rm;
      lsh_jvp_exact(&prm, G, f, s, d, LSH_FLOW | LSH_LS, je);
      lsh_jvp_legacy(&prm, G, f, s, d, LSH_FLOW | LSH_LS, jl);
      double ve[64], vl[64], vp[2][64], vm[2][64], scale = 0.0;
      const int n = Flatten(dim, je, ve);
      Flatten(dim, jl, vl);
      // Two step sizes; the check takes the better one (truncation against
      // round-off)
      const double hs[2] = {1e-6, 1e-5};
      for (int t = 0; t < 2; t++)
      {
         lsh_residual(&prm, G, f, Move(prm, s, d, hs[t]), LSH_FLOW | LSH_LS, rp);
         lsh_residual(&prm, G, f, Move(prm, s, d, -hs[t]), LSH_FLOW | LSH_LS, rm);
         Flatten(dim, rp, vp[t]); Flatten(dim, rm, vm[t]);
      }
      for (int i = 0; i < n; i++) { scale = fmax(scale, fabs((vp[0][i]-vm[0][i])/(2*hs[0]))); }
      for (int i = 0; i < n; i++)
      {
         // Bound: relative 1e-6, plus the round-off of the difference
         // quotient (~1e-16 |r|/h, here 1e-13 |r|/h)
         double fd = 0.0, best = 1e300;
         for (int t = 0; t < 2; t++)
         {
            const double fdt = (vp[t][i] - vm[t][i])/(2*hs[t]);
            if (fabs(fdt - ve[i]) < best) { best = fabs(fdt - ve[i]); fd = fdt; }
         }
         check_fd("interior exact tangent vs FD", ve[i], fd,
                  1e-7*scale + 1e-13*fmax(fabs(vp[0][i]), fabs(vm[0][i]))/hs[0]);
      }
      // Legacy entries that are exact by design
      const int irdiv = dim + dim*dim, iqv = irdiv + 1, ilv = iqv + 1;
      check("interior legacy qv", vl[iqv], ve[iqv], 1e-12, 1e-4*scale);
      check("interior legacy lv", vl[ilv], ve[ilv], 1e-12, 1e-4*scale);
      if (kind == 2 || kind == 3)
      {
         check("interior legacy rdiv", vl[irdiv], ve[irdiv], 1e-12, 1e-4*scale);
      }
   }
}

static void PointwiseBoundary(int dim, double rband, bool sharp)
{
   LSHParams prm = TestParams(dim, sharp);
   LSHBdrData b;
   RandomMetric(dim, b.G);
   double nn = 0.0;
   for (int i = 0; i < dim; i++) { b.n[i] = rnd(); nn += b.n[i]*b.n[i]; }
   for (int i = 0; i < dim; i++) { b.n[i] /= sqrt(nn); b.g[i] = rnd(); }
   LSHBdrPoint s;
   for (int i = 0; i < dim; i++)
   {
      s.u[i] = rnd(); s.gphi[i] = rnd();
      for (int j = 0; j < dim; j++) { s.gu[i][j] = 3.0*rnd(); }
   }
   s.phi = LevelSet(prm, dim, s.gphi, b.G, rband);

   const int nd = dim + dim*dim + 1 + dim;
   for (int m = 0; m < nd; m++)
   {
      LSHBdrDirection d = {};
      bool vel = true;
      if (m < dim) { d.k[m] = 1.0; }
      else if (m < dim + dim*dim) { d.gk[(m-dim)/dim][(m-dim)%dim] = 1.0; }
      else if (m == dim + dim*dim) { d.kphi = 1.0; vel = false; }
      else { d.gkphi[m - dim - dim*dim - 1] = 1.0; vel = false; }
      if (sharp && !vel && fabs(rband) < 0.05) { continue; }

      LSHBdrResidual je, jl, rp, rm;
      lsh_weakbc_jvp_exact(&prm, b, s, d, je);
      lsh_weakbc_jvp_legacy(&prm, b, s, d, jl);
      const double h = 1e-6;
      LSHBdrPoint sp = s, sm = s;
      for (int i = 0; i < dim; i++)
      {
         sp.u[i] += prm.dt*h*d.k[i]; sm.u[i] -= prm.dt*h*d.k[i];
         sp.gphi[i] += prm.dt*h*d.gkphi[i]; sm.gphi[i] -= prm.dt*h*d.gkphi[i];
         for (int j = 0; j < dim; j++)
         {
            sp.gu[i][j] += prm.dt*h*d.gk[i][j]; sm.gu[i][j] -= prm.dt*h*d.gk[i][j];
         }
      }
      sp.phi += prm.dt*h*d.kphi; sm.phi -= prm.dt*h*d.kphi;
      lsh_weakbc_residual(&prm, b, sp, rp);
      lsh_weakbc_residual(&prm, b, sm, rm);
      double ve[32], vl[32], vp[32], vm[32], scale = 0.0;
      const int n = Flatten(dim, je, ve);
      Flatten(dim, jl, vl); Flatten(dim, rp, vp); Flatten(dim, rm, vm);
      for (int i = 0; i < n; i++) { scale = fmax(scale, fabs((vp[i]-vm[i])/(2*h))); }
      for (int i = 0; i < n; i++)
      {
         check_fd("boundary exact tangent vs FD", ve[i], (vp[i]-vm[i])/(2*h),
                  1e-7*scale + 1e-13*fmax(fabs(vp[i]), fabs(vm[i]))/h);
         if (vel)
         {
            check("boundary legacy (velocity)", vl[i], ve[i], 1e-12,
                  1e-4*scale + 1e-16);
         }
      }
   }
}

// ---------------------------------------------------------------------------
// B, C. Element-level checks
// ---------------------------------------------------------------------------

static void Force(const Vector &x, real_t t, Vector &f)
{
   f = 0.0;
   f(f.Size()-1) = -9.81;
}

static void SolU(const Vector &x, real_t t, Vector &u)
{
   for (int i = 0; i < u.Size(); i++) { u(i) = 0.1*sin(3*x(i) + i); }
}

// Fill a grid function with a smooth function plus noise
static void RandomField(GridFunction &g, double amp, double noise)
{
   for (int i = 0; i < g.Size(); i++) { g(i) = amp*sin(1.0 + 0.37*i) + noise*rnd(); }
}

static double MaxAbs(const Vector &v) { return v.Normlinf(); }
static double MaxAbs(const DenseMatrix &m) { return m.MaxMaxNorm(); }

template <typename V>
static double RelDiff(const V &a, const V &b)
{
   V d(a); d -= b;
   return MaxAbs(d)/fmax(MaxAbs(a), 1e-300);
}

static void AssembleBlock(const Array2D<DenseMatrix*> &m, DenseMatrix &A)
{
   int nr = 0, nc = 0;
   for (int i = 0; i < 3; i++) { nr += m(i,0)->Height(); nc += m(0,i)->Width(); }
   A.SetSize(nr, nc);
   int r0 = 0;
   for (int i = 0; i < 3; i++)
   {
      int c0 = 0;
      for (int j = 0; j < 3; j++)
      {
         A.SetSubMatrix(r0, c0, *m(i,j));
         c0 += m(0,j)->Width();
      }
      r0 += m(i,0)->Height();
   }
}

static void Concat(const Array<Vector*> &v, Vector &out)
{
   int n = 0;
   for (int s = 0; s < 3; s++) { n += v[s]->Size(); }
   out.SetSize(n);
   int o = 0;
   for (int s = 0; s < 3; s++)
   {
      for (int i = 0; i < v[s]->Size(); i++) { out(o++) = (*v[s])(i); }
   }
}

/// Results of one element case
struct Result
{
   double res = 0, jac = 0, bres = 0, bjac = 0, fd = 0;
   void Max(const Result &r)
   {
      res = fmax(res, r.res); jac = fmax(jac, r.jac); bres = fmax(bres, r.bres);
      bjac = fmax(bjac, r.bjac); fd = fmax(fd, r.fd);
   }
};

/** Level set variant: 0 NURBS level set (rbvms-ls-hdiv), 1 split level set
    with the split rule (rbvms-ls-hdiv-split), 2 sharp (rbvms-ls-hdiv-sharp) */
static Result ElementTests(const char *mesh_file, int ref, int order,
                           int variant)
{
   Result res;
   Mesh mesh(mesh_file, 1, 1);
   for (int l = 0; l < ref; l++) { mesh.UniformRefinement(); }
   const int dim = mesh.Dimension();

   NURBSFECollection p_fec(order);
   NURBS_HDivFECollection u_fec(order, dim);
   FiniteElementSpace p_space(&mesh, new NURBSExtension(mesh.NURBSExt(), order),
                              &p_fec);
   FiniteElementSpace u_space(&mesh, p_space.StealNURBSext(), &u_fec);
   std::unique_ptr<FiniteElementCollection> phi_fec;
   std::unique_ptr<FiniteElementSpace> phi_space;
   if (variant == 0)
   {
      phi_fec.reset(new NURBSFECollection(order));
      phi_space.reset(new FiniteElementSpace(
                         &mesh, new NURBSExtension(mesh.NURBSExt(), order),
                         phi_fec.get()));
   }
   else
   {
      phi_fec.reset(new H1Split_FECollection(dim));
      phi_space.reset(new FiniteElementSpace(&mesh, phi_fec.get()));
   }
   FiniteElementSpace *fes[3] = {&u_space, &p_space, phi_space.get()};

   GridFunction x0(fes[0]), x1(fes[1]), x2(fes[2]);
   GridFunction k0(fes[0]), k1(fes[1]), k2(fes[2]);
   GridFunction *x[3] = {&x0, &x1, &x2}, *k[3] = {&k0, &k1, &k2};
   const double amp[3] = {0.3, 100.0, 0.2}, kamp[3] = {2.0, 1000.0, 1.0};
   for (int s = 0; s < 3; s++)
   {
      RandomField(*x[s], amp[s], 0.1*amp[s]);
      RandomField(*k[s], kamp[s], 0.1*kamp[s]);
   }
   // Level set: distance-like with noise, so that part of the elements is
   // inside the interface band (or cut, for the sharp variant)
   {
      FunctionCoefficient c([](const Vector &p)
      { return 0.37 - p(0) + 0.1*p(1); });
      x2.ProjectCoefficient(c);
      for (int i = 0; i < x2.Size(); i++) { x2(i) += 0.01*rnd(); }
   }

   VectorFunctionCoefficient force(dim, Force), sol_u(dim, SolU);
   const double dt = 0.01, kdc0 = 1.0, kdc1 = 0.1;
   RBVMS_HDiv::FluidProperties fl;
   RBVMS_HDiv_Ref::FluidProperties fl_ref;
   fl.sharp = fl_ref.sharp = (variant == 2);
   const bool split = (variant == 1);

   std::unique_ptr<RBVMS_HDiv::RBVMSIntegrator> nw, ex;
   std::unique_ptr<RBVMS_HDiv_Ref::RBVMSIntegrator> og;
   std::unique_ptr<RBVMS_HDiv::WeakBCIntegrator> bnw, bex;
   std::unique_ptr<RBVMS_HDiv_Ref::WeakBCIntegrator> bog;
   if (variant == 2)
   {
      nw.reset(new RBVMS_HDiv::SharpRBVMSIntegrator(force, fl));
      og.reset(new RBVMS_HDiv_Ref::SharpRBVMSIntegrator(force, fl_ref));
      bnw.reset(new RBVMS_HDiv::SharpWeakBCIntegrator(sol_u, fl));
      bog.reset(new RBVMS_HDiv_Ref::SharpWeakBCIntegrator(sol_u, fl_ref));
   }
   else
   {
      nw.reset(new RBVMS_HDiv::RBVMSIntegrator(force, fl));
      og.reset(new RBVMS_HDiv_Ref::RBVMSIntegrator(force, fl_ref));
      ex.reset(new RBVMS_HDiv::RBVMSIntegrator(force, fl));
      bnw.reset(new RBVMS_HDiv::WeakBCIntegrator(sol_u, fl));
      bog.reset(new RBVMS_HDiv_Ref::WeakBCIntegrator(sol_u, fl_ref));
      bex.reset(new RBVMS_HDiv::WeakBCIntegrator(sol_u, fl));
      ex->SetJacobianType(1);
      bex->SetJacobianType(1);
   }
   for (auto *I : {static_cast<BlockTimeDepNonlinearFormIntegrator*>(nw.get()),
                   static_cast<BlockTimeDepNonlinearFormIntegrator*>(og.get()),
                   static_cast<BlockTimeDepNonlinearFormIntegrator*>(ex.get()),
                   static_cast<BlockTimeDepNonlinearFormIntegrator*>(bnw.get()),
                   static_cast<BlockTimeDepNonlinearFormIntegrator*>(bog.get()),
                   static_cast<BlockTimeDepNonlinearFormIntegrator*>(bex.get())})
   {
      if (I) { I->SetTimeStep(dt); }
   }
   nw->SetInconsistentDC(kdc0); nw->SetConsistentDC(kdc1); nw->UseSplitRule(split);
   og->SetInconsistentDC(kdc0); og->SetConsistentDC(kdc1); og->UseSplitRule(split);
   if (ex) { ex->SetInconsistentDC(kdc0); ex->SetConsistentDC(kdc1); ex->UseSplitRule(split); }
   bnw->UseSplitRule(split); bog->UseSplitRule(split);
   if (bex) { bex->UseSplitRule(split); }

   Vector xs_[3], ks_[3], ra_[3], rb_[3];
   Array<Vector*> xs(3), ks(3), ra(3), rb(3);
   Array<const Vector*> cx(3), ck(3);
   for (int s = 0; s < 3; s++)
   {
      xs[s] = &xs_[s]; ks[s] = &ks_[s]; ra[s] = &ra_[s]; rb[s] = &rb_[s];
      cx[s] = xs[s]; ck[s] = ks[s];
   }
   DenseMatrix ma_[9], mb_[9];
   Array2D<DenseMatrix*> ma(3,3), mb(3,3);
   for (int i = 0; i < 9; i++) { ma(i/3, i%3) = &ma_[i]; mb(i/3, i%3) = &mb_[i]; }

   auto element_data = [&](int e)
   {
      for (int s = 0; s < 3; s++)
      {
         Array<int> vdofs;
         fes[s]->GetElementVDofs(e, vdofs);
         x[s]->GetSubVector(vdofs, *xs[s]);
         k[s]->GetSubVector(vdofs, *ks[s]);
      }
   };

   // FD check of the exact Jacobian of an integrator, through the assemble
   // functions
   auto fd_check = [&](const Array<const FiniteElement*> &fe,
                       std::function<void(const Array<const Vector*>&,
                                          const Array<const Vector*>&,
                                          const Array<Vector*>&)> vec,
                       const DenseMatrix &B)
   {
      Vector dir(B.Width()), fdv(B.Height()), jd(B.Height());
      for (int i = 0; i < dir.Size(); i++) { dir(i) = rnd(); }
      B.Mult(dir, jd);
      const double h = 1e-6;
      Vector rp, rm;
      for (int sgn = 0; sgn < 2; sgn++)
      {
         Vector xs2_[3], ks2_[3];
         Array<const Vector*> cx2(3), ck2(3);
         int o = 0;
         for (int s = 0; s < 3; s++)
         {
            xs2_[s] = *xs[s]; ks2_[s] = *ks[s];
            const double eps = sgn ? -h : h;
            for (int i = 0; i < ks2_[s].Size(); i++, o++)
            {
               ks2_[s](i) += eps*dir(o);
               xs2_[s](i) += dt*eps*dir(o);
            }
            cx2[s] = &xs2_[s]; ck2[s] = &ks2_[s];
         }
         vec(cx2, ck2, rb);
         Concat(rb, sgn ? rm : rp);
      }
      for (int i = 0; i < fdv.Size(); i++) { fdv(i) = (rp(i) - rm(i))/(2*h); }
      return RelDiff(jd, fdv);
   };

   Array<const FiniteElement*> fe(3);
   DenseMatrix A, B;
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      for (int s = 0; s < 3; s++) { fe[s] = fes[s]->GetFE(e); }
      element_data(e);
      ElementTransformation *T = mesh.GetElementTransformation(e);

      og->AssembleElementVector(fe, *T, cx, ck, ra);
      nw->AssembleElementVector(fe, *T, cx, ck, rb);
      for (int s = 0; s < 3; s++) { res.res = fmax(res.res, RelDiff(*ra[s], *rb[s])); }

      og->AssembleElementGrad(fe, *T, cx, ck, ma);
      nw->AssembleElementGrad(fe, *T, cx, ck, mb);
      AssembleBlock(ma, A); AssembleBlock(mb, B);
      res.jac = fmax(res.jac, RelDiff(A, B));

      if (ex && e % 3 == 0)
      {
         ex->AssembleElementGrad(fe, *T, cx, ck, mb);
         AssembleBlock(mb, B);
         res.fd = fmax(res.fd, fd_check(fe, [&](const Array<const Vector*> &a,
                                                const Array<const Vector*> &b,
                                                const Array<Vector*> &r)
         { ex->AssembleElementVector(fe, *T, a, b, r); }, B));
      }
   }

   // Boundary faces
   for (int be = 0; be < mesh.GetNBE(); be++)
   {
      FaceElementTransformations *T = mesh.GetBdrFaceTransformations(be);
      if (!T) { continue; }
      const int e = T->Elem1No;
      for (int s = 0; s < 3; s++) { fe[s] = fes[s]->GetFE(e); }
      element_data(e);

      bog->AssembleFaceVector(fe, fe, *T, cx, ck, ra);
      bnw->AssembleFaceVector(fe, fe, *T, cx, ck, rb);
      for (int s = 0; s < 3; s++)
      {
         if (ra[s]->Normlinf() > 0.0) { res.bres = fmax(res.bres, RelDiff(*ra[s], *rb[s])); }
         else { res.bres = fmax(res.bres, rb[s]->Normlinf()); }
      }
      bog->AssembleFaceGrad(fe, fe, *T, cx, ck, ma);
      bnw->AssembleFaceGrad(fe, fe, *T, cx, ck, mb);
      AssembleBlock(ma, A); AssembleBlock(mb, B);
      res.bjac = fmax(res.bjac, RelDiff(A, B));

      if (bex && be % 2 == 0)
      {
         bex->AssembleFaceGrad(fe, fe, *T, cx, ck, mb);
         AssembleBlock(mb, B);
         res.fd = fmax(res.fd, fd_check(fe, [&](const Array<const Vector*> &a,
                                                const Array<const Vector*> &b,
                                                const Array<Vector*> &r)
         { bex->AssembleFaceVector(fe, fe, *T, a, b, r); }, B));
      }
   }
   return res;
}

int main(int argc, char *argv[])
{
   const char *data_dir = "../data";
   OptionsParser args(argc, argv);
   args.AddOption(&data_dir, "-d", "--data", "MFEM data directory.");
   args.Parse();
   if (!args.Good()) { args.PrintUsage(std::cout); return 1; }

   // A. Pointwise
   for (int dim = 2; dim <= 3; dim++)
   {
      for (bool sharp : {false, true})
      {
         for (double r : {-1.5, -0.6, 0.0, 0.4, 0.95, 2.0})
         {
            for (int rep = 0; rep < 5; rep++)
            {
               PointwiseInterior(dim, r, sharp);
               PointwiseBoundary(dim, r, sharp);
            }
         }
      }
   }
   const int pchecks = checks, pfail = failures;
   printf("A. pointwise tangents vs finite differences: %d checks, %d failures\n",
          pchecks, pfail);

   // B, C. Element level
   struct Case { const char *mesh; int ref, order; };
   const Case cases[] =
   {
      {"square-nurbs.mesh", 2, 1}, {"square-nurbs.mesh", 1, 2},
      {"pipe-nurbs-2d.mesh", 1, 2}, {"cube-nurbs.mesh", 1, 1}
   };
   const char *vname[3] = {"nurbs ls", "split ls", "sharp"};
   for (const Case &c : cases)
   {
      std::string file = std::string(data_dir) + "/" + c.mesh;
      for (int v = 0; v < 3; v++)
      {
         Result r = ElementTests(file.c_str(), c.ref, c.order, v);
         printf("B/C. %-18s ref %d order %d %-8s: vs original: residual %.2e, "
                "Jacobian %.2e, bdr residual %.2e, bdr Jacobian %.2e",
                c.mesh, c.ref, c.order, vname[v], r.res, r.jac, r.bres, r.bjac);
         if (v < 2) { printf("; exact Jacobian vs FD %.2e", r.fd); }
         printf("\n");
         check_small("element residual vs original", r.res, 1e-12);
         check_small("element Jacobian vs original", r.jac, 1e-12);
         check_small("boundary residual vs original", r.bres, 1e-12);
         check_small("boundary Jacobian vs original", r.bjac, 1e-12);
         if (v < 2) { check_small("exact element Jacobian vs FD", r.fd, 1e-5); }
      }
   }

   printf("%d checks, %d failures\n", checks, failures);
   return failures ? 1 : 0;
}
