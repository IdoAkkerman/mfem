// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------
//
//    rbvms_ls_test: checks of the pointwise physics of rbvms-ls (G1)
//
// A. Pointwise (qf_rbvms_ls.h), random states in 2D and 3D, inside and
//    outside the interface band:
//    - rbvmsls_jvp_exact and rbvmsls_weakbc_jvp_exact against central finite
//      differences of the pointwise residuals, all unit directions;
//    - rbvmsls_jvp_legacy and rbvmsls_weakbc_jvp_legacy: the entries that are
//      exact by design (interior: qv for all directions, lv and lg for the
//      level-set directions; boundary: qv, and rv for the pressure
//      direction). The other legacy entries are approximations by design and
//      are checked in B.
// B. Element level: the refactored RBVMSIntegrator and WeakBCIntegrator
//    against the frozen original code (test/ref_integrator.*): element
//    residuals and element Jacobians (legacy tangent) for random states, on
//    H1 quads/hexes and NURBS meshes, orders 1 and 2.
// C. Element level: the element Jacobian with the exact tangent against
//    central finite differences of the element residual.
//
// Returns 0 on success, 1 on failure.
//
// Sample run: rbvms_ls_test [-d <data dir>]

#include "mfem.hpp"
#include "../integrator.hpp"
#include "../dist_solver.hpp"
#include "ref_integrator.hpp"
#include <cstdio>
#include <random>

using namespace mfem;

static std::mt19937 gen(1234);
static double rnd() { return std::uniform_real_distribution<double>(-1.0,1.0)(gen); }

static int failures = 0;
static int checks = 0;

static void check(const char *what, double a, double b, double tol,
                  double scale)
{
   checks++;
   const double err = fabs(a - b);
   if (err > tol*(scale + fabs(a) + fabs(b)))
   {
      failures++;
      if (failures < 50)
      {
         printf("FAIL %s: %.12e vs %.12e, err = %.3e\n", what, a, b, err);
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

static RBVMSLSParams TestParams(int dim)
{
   RBVMSLSParams prm;
   prm.t = 0.0; prm.dt = 0.01;
   prm.rho0 = 1.2; prm.rho1 = 998.2; prm.mu0 = 1.82e-5; prm.mu1 = 1e-3;
   prm.Cd = 6.0; prm.Ct = 1.0; prm.kdc0 = 1.0; prm.kdc1 = 0.1;
   prm.Cb = 12.0; prm.Cn = 100.0; prm.hv_eps = 2.0; prm.hv_tiny = 1e-10;
   prm.dim = dim; prm.jac = 1;
   return prm;
}

static void RandomMetric(int dim, double G[RLS_MAX_DIM][RLS_MAX_DIM])
{
   double J[RLS_MAX_DIM][RLS_MAX_DIM];
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++) { J[i][j] = (i == j ? 20.0 : 0.0) + 4*rnd(); }
   }
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++)
      {
         G[i][j] = 0.0;
         for (int k = 0; k < dim; k++) { G[i][j] += J[k][i]*J[k][j]; }
      }
   }
}

// Level set at relative distance r of the interface (|r| < 1: in the band)
static double LevelSet(const RBVMSLSParams &prm, int dim, const double *g,
                       double G[RLS_MAX_DIM][RLS_MAX_DIM], double r)
{
   return r*prm.hv_eps*rls_hv_h(&prm, dim, g, G);
}

static int Flatten(int dim, const RBVMSLSResidual &r, double *v)
{
   int n = 0;
   for (int i = 0; i < dim; i++) { v[n++] = r.rv[i]; }
   for (int i = 0; i < dim; i++) for (int j = 0; j < dim; j++) { v[n++] = r.rg[i][j]; }
   v[n++] = r.qv;
   for (int i = 0; i < dim; i++) { v[n++] = r.qg[i]; }
   v[n++] = r.lv;
   for (int i = 0; i < dim; i++) { v[n++] = r.lg[i]; }
   return n;
}

static int Flatten(int dim, const RBVMSLSBdrResidual &r, double *v)
{
   int n = 0;
   for (int i = 0; i < dim; i++) { v[n++] = r.rv[i]; }
   for (int i = 0; i < dim; i++) for (int j = 0; j < dim; j++) { v[n++] = r.rg[i][j]; }
   v[n++] = r.qv;
   v[n++] = r.lv;
   return n;
}

static RBVMSLSPoint Move(const RBVMSLSParams &prm, const RBVMSLSPoint &s,
                         const RBVMSLSDirection &d, double eps)
{
   const int dim = prm.dim;
   const double dt = prm.dt;
   RBVMSLSPoint m = s;
   for (int i = 0; i < dim; i++)
   {
      m.k[i] += eps*d.k[i];
      m.u[i] += dt*eps*d.k[i];
      m.gp[i] += dt*eps*d.gkp[i];
      m.gphi[i] += dt*eps*d.gkphi[i];
      for (int j = 0; j < dim; j++) { m.gu[i][j] += dt*eps*d.gk[i][j]; }
   }
   m.p += dt*eps*d.kp;
   m.phi += dt*eps*d.kphi;
   m.kphi += eps*d.kphi;
   return m;
}

static void UnitDirection(int dim, int m, RBVMSLSDirection &d, int &kind)
{
   d = RBVMSLSDirection();
   // kind: 0 velocity, 1 pressure, 2 level set
   if (m < dim) { d.k[m] = 1.0; kind = 0; return; }
   m -= dim;
   if (m < dim*dim) { d.gk[m/dim][m%dim] = 1.0; kind = 0; return; }
   m -= dim*dim;
   if (m == 0) { d.kp = 1.0; kind = 1; return; }
   m -= 1;
   if (m < dim) { d.gkp[m] = 1.0; kind = 1; return; }
   m -= dim;
   if (m == 0) { d.kphi = 1.0; kind = 2; return; }
   d.gkphi[m-1] = 1.0; kind = 2;
}

static void PointwiseInterior(int dim, double rband)
{
   RBVMSLSParams prm = TestParams(dim);
   double G[RLS_MAX_DIM][RLS_MAX_DIM], f[RLS_MAX_DIM];
   RandomMetric(dim, G);
   RBVMSLSPoint s;
   for (int i = 0; i < dim; i++)
   {
      s.u[i] = rnd(); s.k[i] = 10*rnd(); s.gp[i] = 100*rnd();
      s.gphi[i] = rnd() + (i == 0 ? 2.0 : 0.0);
      f[i] = 10*rnd();
      for (int j = 0; j < dim; j++) { s.gu[i][j] = 10*rnd(); }
   }
   s.p = 10*rnd(); s.kphi = rnd();
   s.phi = LevelSet(prm, dim, s.gphi, G, rband);

   const int nin = 3*dim + dim*dim + 2;
   const double h = 1e-6;
   double vp[32], vm[32], vj[32], vl[32], cfl2;
   for (int m = 0; m < nin; m++)
   {
      RBVMSLSDirection d;
      int kind;
      UnitDirection(dim, m, d, kind);
      RBVMSLSResidual rp, rm, rj, rl;
      rbvmsls_residual(&prm, G, f, Move(prm, s, d, h), rp, cfl2);
      rbvmsls_residual(&prm, G, f, Move(prm, s, d, -h), rm, cfl2);
      rbvmsls_jvp_exact(&prm, G, f, s, d, rj);
      rbvmsls_jvp_legacy(&prm, G, f, s, d, rl);
      const int n = Flatten(dim, rp, vp);
      Flatten(dim, rm, vm); Flatten(dim, rj, vj); Flatten(dim, rl, vl);
      // Round-off of the differences scales with the residual size
      double scale = 0.0;
      for (int o = 0; o < n; o++) { scale = fmax(scale, fabs(vp[o])); }
      scale *= 1e-2;
      const int o_qv = dim + dim*dim, o_lv = o_qv + 1 + dim;
      for (int o = 0; o < n; o++)
      {
         const double fd = (vp[o] - vm[o])/(2*h);
         char name[128];
         snprintf(name, sizeof(name), "interior exact dim=%d r=%g dir=%d out=%d",
                  dim, rband, m, o);
         check(name, vj[o], fd, 1e-6, scale);
         const bool legacy_exact = (o == o_qv) || (kind == 2 && o >= o_lv);
         if (legacy_exact)
         {
            snprintf(name, sizeof(name), "interior legacy dim=%d r=%g dir=%d out=%d",
                     dim, rband, m, o);
            check(name, vl[o], fd, 1e-6, scale);
         }
      }
   }
}

static void PointwiseBoundary(int dim, double rband, bool inflow)
{
   RBVMSLSParams prm = TestParams(dim);
   RBVMSLSBdrData b;
   RandomMetric(dim, b.G);
   double nn = 0.0;
   for (int i = 0; i < dim; i++) { b.n[i] = rnd() + (i == 0 ? 2.0 : 0.0); nn += b.n[i]*b.n[i]; }
   for (int i = 0; i < dim; i++) { b.n[i] /= sqrt(nn); b.ug[i] = rnd(); }
   b.phig = rnd();
   RBVMSLSBdrPoint s;
   for (int i = 0; i < dim; i++)
   {
      s.u[i] = rnd();
      s.gphi[i] = rnd() + (i == 1 ? 2.0 : 0.0);
      for (int j = 0; j < dim; j++) { s.gu[i][j] = 10*rnd(); }
   }
   // Choose the sign of u.n
   double un = 0.0;
   for (int i = 0; i < dim; i++) { un += s.u[i]*b.n[i]; }
   if ((un > 0.0) == inflow)
   {
      for (int i = 0; i < dim; i++) { s.u[i] -= (un + (inflow ? 0.5 : -0.5))*b.n[i]; }
   }
   s.p = 10*rnd();
   s.phi = LevelSet(prm, dim, s.gphi, b.G, rband);

   const int nin = 2*dim + dim*dim + 2;
   const double h = 1e-6, dt = prm.dt;
   double vp[32], vm[32], vj[32], vl[32];
   for (int m = 0; m < nin; m++)
   {
      RBVMSLSBdrDirection d = RBVMSLSBdrDirection();
      int mm = m;
      if (mm < dim) { d.k[mm] = 1.0; }
      else if ((mm -= dim) < dim*dim) { d.gk[mm/dim][mm%dim] = 1.0; }
      else if ((mm -= dim*dim) == 0) { d.kp = 1.0; }
      else if (mm == 1) { d.kphi = 1.0; }
      else { d.gkphi[mm-2] = 1.0; }
      RBVMSLSBdrPoint sp = s, sm = s;
      for (int i = 0; i < dim; i++)
      {
         sp.u[i] += dt*h*d.k[i]; sm.u[i] -= dt*h*d.k[i];
         sp.gphi[i] += dt*h*d.gkphi[i]; sm.gphi[i] -= dt*h*d.gkphi[i];
         for (int j = 0; j < dim; j++)
         {
            sp.gu[i][j] += dt*h*d.gk[i][j]; sm.gu[i][j] -= dt*h*d.gk[i][j];
         }
      }
      sp.p += dt*h*d.kp; sm.p -= dt*h*d.kp;
      sp.phi += dt*h*d.kphi; sm.phi -= dt*h*d.kphi;
      RBVMSLSBdrResidual rp, rm, rj, rl;
      rbvmsls_weakbc_residual(&prm, b, sp, rp);
      rbvmsls_weakbc_residual(&prm, b, sm, rm);
      rbvmsls_weakbc_jvp_exact(&prm, b, s, d, rj);
      rbvmsls_weakbc_jvp_legacy(&prm, b, s, d, rl);
      const int n = Flatten(dim, rp, vp);
      Flatten(dim, rm, vm); Flatten(dim, rj, vj); Flatten(dim, rl, vl);
      // Round-off of the differences scales with the residual size
      double scale = 0.0;
      for (int o = 0; o < n; o++) { scale = fmax(scale, fabs(vp[o])); }
      scale *= 1e-2;
      const int o_qv = dim + dim*dim;
      for (int o = 0; o < n; o++)
      {
         const double fd = (vp[o] - vm[o])/(2*h);
         char name[128];
         snprintf(name, sizeof(name), "boundary exact dim=%d r=%g in=%d dir=%d out=%d",
                  dim, rband, (int) inflow, m, o);
         check(name, vj[o], fd, 1e-6, scale);
         const bool legacy_exact = (o == o_qv) || (m == dim + dim*dim && o < dim);
         if (legacy_exact)
         {
            snprintf(name, sizeof(name), "boundary legacy dim=%d r=%g in=%d dir=%d out=%d",
                     dim, rband, (int) inflow, m, o);
            check(name, vl[o], fd, 1e-6, scale);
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

static real_t SolPhi(const Vector &x, real_t t) { return 0.5 - x(0); }

// Fill a grid function with a smooth function plus noise
static void RandomField(GridFunction &g, double amp, double noise)
{
   for (int i = 0; i < g.Size(); i++) { g(i) = amp*sin(1.0 + 0.37*i) + noise*rnd(); }
}

struct Fields
{
   Array<FiniteElementSpace*> fes;
   GridFunction *x[3], *k[3];
};

// Get the element vectors of the fields on element e
static void ElementData(Fields &F, int e, Array<Vector*> &xs,
                        Array<Vector*> &ks)
{
   for (int s = 0; s < 3; s++)
   {
      Array<int> vdofs;
      F.fes[s]->GetElementVDofs(e, vdofs);
      F.x[s]->GetSubVector(vdofs, *xs[s]);
      F.k[s]->GetSubVector(vdofs, *ks[s]);
   }
}

static double MaxAbs(const Vector &v) { return v.Normlinf(); }
static double MaxAbs(const DenseMatrix &m) { return m.MaxMaxNorm(); }

template <typename V>
static double RelDiff(const V &a, const V &b)
{
   V d(a); d -= b;
   return MaxAbs(d)/fmax(MaxAbs(a), 1e-300);
}

static void ElementTests(const char *mesh_file, int ref, int order,
                         double &max_res, double &max_jac, double &max_bres,
                         double &max_bjac, double &max_fd)
{
   Mesh mesh(mesh_file, 1, 1);
   for (int l = 0; l < ref; l++) { mesh.UniformRefinement(); }
   const int dim = mesh.Dimension();
   FiniteElementCollection *fec;
   if (mesh.NURBSExt()) { fec = new NURBSFECollection(order); }
   else { fec = new H1_FECollection(order, dim); }

   Fields F;
   F.fes.SetSize(3);
   F.fes[0] = new FiniteElementSpace(&mesh, fec, dim, Ordering::byNODES);
   F.fes[1] = new FiniteElementSpace(&mesh, fec);
   F.fes[2] = new FiniteElementSpace(&mesh, fec);
   const double amp[3] = {1.0, 100.0, 0.2}, kamp[3] = {5.0, 1000.0, 1.0};
   for (int s = 0; s < 3; s++)
   {
      F.x[s] = new GridFunction(F.fes[s]);
      F.k[s] = new GridFunction(F.fes[s]);
      RandomField(*F.x[s], amp[s], 0.1*amp[s]);
      RandomField(*F.k[s], kamp[s], 0.1*kamp[s]);
   }
   // Level set: distance-like with noise, so that part of the elements is
   // inside the interface band
   {
      GridFunction &phi = *F.x[2];
      FunctionCoefficient c([](const Vector &x) { return 0.5 - x(0) + 0.1*x(1); });
      phi.ProjectCoefficient(c);
      for (int i = 0; i < phi.Size(); i++) { phi(i) += 0.01*rnd(); }
   }

   VectorFunctionCoefficient force(dim, Force), sol_u(dim, SolU);
   FunctionCoefficient sol_phi(SolPhi);
   const double dt = 0.01, kdc0 = 1.0, kdc1 = 0.1;

   RBVMS::RBVMSIntegrator nw(force);
   RBVMS_ORIG::RBVMSIntegrator og(force);
   nw.SetTimeStep(dt); og.SetTimeStep(dt);
   nw.SetKDCParams(kdc0, kdc1); og.SetKDCParams(kdc0, kdc1);
   RBVMS::RBVMSIntegrator ex(force);
   ex.SetTimeStep(dt); ex.SetKDCParams(kdc0, kdc1);
   ex.SetJacobianType(1); ex.SetLegacyForce(false);

   RBVMS::WeakBCIntegrator bnw(sol_u, sol_phi);
   RBVMS_ORIG::WeakBCIntegrator bog(sol_u, sol_phi);
   bnw.SetTimeStep(dt); bog.SetTimeStep(dt);
   bnw.SetWBCParams(12.0, 100.0); bog.SetWBCParams(12.0, 100.0);
   RBVMS::WeakBCIntegrator bex(sol_u, sol_phi);
   bex.SetTimeStep(dt); bex.SetWBCParams(12.0, 100.0); bex.SetJacobianType(1);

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

   auto assemble_block = [](const Array2D<DenseMatrix*> &m, DenseMatrix &A)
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
   };
   auto concat = [](const Array<Vector*> &v, Vector &out)
   {
      int n = 0;
      for (int s = 0; s < 3; s++) { n += v[s]->Size(); }
      out.SetSize(n);
      int o = 0;
      for (int s = 0; s < 3; s++)
      {
         for (int i = 0; i < v[s]->Size(); i++) { out(o++) = (*v[s])(i); }
      }
   };

   Array<const FiniteElement*> fe(3);
   DenseMatrix A, B;
   Vector va, vb;
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      for (int s = 0; s < 3; s++) { fe[s] = F.fes[s]->GetFE(e); }
      ElementData(F, e, xs, ks);
      ElementTransformation *T = mesh.GetElementTransformation(e);

      og.AssembleElementVector(fe, *T, cx, ck, ra);
      nw.AssembleElementVector(fe, *T, cx, ck, rb);
      for (int s = 0; s < 3; s++) { max_res = fmax(max_res, RelDiff(*ra[s], *rb[s])); }

      og.AssembleElementGrad(fe, *T, cx, ck, ma);
      nw.AssembleElementGrad(fe, *T, cx, ck, mb);
      assemble_block(ma, A); assemble_block(mb, B);
      max_jac = fmax(max_jac, RelDiff(A, B));

      // C: exact element Jacobian against finite differences (a few elements)
      if (e % 7 == 0)
      {
         ex.AssembleElementGrad(fe, *T, cx, ck, mb);
         assemble_block(mb, B);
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
            ex.AssembleElementVector(fe, *T, cx2, ck2, rb);
            concat(rb, sgn ? rm : rp);
         }
         for (int i = 0; i < fdv.Size(); i++) { fdv(i) = (rp(i) - rm(i))/(2*h); }
         max_fd = fmax(max_fd, RelDiff(jd, fdv));
      }
   }

   // Boundary faces
   for (int be = 0; be < mesh.GetNBE(); be++)
   {
      FaceElementTransformations *T = mesh.GetBdrFaceTransformations(be);
      if (!T) { continue; }
      const int e = T->Elem1No;
      for (int s = 0; s < 3; s++) { fe[s] = F.fes[s]->GetFE(e); }
      ElementData(F, e, xs, ks);
      // Make some faces inflow faces
      if (be % 2) { for (int i = 0; i < xs[0]->Size(); i++) { (*xs[0])(i) *= -1.0; } }

      bog.AssembleFaceVector(fe, fe, *T, cx, ck, ra);
      bnw.AssembleFaceVector(fe, fe, *T, cx, ck, rb);
      for (int s = 0; s < 3; s++)
      {
         if (ra[s]->Normlinf() > 0.0) { max_bres = fmax(max_bres, RelDiff(*ra[s], *rb[s])); }
      }
      bog.AssembleFaceGrad(fe, fe, *T, cx, ck, ma);
      bnw.AssembleFaceGrad(fe, fe, *T, cx, ck, mb);
      assemble_block(ma, A); assemble_block(mb, B);
      max_bjac = fmax(max_bjac, RelDiff(A, B));

      if (be % 3 == 0)
      {
         bex.AssembleFaceGrad(fe, fe, *T, cx, ck, mb);
         assemble_block(mb, B);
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
            bex.AssembleFaceVector(fe, fe, *T, cx2, ck2, rb);
            concat(rb, sgn ? rm : rp);
         }
         for (int i = 0; i < fdv.Size(); i++) { fdv(i) = (rp(i) - rm(i))/(2*h); }
         max_fd = fmax(max_fd, RelDiff(jd, fdv));
      }
   }

   for (int s = 0; s < 3; s++) { delete F.x[s]; delete F.k[s]; delete F.fes[s]; }
   delete fec;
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
      for (double r : {-1.5, -0.6, 0.0, 0.4, 0.95, 2.0})
      {
         for (int rep = 0; rep < 5; rep++)
         {
            PointwiseInterior(dim, r);
            PointwiseBoundary(dim, r, true);
            PointwiseBoundary(dim, r, false);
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
      {"inline-quad.mesh", 1, 1}, {"inline-quad.mesh", 1, 2},
      {"star.mesh", 0, 2}, {"inline-hex.mesh", 0, 1},
      {"square-nurbs.mesh", 2, 1}, {"square-nurbs.mesh", 1, 2},
      {"disc-nurbs.mesh", 1, 2}, {"cube-nurbs.mesh", 0, 2}
   };
   for (const Case &c : cases)
   {
      std::string file = std::string(data_dir) + "/" + c.mesh;
      double mr = 0, mj = 0, mbr = 0, mbj = 0, mfd = 0;
      ElementTests(file.c_str(), c.ref, c.order, mr, mj, mbr, mbj, mfd);
      printf("B/C. %-18s ref %d order %d: vs original: residual %.2e, "
             "Jacobian %.2e, bdr residual %.2e, bdr Jacobian %.2e; "
             "exact Jacobian vs FD %.2e\n", c.mesh, c.ref, c.order, mr, mj,
             mbr, mbj, mfd);
      check_small("element residual vs original", mr, 1e-12);
      check_small("element Jacobian vs original", mj, 1e-12);
      check_small("boundary residual vs original", mbr, 1e-12);
      check_small("boundary Jacobian vs original", mbj, 1e-12);
      check_small("exact element Jacobian vs FD", mfd, 1e-5);
   }

   printf("%d checks, %d failures\n", checks, failures);
   return failures ? 1 : 0;
}
