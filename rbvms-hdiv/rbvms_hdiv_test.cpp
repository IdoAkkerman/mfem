// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------
//
// Tests of rbvms-hdiv:
//  1. the pointwise tangents of qf_rbvms_hdiv.h (interior and weak boundary
//     condition) against central finite differences of the pointwise
//     residuals, at random states;
//  2. the element Jacobians of RBVMSIntegrator and WeakBCIntegrator against
//     central finite differences of their residual vectors, on square, curved
//     polynomial and rational NURBS meshes in 2D and on a 3D NURBS mesh.
//
// Usage: rbvms_hdiv_test [-dd <data dir>]. Returns 0 if all checks pass.

#include "mfem.hpp"
#include "integrator.hpp"
#include "mesh_util.hpp"
#include <iostream>
#include <random>

using namespace std;
using namespace mfem;
using namespace rbvms_hdiv;

namespace
{

int n_checks = 0, n_fail = 0;

void Check(bool ok, const std::string &what, double err)
{
   n_checks++;
   if (!ok)
   {
      n_fail++;
      cout << "FAIL: " << what << " error " << err << endl;
   }
}

std::mt19937 gen(12345);
double Rand(double a = -1.0, double b = 1.0)
{
   std::uniform_real_distribution<double> d(a, b);
   return d(gen);
}

HdivParams RandomParams(int dim, int hess, int form)
{
   HdivParams prm;
   prm.dt = Rand(0.01, 0.5);
   prm.rho = Rand(0.5, 2.0);
   prm.mu = Rand(0.01, 0.5);
   prm.Cd = 24.0; prm.Ct = 1.0; prm.Cb = 8.0;
   prm.dim = dim; prm.hess = hess; prm.form = form; prm.pad = 0;
   return prm;
}

// Metric G = A^T A for a random A close to the identity
void RandomMetric(int dim, double G[HDIV_MAX_DIM][HDIV_MAX_DIM])
{
   double A[3][3];
   for (int i = 0; i < dim; i++)
      for (int j = 0; j < dim; j++) { A[i][j] = (i == j ? 2.0 : 0.0) + 0.3*Rand(); }
   for (int i = 0; i < dim; i++)
      for (int j = 0; j < dim; j++)
      {
         G[i][j] = 0.0;
         for (int k = 0; k < dim; k++) { G[i][j] += A[k][i]*A[k][j]; }
      }
}

// Flatten the residual
void Flatten(int dim, const HdivResidual &r, vector<double> &v)
{
   v.clear();
   for (int i = 0; i < dim; i++) { v.push_back(r.rv[i]); }
   for (int i = 0; i < dim; i++)
      for (int j = 0; j < dim; j++) { v.push_back(r.rg[i][j]); }
   v.push_back(r.qv);
}

// State moved by eps along the rate direction d (the state moves with dt*d)
HdivPoint Move(const HdivParams &prm, const HdivPoint &s,
               const HdivDirection &d, double eps)
{
   const int dim = prm.dim, nh = (dim*(dim+1))/2;
   HdivPoint m = s;
   for (int i = 0; i < dim; i++)
   {
      m.u[i] += eps*prm.dt*d.k[i];
      m.k[i] += eps*d.k[i];
      m.gp[i] += eps*prm.dt*d.gkp[i];
      for (int j = 0; j < dim; j++) { m.gu[i][j] += eps*prm.dt*d.gk[i][j]; }
      for (int h = 0; h < nh; h++) { m.hu[i][h] += eps*prm.dt*d.hk[i][h]; }
   }
   m.p += eps*prm.dt*d.kp;
   return m;
}

void TestPointwise()
{
   for (int dim = 2; dim <= 3; dim++)
      for (int hess = 0; hess <= 1; hess++)
         for (int form = 0; form <= 1; form++)
            for (int trial = 0; trial < 20; trial++)
            {
               const int nh = (dim*(dim+1))/2;
               HdivParams prm = RandomParams(dim, hess, form);
               double G[HDIV_MAX_DIM][HDIV_MAX_DIM], f[HDIV_MAX_DIM];
               RandomMetric(dim, G);
               HdivPoint s;
               HdivDirection d;
               for (int i = 0; i < dim; i++)
               {
                  f[i] = Rand();
                  s.u[i] = Rand(); s.k[i] = Rand(); s.gp[i] = Rand();
                  d.k[i] = Rand(); d.gkp[i] = Rand();
                  for (int j = 0; j < dim; j++)
                  {
                     s.gu[i][j] = Rand(); d.gk[i][j] = Rand();
                  }
                  for (int h = 0; h < nh; h++)
                  {
                     s.hu[i][h] = Rand(); d.hk[i][h] = Rand();
                  }
               }
               s.p = Rand(); d.kp = Rand();

               HdivResidual dr, rp, rm;
               double cfl2;
               hdiv_jvp(&prm, G, f, s, d, dr);
               const double eps = 1e-6;
               hdiv_residual(&prm, G, f, Move(prm, s, d, eps), rp, cfl2);
               hdiv_residual(&prm, G, f, Move(prm, s, d, -eps), rm, cfl2);
               vector<double> vj, vp, vm;
               Flatten(dim, dr, vj); Flatten(dim, rp, vp); Flatten(dim, rm, vm);
               double err = 0.0, nrm = 0.0;
               for (size_t i = 0; i < vj.size(); i++)
               {
                  const double fd = (vp[i] - vm[i])/(2*eps);
                  err = std::max(err, std::abs(vj[i] - fd));
                  nrm = std::max(nrm, std::abs(fd));
               }
               Check(err <= 1e-7*std::max(nrm, 1.0),
                     "pointwise tangent dim " + to_string(dim) + " hess " +
                     to_string(hess) + " form " + to_string(form), err/nrm);
            }
   cout << "pointwise interior tangent: done" << endl;

   for (int dim = 2; dim <= 3; dim++)
      for (int trial = 0; trial < 40; trial++)
      {
         HdivParams prm = RandomParams(dim, 0, 0);
         double u[3], gu[3][3], ug[3], n[3], dk[3], dgk[3][3];
         double rv[3], rg[3][3], drv[3], drg[3][3];
         double nn = 0.0;
         for (int i = 0; i < dim; i++) { n[i] = Rand(); nn += n[i]*n[i]; }
         for (int i = 0; i < dim; i++) { n[i] /= sqrt(nn); }
         double un;
         do
         {
            un = 0.0;
            for (int i = 0; i < dim; i++) { u[i] = Rand(); un += u[i]*n[i]; }
         }
         while (std::abs(un) < 0.1);
         for (int i = 0; i < dim; i++)
         {
            ug[i] = Rand(); dk[i] = Rand();
            for (int j = 0; j < dim; j++) { gu[i][j] = Rand(); dgk[i][j] = Rand(); }
         }
         const double hn = Rand(1.0, 10.0);
         hdiv_weakbc_jvp(&prm, hn, u, gu, ug, n, dk, dgk, drv, drg);
         const double eps = 1e-6;
         double err = 0.0, nrm = 0.0;
         double up[3], um[3], gup[3][3], gum[3][3], rvp[3], rvm[3];
         double rgp[3][3], rgm[3][3];
         for (int i = 0; i < dim; i++)
         {
            up[i] = u[i] + eps*prm.dt*dk[i];
            um[i] = u[i] - eps*prm.dt*dk[i];
            for (int j = 0; j < dim; j++)
            {
               gup[i][j] = gu[i][j] + eps*prm.dt*dgk[i][j];
               gum[i][j] = gu[i][j] - eps*prm.dt*dgk[i][j];
            }
         }
         hdiv_weakbc_residual(&prm, hn, up, gup, ug, n, rvp, rgp);
         hdiv_weakbc_residual(&prm, hn, um, gum, ug, n, rvm, rgm);
         hdiv_weakbc_residual(&prm, hn, u, gu, ug, n, rv, rg);
         for (int i = 0; i < dim; i++)
         {
            double fd = (rvp[i] - rvm[i])/(2*eps);
            err = std::max(err, std::abs(drv[i] - fd));
            nrm = std::max(nrm, std::abs(fd));
            for (int j = 0; j < dim; j++)
            {
               fd = (rgp[i][j] - rgm[i][j])/(2*eps);
               err = std::max(err, std::abs(drg[i][j] - fd));
               nrm = std::max(nrm, std::abs(fd));
            }
         }
         Check(err <= 1e-7*std::max(nrm, 1.0),
               "pointwise weak BC tangent dim " + to_string(dim), err/nrm);
      }
   cout << "pointwise weak BC tangent: done" << endl;
}

// Element Jacobians vs finite differences of the element residuals
void TestElements(const string &name, Mesh &mesh, int order, bool hess,
                  int form)
{
   const int dim = mesh.Dimension();
   NURBSFECollection p_fec(order);
   NURBS_HDivFECollection u_fec(order, dim);
   FiniteElementSpace p_space(&mesh, new NURBSExtension(mesh.NURBSExt(), order),
                              &p_fec);
   FiniteElementSpace u_space(&mesh, p_space.StealNURBSext(), &u_fec);

   HdivParams prm = RandomParams(dim, hess, form);
   VectorFunctionCoefficient force(dim, [](const Vector &x, Vector &f)
   { for (int i = 0; i < f.Size(); i++) { f(i) = sin(1.0 + i + x(0)*x(1)); } });
   VectorFunctionCoefficient gbc(dim, [](const Vector &x, Vector &g)
   { for (int i = 0; i < g.Size(); i++) { g(i) = cos(2.0*i + x(0) - x(1)); } });
   RBVMSIntegrator integ(force, prm);
   WeakBCIntegrator wbc(gbc, prm);
   integ.SetTimeStep(prm.dt);
   wbc.SetTimeStep(prm.dt);

   double max_err = 0.0, max_err_b = 0.0;
   const int ne = std::min(mesh.GetNE(), 3);
   for (int e = 0; e < ne; e++)
   {
      Array<const FiniteElement *> el(2);
      el[0] = u_space.GetFE(e);
      el[1] = p_space.GetFE(e);
      ElementTransformation &T = *mesh.GetElementTransformation(e);
      const int nu = el[0]->GetDof(), np = el[1]->GetDof();
      Vector xu(nu), ku(nu), xp(np), kp(np);
      for (int i = 0; i < nu; i++) { xu(i) = Rand(); ku(i) = Rand(); }
      for (int i = 0; i < np; i++) { xp(i) = Rand(); kp(i) = Rand(); }
      Array<const Vector *> sol({&xu, &xp}), rate({&ku, &kp});
      Vector ru, rp;
      Array<Vector *> res({&ru, &rp});
      DenseMatrix m00, m01, m10, m11;
      Array2D<DenseMatrix *> mats(2, 2);
      mats(0,0) = &m00; mats(0,1) = &m01; mats(1,0) = &m10; mats(1,1) = &m11;
      integ.AssembleElementGrad(el, T, sol, rate, mats);

      // Directional FD: perturb the rate by eps*d, the state by dt*eps*d
      Vector du(nu), dp(np);
      for (int i = 0; i < nu; i++) { du(i) = Rand(); }
      for (int i = 0; i < np; i++) { dp(i) = Rand(); }
      const double eps = 1e-6;
      Vector rup, rpp, rum, rpm;
      for (int sgn = -1; sgn <= 1; sgn += 2)
      {
         Vector xu2(xu), ku2(ku), xp2(xp), kp2(kp);
         xu2.Add(sgn*eps*prm.dt, du); ku2.Add(sgn*eps, du);
         xp2.Add(sgn*eps*prm.dt, dp); kp2.Add(sgn*eps, dp);
         Array<const Vector *> s2({&xu2, &xp2}), r2({&ku2, &kp2});
         Array<Vector *> o2({sgn > 0 ? &rup : &rum, sgn > 0 ? &rpp : &rpm});
         integ.AssembleElementVector(el, T, s2, r2, o2);
      }
      Vector ju(nu), jp(np);
      m00.Mult(du, ju); m01.AddMult(dp, ju);
      m10.Mult(du, jp); m11.AddMult(dp, jp);
      double err = 0.0, nrm = 0.0;
      for (int i = 0; i < nu; i++)
      {
         const double fd = (rup(i) - rum(i))/(2*eps);
         err = std::max(err, std::abs(ju(i) - fd));
         nrm = std::max(nrm, std::abs(fd));
      }
      for (int i = 0; i < np; i++)
      {
         const double fd = (rpp(i) - rpm(i))/(2*eps);
         err = std::max(err, std::abs(jp(i) - fd));
         nrm = std::max(nrm, std::abs(fd));
      }
      max_err = std::max(max_err, err/nrm);
   }

   // Boundary faces
   for (int be = 0; be < std::min(mesh.GetNBE(), 3); be++)
   {
      FaceElementTransformations *Tr = mesh.GetBdrFaceTransformations(be);
      const int e = Tr->Elem1No;
      Array<const FiniteElement *> el(2);
      el[0] = u_space.GetFE(e);
      el[1] = p_space.GetFE(e);
      const int nu = el[0]->GetDof(), np = el[1]->GetDof();
      Vector xu(nu), ku(nu), xp(np), kp(np), du(nu);
      for (int i = 0; i < nu; i++) { xu(i) = Rand(); ku(i) = Rand(); du(i) = Rand(); }
      for (int i = 0; i < np; i++) { xp(i) = Rand(); kp(i) = Rand(); }
      Array<const Vector *> sol({&xu, &xp}), rate({&ku, &kp});
      DenseMatrix m00, m01, m10, m11;
      Array2D<DenseMatrix *> mats(2, 2);
      mats(0,0) = &m00; mats(0,1) = &m01; mats(1,0) = &m10; mats(1,1) = &m11;
      wbc.AssembleFaceGrad(el, el, *Tr, sol, rate, mats);
      const double eps = 1e-6;
      Vector rup, rum, rpd;
      for (int sgn = -1; sgn <= 1; sgn += 2)
      {
         Vector xu2(xu);
         xu2.Add(sgn*eps*prm.dt, du);
         Array<const Vector *> s2({&xu2, &xp});
         Array<Vector *> o2({sgn > 0 ? &rup : &rum, &rpd});
         wbc.AssembleFaceVector(el, el, *Tr, s2, rate, o2);
      }
      Vector ju(nu);
      m00.Mult(du, ju);
      double err = 0.0, nrm = 0.0;
      for (int i = 0; i < nu; i++)
      {
         const double fd = (rup(i) - rum(i))/(2*eps);
         err = std::max(err, std::abs(ju(i) - fd));
         nrm = std::max(nrm, std::abs(fd));
      }
      max_err_b = std::max(max_err_b, err/std::max(nrm, 1e-300));
   }

   cout << "element Jacobian " << name << " order " << order << " hess "
        << hess << " form " << form << ": interior " << max_err
        << ", weak BC " << max_err_b << endl;
   Check(max_err < 1e-6, "element Jacobian " + name, max_err);
   Check(max_err_b < 1e-6, "weak BC Jacobian " + name, max_err_b);
}

} // anonymous namespace

int main(int argc, char *argv[])
{
   const char *data_dir = "../data";
   OptionsParser args(argc, argv);
   args.AddOption(&data_dir, "-dd", "--data-dir", "MFEM data directory.");
   args.Parse();
   if (!args.Good()) { args.PrintUsage(cout); return 1; }
   const string dd(data_dir);

   TestPointwise();

   {
      Mesh mesh((dd + "/square-nurbs.mesh").c_str(), 1, 1);
      mesh.UniformRefinement();
      for (int form = 0; form <= 1; form++)
      {
         TestElements("square", mesh, 1, true, form);
      }
      TestElements("square", mesh, 2, true, 0);
   }
   {
      Mesh mesh((dd + "/square-nurbs.mesh").c_str(), 1, 1);
      DistortNURBSMesh(mesh, 0.15);
      mesh.UniformRefinement();
      TestElements("square-distorted", mesh, 2, true, 0);
      TestElements("square-distorted", mesh, 2, false, 1);
   }
   {
      Mesh mesh((dd + "/pipe-nurbs-2d.mesh").c_str(), 1, 1);
      mesh.UniformRefinement();
      TestElements("pipe-nurbs-2d (rational)", mesh, 2, true, 0);
   }
   {
      Mesh mesh((dd + "/cube-nurbs.mesh").c_str(), 1, 1);
      TestElements("cube-nurbs", mesh, 1, true, 0);
   }

   cout << n_checks - n_fail << " of " << n_checks << " checks passed" << endl;
   return n_fail ? 1 : 0;
}
