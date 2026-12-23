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

/** @file cases.hpp
    Test cases of [S] and [H] (PLAN.md section 7): meshes, initial data,
    boundary conditions and gas parameters. Primitive data are given as
    q = (rho, u1, u2, T, p). */

#ifndef SHAKIB_CASES_HPP
#define SHAKIB_CASES_HPP

#include "mfem.hpp"
#include "qf_shakib.h"
#include "integrator.hpp"
#include <functional>
#include <string>
#include <vector>
#include <cmath>

namespace shakib
{

using namespace mfem;

typedef std::function<void(const Vector &x, double t, double q[5])> PrimFun;

/// Boundary condition of one boundary attribute.
struct BCSpec
{
   int attr;          ///< boundary attribute
   int mask = 0;      ///< prescribed quantities (BC_* bits), essential
   int prio = 0;      ///< priority at shared nodes (higher wins)
   PrimFun g;         ///< prescribed values
   ShkBdrData nat = {0, 0, 0, 0, 0.0}; ///< natural data of the boundary integral
   bool wall = false; ///< reaction (consistent flux) wanted on this attribute
};

struct Case
{
   std::string name;
   std::function<Mesh*()> mesh;
   PrimFun ic;                    ///< initial data
   PrimFun exact;                 ///< exact solution (if known) or empty
   std::vector<BCSpec> bcs;
   int all_mask = 0;              ///< constraint on all nodes (S2: u2 = 0)
   PrimFun all_g;
   // gas
   double gamma = 1.4, cv = 716.5, Pr = 0.72;
   int mu_law = SHK_MU_CONST;
   double mu0 = 0.0, suth_S = 0.0;
   bool steady = true;
   double tfinal = 0.0;
   // reference quantities for C_f etc.
   double rho_inf = 1.0, u_inf = 1.0, p_inf = 0.0;
};

/// q from (rho, u1, u2, p) with the gas constant R
inline void prim_rup(double R, double rho, double u1, double u2, double p,
                     double q[5])
{
   q[0] = rho; q[1] = u1; q[2] = u2; q[3] = p/(rho*R); q[4] = p;
}

inline PrimFun const_state(double R, double rho, double u1, double u2, double p)
{
   return [ = ](const Vector &, double, double q[5]) { prim_rup(R, rho, u1, u2, p, q); };
}

inline Mesh *cartesian(int nx, int ny, double x0, double x1, double y0, double y1)
{
   Mesh *m = new Mesh(Mesh::MakeCartesian2D(nx, ny, Element::QUADRILATERAL,
                                            false, x1 - x0, y1 - y0, false));
   // attributes: 1 bottom, 2 right, 3 top, 4 left
   for (int i = 0; i < m->GetNV(); i++)
   {
      double *v = m->GetVertex(i);
      v[0] += x0; v[1] += y0;
   }
   return m;
}

inline Case make_case(const std::string &name)
{
   Case c;
   c.name = name;
   const double deg = M_PI/180.0;
   if (name == "S2" || name == "H2")
   {
      // 1D steady shock M = 2, [S] 3.5.1 (3.76)-(3.77), [H] 5.2
      const bool H = (name == "H2");
      if (H) { c.cv = 0.17857/0.61941e-3/0.4; } // R from T = 0.61941e-3
      const double R = (c.gamma - 1.0)*c.cv;
      const double L = H ? 2.1 : 19.5, hh = H ? 0.1 : 0.5;
      const int nx = H ? 21 : 39;
      c.mesh = [ = ]() { return cartesian(nx, 1, -L, L, -hh, hh); };
      PrimFun left = const_state(R, 1.0, 1.0, 0.0, 0.17857);
      PrimFun right = const_state(R, 2.66667, 0.375, 0.0, 0.80357);
      c.ic = [ = ](const Vector &x, double t, double q[5])
      { if (x[0] < 0.0) { left(x, t, q); } else { right(x, t, q); } };
      BCSpec in; in.attr = 4; in.prio = 2; in.g = left;
      BCSpec out; out.attr = 2; out.prio = 2; out.g = right;
      if (H)
      {
         in.mask = BC_RHO | BC_U1 | BC_U2 | BC_T;
         out.mask = BC_T;   // [H] 5.2: outflow T
      }
      else
      {
         in.mask = out.mask = BC_RHO | BC_U1 | BC_U2 | BC_T;
      }
      c.bcs = { in, out };
      c.all_mask = BC_U2;      // vertical velocity zero everywhere
      c.all_g = left;
      c.rho_inf = 1.0; c.u_inf = 1.0; c.p_inf = 0.17857;
   }
   else if (name == "S3" || name == "H3")
   {
      // Oblique shock M = 2, wedge 10 deg, [S] 3.5.2, [H] 5.3
      if (name == "H3") { c.cv = 0.17857/6.194e-4/0.4; }
      const double R = (c.gamma - 1.0)*c.cv;
      c.mesh = [ = ]()
      {
         Mesh *m = cartesian(20, 20, 0.0, 1.0, 0.0, 1.0);
         for (int i = 0; i < m->GetNV(); i++)
         {
            double *v = m->GetVertex(i);
            if (fabs(v[0]) < 1e-12 && fabs(v[1]) < 1e-12) { v[1] = 0.025; }
         }
         return m;
      };
      PrimFun inflow = const_state(R, 1.0, cos(10*deg), -sin(10*deg), 0.17857);
      c.ic = inflow;
      BCSpec l; l.attr = 4; l.prio = 2; l.g = inflow;
      l.mask = BC_RHO | BC_U1 | BC_U2 | BC_T;
      BCSpec t = l; t.attr = 3;
      BCSpec w; w.attr = 1; w.prio = 1; w.mask = BC_U2;
      w.g = const_state(R, 1.0, 1.0, 0.0, 0.17857); // only u2 = 0 is used
      BCSpec o; o.attr = 2;
      c.bcs = { l, t, w, o };
      c.p_inf = 0.17857;
   }
   else if (name == "S4")
   {
      // Shock reflection M = 2.9, [S] 3.5.3 (3.80)-(3.82)
      const double R = (c.gamma - 1.0)*c.cv;
      c.mesh = [ = ]() { return cartesian(60, 20, 0.0, 4.1, 0.0, 1.0); };
      PrimFun r1 = const_state(R, 1.0, 2.9, 0.0, 0.71429);
      PrimFun r2 = const_state(R, 1.7, 2.61934, -0.50632, 1.52819);
      c.ic = r1;
      BCSpec l; l.attr = 4; l.prio = 2; l.g = r1;
      l.mask = BC_RHO | BC_U1 | BC_U2 | BC_T;
      BCSpec t = l; t.attr = 3; t.prio = 1; t.g = r2;
      BCSpec w; w.attr = 1; w.prio = 1; w.mask = BC_U2; w.g = r1;
      BCSpec o; o.attr = 2;
      c.bcs = { l, t, w, o };
      c.p_inf = 0.71429;
   }
   else if (name == "S6")
   {
      // 1D acoustic wave, [S] 4.3.2, IC (4.54)-(4.55) with Q6:
      // p = rho0 c0^2 (1/gamma + S)
      const double R = (c.gamma - 1.0)*c.cv, lam = 1.0;
      const double g = c.gamma;
      c.mesh = [ = ]() { return cartesian(400, 1, -lam, 3*lam, 0.0, 0.01); };
      auto Sf = [ = ](double x)
      { return (x >= 0.0 && x <= lam) ? 1e-3*(1.0 - cos(2*M_PI*x/lam)) : 0.0; };
      c.ic = [ = ](const Vector &x, double, double q[5])
      {
         double s = Sf(x[0]);
         prim_rup(R, 1.0 + s, s, 0.0, 1.0/g + s, q);
      };
      c.exact = [ = ](const Vector &x, double t, double q[5])
      {
         double s = Sf(x[0] - t);
         prim_rup(R, 1.0 + s, s, 0.0, 1.0/g + s, q);
      };
      PrimFun rest = const_state(R, 1.0, 0.0, 0.0, 1.0/g);
      BCSpec l; l.attr = 4; l.prio = 2; l.g = rest;
      l.mask = BC_RHO | BC_U1 | BC_U2 | BC_T;
      BCSpec r = l; r.attr = 2;
      c.bcs = { l, r };
      c.all_mask = BC_U2; c.all_g = rest;
      c.steady = false;
      c.tfinal = lam;
      c.p_inf = 1.0/g;
   }
   else if (name == "S5" || name == "H4")
   {
      // Flat plate (Carter), M = 3, Re = 1000, [S] 4.3.1, 5.2, 5.3.2; [H] 5.4.
      // Base mesh 14 x 8 (h = 0.1); -rs k gives 14*2^k x 8*2^k.
      // attributes: 1 plate (x > 0), 5 symmetry (x < 0), 2 outflow,
      // 3 top, 4 inflow
      const double R = (c.gamma - 1.0)*c.cv;
      c.mu_law = SHK_MU_SUTHERLAND; c.mu0 = 0.0906; c.suth_S = 0.0001406;
      const double Tinf = 2.769e-4, Tw = 7.754e-4, pinf = R*Tinf;
      c.mesh = [ = ]()
      {
         Mesh *m = cartesian(14, 8, -0.2, 1.2, 0.0, 0.8);
         for (int be = 0; be < m->GetNBE(); be++)
         {
            if (m->GetBdrAttribute(be) != 1) { continue; }
            Array<int> v;
            m->GetBdrElementVertices(be, v);
            double xc = 0.5*(m->GetVertex(v[0])[0] + m->GetVertex(v[1])[0]);
            if (xc < 0.0) { m->SetBdrAttribute(be, 5); }
         }
         m->SetAttributes();
         return m;
      };
      PrimFun inf = const_state(R, 1.0, 1.0, 0.0, pinf);
      c.ic = inf;
      BCSpec in; in.attr = 4; in.prio = 3; in.g = inf;
      in.mask = BC_RHO | BC_U1 | BC_U2 | BC_T;
      BCSpec top = in; top.attr = 3;
      BCSpec plate; plate.attr = 1; plate.prio = 2; plate.wall = true;
      plate.mask = BC_U1 | BC_U2 | BC_T;
      plate.g = [ = ](const Vector &, double, double q[5])
      { q[0] = 1.0; q[1] = 0.0; q[2] = 0.0; q[3] = Tw; q[4] = R*Tw; };
      BCSpec sym; sym.attr = 5; sym.prio = 1; sym.mask = BC_U2; sym.g = inf;
      sym.nat.no_shear = 1; sym.nat.no_heat = 1;
      BCSpec out; out.attr = 2;
      c.bcs = { in, top, plate, sym, out };
      c.rho_inf = 1.0; c.u_inf = 1.0; c.p_inf = pinf;
   }
   else if (name == "S7" || name == "H5")
   {
      // Compression corner M = 3, 10 deg, Re = 16800, [S] 6.1, [H] 5.5.
      // Sutherland coefficient 0.00539 (Q1). Mesh 104 x 39 rebuilt (R3):
      // x uniform on [x0, 1.8] (S: x0 = -0.2, H: -0.1), y geometric from the
      // wall with dy_min = 6.47e-4 over the height 0.575; past the corner
      // x = 1 the columns are sheared with the wall y_w = tan(10)(x - 1).
      // -rs k refines this mesh uniformly (no regrading).
      // attributes: 1 wall (x > 0), 5 symmetry (x < 0), 2 outflow, 3 top,
      // 4 inflow
      const bool H = (name == "H5");
      const double R = (c.gamma - 1.0)*c.cv;
      c.mu_law = SHK_MU_SUTHERLAND; c.mu0 = 0.00539; c.suth_S = 0.0001406;
      const double Tinf = 2.769e-4, Tw = 7.754e-4, pinf = R*Tinf;
      const double x0 = H ? -0.1 : -0.2, x1 = 1.8, Hy = 0.575, dy0 = 6.47e-4;
      const int nx = 104, ny = 39;
      // ratio r of the geometric y grading: dy0 (r^ny - 1)/(r - 1) = Hy
      double r = 1.1;
      for (int it = 0; it < 200; it++)
      {
         double f = dy0*(pow(r, ny) - 1.0)/(r - 1.0) - Hy;
         double df = dy0*(ny*pow(r, ny - 1)*(r - 1.0) - (pow(r, ny) - 1.0))
                     /((r - 1.0)*(r - 1.0));
         r -= f/df;
      }
      const double tn = tan(10.0*deg);
      c.mesh = [ = ]()
      {
         Mesh *m = cartesian(nx, ny, 0.0, 1.0, 0.0, 1.0);
         for (int i = 0; i < m->GetNV(); i++)
         {
            double *v = m->GetVertex(i);
            const int jx = (int) std::lround(v[0]*nx), jy = (int) std::lround(v[1]*ny);
            const double x = x0 + (x1 - x0)*jx/nx;
            const double eta = dy0*(pow(r, jy) - 1.0)/(r - 1.0);
            const double yw = (x > 1.0) ? tn*(x - 1.0) : 0.0;
            v[0] = x; v[1] = yw + eta;
         }
         for (int be = 0; be < m->GetNBE(); be++)
         {
            if (m->GetBdrAttribute(be) != 1) { continue; }
            Array<int> v;
            m->GetBdrElementVertices(be, v);
            double xc = 0.5*(m->GetVertex(v[0])[0] + m->GetVertex(v[1])[0]);
            if (xc < 0.0) { m->SetBdrAttribute(be, 5); }
         }
         m->SetAttributes();
         return m;
      };
      PrimFun inf = const_state(R, 1.0, 1.0, 0.0, pinf);
      c.ic = inf;
      BCSpec in; in.attr = 4; in.prio = 3; in.g = inf;
      in.mask = BC_RHO | BC_U1 | BC_U2 | BC_T;
      BCSpec top = in; top.attr = 3;
      BCSpec wall; wall.attr = 1; wall.prio = 2; wall.wall = true;
      wall.mask = BC_U1 | BC_U2 | BC_T;
      wall.g = [ = ](const Vector &, double, double q[5])
      { q[0] = 1.0; q[1] = 0.0; q[2] = 0.0; q[3] = Tw; q[4] = R*Tw; };
      BCSpec sym; sym.attr = 5; sym.prio = 1; sym.mask = BC_U2; sym.g = inf;
      sym.nat.no_shear = 1; sym.nat.no_heat = 1;
      BCSpec out; out.attr = 2;
      c.bcs = { in, top, wall, sym, out };
      c.rho_inf = 1.0; c.u_inf = 1.0; c.p_inf = pinf;
   }
   else if (name == "H1" || name == "H1b")
   {
      // Poiseuille, [H] 5.1, Fig. 2-3; reconstruction Q7 (see REPORT):
      // unit square, 4 x 5 elements, centreline y = 0 (tau_12 = 0, u2 = 0,
      // T = 0.25), wall y = 1 (u = 0, T = 0.25), inlet x = 0 (u1 = 1 - y^2,
      // u2 = 0, T = 0.25), exit x = 1 (p = 71.0). rho = 1, T = 0.25 and
      // p = 71.0 give R = 284 (M = 0.1003 for U = 1). H1: Re = 1e4 on the
      // channel width 2 (mu = 2e-4, exact dp = 4e-4); H1b: mu = 4e-4, which
      // gives the paper's "theoretical" dp = 71.0008 - 71.0000.
      const double T0 = 0.25, p0 = 71.0, R = p0/T0;
      c.cv = R/(c.gamma - 1.0);
      c.mu_law = SHK_MU_CONST;
      c.mu0 = (name == "H1") ? 2.0e-4 : 4.0e-4;
      const double mu = c.mu0;
      c.mesh = [ = ]() { return cartesian(4, 5, 0.0, 1.0, 0.0, 1.0); };
      // fully developed incompressible solution (exact up to O(M^2))
      PrimFun ex = [ = ](const Vector &x, double, double q[5])
      {
         q[4] = p0 + 2.0*mu*(1.0 - x[0]);
         q[1] = 1.0 - x[1]*x[1]; q[2] = 0.0; q[3] = T0; q[0] = q[4]/(R*T0);
      };
      c.ic = ex;
      BCSpec wall; wall.attr = 3; wall.prio = 3; wall.wall = true;
      wall.mask = BC_U1 | BC_U2 | BC_T; wall.g = ex;
      BCSpec in; in.attr = 4; in.prio = 2; in.mask = BC_U1 | BC_U2 | BC_T; in.g = ex;
      BCSpec sym; sym.attr = 1; sym.prio = 1; sym.mask = BC_U2 | BC_T; sym.g = ex;
      sym.nat.no_shear = 1;
      BCSpec out; out.attr = 2; out.prio = 1; out.mask = BC_P; out.g = ex; // merged with sym at the corner
      c.bcs = { wall, in, sym, out };
      c.rho_inf = p0/(R*T0); c.u_inf = 1.0; c.p_inf = p0;
   }
   else
   {
      MFEM_ABORT("unknown case " << name);
   }
   return c;
}

} // namespace shakib

#endif
