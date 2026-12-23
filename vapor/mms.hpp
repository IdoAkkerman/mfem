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

/** @file mms.hpp
    Manufactured solution of Section 4.1 of the vapor paper (1D):
      rho   = 0.5 + 0.1 sin(pi t) cos(2 pi x)
      u     = sin(pi t) cos(2 pi x)
      theta = 0.85 + 0.1 sin(pi t) sin(4 pi x)
    and its forcing: the residuals of the strong form (88)-(90) with the
    constitutive relations (91)-(95), (98)-(103), 1D reduction of (92) with the
    3D bulk term (tau = mu (2 u_x - 2/3 u_x)).
    The forcing was generated with sympy (script: vapor/mms_gen.py). */

#ifndef VAPOR_MMS_HPP
#define VAPOR_MMS_HPP

#include <cmath>

namespace mfem
{
namespace vapor
{

inline double mms_rho(double x, double t)
{ return 0.5 + 0.1*sin(M_PI*t)*cos(2*M_PI*x); }
inline double mms_u(double x, double t)
{ return sin(M_PI*t)*cos(2*M_PI*x); }
inline double mms_theta(double x, double t)
{ return 0.85 + 0.1*sin(M_PI*t)*sin(4*M_PI*x); }
inline double mms_rho_x(double x, double t)
{ return -0.2*M_PI*sin(M_PI*t)*sin(2*M_PI*x); }
inline double mms_u_x(double x, double t)
{ return -2*M_PI*sin(M_PI*t)*sin(2*M_PI*x); }
inline double mms_theta_x(double x, double t)
{ return 0.4*M_PI*sin(M_PI*t)*cos(4*M_PI*x); }

/// Forcing f[0] (mass), f[1] (momentum), f[2] (energy) at (x, t).
inline void mms_forcing(double x, double t, double mu0, double We,
                        double kappa, double gamma, double *f)
{
   const double x0 = M_PI*t;
   const double x1 = cos(x0);
   const double x2 = M_PI*x;
   const double x3 = 2*x2;
   const double x4 = cos(x3);
   const double x5 = x1*x4;
   const double x6 = 2*x4;
   const double x7 = sin(x3);
   const double x8 = sin(x0);
   const double x9 = pow(x8, 2);
   const double x10 = x7*x9;
   const double x11 = 2*x8;
   const double x12 = x4*x8;
   const double x13 = x12 + 5;
   const double x14 = x13*x7;
   const double x15 = pow(x4, 2);
   const double x16 = 135*x15;
   const double x17 = pow(x8, 3);
   const double x18 = 270*x15;
   const double x19 = 54*x14;
   const double x20 = 1.0/We;
   const double x21 = pow(M_PI, 2)*x20;
   const double x22 = 108*x21;
   const double x23 = x4*x9;
   const double x24 = x14*x23;
   const double x25 = 4*x2;
   const double x26 = cos(x25);
   const double x27 = x12 - 5;
   const double x28 = 1.0/x27;
   const double x29 = x13*x28;
   const double x30 = 160*x26*x29;
   const double x31 = sin(x25);
   const double x32 = x11*x31 + 17;
   const double x33 = 40*x32;
   const double x34 = x28*x33*x7;
   const double x35 = x14*x33/pow(x27, 2);
   const double x36 = pow(x7, 2);
   const double x37 = x36*x8;
   const double x38 = x1*x13;
   const double x39 = 3*M_PI*x20;
   const double x40 = 1.0/(gamma - 1);
   const double x41 = x40*log((1.0/20.0)*x32);
   const double x42 = log(-x29);
   const double x43 = -x41 + x42;
   const double x44 = 8*x31;
   const double x45 = 4*x32;
   const double x46 = x40/x32;
   const double x47 = 1.0/x13;
   const double x48 = x47*(x29 - 1);
   const double x49 = x4*x48;
   const double x50 = 27*x12 - x40*x45 + x41*x45 + 135;
   const double x51 = -x42*x45 + x50;
   const double x52 = x13*x43;
   const double x53 = 1.0/(5 - x12);
   const double x54 = x13*x53;
   const double x55 = 16*x26;
   const double x56 = x45*x7;
   f[0] = (1.0/10.0)*M_PI*(-x10*x6 - x11*x14 + x5);
   f[1] = (1.0/1350.0)*M_PI*(7200*M_PI*mu0*x12 + x1*x16*x8 + 135*x13*x5 - x14*x22*x8 - x17*x18*x7 + x19*x8 - 540*x24 - x30*x8 + x34*x8 - x35*x8);
   f[2] = (1.0/2700.0)*M_PI*(4320*M_PI*kappa*x31*x8 + x1*x22*x37 + 135*x1*pow(x4, 3)*x9 - 36*M_PI*x10*(400*mu0*x7 + x39*(x13*x6 + x37)) + x11*x7*(27*pow(x13, 2) - x13*x16*x9 + x13*(-x45*log(x54) + x50) - 54*x21*x36*x9 + x29*x33 + x45*x52) - 216*x17*x21*pow(x7, 3) + x18*x38*x8 + 432*x21*x24 + 72*M_PI*x23*(200*mu0*x4 - x14*x39) - x38*x43*x44 + x38*x45*(2*x31*x46 + x49) - x38*(27*x4 + x41*x44 - x42*x44 + x45*x49) - x43*x45*x5 - x5*x51 + x6*x9*(-x10*x16 - 270*x12*x14 + x12*x22*x7 + x13*x45*(4*x26*x46 - x27*x47*x53*x7*(x54 + 1)) + x13*(-x41*x55 + x42*x55 + x48*x56 + 27*x7) + x19 - x30 + x34 - x35 + x43*x56 + x51*x7 - x52*x55));

}

} // namespace vapor
} // namespace mfem

#endif
