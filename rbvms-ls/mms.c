//--------------------------------------------------------------
// Manufactured Stokes solution on the unit square, as problem 3
// of miniapps/nurbs/nurbs_stokes.cpp: a divergence-free velocity
// that vanishes on the boundary, zero pressure, viscosity 1.
// The fluid starts at rest and converges to the steady solution.
//
// The force is a body force per unit mass and is multiplied by the
// density in the solver, so it is divided here by RHO. Run with
// -rho0 RHO -rho1 RHO -mu0 1 -mu1 1: for small RHO the convection
// is negligible and the steady state is the Stokes solution.
//
// To compile run, for example:
// gcc -shared -o mms.so -fPIC mms.c
//--------------------------------------------------------------

#include <math.h>

#define RHO 1e-3

void sol_u(double *coord, int dim, double time, double *u, int vdim)
{
   // Start from rest (initial condition at time < 0)
   if (time < 0.0)
   {
      u[0] = 0.0;
      u[1] = 0.0;
      return;
   }
   double x = coord[0], y = coord[1];
   double s = sin(M_PI*x)*sin(M_PI*y);
   u[0] = sin(M_PI*x)*cos(M_PI*y)*s;
   u[1] = -cos(M_PI*x)*sin(M_PI*y)*s;
}

double sol_p(double *coord, int dim, double time)
{
   return 0.0;
}

double sol_phi(double *coord, int dim, double time)
{
   return 0.5 - coord[1];
}

void force(double *coord, int dim, double time, double *f, int vdim)
{
   double x = coord[0], y = coord[1];
   double sx = sin(M_PI*x), cx = cos(M_PI*x);
   double sy = sin(M_PI*y), cy = cos(M_PI*y);
   double pi2 = M_PI*M_PI;
   f[0] = 2*pi2*(sx*sx - cx*cx)*sy*cy + 4*pi2*sx*sx*sy*cy;
   f[1] = -2*pi2*(sy*sy - cy*cy)*sx*cx - 4*pi2*sx*sy*sy*cx;
   f[0] /= RHO;
   f[1] /= RHO;
}
