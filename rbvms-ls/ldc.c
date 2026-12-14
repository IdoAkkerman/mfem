//--------------------------------------------------------------
// Solution function for the lid driven cavity on the unit square
//
// The initial condition (time < 0) is fluid at rest. For time >= 0
// sol_u gives the boundary velocity: 1 in x-direction on the lid
// (y = 1), zero on the other walls.
//
// The level set is a plane, so that the redistancing is trivial;
// use equal densities and viscosities for a single fluid.
//
// To compile run, for example:
// gcc -shared -o ldc.so -fPIC ldc.c
//--------------------------------------------------------------

#include <math.h>

void sol_u(double *coord, int dim, double time, double *u, int vdim)
{
   u[0] = (time >= 0.0 && coord[1] > 1.0 - 1e-8) ? 1.0 : 0.0;
   u[1] = 0.0;
}

double sol_p(double *coord, int dim, double time)
{
   return 0.0;
}

double sol_phi(double *coord, int dim, double time)
{
   return 0.5 - coord[1];
}

void force(double *coord, int dim, double time, double *force, int vdim)
{
   force[0] = 0.0;
   force[1] = 0.0;
}
