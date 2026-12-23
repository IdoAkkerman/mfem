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
//
// Case S1 of PLAN.md: the 1D advection-diffusion model problem of [S] 3.3.3,
// a u' - kappa u'' = 0 on (0,1), u(0) = 0, u(1) = 1, with the GLS method
// (3.50) and the tau's (3.51)-(3.59) of qf_shakib.h, on nested uniform meshes,
// linear and quadratic elements (quadratic: tau halved, [S] p. 158).
// Prints the L2 and H1-seminorm errors (Figs. 3.3.2-3.3.3) and the maximum
// nodal error (tau_opt with linear elements is nodally exact).
//
// Usage: shakib-s1 [-a 100] [-k 1] [-nmax 8192] [-o prefix]

#include "qf_shakib.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <string>

static double a = 100.0, kap = 1.0;

static double uex(double x)
{
   return expm1(a/kap*x)/expm1(a/kap);
}
static double duex(double x)
{
   return (a/kap)*exp(a/kap*(x - 1.0))/(-expm1(-a/kap));
}

// Lagrange basis on [0,1] (p = 1, 2): values, first and second derivatives
static void basis(int p, double xi, double *N, double *dN, double *d2N)
{
   if (p == 1)
   {
      N[0] = 1 - xi; N[1] = xi; dN[0] = -1; dN[1] = 1; d2N[0] = d2N[1] = 0;
      return;
   }
   N[0] = (1 - xi)*(1 - 2*xi); N[1] = 4*xi*(1 - xi); N[2] = xi*(2*xi - 1);
   dN[0] = 4*xi - 3; dN[1] = 4 - 8*xi; dN[2] = 4*xi - 1;
   d2N[0] = 4; d2N[1] = -8; d2N[2] = 4;
}

// Gauss-Legendre on [0,1], 6 points
static const double gx[6] = {0.033765242898424, 0.169395306766868, 0.380690406958402,
                             0.619309593041598, 0.830604693233132, 0.966234757101576
                            };
static const double gw[6] = {0.085662246189585, 0.180380786524069, 0.233956967286346,
                             0.233956967286346, 0.180380786524069, 0.085662246189585
                            };

// Solve the banded system (half bandwidth p) without pivoting
static void band_solve(int n, int p, std::vector<double> &A, std::vector<double> &b)
{
   const int w = 2*p + 1;
   auto at = [&](int i, int j) -> double& { return A[i*w + (j - i + p)]; };
   for (int k = 0; k < n; k++)
   {
      for (int i = k + 1; i <= std::min(n - 1, k + p); i++)
      {
         double f = at(i, k)/at(k, k);
         for (int j = k; j <= std::min(n - 1, k + p); j++) { at(i, j) -= f*at(k, j); }
         b[i] -= f*b[k];
      }
   }
   for (int i = n - 1; i >= 0; i--)
   {
      double s = b[i];
      for (int j = i + 1; j <= std::min(n - 1, i + p); j++) { s -= at(i, j)*b[j]; }
      b[i] = s/at(i, i);
   }
}

static void solve(int p, int ne, int tau_type, double &eL2, double &eH1, double &enod)
{
   const double h = 1.0/ne;
   const int n = p*ne + 1, w = 2*p + 1;
   std::vector<double> A(n*w, 0.0), b(n, 0.0);
   auto at = [&](int i, int j) -> double& { return A[i*w + (j - i + p)]; };
   double tau = shk_tau1d(tau_type, a, kap, h);
   if (p == 2) { tau *= 0.5; }
   double N[3], dN[3], d2N[3];
   for (int e = 0; e < ne; e++)
   {
      for (int q = 0; q < 6; q++)
      {
         basis(p, gx[q], N, dN, d2N);
         const double wq = gw[q]*h;
         for (int i = 0; i <= p; i++)
         {
            const double Ni = N[i], dNi = dN[i]/h, d2Ni = d2N[i]/(h*h);
            for (int j = 0; j <= p; j++)
            {
               const double Nj = N[j], dNj = dN[j]/h, d2Nj = d2N[j]/(h*h);
               double v = Ni*a*dNj + dNi*kap*dNj
                          + (a*dNi - kap*d2Ni)*tau*(a*dNj - kap*d2Nj);
               (void) Nj;
               at(p*e + i, p*e + j) += wq*v;
            }
         }
      }
   }
   // Dirichlet rows
   for (int j = 0; j < w; j++) { A[0*w + j] = 0.0; A[(n - 1)*w + j] = 0.0; }
   at(0, 0) = 1.0; b[0] = 0.0;
   at(n - 1, n - 1) = 1.0; b[n - 1] = 1.0;
   // eliminate the Dirichlet columns to keep the band LU stable
   for (int i = 1; i <= p; i++) { b[i] -= at(i, 0)*0.0; at(i, 0) = 0.0; }
   for (int i = n - 1 - p; i < n - 1; i++) { b[i] -= at(i, n - 1)*1.0; at(i, n - 1) = 0.0; }
   band_solve(n, p, A, b);
   eL2 = eH1 = enod = 0.0;
   for (int e = 0; e < ne; e++)
   {
      enod = std::max(enod, fabs(b[p*e] - uex(e*h)));
      for (int q = 0; q < 6; q++)
      {
         basis(p, gx[q], N, dN, d2N);
         double uh = 0, duh = 0;
         for (int i = 0; i <= p; i++) { uh += N[i]*b[p*e + i]; duh += dN[i]/h*b[p*e + i]; }
         const double x = (e + gx[q])*h;
         eL2 += gw[q]*h*pow(uh - uex(x), 2);
         eH1 += gw[q]*h*pow(duh - duex(x), 2);
      }
   }
   eL2 = sqrt(eL2); eH1 = sqrt(eH1);
}

int main(int argc, char *argv[])
{
   int nmax = 8192;
   std::string prefix = "S1";
   for (int i = 1; i < argc; i++)
   {
      if (!strcmp(argv[i], "-a")) { a = atof(argv[++i]); }
      else if (!strcmp(argv[i], "-k")) { kap = atof(argv[++i]); }
      else if (!strcmp(argv[i], "-nmax")) { nmax = atoi(argv[++i]); }
      else if (!strcmp(argv[i], "-o")) { prefix = argv[++i]; }
   }
   const char *names[5] = {"zero", "opt", "adv", "gen", "mod"};
   int fail = 0;
   for (int p = 1; p <= 2; p++)
   {
      std::string fn = prefix + (p == 1 ? "_linear.txt" : "_quadratic.txt");
      FILE *f = fopen(fn.c_str(), "w");
      fprintf(f, "# h alpha  L2(zero opt adv gen mod)  H1(zero opt adv gen mod)  nodal(opt)\n");
      printf("p = %d: h, alpha, L2 error and H1 error for tau = zero opt adv gen mod\n", p);
      double maxnod = 0.0;
      for (int ne = 2; ne <= nmax; ne *= 2)
      {
         double L2[5], H1[5], nod[5];
         for (int t = 0; t < 5; t++) { solve(p, ne, t, L2[t], H1[t], nod[t]); }
         const double h = 1.0/ne;
         fprintf(f, "%.6e %.4e", h, h*a/(2*kap));
         for (int t = 0; t < 5; t++) { fprintf(f, " %.6e", L2[t]); }
         for (int t = 0; t < 5; t++) { fprintf(f, " %.6e", H1[t]); }
         fprintf(f, " %.3e\n", nod[1]);
         printf("%9.3e %9.3e |", h, h*a/(2*kap));
         for (int t = 0; t < 5; t++) { printf(" %9.3e", L2[t]); }
         printf(" |");
         for (int t = 0; t < 5; t++) { printf(" %9.3e", H1[t]); }
         printf("\n");
         if (p == 1) { maxnod = std::max(maxnod, nod[1]); }
      }
      fclose(f);
      if (p == 1)
      {
         printf("max nodal error, tau_opt, linear: %.3e\n", maxnod);
         if (maxnod > 1e-9) { fail = 1; }
      }
   }
   (void) names;
   return fail;
}
