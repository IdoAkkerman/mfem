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
// Unit test of the pointwise NSK physics (qf_kdvns.h):
//  1. the tangent kdvns_tangent() against central finite differences of
//     kdvns_residual(), over all inputs, at random points (2D and 3D);
//  2. kdvns_jvp_rate() against the tangent contracted with the rate map;
//  3. thermodynamic identities of the van der Waals model: rho W'' = p'
//     (eq. (9)) and p = rho W' - W, by finite differences;
//  4. the unused slots (i >= dim) of the outputs are zero.
// Prints PASSED/FAILED and returns nonzero on failure.

#include "qf_kdvns.h"
#include <cstdio>
#include <cmath>
#include <random>
#include <algorithm>

static void random_point(std::mt19937_64 &gen, int dim, double *in)
{
   std::uniform_real_distribution<double> uni(-1.0, 1.0);
   std::uniform_real_distribution<double> urho(0.05, 0.7);
   for (int i = 0; i < KD_NIN; i++) { in[i] = 0.0; }
   in[KD_IN_R] = urho(gen);
   for (int j = 0; j < dim; j++) { in[KD_IN_GR + j] = 5.0*uni(gen); }
   for (int h = 0; h < kd_nh(dim); h++) { in[KD_IN_HR + h] = 50.0*uni(gen); }
   for (int c = 0; c < dim; c++) { in[KD_IN_U + c] = uni(gen); }
   for (int c = 0; c < dim; c++)
      for (int j = 0; j < dim; j++) { in[KD_IN_GU + 3*c + j] = 3.0*uni(gen); }
   in[KD_IN_RT] = uni(gen);
   for (int c = 0; c < dim; c++) { in[KD_IN_UT + c] = uni(gen); }
}

int main()
{
   int fails = 0;
   std::mt19937_64 gen(12345);
   for (int dim = 2; dim <= 3; dim++)
   {
      KDParams p;
      p.t = 0.0; p.dt = 0.37; p.Ca = 1.0/64; p.Re = 2.0*64; p.theta = 0.85;
      p.dim = dim; p.pad = 0;

      double max_tan = 0.0, max_jvp = 0.0, max_unused = 0.0;
      for (int n = 0; n < 200; n++)
      {
         double in[KD_NIN], T[KD_NOUT*KD_NIN], rp[KD_NOUT], rm[KD_NOUT],
                r0[KD_NOUT];
         random_point(gen, dim, in);
         kdvns_tangent(&p, in, T);
         kdvns_residual(&p, in, r0);
         // unused output slots
         for (int i = dim; i < 3; i++)
         {
            max_unused = std::max(max_unused, fabs(r0[KD_OUT_GQ + i]));
            max_unused = std::max(max_unused, fabs(r0[KD_OUT_W + i]));
            max_unused = std::max(max_unused, fabs(r0[KD_OUT_DDW + i]));
            for (int j = 0; j < 3; j++)
            {
               max_unused = std::max(max_unused, fabs(r0[KD_OUT_GW + 3*i + j]));
               max_unused = std::max(max_unused, fabs(r0[KD_OUT_GW + 3*j + i]));
            }
         }
         // 1. tangent vs central FD, column by column
         double scale = 0.0;
         for (int k = 0; k < KD_NOUT*KD_NIN; k++) { scale = std::max(scale, fabs(T[k])); }
         for (int i = 0; i < KD_NIN; i++)
         {
            const double eps = 1e-6*std::max(1.0, fabs(in[i]));
            double x[KD_NIN];
            std::copy(in, in + KD_NIN, x);
            x[i] = in[i] + eps; kdvns_residual(&p, x, rp);
            x[i] = in[i] - eps; kdvns_residual(&p, x, rm);
            for (int o = 0; o < KD_NOUT; o++)
            {
               const double fd = (rp[o] - rm[o])/(2*eps);
               max_tan = std::max(max_tan, fabs(fd - T[o*KD_NIN + i])/scale);
            }
         }
         // 2. jvp_rate vs tangent
         double d[KD_NIN], u[KD_NIN], jv[KD_NOUT];
         random_point(gen, dim, d);
         kdvns_jvp_rate(&p, in, d, jv);
         for (int i = 0; i < KD_NSTATE; i++) { u[i] = p.dt*d[i]; }
         u[KD_IN_RT] = d[KD_IN_R];
         for (int c = 0; c < 3; c++) { u[KD_IN_UT + c] = d[KD_IN_U + c]; }
         for (int o = 0; o < KD_NOUT; o++)
         {
            double s = 0.0;
            for (int i = 0; i < KD_NIN; i++) { s += T[o*KD_NIN + i]*u[i]; }
            max_jvp = std::max(max_jvp, fabs(s - jv[o])/std::max(1.0, fabs(s)));
         }
      }
      printf("dim %d: tangent vs FD max rel err %.2e, jvp_rate vs tangent %.2e, "
             "unused outputs %.1e\n", dim, max_tan, max_jvp, max_unused);
      if (!(max_tan < 1e-7)) { fails++; }
      if (!(max_jvp < 1e-12)) { fails++; }
      if (max_unused != 0.0) { fails++; }
   }

   // 3. Thermodynamic identities, theta = 0.85
   {
      KDParams p;
      p.theta = 0.85; p.dim = 2; p.Ca = 0.01; p.Re = 100.0;
      double e1 = 0.0, e2 = 0.0;
      for (double r = 0.05; r < 0.95; r += 0.05)
      {
         const double h = 1e-4;
         const double W0 = kdvns_W(&p, r), Wp = kdvns_W(&p, r + h),
                      Wm = kdvns_W(&p, r - h);
         const double W1 = (Wp - Wm)/(2*h), W2 = (Wp - 2*W0 + Wm)/(h*h);
         const double p1 = (kdvns_pressure(&p, r + h) - kdvns_pressure(&p, r - h))/(2*h);
         e1 = std::max(e1, fabs(r*W2 - p1)/std::max(1.0, fabs(p1)));
         e2 = std::max(e2, fabs(r*W1 - W0 - kdvns_pressure(&p, r)));
      }
      printf("rho W'' = p': max err %.2e;  p = rho W' - W: max err %.2e\n", e1, e2);
      if (!(e1 < 1e-5)) { fails++; }
      if (!(e2 < 1e-5)) { fails++; }   // O(h^2) FD error
      const bool nan_ok = std::isnan(kdvns_W(&p, 0.0)) && std::isnan(kdvns_W(&p, 1.0))
                          && std::isnan(kdvns_W(&p, -0.1));
      printf("W undefined outside (0,1): %s\n", nan_ok ? "yes" : "NO");
      if (!nan_ok) { fails++; }
   }
   printf("%s\n", fails ? "FAILED" : "PASSED");
   return fails ? 1 : 0;
}
