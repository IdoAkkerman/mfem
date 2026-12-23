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
// Unit test of the pointwise Cahn-Hilliard physics (qf_cahn_hilliard.h):
//  1. the tangent ch_tangent() against central finite differences of
//     ch_residual(), input by input, at random points (2D and 3D);
//  2. ch_jvp_rate() against finite differences in the rate direction;
//  3. the gradient-flow identity of the energy (11):
//     d e/d c = (2 theta/(3 alpha)) (mu_c) and d e/d grad c =
//     (2 theta/(3 alpha)) grad c, so that dE/dc = (2theta/(3alpha))(mu - lap c);
//  4. the simplified product M_c mu_c'(c) equals c(1-c) d mu_c/dc.
// Exit code 0 if all checks pass.

#include "qf_cahn_hilliard.h"
#include <cstdio>
#include <cmath>
#include <random>

static int failures = 0;

static void check(bool ok, const char *what, double err)
{
   if (!ok) { failures++; }
   printf("%-60s err %.3e  %s\n", what, err, ok ? "ok" : "FAILED");
}

int main()
{
   std::mt19937_64 gen(42);
   std::uniform_real_distribution<double> uc(0.02, 0.98), ug(-5.0, 5.0),
       ul(-200.0, 200.0);

   for (int dim = 2; dim <= 3; dim++)
   {
      CHParams p;
      p.t = 0.0; p.dt = 3.7e-3; p.alpha = 3000.0; p.theta = 1.5; p.dim = dim;
      p.pad = 0;
      double max_tan = 0.0, max_jvp = 0.0;
      for (int trial = 0; trial < 200; trial++)
      {
         double in[CH_NIN] = {uc(gen), 0, 0, 0, ul(gen), ug(gen)};
         for (int i = 0; i < dim; i++) { in[CH_IN_G + i] = ug(gen); }
         double T[CH_NOUT*CH_NIN];
         ch_tangent(&p, in, T);
         for (int i = 0; i < CH_NIN; i++)
         {
            if (i >= CH_IN_G && i < CH_IN_G + CH_MAX_DIM && i - CH_IN_G >= dim)
            { continue; }
            const double h = 1e-6*(1.0 + fabs(in[i]));
            double ip[CH_NIN], im[CH_NIN], op[CH_NOUT], om[CH_NOUT];
            for (int j = 0; j < CH_NIN; j++) { ip[j] = im[j] = in[j]; }
            ip[i] += h; im[i] -= h;
            ch_residual(&p, ip, op);
            ch_residual(&p, im, om);
            for (int o = 0; o < CH_NOUT; o++)
            {
               const double fd = (op[o] - om[o])/(2*h);
               const double ex = T[o*CH_NIN + i];
               const double err = fabs(fd - ex)/(1.0 + fabs(ex));
               if (err > max_tan) { max_tan = err; }
            }
         }
         // jvp in the rate direction
         double d[CH_NIN] = {ug(gen), 0, 0, 0, ul(gen), 0};
         for (int i = 0; i < dim; i++) { d[CH_IN_G + i] = ug(gen); }
         double jv[CH_NOUT];
         ch_jvp_rate(&p, in, d, jv);
         const double h = 1e-6;
         double ip[CH_NIN], im[CH_NIN], op[CH_NOUT], om[CH_NOUT];
         for (int j = 0; j < CH_NIN - 1; j++)
         {
            ip[j] = in[j] + h*p.dt*d[j];
            im[j] = in[j] - h*p.dt*d[j];
         }
         ip[CH_IN_T] = in[CH_IN_T] + h*d[CH_IN_C];
         im[CH_IN_T] = in[CH_IN_T] - h*d[CH_IN_C];
         ch_residual(&p, ip, op);
         ch_residual(&p, im, om);
         for (int o = 0; o < CH_NOUT; o++)
         {
            const double fd = (op[o] - om[o])/(2*h);
            const double err = fabs(fd - jv[o])/(1.0 + fabs(jv[o]));
            if (err > max_jvp) { max_jvp = err; }
         }
      }
      char msg[100];
      snprintf(msg, sizeof msg, "%dD: tangent vs FD (200 points, all inputs)", dim);
      check(max_tan < 1e-6, msg, max_tan);
      snprintf(msg, sizeof msg, "%dD: jvp_rate vs FD (200 points)", dim);
      check(max_jvp < 1e-6, msg, max_jvp);
   }

   // Energy / chemical potential consistency (gradient flow of (11)).
   {
      CHParams p;
      p.t = 0; p.dt = 0; p.alpha = 3000.0; p.theta = 1.5; p.dim = 2; p.pad = 0;
      double max_mu = 0.0, max_g = 0.0, max_m = 0.0;
      for (int trial = 0; trial < 200; trial++)
      {
         const double c = uc(gen);
         double g[3] = {ug(gen), ug(gen), 0.0};
         const double h = 1e-7;
         double gp[3] = {g[0], g[1], 0}, gm[3] = {g[0], g[1], 0};
         // d e / d c
         const double dedc = (ch_energy_density(&p, c + h, g) -
                              ch_energy_density(&p, c - h, g))/(2*h);
         const double k = 2.0*p.theta/(3.0*p.alpha);
         double err = fabs(dedc - k*ch_mu(&p, c))/(1.0 + fabs(dedc));
         if (err > max_mu) { max_mu = err; }
         // d e / d grad c
         gp[0] += h; gm[0] -= h;
         const double dedg = (ch_energy_density(&p, c, gp) -
                              ch_energy_density(&p, c, gm))/(2*h);
         err = fabs(dedg - k*g[0])/(1.0 + fabs(dedg));
         if (err > max_g) { max_g = err; }
         // M mu' via the residual: grad coefficient with lap c = 0, grad c = e_x
         double in[CH_NIN] = {c, 1.0, 0, 0, 0, 0}, out[CH_NOUT];
         ch_residual(&p, in, out);
         const double dmu = (ch_mu(&p, c + 1e-6) - ch_mu(&p, c - 1e-6))/2e-6;
         err = fabs(out[CH_OUT_G] - c*(1 - c)*dmu)/(1.0 + fabs(out[CH_OUT_G]));
         if (err > max_m) { max_m = err; }
      }
      check(max_mu < 1e-6, "de/dc = 2theta/(3alpha) mu_c", max_mu);
      check(max_g < 1e-6, "de/dgrad c = 2theta/(3alpha) grad c", max_g);
      check(max_m < 1e-6, "M_c mu_c' (simplified) = c(1-c) dmu/dc", max_m);
      // Undefined energy outside (0,1)
      double g[3] = {0, 0, 0};
      check(std::isnan(ch_energy_density(&p, 1.01, g)) &&
            std::isnan(ch_energy_density(&p, -0.01, g)),
            "energy is NaN outside (0,1)", 0.0);
   }

   printf("%s\n", failures ? "FAILED" : "PASSED");
   return failures ? 1 : 0;
}
