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

/** @file qf_cahn_hilliard.h
    Pointwise physics of the Cahn-Hilliard reproduction (Gomez, Calo,
    Bazilevs, Hughes, CMAME 197 (2008) 4333-4352).

    This header is the only implementation of the Cahn-Hilliard physics. It is
    used by the CPU integrator (integrator.cpp), by the monitor (energy) and
    later by the libCEED QFunctions of the GPU job. It must stay plain C++ that
    libCEED can JIT-compile for the GPU: no MFEM classes, no allocation, no
    virtual calls, no exceptions, fixed-size arrays and only <math.h>.

    Dimensionless model, eqs. (9)-(12) of the paper:
      c_t = div( M_c grad( mu_c - lap c ) ),   M_c = c (1 - c),
      mu_c = 3 alpha [ log(c/(1-c))/(2 theta) + 1 - 2c ].
    Primal weak form (14), for all w in H^2:
      (w, c_t) + (grad w, M_c grad mu_c + grad M_c lap c) + (lap w, M_c lap c) = 0
    with grad mu_c = mu_c'(c) grad c and grad M_c = (1 - 2c) grad c. The
    product M_c mu_c'(c) = 3 alpha [1/(2 theta) - 2 c (1 - c)] is written in
    this simplified (identical) form, so the residual has no logarithm and is
    defined for any c (the energy is not, see ch_energy_density()).

    Conventions at one quadrature point (dimension D <= 3):
    - inputs  (CH_NIN = 6 slots): [0] c, [1..3] grad c, [4] lap c, [5] c_t;
      unused gradient slots (i >= D) are zero;
    - outputs (CH_NOUT = 5 slots): the coefficients of the test function and
      its derivatives, [0] of w, [1..3] of grad w, [4] of lap w, so that the
      residual of test function N_a is
        wdetJ*( N_a r[0] + sum_i dN_a/dx_i r[1+i] + lap N_a r[4] );
    - the tangent T[o][i] = d(output o)/d(input i). For the Newton unknown of
      mfem::TimeDepNonlinearForm (the rate k, with state c = c0 + dt*k) the
      derivative in direction (dc, grad dc, lap dc) is
        sum_i T[o][i] * (dt*d_i for i < 5, d_c for i = 5),
      see ch_jvp_rate(). */

#ifndef MFEM_QF_CAHN_HILLIARD_H
#define MFEM_QF_CAHN_HILLIARD_H

#ifndef CEED_RUNNING_JIT_PASS
#include <math.h>
#endif

// The libCEED CUDA JIT (NVRTC) has the math functions but not the NAN macro;
// <math.h> defines it everywhere else, so this is inactive on the CPU.
#ifndef NAN
#define NAN (nan(""))
#endif

#ifndef CEED_QFUNCTION_HELPER
#define CEED_QFUNCTION_HELPER static inline
#endif

#define CH_MAX_DIM 3
#define CH_NIN 6
#define CH_NOUT 5

/// Input slots.
#define CH_IN_C 0
#define CH_IN_G 1
#define CH_IN_L 4
#define CH_IN_T 5
/// Output slots.
#define CH_OUT_V 0
#define CH_OUT_G 1
#define CH_OUT_L 4

/// Parameters (plain struct, also the libCEED context).
typedef struct
{
   double t;      ///< time (first two members are set by the library)
   double dt;     ///< time step (state = state0 + dt*rate)
   double alpha;  ///< sharpness alpha = L0^2/(3 lambda), eq. (12)
   double theta;  ///< temperature ratio theta = T_c/T (3/2 in the paper)
   int dim;       ///< space dimension
   int pad;
} CHParams;

/// Mobility M_c = c(1-c), eq. (2) in dimensionless form (11).
CEED_QFUNCTION_HELPER double ch_mobility(double c) { return c*(1.0 - c); }

/// Dimensionless chemical potential mu_c, eq. (10)-(11). Undefined outside (0,1).
CEED_QFUNCTION_HELPER double ch_mu(const CHParams *p, double c)
{
   return 3.0*p->alpha*(log(c/(1.0 - c))/(2.0*p->theta) + 1.0 - 2.0*c);
}

/** Ginzburg-Landau free energy density, eq. (11):
      c log c + (1-c) log(1-c) + 2 theta c(1-c) + theta/(3 alpha) |grad c|^2.
    Returns NaN if c is not in (0,1) (the energy is undefined there). */
CEED_QFUNCTION_HELPER double ch_energy_density(const CHParams *p, double c,
                                               const double *gc)
{
   double g2 = 0.0;
   for (int i = 0; i < p->dim; i++) { g2 += gc[i]*gc[i]; }
   if (!(c > 0.0 && c < 1.0)) { return NAN; }
   return c*log(c) + (1.0 - c)*log(1.0 - c) + 2.0*p->theta*c*(1.0 - c)
          + p->theta/(3.0*p->alpha)*g2;
}

/** Residual coefficients of (14) at one point: @a in has CH_NIN slots, @a out
    gets CH_NOUT slots. */
CEED_QFUNCTION_HELPER void ch_residual(const CHParams *p, const double *in,
                                       double *out)
{
   const double c = in[CH_IN_C], lc = in[CH_IN_L];
   const double M = c*(1.0 - c);
   const double dM = 1.0 - 2.0*c;
   const double Mdmu = 3.0*p->alpha*(1.0/(2.0*p->theta) - 2.0*c*(1.0 - c));
   const double s = Mdmu + dM*lc;   // grad-term coefficient of grad c
   out[CH_OUT_V] = in[CH_IN_T];
   for (int i = 0; i < CH_MAX_DIM; i++)
   {
      out[CH_OUT_G + i] = (i < p->dim) ? s*in[CH_IN_G + i] : 0.0;
   }
   out[CH_OUT_L] = M*lc;
}

/** Pointwise tangent T[o][i] = d out[o] / d in[i] of ch_residual(), stored
    row-major in @a T (CH_NOUT x CH_NIN). */
CEED_QFUNCTION_HELPER void ch_tangent(const CHParams *p, const double *in,
                                      double *T)
{
   const double c = in[CH_IN_C], lc = in[CH_IN_L];
   const double M = c*(1.0 - c);
   const double dM = 1.0 - 2.0*c;
   const double Mdmu = 3.0*p->alpha*(1.0/(2.0*p->theta) - 2.0*c*(1.0 - c));
   // d(Mdmu)/dc = -6 alpha (1 - 2c), d(dM)/dc = -2
   const double ds_dc = -6.0*p->alpha*dM - 2.0*lc;
   const double s = Mdmu + dM*lc;
   for (int k = 0; k < CH_NOUT*CH_NIN; k++) { T[k] = 0.0; }
   T[CH_OUT_V*CH_NIN + CH_IN_T] = 1.0;
   for (int i = 0; i < p->dim; i++)
   {
      const int o = (CH_OUT_G + i)*CH_NIN;
      T[o + CH_IN_C] = ds_dc*in[CH_IN_G + i];
      T[o + CH_IN_G + i] = s;
      T[o + CH_IN_L] = dM*in[CH_IN_G + i];
   }
   T[CH_OUT_L*CH_NIN + CH_IN_C] = dM*lc;
   T[CH_OUT_L*CH_NIN + CH_IN_L] = M;
}

/** Derivative of the residual coefficients with respect to the rate, in the
    direction @a d = (d, grad d, lap d) (CH_NIN slots, slot CH_IN_T unused):
    the state moves with dt*d and the rate with d. Used for the Jacobian
    action (GPU) and as the definition of the element Jacobian (CPU). */
CEED_QFUNCTION_HELPER void ch_jvp_rate(const CHParams *p, const double *in,
                                       const double *d, double *out)
{
   double T[CH_NOUT*CH_NIN];
   ch_tangent(p, in, T);
   double u[CH_NIN];
   for (int i = 0; i < CH_NIN - 1; i++) { u[i] = p->dt*d[i]; }
   u[CH_IN_T] = d[CH_IN_C];
   for (int o = 0; o < CH_NOUT; o++)
   {
      double r = 0.0;
      for (int i = 0; i < CH_NIN; i++) { r += T[o*CH_NIN + i]*u[i]; }
      out[o] = r;
   }
}

#endif // MFEM_QF_CAHN_HILLIARD_H
