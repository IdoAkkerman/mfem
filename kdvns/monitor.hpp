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

#ifndef KDVNS_MONITOR_HPP
#define KDVNS_MONITOR_HPP

#include "mfem.hpp"
#include "qf_kdvns.h"
#include <fstream>
#include <string>

namespace mfem
{
namespace kdvns
{

/// Global quantities of one state.
struct Stats
{
   real_t E = 0.0;        ///< free energy (36); NaN if rho leaves (0,1)
   real_t Ekin = 0.0;     ///< kinetic part, int 1/2 rho |u|^2
   real_t mass = 0.0;     ///< int rho
   real_t mom[3] = {0.0, 0.0, 0.0}; ///< int rho u
   real_t rmin = 0.0, rmax = 0.0;   ///< min/max of rho at the quadrature points
   real_t umax = 0.0;     ///< max |u| at the quadrature points
   real_t pmin = 0.0, pmax = 0.0;   ///< min/max of p(rho) at the quadrature points
};

/** Free energy, mass, momentum and extrema of the NSK state. Integrals with
    the Gauss rule of the integrator. The physics (W, p) comes from
    qf_kdvns.h. */
class Monitor
{
   ParGridFunction &U;    ///< vdim = dim + 1, by nodes: rho, u
   KDParams par;
   int nq;
   std::ofstream out;
   bool root;

public:
   Monitor(ParGridFunction &U_, const KDParams &par_, int nq_);

   /// Compute the statistics of the current state (collective).
   Stats Compute() const;

   /// Open the statistics file (rank 0) and write its header.
   void Open(const std::string &file);
   /// Write one line: step, t, dt, the stats and solver counters.
   void Write(int step, real_t t, real_t dt, const Stats &s, long newton_its,
              long lin_its, int rejected, int newton_fails);
};

} // namespace kdvns
} // namespace mfem

#endif
