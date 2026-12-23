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

#ifndef CAHN_HILLIARD_MONITOR_HPP
#define CAHN_HILLIARD_MONITOR_HPP

#include "mfem.hpp"
#include "qf_cahn_hilliard.h"
#include <fstream>
#include <string>

namespace mfem
{
namespace cahnhilliard
{

/// Quantities of Section 4 at one time.
struct Stats
{
   static const int NM = 5;
   static constexpr int order[NM] = {2, 3, 4, 5, 10};
   real_t M[NM];        ///< M_k = int (c - cbar)^k, eq. (31)
   real_t E;            ///< Ginzburg-Landau energy (11); NaN if c not in (0,1)
   real_t mass;         ///< int c
   real_t cmin, cmax;   ///< min/max of c over the quadrature points
   real_t xmin[3], xmax[3]; ///< where they are
   bool admissible;     ///< c in (0,1) at all quadrature points
};

/** Moments, energy and bounds of a ParGridFunction, evaluated with the same
    Gauss rule as the integrator, and a line-per-step log file. */
class Monitor
{
   ParGridFunction &c;
   CHParams par;
   real_t cbar;
   int nq;
   std::ofstream log;
   bool root;
   bool was_admissible = true;

public:
   Monitor(ParGridFunction &c_, const CHParams &par_, real_t cbar_, int nq_);

   Stats Compute() const;

   /// Open the log file (rank 0) and write the header.
   void Open(const std::string &file);

   /** Write one line: step, t, dt, stats, newton/linear iterations and the
       number of rejected steps so far. Reports (once per entry/exit) when c
       leaves or re-enters (0,1). */
   void Write(int step, real_t t, real_t dt, const Stats &s, int newton_its,
              int lin_its, int rejected, int newton_fails);
};

} // namespace cahnhilliard
} // namespace mfem

#endif
