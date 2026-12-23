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

#ifndef VAPOR_MONITOR_HPP
#define VAPOR_MONITOR_HPP

#include "mfem.hpp"
#include "qf_vapor.h"
#include <fstream>

namespace mfem
{
namespace vapor
{

/// Integrals and extrema of one time level.
struct Stats
{
   real_t mass = 0.0;        ///< int rho
   real_t mom[3] = {0, 0, 0}; ///< int rho u
   real_t H = 0.0;           ///< int H, mathematical entropy (104)
   real_t E = 0.0;           ///< int rho E, total energy (142)
   real_t rmin = 0, rmax = 0, tmin = 0, tmax = 0, umax = 0; ///< at quad points
};

/** Entropy, mass, momentum, energy and extrema of rho, theta, |u| at the
    quadrature points, from the D+2 fields Y of one time level. The densities
    are those of qf_vapor.h (vapor_point_monitor). */
class Monitor
{
   ParFiniteElementSpace &fes;
   const VaporParams &par;
   int nq;
   std::ofstream out;
public:
   Monitor(ParFiniteElementSpace &fes_, const VaporParams &par_, int nq_)
      : fes(fes_), par(par_), nq(nq_) { }
   /// @a Y: the D+3 fields as L-vectors (V is not used).
   Stats Compute(const Array<ParGridFunction *> &Y) const;
   void Open(const std::string &file);
   void Write(int step, real_t t, const Stats &s, int newton_its,
              int lin_its);
};

} // namespace vapor
} // namespace mfem

#endif
