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

#include "monitor.hpp"
#include "integrator.hpp"
#include <iomanip>
#include <cmath>

namespace mfem
{
namespace vapor
{

Stats Monitor::Compute(const Array<ParGridFunction *> &Y) const
{
   const int dim = par.dim, nf = dim + 3;
   ParMesh *pmesh = fes.GetParMesh();
   Array<int> dofs;
   Vector sh, Yp(nf), grho(dim);
   DenseMatrix ds;
   std::vector<Vector> ev(nf);
   double sums[6] = {0, 0, 0, 0, 0, 0};   // mass, mom(3), H, E
   double mins[2] = {1e300, 1e300}, maxs[3] = {-1e300, -1e300, 0.0};
   for (int e = 0; e < pmesh->GetNE(); e++)
   {
      const FiniteElement *el = fes.GetFE(e);
      ElementTransformation *Tr = fes.GetElementTransformation(e);
      fes.GetElementDofs(e, dofs);
      const int nd = dofs.Size();
      for (int f = 0; f < nf; f++) { Y[f]->GetSubVector(dofs, ev[f]); }
      sh.SetSize(nd);
      ds.SetSize(nd, dim);
      const int n = (nq > 0) ? nq : el->GetOrder() + 1;
      const IntegrationRule &ir = GaussRule(el->GetGeomType(), n);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         Tr->SetIntPoint(&ip);
         el->CalcPhysShape(*Tr, sh);
         el->CalcPhysDShape(*Tr, ds);
         for (int f = 0; f < nf; f++) { Yp(f) = sh*ev[f]; }
         ds.MultTranspose(ev[0], grho);
         VaporMonitorPoint m;
         vapor_point_monitor(&par, Yp.GetData(), grho.GetData(), &m);
         const double w = ip.weight*Tr->Weight();
         sums[0] += w*m.rho;
         for (int i = 0; i < dim; i++) { sums[1 + i] += w*m.mom[i]; }
         sums[4] += w*m.H;
         sums[5] += w*m.rhoE;
         mins[0] = std::min(mins[0], m.rho);
         maxs[0] = std::max(maxs[0], m.rho);
         mins[1] = std::min(mins[1], m.theta);
         maxs[1] = std::max(maxs[1], m.theta);
         maxs[2] = std::max(maxs[2], std::sqrt(m.u2));
      }
   }
   MPI_Comm comm = fes.GetComm();
   double gs[6], gmin[2], gmax[3];
   MPI_Allreduce(sums, gs, 6, MPI_DOUBLE, MPI_SUM, comm);
   MPI_Allreduce(mins, gmin, 2, MPI_DOUBLE, MPI_MIN, comm);
   MPI_Allreduce(maxs, gmax, 3, MPI_DOUBLE, MPI_MAX, comm);
   Stats s;
   s.mass = gs[0];
   for (int i = 0; i < 3; i++) { s.mom[i] = gs[1 + i]; }
   s.H = gs[4];
   s.E = gs[5];
   s.rmin = gmin[0]; s.rmax = gmax[0];
   s.tmin = gmin[1]; s.tmax = gmax[1];
   s.umax = gmax[2];
   return s;
}

void Monitor::Open(const std::string &file)
{
   if (Mpi::WorldRank() != 0) { return; }
   out.open(file);
   out << "# step t mass mom_x mom_y mom_z entropy_H energy_E rho_min rho_max"
       << " theta_min theta_max |u|_max newton_its linear_its\n";
   out << std::setprecision(16);
}

void Monitor::Write(int step, real_t t, const Stats &s, int newton_its,
                    int lin_its)
{
   if (!out.is_open()) { return; }
   out << step << " " << t << " " << s.mass << " " << s.mom[0] << " "
       << s.mom[1] << " " << s.mom[2] << " " << s.H << " " << s.E << " "
       << s.rmin << " " << s.rmax << " " << s.tmin << " " << s.tmax << " "
       << s.umax << " " << newton_its << " " << lin_its << "\n";
   out.flush();
}

} // namespace vapor
} // namespace mfem
