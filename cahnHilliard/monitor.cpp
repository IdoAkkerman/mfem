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
#include <limits>

namespace mfem
{
namespace cahnhilliard
{

constexpr int Stats::order[Stats::NM];

Monitor::Monitor(ParGridFunction &c_, const CHParams &par_, real_t cbar_,
                 int nq_)
   : c(c_), par(par_), cbar(cbar_), nq(nq_)
{
   root = (c.ParFESpace()->GetMyRank() == 0);
}

Stats Monitor::Compute() const
{
   ParFiniteElementSpace *fes = c.ParFESpace();
   ParMesh *mesh = fes->GetParMesh();
   const int dim = mesh->Dimension();
   Stats s;
   real_t loc[Stats::NM + 3];   // moments, energy, mass, inadmissible count
   for (int i = 0; i < Stats::NM + 3; i++) { loc[i] = 0.0; }
   real_t cmin = std::numeric_limits<real_t>::max(), cmax = -cmin;
   Vector xmin(3), xmax(3), x;
   xmin = 0.0; xmax = 0.0;
   Vector grad(dim);
   double gc[CH_MAX_DIM];

   for (int e = 0; e < fes->GetNE(); e++)
   {
      const FiniteElement *fe = fes->GetFE(e);
      ElementTransformation *Tr = fes->GetElementTransformation(e);
      const int n = (nq > 0) ? nq : fe->GetOrder() + 1;
      const IntegrationRule &ir = GaussRule(fe->GetGeomType(), n);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         Tr->SetIntPoint(&ip);
         const real_t w = ip.weight*Tr->Weight();
         const real_t cv = c.GetValue(*Tr, ip);
         c.GetGradient(*Tr, grad);
         for (int i = 0; i < CH_MAX_DIM; i++) { gc[i] = (i < dim) ? grad(i) : 0.0; }
         const real_t d = cv - cbar;
         for (int k = 0; k < Stats::NM; k++)
         {
            loc[k] += w*std::pow(d, Stats::order[k]);
         }
         const real_t ed = ch_energy_density(&par, cv, gc);
         if (std::isnan(ed)) { loc[Stats::NM + 2] += 1.0; }
         else { loc[Stats::NM] += w*ed; }
         loc[Stats::NM + 1] += w*cv;
         if (cv < cmin || cv > cmax)
         {
            Tr->Transform(ip, x);
            if (cv < cmin) { cmin = cv; xmin = 0.0; for (int i = 0; i < dim; i++) { xmin(i) = x(i); } }
            if (cv > cmax) { cmax = cv; xmax = 0.0; for (int i = 0; i < dim; i++) { xmax(i) = x(i); } }
         }
      }
   }

   MPI_Comm comm = fes->GetComm();
   real_t glob[Stats::NM + 3];
   MPI_Allreduce(loc, glob, Stats::NM + 3, MPITypeMap<real_t>::mpi_type,
                 MPI_SUM, comm);
   for (int k = 0; k < Stats::NM; k++) { s.M[k] = glob[k]; }
   s.mass = glob[Stats::NM + 1];
   s.admissible = (glob[Stats::NM + 2] == 0.0);
   s.E = s.admissible ? glob[Stats::NM] : NAN;

   // min/max with location: MINLOC/MAXLOC on the value, then broadcast x
   struct { double v; int r; } in_min{cmin, fes->GetMyRank()}, in_max{cmax, fes->GetMyRank()},
   out_min, out_max;
   MPI_Allreduce(&in_min, &out_min, 1, MPI_DOUBLE_INT, MPI_MINLOC, comm);
   MPI_Allreduce(&in_max, &out_max, 1, MPI_DOUBLE_INT, MPI_MAXLOC, comm);
   MPI_Bcast(xmin.GetData(), 3, MPITypeMap<real_t>::mpi_type, out_min.r, comm);
   MPI_Bcast(xmax.GetData(), 3, MPITypeMap<real_t>::mpi_type, out_max.r, comm);
   s.cmin = out_min.v;
   s.cmax = out_max.v;
   for (int i = 0; i < 3; i++) { s.xmin[i] = xmin(i); s.xmax[i] = xmax(i); }
   return s;
}

void Monitor::Open(const std::string &file)
{
   if (!root) { return; }
   log.open(file);
   log << "# step t dt M2 M3 M4 M5 M10 E mass cmin cmax newton_its lin_its"
       " rejected newton_fails\n";
   log << std::setprecision(10) << std::scientific;
}

void Monitor::Write(int step, real_t t, real_t dt, const Stats &s,
                    int newton_its, int lin_its, int rejected,
                    int newton_fails)
{
   if (s.admissible != was_admissible && root)
   {
      if (!s.admissible)
      {
         mfem::out << "Monitor: c leaves (0,1) at step " << step << ", t = "
                   << t << ": min " << s.cmin << " at (" << s.xmin[0] << ", "
                   << s.xmin[1] << ", " << s.xmin[2] << "), max " << s.cmax
                   << " at (" << s.xmax[0] << ", " << s.xmax[1] << ", "
                   << s.xmax[2] << "). The energy is undefined." << std::endl;
      }
      else
      {
         mfem::out << "Monitor: c is back in (0,1) at step " << step
                   << ", t = " << t << std::endl;
      }
   }
   was_admissible = s.admissible;
   if (!root || !log.is_open()) { return; }
   log << step << " " << t << " " << dt;
   for (int k = 0; k < Stats::NM; k++) { log << " " << s.M[k]; }
   log << " " << s.E << " " << s.mass << " " << s.cmin << " " << s.cmax
       << " " << newton_its << " " << lin_its << " " << rejected << " "
       << newton_fails << "\n";
   log.flush();
}

} // namespace cahnhilliard
} // namespace mfem
