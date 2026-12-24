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
#include <limits>

namespace mfem
{
namespace kdvns
{

Monitor::Monitor(ParGridFunction &U_, const KDParams &par_, int nq_)
   : U(U_), par(par_), nq(nq_)
{
   root = (U.ParFESpace()->GetMyRank() == 0);
}

Stats Monitor::Compute() const
{
   ParFiniteElementSpace *fes = U.ParFESpace();
   ParMesh *pmesh = fes->GetParMesh();
   const int dim = pmesh->Dimension(), nf = dim + 1;
   MFEM_VERIFY(fes->GetVDim() == nf, "U must have vdim = dim + 1");
   U.HostRead();   // device runs: the values are read on the host
   // local sums: E, Ekin, mass, mom (3); E is NaN as soon as rho leaves (0,1)
   double loc[6] = {0, 0, 0, 0, 0, 0};
   double lmin[3] = {std::numeric_limits<double>::max(),
                     std::numeric_limits<double>::max(),
                     std::numeric_limits<double>::max()
                    };   // rmin, -rmax, ... packed below
   double lmax[3] = {-std::numeric_limits<double>::max(),
                     -std::numeric_limits<double>::max(),
                     -std::numeric_limits<double>::max()
                    };   // rmax, umax, pmax
   double lpmin = std::numeric_limits<double>::max();
   Array<int> vdofs;
   Vector el, sh;
   DenseMatrix ds;
   for (int e = 0; e < pmesh->GetNE(); e++)
   {
      const FiniteElement *fe = fes->GetFE(e);
      ElementTransformation *Tr = fes->GetElementTransformation(e);
      const int nd = fe->GetDof();
      fes->GetElementVDofs(e, vdofs);
      U.GetSubVector(vdofs, el);
      sh.SetSize(nd);
      ds.SetSize(nd, dim);
      const int n = (nq > 0) ? nq : fe->GetOrder() + 1;
      const IntegrationRule &ir = GaussRule(fe->GetGeomType(), n);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         Tr->SetIntPoint(&ip);
         fe->CalcPhysShape(*Tr, sh);
         fe->CalcPhysDShape(*Tr, ds);
         const double w = ip.weight*Tr->Weight();
         double rho = 0.0, gr[3] = {0, 0, 0}, u[3] = {0, 0, 0};
         for (int a = 0; a < nd; a++)
         {
            rho += sh(a)*el(a);
            for (int j = 0; j < dim; j++) { gr[j] += ds(a, j)*el(a); }
            for (int c = 0; c < dim; c++) { u[c] += sh(a)*el((1 + c)*nd + a); }
         }
         double u2 = 0.0;
         for (int c = 0; c < dim; c++) { u2 += u[c]*u[c]; }
         loc[0] += w*kdvns_energy_density(&par, rho, gr, u);
         loc[1] += w*0.5*rho*u2;
         loc[2] += w*rho;
         for (int c = 0; c < dim; c++) { loc[3 + c] += w*rho*u[c]; }
         lmin[0] = std::min(lmin[0], rho);
         lmax[0] = std::max(lmax[0], rho);
         lmax[1] = std::max(lmax[1], sqrt(u2));
         const double p = kdvns_pressure(&par, rho);
         lmax[2] = std::max(lmax[2], p);
         lpmin = std::min(lpmin, p);
      }
   }
   MPI_Comm comm = fes->GetComm();
   double glob[6], gmin[2], gmax[3];
   // MPI_SUM propagates NaN on all common implementations.
   MPI_Allreduce(loc, glob, 6, MPI_DOUBLE, MPI_SUM, comm);
   double mins[2] = {lmin[0], lpmin};
   MPI_Allreduce(mins, gmin, 2, MPI_DOUBLE, MPI_MIN, comm);
   MPI_Allreduce(lmax, gmax, 3, MPI_DOUBLE, MPI_MAX, comm);
   Stats s;
   s.E = glob[0];
   s.Ekin = glob[1];
   s.mass = glob[2];
   for (int c = 0; c < 3; c++) { s.mom[c] = glob[3 + c]; }
   s.rmin = gmin[0];
   s.pmin = gmin[1];
   s.rmax = gmax[0];
   s.umax = gmax[1];
   s.pmax = gmax[2];
   if (!(s.rmin > 0.0 && s.rmax < 1.0)) { s.E = NAN; }
   return s;
}

void Monitor::Open(const std::string &file)
{
   if (!root) { return; }
   out.open(file);
   out << "# step t dt E Ekin mass mom_x mom_y mom_z rho_min rho_max u_max "
       "p_min p_max newton_its lin_its rejected newton_fails\n";
   out << std::setprecision(12);
}

void Monitor::Write(int step, real_t t, real_t dt, const Stats &s,
                    long newton_its, long lin_its, int rejected,
                    int newton_fails)
{
   if (!root) { return; }
   out << step << " " << t << " " << dt << " " << s.E << " " << s.Ekin << " "
       << s.mass << " " << s.mom[0] << " " << s.mom[1] << " " << s.mom[2]
       << " " << s.rmin << " " << s.rmax << " " << s.umax << " " << s.pmin
       << " " << s.pmax << " " << newton_its << " " << lin_its << " "
       << rejected << " " << newton_fails << "\n";
   out.flush();
}

} // namespace kdvns
} // namespace mfem
