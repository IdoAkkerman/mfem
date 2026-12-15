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
//     -------------------------------------------------------------------
//     Miniapp: Exact integrals over domains given by a split level set
//     -------------------------------------------------------------------
//
//  The miniapp computes the area (volume) and the perimeter (surface area) of
//  a disk (ball) given by the zero level set of a GridFunction in a split
//  space, H1Split_FECollection or H1SplitReduced_FECollection, on a quad (hex)
//  mesh of the unit square (cube). Such a level set is linear on each
//  sub-simplex of the split elements, so LinearCutIntRules integrates exactly
//  over both sides of its zero level set and over the zero level set itself.
//  The volumes inside and outside add up to the domain volume up to round-off,
//  and the errors against the exact disk (ball) converge at second order,
//  the accuracy of the piecewise linear geometry. No external libraries are
//  needed; compare with lsf_integral, which uses Algoim.
//
//  Compile with: make lsf_split_integral
//
//  Sample runs:
//
//  Disk on quad meshes with 4x4 to 64x64 elements:
//    lsf_split_integral -n 4 -r 4
//
//  Ball on hex meshes with the reduced split space:
//    lsf_split_integral -d 3 -n 2 -r 3 -reduced

#include "mfem.hpp"
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>

using namespace mfem;
using namespace std;

// Disk (ball) radius and center coordinate
constexpr real_t radius = 0.3;
constexpr real_t center = 0.47;

// Signed distance to the circle (sphere), positive inside
real_t disk_ls(const Vector &x)
{
   real_t r2 = 0.0;
   for (int d = 0; d < x.Size(); d++)
   {
      r2 += (x(d) - center) * (x(d) - center);
   }
   return radius - sqrt(r2);
}

int main(int argc, char *argv[])
{
   // Parse command-line options
   int dim = 2;
   int n = 4;
   int ref_levels = 3;
   int order = 2;
   bool reduced = false;
   bool visualization = true;

   OptionsParser args(argc, argv);
   args.AddOption(&dim, "-d", "--dim", "Dimension: 2 (disk) or 3 (ball).");
   args.AddOption(&n, "-n", "--elements",
                  "Number of elements per direction of the initial mesh.");
   args.AddOption(&ref_levels, "-r", "--refine",
                  "Number of uniform refinements.");
   args.AddOption(&order, "-o", "--order", "Order of the cut rules.");
   args.AddOption(&reduced, "-reduced", "--reduced", "-split", "--split",
                  "Use H1SplitReduced_FECollection or H1Split_FECollection.");
   args.AddOption(&visualization, "-vis", "--visualization", "-no-vis",
                  "--no-visualization",
                  "Enable or disable GLVis visualization.");
   args.Parse();
   if (!args.Good() || (dim != 2 && dim != 3))
   {
      args.PrintUsage(cout);
      return 1;
   }
   args.PrintOptions(cout);

   Mesh mesh = (dim == 2) ?
               Mesh::MakeCartesian2D(n, n, Element::QUADRILATERAL) :
               Mesh::MakeCartesian3D(n, n, n, Element::HEXAHEDRON);
   unique_ptr<FiniteElementCollection> fec;
   if (reduced) { fec.reset(new H1SplitReduced_FECollection); }
   else { fec.reset(new H1Split_FECollection(dim)); }
   unique_ptr<FiniteElementSpace> fes;
   unique_ptr<GridFunction> ls_gf;
   FunctionCoefficient ls_func(disk_ls);

   // Exact volume and surface area
   const real_t vol_ex = (dim == 2) ? M_PI * radius * radius :
                         4.0 / 3.0 * M_PI * pow(radius, 3);
   const real_t area_ex = (dim == 2) ? 2.0 * M_PI * radius :
                          4.0 * M_PI * radius * radius;

   cout << "\n" << setw(5) << "level" << setw(9) << "elements"
        << setw(15) << "volume" << setw(11) << "error" << setw(6) << "rate"
        << setw(15) << "area" << setw(11) << "error" << setw(6) << "rate"
        << setw(13) << "conservation" << endl;
   // conservation: largest relative error of inside + outside volume against
   // the element volume, over all elements
   cout << scientific;
   real_t vol_err_old = 0.0, area_err_old = 0.0;
   // Largest conservation error over all levels
   real_t cons_err = 0.0;
   for (int level = 0; level <= ref_levels; level++)
   {
      // Split spaces do not support updates after refinement, so create the
      // level set on each mesh.
      if (level > 0) { mesh.UniformRefinement(); }
      fes.reset(new FiniteElementSpace(&mesh, fec.get()));
      ls_gf.reset(new GridFunction(fes.get()));
      ls_gf->ProjectCoefficient(ls_func);
      GridFunctionCoefficient ls(ls_gf.get());

      // Integrate over the inside (positive), the outside (negative) and the
      // interface, and over each element with the standard rule. In each
      // element, the inside and outside volumes add up to the element volume
      // up to round-off.
      LinearCutIntRules cut_rules(order, ls);
      real_t vol_in = 0.0, vol_out = 0.0, area = 0.0, vol_domain = 0.0;
      real_t max_cons_err = 0.0;
      IntegrationRule ir;
      Vector sw;
      for (int e = 0; e < mesh.GetNE(); e++)
      {
         ElementTransformation &Tr = *mesh.GetElementTransformation(e);
         // Sum of the weights of ir in physical space, with the surface
         // weights sw if surface is true
         auto integrate = [&](const IntegrationRule &ir_, bool surface)
         {
            real_t sum = 0.0;
            for (int i = 0; i < ir_.GetNPoints(); i++)
            {
               Tr.SetIntPoint(&ir_.IntPoint(i));
               sum += ir_.IntPoint(i).weight * Tr.Weight() *
                      (surface ? sw(i) : 1.0);
            }
            return sum;
         };
         cut_rules.SetRegion(CutIntegrationRules::Region::POSITIVE);
         cut_rules.GetVolumeIntegrationRule(Tr, ir);
         const real_t vol_in_e = integrate(ir, false);
         cut_rules.SetRegion(CutIntegrationRules::Region::NEGATIVE);
         cut_rules.GetVolumeIntegrationRule(Tr, ir);
         const real_t vol_out_e = integrate(ir, false);
         cut_rules.GetSurfaceIntegrationRule(Tr, ir);
         cut_rules.GetSurfaceWeights(Tr, ir, sw);
         area += integrate(ir, true);
         const real_t vol_e =
            integrate(IntRules.Get(Tr.GetGeometryType(), order), false);

         vol_in += vol_in_e;
         vol_out += vol_out_e;
         vol_domain += vol_e;
         max_cons_err = max(max_cons_err,
                            fabs(vol_in_e + vol_out_e - vol_e) / vol_e);
      }

      const real_t vol_err = fabs(vol_in - vol_ex);
      const real_t area_err = fabs(area - area_ex);
      // Print the convergence rate from the errors on two levels
      auto print_rate = [&](real_t err_old, real_t err)
      {
         if (level > 0) { cout << fixed << setw(6) << log2(err_old / err); }
         else { cout << setw(6) << "-"; }
         cout << scientific;
      };
      cout << setw(5) << level << setw(9) << mesh.GetNE()
           << setprecision(6) << setw(15) << vol_in
           << setprecision(2) << setw(11) << vol_err;
      print_rate(vol_err_old, vol_err);
      cout << setprecision(6) << setw(15) << area
           << setprecision(2) << setw(11) << area_err;
      print_rate(area_err_old, area_err);
      cout << setw(13) << max_cons_err << endl;
      cons_err = max(cons_err, max_cons_err);
      if (level == ref_levels)
      {
         cout << "\nOn the finest mesh: inside + outside - domain volume = "
              << vol_in + vol_out - vol_domain << "\n(round-off from summing "
              << "over all elements)" << endl;
      }
      vol_err_old = vol_err;
      area_err_old = area_err;
   }

   if (visualization)
   {
      char vishost[] = "localhost";
      socketstream sol_sock(vishost, 19916);
      sol_sock.precision(8);
      sol_sock << "solution\n" << mesh << *ls_gf
               << "window_title 'Level set'\n" << flush;
   }

   // Fail if the volume is not conserved up to round-off
   const real_t cons_tol = 1e3 * numeric_limits<real_t>::epsilon();
   if (cons_err > cons_tol)
   {
      cout << "Error: the conservation error exceeds " << cons_tol << endl;
      return 1;
   }
   return 0;
}
