// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------
//
// Post-processing of a lid-driven cavity solution saved as a (serial) VisIt
// collection "step" by rbvms or rbvms-hdiv (field "u", H1 or H(div)):
//  - u_x along the vertical centerline x = 0.5 and u_y (and u_x) along the
//    horizontal line y = 0.5 (or -yh), at n points each, written to a text
//    file;
//  - ||div u||_L2 and ||u||_L2.
//
// Usage: ldc_sample -vd <dir> -c <cycle> -n <points> -o <file>
//
// Helper mode: ldc_sample -m <NURBS mesh> -eo <order> -wm <file> writes the
// mesh degree-elevated to the given order (used to give the H1 rbvms miniapp,
// which takes its NURBS space from the mesh, a quadratic geometry).

#include "mfem.hpp"
#include <fstream>
#include <iostream>

using namespace std;
using namespace mfem;

int main(int argc, char *argv[])
{
   const char *vis_dir = "solution";
   const char *out_file = "centerlines.dat";
   int cycle = 1;
   int npts = 129;
   OptionsParser args(argc, argv);
   args.AddOption(&vis_dir, "-vd", "--vis-dir", "VisIt prefix path.");
   args.AddOption(&cycle, "-c", "--cycle", "Cycle to load.");
   args.AddOption(&npts, "-n", "--points", "Points per centerline.");
   args.AddOption(&out_file, "-o", "--output", "Output file.");
   real_t yh = 0.5;
   args.AddOption(&yh, "-yh", "--y-horizontal",
                  "y of the horizontal line (moved inside by 1e-12).");
   const char *mesh_file = "";
   const char *mesh_out = "";
   int elev_order = 2;
   args.AddOption(&mesh_file, "-m", "--mesh", "Helper mode: NURBS mesh.");
   args.AddOption(&elev_order, "-eo", "--elevate-order",
                  "Helper mode: order to elevate the mesh to.");
   args.AddOption(&mesh_out, "-wm", "--write-mesh",
                  "Helper mode: output mesh file.");
   args.Parse();
   if (!args.Good()) { args.PrintUsage(cout); return 1; }

   if (strlen(mesh_file) > 0)
   {
      Mesh mesh(mesh_file, 1, 1);
      MFEM_VERIFY(mesh.IsNURBS(), "not a NURBS mesh");
      mesh.DegreeElevate(elev_order - mesh.NURBSExt()->GetOrder(), elev_order);
      ofstream mos(mesh_out);
      mos << setprecision(16);
      mesh.Print(mos);
      return 0;
   }

   VisItDataCollection dc("step");
   dc.SetPrefixPath(vis_dir);
   dc.Load(cycle);
   MFEM_VERIFY(dc.Error() == DataCollection::No_Error, "cannot load " <<
               vis_dir << " cycle " << cycle);
   Mesh &mesh = *dc.GetMesh();
   GridFunction &u = *dc.GetField("u");
   const int dim = mesh.Dimension();
   MFEM_VERIFY(dim == 2, "2D only");

   // Points on the centerlines (end points moved inside by 1e-12)
   DenseMatrix pts(dim, 2*npts);
   for (int i = 0; i < npts; i++)
   {
      const real_t s = std::min(std::max(i/(npts - 1.0), 1e-12), 1.0 - 1e-12);
      pts(0, i) = 0.5; pts(1, i) = s;
      pts(0, npts + i) = s;
      pts(1, npts + i) = std::min(std::max(yh, 1e-12), 1.0 - 1e-12);
   }
   Array<int> elem_ids;
   Array<IntegrationPoint> ips;
   mesh.FindPoints(pts, elem_ids, ips);

   ofstream os(out_file);
   os << "# time " << dc.GetTime() << "\n";
   os << "# 1: y  2: u_x(0.5, y)  3: x  4: u_y(x, yh)  5: u_x(x, yh), yh = "
      << yh << "\n";
   os << setprecision(12);
   Vector val(dim);
   for (int i = 0; i < npts; i++)
   {
      real_t ux = NAN, uy = NAN, uxh = NAN;
      if (elem_ids[i] >= 0)
      {
         u.GetVectorValue(elem_ids[i], ips[i], val);
         ux = val(0);
      }
      if (elem_ids[npts + i] >= 0)
      {
         u.GetVectorValue(elem_ids[npts + i], ips[npts + i], val);
         uy = val(1);
         uxh = val(0);
      }
      os << pts(1, i) << "\t" << ux << "\t" << pts(0, npts + i) << "\t" << uy
         << "\t" << uxh << "\n";
   }

   ConstantCoefficient zero(0.0);
   Vector zv(dim);
   zv = 0.0;
   VectorConstantCoefficient zvec(zv);
   const real_t div = u.ComputeDivError(&zero);
   const real_t nrm = u.ComputeL2Error(zvec);
   cout << setprecision(6) << scientific << "time " << dc.GetTime()
        << " ||div u||_L2 = " << div << " ||u||_L2 = " << nrm << endl;

   // Destroying a loaded NURBS collection frees the NURBS extension twice
   // (mesh and field space; library issue, seen with valgrind), so leave the
   // data to the operating system.
   dc.SetOwnData(false);
   return 0;
}
