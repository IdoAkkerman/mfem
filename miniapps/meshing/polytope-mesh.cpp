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
//          --------------------------------------------------------
//          Polytope Mesh Miniapp: polygon and polyhedron topology
//          --------------------------------------------------------
//
// This miniapp builds a mesh with topology-only POLYGON or POLYHEDRON
// elements (Geometry::POLYGON, Geometry::POLYHEDRON), prints its topology,
// writes it in the "MFEM mesh v1.4" format, reads it back and checks that the
// topology is unchanged. Such meshes support topology queries only (no finite
// element spaces), e.g. as NURBS patch topologies.
//
// Compile with: make polytope-mesh
//
// Sample runs:  polytope-mesh -d 3
//               polytope-mesh -d 2
//               polytope-mesh -m polytope-mesh.mesh

#include "mfem.hpp"
#include <fstream>
#include <iostream>

using namespace std;
using namespace mfem;

// 3D: pentagonal prisms A (z in [0,1]) and B (z in [1,2]) sharing a pentagon,
// and a hex sharing a quad face with A.
static Mesh *MakeMesh3D()
{
   const real_t xy[5][2] = {{0, 0}, {1, 0}, {1.3, 0.9}, {0.5, 1.5}, {-0.3, 0.9}};
   Mesh *mesh = new Mesh(3, 19, 3, 0, 3);
   for (int l = 0; l < 3; l++)
   {
      for (int i = 0; i < 5; i++) { mesh->AddVertex(xy[i][0], xy[i][1], l); }
   }
   mesh->AddVertex(0, -1, 0); // 15
   mesh->AddVertex(1, -1, 0); // 16
   mesh->AddVertex(0, -1, 1); // 17
   mesh->AddVertex(1, -1, 1); // 18
   for (int c = 0; c < 2; c++)
   {
      const int b = 5*c, t = 5*(c+1); // bottom and top layer offsets
      Array<int> sizes({5, 5, 4, 4, 4, 4, 4}), verts;
      // bottom (outward = down), top (outward = up), sides
      for (int i = 0; i < 5; i++) { verts.Append(b + (5 - i) % 5); }
      for (int i = 0; i < 5; i++) { verts.Append(t + i); }
      for (int i = 0; i < 5; i++)
      {
         const int j = (i + 1) % 5;
         verts.Append(b + i); verts.Append(b + j);
         verts.Append(t + j); verts.Append(t + i);
      }
      mesh->AddElement(new Polyhedron(sizes, verts, c + 1));
   }
   mesh->AddHex(15, 16, 1, 0, 17, 18, 6, 5, 3);
   mesh->FinalizeTopology();
   mesh->Finalize();
   return mesh;
}

// 2D: a pentagon with a quad below and two triangles on its roof.
static Mesh *MakeMesh2D()
{
   const real_t p[9][2] = {{0, 0}, {2, 0}, {2, 1}, {1, 2}, {0, 1},
      {0, -1}, {2, -1}, {2, 2}, {0, 2}
   };
   Mesh *mesh = new Mesh(2, 9, 4, 0, 2);
   for (int i = 0; i < 9; i++) { mesh->AddVertex(p[i][0], p[i][1]); }
   const int pv[5] = {0, 1, 2, 3, 4};
   mesh->AddElement(new Polygon(5, pv, 1));
   mesh->AddQuad(5, 6, 1, 0, 2);
   mesh->AddTriangle(2, 7, 3, 3);
   mesh->AddTriangle(4, 3, 8, 3);
   mesh->FinalizeTopology();
   mesh->Finalize();
   return mesh;
}

static void PrintTopology(Mesh &mesh)
{
   const int dim = mesh.Dimension();
   int counts[Geometry::POLYHEDRON+1] = {0};
   for (int i = 0; i < mesh.GetNE(); i++) { counts[mesh.GetElementGeometry(i)]++; }
   cout << "dimension      : " << dim << '\n'
        << "vertices       : " << mesh.GetNV() << '\n'
        << "edges          : " << mesh.GetNEdges() << '\n';
   if (dim == 3) { cout << "faces          : " << mesh.GetNFaces() << '\n'; }
   cout << "elements       : " << mesh.GetNE() << '\n'
        << "bdr. elements  : " << mesh.GetNBE() << '\n'
        << "Euler number   : "
        << (dim == 3 ? mesh.EulerNumber() : mesh.EulerNumber2D()) << '\n';
   const char *names[] = {"POINT", "SEGMENT", "TRIANGLE", "SQUARE",
                          "TETRAHEDRON", "CUBE", "PRISM", "PYRAMID"
                         };
   for (int g = 0; g <= Geometry::POLYHEDRON; g++)
   {
      if (!counts[g]) { continue; }
      cout << "  " << (g < Geometry::NumGeom ? names[g] :
                       g == Geometry::POLYGON ? "POLYGON" : "POLYHEDRON")
           << " elements: " << counts[g] << '\n';
   }
   const Table &e2e = mesh.ElementToElementTable();
   for (int i = 0; i < mesh.GetNE(); i++)
   {
      cout << "  element " << i << " neighbors:";
      for (int j = 0; j < e2e.RowSize(i); j++) { cout << ' ' << e2e.GetRow(i)[j]; }
      cout << '\n';
   }
}

int main(int argc, char *argv[])
{
   int dim = 3;
   const char *mesh_file = "";
   bool visualization = false;

   OptionsParser args(argc, argv);
   args.AddOption(&dim, "-d", "--dimension", "Dimension of the built-in mesh.");
   args.AddOption(&mesh_file, "-m", "--mesh",
                  "Mesh file to read instead of building a mesh.");
   args.AddOption(&visualization, "-vis", "--visualization", "-no-vis",
                  "--no-visualization",
                  "Ignored: GLVis cannot show polygon/polyhedron meshes.");
   args.ParseCheck();

   Mesh *mesh;
   if (mesh_file[0]) { mesh = new Mesh(mesh_file, 1, 0); }
   else { mesh = (dim == 3) ? MakeMesh3D() : MakeMesh2D(); }
   PrintTopology(*mesh);

   bool ok = (mesh->Dimension() == 3 ? mesh->EulerNumber() :
              mesh->EulerNumber2D()) == 1;
   if (!mesh_file[0])
   {
      ofstream ofs("polytope-mesh.mesh");
      ofs.precision(16);
      mesh->Print(ofs);
      ofs.close();
      cout << "Wrote polytope-mesh.mesh\n";
      Mesh copy("polytope-mesh.mesh", 1, 0);
      ok = ok && copy.GetNV() == mesh->GetNV() &&
           copy.GetNEdges() == mesh->GetNEdges() &&
           copy.GetNumFaces() == mesh->GetNumFaces() &&
           copy.GetNE() == mesh->GetNE() && copy.GetNBE() == mesh->GetNBE();
   }
   cout << (ok ? "Topology check passed" : "Topology check FAILED") << endl;
   delete mesh;
   return ok ? 0 : 1;
}
