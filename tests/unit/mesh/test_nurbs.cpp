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

#include "mfem.hpp"
using namespace mfem;

#include "unit_tests.hpp"
#include <cstdio>
#include <iomanip>
#include <limits>
#include <sstream>
#include <array>
#include <map>
#include <memory>
#include <random>

TEST_CASE("NURBS knot insertion and removal", "[NURBS]")
{
   auto mesh_fname = "../../data/pipe-nurbs.mesh";
   Mesh mesh1(mesh_fname, 1, 1, true,
              NURBSCoreType::Old);
   Mesh mesh2(mesh_fname, 1, 1, true,
              NURBSCoreType::Old);

   Vector k0(1);
   Vector k1(1);
   Vector k2(1);

   k0[0] = 0.5;
   k1[0] = 0.5;
   k2[0] = 0.5;

   Array<Vector*> knots(3);
   knots[0] = &k0;
   knots[1] = &k1;
   knots[2] = &k2;

   mesh1.KnotInsert(knots);

   REQUIRE(mesh1.GetNodes()->Size() > mesh2.GetNodes()->Size());

   mesh1.KnotRemove(knots);

   // At this point, mesh1 and mesh2 should coincide. Verify this by comparing
   // their Nodes GridFunctions.
   REQUIRE(mesh1.GetNodes()->Size() == mesh2.GetNodes()->Size());

   Vector d(*mesh1.GetNodes());
   d -= *mesh2.GetNodes();
   const real_t error = d.Norml2();
   REQUIRE(error == MFEM_Approx(0.0));
}

TEST_CASE("NURBS refinement and coarsening by spacing formulas", "[NURBS]")
{
   auto mesh_fname = GENERATE("../../data/beam-quad-nurbs-sf.mesh",
                              "../../data/square-nurbs-pw.mesh");

   Mesh mesh1(mesh_fname, 1, 1, true,
              NURBSCoreType::Old);
   Mesh mesh2(mesh_fname, 1, 1, true,
              NURBSCoreType::Old);

   const bool beam = mesh1.GetNE() > 1;

   Array<int> rf(2);
   // [24, 12] works for beam mesh
   rf[0] = 24;
   rf[1] = beam ? 12 : 24;

   mesh1.NURBSUniformRefinement(rf);

   rf[0] = 12;
   rf[1] = beam ? 6 : 12;

   mesh2.NURBSUniformRefinement(rf);

   REQUIRE(mesh1.GetNodes()->Size() > mesh2.GetNodes()->Size());

   mesh1.NURBSCoarsening(2);

   // At this point, mesh1 and mesh2 should coincide. Verify this by comparing
   // their Nodes GridFunctions.
   REQUIRE(mesh1.GetNodes()->Size() == mesh2.GetNodes()->Size());

   Vector d(*mesh1.GetNodes());
   d -= *mesh2.GetNodes();
   const real_t error = d.Norml2();
   REQUIRE(error == MFEM_Approx(0.0));
}

TEST_CASE("NURBS mesh reconstruction", "[NURBS]")
{
   auto mesh_fname =
      GENERATE("../../data/segment-nurbs.mesh",
               "../../data/square-nurbs.mesh",
               "../../data/beam-quad-nurbs.mesh",
               "../../data/pipe-nurbs.mesh",
               "../../miniapps/nurbs/meshes/two-squares-nurbs.mesh",
               "../../miniapps/nurbs/meshes/two-squares-nurbs-rot.mesh",
               "../../miniapps/nurbs/meshes/two-squares-nurbs-autoedge.mesh",
               "../../miniapps/nurbs/meshes/plus-nurbs.mesh",
               "../../miniapps/nurbs/meshes/plus-nurbs-permuted.mesh",
               "../../miniapps/nurbs/meshes/ijk-hex-nurbs.mesh");

   Mesh mesh1(mesh_fname, 1, 1, true,
              NURBSCoreType::Old);

   // Reconstruct mesh using patches + topology
   Array<NURBSPatch*> patches;
   mesh1.GetNURBSPatches(patches);
   const Mesh patchtopo = mesh1.NURBSExt()->GetPatchTopology();

   NURBSExtension ne(&patchtopo, patches);
   Mesh mesh2(ne);

   // Meshes should be identical
   REQUIRE(mesh1.GetNodes()->Size() > 0);
   REQUIRE(mesh1.GetNodes()->Size() == mesh2.GetNodes()->Size());

   Vector diff(*mesh1.GetNodes());
   diff -= *mesh2.GetNodes();
   const real_t error = diff.Norml2();
   REQUIRE(error == MFEM_Approx(0.0));

   // Compare weights (these are stored separately from nodes)
   REQUIRE(mesh1.NURBSExt()->GetWeights().Size() > 0);
   REQUIRE(mesh1.NURBSExt()->GetWeights().Size() ==
           mesh2.NURBSExt()->GetWeights().Size());

   Vector wdiff = mesh1.NURBSExt()->GetWeights();
   wdiff -= mesh2.NURBSExt()->GetWeights();
   const real_t werror = wdiff.Norml2();
   REQUIRE(werror == MFEM_Approx(0.0));

   // Cleanup
   for (auto *p : patches) { delete p; }
}

#ifdef MFEM_USE_HDF5
TEST_CASE("Native NURBS HDF5 round trip", "[NURBS][HDF5]")
{
   struct TestCase
   {
      const char *input;
      const char *output;
      const char *format;
      bool nc_patch;
   };

   const TestCase test = GENERATE(
                            (TestCase{"../../data/pipe-nurbs.mesh", "nurbs-v10-test.h5",
                                      "MFEM NURBS mesh v1.0", false}),
                            (TestCase{"../../miniapps/nurbs/meshes/two-squares-nurbs.mesh",
                                      "nurbs-patches-v10-test.h5", "MFEM NURBS mesh v1.0", false}),
                            (TestCase{"../../data/beam-quad-nurbs-sf.mesh", "nurbs-v11-test.h5",
                                      "MFEM NURBS mesh v1.1", false}),
                            (TestCase{"../../data/nc-nurbs3d.mesh", "nurbs-nc-v10-test.h5",
                                      "MFEM NURBS NC-patch mesh v1.0", true}));

   Mesh original(test.input, 1, 1, true,
                 NURBSCoreType::Old);
   REQUIRE(original.NURBSext != nullptr);
   REQUIRE(original.NURBSext->NonconformingPatches() == test.nc_patch);

   original.SaveNURBSHDF5(test.output);
   Mesh restored(test.output, 1, 1, true,
                 NURBSCoreType::Old);
   Mesh restored2 = Mesh::LoadFromFile(test.output, 1, 1, true,
                                       NURBSCoreType::Old);

   REQUIRE(restored.NURBSext != nullptr);
   REQUIRE(restored2.NURBSext != nullptr);
   REQUIRE(restored.NURBSext->NonconformingPatches() == test.nc_patch);
   REQUIRE(restored.Dimension() == original.Dimension());
   REQUIRE(restored.SpaceDimension() == original.SpaceDimension());
   REQUIRE(restored.GetNE() == original.GetNE());
   REQUIRE(restored.GetNBE() == original.GetNBE());
   REQUIRE(restored.NURBSext->GetNP() == original.NURBSext->GetNP());
   REQUIRE(restored.NURBSext->GetNKV() == original.NURBSext->GetNKV());
   REQUIRE(restored2.GetNE() == original.GetNE());

   Vector weight_difference = restored.NURBSext->GetWeights();
   weight_difference -= original.NURBSext->GetWeights();
   REQUIRE(weight_difference.Normlinf() == MFEM_Approx(0.0));

   Vector node_difference = *restored.GetNodes();
   node_difference -= *original.GetNodes();
   REQUIRE(node_difference.Normlinf() == MFEM_Approx(0.0));

   std::ostringstream original_text, restored_text;
   const int precision = std::numeric_limits<real_t>::max_digits10;
   original_text << std::setprecision(precision);
   restored_text << std::setprecision(precision);
   original.Print(original_text);
   restored.Print(restored_text);
   REQUIRE(original_text.str().find(std::string(test.format) + "\n") == 0);
   REQUIRE(restored_text.str() == original_text.str());

   REQUIRE(std::remove(test.output) == 0);
}
#endif

TEST_CASE("NURBSPatch skips comments while loading", "[NURBS]")
{
   SECTION("Homogeneous control points")
   {
      std::stringstream input(R"(
# before knotvectors
knotvectors
1
# before first knotvector
1 2 0 0 1 1

# before dimension
dimension
2

# before controlpoints
controlpoints
# before first control point
0.0 0.0 1.0
# before second control point
1.0 0.0 1.0
)");

      NURBSPatch patch(input);
      REQUIRE(patch.GetNKV() == 1);
      REQUIRE(patch.GetNC() == 3);
      REQUIRE(patch.GetKV(0)->GetOrder() == 1);
      REQUIRE(patch.GetKV(0)->GetNCP() == 2);
      REQUIRE(patch(0, 0) == MFEM_Approx(0.0));
      REQUIRE(patch(0, 1) == MFEM_Approx(0.0));
      REQUIRE(patch(0, 2) == MFEM_Approx(1.0));
      REQUIRE(patch(1, 0) == MFEM_Approx(1.0));
      REQUIRE(patch(1, 1) == MFEM_Approx(0.0));
      REQUIRE(patch(1, 2) == MFEM_Approx(1.0));
   }

   SECTION("Cartesian control points")
   {
      std::stringstream input(R"(
# before knotvectors
knotvectors
1
# before first knotvector
1 2 0 0 1 1

# before dimension
dimension
2

# before controlpoints
controlpoints_cartesian
# before first control point
0.0 0.0 1.0
# before second control point
2.0 4.0 0.5
)");

      NURBSPatch patch(input);
      REQUIRE(patch.GetNKV() == 1);
      REQUIRE(patch.GetNC() == 3);
      REQUIRE(patch.GetKV(0)->GetOrder() == 1);
      REQUIRE(patch.GetKV(0)->GetNCP() == 2);
      REQUIRE(patch(0, 0) == MFEM_Approx(0.0));
      REQUIRE(patch(0, 1) == MFEM_Approx(0.0));
      REQUIRE(patch(0, 2) == MFEM_Approx(1.0));
      REQUIRE(patch(1, 0) == MFEM_Approx(1.0));
      REQUIRE(patch(1, 1) == MFEM_Approx(2.0));
      REQUIRE(patch(1, 2) == MFEM_Approx(0.5));
   }
}

TEST_CASE("Location conversion check", "[NURBS]")
{

   KnotVector kv(3, Vector({0.0,
                            0.2,0.2,0.2,
                            0.5,0.5,0.5,
                            0.8,0.8,0.8,
                            1.0}));

   mfem::out<<"knotvector : ";
   kv.Print(mfem::out);

   constexpr int samples = 31;
   for (int i = 0; i < samples; i++)
   {
      const real_t u = i/real_t(samples-1);
      const int ks = kv.GetSpan (u);
      REQUIRE( ((kv[ks] <= u) && (u <= kv[ks+1])) );
      const real_t xi = kv.GetRefPoint(u, ks);
      REQUIRE( ((0.0 <= xi) && (xi <= 1.0)) );
      const real_t un = kv.GetKnotLocation(xi,ks);
      REQUIRE((un - u) == MFEM_Approx(0.0));

      mfem::out<<i<<" : "<<ks<<" ";
      mfem::out<<kv[ks] <<" "<<u<<" "<<kv[ks+1]<<" : ";
      mfem::out<<u<<" "<<un<<" = "<<un -u<<std::endl;
   }

   for (int i = 0; i < kv.Size(); i++)
   {
      const real_t u = kv[i];
      const int ks = kv.GetSpan (u);
      REQUIRE( ((kv[ks] <= u) && (u <= kv[ks+1])) );
      const real_t xi = kv.GetRefPoint(u, ks);
      REQUIRE( ((0.0 <= xi) && (xi <= 1.0)) );
      const real_t un = kv.GetKnotLocation(xi,ks);
      REQUIRE((un - u) == MFEM_Approx(0.0));

      mfem::out<<i<<" : "<<ks<<" ";
      mfem::out<<kv[ks] <<" "<<u<<" "<<kv[ks+1]<<" : ";
      mfem::out<<u<<" "<<un<<" = "<<un -u<<std::endl;
   }

   KnotVector kv2(1, Vector({0.0, 1.0/3.0, 2.0/3.0, 1.0}));
   mfem::out<<"knotvector2 : ";
   kv2.Print(mfem::out);

   for (int i = 0; i < samples; i++)
   {
      const real_t u = i/real_t(samples-1);
      const int ks = kv2.GetSpan (u);
      REQUIRE( ((kv2[ks] <= u) && (u <= kv2[ks+1])) );
      const real_t xi = kv2.GetRefPoint(u, ks);
      REQUIRE( ((0.0 <= xi) && (xi <= 1.0)) );
      const real_t un = kv2.GetKnotLocation(xi,ks);
      REQUIRE((un - u) == MFEM_Approx(0.0));

      mfem::out<<i<<" : "<<ks<<" ";
      mfem::out<<kv2[ks] <<" "<<u<<" "<<kv2[ks+1]<<" : ";
      mfem::out<<u<<" "<<un<<" = "<<un -u<<std::endl;
   }

   for (int i = 0; i < kv2.Size(); i++)
   {
      const real_t u = kv2[i];
      const int ks = kv2.GetSpan (u);
      REQUIRE( ((kv2[ks] <= u) && (u <= kv2[ks+1])) );
      const real_t xi = kv2.GetRefPoint(u, ks);
      REQUIRE( ((0.0 <= xi) && (xi <= 1.0)) );
      const real_t un = kv2.GetKnotLocation(xi,ks);
      REQUIRE((un - u) == MFEM_Approx(0.0));

      mfem::out<<i<<" : "<<ks<<" ";
      mfem::out<<kv2[ks] <<" "<<u<<" "<<kv2[ks+1]<<" : ";
      mfem::out<<u<<" "<<un<<" = "<<un -u<<std::endl;
   }

}

TEST_CASE("Greville, Botella and Demko points", "[NURBS]")
{

   Vector xi;
   for ( int p = 1; p <= 9; p++)
   {
      mfem::out<<"Order : "<<p<<std::endl;
      KnotVector kvp(p, Vector({0., 1.}));
      mfem::out<<"Knotvector : "; kvp.Print(mfem::out);

      kvp.GetGreville(xi);
      mfem::out<<"Greville points : "; xi.Print(mfem::out,999);

      kvp.GetBotella(xi);
      mfem::out<<"Botella  points : "; xi.Print(mfem::out,999);

      kvp.GetDemko(xi);
      mfem::out<<"Demko    points : "; xi.Print(mfem::out,999);
   }

   KnotVector kv(3, Vector({0.0, 0.3, 0.3, 0.3, 0.6, 1.0}));

   mfem::out<<"Knotvector : "; kv.Print(mfem::out);

   // Greville
   Vector greville(kv.GetNCP());
   for (int i = 0; i < kv.GetNCP(); i++)
   {
      greville[i] = kv.GetGreville(i);
   }
   mfem::out<<"Greville points : "; greville.Print(mfem::out, 32);

   Vector gref({0.0,0.1,0.2,0.3,0.4,19./30,26./30, 1.0});
   for (int i = 0; i < kv.GetNCP(); i++)
   {
      REQUIRE((greville[i] - gref[i]) == MFEM_Approx(0.0));
   }

   // Botella
   Vector botella(kv.GetNCP());
   for (int i = 0; i < kv.GetNCP(); i++)
   {
      botella[i] = kv.GetBotella(i);
   }
   mfem::out<<"Botella  points : "; botella.Print(mfem::out, 32);

   Vector bref({0.0,0.1,0.2,0.3,
                0.444007481526490333,
                0.626666666666666594,
                0.828131261741523739, 1.0});
   for (int i = 0; i < kv.GetNCP(); i++)
   {
      REQUIRE((botella[i] - bref[i]) == MFEM_Approx(0.0));
   }

   // Demko
   Vector demko(kv.GetNCP());
   for (int i = 0; i < kv.GetNCP(); i++)
   {
      demko[i] = kv.GetDemko(i);
   }
   mfem::out<<"Demko    points : "; demko.Print(mfem::out, 32);

   Vector dref({0.0,0.075,0.225,0.3,
                0.406122105546614987,
                0.621569465634039919,
                0.87385648854468001,1.0});
   for (int i = 0; i < kv.GetNCP(); i++)
   {
      REQUIRE((demko[i] - dref[i]) == MFEM_Approx(0.0,1e-9,1e-9));
   }

   // Chebyshev spline
   Vector a(kv.GetNCP());
   Vector x(kv.GetNCP());
   for ( int i = 0; i <x.Size(); i++)
   {
      x[i] = std::pow(-1.0, i);
   }
   kv.GetInterpolant(x, demko, a);
   mfem::out<<"Chebyshev spline coeff : "; a.Print(mfem::out, 32);

   Vector aref({1.0, -5.0, 5.0, -1.0,
                3.24079982256718635,
                -5.51623733136825933,
                3.75648721902370486, -1.0});
   for (int i = 0; i < kv.GetNCP(); i++)
   {
      REQUIRE((a[i] - aref[i]) == MFEM_Approx(0.0));
   }

   mfem::out<<"Chebyshev spline \n";
   kv.PrintFunction(mfem::out, a, 21);
}

TEST_CASE("NURBS knotvector orientation", "[NURBS]")
{
   // This will fail to load without CorrectPatchTopoOrientations
   auto mesh_fname = "../../miniapps/nurbs/meshes/3patch-nurbs-flipedge.mesh";
   Mesh mesh(mesh_fname, 1, 1, true,
                  NURBSCoreType::Old);
   REQUIRE(mesh.NURBSExt()->CheckPatches());
}

TEST_CASE("NURBS NC-patch mesh loading", "[NURBS]")
{
   auto mesh_fname = GENERATE("../../data/nc3-nurbs.mesh",
                              "../../data/nc-nurbs3d.mesh");

   Mesh mesh(mesh_fname, 1, 1, true,
                  NURBSCoreType::Old);
   const int dim = mesh.Dimension();
   const int ne = dim == 2 ? 6 : 24;
   REQUIRE(mesh.GetNE() == ne);

   mesh.NURBSUniformRefinement();
   REQUIRE(mesh.GetNE() == ne * std::pow(2, dim));
}

TEST_CASE("NURBS 1D variable-order mesh load", "[NURBS]")
{
   auto mesh_fname = GENERATE("../../data/nurbs-segments2d.mesh",
                              "../../data/nurbs-segments3d.mesh",
                              "../../data/nurbs-segments2d-patches.mesh",
                              "../../data/nurbs-segments3d-patches.mesh",
                              "../../data/nurbs-segments2d-patches-multispan.mesh");

   // Set up hard-coded expected values based on the input meshes.
   // This should be easy to update as needed.
   struct ExpectedSizes
   {
      int phys_dim, ne, nv, nkv;
      Array<int> orders, ncp;
   };

   const auto expected = [&]() -> ExpectedSizes
   {
      ExpectedSizes e;

      const bool is_2d = (std::string(mesh_fname).find("2d") != std::string::npos);
      e.phys_dim       = is_2d ? 2 : 3;

      if (std::string(mesh_fname).find("multispan") != std::string::npos)
      {
         // multispan: 4 input segments w/ 9 elements, 13 vertices
         e.ne     = 9;
         e.nv     = 13;
         e.nkv    = 4;
         e.orders = Array<int>({1, 2, 3, 4});
         e.ncp    = Array<int>({4, 4, 6, 5});
      }
      else
      {
         // standard: 3 elements, 6 vertices
         e.ne     = 3;
         e.nv     = 6;
         e.nkv    = 3;
         e.orders = Array<int>({1, 2, 3});
         e.ncp    = Array<int>({2, 3, 4});
      }

      return e;
   }();

   Mesh mesh(mesh_fname, 1, 0, true,
                  NURBSCoreType::Old);

   // Basic mesh properties
   REQUIRE(mesh.Dimension() == 1);
   REQUIRE(mesh.SpaceDimension() == expected.phys_dim);

   REQUIRE(mesh.GetNE() == expected.ne);
   REQUIRE(mesh.GetNV() == expected.nv);

   // NURBS extension must be present and 1D
   REQUIRE(mesh.NURBSExt() != nullptr);
   REQUIRE(mesh.NURBSExt()->Dimension() == 1);

   // Check that we have the expected number of knotvectors
   const int n_kv = mesh.NURBSExt()->GetNKV();
   REQUIRE(n_kv == expected.nkv);

   const Array<int> &orders = mesh.NURBSExt()->GetOrders();
   REQUIRE(orders.Size() == n_kv);

   // Validate each KnotVector's order and number of control points.
   for (int i = 0; i < n_kv; i++)
   {
      const KnotVector *kv = mesh.NURBSExt()->GetKnotVector(i);
      REQUIRE(kv != nullptr);

      const int o   = kv->GetOrder();
      const int ncp = kv->GetNCP();

      bool matched = false;
      for (int j = 0; j < expected.orders.Size(); ++j)
      {
         if (o == expected.orders[j] && ncp == expected.ncp[j])
         {
            matched = true;
            break;
         }
      }
      REQUIRE(matched);
   }

   // Additionally, exercise degree elevation and ensure basic invariants hold
   {
      const int max_order = orders.Max();
      mesh.DegreeElevate(max_order, max_order);

      REQUIRE(mesh.NURBSExt() != nullptr);
      REQUIRE(mesh.Dimension() == 1);
      REQUIRE(mesh.SpaceDimension() == expected.phys_dim);
      REQUIRE(mesh.NURBSExt()->Dimension() == 1);

      const Array<int> &new_orders = mesh.NURBSExt()->GetOrders();
      REQUIRE(new_orders.Size() == orders.Size());
      for (int i = 0; i < new_orders.Size(); ++i)
      {
         REQUIRE(new_orders[i] == max_order);
      }
   }
}

TEST_CASE("NURBS 1D shared KnotVector in patches", "[NURBS]")
{
   auto RequireSameKnotVector = [](const KnotVector &a, const KnotVector &b)
   {
      REQUIRE(a.GetOrder() == b.GetOrder());
      REQUIRE(a.GetNCP() == b.GetNCP());
      REQUIRE(a.Size() == b.Size());
      for (int i = 0; i < a.Size(); i++)
      {
         REQUIRE( (a[i]-b[i]) == MFEM_Approx(0.));
      }
   };

   SECTION("Same orientation")
   {
      const auto mesh_fname = "./data/nurbs-segments-same-orientation.mesh";
      Mesh mesh(mesh_fname, 1, 0, true,
                  NURBSCoreType::Old);

      REQUIRE(mesh.NURBSExt() != nullptr);
      REQUIRE(mesh.Dimension() == 1);
      REQUIRE(mesh.SpaceDimension() == 2);
      REQUIRE(mesh.NURBSExt()->GetNP() == 2);
      REQUIRE(mesh.NURBSExt()->GetNKV() == 1);

      const KnotVector *unique_kv = mesh.NURBSExt()->GetKnotVector(0);
      REQUIRE(unique_kv != nullptr);

      Array<const KnotVector *> pkv0, pkv1;
      mesh.NURBSExt()->GetPatchKnotVectors(0, pkv0);
      mesh.NURBSExt()->GetPatchKnotVectors(1, pkv1);
      REQUIRE(pkv0.Size() == 1);
      REQUIRE(pkv1.Size() == 1);

      RequireSameKnotVector(*unique_kv, *pkv0[0]);
      RequireSameKnotVector(*unique_kv, *pkv1[0]);
      RequireSameKnotVector(*pkv0[0], *pkv1[0]);
   }

   SECTION("Opposite orientation")
   {
      const auto mesh_fname = "./data/nurbs-segments-opposite-orientation.mesh";
      Mesh mesh(mesh_fname, 1, 0, true,
                  NURBSCoreType::Old);

      REQUIRE(mesh.NURBSExt() != nullptr);
      REQUIRE(mesh.Dimension() == 1);
      REQUIRE(mesh.SpaceDimension() == 2);
      REQUIRE(mesh.NURBSExt()->GetNP() == 2);
      REQUIRE(mesh.NURBSExt()->GetNKV() == 1);

      const KnotVector *unique_kv = mesh.NURBSExt()->GetKnotVector(0);
      REQUIRE(unique_kv != nullptr);

      Array<const KnotVector *> pkv0, pkv1;
      mesh.NURBSExt()->GetPatchKnotVectors(0, pkv0);
      mesh.NURBSExt()->GetPatchKnotVectors(1, pkv1);
      REQUIRE(pkv0.Size() == 1);
      REQUIRE(pkv1.Size() == 1);

      RequireSameKnotVector(*unique_kv, *pkv0[0]);

      KnotVector flipped(*unique_kv);
      flipped.Flip();
      RequireSameKnotVector(flipped, *pkv1[0]);
   }
}

TEST_CASE("NURBS NC-patch large meshes", "[MFEMData][NURBS]")
{
   auto mesh_fname = GENERATE("bricks2D.mesh",
                              "schwarz2D.mesh",
                              "schwarz3D.mesh");

   const std::string & fpath = (mfem_data_dir + "/nurbs/nc_patch/");

   Mesh mesh(fpath + mesh_fname, 1, 1, true,
                  NURBSCoreType::Old);
   const int dim = mesh.Dimension();
   const int ne = mesh.GetNE();

   mesh.NURBSUniformRefinement();
   REQUIRE(mesh.GetNE() == ne * std::pow(2, dim));
}

// ---------------------------------------------------------------------------
// C^{p-1} periodic NURBS spaces, NURBSExtension::ConnectBoundaries(.., true)
// ---------------------------------------------------------------------------
namespace nurbs_periodic
{

// Unit segment, square and cube with the identity geometry. Boundary
// attributes: segment 1 (x=0), 2 (x=1); square 1 (y=0), 2 (y=1), 3 (x=0),
// 4 (x=1); cube 1 (z=0), 2 (z=1), 3 (y=0), 5 (y=1), 4 (x=1), 6 (x=0).
// If 'permuted' is true, the element vertices are rotated, so that the patch
// directions differ from the physical ones and one knot vector is flipped
// with respect to the patch (kvdir = -1).
std::string MeshString(int dim, bool permuted)
{
   std::ostringstream s;
   s << "MFEM NURBS mesh v1.0\n\ndimension\n" << dim << "\n\n";
   if (dim == 1)
   {
      s << "elements\n1\n" << (permuted ? "1 1 1 0\n" : "1 1 0 1\n")
        << "\nboundary\n2\n1 0 0\n2 0 1\n\nedges\n1\n0 0 1\n\nvertices\n2\n\n"
        << "knotvectors\n1\n1 2 0 0 1 1\n\nweights\n1\n1\n\n"
        << "FiniteElementSpace\nFiniteElementCollection: NURBS1\nVDim: 1\n"
        << "Ordering: 1\n\n0\n1\n";
   }
   else if (dim == 2)
   {
      s << "elements\n1\n" << (permuted ? "1 3 1 2 3 0\n" : "1 3 0 1 2 3\n")
        << "\nboundary\n4\n1 1 0 1\n2 1 2 3\n3 1 3 0\n4 1 1 2\n\n"
        << "edges\n4\n0 0 1\n0 3 2\n1 0 3\n1 1 2\n\nvertices\n4\n\n"
        << "knotvectors\n2\n1 2 0 0 1 1\n1 2 0 0 1 1\n\n"
        << "weights\n1\n1\n1\n1\n\n"
        << "FiniteElementSpace\nFiniteElementCollection: NURBS1\nVDim: 2\n"
        << "Ordering: 1\n\n0 0\n1 0\n1 1\n0 1\n";
   }
   else
   {
      s << "elements\n1\n"
        << (permuted ? "1 5 1 2 3 0 5 6 7 4\n" : "1 5 0 1 2 3 4 5 6 7\n")
        << "\nboundary\n6\n1 3 3 2 1 0\n2 3 4 5 6 7\n3 3 0 1 5 4\n"
        << "4 3 1 2 6 5\n5 3 2 3 7 6\n6 3 3 0 4 7\n\n"
        << "edges\n12\n0 0 1\n0 3 2\n0 4 5\n0 7 6\n1 0 3\n1 1 2\n1 4 7\n"
        << "1 5 6\n2 0 4\n2 1 5\n2 2 6\n2 3 7\n\nvertices\n8\n\n"
        << "knotvectors\n3\n1 2 0 0 1 1\n1 2 0 0 1 1\n1 2 0 0 1 1\n\n"
        << "weights\n1\n1\n1\n1\n1\n1\n1\n1\n\n"
        << "FiniteElementSpace\nFiniteElementCollection: NURBS1\nVDim: 3\n"
        << "Ordering: 1\n\n0 0 0\n1 0 0\n1 1 0\n0 1 0\n0 0 1\n1 0 1\n1 1 1\n"
        << "0 1 1\n";
   }
   return s.str();
}

// Make a NURBS mesh with N elements per direction. If 'nonuniform' is true,
// the interior knots are perturbed (different in each direction).
Mesh *MakeMesh(int dim, int N, bool permuted, bool nonuniform)
{
   std::istringstream in(MeshString(dim, permuted));
   Mesh *mesh = new Mesh(in, 1, 1, true,
                  NURBSCoreType::Old);
   const int nkv = mesh->NURBSExt()->GetNKV();
   Array<Vector *> knots(nkv);
   for (int k = 0; k < nkv; k++)
   {
      knots[k] = new Vector(N-1);
      for (int i = 1; i < N; i++)
      {
         real_t t = real_t(i)/N;
         if (nonuniform) { t += 0.3/N*std::sin(2.0*M_PI*(k+1)*t + k); }
         (*knots[k])(i-1) = t;
      }
   }
   mesh->KnotInsert(knots);
   for (int k = 0; k < nkv; k++) { delete knots[k]; }
   return mesh;
}

// Default master/slave pairs: all directions periodic.
void AllPeriodic(int dim, Array<int> &master, Array<int> &slave)
{
   if (dim == 1) { master = Array<int>({1}); slave = Array<int>({2}); }
   if (dim == 2) { master = Array<int>({1, 3}); slave = Array<int>({2, 4}); }
   if (dim == 3)
   {
      master = Array<int>({1, 3, 6});
      slave = Array<int>({2, 5, 4});
   }
}

// n-th derivative, with respect to the parametric (knot) coordinate of patch
// direction 'dir', of the field x in element e at the reference point xi.
real_t ParamDeriv(FiniteElementSpace &fes, const Vector &x, int e,
                  const real_t *xi, int dir, int n)
{
   const int dim = fes.GetMesh()->Dimension();
   const NURBSFiniteElement *fe =
      dynamic_cast<const NURBSFiniteElement *>(fes.GetFE(e));
   REQUIRE(fe != nullptr);
   const Array<const KnotVector *> &kv = fe->KnotVectors();
   const int *ijk = fe->GetIJK();
   Vector s[3];
   int np[3] = {1, 1, 1};
   for (int d = 0; d < dim; d++)
   {
      const int p = kv[d]->GetOrder();
      const int m = (d == dir) ? n : 0;
      np[d] = p + 1;
      s[d].SetSize(p + 1);
      if (m == 0) { kv[d]->CalcShape(s[d], ijk[d], xi[d]); }
      else if (m == 1) { kv[d]->CalcDShape(s[d], ijk[d], xi[d]); }
      else { kv[d]->CalcDnShape(s[d], m, ijk[d], xi[d]); }
      const real_t h = (*kv[d])[ijk[d]+p+1] - (*kv[d])[ijk[d]+p];
      s[d] *= 1.0/std::pow(h, m);
   }
   for (int d = dim; d < 3; d++) { s[d].SetSize(1); s[d] = 1.0; }

   Array<int> dofs;
   fes.GetElementDofs(e, dofs);
   real_t val = 0.0;
   for (int k = 0, o = 0; k < np[2]; k++)
      for (int j = 0; j < np[1]; j++)
         for (int i = 0; i < np[0]; i++, o++)
         {
            val += x(dofs[o])*s[0](i)*s[1](j)*s[2](k);
         }
   return val;
}

// Largest relative mismatch over the seams of all periodic patch directions
// (directions with an unclamped knot vector, or all directions if 'all' is
// true) of the derivatives of order 'n', for the field x. Returns -1 if no
// periodic direction was found.
real_t SeamMismatch(FiniteElementSpace &fes, const Vector &x, int n,
                    bool all = false)
{
   const int dim = fes.GetMesh()->Dimension();
   const int ne = fes.GetNE();
   real_t err = -1.0, scale = 0.0;

   // IJK of each element
   std::map<std::array<int,3>, int> ijk2el;
   for (int e = 0; e < ne; e++)
   {
      const NURBSFiniteElement *fe =
         dynamic_cast<const NURBSFiniteElement *>(fes.GetFE(e));
      std::array<int,3> key = {0, 0, 0};
      for (int d = 0; d < dim; d++) { key[d] = fe->GetIJK()[d]; }
      ijk2el[key] = e;
   }

   const NURBSFiniteElement *fe0 =
      dynamic_cast<const NURBSFiniteElement *>(fes.GetFE(0));
   const Array<const KnotVector *> kv(fe0->KnotVectors());
   std::mt19937 gen(123);
   std::uniform_real_distribution<real_t> uni(0.0, 1.0);

   for (int dir = 0; dir < dim; dir++)
   {
      if (!all && !kv[dir]->IsPeriodic()) { continue; }
      err = std::max(err, 0.0);
      const int last = kv[dir]->GetNKS() - 1;
      for (auto &it : ijk2el)
      {
         if (it.first[dir] != 0) { continue; }
         std::array<int,3> key1 = it.first;
         key1[dir] = last;
         REQUIRE(ijk2el.count(key1) == 1);
         const int e0 = it.second, e1 = ijk2el[key1];
         for (int t = 0; t < 2; t++)
         {
            real_t xi0[3], xi1[3];
            for (int d = 0; d < dim; d++) { xi0[d] = xi1[d] = uni(gen); }
            xi0[dir] = 0.0;
            xi1[dir] = 1.0;
            const real_t v0 = ParamDeriv(fes, x, e0, xi0, dir, n);
            const real_t v1 = ParamDeriv(fes, x, e1, xi1, dir, n);
            err = std::max(err, std::abs(v0 - v1));
            scale = std::max(scale, std::max(std::abs(v0), std::abs(v1)));
         }
      }
   }
   return (err > 0.0 && scale > 0.0) ? err/scale : err;
}

// Cardinal (uniform) B-spline of degree 2 with support [0,3].
real_t CardinalQuadratic(real_t s)
{
   if (s < 0.0 || s > 3.0) { return 0.0; }
   if (s < 1.0) { return 0.5*s*s; }
   if (s < 2.0) { return 0.5*(-2.0*s*s + 6.0*s - 3.0); }
   return 0.5*(3.0 - s)*(3.0 - s);
}

// Local integrator for (Delta u, Delta v), using CalcPhysLaplacian.
class BiharmonicIntegrator : public BilinearFormIntegrator
{
public:
   void AssembleElementMatrix(const FiniteElement &el,
                              ElementTransformation &T,
                              DenseMatrix &elmat) override
   {
      const int nd = el.GetDof();
      Vector lap(nd);
      elmat.SetSize(nd);
      elmat = 0.0;
      const IntegrationRule &ir =
         IntRules.Get(el.GetGeomType(), 2*el.GetOrder() + 2);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         T.SetIntPoint(&ip);
         el.CalcPhysLaplacian(T, lap);
         AddMult_a_VVt(ip.weight*T.Weight(), lap, elmat);
      }
   }
};

} // namespace nurbs_periodic

TEST_CASE("NURBS periodic knot vector", "[NURBS][NURBSPeriodic]")
{
   auto check = [](int p, const Vector &interior)
   {
      // Clamped knot vector with the given interior knots (incl. 0 and 1)
      const int N = interior.Size() - 1;
      Vector k(N + 2*p + 1);
      for (int i = 0; i < p; i++) { k(i) = interior(0); k(N+p+1+i) = interior(N); }
      for (int i = 0; i <= N; i++) { k(p+i) = interior(i); }
      KnotVector kv(p, k);
      const int ncp = kv.GetNCP(), ne = kv.GetNE();
      REQUIRE(ncp == N + p);
      REQUIRE(!kv.IsPeriodic());

      KnotVector kvf(kv);
      kvf.Flip();

      kv.MakePeriodic();
      REQUIRE(kv.IsPeriodic());
      REQUIRE(kv.GetNCP() == ncp);
      REQUIRE(kv.GetNE() == ne);
      REQUIRE(kv.Size() == k.Size());
      // Interior knots unchanged
      for (int i = 0; i <= N; i++) { REQUIRE(kv[p+i] == interior(i)); }
      // Ghost knots: periodic extension of the interior spacing
      for (int m = 1; m <= p; m++)
      {
         const real_t hl = kv[p-m+1] - kv[p-m];
         const real_t hl_ref = interior(N-m+1) - interior(N-m);
         REQUIRE(hl == MFEM_Approx(hl_ref));
         const real_t hr = kv[N+p+m] - kv[N+p+m-1];
         const real_t hr_ref = interior(m) - interior(m-1);
         REQUIRE(hr == MFEM_Approx(hr_ref));
      }
      // A copy keeps the flag
      KnotVector kvc(kv);
      REQUIRE(kvc.IsPeriodic());
      // Flipping commutes with unclamping
      kvf.MakePeriodic();
      KnotVector kvp(kv);
      kvp.Flip();
      for (int i = 0; i < kv.Size(); i++) { REQUIRE(kvp[i] == MFEM_Approx(kvf[i])); }
   };

   for (int p = 1; p <= 4; p++)
   {
      // Uniform, 6 elements
      Vector u(7);
      for (int i = 0; i <= 6; i++) { u(i) = i/6.0; }
      check(p, u);
      // Non-uniform, 6 elements
      Vector nu({0.0, 0.05, 0.2, 0.45, 0.6, 0.9, 1.0});
      check(p, nu);
   }
}

TEST_CASE("NURBS periodic smoothness across the seam", "[NURBS][NURBSPeriodic]")
{
   using namespace nurbs_periodic;
   const int dim = GENERATE(1, 2, 3);
   const int p = GENERATE(2, 3, 4);
   const bool permuted = GENERATE(false, true);
   const bool nonuniform = GENERATE(false, true);
   const int N = (dim == 3) ? 5 : 7;
   CAPTURE(dim, p, permuted, nonuniform);

   std::unique_ptr<Mesh> mesh(MakeMesh(dim, N, permuted, nonuniform));
   Array<int> master, slave;
   AllPeriodic(dim, master, slave);

   for (bool smooth : {true, false})
   {
      NURBSFECollection fec(p);
      NURBSExtension *ext = new NURBSExtension(mesh->NURBSExt(), p);
      ext->ConnectBoundaries(master, slave, smooth);
      REQUIRE(ext->IsPeriodicSmooth() == smooth);
      FiniteElementSpace fes(mesh.get(), ext, &fec);

      // True dof count per periodic direction: N (smooth), N+p-1 (C0)
      REQUIRE(fes.GetNDofs() == std::pow(smooth ? N : N + p - 1, dim));

      GridFunction x(&fes);
      x.Randomize(1);

      // Sanity check of ParamDeriv against GridFunction::GetValue
      {
         IntegrationPoint ip;
         ip.Set3(0.3, 0.6, 0.8);
         real_t xi[3] = {0.3, 0.6, 0.8};
         const int e = fes.GetNE()/2;
         REQUIRE(ParamDeriv(fes, x, e, xi, 0, 0) ==
                 MFEM_Approx(x.GetValue(e, ip)));
      }

      if (smooth)
      {
         // Value and derivatives up to p-1 match across the seam ...
         for (int n = 0; n < p; n++)
         {
            CAPTURE(n);
            REQUIRE(SeamMismatch(fes, x, n) < 1e-11);
         }
         // ... but the p-th derivative generally does not.
         REQUIRE(SeamMismatch(fes, x, p) > 1e-6);
      }
      else
      {
         // C0: values match, first derivatives do not
         REQUIRE(SeamMismatch(fes, x, 0, true) < 1e-11);
         REQUIRE(SeamMismatch(fes, x, 1, true) > 1e-6);
      }
   }
}

TEST_CASE("NURBS periodic basis", "[NURBS][NURBSPeriodic]")
{
   using namespace nurbs_periodic;

   SECTION("Partition of unity and dof counts")
   {
      const int dim = GENERATE(1, 2, 3);
      const int p = GENERATE(2, 3);
      const bool permuted = GENERATE(false, true);
      const int N = 5;
      CAPTURE(dim, p, permuted);
      std::unique_ptr<Mesh> mesh(MakeMesh(dim, N, permuted, true));

      // Fully periodic: N^dim true dofs
      {
         Array<int> master, slave;
         AllPeriodic(dim, master, slave);
         NURBSFECollection fec(p);
         NURBSExtension *ext = new NURBSExtension(mesh->NURBSExt(), p);
         ext->ConnectBoundaries(master, slave, true);
         FiniteElementSpace fes(mesh.get(), ext, &fec);
         REQUIRE(fes.GetNDofs() == std::pow(N, dim));

         GridFunction one(&fes);
         one = 1.0;
         std::mt19937 gen(7);
         std::uniform_real_distribution<real_t> uni(0.0, 1.0);
         for (int e = 0; e < fes.GetNE(); e++)
         {
            IntegrationPoint ip;
            ip.Set3(uni(gen), uni(gen), uni(gen));
            REQUIRE(one.GetValue(e, ip) == MFEM_Approx(1.0));
         }
      }

      // Periodic in one direction only (dim > 1)
      if (dim > 1)
      {
         Array<int> master(1), slave(1);
         master[0] = (dim == 2) ? 3 : 1;
         slave[0] = (dim == 2) ? 4 : 2;
         NURBSFECollection fec(p);
         NURBSExtension *ext = new NURBSExtension(mesh->NURBSExt(), p);
         ext->ConnectBoundaries(master, slave, true);
         FiniteElementSpace fes(mesh.get(), ext, &fec);
         REQUIRE(fes.GetNDofs() == N*std::pow(N + p, dim - 1));

         int nper = 0;
         Array<const KnotVector *> kv;
         ext->GetPatchKnotVectors(0, kv);
         for (int d = 0; d < dim; d++) { nper += kv[d]->IsPeriodic(); }
         REQUIRE(nper == 1);
      }
   }

   SECTION("1D quadratic basis, cahnHil Fig. 1")
   {
      const int N = 4, p = 2;
      std::unique_ptr<Mesh> mesh(MakeMesh(1, N, false, false));
      Array<int> master({1}), slave({2});
      NURBSFECollection fec(p);
      NURBSExtension *ext = new NURBSExtension(mesh->NURBSExt(), p);
      ext->ConnectBoundaries(master, slave, true);
      FiniteElementSpace fes(mesh.get(), ext, &fec);
      REQUIRE(fes.GetNDofs() == N);

      const real_t h = 1.0/N;
      Array<int> shift_used(N);
      shift_used = 0;
      for (int k = 0; k < N; k++)
      {
         GridFunction phi(&fes);
         phi = 0.0;
         phi(k) = 1.0;
         // Find the shift s such that phi(x) = sum_m M(x/h - s + m N)
         int found = -1;
         for (int s = 0; s < N && found < 0; s++)
         {
            real_t err = 0.0;
            for (int e = 0; e < N; e++)
            {
               for (real_t t : {0.0, 0.25, 0.5, 0.75, 1.0})
               {
                  IntegrationPoint ip;
                  ip.x = t;
                  const real_t xp = (e + t)*h; // identity geometry
                  real_t ref = 0.0;
                  for (int m = -2; m <= 2; m++)
                  {
                     ref += CardinalQuadratic(xp/h - s + m*N);
                  }
                  err = std::max(err, std::abs(phi.GetValue(e, ip) - ref));
               }
            }
            if (err < 1e-12) { found = s; }
         }
         REQUIRE(found >= 0);
         shift_used[found]++;
      }
      for (int s = 0; s < N; s++) { REQUIRE(shift_used[s] == 1); }

      // A few explicit values of the basis function that wraps around the
      // seam (B_0 + B_N), on the knots -2h, -h, 0, h, .., 1+2h: it is 1/2 at
      // x = 0, 1/8 at x = h/2, 0 at x = 3h/2, 1/8 at x = 1 - 3h/2, 3/4 at
      // x = 1 - h/2 and 1/2 at x = 1.
      auto value = [&](const GridFunction &f, int e, real_t t)
      {
         IntegrationPoint ip;
         ip.x = t;
         return f.GetValue(e, ip);
      };
      int kwrap = -1;
      for (int k = 0; k < N; k++)
      {
         GridFunction phi(&fes);
         phi = 0.0;
         phi(k) = 1.0;
         if (std::abs(value(phi, 0, 0.0) - 0.5) < 1e-12 &&
             std::abs(value(phi, 0, 0.5) - 0.125) < 1e-12)
         {
            REQUIRE(kwrap == -1);
            kwrap = k;
         }
      }
      REQUIRE(kwrap >= 0);
      GridFunction phi(&fes);
      phi = 0.0;
      phi(kwrap) = 1.0;
      REQUIRE(value(phi, 1, 0.5) == MFEM_Approx(0.0));
      REQUIRE(value(phi, N-2, 0.5) == MFEM_Approx(0.125));
      REQUIRE(value(phi, N-1, 0.5) == MFEM_Approx(0.75));
      REQUIRE(value(phi, N-1, 1.0) == MFEM_Approx(0.5));
   }
}

TEST_CASE("NURBS periodic H2 convergence", "[NURBS][NURBSPeriodic]")
{
   using namespace nurbs_periodic;
   const int p = GENERATE(2, 3);
   CAPTURE(p);

   auto u_exact = [](const Vector &x)
   {
      return std::sin(2*M_PI*x(0))*std::sin(2*M_PI*x(1)) + std::cos(2*M_PI*x(0));
   };
   auto lap_exact = [](const Vector &x)
   {
      const real_t k2 = 4*M_PI*M_PI;
      return -2*k2*std::sin(2*M_PI*x(0))*std::sin(2*M_PI*x(1))
             - k2*std::cos(2*M_PI*x(0));
   };
   auto f_exact = [&](const Vector &x)
   {
      const real_t k4 = std::pow(2*M_PI, 4);
      // Delta^2 u + u
      return 4*k4*std::sin(2*M_PI*x(0))*std::sin(2*M_PI*x(1))
             + k4*std::cos(2*M_PI*x(0)) + u_exact(x);
   };
   FunctionCoefficient u_coef(u_exact), f_coef(f_exact);

   const int nref = 3;
   Vector errL2(nref), errH2(nref);
   for (int r = 0; r < nref; r++)
   {
      const int N = 8 << r;
      std::unique_ptr<Mesh> mesh(MakeMesh(2, N, false, false));
      Array<int> master({1, 3}), slave({2, 4});
      NURBSFECollection fec(p);
      NURBSExtension *ext = new NURBSExtension(mesh->NURBSExt(), p);
      ext->ConnectBoundaries(master, slave, true);
      FiniteElementSpace fes(mesh.get(), ext, &fec);
      REQUIRE(fes.GetNDofs() == N*N);

      BilinearForm a(&fes);
      a.AddDomainIntegrator(new BiharmonicIntegrator);
      a.AddDomainIntegrator(new MassIntegrator);
      a.Assemble();
      a.Finalize();
      LinearForm b(&fes);
      b.AddDomainIntegrator(new DomainLFIntegrator(f_coef, 2*p + 4, 0));
      b.Assemble();

      GridFunction x(&fes);
      x = 0.0;
      GSSmoother M(a.SpMat());
      PCG(a.SpMat(), M, b, x, 0, 20000, 1e-28, 0.0);

      errL2(r) = x.ComputeL2Error(u_coef);

      // ||Delta(u - u_h)||_L2
      real_t e2 = 0.0;
      Array<int> dofs;
      Vector lap, xe, pt;
      for (int e = 0; e < fes.GetNE(); e++)
      {
         const FiniteElement *fe = fes.GetFE(e);
         ElementTransformation *T = fes.GetElementTransformation(e);
         fes.GetElementDofs(e, dofs);
         x.GetSubVector(dofs, xe);
         lap.SetSize(fe->GetDof());
         const IntegrationRule &ir =
            IntRules.Get(fe->GetGeomType(), 2*p + 4);
         for (int q = 0; q < ir.GetNPoints(); q++)
         {
            const IntegrationPoint &ip = ir.IntPoint(q);
            T->SetIntPoint(&ip);
            fe->CalcPhysLaplacian(*T, lap);
            T->Transform(ip, pt);
            const real_t d = lap*xe - lap_exact(pt);
            e2 += ip.weight*T->Weight()*d*d;
         }
      }
      errH2(r) = std::sqrt(e2);
   }

   // Expected: L2 rate min(p+1, 2(p-1)), H2 rate p-1
   const real_t rL2 = std::log2(errL2(nref-2)/errL2(nref-1));
   const real_t rH2 = std::log2(errH2(nref-2)/errH2(nref-1));
   mfem::out << "p = " << p << ": L2 errors " << errL2(0) << " " << errL2(1)
             << " " << errL2(2) << " rate " << rL2 << "; H2 errors "
             << errH2(0) << " " << errH2(1) << " " << errH2(2) << " rate "
             << rH2 << std::endl;
   REQUIRE(rL2 > std::min(p + 1, 2*(p - 1)) - 0.2);
   REQUIRE(rH2 > (p - 1) - 0.2);
}

TEST_CASE("NURBS periodic field transfer", "[NURBS][NURBSPeriodic]")
{
   using namespace nurbs_periodic;
   const int dim = GENERATE(1, 2, 3);
   const int p = GENERATE(2, 3);
   const bool permuted = GENERATE(false, true);
   const bool all_periodic = GENERATE(true, false);
   const int rf = GENERATE(2, 3);
   if (dim == 1 && !all_periodic) { return; }
   const int N = (dim == 3) ? 4 : 5;
   CAPTURE(dim, p, permuted, all_periodic, rf);

   Array<int> master, slave;
   if (all_periodic) { AllPeriodic(dim, master, slave); }
   else
   {
      master.SetSize(1);
      slave.SetSize(1);
      master[0] = (dim == 2) ? 3 : 1;
      slave[0] = (dim == 2) ? 4 : 2;
   }

   // Coarse mesh with non-uniform knots, fine mesh refined from it
   std::unique_ptr<Mesh> cmesh(MakeMesh(dim, N, permuted, true));
   Mesh fmesh(*cmesh);
   fmesh.NURBSUniformRefinement(rf);
   REQUIRE(fmesh.GetNE() == cmesh->GetNE()*std::pow(rf, dim));

   // Note: one FE collection per space, NURBS elements cache knot vectors.
   NURBSFECollection cfec(p), ffec(p);
   NURBSExtension *cext = new NURBSExtension(cmesh->NURBSExt(), p);
   cext->ConnectBoundaries(master, slave, true);
   FiniteElementSpace cfes(cmesh.get(), cext, &cfec);
   NURBSExtension *fext = new NURBSExtension(fmesh.NURBSExt(), p);
   fext->ConnectBoundaries(master, slave, true);
   FiniteElementSpace ffes(&fmesh, fext, &ffec);

   GridFunction xc(&cfes), xf(&ffes);
   xc.Randomize(5);
   fext->KnotInsertionTransfer(*cext, xc, xf);

   // Compare at random points of each fine element
   std::mt19937 gen(11);
   std::uniform_real_distribution<real_t> uni(0.0, 1.0);
   const int npts = 3*ffes.GetNE();
   DenseMatrix pts(dim, npts);
   Vector fvals(npts), x;
   for (int e = 0, n = 0; e < ffes.GetNE(); e++)
   {
      for (int q = 0; q < 3; q++, n++)
      {
         IntegrationPoint ip;
         ip.Set3(uni(gen), uni(gen), uni(gen));
         fmesh.GetElementTransformation(e)->Transform(ip, x);
         pts.SetCol(n, x);
         fvals(n) = xf.GetValue(e, ip);
      }
   }
   Array<int> elem_ids;
   Array<IntegrationPoint> ips;
   cmesh->FindPoints(pts, elem_ids, ips, false);
   real_t err = 0.0, scale = 0.0;
   for (int n = 0; n < npts; n++)
   {
      REQUIRE(elem_ids[n] >= 0);
      const real_t vc = xc.GetValue(elem_ids[n], ips[n]);
      err = std::max(err, std::abs(vc - fvals(n)));
      scale = std::max(scale, std::abs(vc));
   }
   REQUIRE(scale > 0.1);
   REQUIRE(err < 1e-12*scale);

   // C^{p-1} smoothness is preserved
   for (int n = 0; n < p; n++)
   {
      REQUIRE(SeamMismatch(ffes, xf, n) < 1e-11);
   }
}

#ifdef MFEM_USE_EXCEPTIONS
TEST_CASE("NURBS periodic guards", "[NURBS][NURBSPeriodic]")
{
   using namespace nurbs_periodic;
   std::unique_ptr<Mesh> mesh(MakeMesh(2, 4, false, false));
   Array<int> master({1, 3}), slave({2, 4});

   SECTION("N <= p")
   {
      for (int p : {4, 5})
      {
         NURBSExtension ext(mesh->NURBSExt(), p);
         REQUIRE_THROWS(ext.ConnectBoundaries(master, slave, true));
      }
      KnotVector kv(3, Vector({0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0}));
      REQUIRE_THROWS(kv.MakePeriodic());
   }

   SECTION("Refining or elevating after unclamping")
   {
      NURBSExtension ext(mesh->NURBSExt(), 2);
      ext.ConnectBoundaries(master, slave, true);
      REQUIRE_THROWS(NURBSExtension(&ext, 3));
      REQUIRE_THROWS(NURBSExtension(&ext, 2));
      REQUIRE_THROWS(ext.UniformRefinement(2));
      REQUIRE_THROWS(ext.DegreeElevate(1));
      Array<int> m2(master), s2(slave);
      REQUIRE_THROWS(ext.ConnectBoundaries(m2, s2, false));

      Array<const KnotVector *> kv;
      ext.GetPatchKnotVectors(0, kv);
      REQUIRE(kv[0]->IsPeriodic());
      Vector new_knots;
      REQUIRE_THROWS(kv[0]->UniformRefinement(new_knots, 2));
      REQUIRE_THROWS(kv[0]->DegreeElevate(1));
   }

   SECTION("Geometry extension")
   {
      Mesh mesh2(*mesh);
      REQUIRE_THROWS(mesh2.NURBSExt()->ConnectBoundaries(master, slave, true));
   }
}
#endif

#ifdef MFEM_USE_MPI
TEST_CASE("NURBS periodic parallel", "[Parallel][NURBSPeriodic]")
{
   using namespace nurbs_periodic;
   const int dim = GENERATE(2, 3);
   const int p = GENERATE(2, 3);
   const bool smooth = GENERATE(true, false);
   const bool strips = GENERATE(true, false);
   const bool permuted = true;
   const int N = (dim == 2) ? 8 : 6;
   CAPTURE(dim, p, smooth, strips);

   int nranks, rank;
   MPI_Comm_size(MPI_COMM_WORLD, &nranks);
   MPI_Comm_rank(MPI_COMM_WORLD, &rank);

   Array<int> master, slave;
   AllPeriodic(dim, master, slave);

   FunctionCoefficient f_coef([](const Vector &x)
   {
      real_t r = 1.0;
      for (int d = 0; d < x.Size(); d++) { r += std::sin(2*M_PI*x(d) + d)*(d+1); }
      return r + x(0)*x(0); // not periodic: fine for both problems
   });

   // Serial reference. One FE collection per space, NURBS elements cache
   // knot vectors.
   std::unique_ptr<Mesh> smesh(MakeMesh(dim, N, permuted, true));
   NURBSFECollection sfec(p), pfec(p);
   NURBSExtension *sext = new NURBSExtension(smesh->NURBSExt(), p);
   sext->ConnectBoundaries(master, slave, smooth);
   FiniteElementSpace sfes(smesh.get(), sext, &sfec);

   // Parallel: 'strips' partitions the mesh into slabs normal to x, so that
   // the first and last elements in x live on the first and last rank.
   std::unique_ptr<Mesh> mesh(MakeMesh(dim, N, permuted, true));
   Array<int> partitioning(mesh->GetNE());
   int *part = nullptr;
   if (strips)
   {
      Vector c;
      for (int e = 0; e < mesh->GetNE(); e++)
      {
         mesh->GetElementCenter(e, c);
         partitioning[e] = std::min(nranks - 1, int(c(0)*nranks));
      }
      part = partitioning.GetData();
   }
   ParMesh pmesh(MPI_COMM_WORLD, *mesh, part);
   NURBSExtension *pext = new NURBSExtension(pmesh.NURBSExt(), p);
   pext->ConnectBoundaries(master, slave, smooth);
   ParFiniteElementSpace pfes(&pmesh, pext, &pfec);

   REQUIRE(pfes.GlobalTrueVSize() == sfes.GetTrueVSize());
   REQUIRE(sfes.GetTrueVSize() == std::pow(smooth ? N : N + p - 1, dim));

   // Map from element centers to serial elements
   std::map<std::array<long,3>, int> c2e;
   auto key = [](const Vector &c)
   {
      std::array<long,3> k = {0, 0, 0};
      for (int d = 0; d < c.Size(); d++) { k[d] = std::lround(c(d)*1e8); }
      return k;
   };
   {
      Vector c;
      for (int e = 0; e < smesh->GetNE(); e++)
      {
         smesh->GetElementCenter(e, c);
         c2e[key(c)] = e;
      }
   }

   for (int problem = 0; problem < 2; problem++)
   {
      CAPTURE(problem); // 0: L2 projection, 1: periodic Poisson (+ mass)

      // Serial solve
      GridFunction sx(&sfes);
      {
         BilinearForm a(&sfes);
         a.AddDomainIntegrator(new MassIntegrator);
         if (problem == 1) { a.AddDomainIntegrator(new DiffusionIntegrator); }
         a.Assemble();
         a.Finalize();
         LinearForm b(&sfes);
         b.AddDomainIntegrator(new DomainLFIntegrator(f_coef, 2*p + 2, 0));
         b.Assemble();
         sx = 0.0;
         DSmoother M(a.SpMat());
         PCG(a.SpMat(), M, b, sx, 0, 5000, 1e-30, 0.0);
      }

      // Parallel solve
      ParGridFunction px(&pfes);
      {
         ParBilinearForm a(&pfes);
         a.AddDomainIntegrator(new MassIntegrator);
         if (problem == 1) { a.AddDomainIntegrator(new DiffusionIntegrator); }
         a.Assemble();
         a.Finalize();
         ParLinearForm b(&pfes);
         b.AddDomainIntegrator(new DomainLFIntegrator(f_coef, 2*p + 2, 0));
         b.Assemble();
         std::unique_ptr<HypreParMatrix> A(a.ParallelAssemble());
         std::unique_ptr<HypreParVector> B(b.ParallelAssemble());
         HypreParVector X(*B);
         X = 0.0;
         HyprePCG pcg(*A);
         HypreDiagScale jac(*A);
         pcg.SetPreconditioner(jac);
         pcg.SetTol(1e-15);
         pcg.SetMaxIter(5000);
         pcg.Mult(*B, X);
         px.Distribute(X);
      }

      // Compare at quadrature points of all local elements
      real_t maxdiff = 0.0, maxval = 0.0;
      Vector c, xs, xp;
      for (int e = 0; e < pmesh.GetNE(); e++)
      {
         pmesh.GetElementCenter(e, c);
         REQUIRE(c2e.count(key(c)) == 1);
         const int se = c2e[key(c)];
         ElementTransformation *Tp = pmesh.GetElementTransformation(e);
         const IntegrationRule &ir =
            IntRules.Get(pmesh.GetElementGeometry(e), 4);
         for (int q = 0; q < ir.GetNPoints(); q++)
         {
            const IntegrationPoint &ip = ir.IntPoint(q);
            Tp->Transform(ip, xp);
            smesh->GetElementTransformation(se)->Transform(ip, xs);
            xs -= xp;
            REQUIRE(xs.Normlinf() < 1e-12); // same reference orientation
            const real_t vs = sx.GetValue(se, ip), vp = px.GetValue(e, ip);
            maxdiff = std::max(maxdiff, std::abs(vs - vp));
            maxval = std::max(maxval, std::abs(vs));
         }
      }
      real_t glob[2] = {maxdiff, maxval}, gmax[2];
      MPI_Allreduce(glob, gmax, 2, MPITypeMap<real_t>::mpi_type, MPI_MAX,
                    MPI_COMM_WORLD);
      REQUIRE(gmax[1] > 0.1);
      REQUIRE(gmax[0] < 1e-9*gmax[1]);
   }
}

TEST_CASE("NURBS periodic field transfer parallel",
          "[Parallel][NURBSPeriodic]")
{
   using namespace nurbs_periodic;
   const int dim = GENERATE(2, 3);
   const int p = GENERATE(2, 3);
   const int N = 4, rf = 2;
   CAPTURE(dim, p);

   int nranks;
   MPI_Comm_size(MPI_COMM_WORLD, &nranks);
   Array<int> master, slave;
   AllPeriodic(dim, master, slave);
   // One FE collection per space, NURBS elements cache knot vectors.
   NURBSFECollection cfec(p), sfec(p), pfec(p);

   // Coarse serial space with random coefficients (same on all ranks)
   std::unique_ptr<Mesh> cmesh(MakeMesh(dim, N, true, true));
   NURBSExtension *cext = new NURBSExtension(cmesh->NURBSExt(), p);
   cext->ConnectBoundaries(master, slave, true);
   FiniteElementSpace cfes(cmesh.get(), cext, &cfec);
   GridFunction xc(&cfes);
   xc.Randomize(5);

   // Serial fine reference
   std::unique_ptr<Mesh> fmesh(MakeMesh(dim, N, true, true));
   fmesh->NURBSUniformRefinement(rf);
   NURBSExtension *sext = new NURBSExtension(fmesh->NURBSExt(), p);
   sext->ConnectBoundaries(master, slave, true);
   FiniteElementSpace sfes(fmesh.get(), sext, &sfec);
   GridFunction sx(&sfes);
   sext->KnotInsertionTransfer(*cext, xc, sx);

   // Parallel fine space, x-strips: the seam spans the first and last rank
   std::unique_ptr<Mesh> fmesh2(MakeMesh(dim, N, true, true));
   fmesh2->NURBSUniformRefinement(rf);
   Array<int> part(fmesh2->GetNE());
   Vector c;
   for (int e = 0; e < fmesh2->GetNE(); e++)
   {
      fmesh2->GetElementCenter(e, c);
      part[e] = std::min(nranks - 1, int(c(0)*nranks));
   }
   ParMesh pmesh(MPI_COMM_WORLD, *fmesh2, part.GetData());
   NURBSExtension *pext = new NURBSExtension(pmesh.NURBSExt(), p);
   pext->ConnectBoundaries(master, slave, true);
   ParFiniteElementSpace pfes(&pmesh, pext, &pfec);
   ParGridFunction px(&pfes);
   pfes.GetNURBSext()->KnotInsertionTransfer(*cext, xc, px);

   // Shared dofs are consistent across ranks: px == P R px
   {
      Vector tx(pfes.GetTrueVSize());
      px.GetTrueDofs(tx);
      ParGridFunction py(&pfes);
      py.SetFromTrueDofs(tx);
      py -= px;
      real_t loc = py.Normlinf(), glob;
      MPI_Allreduce(&loc, &glob, 1, MPITypeMap<real_t>::mpi_type, MPI_MAX,
                    MPI_COMM_WORLD);
      REQUIRE(glob < 1e-14);
   }

   // Compare with the serial transfer at element points
   std::map<std::array<long,3>, int> c2e;
   auto key = [](const Vector &cc)
   {
      std::array<long,3> k = {0, 0, 0};
      for (int d = 0; d < cc.Size(); d++) { k[d] = std::lround(cc(d)*1e8); }
      return k;
   };
   for (int e = 0; e < fmesh->GetNE(); e++)
   {
      fmesh->GetElementCenter(e, c);
      c2e[key(c)] = e;
   }
   real_t maxdiff = 0.0;
   for (int e = 0; e < pmesh.GetNE(); e++)
   {
      pmesh.GetElementCenter(e, c);
      REQUIRE(c2e.count(key(c)) == 1);
      const int se = c2e[key(c)];
      const IntegrationRule &ir =
         IntRules.Get(pmesh.GetElementGeometry(e), 3);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         maxdiff = std::max(maxdiff, std::abs(sx.GetValue(se, ip) -
                                              px.GetValue(e, ip)));
      }
   }
   real_t gmax;
   MPI_Allreduce(&maxdiff, &gmax, 1, MPITypeMap<real_t>::mpi_type, MPI_MAX,
                 MPI_COMM_WORLD);
   REQUIRE(gmax < 1e-13);
}
#endif
