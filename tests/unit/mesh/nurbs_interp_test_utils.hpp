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

// Helpers shared by the NURBS interpolation, transfer and submesh tests.

#ifndef MFEM_TEST_NURBS_INTERP_UTILS
#define MFEM_TEST_NURBS_INTERP_UTILS

#include "mfem.hpp"
#include "catch.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace nurbs_interp_test
{

/// NURBS meshes used by the tests: single and multiple patches, 1D, 2D and 3D,
/// with and without weights, with flipped patch orientations.
inline Catch::Generators::GeneratorWrapper<std::string> nurbs_test_meshes()
{
   return Catch::Generators::values<std::string>(
   {
      "../../data/segment-nurbs.mesh",
      "../../data/square-nurbs.mesh",
      "../../data/square-disc-nurbs.mesh",
      "../../miniapps/nurbs/meshes/two-squares-nurbs-rot.mesh",
      "../../data/cube-nurbs.mesh",
      "../../data/beam-hex-nurbs.mesh",
      "../../data/pipe-nurbs.mesh",
      "../../miniapps/nurbs/meshes/two-cubes-nurbs-rot.mesh"
   });
}

/// Load a NURBS mesh, refine it a little and, if @a order > 0, elevate it to
/// @a order.
inline mfem::Mesh LoadRefinedNURBSMesh(const std::string &fname, int order)
{
   mfem::Mesh mesh(fname.c_str(), 1, 1);
   const int dim = mesh.Dimension();
   mesh.NURBSUniformRefinement(dim == 3 ? 1 : (dim == 2 ? 2 : 4));
   if (order > 0) { mesh.DegreeElevate(order, order); }
   return mesh;
}

/** Map the reference point @a ip of element @a e of the NURBS space with
    extension @a ext to its patch @a p and the parameter point @a u. */
inline void ElementToPatchParameter(const mfem::NURBSExtension &ext, int e,
                                    const mfem::IntegrationPoint &ip, int &p,
                                    mfem::real_t u[3])
{
   p = ext.GetElementPatch(e);
   // In 1D, the element IJK table has two columns.
   mfem::Array<int> ijk(std::max(2, ext.Dimension()));
   ext.GetElementIJK(e, ijk);
   mfem::Array<const mfem::KnotVector*> kv;
   ext.GetPatchKnotVectors(p, kv);
   const mfem::real_t x[3] = {ip.x, ip.y, ip.z};
   for (int d = 0; d < ext.Dimension(); d++)
   {
      u[d] = kv[d]->GetKnotLocation(x[d], ijk[d] + kv[d]->GetOrder());
   }
}

/// Rate of convergence from errors @a e0, @a e1 at mesh sizes h, h/2.
inline mfem::real_t Rate(mfem::real_t e0, mfem::real_t e1)
{
   return std::log2(e0/e1);
}

} // namespace nurbs_interp_test

#endif
