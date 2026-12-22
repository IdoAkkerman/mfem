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

#ifndef MFEM_NURBS_NEW_LEGACY
#define MFEM_NURBS_NEW_LEGACY

#include "../../config/config.hpp"
#include "mesh_ext.hpp"
#include "spec.hpp"

#include <memory>
#include <vector>

namespace mfem
{

class Mesh;

namespace nurbs
{

/** @brief The data of a NURBS mesh translated from the traditional format:
    the mesh extension (patch topology and breakpoints), the degree and
    multiplicities of the Nodes space, and the control net of every patch in
    homogeneous coordinates (w x_1, ..., w x_vdim, w), in the patch's own
    tensor numbering with the components as the slowest index. */
struct LegacyNURBS
{
   std::unique_ptr<MeshExtension> mext;
   SpaceSpec nodes;
   int vdim = 0;
   std::vector<Vector> nets;
};

/** @brief Translate a NURBS mesh loaded by the old core (traditional knot
    vectors with an edge-to-knot-vector map) into the new core's facts.

    The breakpoints of each knot class are the distinct values of the knot
    vector of its first patch direction, read in the class direction; the
    multiplicities and degree go to the Nodes space. Every other patch
    direction in the class is checked with KnotMatch(). All breakpoints are
    marked coarse; @a inserted (if not null) lists, per class, values that
    are marked inserted instead (the v1.2 flag section); each must be an
    interior breakpoint. The old mesh is used only as a reader; it is not
    changed. */
void TranslateLegacyNURBSMesh(const Mesh &old, LegacyNURBS &out,
                              const std::vector<Vector> *inserted = nullptr);

} // namespace nurbs

} // namespace mfem

#endif
