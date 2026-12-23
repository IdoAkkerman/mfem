// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

#ifndef RBVMS_HDIV_MESH_UTIL_HPP
#define RBVMS_HDIV_MESH_UTIL_HPP

#include "mfem.hpp"
#include <cmath>

namespace rbvms_hdiv
{

/** Make a curved polynomial NURBS mesh of a 2D mesh of the unit square:
    raise the geometry to order 2 if needed, then move the control points by
      dx = a sin(pi X) sin(pi Y),  dy = a sin(pi X) sin(2 pi Y).
    Control points on the boundary of the unit square do not move, and the
    weights are not changed. Call before refining, so that all refinements
    of the mesh share the same geometry. */
inline void DistortNURBSMesh(mfem::Mesh &mesh, mfem::real_t a)
{
   using namespace mfem;
   MFEM_VERIFY(mesh.NURBSExt() && mesh.Dimension() == 2,
               "DistortNURBSMesh: needs a 2D NURBS mesh");
   if (a == 0.0) { return; }
   if (mesh.NURBSExt()->GetOrder() < 2)
   {
      mesh.DegreeElevate(2 - mesh.NURBSExt()->GetOrder());
   }
   GridFunction &nodes = *mesh.GetNodes();
   const FiniteElementSpace &fes = *nodes.FESpace();
   for (int i = 0; i < fes.GetNDofs(); i++)
   {
      const int ix = fes.DofToVDof(i, 0), iy = fes.DofToVDof(i, 1);
      const real_t X = nodes(ix), Y = nodes(iy);
      nodes(ix) = X + a*sin(M_PI*X)*sin(M_PI*Y);
      nodes(iy) = Y + a*sin(M_PI*X)*sin(2*M_PI*Y);
   }
   mesh.NodesUpdated();
}

} // namespace rbvms_hdiv

#endif
