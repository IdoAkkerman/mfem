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

#ifndef MFEM_NURBS_NEW_SPEC
#define MFEM_NURBS_NEW_SPEC

#include "../../config/config.hpp"
#include "mesh_ext.hpp"

#include <vector>

namespace mfem
{

namespace nurbs
{

/// Degree and multiplicity per breakpoint of one knot class.
struct ClassSpace
{
   int degree = -1;
   Array<int> mult; ///< one per breakpoint of the class
};

/** @brief The facts a NURBS space owns (decision 4): the degree and the
    multiplicity of every breakpoint, per knot class. Patch knot vectors are
    derived from these and the mesh's breakpoints, never stored. */
struct SpaceSpec
{
   std::vector<ClassSpace> cls;

   /// Knot vector of class @a c in the class direction.
   Knots ClassKnots(const MeshExtension &mext, int c) const
   {
      return Knots(cls[c].degree, mext.GetBreakpoints(c).values, cls[c].mult);
   }

   /// Knot vector of direction @a d of patch @a p, in the patch direction.
   Knots PatchKnots(const MeshExtension &mext, int p, int d) const
   {
      const ClassDirection cd = mext.PatchDirection(p, d);
      Knots k = ClassKnots(mext, cd.kclass);
      return cd.reversed ? k.Reversed() : k;
   }

   /// Like PatchKnots() for a boundary patch.
   Knots BdrPatchKnots(const MeshExtension &mext, int b, int d) const
   {
      const ClassDirection cd = mext.BdrPatchDirection(b, d);
      Knots k = ClassKnots(mext, cd.kclass);
      return cd.reversed ? k.Reversed() : k;
   }

   /// Number of basis functions along class @a c.
   int NumBasis(const MeshExtension &mext, int c) const
   {
      int m = 0;
      for (int i = 0; i < cls[c].mult.Size(); i++) { m += cls[c].mult[i]; }
      (void) mext;
      return m - cls[c].degree - 1;
   }

   /// Maximum degree over all classes.
   int MaxDegree() const
   {
      int p = 0;
      for (const ClassSpace &c : cls) { p = std::max(p, c.degree); }
      return p;
   }
};

} // namespace nurbs

} // namespace mfem

#endif
