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

#ifndef MFEM_NURBS_NEW_NGON_SPACE
#define MFEM_NURBS_NEW_NGON_SPACE

#include "../../config/config.hpp"
#include "../../linalg/sparsemat.hpp"
#include "space_ext.hpp"

#include <memory>

namespace mfem
{

namespace nurbs
{

/** @brief The smooth space of a NURBS space with n-gon cells
    (ngon/IMPLEMENTATION.md, section 2): the prolongation P from the smooth
    DOFs (the true DOFs) to the C0 DOFs of the blocks (the DOFs of the
    SpaceExtension), and a left inverse R (R P = I).

    - C^k across every cut of an n-gon cell outside its cap, k = min(p - 1,
      k_g), with the cap of fixed parametric size (no stored data: the
      maximal smooth rows at the coarse level, followed through refinement);
    - conforming composite interfaces: the n-gon side's C0 DOFs are the
      knot insertion of the neighbour's DOFs.

    Scalar; FiniteElementSpace expands it to vdim. Homogeneous DOFs: the
    same P serves rational spaces. */
class SmoothProlongation
{
public:
   /** @brief Build P and R for the H1 space @a sext (its mesh extension
       must have n-gon data). @a geometry is the spec of the mesh's geometry
       (Mesh::GetNURBSGeometrySpec()): the cap of every cell is the C0 region
       of the coarse geometry, so that every space contains the geometry and
       the spaces are nested under refinement. */
   SmoothProlongation(const SpaceExtension &sext, const SpaceSpec &geometry);

   const SparseMatrix &P() const { return *Pm; }
   const SparseMatrix &R() const { return *Rm; }
   /// Number of smooth DOFs (columns of P).
   int NumSmooth() const { return Pm->Width(); }
   /// Number of row relations used (for tests and reports).
   int NumRows() const { return nrows; }

   /** @brief Number of smooth rows m (rows 0 ... m-1, counted from the
       cell boundary) of the half carried by direction @a d of patch @a p,
       in a cell whose geometry has continuity @a kg across its cuts and
       whose space @a sext has continuity @a k there.

       At the coarse level the geometry's smooth rows are the most that do
       not overlap the rows of the neighbouring cuts: m0 = n0 - (kg + 1)
       (ngon/DESIGN 2.3). A row of any space is smooth iff, in the exact
       transfer from the coarse geometry space, it depends only on smooth
       geometry rows. This keeps the cap at a fixed parametric size, the
       spaces nested (the transfers are non-negative and banded) and the
       geometry in every space of degree >= its own. */
   static int SmoothRows(const SpaceExtension &sext, const SpaceSpec &geometry,
                         int p, int d, int kg, int k);

   /// Continuity across the cuts of n-gon cell @a c for space @a sext.
   static int Continuity(const SpaceExtension &sext, int c);
   /// Continuity of the geometry across the cuts of n-gon cell @a c.
   static int GeometryContinuity(const SpaceExtension &sext,
                                 const SpaceSpec &geometry, int c);

private:
   std::unique_ptr<SparseMatrix> Pm, Rm;
   int nrows = 0;
};

} // namespace nurbs

} // namespace mfem

#endif
