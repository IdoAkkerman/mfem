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

#include "interface.hpp"
#include "../mesh.hpp"
#include "ngon.hpp"
#include "../../fem/fe_coll.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>

namespace mfem
{

namespace nurbs
{

namespace
{

/// Breakpoints of direction @a d of patch @a p, normalized to [0, 1], in the
/// patch direction.
void NormalizedBreakpoints(const MeshExtension &mext, int p, int d, Vector &u)
{
   mext.GetPatchBreakpoints(p, d, u);
   const real_t lo = u(0), hi = u(u.Size() - 1);
   for (int i = 0; i < u.Size(); i++) { u(i) = (u(i) - lo)/(hi - lo); }
   u(0) = 0.0;
   u(u.Size() - 1) = 1.0;
}

/// Span of the normalized breakpoints @a u that contains @a x (interior).
int FindSpan(const Vector &u, real_t x)
{
   const int n = u.Size() - 1;
   int s = static_cast<int>(std::upper_bound(u.begin(), u.end(), x)
                            - u.begin()) - 1;
   return std::min(std::max(s, 0), n - 1);
}

/// The affine map of a face-frame point to patch reference coordinates:
/// x = P0 + sum_k s_k A_k. Each A_k is +- a unit vector: axis k of the face
/// frame is patch direction dir[k] with sign sgn[k].
struct FaceFrame
{
   int dim;
   real_t P0[3];
   int dir[2], sgn[2];

   FaceFrame(const DenseMatrix &pm, int dim_) : dim(dim_)
   {
      for (int d = 0; d < dim; d++) { P0[d] = pm(d, 0); }
      const int nax = dim - 1;
      for (int k = 0; k < nax; k++)
      {
         // segment: corner 1; square: corners 1 and 3
         const int c = (k == 0) ? 1 : 3;
         dir[k] = -1;
         for (int d = 0; d < dim; d++)
         {
            const real_t a = pm(d, c) - pm(d, 0);
            if (std::abs(a) > 0.5)
            {
               MFEM_VERIFY(dir[k] < 0 && std::abs(std::abs(a) - 1.0) < 1e-12,
                           "internal error: face frame");
               dir[k] = d;
               sgn[k] = (a > 0) ? 1 : -1;
            }
         }
         MFEM_VERIFY(dir[k] >= 0, "internal error: face frame");
      }
   }

   void Map(const real_t *s, real_t *x) const
   {
      for (int d = 0; d < dim; d++) { x[d] = P0[d]; }
      for (int k = 0; k < dim - 1; k++) { x[dir[k]] += sgn[k]*s[k]; }
   }

   /// The face coordinate of patch coordinate @a u along axis @a k.
   real_t FaceCoord(int k, real_t u) const
   { return (sgn[k] > 0) ? u - P0[dir[k]] : P0[dir[k]] - u; }
};

/// The affine map of the interface frame of a composite interface to the
/// normalized reference coordinates of a piece's patch (ngon.hpp).
struct PieceFrame
{
   int dim;
   const CompositePiece &P;
   int dir[2];

   PieceFrame(const CompositePiece &P_, int dim_) : dim(dim_), P(P_)
   {
      dir[0] = P.dir[0];
      dir[1] = P.dir[1];
   }

   void Map(const real_t *s, real_t *x) const
   {
      x[P.normal_dir] = P.normal_side ? 1.0 : 0.0;
      for (int a = 0; a < dim - 1; a++)
      {
         const real_t t = (s[a] - P.lo[a])/(P.hi[a] - P.lo[a]);
         x[P.dir[a]] = (P.sgn[a] > 0) ? t : 1.0 - t;
      }
   }

   /// The frame coordinate of patch coordinate @a u along axis @a a.
   real_t FaceCoord(int a, real_t u) const
   {
      const real_t t = (P.sgn[a] > 0) ? u : 1.0 - u;
      return P.lo[a] + t*(P.hi[a] - P.lo[a]);
   }
};

} // namespace

InterfaceCells::InterfaceCells(const MeshExtension &mext)
{
   const Mesh &topo = mext.Topology();
   dim = mext.Dimension();
   fgeom = (dim == 1) ? Geometry::POINT :
           (dim == 2) ? Geometry::SEGMENT : Geometry::SQUARE;
   ncorners = (dim == 1) ? 1 : (dim == 2) ? 2 : 4;
   mext.GetDetachedFaces(faces);
   offsets.SetSize(faces.Size() + 1);

   FaceElementTransformations FT;
   IsoparametricTransformation T1, T2;
   for (int k = 0; k < faces.Size(); k++)
   {
      offsets[k] = Size();
      const int f = faces[k];
      topo.GetFaceElementTransformations(
         f, FT, T1, T2, FaceElementTransformations::HAVE_LOC1 |
         FaceElementTransformations::HAVE_LOC2);
      const int patch[2] = {FT.Elem1No, FT.Elem2No};
      MFEM_VERIFY(patch[1] >= 0, "internal error: detached face " << f);
      const DenseMatrix *pm[2] = {&FT.Loc1.Transf.GetPointMat(),
                                  &FT.Loc2.Transf.GetPointMat()
                                 };

      if (dim == 1)
      {
         InterfaceCell c;
         c.face = f;
         for (int s = 0; s < 2; s++)
         {
            const real_t x = (*pm[s])(0, 0);
            const int ns = mext.PatchSpans(patch[s], 0);
            c.elem[s] = mext.PatchElementOffset(patch[s]) +
                        ((x > 0.5) ? ns - 1 : 0);
            c.loc[s][0] = (x > 0.5) ? 1.0 : 0.0;
         }
         cells.push_back(c);
         continue;
      }

      const FaceFrame fr[2] = {FaceFrame(*pm[0], dim), FaceFrame(*pm[1], dim)};
      const real_t lo[2] = {0.0, 0.0}, hi[2] = {1.0, 1.0};
      AddCells(mext, patch, fr, lo, hi, false, f, -1);
   }
   offsets[faces.Size()] = Size();

   // DG composite interfaces of an n-gon mesh. Stopgap in H1: see the class
   // documentation.
   const NGonData *ng = mext.GetNGonData();
   if (!ng || dim < 2) { return; }
   for (int ci = 0; ci < ng->NumComposite(); ci++)
   {
      const CompositeInterface &I = ng->Composite(ci);
      if (I.conforming) { continue; }
      for (const CompositePiece &P0 : I.side[0])
      {
         for (const CompositePiece &P1 : I.side[1])
         {
            real_t lo[2] = {0.0, 0.0}, hi[2] = {0.0, 0.0};
            bool overlap = true;
            for (int a = 0; a < dim - 1; a++)
            {
               lo[a] = std::max(P0.lo[a], P1.lo[a]);
               hi[a] = std::min(P0.hi[a], P1.hi[a]);
               if (hi[a] - lo[a] <= 1e-10) { overlap = false; }
            }
            if (!overlap) { continue; }
            const PieceFrame fr[2] = {PieceFrame(P0, dim), PieceFrame(P1, dim)};
            const int patch[2] = {P0.patch, P1.patch};
            // the normal of the frame seen from side 0, in the patch's
            // reference space (positive Jacobians), must point out of side 0
            real_t t[2][3] = {{0, 0, 0}, {0, 0, 0}};
            for (int a = 0; a < dim - 1; a++) { t[a][P0.dir[a]] = P0.sgn[a]; }
            real_t n[3];
            if (dim == 2) { n[0] = t[0][1]; n[1] = -t[0][0]; }
            else
            {
               n[0] = t[0][1]*t[1][2] - t[0][2]*t[1][1];
               n[1] = t[0][2]*t[1][0] - t[0][0]*t[1][2];
               n[2] = t[0][0]*t[1][1] - t[0][1]*t[1][0];
            }
            const real_t out = P0.normal_side ? 1.0 : -1.0;
            const bool flip = n[P0.normal_dir]*out < 0.0;
            AddCells(mext, patch, fr, lo, hi, flip, -1, ci);
         }
      }
   }
}

template <typename Frame>
void InterfaceCells::AddCells(const MeshExtension &mext, const int patch[2],
                              const Frame fr[2], const real_t flo[2],
                              const real_t fhi[2], bool flip, int f,
                              int composite)
{
   // reference corners of the face, in the face frame
   static const real_t sq[4][2] = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};

   Vector ub[2][3]; // normalized patch breakpoints, per side and direction
   for (int s = 0; s < 2; s++)
   {
      for (int d = 0; d < dim; d++)
      {
         NormalizedBreakpoints(mext, patch[s], d, ub[s][d]);
      }
   }

   // merged breakpoints along each face axis, on [flo, fhi]
   const int nax = dim - 1;
   std::vector<real_t> axis[2];
   const real_t tol = 1e-10;
   for (int a = 0; a < nax; a++)
   {
      std::vector<real_t> all = {flo[a], fhi[a]};
      for (int s = 0; s < 2; s++)
      {
         const Vector &u = ub[s][fr[s].dir[a]];
         for (int i = 0; i < u.Size(); i++)
         {
            const real_t x = fr[s].FaceCoord(a, u(i));
            if (x > flo[a] - tol && x < fhi[a] + tol) { all.push_back(x); }
         }
      }
      std::sort(all.begin(), all.end());
      for (real_t x : all)
      {
         if (axis[a].empty() || x - axis[a].back() > tol)
         {
            axis[a].push_back(x);
         }
      }
      axis[a].front() = flo[a];
      axis[a].back() = fhi[a];
   }

   const int n0 = static_cast<int>(axis[0].size()) - 1;
   const int n1 = (nax > 1) ? static_cast<int>(axis[1].size()) - 1 : 1;
   for (int j = 0; j < n1; j++)
   {
      for (int i = 0; i < n0; i++)
      {
         InterfaceCell c;
         c.face = f;
         c.composite = composite;
         real_t lo[2] = {axis[0][i], (nax > 1) ? axis[1][j] : 0.0};
         real_t hi[2] = {axis[0][i + 1], (nax > 1) ? axis[1][j + 1] : 0.0};
         real_t mid[2] = {0.5*(lo[0] + hi[0]), 0.5*(lo[1] + hi[1])};
         for (int s = 0; s < 2; s++)
         {
            const int p = patch[s];
            real_t xm[3];
            fr[s].Map(mid, xm);
            // the element of side s: span per patch direction
            int span[3] = {0, 0, 0};
            for (int d = 0; d < dim; d++)
            {
               span[d] = FindSpan(ub[s][d], xm[d]);
            }
            int e = 0;
            for (int d = dim - 1; d >= 0; d--)
            {
               e = e*mext.PatchSpans(p, d) + span[d];
            }
            c.elem[s] = mext.PatchElementOffset(p) + e;
            for (int v = 0; v < ncorners; v++)
            {
               real_t sc[2];
               for (int a = 0; a < nax; a++)
               {
                  // flipped: reversed segment, or square with swapped axes
                  real_t r;
                  if (dim == 2) { r = ((v == 0) != flip) ? 0 : 1; }
                  else { r = flip ? sq[v][1 - a] : sq[v][a]; }
                  sc[a] = (r == 0) ? lo[a] : hi[a];
               }
               real_t x[3];
               fr[s].Map(sc, x);
               for (int d = 0; d < dim; d++)
               {
                  const Vector &u = ub[s][d];
                  real_t y = (x[d] - u(span[d]))/(u(span[d] + 1) - u(span[d]));
                  if (std::abs(y) < 1e-12) { y = 0.0; }
                  if (std::abs(y - 1.0) < 1e-12) { y = 1.0; }
                  MFEM_VERIFY(y >= 0.0 && y <= 1.0, "internal error: "
                              "interface cell outside its element");
                  c.loc[s][d + dim*v] = y;
               }
            }
         }
         cells.push_back(c);
      }
   }
}

void InterfaceCells::GetCorners(int i, int side, DenseMatrix &pm) const
{
   pm.SetSize(dim, ncorners);
   for (int v = 0; v < ncorners; v++)
   {
      for (int d = 0; d < dim; d++)
      {
         pm(d, v) = cells[i].loc[side][d + dim*v];
      }
   }
}

const FiniteElement &TraceElement(Geometry::Type geom, int order)
{
   static std::map<std::pair<int, int>, std::unique_ptr<FiniteElement>> cache;
   if (geom == Geometry::POINT) { order = 0; }
   std::unique_ptr<FiniteElement> &fe = cache[ {static_cast<int>(geom), order}];
   if (!fe)
   {
      MFEM_VERIFY(order >= 1 || geom == Geometry::POINT, "invalid order");
      switch (geom)
      {
         case Geometry::POINT: fe.reset(new PointFiniteElement); break;
         case Geometry::SEGMENT:
            fe.reset(new H1_SegmentElement(order, BasisType::GaussLobatto));
            break;
         case Geometry::SQUARE:
            fe.reset(new H1_QuadrilateralElement(order,
                                                 BasisType::GaussLobatto));
            break;
         default: MFEM_ABORT("TraceElement: invalid geometry");
      }
   }
   return *fe;
}

} // namespace nurbs

} // namespace mfem
