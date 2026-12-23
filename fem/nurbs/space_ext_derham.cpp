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

// L2, H(div) and H(curl) spaces of the new NURBS core (DESIGN.md, "Four
// spaces, one mechanism" and "Interfaces").
//
// Every component c of every patch is a tensor grid of B-spline
// coefficients. Index i_d of direction d is at the patch boundary if it is
// the first or the last one. Whether a boundary index is shared with the
// neighbour depends on the space (Stitched()):
//
//   H(div)  component c: i_c at an end -> the face normal to c (the normal
//           component; the whole face grid, edges of the face included);
//   H(curl) component c: i_d at an end for d != c -> the face normal to d
//           (a tangential component); in 3D, i_d and i_e at an end -> the
//           edge along c (shared by all patches around the edge);
//   L2:     nothing.
//
// The global DOF of a face or edge is numbered in the frame of the topology
// entity: a face's axes run from its vertex 0 to 1 (axis A) and from 0 to 3
// (axis B), an edge runs from its lower to its higher vertex. A patch maps
// its own directions to these by comparing vertex numbers; nothing assumes
// that the normal direction is the same on both sides.
//
// Signs (signed DOF -1-k): the H(div) DOF of a face is the flux out of the
// face's first element (owner) in the topology; a patch on the low side of
// direction c, or the neighbour, sees it with a minus sign. An H(curl) DOF
// is the tangential component along the entity's axis; a patch whose
// direction runs the other way sees it with a minus sign.

#include "space_ext.hpp"
#include "../fe/fe_fixed_order.hpp"
#include "../../mesh/mesh.hpp"
#include "../../mesh/nurbs/orientation.hpp"

#include <cmath>
#include <map>

namespace mfem
{

namespace nurbs
{

namespace
{

inline int Signed(int dof, int sign) { return (sign > 0) ? dof : -1 - dof; }

/** Axis (0: vertex 0 to 1, 1: vertex 0 to 3) of the quad @a fv that the
    direction from vertex @a a to vertex @a b runs along, and whether it runs
    against that axis. */
void QuadAxis(const int *fv, int a, int b, int &axis, bool &rev)
{
   if ((a == fv[0] && b == fv[1]) || (a == fv[3] && b == fv[2]))
   { axis = 0; rev = false; return; }
   if ((a == fv[1] && b == fv[0]) || (a == fv[2] && b == fv[3]))
   { axis = 0; rev = true; return; }
   if ((a == fv[0] && b == fv[3]) || (a == fv[1] && b == fv[2]))
   { axis = 1; rev = false; return; }
   if ((a == fv[3] && b == fv[0]) || (a == fv[2] && b == fv[1]))
   { axis = 1; rev = true; return; }
   MFEM_ABORT("internal error: the direction is not along the quad");
}

/// The local edge of the reference hex along @a dir at the sides @a s.
int HexEdgeOf(int dir, int s0, int s1)
{
   for (int le = 0; le < 12; le++)
   {
      int d, odir[2], side[2], c[2];
      HexEdgeFrame(le, d, odir, side, c);
      if (d == dir && side[0] == s0 && side[1] == s1) { return le; }
   }
   MFEM_ABORT("internal error: hex edge");
   return -1;
}

/// The local face of the reference hex normal to @a dir at side @a side.
int HexFaceOf(int dir, int side)
{
   for (int lf = 0; lf < 6; lf++)
   {
      int normal, s, tdir[2], c[4];
      HexFaceFrame(lf, normal, s, tdir, c);
      if (normal == dir && s == side) { return lf; }
   }
   MFEM_ABORT("internal error: hex face");
   return -1;
}

/// The local edge of the reference square normal to @a dir at @a side.
int SquareEdgeOf(int dir, int side)
{
   for (int le = 0; le < 4; le++)
   {
      int normal, s, tdir, c[2];
      SquareEdgeFrame(le, normal, s, tdir, c);
      if (normal == dir && s == side) { return le; }
   }
   MFEM_ABORT("internal error: square edge");
   return -1;
}

} // namespace

bool SpaceExtension::Elevated(int c, int d) const
{
   switch (type)
   {
      case SpaceType::HDiv: return d == c;
      case SpaceType::HCurl: return d != c;
      default: return false;
   }
}

bool SpaceExtension::Stitched(int c, int d) const
{
   // the same rule: a direction of higher degree carries the continuity
   return Elevated(c, d);
}

void SpaceExtension::BuildComponents()
{
   const Mesh &topo = mext.Topology();
   const int dim = mext.Dimension();
   const int nc = mext.NumClasses();
   const int np = mext.NumPatches();
   ncomp = (type == SpaceType::L2) ? 1 : dim;

   class_knots.clear();
   class_knots_up.clear();
   Array<int> nb(nc), nu(nc); // basis counts: base and one degree higher
   for (int k = 0; k < nc; k++)
   {
      class_knots.push_back(spec.ClassKnots(mext, k));
      ClassSpace up = spec.cls[k];
      up.degree++;
      up.mult[0]++;
      up.mult[up.mult.Size() - 1]++;
      class_knots_up.push_back(Knots(up.degree, mext.GetBreakpoints(k).values,
                                     up.mult));
      nb[k] = class_knots[k].NumBasis();
      nu[k] = class_knots_up[k].NumBasis();
   }

   // ---- offsets of the shared entities ----
   int counter = 0;
   // H(div): one grid per face (3D) or edge (2D); H(curl) 3D: two families
   // per face, one row per edge; H(curl) 2D: one row per edge.
   Array<int> f_off, e_off;
   // face axis classes (3D)
   Array<int> fA, fB;
   if (dim == 3 && type != SpaceType::L2)
   {
      const int nf = topo.GetNFaces();
      fA.SetSize(nf);
      fB.SetSize(nf);
      Array<int> fv, fe, fo, ev;
      for (int f = 0; f < nf; f++)
      {
         topo.GetFaceVertices(f, fv);
         topo.GetFaceEdges(f, fe, fo);
         fA[f] = fB[f] = -1;
         for (int j = 0; j < fe.Size(); j++)
         {
            topo.GetEdgeVertices(fe[j], ev);
            auto is = [&](int a, int b)
            {
               return (ev[0] == a && ev[1] == b) || (ev[0] == b && ev[1] == a);
            };
            if (is(fv[0], fv[1])) { fA[f] = mext.EdgeDirection(fe[j]).kclass; }
            if (is(fv[0], fv[3])) { fB[f] = mext.EdgeDirection(fe[j]).kclass; }
         }
         MFEM_VERIFY(fA[f] >= 0 && fB[f] >= 0, "internal error: face axes");
      }
   }
   if (type == SpaceType::HDiv)
   {
      if (dim == 3)
      {
         const int nf = topo.GetNFaces();
         f_off.SetSize(nf + 1);
         for (int f = 0; f < nf; f++)
         {
            f_off[f] = counter;
            counter += nb[fA[f]]*nb[fB[f]];
         }
         f_off[nf] = counter;
      }
      else
      {
         const int ne = topo.GetNEdges();
         e_off.SetSize(ne + 1);
         for (int e = 0; e < ne; e++)
         {
            e_off[e] = counter;
            counter += nb[mext.EdgeDirection(e).kclass];
         }
         e_off[ne] = counter;
      }
   }
   else if (type == SpaceType::HCurl)
   {
      const int ne = topo.GetNEdges();
      e_off.SetSize(ne + 1);
      for (int e = 0; e < ne; e++)
      {
         e_off[e] = counter;
         counter += nb[mext.EdgeDirection(e).kclass];
      }
      e_off[ne] = counter;
      if (dim == 3)
      {
         const int nf = topo.GetNFaces();
         f_off.SetSize(nf + 1);
         for (int f = 0; f < nf; f++)
         {
            f_off[f] = counter;
            // family A: along axis A (base), interior along B (one higher);
            // family B: interior along A, along axis B
            counter += nb[fA[f]]*(nu[fB[f]] - 2) + (nu[fA[f]] - 2)*nb[fB[f]];
         }
         f_off[nf] = counter;
      }
   }

   // ---- the component grids of every patch ----
   comp.assign(ncomp, std::vector<ComponentPatch>(np));
   Array<int> v, edges, eori, faces, fori, fv;
   for (int p = 0; p < np; p++)
   {
      topo.GetElementVertices(p, v);
      if (dim >= 2) { topo.GetElementEdges(p, edges, eori); }
      if (dim == 3) { topo.GetElementFaces(p, faces, fori); }
      for (int c = 0; c < ncomp; c++)
      {
         ComponentPatch &cp = comp[c][p];
         int n[3] = {1, 1, 1}, m[3] = {1, 1, 1};
         cp.kv.clear();
         for (int d = 0; d < dim; d++)
         {
            const ClassDirection cd = mext.PatchDirection(p, d);
            const Knots &k = Elevated(c, d) ? class_knots_up[cd.kclass]
                             : class_knots[cd.kclass];
            cp.kv.push_back(cd.reversed ? k.Reversed() : k);
            n[d] = cp.kv[d].NumBasis();
            // interior counts
            m[d] = Stitched(c, d) ? n[d] - 2 : n[d];
         }
         const int interior0 = counter;
         counter += m[0]*m[1]*m[2];
         cp.map.SetSize(n[0]*n[1]*n[2]);

         for (int k2 = 0; k2 < n[2]; k2++)
         {
            for (int k1 = 0; k1 < n[1]; k1++)
            {
               for (int k0 = 0; k0 < n[0]; k0++)
               {
                  const int idx[3] = {k0, k1, k2};
                  const int t = k0 + n[0]*(k1 + n[1]*k2);
                  // directions at an end that are stitched
                  int ends[3], ne_ = 0;
                  for (int d = 0; d < dim; d++)
                  {
                     if (Stitched(c, d) && (idx[d] == 0 || idx[d] == n[d] - 1))
                     {
                        ends[ne_++] = d;
                     }
                  }
                  if (ne_ == 0)
                  {
                     int li[3];
                     for (int d = 0; d < 3; d++)
                     {
                        li[d] = (d < dim && Stitched(c, d)) ? idx[d] - 1 : idx[d];
                     }
                     cp.map[t] = interior0 + li[0] + m[0]*(li[1] + m[1]*li[2]);
                     continue;
                  }
                  if (dim == 2)
                  {
                     // an edge: normal to ends[0], along the other direction
                     const int dn = ends[0], dt = 1 - dn;
                     const int side = (idx[dn] == 0) ? 0 : 1;
                     const int le = SquareEdgeOf(dn, side);
                     int normal, s, tdir, cr[2];
                     SquareEdgeFrame(le, normal, s, tdir, cr);
                     MFEM_ASSERT(tdir == dt, "internal error");
                     const int e = edges[le];
                     const bool rev = v[cr[0]] > v[cr[1]];
                     const int nt = n[dt];
                     const int pos = rev ? nt - 1 - idx[dt] : idx[dt];
                     MFEM_ASSERT(nt == e_off[e + 1] - e_off[e],
                                 "internal error: edge size");
                     int sign;
                     if (type == SpaceType::HDiv)
                     {
                        int e1, e2;
                        topo.GetFaceElements(e, &e1, &e2);
                        sign = (side == 1 ? 1 : -1)*(e1 == p ? 1 : -1);
                     }
                     else
                     {
                        sign = rev ? -1 : 1;
                     }
                     cp.map[t] = Signed(e_off[e] + pos, sign);
                     continue;
                  }
                  // 3D
                  if (ne_ == 1)
                  {
                     // a face normal to ends[0]
                     const int dn = ends[0];
                     const int side = (idx[dn] == 0) ? 0 : 1;
                     const int lf = HexFaceOf(dn, side);
                     int normal, s, tdir[2], cr[4];
                     HexFaceFrame(lf, normal, s, tdir, cr);
                     const int f = faces[lf];
                     topo.GetFaceVertices(f, fv);
                     // patch tangential directions -> face axes
                     int ax[2];
                     bool rv[2];
                     QuadAxis(fv.GetData(), v[cr[0]], v[cr[1]], ax[0], rv[0]);
                     QuadAxis(fv.GetData(), v[cr[0]], v[cr[3]], ax[1], rv[1]);
                     MFEM_ASSERT(ax[0] != ax[1], "internal error");
                     int fpos[2]; // position along face axes A and B
                     for (int q = 0; q < 2; q++)
                     {
                        const int d = tdir[q];
                        fpos[ax[q]] = rv[q] ? n[d] - 1 - idx[d] : idx[d];
                     }
                     if (type == SpaceType::HDiv)
                     {
                        const int nA = nb[fA[f]];
                        MFEM_ASSERT(nA*nb[fB[f]] == f_off[f + 1] - f_off[f],
                                    "internal error: face size");
                        int e1, e2;
                        topo.GetFaceElements(f, &e1, &e2);
                        const int sign = (side == 1 ? 1 : -1)*(e1 == p ? 1 : -1);
                        cp.map[t] = Signed(f_off[f] + fpos[0] + nA*fpos[1], sign);
                     }
                     else
                     {
                        // H(curl): component c is along tangential q
                        const int q = (tdir[0] == c) ? 0 : 1;
                        MFEM_ASSERT(tdir[q] == c, "internal error");
                        const int axis = ax[q];
                        const int sign = rv[q] ? -1 : 1;
                        const int nA = nb[fA[f]], nB = nb[fB[f]];
                        const int uA = nu[fA[f]], uB = nu[fB[f]];
                        int dof;
                        if (axis == 0)
                        {
                           // family A: nA x (uB - 2)
                           dof = f_off[f] + fpos[0] + nA*(fpos[1] - 1);
                        }
                        else
                        {
                           // family B: (uA - 2) x nB
                           dof = f_off[f] + nA*(uB - 2) + (fpos[0] - 1) +
                                 (uA - 2)*fpos[1];
                        }
                        cp.map[t] = Signed(dof, sign);
                     }
                     continue;
                  }
                  // H(curl) 3D, an edge along c
                  MFEM_ASSERT(type == SpaceType::HCurl && ne_ == 2,
                              "internal error");
                  int od[2] = {ends[0], ends[1]};
                  const int le = HexEdgeOf(c, idx[od[0]] == 0 ? 0 : 1,
                                           idx[od[1]] == 0 ? 0 : 1);
                  int dir, odir[2], sd[2], cr[2];
                  HexEdgeFrame(le, dir, odir, sd, cr);
                  MFEM_ASSERT(dir == c && odir[0] == od[0], "internal error");
                  const int e = edges[le];
                  const bool rev = v[cr[0]] > v[cr[1]];
                  const int pos = rev ? n[c] - 1 - idx[c] : idx[c];
                  MFEM_ASSERT(n[c] == e_off[e + 1] - e_off[e],
                              "internal error: edge size");
                  cp.map[t] = Signed(e_off[e] + pos, rev ? -1 : 1);
               }
            }
         }
      }
   }
   ndofs = counter;

   // ---- boundary maps are built with the boundary element tables ----
   (void) fv;
}

void SpaceExtension::BuildComponentElementTables()
{
   const int dim = mext.Dimension();
   const int ne = mext.GetNE();
   el_type.SetSize(ne);
   elements.clear();
   std::map<std::vector<int>, int> type_of;

   el_dof.MakeI(ne);
   for (int pass = 0; pass < 2; pass++)
   {
      for (int p = 0; p < mext.NumPatches(); p++)
      {
         int ns[3] = {1, 1, 1};
         for (int d = 0; d < dim; d++)
         {
            ns[d] = comp[0][p].kv[d].NumSpans();
         }
         const int e0 = mext.PatchElementOffset(p);
         for (int k = 0; k < ns[2]; k++)
         {
            for (int j = 0; j < ns[1]; j++)
            {
               for (int i = 0; i < ns[0]; i++)
               {
                  const int e = e0 + i + ns[0]*(j + ns[1]*k);
                  const int sp[3] = {i, j, k};
                  if (pass == 0)
                  {
                     std::vector<int> key;
                     int ndof = 0;
                     for (int c = 0; c < ncomp; c++)
                     {
                        int nloc = 1;
                        for (int d = 0; d < dim; d++)
                        {
                           const Knots &K = comp[c][p].kv[d];
                           key.push_back(groups.FindOrAdd(
                                            K, K.SpanIndex(sp[d]),
                                            IsDerivativeScaled(c, d)));
                           nloc *= K.Degree() + 1;
                        }
                        ndof += nloc;
                     }
                     auto it = type_of.find(key);
                     if (it == type_of.end())
                     {
                        if (type == SpaceType::L2)
                        {
                           const Group1D *g3[3];
                           for (int d = 0; d < dim; d++) { g3[d] = &groups.Get(key[d]); }
                           elements.emplace_back(new H1TensorElement(dim, g3,
                                                                     l2_map_type));
                        }
                        else
                        {
                           const Group1D *g33[3][3];
                           for (int c = 0; c < dim; c++)
                           {
                              for (int d = 0; d < dim; d++)
                              {
                                 g33[c][d] = &groups.Get(key[c*dim + d]);
                              }
                           }
                           const int mt = (type == SpaceType::HDiv)
                                          ? FiniteElement::H_DIV
                                          : FiniteElement::H_CURL;
                           elements.emplace_back(new VectorTensorElement(dim, mt,
                                                                         g33));
                        }
                        it = type_of.insert({key, static_cast<int>(elements.size()) - 1}).first;
                     }
                     el_type[e] = it->second;
                     el_dof.AddColumnsInRow(e, ndof);
                     continue;
                  }
                  for (int c = 0; c < ncomp; c++)
                  {
                     const ComponentPatch &cp = comp[c][p];
                     int nbs[3] = {1, 1, 1}, deg[3] = {0, 0, 0}, s0[3] = {0, 0, 0};
                     for (int d = 0; d < dim; d++)
                     {
                        const Knots &K = cp.kv[d];
                        nbs[d] = K.NumBasis();
                        deg[d] = K.Degree();
                        s0[d] = K.SpanIndex(sp[d]) - deg[d];
                     }
                     for (int cc = 0; cc <= deg[2]; cc++)
                     {
                        for (int b = 0; b <= deg[1]; b++)
                        {
                           for (int a = 0; a <= deg[0]; a++)
                           {
                              const int loc = (s0[0] + a) +
                                              nbs[0]*((s0[1] + b) + nbs[1]*(s0[2] + cc));
                              el_dof.AddConnection(e, cp.map[loc]);
                           }
                        }
                     }
                  }
               }
            }
         }
      }
      if (pass == 0) { el_dof.MakeJ(); }
   }
   el_dof.ShiftUpI();
}

void SpaceExtension::BuildComponentBdrElementTables()
{
   const Mesh &topo = mext.Topology();
   const int dim = mext.Dimension();
   const int nbe = mext.GetNBE();
   bel_type.SetSize(nbe);
   bdr_elements.clear();
   bel_dof.MakeI(nbe);

   if (type == SpaceType::L2)
   {
      // no boundary DOFs; no boundary element
      bel_type = -1;
      bel_dof.MakeJ();
      bel_dof.ShiftUpI();
      return;
   }

   // The boundary DOFs of boundary patch b are the DOFs of the face (3D) or
   // edge (2D) of its patch: for each boundary element (a span of the
   // boundary patch) its DOFs in the boundary patch's own directions, read
   // off the component grids of the patch that owns the face.
   const int bdim = dim - 1;
   std::map<std::vector<int>, int> type_of;
   Array<int> bv, fv, v;
   for (int pass = 0; pass < 2; pass++)
   {
      for (int b = 0; b < mext.NumBdrPatches(); b++)
      {
         topo.GetBdrElementVertices(b, bv);
         int el, info;
         topo.GetBdrElementAdjacentElement(b, el, info);
         const int lf = info/64, ori = info%64;
         // outward (owner) normal vs the boundary element's normal: the local
         // faces of the reference element are oriented outwards; an odd
         // orientation is a reflection
         const int bsign = (ori % 2 == 0) ? 1 : -1;
         topo.GetElementVertices(el, v);

         // The boundary patch's directions t = 0 (bv0 -> bv1) and, in 3D,
         // t = 1 (bv0 -> bv3), as directions of the patch el: for each t,
         // the patch direction and whether it is reversed.
         int pdir[2] = {-1, -1};
         bool prev[2] = {false, false};
         int normal_dir, side;
         if (dim == 2)
         {
            int s, tdir, cr[2];
            SquareEdgeFrame(lf, normal_dir, s, tdir, cr);
            side = s;
            pdir[0] = tdir;
            // patch direction tdir runs from v[cr0] to v[cr1]
            prev[0] = !(bv[0] == v[cr[0]] && bv[1] == v[cr[1]]);
            MFEM_VERIFY(prev[0] ? (bv[0] == v[cr[1]] && bv[1] == v[cr[0]]) : true,
                        "internal error: boundary edge");
         }
         else
         {
            int s, tdir[2], cr[4];
            HexFaceFrame(lf, normal_dir, s, tdir, cr);
            side = s;
            // slice corners of the patch face as a quad; the boundary
            // element's directions along it
            int pc[4];
            for (int k = 0; k < 4; k++) { pc[k] = v[cr[k]]; }
            for (int t = 0; t < 2; t++)
            {
               int axis;
               bool rev;
               QuadAxis(pc, bv[0], bv[t == 0 ? 1 : 3], axis, rev);
               pdir[t] = tdir[axis];
               prev[t] = rev;
            }
         }

         // the boundary spans: spans of the patch directions pdir
         const ComponentPatch &cp0 = comp[0][el];
         int ns[2] = {1, 1};
         for (int t = 0; t < bdim; t++) { ns[t] = cp0.kv[pdir[t]].NumSpans(); }
         const int be0 = mext.BdrPatchElementOffset(b);
         MFEM_VERIFY(mext.GetNBE() > 0 &&
                     (b + 1 == mext.NumBdrPatches() ? nbe :
                      mext.BdrPatchElementOffset(b + 1)) - be0 == ns[0]*ns[1],
                     "internal error: boundary spans");

         for (int j = 0; j < ns[1]; j++)
         {
            for (int i = 0; i < ns[0]; i++)
            {
               const int be = be0 + i + ns[0]*j;
               const int bsp[2] = {i, j};
               // span index along each patch direction
               int psp[3] = {0, 0, 0};
               for (int t = 0; t < bdim; t++)
               {
                  psp[pdir[t]] = prev[t] ? ns[t] - 1 - bsp[t] : bsp[t];
               }
               if (type == SpaceType::HDiv)
               {
                  // the normal component of the patch, at the face
                  const ComponentPatch &cp = comp[normal_dir][el];
                  int nbs[3] = {1, 1, 1};
                  for (int d = 0; d < dim; d++) { nbs[d] = cp.kv[d].NumBasis(); }
                  if (pass == 0)
                  {
                     std::vector<int> key;
                     int ndof = 1;
                     for (int t = 0; t < bdim; t++)
                     {
                        const Knots &K = cp.kv[pdir[t]];
                        const Knots Kb = prev[t] ? K.Reversed() : K;
                        key.push_back(groups.FindOrAdd(
                                         Kb, Kb.SpanIndex(bsp[t]),
                                         IsDerivativeScaled(normal_dir, pdir[t])));
                        ndof *= K.Degree() + 1;
                     }
                     auto it = type_of.find(key);
                     if (it == type_of.end())
                     {
                        const Group1D *g2[2];
                        for (int t = 0; t < bdim; t++) { g2[t] = &groups.Get(key[t]); }
                        bdr_elements.emplace_back(new H1TensorElement(
                                                     bdim, g2, FiniteElement::INTEGRAL));
                        it = type_of.insert({key, static_cast<int>(bdr_elements.size()) - 1}).first;
                     }
                     bel_type[be] = it->second;
                     bel_dof.AddColumnsInRow(be, ndof);
                     continue;
                  }
                  // local functions of the boundary span, in the boundary
                  // element's directions
                  int deg[2] = {0, 0}, s0[2] = {0, 0};
                  for (int t = 0; t < bdim; t++)
                  {
                     const Knots &K = cp.kv[pdir[t]];
                     deg[t] = K.Degree();
                     s0[t] = K.SpanIndex(psp[pdir[t]]) - deg[t];
                  }
                  for (int bb = 0; bb <= deg[1]; bb++)
                  {
                     for (int a = 0; a <= deg[0]; a++)
                     {
                        const int ab[2] = {a, bb};
                        int idx[3];
                        idx[normal_dir] = side ? nbs[normal_dir] - 1 : 0;
                        for (int t = 0; t < bdim; t++)
                        {
                           // local function ab[t] along the boundary direction
                           // is local function deg - ab[t] along a reversed
                           // patch direction
                           const int la = prev[t] ? deg[t] - ab[t] : ab[t];
                           idx[pdir[t]] = s0[t] + la;
                        }
                        if (dim == 2) { idx[2] = 0; }
                        const int loc = idx[0] + nbs[0]*(idx[1] + nbs[1]*idx[2]);
                        const int sdof = cp.map[loc];
                        // the patch sees the flux out of the face's owner
                        // with its own sign; the boundary element wants the
                        // flux along its normal
                        const int pdof = (sdof >= 0) ? sdof : -1 - sdof;
                        int psign = (sdof >= 0) ? 1 : -1;
                        // outward flux of the patch = (side ? +1 : -1) * coef
                        psign *= (side ? 1 : -1);
                        bel_dof.AddConnection(be, Signed(pdof, psign*bsign));
                     }
                  }
                  continue;
               }

               // H(curl): the tangential components, one per boundary
               // direction t; component pdir[t] of the patch
               if (pass == 0)
               {
                  std::vector<int> key;
                  int ndof = 0;
                  for (int t = 0; t < bdim; t++)
                  {
                     const ComponentPatch &cp = comp[pdir[t]][el];
                     int nloc = 1;
                     for (int u = 0; u < bdim; u++)
                     {
                        const Knots &K = cp.kv[pdir[u]];
                        const Knots Kb = prev[u] ? K.Reversed() : K;
                        key.push_back(groups.FindOrAdd(
                                         Kb, Kb.SpanIndex(bsp[u]),
                                         IsDerivativeScaled(pdir[t], pdir[u])));
                        nloc *= K.Degree() + 1;
                     }
                     ndof += nloc;
                  }
                  auto it = type_of.find(key);
                  if (it == type_of.end())
                  {
                     if (bdim == 1)
                     {
                        const Group1D *g1[1] = {&groups.Get(key[0])};
                        bdr_elements.emplace_back(new H1TensorElement(
                                                     1, g1, FiniteElement::INTEGRAL));
                     }
                     else
                     {
                        const Group1D *g33[3][3] = {{nullptr}};
                        for (int t = 0; t < 2; t++)
                        {
                           for (int u = 0; u < 2; u++)
                           {
                              g33[t][u] = &groups.Get(key[2*t + u]);
                           }
                        }
                        bdr_elements.emplace_back(new VectorTensorElement(
                                                     2, FiniteElement::H_CURL, g33));
                     }
                     it = type_of.insert({key, static_cast<int>(bdr_elements.size()) - 1}).first;
                  }
                  bel_type[be] = it->second;
                  bel_dof.AddColumnsInRow(be, ndof);
                  continue;
               }
               for (int t = 0; t < bdim; t++)
               {
                  const ComponentPatch &cp = comp[pdir[t]][el];
                  int nbs[3] = {1, 1, 1};
                  for (int d = 0; d < dim; d++) { nbs[d] = cp.kv[d].NumBasis(); }
                  int deg[2] = {0, 0}, s0[2] = {0, 0};
                  for (int u = 0; u < bdim; u++)
                  {
                     const Knots &K = cp.kv[pdir[u]];
                     deg[u] = K.Degree();
                     s0[u] = K.SpanIndex(psp[pdir[u]]) - deg[u];
                  }
                  for (int bb = 0; bb <= deg[1]; bb++)
                  {
                     for (int a = 0; a <= deg[0]; a++)
                     {
                        const int ab[2] = {a, bb};
                        int idx[3];
                        idx[normal_dir] = side ? nbs[normal_dir] - 1 : 0;
                        for (int u = 0; u < bdim; u++)
                        {
                           const int la = prev[u] ? deg[u] - ab[u] : ab[u];
                           idx[pdir[u]] = s0[u] + la;
                        }
                        if (dim == 2) { idx[2] = 0; }
                        const int loc = idx[0] + nbs[0]*(idx[1] + nbs[1]*idx[2]);
                        const int sdof = cp.map[loc];
                        const int pdof = (sdof >= 0) ? sdof : -1 - sdof;
                        int psign = (sdof >= 0) ? 1 : -1;
                        // the boundary direction t runs against the patch
                        // direction: the tangential component flips
                        if (prev[t]) { psign = -psign; }
                        bel_dof.AddConnection(be, Signed(pdof, psign));
                     }
                  }
               }
            }
         }
      }
      if (pass == 0) { bel_dof.MakeJ(); }
   }
   bel_dof.ShiftUpI();
}

} // namespace nurbs

} // namespace mfem
