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

#include "ngon_space.hpp"
#include "../../mesh/nurbs/transfer1d.hpp"
#include "../../linalg/densemat.hpp"

#include <algorithm>
#include <functional>
#include <map>
#include <vector>

namespace mfem
{

namespace nurbs
{

namespace
{

/// The knot vector of direction @a d of patch @a p with only the coarse
/// (not inserted) breakpoints, in the patch direction.
Knots CoarsePatchKnots(const MeshExtension &mext, const SpaceSpec &spec,
                       int p, int d)
{
   const ClassDirection cd = mext.PatchDirection(p, d);
   const Breakpoints &b = mext.GetBreakpoints(cd.kclass);
   const ClassSpace &cs = spec.cls[cd.kclass];
   std::vector<real_t> v;
   std::vector<int> m;
   for (int i = 0; i < b.NumValues(); i++)
   {
      if (b.inserted[i]) { continue; }
      v.push_back(b.values(i));
      m.push_back(cs.mult[i]);
   }
   Vector vv(static_cast<int>(v.size()));
   Array<int> mm(static_cast<int>(m.size()));
   for (int i = 0; i < vv.Size(); i++) { vv(i) = v[i]; mm[i] = m[i]; }
   Knots K(cs.degree, vv, mm);
   return cd.reversed ? K.Reversed() : K;
}

/// Tensor index of @a idx in a patch with sizes @a n.
int TensorIndex(const Array<int> &n, const int *idx)
{
   int t = 0;
   for (int d = n.Size() - 1; d >= 0; d--) { t = t*n[d] + idx[d]; }
   return t;
}

/// A linear expression in master DOFs: >= 0 a C0 DOF, < 0 virtual -1-v.
using Expr = std::vector<std::pair<int, real_t>>;

bool SameExpr(Expr a, Expr b, real_t tol)
{
   auto cmp = [](const std::pair<int, real_t> &x,
   const std::pair<int, real_t> &y) { return x.first < y.first; };
   std::sort(a.begin(), a.end(), cmp);
   std::sort(b.begin(), b.end(), cmp);
   size_t i = 0, j = 0;
   while (i < a.size() || j < b.size())
   {
      if (i < a.size() && std::abs(a[i].second) <= tol) { i++; continue; }
      if (j < b.size() && std::abs(b[j].second) <= tol) { j++; continue; }
      if (i == a.size() || j == b.size()) { return false; }
      if (a[i].first != b[j].first) { return false; }
      if (std::abs(a[i].second - b[j].second) > tol) { return false; }
      i++; j++;
   }
   return true;
}

/// Concatenation of clamped knot vectors along one interface axis, joined
/// with multiplicity @a joint_mult at the joints, translated to start at
/// @a lo.
Knots Concatenate(const std::vector<Knots> &seg, int joint_mult, real_t lo)
{
   const int p = seg[0].Degree();
   std::vector<real_t> t;
   real_t shift = lo - seg[0].Lo();
   for (size_t s = 0; s < seg.size(); s++)
   {
      const Knots &K = seg[s];
      MFEM_VERIFY(K.Degree() == p, "composite interface: different degrees");
      MFEM_VERIFY(K.ClampedLo() && K.ClampedHi(), "composite interface: "
                  "the pieces must be clamped");
      if (s > 0) { shift = t.back() - K.Lo(); }
      const int first = (s == 0) ? 0 : p + 1;
      const int last = (s + 1 == seg.size()) ? K.Size() : K.Size() - p - 1;
      for (int i = first; i < last; i++) { t.push_back(K[i] + shift); }
      if (s + 1 < seg.size())
      {
         for (int i = 0; i < joint_mult; i++) { t.push_back(K.Hi() + shift); }
      }
   }
   Vector v(static_cast<int>(t.size()));
   for (int i = 0; i < v.Size(); i++) { v(i) = t[i]; }
   return Knots(p, v);
}

} // namespace

int SmoothProlongation::Continuity(const SpaceExtension &sext, int c)
{
   const MeshExtension &mext = sext.GetMeshExtension();
   const NGonCell &cell = mext.GetNGonData()->NGon(c);
   const NGonCut &cut = cell.cuts[0];
   const int p = sext.PatchKnots(cell.blocks[cut.block[0]],
                                 cut.dir[0]).Degree();
   const int kg = (cell.continuity >= 0) ? cell.continuity : p - 1;
   return std::min(p - 1, kg);
}

int SmoothProlongation::GeometryContinuity(const SpaceExtension &sext,
                                           const SpaceSpec &geometry, int c)
{
   const MeshExtension &mext = sext.GetMeshExtension();
   const NGonCell &cell = mext.GetNGonData()->NGon(c);
   const NGonCut &cut = cell.cuts[0];
   const ClassDirection cd =
      mext.PatchDirection(cell.blocks[cut.block[0]], cut.dir[0]);
   const int q = geometry.cls[cd.kclass].degree;
   return (cell.continuity >= 0) ? std::min(cell.continuity, q - 1) : q - 1;
}

int SmoothProlongation::SmoothRows(const SpaceExtension &sext,
                                   const SpaceSpec &geometry, int p, int d,
                                   int kg, int k)
{
   const MeshExtension &mext = sext.GetMeshExtension();
   const Knots K = sext.PatchKnots(p, d);
   const Knots K0 = CoarsePatchKnots(mext, geometry, p, d);
   const int m0 = std::max(0, K0.NumBasis() - (kg + 1));
   SparseMatrix T;
   Transfer1D(K0, K, T);
   int m = 0;
   for (int j = 0; j < T.Height(); j++)
   {
      const int *J = T.GetRowColumns(j);
      const real_t *V = T.GetRowEntries(j);
      bool smooth = true;
      for (int i = 0; i < T.RowSize(j); i++)
      {
         if (J[i] >= m0 && std::abs(V[i]) > 1e-12) { smooth = false; }
      }
      if (!smooth) { break; }
      m = j + 1;
   }
   // rows of the neighbouring cuts must not overlap
   m = std::min(m, K.NumBasis() - (k + 1));
   return std::max(m, 0);
}

SmoothProlongation::SmoothProlongation(const SpaceExtension &sext,
                                       const SpaceSpec &geometry)
{
   MFEM_VERIFY(sext.Type() == SpaceType::H1, "n-gon NURBS cells support H1 "
               "spaces only (H(curl), H(div) and L2 de Rham spaces are out "
               "of scope; use the DG mode for L2)");
   const MeshExtension &mext = sext.GetMeshExtension();
   const NGonData *ng = mext.GetNGonData();
   MFEM_VERIFY(ng, "the mesh extension has no n-gon cells");
   const int dim = mext.Dimension();
   const int ndofs = sext.GetNDofs();
   const real_t tol = 1e-12;

   std::vector<Expr> expr(ndofs);
   std::vector<bool> slave(ndofs, false);
   int nvirtual = 0;
   // R rows of the virtual DOFs: (ldofs, coefficients)
   std::vector<std::pair<Array<int>, Vector>> rrows;

   auto PatchSizes = [&](int p, Array<int> &n)
   {
      n.SetSize(dim);
      for (int d = 0; d < dim; d++) { n[d] = sext.PatchKnots(p, d).NumBasis(); }
   };
   auto Dof = [&](int p, const Array<int> &n, const int *idx)
   {
      const int g = sext.PatchDofMap(p)[TensorIndex(n, idx)];
      MFEM_VERIFY(g >= 0, "internal error: signed H1 DOF");
      return g;
   };
   // identity relations: x_a = x_b
   auto IsIdentity = [&](const Expr &e)
   {
      return e.size() == 1 && e[0].first >= 0 &&
             std::abs(e[0].second - 1.0) <= tol;
   };
   auto Root = [&](int id)
   {
      while (id >= 0 && slave[id] && IsIdentity(expr[id]))
      {
         id = expr[id][0].first;
      }
      return id;
   };
   auto SetSlave = [&](int ldof, const Expr &e)
   {
      if (IsIdentity(e) && Root(e[0].first) == Root(ldof)) { return; }
      if (slave[ldof])
      {
         if (SameExpr(expr[ldof], e, 1e-10)) { return; }
         // Two identity relations for one DOF, e.g. the corner of an n-gon
         // cell next to two neighbours that share no face: the masters are
         // the same function value, so they are identified too.
         MFEM_VERIFY(IsIdentity(e) && IsIdentity(expr[ldof]), "n-gon smooth "
                     "space: inconsistent relations for DOF " << ldof);
         const int a = Root(expr[ldof][0].first), b = Root(e[0].first);
         if (a == b) { return; }
         MFEM_VERIFY(!slave[b], "n-gon smooth space: cannot identify DOFs "
                     << a << " and " << b);
         slave[b] = true;
         expr[b] = Expr{{a, 1.0}};
         return;
      }
      slave[ldof] = true;
      expr[ldof] = e;
   };

   // 1. Conforming composite interfaces: the n-gon side is the knot
   //    insertion of the neighbour (the single ordinary piece).
   for (int ci = 0; ci < ng->NumComposite(); ci++)
   {
      const CompositeInterface &I = ng->Composite(ci);
      if (!I.conforming) { continue; }
      int ms = -1;
      for (int s = 0; s < 2; s++)
      {
         if (I.side[s].size() == 1 && ng->PatchNGon(I.side[s][0].patch) < 0)
         {
            ms = s;
         }
      }
      MFEM_VERIFY(ms >= 0, "composite interface " << I.user_face << ": a "
                  "conforming interface needs an ordinary neighbour");
      const CompositePiece &M = I.side[ms][0];
      const std::vector<CompositePiece> &S = I.side[1 - ms];
      const int nax = dim - 1;
      Array<int> nm;
      PatchSizes(M.patch, nm);

      // per axis: the master knots, the slave segments, the 1D transfer
      std::vector<SparseMatrix> T(nax);
      std::vector<std::vector<real_t>> seg_lo(nax);
      std::vector<Array<int>> seg_off(nax);
      for (int a = 0; a < nax; a++)
      {
         Knots Km = sext.PatchKnots(M.patch, M.dir[a]);
         if (M.sgn[a] < 0) { Km = Km.Reversed(); }
         // distinct segments along the axis, with one representative piece
         std::vector<std::pair<real_t, int>> segs;
         for (int i = 0; i < (int) S.size(); i++)
         {
            bool found = false;
            for (auto &x : segs)
            {
               if (std::abs(x.first - S[i].lo[a]) < 1e-12) { found = true; }
            }
            if (!found) { segs.push_back({S[i].lo[a], i}); }
         }
         std::sort(segs.begin(), segs.end());
         std::vector<Knots> K;
         int kjoint = -1;
         for (auto &x : segs)
         {
            const CompositePiece &P = S[x.second];
            Knots Ks = sext.PatchKnots(P.patch, P.dir[a]);
            if (P.sgn[a] < 0) { Ks = Ks.Reversed(); }
            K.push_back(Ks);
            seg_lo[a].push_back(x.first);
            const int c = ng->PatchNGon(P.patch);
            if (c >= 0) { kjoint = Continuity(sext, c); }
            // all pieces of this segment agree along the axis
            for (const CompositePiece &Q : S)
            {
               if (std::abs(Q.lo[a] - x.first) > 1e-12) { continue; }
               Knots Kq = sext.PatchKnots(Q.patch, Q.dir[a]);
               if (Q.sgn[a] < 0) { Kq = Kq.Reversed(); }
               VerifyKnotMatch(Ks, 1, Kq, 1, "composite interface pieces");
            }
         }
         const int p = Km.Degree();
         seg_off[a].SetSize(static_cast<int>(K.size()));
         int off = 0;
         for (int s = 0; s < (int) K.size(); s++)
         {
            seg_off[a][s] = off;
            off += K[s].NumBasis() - 1;
         }
         const Knots Kc = Concatenate(K, p, Km.Lo());
         if (K.size() > 1)
         {
            MFEM_VERIFY(kjoint >= 0, "internal error: composite joint");
            const Knots Ks = Concatenate(K, p - kjoint, Km.Lo());
            MFEM_VERIFY(KnotMatch(Ks, 1, Km, 1), "composite interface "
                        << I.user_face << " is marked conforming, but the "
                        "space's knot vectors of the two sides differ (the "
                        "neighbour must have the n-gon's knots and continuity "
                        "at the cut: use the geometry-respecting space)");
         }
         else
         {
            VerifyKnotMatch(Km, 1, K[0], 1, "composite interface");
         }
         Transfer1D(Km, Kc, T[a]);
      }

      // the slave pieces
      Array<int> nq;
      for (const CompositePiece &P : S)
      {
         PatchSizes(P.patch, nq);
         int seg[2] = {0, 0};
         for (int a = 0; a < nax; a++)
         {
            for (int s = 0; s < (int) seg_lo[a].size(); s++)
            {
               if (std::abs(seg_lo[a][s] - P.lo[a]) < 1e-12) { seg[a] = s; }
            }
         }
         const int n0 = nq[P.dir[0]];
         const int n1 = (nax > 1) ? nq[P.dir[1]] : 1;
         for (int i1 = 0; i1 < n1; i1++)
         {
            for (int i0 = 0; i0 < n0; i0++)
            {
               int idx[3] = {0, 0, 0};
               idx[P.normal_dir] = P.normal_side ? nq[P.normal_dir] - 1 : 0;
               idx[P.dir[0]] = i0;
               if (nax > 1) { idx[P.dir[1]] = i1; }
               const int ldof = Dof(P.patch, nq, idx);
               int c[2];
               c[0] = seg_off[0][seg[0]] + (P.sgn[0] > 0 ? i0 : n0 - 1 - i0);
               c[1] = (nax > 1) ? seg_off[1][seg[1]] +
                      (P.sgn[1] > 0 ? i1 : n1 - 1 - i1) : 0;
               Expr e;
               const int *J0 = T[0].GetRowColumns(c[0]);
               const real_t *V0 = T[0].GetRowEntries(c[0]);
               for (int j0 = 0; j0 < T[0].RowSize(c[0]); j0++)
               {
                  const int nj1 = (nax > 1) ? T[1].RowSize(c[1]) : 1;
                  for (int j1 = 0; j1 < nj1; j1++)
                  {
                     const int m1 = (nax > 1) ? T[1].GetRowColumns(c[1])[j1] : 0;
                     const real_t v = V0[j0]*((nax > 1) ?
                                              T[1].GetRowEntries(c[1])[j1] : 1.0);
                     if (std::abs(v) <= tol) { continue; }
                     const int m0 = J0[j0];
                     int midx[3] = {0, 0, 0};
                     midx[M.normal_dir] = M.normal_side ?
                                          nm[M.normal_dir] - 1 : 0;
                     midx[M.dir[0]] = (M.sgn[0] > 0) ? m0 :
                                      nm[M.dir[0]] - 1 - m0;
                     if (nax > 1)
                     {
                        midx[M.dir[1]] = (M.sgn[1] > 0) ? m1 :
                                         nm[M.dir[1]] - 1 - m1;
                     }
                     e.push_back({Dof(M.patch, nm, midx), v});
                  }
               }
               SetSlave(ldof, e);
            }
         }
      }
   }

   // 2. Rows across the cuts of every n-gon cell.
   std::map<std::vector<int>, int> seen; // sorted row DOFs -> first virtual
   std::vector<DenseMatrix> rowE;
   for (int c = 0; c < ng->NumNGons(); c++)
   {
      const NGonCell &cell = ng->NGon(c);
      const int k = Continuity(sext, c);
      const int kg = GeometryContinuity(sext, geometry, c);
      if (k <= 0) { continue; } // C0: nothing to add
      // the rows of this cell must not overlap
      std::vector<bool> used_here;
      std::map<int, bool> used;
      for (const NGonCut &cut : cell.cuts)
      {
         const int ba = cut.block[0], bb = cut.block[1];
         const int pa = cell.blocks[ba], pb = cell.blocks[bb];
         const int da = cut.dir[0], db = cut.dir[1];
         Array<int> na, nb;
         PatchSizes(pa, na);
         PatchSizes(pb, nb);
         // running directions of a and the matching ones of b (same half)
         std::vector<int> ra, rb;
         for (int d = 0; d < dim; d++)
         {
            if (d == da) { continue; }
            const int h = cell.Half(ba, d, dim);
            int match = -1;
            for (int e = 0; e < dim; e++)
            {
               if (e == db) { continue; }
               if (cell.Half(bb, e, dim) == h) { match = e; }
            }
            MFEM_VERIFY(match >= 0, "internal error: n-gon cut directions");
            MFEM_VERIFY(na[d] == nb[match], "n-gon cell " << c << ": the "
                        "blocks of a cut have different sizes along it");
            ra.push_back(d);
            rb.push_back(match);
         }
         // smooth rows along every running direction
         std::vector<int> m(ra.size());
         for (size_t r = 0; r < ra.size(); r++)
         {
            m[r] = (cell.Half(ba, ra[r], dim) < 0) ? na[ra[r]] :
                   SmoothRows(sext, geometry, pa, ra[r], kg, k);
         }
         // the smoothing matrix of the cut
         const Knots Ka = sext.PatchKnots(pa, da);
         const Knots Kb = sext.PatchKnots(pb, db);
         const int p = Ka.Degree();
         MFEM_VERIFY(Kb.Degree() == p, "n-gon cell " << c << ": different "
                     "degrees across a cut");
         MFEM_VERIFY(Ka.ClampedHi() && Kb.ClampedHi(), "internal error: cut "
                     "not clamped");
         Vector kl(p), kr(p);
         const int La = Ka.Size(), Lb = Kb.Size();
         for (int i = 0; i < p; i++)
         {
            kl(i) = Ka[La - (p + 1) - p + i] - Ka[La - 1];
            kr(i) = Kb[Lb - 1] - Kb[Lb - (p + 1) - 1 - i];
         }
         DenseMatrix E;
         SmoothingMatrix(kl, 0.0, kr, p, k, E);
         DenseMatrix EtE(k + 1), Rloc(k + 1, 2*k + 1);
         MultAtB(E, E, EtE);
         EtE.Invert();
         MultABt(EtE, E, Rloc);

         const int nr0 = m.size() > 0 ? m[0] : 1;
         const int nr1 = m.size() > 1 ? m[1] : 1;
         for (int j1 = 0; j1 < nr1; j1++)
         {
            for (int j0 = 0; j0 < nr0; j0++)
            {
               const int j[2] = {j0, j1};
               std::vector<int> w(2*k + 1);
               int ia[3] = {0, 0, 0}, ib[3] = {0, 0, 0};
               for (size_t r = 0; r < ra.size(); r++)
               {
                  ia[ra[r]] = j[r];
                  ib[rb[r]] = j[r];
               }
               for (int i = 0; i <= k; i++)
               {
                  ia[da] = na[da] - 1 - k + i;
                  w[i] = Dof(pa, na, ia);
               }
               ib[db] = nb[db] - 1;
               MFEM_VERIFY(Dof(pb, nb, ib) == w[k], "internal error: the "
                           "blocks of a cut do not share the cut DOFs");
               for (int i = 1; i <= k; i++)
               {
                  ib[db] = nb[db] - 1 - i;
                  w[k + i] = Dof(pb, nb, ib);
               }
               for (int x : w)
               {
                  MFEM_VERIFY(!used[x], "n-gon cell " << c << ": rows of "
                              "different cuts overlap (cap too small)");
                  used[x] = true;
               }
               // rows on a conforming composite interface follow from it
               int nslave = 0;
               for (int x : w) { nslave += slave[x]; }
               if (nslave == 2*k + 1) { continue; }
               MFEM_VERIFY(nslave == 0, "internal error: a row is partly on "
                           "a composite interface");
               std::vector<int> key(w);
               std::sort(key.begin(), key.end());
               auto it = seen.find(key);
               if (it != seen.end())
               {
                  // the same row of a neighbouring cell (shared glued face)
                  continue;
               }
               const int v0 = nvirtual;
               seen[key] = v0;
               nvirtual += k + 1;
               nrows++;
               for (int i = 0; i < 2*k + 1; i++)
               {
                  Expr e;
                  for (int q = 0; q <= k; q++)
                  {
                     if (std::abs(E(i, q)) > tol) { e.push_back({-1 - (v0 + q), E(i, q)}); }
                  }
                  SetSlave(w[i], e);
               }
               Array<int> wl(2*k + 1);
               for (int i = 0; i < 2*k + 1; i++) { wl[i] = w[i]; }
               for (int q = 0; q <= k; q++)
               {
                  Vector rv(2*k + 1);
                  for (int i = 0; i < 2*k + 1; i++) { rv(i) = Rloc(q, i); }
                  rrows.push_back({wl, rv});
               }
            }
         }
      }
   }

   // 3. True DOFs: the free C0 DOFs (in order), then the virtual ones.
   Array<int> tdof(ndofs);
   int nfree = 0;
   for (int i = 0; i < ndofs; i++) { tdof[i] = slave[i] ? -1 : nfree++; }
   const int ntrue = nfree + nvirtual;
   auto Base = [&](int id) { return (id >= 0) ? tdof[id] : nfree + (-1 - id); };

   // resolve chains (a master that is a slave)
   std::function<void(int, real_t, std::map<int, real_t>&, int)> Add;
   Add = [&](int id, real_t s, std::map<int, real_t> &row, int depth)
   {
      MFEM_VERIFY(depth < 16, "n-gon smooth space: cyclic relations");
      if (id >= 0 && slave[id])
      {
         for (auto &t : expr[id]) { Add(t.first, s*t.second, row, depth + 1); }
         return;
      }
      row[Base(id)] += s;
   };

   Pm.reset(new SparseMatrix(ndofs, ntrue));
   for (int i = 0; i < ndofs; i++)
   {
      if (!slave[i]) { Pm->Add(i, tdof[i], 1.0); continue; }
      std::map<int, real_t> row;
      for (auto &t : expr[i]) { Add(t.first, t.second, row, 0); }
      for (auto &x : row)
      {
         if (std::abs(x.second) > tol) { Pm->Add(i, x.first, x.second); }
      }
   }
   Pm->Finalize();

   Rm.reset(new SparseMatrix(ntrue, ndofs));
   for (int i = 0; i < ndofs; i++)
   {
      if (!slave[i]) { Rm->Add(tdof[i], i, 1.0); }
   }
   for (int v = 0; v < nvirtual; v++)
   {
      const Array<int> &w = rrows[v].first;
      const Vector &c = rrows[v].second;
      for (int i = 0; i < w.Size(); i++)
      {
         if (std::abs(c(i)) > tol) { Rm->Add(nfree + v, w[i], c(i)); }
      }
   }
   Rm->Finalize();

   // R P = I
   std::unique_ptr<SparseMatrix> RP(Mult(*Rm, *Pm));
   real_t err = 0.0;
   for (int i = 0; i < RP->Height(); i++)
   {
      const int *J = RP->GetRowColumns(i);
      const real_t *V = RP->GetRowEntries(i);
      bool diag = false;
      for (int j = 0; j < RP->RowSize(i); j++)
      {
         diag = diag || (J[j] == i);
         err = std::max(err, std::abs(V[j] - (J[j] == i ? 1.0 : 0.0)));
      }
      if (!diag) { err = std::max(err, real_t(1.0)); }
   }
   MFEM_VERIFY(err < 1e-10, "n-gon smooth space: R P != I (error " << err
               << ")");
}

} // namespace nurbs

} // namespace mfem
