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

#include "space_ext.hpp"
#include "../fe/fe_fixed_order.hpp"
#include "../../mesh/nurbs/transfer1d.hpp"
#include "../../mesh/nurbs/tensor.hpp"
#include "../../linalg/vector.hpp"
#include "../fespace.hpp"

#include <cmath>

namespace mfem
{

namespace nurbs
{

SpaceExtension::SpaceExtension(const MeshExtension &mext_,
                               const SpaceSpec &spec_, bool rational_)
   : mext(mext_), spec(spec_), rational(rational_)
{
   MFEM_VERIFY(static_cast<int>(spec.cls.size()) == mext.NumClasses(),
               "SpaceExtension: one class spec per knot class is needed");
   MFEM_VERIFY(default_rational_dofs == RationalDofs::Homogeneous,
               "only homogeneous rational DOFs are implemented");
   BuildPatches();
   BuildElementTables();
   BuildBdrElementTables();
}

SpaceExtension::SpaceExtension(const MeshExtension &mext_,
                               const SpaceSpec &spec_, SpaceType type_,
                               int l2_map_type_)
   : mext(mext_), spec(spec_), rational(false), type(type_),
     l2_map_type(l2_map_type_)
{
   MFEM_VERIFY(static_cast<int>(spec.cls.size()) == mext.NumClasses(),
               "SpaceExtension: one class spec per knot class is needed");
   if (type == SpaceType::H1)
   {
      BuildPatches();
      BuildElementTables();
      BuildBdrElementTables();
      return;
   }
   // n-gon meshes: H1, and L2 in the DG mode (no smooth space)
   MFEM_VERIFY(!mext.GetNGonData() || (type == SpaceType::L2 &&
                                       !mext.GetNGonData()->NeedsSmoothSpace()),
               "SpaceExtension: H(curl), H(div) and L2 "
               "de Rham spaces on a mesh with n-gon NURBS cells are not "
               "supported (out of scope: H1 only; for L2 use the DG mode, "
               "Mesh::DetachNURBSInterfaces)");
   MFEM_VERIFY(type == SpaceType::L2 || mext.Dimension() >= 2,
               "SpaceExtension: H(div) and H(curl) need dimension 2 or 3");
   // the stitching of H(div) and H(curl) reads the topology directly
   MFEM_VERIFY(type == SpaceType::L2 || !mext.HasDetachedFaces(),
               "SpaceExtension: H(div) and H(curl) spaces on a mesh with "
               "detached interfaces are not supported");
   MFEM_VERIFY(type != SpaceType::L2 || l2_map_type == FiniteElement::VALUE ||
               l2_map_type == FiniteElement::INTEGRAL,
               "SpaceExtension: L2 map type VALUE or INTEGRAL");
   BuildComponents();
   BuildComponentElementTables();
   BuildComponentBdrElementTables();
}

SpaceSpec SpaceExtension::DeRhamSpec(const MeshExtension &mext,
                                     const SpaceSpec &geometry, int p)
{
   MFEM_VERIFY(p >= 0, "DeRhamSpec: negative degree");
   SpaceSpec s = GeometryRespectingSpec(mext, geometry, p + 1);
   for (ClassSpace &cs : s.cls)
   {
      cs.degree = p;
      const int nb = cs.mult.Size();
      cs.mult[0] = cs.mult[nb - 1] = p + 1;
      for (int i = 1; i < nb - 1; i++)
      {
         MFEM_VERIFY(cs.mult[i] <= p + 1, "DeRhamSpec: internal error");
      }
   }
   return s;
}

const Knots &SpaceExtension::ComponentKnots(int c, int p, int d) const
{
   if (type == SpaceType::H1)
   {
      MFEM_ASSERT(c == 0, "invalid component");
      return patches[p]->GetKnots(d);
   }
   return comp[c][p].kv[d];
}

const Array<int> &SpaceExtension::ComponentDofMap(int c, int p) const
{
   if (type == SpaceType::H1)
   {
      MFEM_ASSERT(c == 0, "invalid component");
      return PatchDofMap(p);
   }
   return comp[c][p].map;
}

SpaceSpec SpaceExtension::GeometryRespectingSpec(const MeshExtension &mext,
                                                 const SpaceSpec &geometry,
                                                 int p)
{
   SpaceSpec s;
   s.cls.resize(mext.NumClasses());
   for (int c = 0; c < mext.NumClasses(); c++)
   {
      const Breakpoints &b = mext.GetBreakpoints(c);
      const ClassSpace &gc = geometry.cls[c];
      MFEM_VERIFY(gc.mult.Size() == b.NumValues(), "GeometryRespectingSpec: "
                  "the geometry spec does not match the breakpoints");
      const int q = gc.degree;
      ClassSpace &cs = s.cls[c];
      cs.degree = p;
      cs.mult.SetSize(b.NumValues());
      const int nb = b.NumValues();
      for (int i = 0; i < nb; i++)
      {
         if (i == 0 || i == nb - 1) { cs.mult[i] = p + 1; }
         else if (b.inserted[i]) { cs.mult[i] = 1; }
         else if (p >= q) { cs.mult[i] = gc.mult[i] + (p - q); }
         else { cs.mult[i] = std::max(1, gc.mult[i] - (q - p)); }
      }
   }
   return s;
}

SpaceSpec SpaceExtension::GeometryRespectingSpec(const MeshExtension &mext,
                                                 const SpaceSpec &geometry,
                                                 const Array<int> &degrees)
{
   MFEM_VERIFY(degrees.Size() == mext.NumClasses(), "GeometryRespectingSpec: "
               "one degree per knot class is needed");
   SpaceSpec s;
   s.cls.resize(mext.NumClasses());
   for (int c = 0; c < mext.NumClasses(); c++)
   {
      s.cls[c] = GeometryRespectingSpec(mext, geometry, degrees[c]).cls[c];
   }
   return s;
}

SpaceSpec SpaceExtension::MaxSmoothSpec(const MeshExtension &mext,
                                        const SpaceSpec &geometry, int p)
{
   SpaceSpec s;
   s.cls.resize(mext.NumClasses());
   for (int c = 0; c < mext.NumClasses(); c++)
   {
      const Breakpoints &b = mext.GetBreakpoints(c);
      const ClassSpace &gc = geometry.cls[c];
      MFEM_VERIFY(gc.mult.Size() == b.NumValues(), "MaxSmoothSpec: the "
                  "geometry spec does not match the breakpoints");
      ClassSpace &cs = s.cls[c];
      cs.degree = p;
      cs.mult.SetSize(b.NumValues());
      const int nb = b.NumValues();
      for (int i = 0; i < nb; i++)
      {
         if (i == 0 || i == nb - 1) { cs.mult[i] = p + 1; }
         else if (b.inserted[i]) { cs.mult[i] = 1; }
         else { cs.mult[i] = std::min(gc.mult[i], p + 1); }
      }
   }
   return s;
}

SpaceSpec SpaceExtension::RefinedSpec(const MeshExtension &new_mext) const
{
   MFEM_VERIFY(new_mext.NumClasses() == mext.NumClasses(),
               "RefinedSpec: different patch topology");
   SpaceSpec s;
   s.cls.resize(new_mext.NumClasses());
   for (int c = 0; c < new_mext.NumClasses(); c++)
   {
      Vector obp;
      Array<int> omult;
      class_knots[c].GetBreakpoints(obp, omult);
      const Breakpoints &b = new_mext.GetBreakpoints(c);
      const real_t tol = knot_tol*(b.values(b.NumValues() - 1) - b.values(0));
      ClassSpace &cs = s.cls[c];
      cs.degree = spec.cls[c].degree;
      cs.mult.SetSize(b.NumValues());
      int k = 0;
      for (int i = 0; i < b.NumValues(); i++)
      {
         while (k < obp.Size() && obp(k) < b.values(i) - tol) { k++; }
         if (k < obp.Size() && std::abs(obp(k) - b.values(i)) <= tol)
         {
            cs.mult[i] = omult[k];
         }
         else
         {
            cs.mult[i] = 1;
         }
      }
      MFEM_VERIFY(std::abs(b.values(0) - obp(0)) <= tol &&
                  std::abs(b.values(b.NumValues() - 1) - obp(obp.Size() - 1)) <= tol,
                  "RefinedSpec: the parameter domain changed");
   }
   return s;
}

void SpaceExtension::BuildPatches()
{
   const int nc = mext.NumClasses();
   class_knots.clear();
   Array<int> npc(nc);
   for (int c = 0; c < nc; c++)
   {
      class_knots.push_back(spec.ClassKnots(mext, c));
      npc[c] = class_knots[c].NumBasis();
   }
   patches.clear();
   const int dim = mext.Dimension();
   for (int p = 0; p < mext.NumPatches(); p++)
   {
      std::vector<Knots> kv;
      for (int d = 0; d < dim; d++)
      {
         const ClassDirection cd = mext.PatchDirection(p, d);
         const Knots &k = class_knots[cd.kclass];
         kv.push_back(cd.reversed ? k.Reversed() : k);
      }
      patches.emplace_back(Patch::New(kv));
   }
   dof_numbering.reset(new EntityNumbering(mext, npc));
}

void SpaceExtension::BuildElementTables()
{
   const int dim = mext.Dimension();
   const int ne = mext.GetNE();
   const int map_type = rational ? FiniteElement::RATIONAL_VALUE
                        : FiniteElement::VALUE;
   el_type.SetSize(ne);
   elements.clear();
   std::map<std::array<int, 3>, int> type_of;

   el_dof.MakeI(ne);
   // first pass: sizes; second pass: entries
   for (int pass = 0; pass < 2; pass++)
   {
      for (int p = 0; p < mext.NumPatches(); p++)
      {
         const Patch &P = *patches[p];
         const Array<int> &map = PatchDofMap(p);
         int ns[3] = {1, 1, 1}, deg[3] = {0, 0, 0}, nb[3] = {1, 1, 1};
         std::vector<Array<int>> span(3), grp(3);
         for (int d = 0; d < dim; d++)
         {
            const Knots &K = P.GetKnots(d);
            ns[d] = K.NumSpans();
            deg[d] = K.Degree();
            nb[d] = K.NumBasis();
            span[d].SetSize(ns[d]);
            grp[d].SetSize(ns[d]);
            for (int k = 0; k < ns[d]; k++)
            {
               span[d][k] = K.SpanIndex(k);
               if (pass == 0) { grp[d][k] = groups.FindOrAdd(K, span[d][k]); }
            }
         }
         const int e0 = mext.PatchElementOffset(p);
         for (int k = 0; k < ns[2]; k++)
         {
            for (int j = 0; j < ns[1]; j++)
            {
               for (int i = 0; i < ns[0]; i++)
               {
                  const int e = e0 + i + ns[0]*(j + ns[1]*k);
                  if (pass == 0)
                  {
                     std::array<int, 3> key = {grp[0][i],
                                               dim > 1 ? grp[1][j] : -1,
                                               dim > 2 ? grp[2][k] : -1
                                              };
                     auto it = type_of.find(key);
                     if (it == type_of.end())
                     {
                        const Group1D *g3[3];
                        for (int d = 0; d < dim; d++) { g3[d] = &groups.Get(key[d]); }
                        elements.emplace_back(new H1TensorElement(dim, g3, map_type));
                        it = type_of.insert({key, static_cast<int>(elements.size()) - 1}).first;
                     }
                     el_type[e] = it->second;
                     el_dof.AddColumnsInRow(e, (deg[0] + 1)*(deg[1] + 1)*(deg[2] + 1));
                     continue;
                  }
                  const int s0 = span[0][i] - deg[0];
                  const int s1 = (dim > 1) ? span[1][j] - deg[1] : 0;
                  const int s2 = (dim > 2) ? span[2][k] - deg[2] : 0;
                  for (int c = 0; c <= deg[2]; c++)
                  {
                     for (int b = 0; b <= deg[1]; b++)
                     {
                        for (int a = 0; a <= deg[0]; a++)
                        {
                           const int loc = (s0 + a) + nb[0]*((s1 + b) + nb[1]*(s2 + c));
                           el_dof.AddConnection(e, map[loc]);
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

void SpaceExtension::BuildBdrElementTables()
{
   const int dim = mext.Dimension();
   const int nbe = mext.GetNBE();
   const int map_type = rational ? FiniteElement::RATIONAL_VALUE
                        : FiniteElement::VALUE;
   bel_type.SetSize(nbe);
   bdr_elements.clear();
   bel_dof.MakeI(nbe);

   if (dim == 1)
   {
      bdr_elements.emplace_back(new PointFiniteElement);
      for (int be = 0; be < nbe; be++)
      {
         bel_type[be] = 0;
         bel_dof.AddColumnsInRow(be, 1);
      }
      bel_dof.MakeJ();
      for (int b = 0; b < mext.NumBdrPatches(); b++)
      {
         bel_dof.AddConnection(mext.BdrPatchElementOffset(b),
                               BdrPatchDofMap(b)[0]);
      }
      bel_dof.ShiftUpI();
      return;
   }

   std::map<std::array<int, 2>, int> type_of;
   const int bdim = dim - 1;
   for (int pass = 0; pass < 2; pass++)
   {
      for (int b = 0; b < mext.NumBdrPatches(); b++)
      {
         const Array<int> &map = BdrPatchDofMap(b);
         int ns[2] = {1, 1}, deg[2] = {0, 0}, nb[2] = {1, 1};
         std::vector<Array<int>> span(2), grp(2);
         for (int d = 0; d < bdim; d++)
         {
            const ClassDirection cd = mext.BdrPatchDirection(b, d);
            const Knots &kc = class_knots[cd.kclass];
            const Knots K = cd.reversed ? kc.Reversed() : kc;
            ns[d] = K.NumSpans();
            deg[d] = K.Degree();
            nb[d] = K.NumBasis();
            span[d].SetSize(ns[d]);
            grp[d].SetSize(ns[d]);
            for (int k = 0; k < ns[d]; k++)
            {
               span[d][k] = K.SpanIndex(k);
               if (pass == 0) { grp[d][k] = groups.FindOrAdd(K, span[d][k]); }
            }
         }
         const int e0 = mext.BdrPatchElementOffset(b);
         for (int j = 0; j < ns[1]; j++)
         {
            for (int i = 0; i < ns[0]; i++)
            {
               const int be = e0 + i + ns[0]*j;
               if (pass == 0)
               {
                  std::array<int, 2> key = {grp[0][i], bdim > 1 ? grp[1][j] : -1};
                  auto it = type_of.find(key);
                  if (it == type_of.end())
                  {
                     const Group1D *g2[2];
                     for (int d = 0; d < bdim; d++) { g2[d] = &groups.Get(key[d]); }
                     bdr_elements.emplace_back(new H1TensorElement(bdim, g2, map_type));
                     it = type_of.insert({key, static_cast<int>(bdr_elements.size()) - 1}).first;
                  }
                  bel_type[be] = it->second;
                  bel_dof.AddColumnsInRow(be, (deg[0] + 1)*(deg[1] + 1));
                  continue;
               }
               const int s0 = span[0][i] - deg[0];
               const int s1 = (bdim > 1) ? span[1][j] - deg[1] : 0;
               for (int bb = 0; bb <= deg[1]; bb++)
               {
                  for (int a = 0; a <= deg[0]; a++)
                  {
                     bel_dof.AddConnection(be, map[(s0 + a) + nb[0]*(s1 + bb)]);
                  }
               }
            }
         }
      }
      if (pass == 0) { bel_dof.MakeJ(); }
   }
   bel_dof.ShiftUpI();
}

std::size_t SpaceExtension::ElementViewMemory() const
{
   std::size_t m = el_type.Capacity()*sizeof(int) +
                   bel_type.Capacity()*sizeof(int);
   m += elements.size()*(sizeof(H1TensorElement) + sizeof(void*));
   m += bdr_elements.size()*(sizeof(H1TensorElement) + sizeof(void*));
   for (int g = 0; g < groups.Size(); g++)
   {
      m += sizeof(Group1D) + 4*sizeof(real_t)*groups.Get(g).Degree() + 2*sizeof(
              real_t);
   }
   return m;
}

// ---------------------------------------------------------------------------
// TransferOperator

/// The factors (p + 1)/(t_{i+p+1} - t_i) of the derivative scaled B-splines
/// of @a k (Group1D::SpanScale()).
static void DerivativeScales(const Knots &k, Vector &s)
{
   const int p = k.Degree();
   s.SetSize(k.NumBasis());
   for (int i = 0; i < s.Size(); i++) { s(i) = (p + 1)/(k[i + p + 1] - k[i]); }
}

TransferOperator::TransferOperator(const SpaceExtension &from,
                                   const SpaceExtension &to, int vdim_,
                                   int ordering_)
   : Operator(vdim_*to.GetNDofs(), vdim_*from.GetNDofs()),
     vdim(vdim_), ordering(ordering_), nfrom(from.GetNDofs()),
     nto(to.GetNDofs())
{
   Array<int> patches(to.GetMeshExtension().NumPatches());
   for (int p = 0; p < patches.Size(); p++) { patches[p] = p; }
   Init(from, to, patches, nullptr, nullptr);
}

TransferOperator::TransferOperator(const SpaceExtension &from,
                                   const SpaceExtension &to, int vdim_,
                                   int ordering_, const Array<int> &patches,
                                   const Array<int> &from_g2l, int nfrom_local,
                                   const Array<int> &to_g2l, int nto_local)
   : Operator(vdim_*nto_local, vdim_*nfrom_local),
     vdim(vdim_), ordering(ordering_), nfrom(nfrom_local), nto(nto_local)
{
   Init(from, to, patches, &from_g2l, &to_g2l);
}

void TransferOperator::Init(const SpaceExtension &from,
                            const SpaceExtension &to,
                            const Array<int> &patches,
                            const Array<int> *from_g2l,
                            const Array<int> *to_g2l)
{
   const MeshExtension &mf = from.GetMeshExtension();
   const MeshExtension &mt = to.GetMeshExtension();
   MFEM_VERIFY(mf.NumPatches() == mt.NumPatches() &&
               mf.Dimension() == mt.Dimension(),
               "TransferOperator: different patch topologies");
   const int dim = mt.Dimension();
   const int np = patches.Size();
   Array<bool> written(nto);
   written = false;
   // global -> local DOF (identity without maps; -1: not local)
   auto Local = [](const Array<int> *g2l, Array<int> &map)
   {
      if (!g2l) { return; }
      for (int i = 0; i < map.Size(); i++) { map[i] = (*g2l)[map[i]]; }
   };
   // signed map -> DOFs and signs
   auto Split = [](const Array<int> &smap, Array<int> &map, Array<int> &sign)
   {
      map.SetSize(smap.Size());
      sign.SetSize(smap.Size());
      for (int i = 0; i < smap.Size(); i++)
      {
         map[i] = (smap[i] >= 0) ? smap[i] : -1 - smap[i];
         sign[i] = (smap[i] >= 0) ? 1 : -1;
      }
   };
   // tensor index <-> multi-index (direction 0 fastest)
   auto Multi = [dim](int i, const int *n, int *m)
   {
      for (int k = 0; k < dim; k++) { m[k] = i % n[k]; i /= n[k]; }
   };
   auto Flat = [dim](const int *m, const int *n)
   {
      int i = 0;
      for (int k = dim - 1; k >= 0; k--) { i = i*n[k] + m[k]; }
      return i;
   };
   MFEM_VERIFY(from.Type() == to.Type() &&
               from.NumComponents() == to.NumComponents(),
               "TransferOperator: different space types");
   const int nc = to.NumComponents();
   pd.clear();
   for (int q = 0; q < np; q++)
   {
      const int p = patches[q];
      for (int c = 0; c < nc; c++)
      {
         // the whole patch: maps, signs and the 1D operators
         Array<int> fmap, fsign, tmap, tsign;
         Split(from.ComponentDofMap(c, p), fmap, fsign);
         Split(to.ComponentDofMap(c, p), tmap, tsign);
         Local(from_g2l, fmap);
         Local(to_g2l, tmap);
         int fn[3] = {1, 1, 1}, tn[3] = {1, 1, 1};
         std::vector<std::unique_ptr<SparseMatrix>> T;
         for (int k = 0; k < dim; k++)
         {
            const Knots &kf = from.ComponentKnots(c, p, k);
            const Knots &kt = to.ComponentKnots(c, p, k);
            fn[k] = kf.NumBasis();
            tn[k] = kt.NumBasis();
            T.emplace_back(new SparseMatrix);
            Transfer1D(kf, kt, *T.back());
            MFEM_VERIFY(from.IsDerivativeScaled(c, k) ==
                        to.IsDerivativeScaled(c, k), "different spaces");
            if (from.IsDerivativeScaled(c, k))
            {
               // coefficients of the scaled bases: b = S_to^-1 T S_from a
               Vector sf, st;
               DerivativeScales(kf, sf);
               DerivativeScales(kt, st);
               st.Reciprocal();
               T.back()->ScaleColumns(sf);
               T.back()->ScaleRows(st);
            }
         }

         // A part of a patch (parallel boxes): the bounding box of the local
         // target DOFs, and the source range their rows need.
         int lo[3] = {0, 0, 0}, hi[3] = {-1, -1, -1};
         bool any = false;
         for (int i = 0; i < tmap.Size(); i++)
         {
            if (tmap[i] < 0) { continue; }
            int m[3];
            Multi(i, tn, m);
            for (int k = 0; k < dim; k++)
            {
               lo[k] = any ? std::min(lo[k], m[k]) : m[k];
               hi[k] = any ? std::max(hi[k], m[k]) : m[k];
            }
            any = true;
         }
         if (!any) { continue; }
         int clo[3], chi[3];
         pd.emplace_back(new PatchData);
         PatchData &d = *pd.back();
         d.from_n.SetSize(dim);
         d.to_n.SetSize(dim);
         for (int k = 0; k < dim; k++)
         {
            const SparseMatrix &Tk = *T[k];
            clo[k] = fn[k];
            chi[k] = -1;
            for (int r = lo[k]; r <= hi[k]; r++)
            {
               for (int j = Tk.GetI()[r]; j < Tk.GetI()[r + 1]; j++)
               {
                  clo[k] = std::min(clo[k], Tk.GetJ()[j]);
                  chi[k] = std::max(chi[k], Tk.GetJ()[j]);
               }
            }
            MFEM_VERIFY(chi[k] >= clo[k], "internal error: empty rows");
            d.to_n[k] = hi[k] - lo[k] + 1;
            d.from_n[k] = chi[k] - clo[k] + 1;
            auto *S = new SparseMatrix(d.to_n[k], d.from_n[k]);
            for (int r = lo[k]; r <= hi[k]; r++)
            {
               for (int j = Tk.GetI()[r]; j < Tk.GetI()[r + 1]; j++)
               {
                  S->Set(r - lo[k], Tk.GetJ()[j] - clo[k], Tk.GetData()[j]);
               }
            }
            S->Finalize();
            d.T.emplace_back(S);
         }
         int tsub = 1, fsub = 1;
         for (int k = 0; k < dim; k++) { tsub *= d.to_n[k]; fsub *= d.from_n[k]; }
         d.to_map.SetSize(tsub);
         d.to_sign.SetSize(tsub);
         d.owner.SetSize(tsub);
         for (int i = 0; i < tsub; i++)
         {
            int m[3];
            Multi(i, d.to_n.GetData(), m);
            for (int k = 0; k < dim; k++) { m[k] += lo[k]; }
            const int f = Flat(m, tn);
            d.to_map[i] = tmap[f];
            d.to_sign[i] = tsign[f];
         }
         d.from_map.SetSize(fsub);
         d.from_sign.SetSize(fsub);
         for (int i = 0; i < fsub; i++)
         {
            int m[3];
            Multi(i, d.from_n.GetData(), m);
            for (int k = 0; k < dim; k++) { m[k] += clo[k]; }
            const int f = Flat(m, fn);
            d.from_map[i] = fmap[f];
            d.from_sign[i] = fsign[f];
         }
         // Every source DOF a local target DOF depends on must be local (true
         // for knot insertion: the support of such a source function contains
         // the support of the target function, which meets a local element;
         // so no data beyond the band is needed, also at box corners).
         for (int i = 0; i < tsub; i++)
         {
            if (d.to_map[i] < 0) { continue; }
            int m[3];
            Multi(i, d.to_n.GetData(), m);
            int jb[3] = {0, 0, 0}, je[3] = {1, 1, 1};
            for (int k = 0; k < dim; k++)
            {
               jb[k] = d.T[k]->GetI()[m[k]];
               je[k] = d.T[k]->GetI()[m[k] + 1];
            }
            for (int j2 = jb[2]; j2 < je[2]; j2++)
            {
               for (int j1 = jb[1]; j1 < je[1]; j1++)
               {
                  for (int j0 = jb[0]; j0 < je[0]; j0++)
                  {
                     const int jj[3] = {j0, j1, j2};
                     int fm[3] = {0, 0, 0};
                     for (int k = 0; k < dim; k++)
                     {
                        fm[k] = d.T[k]->GetJ()[jj[k]];
                     }
                     MFEM_VERIFY(d.from_map[Flat(fm, d.from_n.GetData())] >= 0,
                                 "TransferOperator: a local target DOF needs "
                                 "a source DOF that is not local");
                  }
               }
            }
         }
         for (int i = 0; i < tsub; i++)
         {
            const int t = d.to_map[i];
            d.owner[i] = (t >= 0) && !written[t];
            if (t >= 0) { written[t] = true; }
         }
      }
   }
   for (int i = 0; i < nto; i++)
   {
      MFEM_VERIFY(written[i], "TransferOperator: a target DOF is in none of "
                  "the patches");
   }
}

int TransferOperator::VIndex(int dof, int comp, int ndofs) const
{
   return (ordering == Ordering::byNODES) ? dof + comp*ndofs
          : dof*vdim + comp;
}

void TransferOperator::Mult(const Vector &x, Vector &y) const
{
   MFEM_VERIFY(x.Size() == Width() && y.Size() == Height(),
               "TransferOperator::Mult: invalid sizes");
   for (const auto &dp : pd)
   {
      const PatchData &d = *dp;
      const int Nf = d.from_map.Size(), Nt = d.to_map.Size();
      Vector xp(Nf*vdim), yp;
      for (int c = 0; c < vdim; c++)
      {
         for (int i = 0; i < Nf; i++)
         {
            xp(i + Nf*c) = (d.from_map[i] < 0) ? 0.0 :
                           d.from_sign[i]*x(VIndex(d.from_map[i], c, nfrom));
         }
      }
      Array<const SparseMatrix*> A(static_cast<int>(d.T.size()));
      for (int k = 0; k < A.Size(); k++) { A[k] = d.T[k].get(); }
      ApplyKronecker(A, d.from_n, vdim, xp, yp);
      for (int c = 0; c < vdim; c++)
      {
         for (int i = 0; i < Nt; i++)
         {
            if (d.owner[i])
            {
               y(VIndex(d.to_map[i], c, nto)) = d.to_sign[i]*yp(i + Nt*c);
            }
         }
      }
   }
}

void TransferOperator::MultTranspose(const Vector &x, Vector &y) const
{
   MFEM_VERIFY(x.Size() == Height() && y.Size() == Width(),
               "TransferOperator::MultTranspose: invalid sizes");
   y = 0.0;
   for (const auto &dp : pd)
   {
      const PatchData &d = *dp;
      const int Nf = d.from_map.Size(), Nt = d.to_map.Size();
      Vector xp(Nt*vdim), yp;
      for (int c = 0; c < vdim; c++)
      {
         for (int i = 0; i < Nt; i++)
         {
            xp(i + Nt*c) = d.owner[i] ?
                           d.to_sign[i]*x(VIndex(d.to_map[i], c, nto)) : 0.0;
         }
      }
      std::vector<std::unique_ptr<SparseMatrix>> Tt;
      Array<const SparseMatrix*> A(static_cast<int>(d.T.size()));
      for (int k = 0; k < A.Size(); k++)
      {
         Tt.emplace_back(mfem::Transpose(*d.T[k]));
         A[k] = Tt.back().get();
      }
      ApplyKronecker(A, d.to_n, vdim, xp, yp);
      for (int c = 0; c < vdim; c++)
      {
         for (int i = 0; i < Nf; i++)
         {
            if (d.from_map[i] < 0) { continue; }
            y(VIndex(d.from_map[i], c, nfrom)) += d.from_sign[i]*yp(i + Nf*c);
         }
      }
   }
}

} // namespace nurbs

} // namespace mfem
