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

#include "ngon.hpp"
#include "../mesh.hpp"

#include <sstream>

namespace mfem
{

namespace nurbs
{

void SmoothingMatrix(const Vector &kl, real_t c, const Vector &kr, int p,
                     int k, DenseMatrix &E)
{
   MFEM_VERIFY(kl.Size() == p && kr.Size() == p, "SmoothingMatrix: need p "
               "knots on each side of the cut");
   MFEM_VERIFY(0 <= k && k <= p - 1, "SmoothingMatrix: invalid continuity "
               << k << " for degree " << p);
   // local knot vector: kl, c^(p-k), kr (relative to c)
   std::vector<real_t> t;
   for (int i = 0; i < p; i++)
   {
      MFEM_VERIFY(kl(i) < c, "SmoothingMatrix: left knot not below the cut");
      t.push_back(kl(i) - c);
   }
   for (int i = 0; i < p - k; i++) { t.push_back(0.0); }
   for (int i = 0; i < p; i++)
   {
      MFEM_VERIFY(kr(i) > c, "SmoothingMatrix: right knot not above the cut");
      t.push_back(kr(i) - c);
   }
   // C(i, j): coefficient of local B-spline i in terms of smooth function j;
   // the k+1 smooth functions are the local B-splines p-k-1 ... p-1.
   int n = static_cast<int>(t.size()) - p - 1;
   DenseMatrix C(n, k + 1);
   C = 0.0;
   for (int j = 0; j <= k; j++) { C(p - k - 1 + j, j) = 1.0; }
   for (int ins = 0; ins < k; ins++)
   {
      // insertion span: s = index of the last knot <= 0
      int s = 0;
      for (int i = 0; i < (int) t.size(); i++) { if (t[i] <= 0.0) { s = i; } }
      DenseMatrix Q(n + 1, k + 1);
      Q = 0.0;
      for (int i = 0; i <= n; i++)
      {
         real_t a;
         if (i <= s - p) { a = 1.0; }
         else if (i > s) { a = 0.0; }
         else
         {
            const real_t d = t[i + p] - t[i];
            a = (d > 0.0) ? (0.0 - t[i])/d : 0.0;
         }
         for (int j = 0; j <= k; j++)
         {
            real_t v = 0.0;
            if (i < n) { v += a*C(i, j); }
            if (i > 0) { v += (1.0 - a)*C(i - 1, j); }
            Q(i, j) = v;
         }
      }
      C = Q;
      n++;
      t.insert(t.begin() + s + 1, 0.0);
   }
   // the window p-k-1 ... p+k-1 (cut function at p-1)
   E.SetSize(2*k + 1, k + 1);
   for (int i = 0; i < 2*k + 1; i++)
   {
      for (int j = 0; j <= k; j++) { E(i, j) = C(p - k - 1 + i, j); }
   }
}

const char *NGonKindName(NGonKind k)
{
   switch (k)
   {
      case NGonKind::Corner: return "corner";
      case NGonKind::Extruded: return "extruded";
      case NGonKind::Pyramid: return "pyramid";
   }
   return "invalid";
}

NGonKind NGonKindFromName(const std::string &name)
{
   if (name == "corner") { return NGonKind::Corner; }
   if (name == "extruded") { return NGonKind::Extruded; }
   if (name == "pyramid") { return NGonKind::Pyramid; }
   MFEM_ABORT("unknown n-gon cell kind '" << name << "'");
   return NGonKind::Corner;
}

NGonData::NGonData(const Mesh &c) : cells(new Mesh(c))
{
   cell_patches.resize(cells->GetNE());
}

NGonData::NGonData(const NGonData &o)
   : cells(new Mesh(*o.cells)), ngons(o.ngons), composite(o.composite),
     cell_patches(o.cell_patches)
{
   o.patch_ngon.Copy(patch_ngon);
   o.patch_cell.Copy(patch_cell);
}

NGonData::~NGonData() { delete cells; }

int NGonData::Dimension() const { return cells->Dimension(); }

void NGonData::SetCellPatches(int e, const Array<int> &patches)
{
   patches.Copy(cell_patches[e]);
}

void NGonData::FinalizeMaps(int npatches)
{
   patch_ngon.SetSize(npatches);
   patch_ngon = -1;
   patch_cell.SetSize(npatches);
   patch_cell = -1;
   for (int e = 0; e < (int) cell_patches.size(); e++)
   {
      for (int p : cell_patches[e])
      {
         MFEM_VERIFY(0 <= p && p < npatches && patch_cell[p] < 0,
                     "invalid patches of cell " << e);
         patch_cell[p] = e;
      }
   }
   for (int i = 0; i < NumNGons(); i++)
   {
      for (int p : ngons[i].blocks) { patch_ngon[p] = i; }
   }
   for (int p = 0; p < npatches; p++)
   {
      MFEM_VERIFY(patch_cell[p] >= 0, "patch " << p << " belongs to no cell");
   }
}

bool NGonData::HasDGComposite() const
{
   for (const CompositeInterface &c : composite)
   {
      if (!c.conforming) { return true; }
   }
   return false;
}

std::string NGonData::DGFallbackNote() const
{
   std::ostringstream os;
   int n = 0;
   for (const CompositeInterface &c : composite)
   {
      if (c.conforming) { continue; }
      os << (n++ ? ", " : "") << c.user_face;
      if (c.pyramid_base) { os << " (pyramid base)"; }
   }
   if (n == 0) { return std::string(); }
   std::ostringstream note;
   note << "Note: " << n << " NURBS n-gon interface" << (n > 1 ? "s" : "")
        << " fell back to DG coupling (user " << (Dimension() == 2 ? "edges" :
                                                  "faces")
        << " " << os.str() << "); in H1 this is a stopgap, not the desired "
        "result, and needs further research.";
   return note.str();
}

} // namespace nurbs

} // namespace mfem
