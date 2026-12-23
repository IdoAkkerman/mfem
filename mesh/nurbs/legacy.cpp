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

#include "legacy.hpp"
#include "../mesh.hpp"
#include "../nurbs.hpp"
#include "../../fem/gridfunc.hpp"

#include <cmath>

namespace mfem
{

namespace nurbs
{

static Knots FromOld(const KnotVector &kv)
{
   Vector t(kv.Size());
   for (int i = 0; i < kv.Size(); i++) { t(i) = kv[i]; }
   return Knots(kv.GetOrder(), t);
}

void TranslateLegacyNURBSMesh(const Mesh &old, LegacyNURBS &out,
                              const std::vector<Vector> *inserted)
{
   const NURBSExtension *ext = old.NURBSExt();
   MFEM_VERIFY(ext, "TranslateLegacyNURBSMesh: not an old-core NURBS mesh");
   MFEM_VERIFY(!ext->NonconformingPatches(), "TranslateLegacyNURBSMesh: "
               "nonconforming patch topologies are not supported by the new "
               "NURBS core");
   MFEM_VERIFY(!ext->IsPeriodicSmooth() && ext->GetMaster().Size() == 0,
               "TranslateLegacyNURBSMesh: periodic meshes are not supported");

   Mesh topo = ext->GetPatchTopology();
   out.mext.reset(new MeshExtension(topo));
   MeshExtension &mext = *out.mext;
   const int dim = mext.Dimension();
   const int np = mext.NumPatches();

   // The patches are taken from a copy of the old extension, so the old mesh
   // is not changed.
   Array<NURBSPatch*> patches;
   {
      Mesh copy(old);
      copy.GetNURBSPatches(patches);
   }
   MFEM_VERIFY(patches.Size() == np, "internal error: patch count");

   // Knot vectors per class, in the class direction, from the first patch
   // direction of the class; every other direction is checked against it.
   const int nc = mext.NumClasses();
   std::vector<Knots> ck(nc);
   std::vector<bool> have(nc, false);
   for (int p = 0; p < np; p++)
   {
      for (int d = 0; d < dim; d++)
      {
         const ClassDirection cd = mext.PatchDirection(p, d);
         const Knots k = FromOld(*patches[p]->GetKV(d));
         if (!have[cd.kclass])
         {
            ck[cd.kclass] = cd.reversed ? k.Reversed() : k;
            have[cd.kclass] = true;
         }
         else
         {
            VerifyKnotMatch(k, 1, ck[cd.kclass], cd.reversed ? -1 : 1,
                            "TranslateLegacyNURBSMesh");
         }
      }
   }
   MFEM_VERIFY(!inserted || int(inserted->size()) == nc,
               "TranslateLegacyNURBSMesh: " << (inserted ? inserted->size() : 0)
               << " classes of inserted breakpoints given, the topology has "
               << nc);
   out.nodes.cls.resize(nc);
   for (int c = 0; c < nc; c++)
   {
      MFEM_VERIFY(have[c], "internal error: knot class without patch");
      const Knots &k = ck[c];
      MFEM_VERIFY(k.ClampedLo() && k.ClampedHi(), "TranslateLegacyNURBSMesh: "
                  "the knot vectors of a NURBS mesh file must be clamped");
      Breakpoints b;
      k.GetBreakpoints(b.values, out.nodes.cls[c].mult);
      out.nodes.cls[c].degree = k.Degree();
      b.inserted.SetSize(b.values.Size());
      b.inserted = false;
      if (inserted)
      {
         const Vector &ins = (*inserted)[c];
         const real_t tol = knot_tol*(k.Hi() - k.Lo());
         for (int i = 0; i < ins.Size(); i++)
         {
            int found = -1;
            for (int j = 1; j < b.values.Size() - 1; j++)
            {
               if (std::abs(b.values(j) - ins(i)) <= tol) { found = j; }
            }
            MFEM_VERIFY(found >= 0, "inserted knot " << ins(i) << " of knot "
                        "class " << c << " is not an interior breakpoint");
            b.inserted[found] = true;
         }
      }
      mext.SetBreakpoints(c, b);
   }
   mext.Finalize();

   // Control nets in homogeneous coordinates, component slowest.
   out.vdim = patches[0]->GetNC() - 1;
   out.nets.resize(np);
   for (int p = 0; p < np; p++)
   {
      NURBSPatch &P = *patches[p];
      MFEM_VERIFY(P.GetNC() == out.vdim + 1, "inconsistent patch dimensions");
      Array<int> n(3);
      n = 1;
      for (int d = 0; d < dim; d++) { n[d] = P.GetKV(d)->GetNCP(); }
      const int N = n[0]*n[1]*n[2];
      Vector &net = out.nets[p];
      net.SetSize(N*(out.vdim + 1));
      for (int k = 0; k < n[2]; k++)
      {
         for (int j = 0; j < n[1]; j++)
         {
            for (int i = 0; i < n[0]; i++)
            {
               const int idx = i + n[0]*(j + n[1]*k);
               for (int l = 0; l <= out.vdim; l++)
               {
                  real_t v;
                  if (dim == 1) { v = P(i, l); }
                  else if (dim == 2) { v = P(i, j, l); }
                  else { v = P(i, j, k, l); }
                  net(idx + N*l) = v;
               }
            }
         }
      }
      delete patches[p];
   }
}

} // namespace nurbs

} // namespace mfem
