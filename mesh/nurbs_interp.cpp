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

// Evaluation of NURBS spaces at points of the patch parameter domains, and
// linear NURBS meshes that interpolate a NURBS mesh at a set of points.

#include "mesh_headers.hpp"
#include "../fem/fem.hpp"

#include <algorithm>
#include <memory>

namespace mfem
{

void KnotVector::GetPoints(Vector &xi, NURBSPointSet pset) const
{
   switch (pset)
   {
      case NURBSPointSet::GREVILLE: GetGreville(xi); break;
      case NURBSPointSet::BOTELLA:  GetBotella(xi);  break;
      case NURBSPointSet::DEFAULT:
      case NURBSPointSet::DEMKO:    GetDemko(xi);    break;
      default: MFEM_ABORT("Unknown NURBSPointSet.");
   }
}

NURBSPatchEvaluator::NURBSPatchEvaluator(const NURBSExtension &ext,
                                         const Vector *global_weights)
   : dim(ext.Dimension()), np(ext.GetNP()), ntdof(ext.GetNTotalDof())
{
   MFEM_VERIFY(!ext.NonconformingPatches(),
               "Nonconforming patch topologies are not supported.");
   kv.SetSize(np*dim);
   patch_dofs.resize(np);
   // GetPatchDofs() does not change the extension, but NURBSPatchMap needs a
   // non-const pointer.
   NURBSExtension &ext_nc = const_cast<NURBSExtension&>(ext);
   Array<const KnotVector*> pkv;
   for (int p = 0; p < np; p++)
   {
      ext.GetPatchKnotVectors(p, pkv);
      for (int d = 0; d < dim; d++) { kv[p*dim + d] = pkv[d]; }
      ext_nc.GetPatchDofs(p, patch_dofs[p]);
   }

   if (global_weights)
   {
      MFEM_VERIFY(global_weights->Size() == ntdof,
                  "The global weights have size " << global_weights->Size()
                  << " instead of " << ntdof << ".");
      weights = *global_weights;
   }
   else
   {
      // Weights of the active DOFs; inactive DOFs get weight zero.
      weights.SetSize(ntdof);
      weights = 0.0;
      const Vector &w = ext.GetWeights();
      for (int g = 0; g < ntdof; g++)
      {
         const int a = ext.GetActiveDof(g);
         if (a > 0) { weights(g) = w(a - 1); }
      }
   }
}

void NURBSPatchEvaluator::CalcBSplineShape(int p, const real_t *u,
                                           Array<int> &dofs,
                                           Vector &shape) const
{
   MFEM_ASSERT(0 <= p && p < np, "Invalid patch " << p);
   int i0[3] = {0, 0, 0}, n[3] = {1, 1, 1}, ncp[3] = {1, 1, 1};
   Vector sh[3];
   for (int d = 0; d < 3; d++) { sh[d].SetSize(1); sh[d] = 1.0; }
   for (int d = 0; d < dim; d++)
   {
      const KnotVector &k = GetKnotVector(p, d);
      const int order = k.GetOrder();
      const real_t umin = k[0], umax = k[k.Size() - 1];
      const real_t ud = std::min(std::max(u[d], umin), umax);
      const int span = k.GetSpan(ud);
      i0[d] = span - order;
      n[d] = order + 1;
      ncp[d] = k.GetNCP();
      sh[d].SetSize(n[d]);
      k.CalcShape(sh[d], i0[d], k.GetRefPoint(ud, span));
   }

   const Array<int> &pdofs = patch_dofs[p];
   dofs.SetSize(n[0]*n[1]*n[2]);
   shape.SetSize(n[0]*n[1]*n[2]);
   int l = 0;
   for (int c = 0; c < n[2]; c++)
   {
      for (int b = 0; b < n[1]; b++)
      {
         const real_t shbc = sh[1](b)*sh[2](c);
         const int jk = ncp[0]*((i0[1] + b) + ncp[1]*(i0[2] + c));
         for (int a = 0; a < n[0]; a++, l++)
         {
            dofs[l] = pdofs[i0[0] + a + jk];
            shape(l) = sh[0](a)*shbc;
         }
      }
   }
}

void NURBSPatchEvaluator::CalcShape(int p, const real_t *u, Array<int> &dofs,
                                    Vector &shape, real_t *W) const
{
   CalcBSplineShape(p, u, dofs, shape);
   real_t sum = 0.0;
   for (int i = 0; i < dofs.Size(); i++)
   {
      shape(i) *= weights(dofs[i]);
      sum += shape(i);
   }
   MFEM_ASSERT(sum > 0.0, "Zero weight function: is patch " << p
               << " active, or are the global weights missing?");
   shape /= sum;
   if (W) { *W = sum; }
}

void NURBSExtension::GetBdrPatchDofs(int bp, Array<int> &dofs,
                                     Array<int> &orient) const
{
   const int dim = Dimension();
   MFEM_VERIFY(dim == 2 || dim == 3, "Only for 2D and 3D patches.");
   MFEM_VERIFY(mode == Mode::H_1, "Only for H1-type extensions.");
   MFEM_VERIFY(!NonconformingPatches(),
               "Nonconforming patch topologies are not supported.");
   const KnotVector *kv[2];
   int okv[2];
   NURBSPatchMap p2g(this);
   p2g.SetBdrPatchDofMap(bp, kv, okv);
   orient.SetSize(dim - 1);
   for (int d = 0; d < dim - 1; d++) { orient[d] = (okv[d] >= 0) ? 1 : -1; }
   // The boundary patch map is indexed in the local directions of the
   // boundary element (the knot vectors kv may have the opposite direction).
   if (dim == 2)
   {
      const int nx = kv[0]->GetNCP();
      dofs.SetSize(nx);
      for (int i = 0; i < nx; i++) { dofs[i] = DofMap(p2g[i]); }
   }
   else
   {
      const int nx = kv[0]->GetNCP(), ny = kv[1]->GetNCP();
      dofs.SetSize(nx*ny);
      for (int j = 0; j < ny; j++)
      {
         for (int i = 0; i < nx; i++) { dofs[i + nx*j] = DofMap(p2g(i, j)); }
      }
   }
}

Mesh Mesh::GetLinearNURBSMesh(const Array<const Vector*> &points) const
{
   MFEM_VERIFY(NURBSExt() && Nodes, "Not a NURBS mesh.");
   const int dim = Dimension();
   const int np = NURBSExt()->GetNP();
   MFEM_VERIFY(points.Size() == np*dim, "Expected " << np*dim
               << " point vectors, got " << points.Size() << ".");

   // The geometry: the NURBS space of the nodes.
   const FiniteElementSpace &nfes = *Nodes->FESpace();
   MFEM_VERIFY(nfes.GetNURBSext(), "The mesh nodes are not a NURBS field.");
   const NURBSPatchEvaluator geom(*nfes.GetNURBSext());
   const int vdim = nfes.GetVDim();

   std::vector<std::unique_ptr<KnotVector>> lo_kv;
   std::vector<std::unique_ptr<NURBSPatch>> lo_patches;
   Array<const NURBSPatch*> lo_patch_ptrs(np);
   Array<int> dofs;
   Vector shape;
   for (int p = 0; p < np; p++)
   {
      Array<const KnotVector*> kv(dim);
      int n[3] = {1, 1, 1};
      for (int d = 0; d < dim; d++)
      {
         const Vector &pts = *points[p*dim + d];
         const KnotVector &gkv = geom.GetKnotVector(p, d);
         const real_t umin = gkv[0], umax = gkv[gkv.Size() - 1];
         const real_t tol = 1e-12*(umax - umin);
         MFEM_VERIFY(pts.Size() >= 2, "At least two points are needed.");
         MFEM_VERIFY(std::abs(pts(0) - umin) <= tol &&
                     std::abs(pts(pts.Size() - 1) - umax) <= tol,
                     "The points of patch " << p << ", direction " << d
                     << " do not span the parameter domain [" << umin << ", "
                     << umax << "].");
         for (int i = 1; i < pts.Size(); i++)
         {
            MFEM_VERIFY(pts(i) > pts(i-1), "The points of patch " << p
                        << ", direction " << d << " are not increasing.");
         }
         // Use the exact end knots, to have the same parameter domain.
         Vector knots(pts);
         knots(0) = umin;
         knots(knots.Size() - 1) = umax;
         lo_kv.emplace_back(new KnotVector(1, knots));
         kv[d] = lo_kv.back().get();
         n[d] = pts.Size();
         MFEM_ASSERT(kv[d]->GetNCP() == n[d], "internal error");
      }

      lo_patches.emplace_back(new NURBSPatch(kv, vdim + 1));
      NURBSPatch &patch = *lo_patches.back();
      real_t u[3];
      for (int k = 0; k < n[2]; k++)
      {
         if (dim == 3) { u[2] = (*points[p*dim + 2])(k); }
         for (int j = 0; j < n[1]; j++)
         {
            if (dim >= 2) { u[1] = (*points[p*dim + 1])(j); }
            for (int i = 0; i < n[0]; i++)
            {
               u[0] = (*points[p*dim])(i);
               real_t W;
               geom.CalcShape(p, u, dofs, shape, &W);
               // Homogeneous coordinates (W x, W).
               for (int c = 0; c <= vdim; c++)
               {
                  real_t val = W;
                  if (c < vdim)
                  {
                     real_t x = 0.0;
                     for (int l = 0; l < dofs.Size(); l++)
                     {
                        x += shape(l)*(*Nodes)(nfes.DofToVDof(dofs[l], c));
                     }
                     val = W*x;
                  }
                  if (dim == 1) { patch(i, c) = val; }
                  else if (dim == 2) { patch(i, j, c) = val; }
                  else { patch(i, j, k, c) = val; }
               }
            }
         }
      }
      lo_patch_ptrs[p] = &patch;
   }

   const Mesh patch_topo = NURBSExt()->GetPatchTopology();
   const NURBSExtension lo_ext(&patch_topo, lo_patch_ptrs);
   return Mesh(lo_ext);
}

Mesh Mesh::GetLinearNURBSMesh(const NURBSExtension &space_ext,
                              NURBSPointSet pset) const
{
   MFEM_VERIFY(NURBSExt(), "Not a NURBS mesh.");
   const int dim = Dimension();
   const int np = NURBSExt()->GetNP();
   MFEM_VERIFY(space_ext.GetNP() == np && space_ext.Dimension() == dim,
               "The NURBS space does not match the mesh.");

   std::vector<Vector> pts(np*dim);
   Array<const Vector*> points(np*dim);
   Array<const KnotVector*> kv;
   for (int p = 0; p < np; p++)
   {
      space_ext.GetPatchKnotVectors(p, kv);
      for (int d = 0; d < dim; d++)
      {
         kv[d]->GetPoints(pts[p*dim + d], pset);
         points[p*dim + d] = &pts[p*dim + d];
      }
   }
   return GetLinearNURBSMesh(points);
}

Mesh Mesh::GetLinearNURBSMesh(NURBSPointSet pset) const
{
   MFEM_VERIFY(NURBSExt(), "Not a NURBS mesh.");
   return GetLinearNURBSMesh(*NURBSExt(), pset);
}

Mesh Mesh::GetLinearNURBSMesh() const
{
   return GetLinearNURBSMesh(NURBSPointSet::DEMKO);
}

} // namespace mfem
