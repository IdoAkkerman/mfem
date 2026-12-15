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

#include "kronecker_bilinearform.hpp"
#include "../linalg/handle.hpp"
#include "../linalg/operator.hpp"
#include "../mesh/mesh.hpp"
#include "../mesh/nurbs.hpp"
#include "bilininteg.hpp"
#include "coefficient.hpp"
#include "eltrans.hpp"
#include "fe/fe_base.hpp"
#include "fe/fe_nurbs.hpp"
#include "fe_coll.hpp"
#include "fespace.hpp"
#include "geom.hpp"
#include "gridfunc.hpp"
#include "intrules.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <typeinfo>
#include <vector>

namespace mfem
{

namespace
{

// Validate BilinearForm before BilinearFormExtension dereferences it.
BilinearForm *ValidateForm(BilinearForm *form)
{
   MFEM_VERIFY(form != nullptr && form->FESpace() != nullptr,
               "KroneckerBilinearFormExtension requires a non-null "
               "BilinearForm with a valid FESpace.");
   return form;
}

// Precision-aware tolerance safe for both double and float (MFEM_USE_SINGLE).
real_t BaseTol()
{
   return real_t(64) * std::numeric_limits<real_t>::epsilon();
}

// Compute the product of non-negative integers with overflow checking.
int CheckedIntProduct(const Array<int> &dims)
{
   for (int i = 0; i < dims.Size(); ++i)
   {
      MFEM_VERIFY(dims[i] >= 0,
                  "Negative tensor dimension in Kronecker assembly.");
      if (dims[i] == 0)
      {
         return 0;
      }
   }

   const int max_int = std::numeric_limits<int>::max();
   int acc = 1;
   for (int i = 0; i < dims.Size(); ++i)
   {
      MFEM_VERIFY(acc <= max_int / dims[i],
                  "Integer overflow in Kronecker tensor dimension product.");
      acc *= dims[i];
   }
   return acc;
}

// Build a reference IntegrationPoint at xi along axis d and 0.5 elsewhere.
IntegrationPoint MakeSliceIntPoint(const int d, const real_t xi)
{
   IntegrationPoint ip;
   ip.Set3(real_t(0.5), real_t(0.5), real_t(0.5));
   if (d == 0)
   {
      ip.x = xi;
   }
   else if (d == 1)
   {
      ip.y = xi;
   }
   else
   {
      ip.z = xi;
   }
   return ip;
}

// Tensor-product mesh and FE layout extracted for either H1 or NURBS spaces.
struct TensorLayout
{
   int dim = 0;
   bool is_nurbs = false;
   Array<int> p_1d;                          // Polynomial degree per axis.
   Array<int> n_1d;                          // Global 1D DOF count per axis.
   std::vector<std::vector<int>> slice_elem; // 1D element slice per axis.
   std::vector<std::vector<int>> dof_start;  // Starting 1D DOF [elem][axis].
};

// Verify uniqueness of cell (e_idx[0..dim-1]) and record it in 1D slices.
void RecordCellInLayout(const int e,
                        const int e_idx[3],
                        const Array<int> &ne_1d,
                        std::vector<bool> &visited,
                        TensorLayout &layout)
{
   const int dim = layout.dim;
   int flat_cell = 0;
   int stride = 1;
   for (int d = 0; d < dim; ++d)
   {
      flat_cell += e_idx[d] * stride;
      stride *= ne_1d[d];
   }
   MFEM_VERIFY(!visited[static_cast<std::size_t>(flat_cell)],
               "Duplicate tensor-product grid cell detected.");
   visited[static_cast<std::size_t>(flat_cell)] = true;

   for (int d = 0; d < dim; ++d)
   {
      bool on_slice = true;
      for (int j = 0; j < dim; ++j)
      {
         if (j != d && e_idx[j] != 0)
         {
            on_slice = false;
            break;
         }
      }
      if (on_slice)
      {
         auto &slice_d = layout.slice_elem[static_cast<std::size_t>(d)];
         slice_d[static_cast<std::size_t>(e_idx[d])] = e;
      }
   }
}

// Verify that lex_to_mfem is a bijection on [0, total_dofs) and return true if
// it is the identity permutation.
bool VerifyBijectionAndIdentity(const Array<int> &lex_to_mfem,
                                const int total_dofs)
{
   std::vector<bool> seen(static_cast<std::size_t>(total_dofs), false);
   bool is_identity = true;
   const int *perm = lex_to_mfem.HostRead();
   for (int i = 0; i < total_dofs; ++i)
   {
      const int dof = perm[i];
      MFEM_VERIFY(dof >= 0 && dof < total_dofs,
                  "Incomplete tensor-product DOF mapping.");
      MFEM_VERIFY(!seen[static_cast<std::size_t>(dof)],
                  "Duplicate DOF in tensor-product mapping (periodic or "
                  "non-tensor topology is not supported).");
      seen[static_cast<std::size_t>(dof)] = true;
      if (dof != i)
      {
         is_identity = false;
      }
   }
   return is_identity;
}

// Build lex_to_mfem from element DOF tables and TensorLayout.
void BuildLexToMFEM(const Mesh &mesh,
                    const FiniteElementSpace &fes,
                    const TensorLayout &layout,
                    Array<int> &lex_to_mfem)
{
   const int dim = layout.dim;
   const int total_dofs = CheckedIntProduct(layout.n_1d);
   MFEM_VERIFY(total_dofs == fes.GetNDofs(),
               "Global DOF count does not match tensor-product dimensions.");

   Array<int> nloc_1d(dim);
   for (int d = 0; d < dim; ++d)
   {
      nloc_1d[d] = layout.p_1d[d] + 1;
   }
   const int local_ndof = CheckedIntProduct(nloc_1d);

   lex_to_mfem.UseDevice(false);
   lex_to_mfem.SetSize(total_dofs);
   lex_to_mfem = -1;
   int *perm = lex_to_mfem.HostWrite();

   Array<int> edofs;
   for (int e = 0; e < mesh.GetNE(); ++e)
   {
      fes.GetElementDofs(e, edofs);
      MFEM_VERIFY(edofs.Size() == local_ndof,
                  "Element DOF count does not match tensor-product order.");

      const Array<int> *dof_map_ptr = nullptr;
      if (!layout.is_nurbs)
      {
         const auto *tbe =
            dynamic_cast<const TensorBasisElement *>(fes.GetFE(e));
         MFEM_VERIFY(tbe != nullptr,
                     "H1 element is not a TensorBasisElement.");
         if (tbe->GetDofMap().Size() > 0)
         {
            dof_map_ptr = &tbe->GetDofMap();
         }
      }

      const auto &start = layout.dof_start[static_cast<std::size_t>(e)];
      for (int l_lex = 0; l_lex < local_ndof; ++l_lex)
      {
         int tmp = l_lex;
         int g_lex = 0;
         int stride = 1;
         for (int d = 0; d < dim; ++d)
         {
            const int nd_loc = nloc_1d[d];
            const int l_d = tmp % nd_loc;
            tmp /= nd_loc;
            const int g_d = start[static_cast<std::size_t>(d)] + l_d;
            MFEM_VERIFY(g_d >= 0 && g_d < layout.n_1d[d],
                        "1D DOF index out of range in tensor-product map.");
            g_lex += g_d * stride;
            stride *= layout.n_1d[d];
         }

         const int local =
            (dof_map_ptr != nullptr) ? (*dof_map_ptr)[l_lex] : l_lex;
         const int dof = edofs[local];
         MFEM_VERIFY(dof >= 0 && dof < total_dofs,
                     "Invalid or signed DOF index in tensor-product map.");
         int &slot = perm[g_lex];
         if (slot == -1)
         {
            slot = dof;
         }
         else
         {
            MFEM_VERIFY(slot == dof,
                        "Inconsistent tensor-product DOF mapping.");
         }
      }
   }
}

// Validate a straight axis-aligned Cartesian mesh for H1_FECollection and
// populate layout.
void ExtractH1Layout(const Mesh &mesh,
                     const int order,
                     TensorLayout &layout)
{
   MFEM_VERIFY(order >= 1, "H1 Kronecker assembly requires order >= 1.");
   const int dim = mesh.Dimension();
   MFEM_VERIFY(dim >= 1 && dim <= 3 && mesh.SpaceDimension() == dim,
               "Kronecker assembly requires 1D/2D/3D Cartesian meshes.");
   MFEM_VERIFY(mesh.GetNodes() == nullptr && mesh.NURBSExt() == nullptr,
               "H1 Kronecker assembly requires straight Cartesian meshes "
               "without curved nodes or NURBS.");

   const Geometry::Type expected_geom =
      (dim == 1) ? Geometry::SEGMENT
      : ((dim == 2) ? Geometry::SQUARE : Geometry::CUBE);
   const IntegrationRule *ref_verts = Geometries.GetVertices(expected_geom);
   const int nv_elem = ref_verts->GetNPoints();
   const int nv_total = mesh.GetNV();
   const int ne_total = mesh.GetNE();
   MFEM_VERIFY(nv_total > 0 && ne_total > 0,
               "Mesh must be non-empty for Kronecker assembly.");

   // Mark active vertices referenced by elements so orphan mesh vertices
   // cannot pollute the Cartesian grid coordinates.
   std::vector<bool> used_vert(static_cast<std::size_t>(nv_total), false);
   std::size_t num_used_verts = 0;
   Array<int> verts;
   for (int e = 0; e < ne_total; ++e)
   {
      MFEM_VERIFY(mesh.GetElementGeometry(e) == expected_geom,
                  "All elements must be tensor-product segments/quads/hexes.");
      mesh.GetElementVertices(e, verts);
      MFEM_VERIFY(verts.Size() == nv_elem, "Unexpected element vertex count.");
      for (int j = 0; j < nv_elem; ++j)
      {
         const int v = verts[j];
         MFEM_VERIFY(v >= 0 && v < nv_total, "Invalid element vertex index.");
         if (!used_vert[static_cast<std::size_t>(v)])
         {
            used_vert[static_cast<std::size_t>(v)] = true;
            ++num_used_verts;
         }
      }
   }

   const real_t base_tol = BaseTol();
   std::vector<std::vector<real_t>> grid_coords(static_cast<std::size_t>(dim));
   real_t tol[3] = {real_t(0), real_t(0), real_t(0)};
   Array<int> ne_1d(dim);
   std::vector<real_t> vals;
   vals.reserve(num_used_verts);

   for (int d = 0; d < dim; ++d)
   {
      vals.clear();
      for (int v = 0; v < nv_total; ++v)
      {
         if (used_vert[static_cast<std::size_t>(v)])
         {
            vals.push_back(mesh.GetVertex(v)[d]);
         }
      }
      std::sort(vals.begin(), vals.end());
      const real_t span = vals.back() - vals.front();
      MFEM_VERIFY(span > real_t(0),
                  "Degenerate zero-span Cartesian axis in Kronecker assembly.");
      const real_t coord_scale =
         std::max(span,
                  std::max(std::abs(vals.front()), std::abs(vals.back())));
      tol[d] = base_tol * coord_scale;

      auto &gc = grid_coords[static_cast<std::size_t>(d)];
      gc.push_back(vals.front());
      for (std::size_t i = 1; i < vals.size(); ++i)
      {
         if (vals[i] - gc.back() > tol[d])
         {
            gc.push_back(vals[i]);
         }
      }
      MFEM_VERIFY(gc.size() >= 2,
                  "Degenerate Cartesian mesh axis in Kronecker assembly.");
      ne_1d[d] = static_cast<int>(gc.size()) - 1;
   }

   MFEM_VERIFY(CheckedIntProduct(ne_1d) == ne_total,
               "Mesh is not a complete Cartesian tensor-product grid.");

   layout.dim = dim;
   layout.is_nurbs = false;
   layout.p_1d.SetSize(dim);
   layout.p_1d = order;
   layout.n_1d.SetSize(dim);
   layout.slice_elem.resize(static_cast<std::size_t>(dim));
   for (int d = 0; d < dim; ++d)
   {
      const int ned = ne_1d[d];
      MFEM_VERIFY(order <= (std::numeric_limits<int>::max() - 1) / ned,
                  "Integer overflow in 1D H1 DOF count.");
      layout.n_1d[d] = ned * order + 1;
      layout.slice_elem[static_cast<std::size_t>(d)].assign(
         static_cast<std::size_t>(ned), -1);
   }
   layout.dof_start.assign(static_cast<std::size_t>(ne_total),
                           std::vector<int>(static_cast<std::size_t>(dim), 0));

   std::vector<bool> visited(static_cast<std::size_t>(ne_total), false);
   for (int e = 0; e < ne_total; ++e)
   {
      mesh.GetElementVertices(e, verts);

      real_t emin[3] = {real_t(0), real_t(0), real_t(0)};
      real_t emax[3] = {real_t(0), real_t(0), real_t(0)};
      for (int d = 0; d < dim; ++d)
      {
         emin[d] = mesh.GetVertex(verts[0])[d];
         emax[d] = emin[d];
         for (int j = 1; j < nv_elem; ++j)
         {
            const real_t c = mesh.GetVertex(verts[j])[d];
            emin[d] = std::min(emin[d], c);
            emax[d] = std::max(emax[d], c);
         }
      }

      for (int j = 0; j < nv_elem; ++j)
      {
         const IntegrationPoint &ip = ref_verts->IntPoint(j);
         const real_t ref_c[3] = {ip.x, ip.y, ip.z};
         const real_t *phys = mesh.GetVertex(verts[j]);
         for (int d = 0; d < dim; ++d)
         {
            const real_t expected = emin[d] + ref_c[d] * (emax[d] - emin[d]);
            MFEM_VERIFY(std::abs(phys[d] - expected) <= tol[d],
                        "Element is not axis-aligned with standard "
                        "Cartesian orientation.");
         }
      }

      auto &e_start = layout.dof_start[static_cast<std::size_t>(e)];
      int e_idx[3] = {0, 0, 0};
      for (int d = 0; d < dim; ++d)
      {
         const auto &gc = grid_coords[static_cast<std::size_t>(d)];
         const real_t t = tol[d];
         auto it = std::lower_bound(gc.begin(), gc.end(), emin[d] - t);
         MFEM_VERIFY(it != gc.end() && std::abs(*it - emin[d]) <= t,
                     "Element corner does not match Cartesian grid.");
         const int idx = static_cast<int>(it - gc.begin());
         MFEM_VERIFY(idx + 1 < static_cast<int>(gc.size()) &&
                     std::abs(gc[static_cast<std::size_t>(idx + 1)] - emax[d])
                     <= t,
                     "Element does not span a single Cartesian grid cell.");
         e_idx[d] = idx;
         e_start[static_cast<std::size_t>(d)] = idx * order;
      }
      RecordCellInLayout(e, e_idx, ne_1d, visited, layout);
   }
}

// Verify all NURBS weights are strictly positive and equal (B-spline space).
void VerifyConstantPositiveWeights(const NURBSExtension &next)
{
   const Vector &weights = next.GetWeights();
   const int nw = weights.Size();
   MFEM_VERIFY(nw > 0, "NURBSExtension has empty weight vector.");
   const real_t *w = weights.HostRead();
   const real_t w0 = w[0];
   MFEM_VERIFY(w0 > real_t(0), "NURBS weights must be strictly positive.");
   const real_t tol = BaseTol() * w0;
   for (int i = 1; i < nw; ++i)
   {
      MFEM_VERIFY(std::abs(w[i] - w0) <= tol,
                  "Kronecker NURBS assembly requires constant weights "
                  "(tensor-product B-splines).");
   }
}

// Extract single-patch NURBS TensorLayout for a NURBS FiniteElementSpace.
// Uses NURBSFiniteElement::GetIJK() and KnotVectors() so 1D/2D/3D work
// uniformly through public MFEM APIs.
void ExtractSinglePatchNURBSLayout(const Mesh &mesh,
                                   const FiniteElementSpace &fes,
                                   const NURBSExtension &next,
                                   TensorLayout &layout)
{
   const int dim = mesh.Dimension();
   const int ne_total = mesh.GetNE();
   MFEM_VERIFY(ne_total > 0, "NURBS mesh must be non-empty.");
   MFEM_VERIFY(next.GetNP() == 1,
               "Kronecker NURBS assembly requires a single-patch NURBS mesh.");
   MFEM_VERIFY(next.GetNKV() == dim,
               "Single-patch NURBS mesh must have dim KnotVectors.");
   VerifyConstantPositiveWeights(next);

   const auto *nfe0 = dynamic_cast<const NURBSFiniteElement *>(fes.GetFE(0));
   MFEM_VERIFY(nfe0 != nullptr && nfe0->KnotVectors().Size() == dim,
               "Expected NURBSFiniteElement in NURBS Kronecker assembly.");

   Array<const KnotVector *> kv(dim);
   layout.dim = dim;
   layout.is_nurbs = true;
   layout.p_1d.SetSize(dim);
   layout.n_1d.SetSize(dim);
   Array<int> ne_1d(dim);
   for (int d = 0; d < dim; ++d)
   {
      kv[d] = nfe0->KnotVectors()[d];
      MFEM_VERIFY(kv[d] != nullptr, "Null NURBS KnotVector.");
      layout.p_1d[d] = kv[d]->GetOrder();
      layout.n_1d[d] = kv[d]->GetNCP();
      ne_1d[d] = kv[d]->GetNE();
      MFEM_VERIFY(layout.p_1d[d] >= 1 && layout.n_1d[d] > layout.p_1d[d] &&
                  ne_1d[d] > 0,
                  "Invalid or degenerate NURBS KnotVector.");
   }

   MFEM_VERIFY(CheckedIntProduct(ne_1d) == ne_total,
               "NURBS element count does not match single-patch knot spans.");

   layout.dof_start.assign(static_cast<std::size_t>(ne_total),
                           std::vector<int>(static_cast<std::size_t>(dim), 0));
   std::vector<std::vector<int>> active_spans(static_cast<std::size_t>(dim));
   for (int e = 0; e < ne_total; ++e)
   {
      const auto *nfe = dynamic_cast<const NURBSFiniteElement *>(fes.GetFE(e));
      MFEM_VERIFY(nfe != nullptr && nfe->GetIJK() != nullptr,
                  "Expected NURBSFiniteElement in NURBS Kronecker assembly.");
      // MFEM's 1D NURBSExtension::LoadFE does not set patch on
      // NURBS1DFiniteElement; single-patch is already verified via GetNP().
      MFEM_VERIFY(dim == 1 || nfe->GetPatch() == 0,
                  "Kronecker NURBS assembly requires a single patch.");
      MFEM_VERIFY(nfe->KnotVectors().Size() == dim,
                  "Inconsistent NURBS element dimension.");
      const int *ijk = nfe->GetIJK();
      auto &e_start = layout.dof_start[static_cast<std::size_t>(e)];
      for (int d = 0; d < dim; ++d)
      {
         MFEM_VERIFY(nfe->KnotVectors()[d] == kv[d],
                     "Inconsistent NURBS KnotVector across patch elements.");
         // MFEM's NURBSFiniteElement::GetIJK() stores the 0-based starting
         // control-point index (span - p_d) in [0, n_d - p_d - 1].
         const int dof0 = ijk[d];
         MFEM_VERIFY(dof0 >= 0 && dof0 <= layout.n_1d[d] - 1 - layout.p_1d[d],
                     "NURBS starting DOF index out of range.");
         e_start[static_cast<std::size_t>(d)] = dof0;
         active_spans[static_cast<std::size_t>(d)].push_back(dof0);
      }
   }

   for (int d = 0; d < dim; ++d)
   {
      auto &sp = active_spans[static_cast<std::size_t>(d)];
      std::sort(sp.begin(), sp.end());
      sp.erase(std::unique(sp.begin(), sp.end()), sp.end());
      MFEM_VERIFY(static_cast<int>(sp.size()) == ne_1d[d],
                  "NURBS active knot spans do not match KnotVector::GetNE().");
   }

   layout.slice_elem.resize(static_cast<std::size_t>(dim));
   for (int d = 0; d < dim; ++d)
   {
      layout.slice_elem[static_cast<std::size_t>(d)].assign(
         static_cast<std::size_t>(ne_1d[d]), -1);
   }

   std::vector<bool> visited(static_cast<std::size_t>(ne_total), false);
   for (int e = 0; e < ne_total; ++e)
   {
      const auto &e_start = layout.dof_start[static_cast<std::size_t>(e)];
      int e_idx[3] = {0, 0, 0};
      for (int d = 0; d < dim; ++d)
      {
         const auto &sp = active_spans[static_cast<std::size_t>(d)];
         const int dof0 = e_start[static_cast<std::size_t>(d)];
         auto it = std::lower_bound(sp.begin(), sp.end(), dof0);
         MFEM_VERIFY(it != sp.end() && *it == dof0,
                     "Inconsistent NURBS element knot span.");
         e_idx[d] = static_cast<int>(it - sp.begin());
      }
      RecordCellInLayout(e, e_idx, ne_1d, visited, layout);
   }
}

// Verify that a single-patch NURBS mesh has an axis-aligned separable control
// net: x_d(I_0, ..., I_{dim-1}) = P_d(I_d) with strictly increasing P_d.
void ValidateNURBSGeometry(const Mesh &mesh)
{
   const int dim = mesh.Dimension();
   MFEM_VERIFY(dim >= 1 && dim <= 3 && mesh.SpaceDimension() == dim,
               "Kronecker NURBS assembly requires 1D/2D/3D meshes with "
               "SpaceDimension == Dimension.");
   MFEM_VERIFY(mesh.NURBSExt() != nullptr,
               "NURBS mesh has null NURBSExtension.");

   const GridFunction *nodes = mesh.GetNodes();
   MFEM_VERIFY(nodes != nullptr && nodes->FESpace() != nullptr &&
               nodes->FESpace()->GetNURBSext() != nullptr,
               "NURBS mesh must have valid NURBS coordinate Nodes.");

   const FiniteElementSpace *nodes_fes = nodes->FESpace();
   MFEM_VERIFY(nodes_fes->GetVDim() == dim,
               "NURBS coordinate space vdim must equal mesh dimension.");

   TensorLayout geo_layout;
   ExtractSinglePatchNURBSLayout(
      mesh, *nodes_fes, *nodes_fes->GetNURBSext(), geo_layout);

   Array<int> geo_lex_to_dof;
   BuildLexToMFEM(mesh, *nodes_fes, geo_layout, geo_lex_to_dof);
   const int total_cp = CheckedIntProduct(geo_layout.n_1d);
   VerifyBijectionAndIdentity(geo_lex_to_dof, total_cp);

   const real_t *node_data = nodes->HostRead();
   const int *geo_perm = geo_lex_to_dof.HostRead();
   const real_t base_tol = BaseTol();

   Array<int> stride(dim);
   stride[0] = 1;
   for (int d = 1; d < dim; ++d)
   {
      stride[d] = stride[d - 1] * geo_layout.n_1d[d - 1];
   }

   for (int d = 0; d < dim; ++d)
   {
      const int nd = geo_layout.n_1d[d];
      MFEM_VERIFY(nd >= 2, "Degenerate NURBS control net along axis.");
      std::vector<real_t> p_ref(static_cast<std::size_t>(nd));
      real_t p_min = std::numeric_limits<real_t>::max();
      real_t p_max = std::numeric_limits<real_t>::lowest();
      for (int id = 0; id < nd; ++id)
      {
         const int lex_idx = id * stride[d];
         const int vdof = nodes_fes->DofToVDof(geo_perm[lex_idx], d);
         const real_t val = node_data[vdof];
         p_ref[static_cast<std::size_t>(id)] = val;
         p_min = std::min(p_min, val);
         p_max = std::max(p_max, val);
      }

      const real_t span = p_max - p_min;
      MFEM_VERIFY(span > real_t(0),
                  "Degenerate zero-span NURBS coordinate axis.");
      const real_t mono_tol = base_tol * span;
      const real_t coord_scale =
         std::max(span, std::max(std::abs(p_min), std::abs(p_max)));
      const real_t sep_tol = base_tol * coord_scale;

      // Require strictly increasing control coordinates (positive orientation).
      for (int id = 1; id < nd; ++id)
      {
         const real_t diff = p_ref[static_cast<std::size_t>(id)] -
                             p_ref[static_cast<std::size_t>(id - 1)];
         MFEM_VERIFY(diff > mono_tol,
                     "NURBS control coordinates along each axis must be "
                     "strictly increasing.");
      }

      // Verify coordinate component d depends only on index I_d.
      for (int lex_idx = 0; lex_idx < total_cp; ++lex_idx)
      {
         const int id = (lex_idx / stride[d]) % nd;
         const int vdof = nodes_fes->DofToVDof(geo_perm[lex_idx], d);
         const real_t diff =
            std::abs(node_data[vdof] - p_ref[static_cast<std::size_t>(id)]);
         MFEM_VERIFY(diff <= sep_tol,
                     "NURBS geometry is not an axis-aligned separable "
                     "tensor-product patch.");
      }
   }
}

// Assemble symmetric 1D unscaled mass and stiffness matrices along axis d
// directly from the FE space and ElementTransformation along the axis-d slice.
void Assemble1DSlice(Mesh &mesh,
                     const FiniteElementSpace &fes,
                     const TensorLayout &layout,
                     const int d,
                     DenseMatrix &M_lex,
                     DenseMatrix &K_lex)
{
   const int dim = layout.dim;
   const int nd = layout.n_1d[d];
   const int pd = layout.p_1d[d];
   const int nloc_d = pd + 1;

   M_lex.SetSize(nd, nd);
   K_lex.SetSize(nd, nd);
   M_lex = real_t(0);
   K_lex = real_t(0);

   int axis_stride = 1;
   int local_ndof = 1;
   for (int j = 0; j < dim; ++j)
   {
      const int nj = layout.p_1d[j] + 1;
      if (j < d)
      {
         axis_stride *= nj;
      }
      local_ndof *= nj;
   }

   Vector shape(local_ndof);
   DenseMatrix dshape(local_ndof, dim);
   std::vector<real_t> phi_1d(static_cast<std::size_t>(nloc_d));
   std::vector<real_t> dphi_1d(static_cast<std::size_t>(nloc_d));
   std::vector<real_t> jdd_q;

   const real_t base_tol = BaseTol();
   const auto &slice = layout.slice_elem[static_cast<std::size_t>(d)];
   for (int e : slice)
   {
      MFEM_VERIFY(e >= 0, "Missing element in 1D tensor-product slice.");
      // Pre-evaluate ElementTransformation Jacobians before calling
      // fes.GetFE(e) so shared NURBSFECollection caches cannot mutate Tr.
      ElementTransformation *Tr = mesh.GetElementTransformation(e);
      MFEM_VERIFY(Tr != nullptr, "Invalid ElementTransformation.");

      // Conservative 1D quadrature order: exact for mass and accurate for the
      // rational 1 / J(d, d) stiffness integrand on non-affine NURBS patches.
      const int q_order = 2 * pd + std::max(0, Tr->OrderW()) + 2;
      const IntegrationRule &ir = IntRules.Get(Geometry::SEGMENT, q_order);
      const int nq = ir.GetNPoints();
      jdd_q.resize(static_cast<std::size_t>(nq));

      for (int q = 0; q < nq; ++q)
      {
         const IntegrationPoint ip = MakeSliceIntPoint(d, ir.IntPoint(q).x);
         Tr->SetIntPoint(&ip);
         const DenseMatrix &J = Tr->Jacobian();
         for (int r = 0; r < dim; ++r)
         {
            MFEM_VERIFY(J(r, r) > real_t(0),
                        "Non-positive diagonal Jacobian in Kronecker "
                        "assembly.");
         }
         for (int r = 0; r < dim; ++r)
         {
            // J(r, c) = dx_r / dxi_c shares the physical scale of J(r, r).
            const real_t row_tol = base_tol * J(r, r);
            for (int c = 0; c < dim; ++c)
            {
               if (r != c)
               {
                  MFEM_VERIFY(std::abs(J(r, c)) <= row_tol,
                              "Non-diagonal Jacobian detected in Kronecker "
                              "assembly.");
               }
            }
         }
         jdd_q[static_cast<std::size_t>(q)] = J(d, d);
      }

      const FiniteElement *fe = fes.GetFE(e);
      MFEM_VERIFY(fe != nullptr, "Invalid FiniteElement.");

      const Array<int> *dof_map_ptr = nullptr;
      if (!layout.is_nurbs)
      {
         const auto *tbe = dynamic_cast<const TensorBasisElement *>(fe);
         MFEM_VERIFY(tbe != nullptr,
                     "H1 element is not a TensorBasisElement.");
         if (tbe->GetDofMap().Size() > 0)
         {
            dof_map_ptr = &tbe->GetDofMap();
         }
      }

      const auto &e_start = layout.dof_start[static_cast<std::size_t>(e)];
      const int g_offset = e_start[static_cast<std::size_t>(d)];

      for (int q = 0; q < nq; ++q)
      {
         const IntegrationPoint &ip1d = ir.IntPoint(q);
         const IntegrationPoint ip = MakeSliceIntPoint(d, ip1d.x);

         fe->CalcShape(ip, shape);
         fe->CalcDShape(ip, dshape);

         std::fill(phi_1d.begin(), phi_1d.end(), real_t(0));
         std::fill(dphi_1d.begin(), dphi_1d.end(), real_t(0));
         // Collapse orthogonal axes by partition of unity.
         real_t phi_sum = real_t(0);
         real_t abs_sum = real_t(0);
         for (int l_lex = 0; l_lex < local_ndof; ++l_lex)
         {
            const int l_d = (l_lex / axis_stride) % nloc_d;
            const int local =
               (dof_map_ptr != nullptr) ? (*dof_map_ptr)[l_lex] : l_lex;
            const real_t s = shape(local);
            phi_1d[static_cast<std::size_t>(l_d)] += s;
            dphi_1d[static_cast<std::size_t>(l_d)] += dshape(local, d);
            phi_sum += s;
            abs_sum += std::abs(s);
         }
         const real_t pou_tol = base_tol * std::max(real_t(1), abs_sum);
         MFEM_VERIFY(std::abs(phi_sum - real_t(1)) <= pou_tol,
                     "1D Kronecker extraction requires partition-of-unity "
                     "tensor-product basis functions.");

         const real_t jdd = jdd_q[static_cast<std::size_t>(q)];
         const real_t w_mass = ip1d.weight * jdd;
         const real_t w_stiff = ip1d.weight / jdd;
         for (int a = 0; a < nloc_d; ++a)
         {
            const int ga = g_offset + a;
            const real_t w_pa = w_mass * phi_1d[static_cast<std::size_t>(a)];
            const real_t w_dpa =
               w_stiff * dphi_1d[static_cast<std::size_t>(a)];
            for (int b = a; b < nloc_d; ++b)
            {
               const int gb = g_offset + b;
               M_lex(ga, gb) += w_pa * phi_1d[static_cast<std::size_t>(b)];
               K_lex(ga, gb) += w_dpa * dphi_1d[static_cast<std::size_t>(b)];
            }
         }
      }
   }

   // Mirror upper triangle for exact bit-for-bit symmetry.
   for (int a = 0; a < nd; ++a)
   {
      for (int b = a + 1; b < nd; ++b)
      {
         M_lex(b, a) = M_lex(a, b);
         K_lex(b, a) = K_lex(a, b);
      }
   }
}

} // namespace

KroneckerBilinearFormExtension::KroneckerBilinearFormExtension(
   BilinearForm *form)
   : BilinearFormExtension(ValidateForm(form))
{
}

void KroneckerBilinearFormExtension::Assemble()
{
   // Reset all state first so factor pointers never dangle and partial state
   // never persists if re-assembly fails partway through.
   Update();

   FiniteElementSpace *fes = a->FESpace();
   MFEM_VERIFY(fes != nullptr && fes->GetMesh() != nullptr,
               "FiniteElementSpace and Mesh must be non-null.");
   MFEM_VERIFY(fes->GetVDim() == 1,
               "KroneckerBilinearFormExtension supports scalar spaces "
               "(vdim == 1) only.");
   MFEM_VERIFY(!fes->Nonconforming(),
               "KroneckerBilinearFormExtension requires conforming spaces.");
   MFEM_VERIFY(fes->GetProlongationMatrix() == nullptr &&
               fes->GetConformingProlongation() == nullptr &&
               fes->GetConformingRestriction() == nullptr,
               "Periodic, constrained, or parallel FE spaces are not "
               "supported in Kronecker assembly.");
   MFEM_VERIFY(!a->StaticCondensationIsEnabled(),
               "Static condensation is not supported in Kronecker assembly.");
   MFEM_VERIFY(a->GetHybridization() == nullptr,
               "Hybridization is not supported in Kronecker assembly.");

   // Verify integrators: only unmarked constant-scalar DiffusionIntegrator and
   // MassIntegrator domain terms with default integration rules are supported.
   MFEM_VERIFY(a->GetBBFI()->Size() == 0 &&
               a->GetFBFI()->Size() == 0 &&
               a->GetBFBFI()->Size() == 0,
               "KroneckerBilinearFormExtension supports domain integrators "
               "only.");

   const Array<BilinearFormIntegrator *> *dbfi = a->GetDBFI();
   const Array<Array<int> *> *dbfi_marker = a->GetDBFI_Marker();
   MFEM_VERIFY(dbfi->Size() > 0,
               "KroneckerBilinearFormExtension requires at least one "
               "DiffusionIntegrator or MassIntegrator.");

   diff_coeff = real_t(0);
   mass_coeff = real_t(0);
   for (int i = 0; i < dbfi->Size(); ++i)
   {
      MFEM_VERIFY((*dbfi_marker)[i] == nullptr,
                  "Subdomain markers are not supported in Kronecker assembly.");
      const BilinearFormIntegrator *bfi = (*dbfi)[i];
      MFEM_VERIFY(bfi != nullptr &&
                  bfi->GetIntRule() == nullptr &&
                  !bfi->HasNURBSPatchIntRule(),
                  "Custom integration rules are not supported in Kronecker "
                  "assembly.");

      // Require exact dynamic type so derived integrators (e.g.,
      // BoundaryMassIntegrator or custom overrides) are rejected.
      if (typeid(*bfi) == typeid(DiffusionIntegrator))
      {
         const auto *di = static_cast<const DiffusionIntegrator *>(bfi);
         MFEM_VERIFY(di->GetVectorCoefficient() == nullptr &&
                     di->GetMatrixCoefficient() == nullptr,
                     "KroneckerBilinearFormExtension requires a scalar "
                     "coefficient in DiffusionIntegrator.");
         const Coefficient *q = di->GetScalarCoefficient();
         if (q == nullptr)
         {
            diff_coeff += real_t(1);
         }
         else
         {
            const auto *cq = dynamic_cast<const ConstantCoefficient *>(q);
            MFEM_VERIFY(cq != nullptr,
                        "KroneckerBilinearFormExtension requires a constant "
                        "scalar coefficient in DiffusionIntegrator.");
            diff_coeff += cq->constant;
         }
      }
      else if (typeid(*bfi) == typeid(MassIntegrator))
      {
         const auto *mi = static_cast<const MassIntegrator *>(bfi);
         const Coefficient *q = mi->GetCoefficient();
         if (q == nullptr)
         {
            mass_coeff += real_t(1);
         }
         else
         {
            const auto *cq = dynamic_cast<const ConstantCoefficient *>(q);
            MFEM_VERIFY(cq != nullptr,
                        "KroneckerBilinearFormExtension requires a constant "
                        "scalar coefficient in MassIntegrator.");
            mass_coeff += cq->constant;
         }
      }
      else
      {
         MFEM_ABORT("KroneckerBilinearFormExtension supports "
                    "DiffusionIntegrator and MassIntegrator only.");
      }
   }

   Mesh &mesh = *fes->GetMesh();
   dim = mesh.Dimension();
   height = fes->GetVSize();
   width = height;

   TensorLayout layout;
   if (dynamic_cast<const NURBSFECollection *>(fes->FEColl()) != nullptr)
   {
      MFEM_VERIFY(fes->GetNURBSext() != nullptr,
                  "NURBSFECollection space has null NURBSExtension.");
      ValidateNURBSGeometry(mesh);
      ExtractSinglePatchNURBSLayout(mesh, *fes, *fes->GetNURBSext(), layout);
   }
   else if (const auto *h1_fec =
               dynamic_cast<const H1_FECollection *>(fes->FEColl()))
   {
      MFEM_VERIFY(!fes->IsVariableOrder(),
                  "Variable-order H1 spaces are not supported in Kronecker "
                  "assembly.");
      ExtractH1Layout(mesh, h1_fec->GetOrder(), layout);
   }
   else
   {
      MFEM_ABORT("KroneckerBilinearFormExtension supports H1_FECollection "
                 "and single-patch NURBSFECollection only.");
   }

   BuildLexToMFEM(mesh, *fes, layout, lex_to_mfem);
   identity_perm = VerifyBijectionAndIdentity(lex_to_mfem, height);

   // Assemble symmetric unscaled 1D mass and stiffness matrices per axis.
   M_1d.resize(static_cast<std::size_t>(dim));
   K_1d.resize(static_cast<std::size_t>(dim));
   for (int d = 0; d < dim; ++d)
   {
      Assemble1DSlice(mesh, *fes, layout, d,
                      M_1d[static_cast<std::size_t>(d)],
                      K_1d[static_cast<std::size_t>(d)]);
   }

   // Build Kronecker terms (axis dim-1 outermost, axis 0 innermost).
   // M_1d, K_1d, and K0_shifted are not resized after this point so factor
   // pointers remain valid for the lifetime of kron_ops.
   if (diff_coeff != real_t(0))
   {
      const bool fold_mass = (mass_coeff != real_t(0));
      if (fold_mass)
      {
         K0_shifted.SetSize(K_1d[0].Height(), K_1d[0].Width());
         Add(diff_coeff, K_1d[0], mass_coeff, M_1d[0], K0_shifted);
         outer_scale = real_t(1);
         other_term_scale = diff_coeff;
      }
      else
      {
         K0_shifted.SetSize(0, 0);
         outer_scale = diff_coeff;
         other_term_scale = real_t(1);
      }

      kron_ops.reserve(static_cast<std::size_t>(dim));
      for (int k = 0; k < dim; ++k)
      {
         Array<KroneckerProductOperator::Factor> term_factors(dim);
         for (int j = 0; j < dim; ++j)
         {
            const int axis = dim - 1 - j;
            const DenseMatrix *mat = nullptr;
            if (axis == k)
            {
               mat = (k == 0 && fold_mass) ? &K0_shifted
                     : &K_1d[static_cast<std::size_t>(axis)];
            }
            else
            {
               mat = &M_1d[static_cast<std::size_t>(axis)];
            }
            term_factors[j] = KroneckerProductOperator::Factor(mat);
         }
         kron_ops.emplace_back(term_factors);
      }
   }
   else if (mass_coeff != real_t(0))
   {
      K0_shifted.SetSize(0, 0);
      outer_scale = mass_coeff;
      other_term_scale = real_t(0);
      Array<KroneckerProductOperator::Factor> term_factors(dim);
      for (int j = 0; j < dim; ++j)
      {
         const int axis = dim - 1 - j;
         const DenseMatrix *mat = &M_1d[static_cast<std::size_t>(axis)];
         term_factors[j] = KroneckerProductOperator::Factor(mat);
      }
      kron_ops.emplace_back(term_factors);
   }
   else
   {
      K0_shifted.SetSize(0, 0);
      outer_scale = real_t(0);
      other_term_scale = real_t(0);
   }

#ifndef MFEM_THREAD_SAFE
   const std::size_t n = static_cast<std::size_t>(height);
   if (kron_ops.empty())
   {
      x_lex_buf.clear();
      y_lex_buf.clear();
   }
   else
   {
      if (!identity_perm)
      {
         x_lex_buf.resize(n);
      }
      else
      {
         x_lex_buf.clear();
      }
      y_lex_buf.resize(n);
   }
#endif

   assembled = true;
}

void KroneckerBilinearFormExtension::AssembleDiagonal(Vector &diag) const
{
   MFEM_VERIFY(assembled,
               "KroneckerBilinearFormExtension::Assemble() must be called "
               "before AssembleDiagonal().");
   MFEM_VERIFY(diag.Size() == height, "Diagonal vector size mismatch.");
   MFEM_ASSERT(dim >= 1 && dim <= 3 && height > 0,
               "Invalid assembled Kronecker state.");

   if (diff_coeff == real_t(0) && mass_coeff == real_t(0))
   {
      diag = real_t(0);
      return;
   }

   // Pre-extract 1D matrix diagonals to keep the O(N) loop cache-friendly.
   std::vector<std::vector<real_t>> m_diag(static_cast<std::size_t>(dim));
   std::vector<std::vector<real_t>> k_diag(static_cast<std::size_t>(dim));
   int n_1d[3] = {1, 1, 1};
   for (int d = 0; d < dim; ++d)
   {
      const std::size_t ds = static_cast<std::size_t>(d);
      const int nd = M_1d[ds].Height();
      n_1d[d] = nd;
      m_diag[ds].resize(static_cast<std::size_t>(nd));
      k_diag[ds].resize(static_cast<std::size_t>(nd));
      for (int j = 0; j < nd; ++j)
      {
         m_diag[ds][static_cast<std::size_t>(j)] = M_1d[ds](j, j);
         k_diag[ds][static_cast<std::size_t>(j)] = K_1d[ds](j, j);
      }
   }

   real_t *d_ptr = diag.HostWrite();
   const int *perm = lex_to_mfem.HostRead();
   int lex_idx = 0;
   for (int i2 = 0; i2 < n_1d[2]; ++i2)
   {
      for (int i1 = 0; i1 < n_1d[1]; ++i1)
      {
         for (int i0 = 0; i0 < n_1d[0]; ++i0, ++lex_idx)
         {
            const std::size_t idx[3] =
            {
               static_cast<std::size_t>(i0),
               static_cast<std::size_t>(i1),
               static_cast<std::size_t>(i2)
            };

            real_t val = real_t(0);
            if (diff_coeff != real_t(0))
            {
               real_t diff_sum = real_t(0);
               for (int k = 0; k < dim; ++k)
               {
                  real_t prod = real_t(1);
                  for (int d = 0; d < dim; ++d)
                  {
                     const std::size_t ds = static_cast<std::size_t>(d);
                     prod *= (d == k) ? k_diag[ds][idx[d]]
                             : m_diag[ds][idx[d]];
                  }
                  diff_sum += prod;
               }
               val += diff_coeff * diff_sum;
            }
            if (mass_coeff != real_t(0))
            {
               real_t mass_prod = real_t(1);
               for (int d = 0; d < dim; ++d)
               {
                  mass_prod *= m_diag[static_cast<std::size_t>(d)][idx[d]];
               }
               val += mass_coeff * mass_prod;
            }
            d_ptr[perm[lex_idx]] = val;
         }
      }
   }
}

void KroneckerBilinearFormExtension::FormSystemMatrix(
   const Array<int> &ess_tdof_list, OperatorHandle &A)
{
   MFEM_VERIFY(assembled,
               "KroneckerBilinearFormExtension::Assemble() must be called "
               "before FormSystemMatrix().");
   const Operator::DiagonalPolicy dp = a->GetDiagonalPolicy();
   MFEM_VERIFY(dp == Operator::DIAG_ONE || dp == Operator::DIAG_ZERO,
               "KroneckerBilinearFormExtension::FormSystemMatrix() supports "
               "DiagonalPolicy::DIAG_ONE and DiagonalPolicy::DIAG_ZERO only.");
   if (ess_tdof_list.Size() > 0)
   {
      ConstrainedOperator *cop = nullptr;
      Operator::FormConstrainedSystemOperator(ess_tdof_list, cop);
      cop->SetDiagonalPolicy(dp);
      A.Reset(cop, true);
   }
   else
   {
      Operator *oper = nullptr;
      Operator::FormSystemOperator(ess_tdof_list, oper);
      A.Reset(oper, oper != this);
   }
}

void KroneckerBilinearFormExtension::FormLinearSystem(
   const Array<int> &ess_tdof_list,
   Vector &x, Vector &b,
   OperatorHandle &A, Vector &X, Vector &B,
   int copy_interior)
{
   MFEM_VERIFY(assembled,
               "KroneckerBilinearFormExtension::Assemble() must be called "
               "before FormLinearSystem().");
   MFEM_VERIFY(a->GetDiagonalPolicy() == Operator::DIAG_ONE,
               "KroneckerBilinearFormExtension::FormLinearSystem() supports "
               "DiagonalPolicy::DIAG_ONE only.");
   Operator *oper = nullptr;
   Operator::FormLinearSystem(ess_tdof_list, x, b, oper, X, B, copy_interior);
   A.Reset(oper, oper != this);
}

void KroneckerBilinearFormExtension::MultImpl(const Vector &x,
                                              Vector &y,
                                              bool transpose,
                                              bool add,
                                              real_t scale) const
{
   MFEM_VERIFY(assembled,
               "KroneckerBilinearFormExtension::Assemble() must be called "
               "before Mult().");
   MFEM_VERIFY(x.Size() == width && y.Size() == height,
               "Vector size mismatch in KroneckerBilinearFormExtension.");
   MFEM_ASSERT(height > 0, "Invalid assembled Kronecker height.");

   const real_t out_scale = scale * outer_scale;
   if (kron_ops.empty() || out_scale == real_t(0))
   {
      if (!add)
      {
         y = real_t(0);
      }
      return;
   }

   const std::size_t n = static_cast<std::size_t>(height);
#ifdef MFEM_THREAD_SAFE
   std::vector<real_t> x_lex_buf;
   if (!identity_perm)
   {
      x_lex_buf.resize(n);
   }
   std::vector<real_t> y_lex_buf(n);
#else
   if (!identity_perm && x_lex_buf.size() != n)
   {
      x_lex_buf.resize(n);
   }
   if (y_lex_buf.size() != n)
   {
      y_lex_buf.resize(n);
   }
#endif

   Vector x_lex_view;
   const Vector *x_in = &x;
   const int *perm = nullptr;
   if (!identity_perm)
   {
      const real_t *x_ptr = x.HostRead();
      perm = lex_to_mfem.HostRead();
      for (int i = 0; i < height; ++i)
      {
         x_lex_buf[static_cast<std::size_t>(i)] = x_ptr[perm[i]];
      }
      x_lex_view.SetDataAndSize(x_lex_buf.data(), height);
      x_in = &x_lex_view;
   }

   // Accumulate all terms into y_lex_buf before touching y so x and y may
   // freely alias or overlap without relying on KroneckerProductOperator
   // scratch behavior.
   Vector y_lex(y_lex_buf.data(), height);
   if (transpose)
   {
      kron_ops[0].MultTranspose(*x_in, y_lex);
      for (std::size_t t = 1; t < kron_ops.size(); ++t)
      {
         kron_ops[t].AddMultTranspose(*x_in, y_lex, other_term_scale);
      }
   }
   else
   {
      kron_ops[0].Mult(*x_in, y_lex);
      for (std::size_t t = 1; t < kron_ops.size(); ++t)
      {
         kron_ops[t].AddMult(*x_in, y_lex, other_term_scale);
      }
   }

   const real_t *y_lex_ptr = y_lex.HostRead();
   if (identity_perm)
   {
      if (add)
      {
         real_t *y_ptr = y.HostReadWrite();
         for (int i = 0; i < height; ++i)
         {
            y_ptr[i] += out_scale * y_lex_ptr[i];
         }
      }
      else if (out_scale == real_t(1))
      {
         std::copy_n(y_lex_ptr, height, y.HostWrite());
      }
      else
      {
         real_t *y_ptr = y.HostWrite();
         for (int i = 0; i < height; ++i)
         {
            y_ptr[i] = out_scale * y_lex_ptr[i];
         }
      }
   }
   else if (add)
   {
      real_t *y_ptr = y.HostReadWrite();
      for (int i = 0; i < height; ++i)
      {
         y_ptr[perm[i]] += out_scale * y_lex_ptr[i];
      }
   }
   else
   {
      real_t *y_ptr = y.HostWrite();
      for (int i = 0; i < height; ++i)
      {
         y_ptr[perm[i]] = out_scale * y_lex_ptr[i];
      }
   }
}

void KroneckerBilinearFormExtension::Mult(const Vector &x, Vector &y) const
{
   MultImpl(x, y, false, false, real_t(1));
}

void KroneckerBilinearFormExtension::MultTranspose(const Vector &x,
                                                   Vector &y) const
{
   MultImpl(x, y, true, false, real_t(1));
}

void KroneckerBilinearFormExtension::AddMult(const Vector &x, Vector &y,
                                             const real_t alpha) const
{
   MultImpl(x, y, false, true, alpha);
}

void KroneckerBilinearFormExtension::AddMultTranspose(const Vector &x,
                                                      Vector &y,
                                                      const real_t alpha) const
{
   MultImpl(x, y, true, true, alpha);
}

void KroneckerBilinearFormExtension::Update()
{
   if (a != nullptr && a->FESpace() != nullptr)
   {
      height = a->FESpace()->GetVSize();
      width = height;
   }
   else
   {
      height = 0;
      width = 0;
   }
   dim = 0;
   assembled = false;
   identity_perm = true;
   diff_coeff = real_t(0);
   mass_coeff = real_t(0);
   outer_scale = real_t(0);
   other_term_scale = real_t(0);
   kron_ops.clear();
   M_1d.clear();
   K_1d.clear();
   K0_shifted.SetSize(0, 0);
   lex_to_mfem.DeleteAll();
#ifndef MFEM_THREAD_SAFE
   x_lex_buf.clear();
   y_lex_buf.clear();
#endif
}

const DenseMatrix &KroneckerBilinearFormExtension::GetMass1D(int d) const
{
   MFEM_VERIFY(assembled && d >= 0 && d < dim,
               "Invalid axis index or unassembled Kronecker extension.");
   return M_1d[static_cast<std::size_t>(d)];
}

const DenseMatrix &KroneckerBilinearFormExtension::GetStiffness1D(int d) const
{
   MFEM_VERIFY(assembled && d >= 0 && d < dim,
               "Invalid axis index or unassembled Kronecker extension.");
   return K_1d[static_cast<std::size_t>(d)];
}

real_t KroneckerBilinearFormExtension::GetDiffusionCoefficient() const
{
   MFEM_VERIFY(assembled,
               "KroneckerBilinearFormExtension::Assemble() must be called "
               "before GetDiffusionCoefficient().");
   return diff_coeff;
}

real_t KroneckerBilinearFormExtension::GetMassCoefficient() const
{
   MFEM_VERIFY(assembled,
               "KroneckerBilinearFormExtension::Assemble() must be called "
               "before GetMassCoefficient().");
   return mass_coeff;
}

const Array<int> &KroneckerBilinearFormExtension::GetLexToMFEM() const
{
   MFEM_VERIFY(assembled,
               "KroneckerBilinearFormExtension::Assemble() must be called "
               "before GetLexToMFEM().");
   return lex_to_mfem;
}

KroneckerBilinearForm::KroneckerBilinearForm(FiniteElementSpace *f)
   : BilinearForm(f)
{
   assembly = AssemblyLevel::NONE;
   SetDiagonalPolicy(DIAG_ONE);
   ext = std::make_unique<KroneckerBilinearFormExtension>(this);
}

const KroneckerBilinearFormExtension &
KroneckerBilinearForm::GetKroneckerExtension() const
{
   const auto *kext =
      dynamic_cast<const KroneckerBilinearFormExtension *>(ext.get());
   MFEM_VERIFY(kext != nullptr,
               "KroneckerBilinearForm extension has been replaced.");
   return *kext;
}

} // namespace mfem
