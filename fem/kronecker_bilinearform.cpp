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
#include "bilinearform.hpp"
#include "bilininteg.hpp"
#include "coefficient.hpp"
#include "eltrans.hpp"
#include "fe/fe_base.hpp"
#include "fe/fe_nurbs.hpp"
#include "fe_coll.hpp"
#include "fespace.hpp"
#include "general/error.hpp"
#include "geom.hpp"
#include "gridfunc.hpp"
#include "intrules.hpp"
#ifdef MFEM_USE_MPI
#include "pfespace.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#ifdef MFEM_THREAD_SAFE
#include <memory>
#endif
#include <typeinfo>
#include <vector>

namespace mfem
{

namespace
{

// Validate BilinearForm before BilinearFormExtension dereferences it.
BilinearForm *ValidateBilinearForm(BilinearForm *bilinear_form)
{
   MFEM_VERIFY(bilinear_form != nullptr && bilinear_form->FESpace() != nullptr,
               "KroneckerBilinearFormExtension requires a non-null "
               "BilinearForm with a valid FESpace.");
   return bilinear_form;
}

// Precision-aware tolerance safe for both double and float.
real_t BaseTolerance()
{
   return real_t(64) * std::numeric_limits<real_t>::epsilon();
}

// Compute the product of >0 integers with overflow checking.
int CheckedPositiveIntProduct(const Array<int> &axis_sizes)
{
   const int max_int_value = std::numeric_limits<int>::max();
   int product = 1;
   for (int axis = 0; axis < axis_sizes.Size(); ++axis)
   {
      MFEM_VERIFY(axis_sizes[axis] > 0, "dims[i] must be > 0.")
      MFEM_VERIFY(product <= max_int_value / axis_sizes[axis],
                  "Integer overflow in Kronecker tensor dimension product.");
      product *= axis_sizes[axis];
   }
   return product;
}

// Build a reference IntegrationPoint at ref_coord_on_axis along active_axis
// and 0.5 along all other axes.
IntegrationPoint MakeAxisSlicePoint(const int active_axis,
                                    const real_t ref_coord_on_axis)
{
   IntegrationPoint ref_point;
   ref_point.Set3(real_t(0.5), real_t(0.5), real_t(0.5));
   if (active_axis == 0)
   {
      ref_point.x = ref_coord_on_axis;
   }
   else if (active_axis == 1)
   {
      ref_point.y = ref_coord_on_axis;
   }
   else
   {
      ref_point.z = ref_coord_on_axis;
   }
   return ref_point;
}

// Tensor-product mesh and FE layout extracted for either H1 or NURBS spaces.
struct TensorGridLayout
{
   int num_axes = 0;
   bool is_nurbs_space = false;
   real_t axis_coord_scale[3] = {real_t(0), real_t(0), real_t(0)};
   Array<int> poly_degree_per_axis;     // Polynomial degree per axis.
   Array<int> global_dofs_per_axis;     // Global 1D DOF count per axis.
   Array<int> axis_slice_elements[3];   // 1D element strip along each axis.
   Array2D<int> elem_starting_1d_dof;   // Starting 1D DOF (elem_id, axis).
};

// Verify uniqueness of cell (elem_grid_coords[0..num_axes-1]) and record it in
// the 1D axis slices if all orthogonal coordinates are 0.
void RecordElementInTensorLayout(const int elem_id,
                                 const int elem_grid_coords[3],
                                 const Array<int> &num_elems_per_axis,
                                 Array<bool> &cell_visited,
                                 TensorGridLayout &grid_layout)
{
   const int num_axes = grid_layout.num_axes;
   int flat_cell_index = 0;
   int axis_stride = 1;
   for (int axis = 0; axis < num_axes; ++axis)
   {
      flat_cell_index += elem_grid_coords[axis] * axis_stride;
      axis_stride *= num_elems_per_axis[axis];
   }
   MFEM_VERIFY(!cell_visited[flat_cell_index],
               "Duplicate tensor-product grid cell detected.");
   cell_visited[flat_cell_index] = true;

   for (int slice_axis = 0; slice_axis < num_axes; ++slice_axis)
   {
      bool lies_on_axis_slice = true;
      for (int other_axis = 0; other_axis < num_axes; ++other_axis)
      {
         if (other_axis != slice_axis && elem_grid_coords[other_axis] != 0)
         {
            lies_on_axis_slice = false;
            break;
         }
      }
      if (lies_on_axis_slice)
      {
         grid_layout.axis_slice_elements[slice_axis]
         [elem_grid_coords[slice_axis]] = elem_id;
      }
   }
}

// Verify that lex_to_global_dof is a bijection on [0, total_global_dofs) and
// return true if it is the identity permutation.
bool VerifyBijectionAndCheckIdentity(const Array<int> &lex_to_global_dof,
                                     const int total_global_dofs)
{
   Array<bool> global_dof_seen(total_global_dofs);
   global_dof_seen = false;
   bool is_identity_permutation = true;
   const int *lex_to_global_ptr = lex_to_global_dof.HostRead();
   for (int lex_idx = 0; lex_idx < total_global_dofs; ++lex_idx)
   {
      const int global_dof = lex_to_global_ptr[lex_idx];
      MFEM_VERIFY(global_dof >= 0 && global_dof < total_global_dofs,
                  "Incomplete tensor-product DOF mapping.");
      MFEM_VERIFY(!global_dof_seen[global_dof],
                  "Duplicate DOF in tensor-product mapping (periodic or "
                  "non-tensor topology is not supported).");
      global_dof_seen[global_dof] = true;
      if (global_dof != lex_idx)
      {
         is_identity_permutation = false;
      }
   }
   return is_identity_permutation;
}

// Build lex_to_global_dof from element DOF tables and TensorGridLayout.
void BuildLexToGlobalDofMap(const Mesh &mesh,
                            const FiniteElementSpace &fe_space,
                            const TensorGridLayout &grid_layout,
                            Array<int> &lex_to_global_dof)
{
   const int num_axes = grid_layout.num_axes;
   const int total_global_dofs =
      CheckedPositiveIntProduct(grid_layout.global_dofs_per_axis);
   MFEM_VERIFY(total_global_dofs == fe_space.GetNDofs(),
               "Global DOF count does not match tensor-product dimensions.");

   Array<int> local_dofs_per_axis(num_axes);
   for (int axis = 0; axis < num_axes; ++axis)
   {
      local_dofs_per_axis[axis] = grid_layout.poly_degree_per_axis[axis] + 1;
   }
   const int total_local_dofs = CheckedPositiveIntProduct(local_dofs_per_axis);

   lex_to_global_dof.UseDevice(false);
   lex_to_global_dof.SetSize(total_global_dofs);
   lex_to_global_dof = -1;
   int *lex_to_global_ptr = lex_to_global_dof.HostWrite();

   Array<int> elem_global_dofs;
   for (int elem_id = 0; elem_id < mesh.GetNE(); ++elem_id)
   {
      fe_space.GetElementDofs(elem_id, elem_global_dofs);
      MFEM_VERIFY(elem_global_dofs.Size() == total_local_dofs,
                  "Element DOF count does not match tensor-product order.");

      const int *local_lex_to_fe_dof = nullptr;
      if (!grid_layout.is_nurbs_space)
      {
         const auto *tensor_fe =
            dynamic_cast<const TensorBasisElement *>(fe_space.GetFE(elem_id));
         MFEM_VERIFY(tensor_fe != nullptr,
                     "H1 element is not a TensorBasisElement.");
         const Array<int> &fe_dof_map = tensor_fe->GetDofMap();
         if (fe_dof_map.Size() > 0)
         {
            MFEM_VERIFY(fe_dof_map.Size() == total_local_dofs,
                        "TensorBasisElement DOF map size mismatch.");
            local_lex_to_fe_dof = fe_dof_map.HostRead();
         }
      }

      for (int local_lex_idx = 0;
           local_lex_idx < total_local_dofs;
           ++local_lex_idx)
      {
         int remaining_local_idx = local_lex_idx;
         int global_lex_idx = 0;
         int global_axis_stride = 1;
         for (int axis = 0; axis < num_axes; ++axis)
         {
            const int num_local_on_axis = local_dofs_per_axis[axis];
            const int local_coord_on_axis =
               remaining_local_idx % num_local_on_axis;
            remaining_local_idx /= num_local_on_axis;

            const int global_coord_on_axis =
               grid_layout.elem_starting_1d_dof(elem_id, axis) +
               local_coord_on_axis;
            MFEM_VERIFY(global_coord_on_axis >= 0 &&
                        global_coord_on_axis <
                        grid_layout.global_dofs_per_axis[axis],
                        "1D DOF index out of range in tensor-product map.");
            global_lex_idx += global_coord_on_axis * global_axis_stride;
            global_axis_stride *= grid_layout.global_dofs_per_axis[axis];
         }

         const int local_fe_idx = (local_lex_to_fe_dof != nullptr)
                                  ? local_lex_to_fe_dof[local_lex_idx]
                                  : local_lex_idx;
         const int global_dof = elem_global_dofs[local_fe_idx];
         MFEM_VERIFY(global_dof >= 0 && global_dof < total_global_dofs,
                     "Invalid or signed DOF index in tensor-product map.");
         int &mapped_dof_slot = lex_to_global_ptr[global_lex_idx];
         if (mapped_dof_slot == -1)
         {
            mapped_dof_slot = global_dof;
         }
         else
         {
            MFEM_VERIFY(mapped_dof_slot == global_dof,
                        "Inconsistent tensor-product DOF mapping.");
         }
      }
   }
}

// Validate a straight axis-aligned Cartesian mesh for H1_FECollection and
// populate grid_layout.
void ExtractH1TensorLayout(const Mesh &mesh,
                           const int poly_order,
                           TensorGridLayout &grid_layout)
{
   MFEM_VERIFY(poly_order >= 1, "H1 Kronecker assembly requires order >= 1.");
   const int num_axes = mesh.Dimension();
   MFEM_VERIFY(num_axes >= 1 && num_axes <= 3 &&
               mesh.SpaceDimension() == num_axes,
               "Kronecker assembly requires 1D/2D/3D Cartesian meshes.");
   MFEM_VERIFY(mesh.GetNodes() == nullptr && mesh.NURBSExt() == nullptr,
               "H1 Kronecker assembly requires straight Cartesian meshes "
               "without curved nodes or NURBS.");

   const Geometry::Type expected_elem_geom =
      (num_axes == 1) ? Geometry::SEGMENT
      : ((num_axes == 2) ? Geometry::SQUARE : Geometry::CUBE);
   const IntegrationRule *ref_elem_vertices =
      Geometries.GetVertices(expected_elem_geom);
   const int num_verts_per_elem = ref_elem_vertices->GetNPoints();
   const int total_mesh_verts = mesh.GetNV();
   const int total_elems = mesh.GetNE();
   MFEM_VERIFY(total_mesh_verts > 0 && total_elems > 0,
               "Mesh must be non-empty for Kronecker assembly.");

   // Mark active vertices referenced by elements so orphan mesh vertices
   // cannot pollute the Cartesian grid coordinates.
   Array<bool> vertex_is_used(total_mesh_verts);
   vertex_is_used = false;
   int num_used_vertices = 0;
   Array<int> elem_vertex_ids;
   for (int elem_id = 0; elem_id < total_elems; ++elem_id)
   {
      MFEM_VERIFY(mesh.GetElementGeometry(elem_id) == expected_elem_geom,
                  "All elements must be tensor-product segments/quads/hexes.");
      mesh.GetElementVertices(elem_id, elem_vertex_ids);
      MFEM_VERIFY(elem_vertex_ids.Size() == num_verts_per_elem,
                  "Unexpected element vertex count.");
      for (int local_vert = 0; local_vert < num_verts_per_elem; ++local_vert)
      {
         const int vertex_id = elem_vertex_ids[local_vert];
         MFEM_VERIFY(vertex_id >= 0 && vertex_id < total_mesh_verts,
                     "Invalid element vertex index.");
         if (!vertex_is_used[vertex_id])
         {
            vertex_is_used[vertex_id] = true;
            ++num_used_vertices;
         }
      }
   }

   const real_t base_tol = BaseTolerance();
   Array<real_t> unique_grid_coords[3];
   real_t axis_tol[3] = {real_t(0), real_t(0), real_t(0)};
   Array<int> num_elems_per_axis(num_axes);
   Array<real_t> sorted_axis_coords;
   sorted_axis_coords.Reserve(num_used_vertices);

   for (int axis = 0; axis < num_axes; ++axis)
   {
      sorted_axis_coords.SetSize(0);
      for (int vertex_id = 0; vertex_id < total_mesh_verts; ++vertex_id)
      {
         if (vertex_is_used[vertex_id])
         {
            const real_t coord_val = mesh.GetVertex(vertex_id)[axis];
            MFEM_VERIFY(std::isfinite(coord_val),
                        "Non-finite vertex coordinate in Kronecker assembly.");
            sorted_axis_coords.Append(coord_val);
         }
      }
      sorted_axis_coords.Sort();
      const real_t axis_span =
         sorted_axis_coords.Last() - sorted_axis_coords[0];
      MFEM_VERIFY(std::isfinite(axis_span) && axis_span > real_t(0),
                  "Degenerate zero-span Cartesian axis in Kronecker assembly.");
      const real_t coord_scale =
         std::max(axis_span, std::max(std::abs(sorted_axis_coords[0]),
                                      std::abs(sorted_axis_coords.Last())));
      grid_layout.axis_coord_scale[axis] = coord_scale;
      axis_tol[axis] = base_tol * coord_scale;

      Array<real_t> &axis_grid_lines = unique_grid_coords[axis];
      axis_grid_lines.Append(sorted_axis_coords[0]);
      for (int idx = 1; idx < sorted_axis_coords.Size(); ++idx)
      {
         if (sorted_axis_coords[idx] - axis_grid_lines.Last() > axis_tol[axis])
         {
            axis_grid_lines.Append(sorted_axis_coords[idx]);
         }
      }
      MFEM_VERIFY(axis_grid_lines.Size() >= 2,
                  "Degenerate Cartesian mesh axis in Kronecker assembly.");
      num_elems_per_axis[axis] = axis_grid_lines.Size() - 1;
   }

   MFEM_VERIFY(CheckedPositiveIntProduct(num_elems_per_axis) == total_elems,
               "Mesh is not a complete Cartesian tensor-product grid.");

   grid_layout.num_axes = num_axes;
   grid_layout.is_nurbs_space = false;
   grid_layout.poly_degree_per_axis.SetSize(num_axes);
   grid_layout.poly_degree_per_axis = poly_order;
   grid_layout.global_dofs_per_axis.SetSize(num_axes);
   for (int axis = 0; axis < num_axes; ++axis)
   {
      const int elems_on_axis = num_elems_per_axis[axis];
      MFEM_VERIFY(poly_order <=
                  (std::numeric_limits<int>::max() - 1) / elems_on_axis,
                  "Integer overflow in 1D H1 DOF count.");
      grid_layout.global_dofs_per_axis[axis] = elems_on_axis * poly_order + 1;
      grid_layout.axis_slice_elements[axis].SetSize(elems_on_axis);
      grid_layout.axis_slice_elements[axis] = -1;
   }
   grid_layout.elem_starting_1d_dof.SetSize(total_elems, num_axes);
   grid_layout.elem_starting_1d_dof = 0;

   Array<bool> cell_visited(total_elems);
   cell_visited = false;
   for (int elem_id = 0; elem_id < total_elems; ++elem_id)
   {
      mesh.GetElementVertices(elem_id, elem_vertex_ids);

      real_t elem_min_coord[3] = {real_t(0), real_t(0), real_t(0)};
      real_t elem_max_coord[3] = {real_t(0), real_t(0), real_t(0)};
      for (int axis = 0; axis < num_axes; ++axis)
      {
         elem_min_coord[axis] = mesh.GetVertex(elem_vertex_ids[0])[axis];
         elem_max_coord[axis] = elem_min_coord[axis];
         for (int local_vert = 1;
              local_vert < num_verts_per_elem;
              ++local_vert)
         {
            const real_t vert_coord =
               mesh.GetVertex(elem_vertex_ids[local_vert])[axis];
            elem_min_coord[axis] = std::min(elem_min_coord[axis], vert_coord);
            elem_max_coord[axis] = std::max(elem_max_coord[axis], vert_coord);
         }
         MFEM_VERIFY(elem_max_coord[axis] - elem_min_coord[axis] >
                     axis_tol[axis],
                     "Degenerate zero-thickness element in Kronecker "
                     "assembly.");
      }

      for (int local_vert = 0; local_vert < num_verts_per_elem; ++local_vert)
      {
         const IntegrationPoint &ref_vert_pt =
            ref_elem_vertices->IntPoint(local_vert);
         const real_t ref_vert_coords[3] =
         {
            ref_vert_pt.x, ref_vert_pt.y, ref_vert_pt.z
         };
         const real_t *phys_vert_coords =
            mesh.GetVertex(elem_vertex_ids[local_vert]);
         for (int axis = 0; axis < num_axes; ++axis)
         {
            const real_t expected_coord =
               elem_min_coord[axis] +
               ref_vert_coords[axis] *
               (elem_max_coord[axis] - elem_min_coord[axis]);
            MFEM_VERIFY(std::abs(phys_vert_coords[axis] - expected_coord) <=
                        axis_tol[axis],
                        "Element is not axis-aligned with standard "
                        "Cartesian orientation.");
         }
      }

      int elem_grid_coords[3] = {0, 0, 0};
      for (int axis = 0; axis < num_axes; ++axis)
      {
         const Array<real_t> &axis_grid_lines = unique_grid_coords[axis];
         const real_t tol = axis_tol[axis];
         const real_t *lower_grid_it =
            std::lower_bound(axis_grid_lines.begin(),
                             axis_grid_lines.end(),
                             elem_min_coord[axis] - tol);
         MFEM_VERIFY(lower_grid_it != axis_grid_lines.end() &&
                     std::abs(*lower_grid_it - elem_min_coord[axis]) <= tol,
                     "Element corner does not match Cartesian grid.");
         const int cell_idx_on_axis =
            static_cast<int>(lower_grid_it - axis_grid_lines.begin());
         MFEM_VERIFY(cell_idx_on_axis + 1 < axis_grid_lines.Size() &&
                     std::abs(axis_grid_lines[cell_idx_on_axis + 1] -
                              elem_max_coord[axis]) <= tol,
                     "Element does not span a single Cartesian grid cell.");
         elem_grid_coords[axis] = cell_idx_on_axis;
         grid_layout.elem_starting_1d_dof(elem_id, axis) =
            cell_idx_on_axis * poly_order;
      }
      RecordElementInTensorLayout(elem_id, elem_grid_coords, num_elems_per_axis,
                                  cell_visited, grid_layout);
   }
}

// Verify all NURBS weights are strictly positive and equal (B-spline space).
void VerifyConstantPositiveNURBSWeights(const NURBSExtension &nurbs_ext)
{
   const Vector &weights_vec = nurbs_ext.GetWeights();
   const int num_weights = weights_vec.Size();
   MFEM_VERIFY(num_weights > 0, "NURBSExtension has empty weight vector.");
   const real_t *weights_ptr = weights_vec.HostRead();
   const real_t reference_weight = weights_ptr[0];
   MFEM_VERIFY(std::isfinite(reference_weight) && reference_weight > real_t(0),
               "NURBS weights must be finite and strictly positive.");
   const real_t weight_tol = BaseTolerance() * reference_weight;
   for (int weight_idx = 1; weight_idx < num_weights; ++weight_idx)
   {
      MFEM_VERIFY(std::abs(weights_ptr[weight_idx] - reference_weight) <=
                  weight_tol,
                  "Kronecker NURBS assembly requires constant weights "
                  "(tensor-product B-splines).");
   }
}

// Extract single-patch NURBS TensorGridLayout for a NURBS FiniteElementSpace.
// Uses NURBSFiniteElement::GetIJK() and KnotVectors() so 1D/2D/3D work
// uniformly through public APIs.
void ExtractSinglePatchNURBSTensorLayout(const Mesh &mesh,
                                         const FiniteElementSpace &fe_space,
                                         const NURBSExtension &nurbs_ext,
                                         TensorGridLayout &grid_layout)
{
   const int num_axes = mesh.Dimension();
   const int total_elems = mesh.GetNE();
   MFEM_VERIFY(total_elems > 0, "NURBS mesh must be non-empty.");
   MFEM_VERIFY(nurbs_ext.GetNP() == 1,
               "Kronecker NURBS assembly requires a single-patch NURBS mesh.");
   MFEM_VERIFY(nurbs_ext.GetNKV() == num_axes,
               "Single-patch NURBS mesh must have dim KnotVectors.");
   VerifyConstantPositiveNURBSWeights(nurbs_ext);

   const auto *first_nurbs_fe =
      dynamic_cast<const NURBSFiniteElement *>(fe_space.GetFE(0));
   MFEM_VERIFY(first_nurbs_fe != nullptr &&
               first_nurbs_fe->KnotVectors().Size() == num_axes,
               "Expected NURBSFiniteElement in NURBS Kronecker assembly.");

   Array<const KnotVector *> patch_knot_vectors(num_axes);
   grid_layout.num_axes = num_axes;
   grid_layout.is_nurbs_space = true;
   grid_layout.poly_degree_per_axis.SetSize(num_axes);
   grid_layout.global_dofs_per_axis.SetSize(num_axes);
   Array<int> num_elems_per_axis(num_axes);
   for (int axis = 0; axis < num_axes; ++axis)
   {
      patch_knot_vectors[axis] = first_nurbs_fe->KnotVectors()[axis];
      MFEM_VERIFY(patch_knot_vectors[axis] != nullptr,
                  "Null NURBS KnotVector.");
      grid_layout.poly_degree_per_axis[axis] =
         patch_knot_vectors[axis]->GetOrder();
      grid_layout.global_dofs_per_axis[axis] =
         patch_knot_vectors[axis]->GetNCP();
      num_elems_per_axis[axis] = patch_knot_vectors[axis]->GetNE();
      MFEM_VERIFY(grid_layout.poly_degree_per_axis[axis] >= 1 &&
                  grid_layout.global_dofs_per_axis[axis] >
                  grid_layout.poly_degree_per_axis[axis] &&
                  num_elems_per_axis[axis] > 0,
                  "Invalid or degenerate NURBS KnotVector.");
   }

   MFEM_VERIFY(CheckedPositiveIntProduct(num_elems_per_axis) == total_elems,
               "NURBS element count does not match single-patch knot spans.");

   grid_layout.elem_starting_1d_dof.SetSize(total_elems, num_axes);
   grid_layout.elem_starting_1d_dof = 0;
   Array<int> unique_span_starts[3];
   for (int axis = 0; axis < num_axes; ++axis)
   {
      unique_span_starts[axis].Reserve(total_elems);
   }
   for (int elem_id = 0; elem_id < total_elems; ++elem_id)
   {
      const auto *nurbs_fe =
         dynamic_cast<const NURBSFiniteElement *>(fe_space.GetFE(elem_id));
      MFEM_VERIFY(nurbs_fe != nullptr && nurbs_fe->GetIJK() != nullptr,
                  "Expected NURBSFiniteElement in NURBS Kronecker assembly.");
      // 1D NURBSExtension::LoadFE does not set patch on NURBS1DFiniteElement;
      // single-patch is already verified via GetNP().
      MFEM_VERIFY(num_axes == 1 || nurbs_fe->GetPatch() == 0,
                  "Kronecker NURBS assembly requires a single patch.");
      MFEM_VERIFY(nurbs_fe->KnotVectors().Size() == num_axes,
                  "Inconsistent NURBS element dimension.");
      const int *elem_start_cp_per_axis = nurbs_fe->GetIJK();
      for (int axis = 0; axis < num_axes; ++axis)
      {
         MFEM_VERIFY(nurbs_fe->KnotVectors()[axis] == patch_knot_vectors[axis],
                     "Inconsistent NURBS KnotVector across patch elements.");
         // NURBSFiniteElement::GetIJK() stores the 0-based starting
         // control-point index (span - p_d) in [0, n_d - p_d - 1].
         const int start_cp_idx = elem_start_cp_per_axis[axis];
         MFEM_VERIFY(start_cp_idx >= 0 &&
                     start_cp_idx <= grid_layout.global_dofs_per_axis[axis] - 1
                     - grid_layout.poly_degree_per_axis[axis],
                     "NURBS starting DOF index out of range.");
         grid_layout.elem_starting_1d_dof(elem_id, axis) = start_cp_idx;
         unique_span_starts[axis].Append(start_cp_idx);
      }
   }

   for (int axis = 0; axis < num_axes; ++axis)
   {
      unique_span_starts[axis].Sort();
      unique_span_starts[axis].Unique();
      MFEM_VERIFY(unique_span_starts[axis].Size() == num_elems_per_axis[axis],
                  "NURBS active knot spans do not match KnotVector::GetNE().");
      grid_layout.axis_slice_elements[axis].SetSize(num_elems_per_axis[axis]);
      grid_layout.axis_slice_elements[axis] = -1;
   }

   Array<bool> cell_visited(total_elems);
   cell_visited = false;
   for (int elem_id = 0; elem_id < total_elems; ++elem_id)
   {
      int elem_grid_coords[3] = {0, 0, 0};
      for (int axis = 0; axis < num_axes; ++axis)
      {
         const int start_cp_idx =
            grid_layout.elem_starting_1d_dof(elem_id, axis);
         const int cell_idx_on_axis =
            unique_span_starts[axis].FindSorted(start_cp_idx);
         MFEM_VERIFY(cell_idx_on_axis >= 0,
                     "Inconsistent NURBS element knot span.");
         elem_grid_coords[axis] = cell_idx_on_axis;
      }
      RecordElementInTensorLayout(elem_id, elem_grid_coords, num_elems_per_axis,
                                  cell_visited, grid_layout);
   }
}

// Verify that a single-patch NURBS mesh has an axis-aligned separable control
// net: x_d(I_0, ..., I_{dim-1}) = P_d(I_d) with strictly increasing P_d.
void ValidateSeparableNURBSGeometry(const Mesh &mesh,
                                    real_t axis_coord_scale_out[3])
{
   const int num_axes = mesh.Dimension();
   MFEM_VERIFY(num_axes >= 1 && num_axes <= 3 &&
               mesh.SpaceDimension() == num_axes,
               "Kronecker NURBS assembly requires 1D/2D/3D meshes with "
               "SpaceDimension == Dimension.");
   MFEM_VERIFY(mesh.NURBSExt() != nullptr,
               "NURBS mesh has null NURBSExtension.");

   const GridFunction *mesh_nodes = mesh.GetNodes();
   MFEM_VERIFY(mesh_nodes != nullptr && mesh_nodes->FESpace() != nullptr &&
               mesh_nodes->FESpace()->GetNURBSext() != nullptr,
               "NURBS mesh must have valid NURBS coordinate Nodes.");

   const FiniteElementSpace *nodes_fe_space = mesh_nodes->FESpace();
   MFEM_VERIFY(nodes_fe_space->GetVDim() == num_axes,
               "NURBS coordinate space vdim must equal mesh dimension.");

   TensorGridLayout geom_layout;
   ExtractSinglePatchNURBSTensorLayout(
      mesh, *nodes_fe_space, *nodes_fe_space->GetNURBSext(), geom_layout);

   Array<int> geom_lex_to_global_dof;
   BuildLexToGlobalDofMap(mesh, *nodes_fe_space, geom_layout,
                          geom_lex_to_global_dof);
   const int total_control_points =
      CheckedPositiveIntProduct(geom_layout.global_dofs_per_axis);
   VerifyBijectionAndCheckIdentity(geom_lex_to_global_dof,
                                   total_control_points);

   const real_t *node_coords_ptr = mesh_nodes->HostRead();
   const int *geom_lex_to_global_ptr = geom_lex_to_global_dof.HostRead();
   const real_t base_tol = BaseTolerance();

   Array<int> lex_stride_per_axis(num_axes);
   lex_stride_per_axis[0] = 1;
   for (int axis = 1; axis < num_axes; ++axis)
   {
      lex_stride_per_axis[axis] =
         lex_stride_per_axis[axis - 1] *
         geom_layout.global_dofs_per_axis[axis - 1];
   }

   for (int axis = 0; axis < num_axes; ++axis)
   {
      const int num_cp_on_axis = geom_layout.global_dofs_per_axis[axis];
      MFEM_VERIFY(num_cp_on_axis >= 2,
                  "Degenerate NURBS control net along axis.");
      Array<real_t> ref_1d_coords(num_cp_on_axis);
      real_t min_coord = std::numeric_limits<real_t>::max();
      real_t max_coord = std::numeric_limits<real_t>::lowest();
      for (int cp_idx_on_axis = 0;
           cp_idx_on_axis < num_cp_on_axis;
           ++cp_idx_on_axis)
      {
         const int slice_lex_idx = cp_idx_on_axis * lex_stride_per_axis[axis];
         const int node_vdof =
            nodes_fe_space->DofToVDof(geom_lex_to_global_ptr[slice_lex_idx],
                                      axis);
         const real_t coord_val = node_coords_ptr[node_vdof];
         MFEM_VERIFY(std::isfinite(coord_val),
                     "Non-finite NURBS control coordinate in Kronecker "
                     "assembly.");
         ref_1d_coords[cp_idx_on_axis] = coord_val;
         min_coord = std::min(min_coord, coord_val);
         max_coord = std::max(max_coord, coord_val);
      }

      const real_t axis_span = max_coord - min_coord;
      MFEM_VERIFY(std::isfinite(axis_span) && axis_span > real_t(0),
                  "Degenerate zero-span NURBS coordinate axis.");
      const real_t monotonicity_tol = base_tol * axis_span;
      const real_t coord_scale =
         std::max(axis_span,
                  std::max(std::abs(min_coord), std::abs(max_coord)));
      axis_coord_scale_out[axis] = coord_scale;
      const real_t separability_tol = base_tol * coord_scale;

      // Require strictly increasing control coordinates (positive orientation).
      for (int cp_idx_on_axis = 1;
           cp_idx_on_axis < num_cp_on_axis;
           ++cp_idx_on_axis)
      {
         const real_t step_diff =
            ref_1d_coords[cp_idx_on_axis] - ref_1d_coords[cp_idx_on_axis - 1];
         MFEM_VERIFY(step_diff > monotonicity_tol,
                     "NURBS control coordinates along each axis must be "
                     "strictly increasing.");
      }

      // Verify coordinate component axis depends only on index I_axis.
      for (int lex_idx = 0; lex_idx < total_control_points; ++lex_idx)
      {
         const int cp_idx_on_axis =
            (lex_idx / lex_stride_per_axis[axis]) % num_cp_on_axis;
         const int node_vdof =
            nodes_fe_space->DofToVDof(geom_lex_to_global_ptr[lex_idx], axis);
         const real_t deviation =
            std::abs(node_coords_ptr[node_vdof] -
                     ref_1d_coords[cp_idx_on_axis]);
         MFEM_VERIFY(deviation <= separability_tol,
                     "NURBS geometry is not an axis-aligned separable "
                     "tensor-product patch.");
      }
   }
}

// Assemble symmetric 1D unscaled mass and stiffness matrices along target_axis
// directly from the FE space and ElementTransformation along that axis slice.
void Assemble1DAxisMatrices(Mesh &mesh,
                            const FiniteElementSpace &fe_space,
                            const TensorGridLayout &grid_layout,
                            const int target_axis,
                            DenseMatrix &mass_1d_out,
                            DenseMatrix &stiffness_1d_out)
{
   const int num_axes = grid_layout.num_axes;
   const int num_global_1d_dofs = grid_layout.global_dofs_per_axis[target_axis];
   const int poly_degree = grid_layout.poly_degree_per_axis[target_axis];
   const int num_local_1d_dofs = poly_degree + 1;

   mass_1d_out.SetSize(num_global_1d_dofs, num_global_1d_dofs);
   stiffness_1d_out.SetSize(num_global_1d_dofs, num_global_1d_dofs);
   mass_1d_out = real_t(0);
   stiffness_1d_out = real_t(0);

   int local_axis_stride = 1;
   int total_local_dofs = 1;
   for (int axis = 0; axis < num_axes; ++axis)
   {
      const int num_local_on_axis = grid_layout.poly_degree_per_axis[axis] + 1;
      if (axis < target_axis)
      {
         local_axis_stride *= num_local_on_axis;
      }
      total_local_dofs *= num_local_on_axis;
   }

   Vector elem_shape_vals(total_local_dofs);
   DenseMatrix elem_shape_grads(total_local_dofs, num_axes);
   Array<real_t> basis_1d_vals(num_local_1d_dofs);
   Array<real_t> basis_1d_derivs(num_local_1d_dofs);
   Array<real_t> jacobian_diag_at_qpts;

   const real_t base_tol = BaseTolerance();
   const Array<int> &slice_elem_ids =
      grid_layout.axis_slice_elements[target_axis];
   for (int slice_pos = 0; slice_pos < slice_elem_ids.Size(); ++slice_pos)
   {
      const int elem_id = slice_elem_ids[slice_pos];
      MFEM_VERIFY(elem_id >= 0, "Missing element in 1D tensor-product slice.");
      // Pre-evaluate ElementTransformation Jacobians before calling
      // fe_space.GetFE(elem_id) so shared NURBSFECollection caches cannot
      // mutate elem_trans.
      ElementTransformation *elem_trans =
         mesh.GetElementTransformation(elem_id);
      MFEM_VERIFY(elem_trans != nullptr, "Invalid ElementTransformation.");

      // Conservative 1D quadrature order: exact for mass and accurate for the
      // rational 1 / J(d, d) stiffness integrand on non-affine NURBS patches.
      const int quad_order =
         2 * poly_degree + std::max(0, elem_trans->OrderW()) + 2;
      const IntegrationRule &quad_rule_1d =
         IntRules.Get(Geometry::SEGMENT, quad_order);
      const int num_quad_pts = quad_rule_1d.GetNPoints();
      jacobian_diag_at_qpts.SetSize(num_quad_pts);

      for (int qpt_idx = 0; qpt_idx < num_quad_pts; ++qpt_idx)
      {
         const IntegrationPoint slice_ref_pt =
            MakeAxisSlicePoint(target_axis, quad_rule_1d.IntPoint(qpt_idx).x);
         elem_trans->SetIntPoint(&slice_ref_pt);
         const DenseMatrix &jacobian = elem_trans->Jacobian();
         for (int row = 0; row < num_axes; ++row)
         {
            MFEM_VERIFY(jacobian(row, row) > real_t(0),
                        "Non-positive diagonal Jacobian in Kronecker "
                        "assembly.");
         }
         const real_t geom_order_scale =
            static_cast<real_t>(std::max(1, elem_trans->Order()));
         for (int row = 0; row < num_axes; ++row)
         {
            // J(r, c) = sum_a x_{a,r} dN_a/dxi_c cancels O(coord_scale[r])
            // values weighted by O(p_geom) reference derivatives, so roundoff
            // does not shrink with element size J(r, r).
            const real_t off_diag_tol =
               base_tol * std::max(jacobian(row, row),
                                   grid_layout.axis_coord_scale[row] *
                                   geom_order_scale);
            for (int col = 0; col < num_axes; ++col)
            {
               if (row != col)
               {
                  MFEM_VERIFY(std::abs(jacobian(row, col)) <= off_diag_tol,
                              "Non-diagonal Jacobian detected in Kronecker "
                              "assembly.");
               }
            }
         }
         jacobian_diag_at_qpts[qpt_idx] = jacobian(target_axis, target_axis);
      }

      const FiniteElement *elem_fe = fe_space.GetFE(elem_id);
      MFEM_VERIFY(elem_fe != nullptr, "Invalid FiniteElement.");

      const int *local_lex_to_fe_dof = nullptr;
      if (!grid_layout.is_nurbs_space)
      {
         const auto *tensor_fe =
            dynamic_cast<const TensorBasisElement *>(elem_fe);
         MFEM_VERIFY(tensor_fe != nullptr,
                     "H1 element is not a TensorBasisElement.");
         const Array<int> &fe_dof_map = tensor_fe->GetDofMap();
         if (fe_dof_map.Size() > 0)
         {
            MFEM_VERIFY(fe_dof_map.Size() == total_local_dofs,
                        "TensorBasisElement DOF map size mismatch.");
            local_lex_to_fe_dof = fe_dof_map.HostRead();
         }
      }

      const int global_1d_dof_offset =
         grid_layout.elem_starting_1d_dof(elem_id, target_axis);

      for (int qpt_idx = 0; qpt_idx < num_quad_pts; ++qpt_idx)
      {
         const IntegrationPoint &quad_pt_1d = quad_rule_1d.IntPoint(qpt_idx);
         const IntegrationPoint slice_ref_pt =
            MakeAxisSlicePoint(target_axis, quad_pt_1d.x);

         elem_fe->CalcShape(slice_ref_pt, elem_shape_vals);
         elem_fe->CalcDShape(slice_ref_pt, elem_shape_grads);

         basis_1d_vals = real_t(0);
         basis_1d_derivs = real_t(0);
         // Collapse orthogonal axes by partition of unity.
         real_t shape_sum = real_t(0);
         real_t shape_abs_sum = real_t(0);
         for (int local_lex_idx = 0;
              local_lex_idx < total_local_dofs;
              ++local_lex_idx)
         {
            const int local_1d_idx =
               (local_lex_idx / local_axis_stride) % num_local_1d_dofs;
            const int local_fe_idx = (local_lex_to_fe_dof != nullptr)
                                     ? local_lex_to_fe_dof[local_lex_idx]
                                     : local_lex_idx;
            const real_t shape_val = elem_shape_vals(local_fe_idx);
            basis_1d_vals[local_1d_idx] += shape_val;
            basis_1d_derivs[local_1d_idx] +=
               elem_shape_grads(local_fe_idx, target_axis);
            shape_sum += shape_val;
            shape_abs_sum += std::abs(shape_val);
         }
         const real_t partition_of_unity_tol =
            base_tol * std::max(real_t(1), shape_abs_sum);
         MFEM_VERIFY(std::abs(shape_sum - real_t(1)) <= partition_of_unity_tol,
                     "1D Kronecker extraction requires partition-of-unity "
                     "tensor-product basis functions.");

         const real_t jacobian_axis_scale = jacobian_diag_at_qpts[qpt_idx];
         const real_t mass_quad_weight =
            quad_pt_1d.weight * jacobian_axis_scale;
         const real_t stiff_quad_weight =
            quad_pt_1d.weight / jacobian_axis_scale;
         for (int row_local = 0; row_local < num_local_1d_dofs; ++row_local)
         {
            const int row_global = global_1d_dof_offset + row_local;
            const real_t weighted_basis_row =
               mass_quad_weight * basis_1d_vals[row_local];
            const real_t weighted_deriv_row =
               stiff_quad_weight * basis_1d_derivs[row_local];
            for (int col_local = row_local;
                 col_local < num_local_1d_dofs;
                 ++col_local)
            {
               const int col_global = global_1d_dof_offset + col_local;
               mass_1d_out(row_global, col_global) +=
                  weighted_basis_row * basis_1d_vals[col_local];
               stiffness_1d_out(row_global, col_global) +=
                  weighted_deriv_row * basis_1d_derivs[col_local];
            }
         }
      }
   }

   // Mirror upper triangle for exact bit-for-bit symmetry.
   for (int row = 0; row < num_global_1d_dofs; ++row)
   {
      for (int col = row + 1; col < num_global_1d_dofs; ++col)
      {
         mass_1d_out(col, row) = mass_1d_out(row, col);
         stiffness_1d_out(col, row) = stiffness_1d_out(row, col);
      }
   }
}

} // namespace

KroneckerBilinearFormExtension::KroneckerBilinearFormExtension(
   BilinearForm *bilinear_form)
   : BilinearFormExtension(ValidateBilinearForm(bilinear_form))
{
}

void KroneckerBilinearFormExtension::Assemble()
{
   // Reset all state first so factor pointers never dangle and partial state
   // never persists if re-assembly fails partway through.
   Update();

   FiniteElementSpace *fe_space = a->FESpace();
   MFEM_VERIFY(fe_space != nullptr && fe_space->GetMesh() != nullptr,
               "FiniteElementSpace and Mesh must be non-null.");
   MFEM_VERIFY(fe_space->GetVDim() == 1,
               "KroneckerBilinearFormExtension supports scalar spaces "
               "(vdim == 1) only.");
   MFEM_VERIFY(!fe_space->Nonconforming(),
               "KroneckerBilinearFormExtension requires conforming spaces.");
#ifdef MFEM_USE_MPI
   MFEM_VERIFY(dynamic_cast<const ParFiniteElementSpace *>(fe_space) == nullptr,
               "Parallel FE spaces are not supported in Kronecker assembly.");
#endif
   MFEM_VERIFY(fe_space->GetProlongationMatrix() == nullptr &&
               fe_space->GetConformingProlongation() == nullptr &&
               fe_space->GetConformingRestriction() == nullptr,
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

   const Array<BilinearFormIntegrator *> *domain_integrators = a->GetDBFI();
   const Array<Array<int> *> *domain_markers = a->GetDBFI_Marker();
   MFEM_VERIFY(domain_integrators->Size() > 0,
               "KroneckerBilinearFormExtension requires at least one "
               "DiffusionIntegrator or MassIntegrator.");

   diff_coeff = real_t(0);
   mass_coeff = real_t(0);
   for (int integ_idx = 0; integ_idx < domain_integrators->Size(); ++integ_idx)
   {
      MFEM_VERIFY((*domain_markers)[integ_idx] == nullptr,
                  "Subdomain markers are not supported in Kronecker assembly.");
      const BilinearFormIntegrator *integrator =
         (*domain_integrators)[integ_idx];
      MFEM_VERIFY(integrator != nullptr &&
                  integrator->GetIntRule() == nullptr &&
                  !integrator->HasNURBSPatchIntRule(),
                  "Custom integration rules are not supported in Kronecker "
                  "assembly.");

      // Require exact dynamic type so derived integrators (e.g.,
      // BoundaryMassIntegrator or custom overrides) are rejected.
      if (typeid(*integrator) == typeid(DiffusionIntegrator))
      {
         const auto *diff_integrator =
            static_cast<const DiffusionIntegrator *>(integrator);
         const CoefficientBase *coeff_base =
            diff_integrator->GetCoefficientBase();
         if (coeff_base == nullptr)
         {
            diff_coeff += real_t(1);
         }
         else
         {
            const auto *const_coeff =
               dynamic_cast<const ConstantCoefficient *>(coeff_base);
            MFEM_VERIFY(const_coeff != nullptr &&
                        typeid(*coeff_base) == typeid(ConstantCoefficient),
                        "KroneckerBilinearFormExtension requires a constant "
                        "scalar coefficient in DiffusionIntegrator.");
            diff_coeff += const_coeff->constant;
         }
      }
      else if (typeid(*integrator) == typeid(MassIntegrator))
      {
         const auto *mass_integrator =
            static_cast<const MassIntegrator *>(integrator);
         const Coefficient *mass_q = mass_integrator->GetCoefficient();
         if (mass_q == nullptr)
         {
            mass_coeff += real_t(1);
         }
         else
         {
            const auto *const_coeff =
               dynamic_cast<const ConstantCoefficient *>(mass_q);
            MFEM_VERIFY(const_coeff != nullptr &&
                        typeid(*mass_q) == typeid(ConstantCoefficient),
                        "KroneckerBilinearFormExtension requires a constant "
                        "scalar coefficient in MassIntegrator.");
            mass_coeff += const_coeff->constant;
         }
      }
      else
      {
         MFEM_ABORT("KroneckerBilinearFormExtension supports "
                    "DiffusionIntegrator and MassIntegrator only.");
      }
   }

   Mesh &mesh = *fe_space->GetMesh();
   dim = mesh.Dimension();
   height = fe_space->GetVSize();
   width = height;

   TensorGridLayout grid_layout;
   if (dynamic_cast<const NURBSFECollection *>(fe_space->FEColl()) != nullptr)
   {
      MFEM_VERIFY(fe_space->GetNURBSext() != nullptr,
                  "NURBSFECollection space has null NURBSExtension.");
      ValidateSeparableNURBSGeometry(mesh, grid_layout.axis_coord_scale);
      ExtractSinglePatchNURBSTensorLayout(
         mesh, *fe_space, *fe_space->GetNURBSext(), grid_layout);
   }
   else if (const auto *h1_fe_coll =
               dynamic_cast<const H1_FECollection *>(fe_space->FEColl()))
   {
      MFEM_VERIFY(!fe_space->IsVariableOrder(),
                  "Variable-order H1 spaces are not supported in Kronecker "
                  "assembly.");
      ExtractH1TensorLayout(mesh, h1_fe_coll->GetOrder(), grid_layout);
   }
   else
   {
      MFEM_ABORT("KroneckerBilinearFormExtension supports H1_FECollection "
                 "and single-patch NURBSFECollection only.");
   }

   BuildLexToGlobalDofMap(mesh, *fe_space, grid_layout, lex_to_mfem);
   identity_perm = VerifyBijectionAndCheckIdentity(lex_to_mfem, height);

   // Assemble symmetric unscaled 1D mass and stiffness matrices per axis.
   M_1d.resize(static_cast<std::size_t>(dim));
   K_1d.resize(static_cast<std::size_t>(dim));
   for (int axis = 0; axis < dim; ++axis)
   {
      Assemble1DAxisMatrices(mesh, *fe_space, grid_layout, axis,
                             M_1d[static_cast<std::size_t>(axis)],
                             K_1d[static_cast<std::size_t>(axis)]);
   }

   // Build Kronecker terms (axis dim-1 outermost, axis 0 innermost).
   // M_1d, K_1d, and K0_shifted are not resized after this point so factor
   // pointers remain valid for the lifetime of kron_ops.
   if (diff_coeff != real_t(0))
   {
      const bool fold_mass_into_axis0 = (mass_coeff != real_t(0));
      if (fold_mass_into_axis0)
      {
         K0_shifted.SetSize(K_1d[0].Height(), K_1d[0].Width());
         Add(diff_coeff, K_1d[0], mass_coeff, M_1d[0], K0_shifted);
         outer_scale = real_t(1);
         other_term_scale = diff_coeff;
      }
      else
      {
         K0_shifted.Clear();
         outer_scale = diff_coeff;
         other_term_scale = real_t(1);
      }

      kron_ops.reserve(static_cast<std::size_t>(dim));
      for (int stiffness_axis = 0; stiffness_axis < dim; ++stiffness_axis)
      {
         Array<KroneckerProductOperator::Factor> kron_factors(dim);
         for (int factor_pos = 0; factor_pos < dim; ++factor_pos)
         {
            const int axis = dim - 1 - factor_pos;
            const DenseMatrix *factor_mat = nullptr;
            if (axis == stiffness_axis)
            {
               factor_mat = (stiffness_axis == 0 && fold_mass_into_axis0)
                            ? &K0_shifted
                            : &K_1d[static_cast<std::size_t>(axis)];
            }
            else
            {
               factor_mat = &M_1d[static_cast<std::size_t>(axis)];
            }
            kron_factors[factor_pos] =
               KroneckerProductOperator::Factor(factor_mat);
         }
         kron_ops.emplace_back(kron_factors);
      }
   }
   else if (mass_coeff != real_t(0))
   {
      K0_shifted.Clear();
      outer_scale = mass_coeff;
      other_term_scale = real_t(0);
      Array<KroneckerProductOperator::Factor> kron_factors(dim);
      for (int factor_pos = 0; factor_pos < dim; ++factor_pos)
      {
         const int axis = dim - 1 - factor_pos;
         const DenseMatrix *factor_mat = &M_1d[static_cast<std::size_t>(axis)];
         kron_factors[factor_pos] =
            KroneckerProductOperator::Factor(factor_mat);
      }
      kron_ops.emplace_back(kron_factors);
   }
   else
   {
      K0_shifted.Clear();
      outer_scale = real_t(0);
      other_term_scale = real_t(0);
   }

#ifndef MFEM_THREAD_SAFE
   const std::size_t num_total_dofs = static_cast<std::size_t>(height);
   if (kron_ops.empty())
   {
      x_lex_buf.clear();
      y_lex_buf.clear();
   }
   else
   {
      if (!identity_perm)
      {
         x_lex_buf.resize(num_total_dofs);
      }
      else
      {
         x_lex_buf.clear();
      }
      y_lex_buf.resize(num_total_dofs);
   }
#endif

   assembled = true;
}

void KroneckerBilinearFormExtension::AssembleDiagonal(Vector &diag_out) const
{
   MFEM_VERIFY(assembled,
               "KroneckerBilinearFormExtension::Assemble() must be called "
               "before AssembleDiagonal().");
   MFEM_VERIFY(diag_out.Size() == height, "Diagonal vector size mismatch.");
   MFEM_ASSERT(dim >= 1 && dim <= 3 && height > 0,
               "Invalid assembled Kronecker state.");

   if (diff_coeff == real_t(0) && mass_coeff == real_t(0))
   {
      diag_out = real_t(0);
      return;
   }

   // Pre-extract 1D diagonals into host-only scratch outside MemoryManager.
   std::vector<real_t> mass_1d_diag[3];
   std::vector<real_t> stiff_1d_diag[3];
   int dofs_per_axis[3] = {1, 1, 1};
   for (int axis = 0; axis < dim; ++axis)
   {
      const std::size_t axis_sz = static_cast<std::size_t>(axis);
      const int num_dofs_on_axis = M_1d[axis_sz].Height();
      dofs_per_axis[axis] = num_dofs_on_axis;
      mass_1d_diag[axis].resize(static_cast<std::size_t>(num_dofs_on_axis));
      stiff_1d_diag[axis].resize(static_cast<std::size_t>(num_dofs_on_axis));
      for (int dof_1d = 0; dof_1d < num_dofs_on_axis; ++dof_1d)
      {
         mass_1d_diag[axis][static_cast<std::size_t>(dof_1d)] =
            M_1d[axis_sz](dof_1d, dof_1d);
         stiff_1d_diag[axis][static_cast<std::size_t>(dof_1d)] =
            K_1d[axis_sz](dof_1d, dof_1d);
      }
   }

   real_t *diag_out_ptr = diag_out.HostWrite();
   const int *lex_to_global_ptr = lex_to_mfem.HostRead();
   int global_lex_idx = 0;
   for (int coord_z = 0; coord_z < dofs_per_axis[2]; ++coord_z)
   {
      for (int coord_y = 0; coord_y < dofs_per_axis[1]; ++coord_y)
      {
         for (int coord_x = 0;
              coord_x < dofs_per_axis[0];
              ++coord_x, ++global_lex_idx)
         {
            const std::size_t axis_coords[3] =
            {
               static_cast<std::size_t>(coord_x),
               static_cast<std::size_t>(coord_y),
               static_cast<std::size_t>(coord_z)
            };

            real_t diag_entry = real_t(0);
            if (diff_coeff != real_t(0))
            {
               real_t diff_diag_sum = real_t(0);
               for (int stiffness_axis = 0;
                    stiffness_axis < dim;
                    ++stiffness_axis)
               {
                  real_t term_prod = real_t(1);
                  for (int axis = 0; axis < dim; ++axis)
                  {
                     term_prod *= (axis == stiffness_axis)
                                  ? stiff_1d_diag[axis][axis_coords[axis]]
                                  : mass_1d_diag[axis][axis_coords[axis]];
                  }
                  diff_diag_sum += term_prod;
               }
               diag_entry += diff_coeff * diff_diag_sum;
            }
            if (mass_coeff != real_t(0))
            {
               real_t mass_diag_prod = real_t(1);
               for (int axis = 0; axis < dim; ++axis)
               {
                  mass_diag_prod *= mass_1d_diag[axis][axis_coords[axis]];
               }
               diag_entry += mass_coeff * mass_diag_prod;
            }
            diag_out_ptr[lex_to_global_ptr[global_lex_idx]] = diag_entry;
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
   Operator::DiagonalPolicy diag_policy = a->GetDiagonalPolicy();
   if (diag_policy == Operator::DIAG_KEEP)
   {
      diag_policy = Operator::DIAG_ONE;
   }
   MFEM_VERIFY(diag_policy == Operator::DIAG_ONE ||
               diag_policy == Operator::DIAG_ZERO,
               "KroneckerBilinearFormExtension::FormSystemMatrix() supports "
               "DiagonalPolicy::DIAG_KEEP, DIAG_ONE, and DIAG_ZERO only.");
   if (ess_tdof_list.Size() > 0)
   {
      ConstrainedOperator *constrained_op = nullptr;
      Operator::FormConstrainedSystemOperator(ess_tdof_list, constrained_op);
      constrained_op->SetDiagonalPolicy(diag_policy);
      A.Reset(constrained_op, true);
   }
   else
   {
      Operator *system_op = nullptr;
      Operator::FormSystemOperator(ess_tdof_list, system_op);
      A.Reset(system_op, system_op != this);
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
   const Operator::DiagonalPolicy diag_policy = a->GetDiagonalPolicy();
   MFEM_VERIFY(diag_policy == Operator::DIAG_KEEP ||
               diag_policy == Operator::DIAG_ONE,
               "KroneckerBilinearFormExtension::FormLinearSystem() supports "
               "DiagonalPolicy::DIAG_KEEP and DIAG_ONE only.");
   Operator *system_op = nullptr;
   Operator::FormLinearSystem(ess_tdof_list, x, b, system_op,
                              X, B, copy_interior);
   A.Reset(system_op, system_op != this);
}

void KroneckerBilinearFormExtension::MultImpl(const Vector &x,
                                              Vector &y,
                                              bool use_transpose,
                                              bool accumulate_into_y,
                                              real_t caller_scale) const
{
   MFEM_VERIFY(assembled,
               "KroneckerBilinearFormExtension::Assemble() must be called "
               "before Mult().");
   MFEM_VERIFY(x.Size() == width && y.Size() == height,
               "Vector size mismatch in KroneckerBilinearFormExtension.");
   MFEM_ASSERT(height > 0, "Invalid assembled Kronecker height.");

   const real_t combined_output_scale = caller_scale * outer_scale;
   if (kron_ops.empty() || combined_output_scale == real_t(0))
   {
      if (!accumulate_into_y)
      {
         y = real_t(0);
      }
      return;
   }

   const std::size_t num_total_dofs = static_cast<std::size_t>(height);
   real_t *x_lex_raw_ptr = nullptr;
   real_t *y_lex_raw_ptr = nullptr;
#ifdef MFEM_THREAD_SAFE
   std::unique_ptr<real_t[]> x_lex_thread_buf(
      identity_perm ? nullptr : new real_t[num_total_dofs]);
   std::unique_ptr<real_t[]> y_lex_thread_buf(new real_t[num_total_dofs]);
   x_lex_raw_ptr = x_lex_thread_buf.get();
   y_lex_raw_ptr = y_lex_thread_buf.get();
#else
   if (!identity_perm)
   {
      if (x_lex_buf.size() != num_total_dofs)
      {
         x_lex_buf.resize(num_total_dofs);
      }
      x_lex_raw_ptr = x_lex_buf.data();
   }
   if (y_lex_buf.size() != num_total_dofs)
   {
      y_lex_buf.resize(num_total_dofs);
   }
   y_lex_raw_ptr = y_lex_buf.data();
#endif

   // Always synchronize x to host before entering host Kronecker kernels,
   // including the identity-permutation path.
   const real_t *x_ptr = x.HostRead();
   Vector x_lex_view;
   const Vector *kron_input_vec = &x;
   const int *lex_to_global_ptr = nullptr;
   if (!identity_perm)
   {
      lex_to_global_ptr = lex_to_mfem.HostRead();
      for (int lex_idx = 0; lex_idx < height; ++lex_idx)
      {
         x_lex_raw_ptr[lex_idx] = x_ptr[lex_to_global_ptr[lex_idx]];
      }
      x_lex_view.SetDataAndSize(x_lex_raw_ptr, height);
      kron_input_vec = &x_lex_view;
   }

   // Accumulate all terms into y_lex_raw_ptr before touching y so x and y may
   // freely alias or overlap without relying on KroneckerProductOperator
   // scratch behavior.
   Vector y_lex_view(y_lex_raw_ptr, height);
   if (use_transpose)
   {
      kron_ops[0].MultTranspose(*kron_input_vec, y_lex_view);
      for (std::size_t term_idx = 1; term_idx < kron_ops.size(); ++term_idx)
      {
         kron_ops[term_idx].AddMultTranspose(
            *kron_input_vec, y_lex_view, other_term_scale);
      }
   }
   else
   {
      kron_ops[0].Mult(*kron_input_vec, y_lex_view);
      for (std::size_t term_idx = 1; term_idx < kron_ops.size(); ++term_idx)
      {
         kron_ops[term_idx].AddMult(
            *kron_input_vec, y_lex_view, other_term_scale);
      }
   }

   const real_t *y_lex_ptr = y_lex_view.HostRead();
   if (identity_perm)
   {
      if (accumulate_into_y)
      {
         real_t *y_ptr = y.HostReadWrite();
         for (int dof_idx = 0; dof_idx < height; ++dof_idx)
         {
            y_ptr[dof_idx] += combined_output_scale * y_lex_ptr[dof_idx];
         }
      }
      else if (combined_output_scale == real_t(1))
      {
         std::copy_n(y_lex_ptr, height, y.HostWrite());
      }
      else
      {
         real_t *y_ptr = y.HostWrite();
         for (int dof_idx = 0; dof_idx < height; ++dof_idx)
         {
            y_ptr[dof_idx] = combined_output_scale * y_lex_ptr[dof_idx];
         }
      }
   }
   else if (accumulate_into_y)
   {
      real_t *y_ptr = y.HostReadWrite();
      for (int lex_idx = 0; lex_idx < height; ++lex_idx)
      {
         y_ptr[lex_to_global_ptr[lex_idx]] +=
            combined_output_scale * y_lex_ptr[lex_idx];
      }
   }
   else
   {
      real_t *y_ptr = y.HostWrite();
      for (int lex_idx = 0; lex_idx < height; ++lex_idx)
      {
         y_ptr[lex_to_global_ptr[lex_idx]] =
            combined_output_scale * y_lex_ptr[lex_idx];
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

void KroneckerBilinearFormExtension::AddMult(const Vector &x,
                                             Vector &y,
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
   K0_shifted.Clear();
   lex_to_mfem.DeleteAll();
#ifndef MFEM_THREAD_SAFE
   x_lex_buf.clear();
   y_lex_buf.clear();
#endif
}

const DenseMatrix &KroneckerBilinearFormExtension::GetMass1D(int axis) const
{
   MFEM_VERIFY(assembled && axis >= 0 && axis < dim,
               "Invalid axis index or unassembled Kronecker extension.");
   return M_1d[static_cast<std::size_t>(axis)];
}

const DenseMatrix &KroneckerBilinearFormExtension::GetStiffness1D(
   int axis) const
{
   MFEM_VERIFY(assembled && axis >= 0 && axis < dim,
               "Invalid axis index or unassembled Kronecker extension.");
   return K_1d[static_cast<std::size_t>(axis)];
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

} // namespace mfem
