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

#ifndef MFEM_NURBS_SUBMESH
#define MFEM_NURBS_SUBMESH

#include "../../config/config.hpp"
#include "submesh.hpp"
#ifdef MFEM_USE_MPI
#include "../pmesh.hpp"
#endif

namespace mfem
{

class GridFunction;
class FiniteElementSpace;
#ifdef MFEM_USE_MPI
class ParGridFunction;
#endif

/** @brief A NURBS mesh made of whole patches, or whole boundary patches, of a
    parent NURBS mesh.

    Unlike SubMesh, which turns a NURBS parent into a mesh with (non-NURBS)
    high-order nodes, this class creates a NURBS mesh: its patches are copies
    of the parent patches (From::Domain) or of the parent boundary patches,
    i.e. patch faces (From::Boundary), with the same knot vectors, control
    points and weights. A NURBS space on the submesh then has exactly the
    traces of the basis functions of the parent space on the selected
    boundary, and NURBS GridFunctions can be transferred by copying DOFs, see
    Transfer().

    The selection is by attribute, as in SubMesh, and must consist of whole
    patches, or whole boundary patches: all elements (boundary elements) of a
    selected patch (boundary patch) must have a selected attribute, and all
    other elements (boundary elements) must not. This holds when the
    attributes are those of the patch topology, as when the mesh is read from
    a NURBS mesh file. Other selections are rejected with an error. Only
    conforming patch topologies in 2D and 3D are supported.

    Each patch of the submesh has the parent patch (or the parent boundary
    element of the patch topology) as its patch topology element, with the
    same vertex order, so its parametric directions are the local directions
    of that element. Element attributes are the parent (boundary) attributes.
    Boundary attributes of a domain submesh are those of the parent boundary
    patches, and max(parent boundary attributes) + 1 on interfaces with
    unselected patches. A boundary submesh has boundary attribute 1.

    A separate class, rather than a NURBS branch in SubMesh, is used because
    SubMesh is built element by element from the parent elements, and
    SubMesh::Transfer() and TransferMap work element by element with local
    DOFs, while a NURBS mesh and its spaces are defined patch-wise with global
    DOF numberings created by NURBSExtension. SubMesh with a NURBS parent is
    unchanged.

    Combined with Mesh::GetLinearNURBSMesh() and NURBSGridTransfer, this gives
    the projection of a high-order NURBS field on a part of the boundary onto
    a linear NURBS space, see miniapps/nurbs/nurbs_bdr_proj.cpp and
    nurbs_bdr_projp.cpp. */
class NURBSSubMesh : public Mesh
{
public:
   using From = SubMesh::From;

protected:
   const Mesh *parent_;
   From from_;
   Array<int> attributes_;
   /// Parent patch (Domain) or parent boundary patch (Boundary) of each patch.
   Array<int> parent_patch_ids_;

   friend class ParNURBSSubMesh;

   /// Build the NURBS mesh, collective for a ParMesh parent.
   NURBSSubMesh(const Mesh &parent, From from, const Array<int> &attributes);

public:
   NURBSSubMesh(NURBSSubMesh &&) = default;
   NURBSSubMesh &operator=(NURBSSubMesh &&) = delete;

   /** @brief Create a NURBS submesh from the patches of the NURBS mesh
       @a parent with the domain attributes @a domain_attributes. For a ParMesh
       @a parent, the global (serial) submesh is created on every rank
       (collective); see ParNURBSSubMesh for a parallel submesh. */
   static NURBSSubMesh CreateFromDomain(const Mesh &parent,
                                        const Array<int> &domain_attributes);

   /** @brief Create a NURBS submesh of dimension parent.Dimension() - 1 from
       the boundary patches of the NURBS mesh @a parent with the boundary
       attributes @a boundary_attributes. For a ParMesh @a parent, the global
       (serial) submesh is created on every rank (collective). */
   static NURBSSubMesh CreateFromBoundary(const Mesh &parent,
                                          const Array<int> &boundary_attributes);

   /// Return the parent mesh.
   const Mesh *GetParent() const { return parent_; }

   /// Return whether the submesh was created from domain or boundary patches.
   From GetFrom() const { return from_; }

   /// Return the attributes used to create the submesh.
   const Array<int> &GetAttributes() const { return attributes_; }

   /** @brief Return the parent patch (From::Domain) or parent boundary patch
       (From::Boundary) of each patch of the submesh. */
   const Array<int> &GetParentPatchIDMap() const { return parent_patch_ids_; }

   /** @brief Return in @a sub_to_parent the parent global DOF of each global
       DOF of the NURBS space with extension @a sub_ext on a submesh created
       from @a from patches @a parent_patch_ids of the parent NURBS space with
       extension @a parent_ext.

       The two spaces must match: the patch knot vectors of @a sub_ext must
       be those of the corresponding parent (boundary) patches, as for spaces
       of the same order created from the meshes in the same way. This is
       verified. */
   static void GetDofMap(const NURBSExtension &parent_ext,
                         const NURBSExtension &sub_ext, From from,
                         const Array<int> &parent_patch_ids,
                         Array<int> &sub_to_parent);

   /** @brief Transfer the NURBS GridFunction @a src to @a dst, where one is
       defined on a NURBSSubMesh (or ParNURBSSubMesh) and the other on its
       parent.

       From parent to submesh this is the restriction (trace) of @a src to
       the submesh. From submesh to parent, the values of the parent DOFs
       that belong to the submesh are set, and the others are unchanged. The
       two spaces must match, see GetDofMap(): same vdim, and the same knot
       vectors and weights on the submesh. If both are ParGridFunction%s, the
       transfer is parallel (collective). */
   static void Transfer(const GridFunction &src, GridFunction &dst);
};

#ifdef MFEM_USE_MPI

/** @brief A parallel NURBS submesh: a partitioning of the NURBSSubMesh of a
    parallel NURBS mesh.

    The global (serial) NURBSSubMesh is created on every rank from the global
    patch data of the parent (gathered on all ranks) and is then partitioned,
    by default with METIS, or with a given partitioning. A copy of the serial
    submesh is kept, see GetSerialMesh(), e.g. to create a linear NURBS mesh
    with Mesh::GetLinearNURBSMesh(). The partitioning of the submesh is
    independent of the partitioning of the parent. */
class ParNURBSSubMesh : public ParMesh
{
public:
   using From = SubMesh::From;

protected:
   const ParMesh *parent_;
   From from_;
   Array<int> attributes_;
   Array<int> parent_patch_ids_;
   Array<int> partitioning_;
   std::unique_ptr<Mesh> serial_;

public:
   /** @brief Create a parallel NURBS submesh of @a parent, see NURBSSubMesh.
       If @a partitioning is not null, it gives the rank of each element of
       the serial submesh. */
   ParNURBSSubMesh(const ParMesh &parent, From from,
                   const Array<int> &attributes,
                   const int *partitioning = nullptr);

   ParNURBSSubMesh(ParNURBSSubMesh &&) = default;

   /// Create a parallel NURBS submesh from domain attributes.
   static ParNURBSSubMesh CreateFromDomain(const ParMesh &parent,
                                           const Array<int> &domain_attributes);

   /// Create a parallel NURBS submesh from boundary attributes.
   static ParNURBSSubMesh CreateFromBoundary(
      const ParMesh &parent, const Array<int> &boundary_attributes);

   /// Return the parent mesh.
   const ParMesh *GetParent() const { return parent_; }

   /// Return whether the submesh was created from domain or boundary patches.
   From GetFrom() const { return from_; }

   /// See NURBSSubMesh::GetParentPatchIDMap().
   const Array<int> &GetParentPatchIDMap() const { return parent_patch_ids_; }

   /// Return the rank of each element of the serial submesh.
   const Array<int> &GetPartitioning() const { return partitioning_; }

   /// Return the global (serial) submesh, a NURBSSubMesh.
   const Mesh &GetSerialMesh() const { return *serial_; }

   /// Same as NURBSSubMesh::Transfer() (which handles ParGridFunction%s).
   static void Transfer(const ParGridFunction &src, ParGridFunction &dst);
};

#endif // MFEM_USE_MPI

} // namespace mfem

#endif
