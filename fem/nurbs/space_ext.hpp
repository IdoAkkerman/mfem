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

#ifndef MFEM_NURBS_NEW_SPACE_EXT
#define MFEM_NURBS_NEW_SPACE_EXT

#include "../../config/config.hpp"
#include "../../general/table.hpp"
#include "../../linalg/operator.hpp"
#include "../../mesh/nurbs/mesh_ext.hpp"
#include "../../mesh/nurbs/spec.hpp"
#include "../../mesh/nurbs/patch.hpp"
#include "elements.hpp"

#include <map>
#include <array>
#include <memory>
#include <vector>

namespace mfem
{

namespace nurbs
{

/** @brief Meaning of the DOFs of a rational space (DESIGN.md, "Rational
    weights"). The one switch for the default; only Homogeneous is
    implemented. */
enum class RationalDofs
{
   Homogeneous, ///< d: u = sum d_i N_i / W (default)
   Classic      ///< c: u = sum c_i N_i w_i / W (not implemented)
};

/// The default DOFs of the new core.
constexpr RationalDofs default_rational_dofs = RationalDofs::Homogeneous;

/** @brief The space extension of the new NURBS core (H1 in this version).

    Owns the facts of a NURBS space: the degree and the multiplicity of every
    breakpoint per knot class (SpaceSpec), and whether the space is rational
    (map type RATIONAL_VALUE, u = u_hat / W). Everything else is derived:
    the patches (knot vectors in the patch directions), the global DOF
    numbering (vertex, edge, face and interior DOFs of the patch topology,
    with orientations from vertex numbers), the element and boundary element
    DOF tables, the table element -> type, and the thin elements, created
    on demand per (group u, group v, group w) triple.

    The breakpoints are read from the MeshExtension when the space is built;
    the space keeps its own class knot vectors, so that after the mesh is
    refined the old space can still describe itself (for the transfer). */
class SpaceExtension
{
public:
   /** @brief Build the space with the facts @a spec on the mesh extension
       @a mext (referenced, must outlive this object). */
   SpaceExtension(const MeshExtension &mext, const SpaceSpec &spec,
                  bool rational);

   /** @brief The geometry-respecting spec of degree @a p (DESIGN.md table):
       end knots p + 1, coarse interior knots m + (p - q) with m and q from
       @a geometry, inserted knots 1. For p < q the coarse multiplicity is
       max(1, m - (q - p)) (the geometry's continuity where possible). */
   static SpaceSpec GeometryRespectingSpec(const MeshExtension &mext,
                                           const SpaceSpec &geometry, int p);

   /** @brief The maximally smooth spec of degree @a p: end knots p + 1,
       coarse interior knots keep the geometry's multiplicity (capped at
       p + 1), inserted knots 1. This is the old core's space for an order
       different from the mesh order. */
   static SpaceSpec MaxSmoothSpec(const MeshExtension &mext,
                                  const SpaceSpec &geometry, int p);

   /** @brief The spec of this space on the refined mesh @a mext: the same
       degree, the same multiplicity at breakpoints that already existed,
       multiplicity 1 at new breakpoints. */
   SpaceSpec RefinedSpec(const MeshExtension &mext) const;

   const MeshExtension &GetMeshExtension() const { return mext; }
   const SpaceSpec &Spec() const { return spec; }
   bool IsRational() const { return rational; }
   int Dimension() const { return mext.Dimension(); }

   /// The class knot vector of class @a c, in the class direction.
   const Knots &ClassKnots(int c) const { return class_knots[c]; }
   /// Knot vector of patch @a p in direction @a d.
   const Knots &PatchKnots(int p, int d) const
   { return patches[p]->GetKnots(d); }
   const Patch &GetPatch(int p) const { return *patches[p]; }

   int GetNDofs() const { return dof_numbering->Size(); }
   /// Patch-local tensor index (first direction fastest) -> global DOF.
   const Array<int> &PatchDofMap(int p) const
   { return dof_numbering->PatchMap(p); }
   /// Boundary-patch tensor index -> global DOF.
   const Array<int> &BdrPatchDofMap(int b) const
   { return dof_numbering->BdrPatchMap(b); }

   const Table &GetElementDofTable() const { return el_dof; }
   const Table &GetBdrElementDofTable() const { return bel_dof; }

   /// The thin element of element @a e. Loads nothing.
   const FiniteElement *GetElement(int e) const
   { return elements[el_type[e]].get(); }
   /// The thin element of boundary element @a be.
   const FiniteElement *GetBdrElement(int be) const
   { return bdr_elements[bel_type[be]].get(); }

   /// Number of distinct 1D groups, thin elements and boundary elements.
   int NumGroups() const { return groups.Size(); }
   int NumElementTypes() const { return static_cast<int>(elements.size()); }
   int NumBdrElementTypes() const
   { return static_cast<int>(bdr_elements.size()); }

   /** @brief Memory in bytes of the per-element data of the element view:
       the element -> type table, the thin elements and the groups. */
   std::size_t ElementViewMemory() const;

private:
   const MeshExtension &mext;
   SpaceSpec spec;
   bool rational;

   std::vector<Knots> class_knots;
   std::vector<std::unique_ptr<Patch>> patches;
   std::unique_ptr<EntityNumbering> dof_numbering;
   Table el_dof, bel_dof;

   GroupTable groups;
   Array<int> el_type, bel_type;
   std::vector<std::unique_ptr<FiniteElement>> elements, bdr_elements;

   void BuildPatches();
   void BuildElementTables();
   void BuildBdrElementTables();
};

/** @brief The transfer between two NURBS spaces on the same patch topology
    (DESIGN.md, "Transfer operators"): per patch, the Kronecker product of the
    1D transfers (interpolation at the target's Greville points), joined by
    the patch DOF maps. No global matrix is built.

    Exact for nested spaces (knot insertion, geometry-respecting elevation).
    Both spaces use homogeneous DOFs, so rational spaces need no scaling.
    @a vdim components with the given ordering. MultTranspose() is the exact
    transpose: every target DOF is written by one owning patch. */
class TransferOperator : public Operator
{
public:
   TransferOperator(const SpaceExtension &from, const SpaceExtension &to,
                    int vdim, int ordering);

   /** @brief The transfer restricted to the @a patches (in parallel: the
       patches of this rank), between local DOF numberings: @a from_g2l and
       @a to_g2l map the DOFs of the spaces to local DOFs (-1: not local),
       @a nfrom_local and @a nto_local are the local sizes. Every local
       target DOF must be in one of the patches. */
   TransferOperator(const SpaceExtension &from, const SpaceExtension &to,
                    int vdim, int ordering, const Array<int> &patches,
                    const Array<int> &from_g2l, int nfrom_local,
                    const Array<int> &to_g2l, int nto_local);

   void Mult(const Vector &x, Vector &y) const override;
   void MultTranspose(const Vector &x, Vector &y) const override;

private:
   int vdim, ordering;
   int nfrom, nto;
   struct PatchData
   {
      Array<int> from_map, to_map;   // patch tensor index -> global DOF
      Array<int> from_n, to_n;       // tensor sizes
      std::vector<std::unique_ptr<SparseMatrix>> T; // one per direction
      Array<bool> owner;             // to DOF written by this patch
   };
   std::vector<PatchData> pd;

   int VIndex(int dof, int comp, int ndofs) const;
   void Init(const SpaceExtension &from, const SpaceExtension &to,
             const Array<int> &patches, const Array<int> *from_g2l,
             const Array<int> *to_g2l);
};

} // namespace nurbs

} // namespace mfem

#endif
