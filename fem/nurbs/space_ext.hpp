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

/** @brief The four spaces of DESIGN.md ("Four spaces, one mechanism"): a
    local space per patch and a stitching rule across patch interfaces.

    H1: all face DOFs; L2: none; H(div): the normal component; H(curl): the
    tangential components. For L2, H(div) and H(curl) the spec is the base
    (L2) space of degree p; H(div) component c has degree p + 1 in direction
    c, H(curl) component c degree p + 1 in the other directions, both with
    the same interior multiplicities (one more continuity). */
enum class SpaceType { H1, L2, HDiv, HCurl };

/** @brief The space extension of the new NURBS core.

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

   /** @brief A space of type @a type with the base spec @a spec (degree p
       per class, see SpaceType). @a l2_map_type is the map type of an L2
       space: FiniteElement::VALUE or INTEGRAL. Not rational: L2, H(div) and
       H(curl) see the geometry through their maps (DESIGN.md, "Map
       types"). */
   SpaceExtension(const MeshExtension &mext, const SpaceSpec &spec,
                  SpaceType type, int l2_map_type);

   /** @brief The base spec of degree @a p of the de Rham spaces L2, H(div)
       and H(curl) (base degree p) on the geometry @a geometry: the
       multiplicities of the geometry-respecting spec of degree p + 1, so
       that the H1 space of the sequence (degree p + 1) contains the
       geometry, and the others follow by one less continuity. */
   static SpaceSpec DeRhamSpec(const MeshExtension &mext,
                               const SpaceSpec &geometry, int p);

   /** @brief The geometry-respecting spec of degree @a p (DESIGN.md table):
       end knots p + 1, coarse interior knots m + (p - q) with m and q from
       @a geometry, inserted knots 1. For p < q the coarse multiplicity is
       max(1, m - (q - p)) (the geometry's continuity where possible). */
   static SpaceSpec GeometryRespectingSpec(const MeshExtension &mext,
                                           const SpaceSpec &geometry, int p);

   /** @brief Like GeometryRespectingSpec(mext, geometry, p) with the degree
       @a degrees[c] in knot class c. Different degrees are possible on the
       two sides of a detached interface, whose knot classes are split
       (nurbs-dg). */
   static SpaceSpec GeometryRespectingSpec(const MeshExtension &mext,
                                           const SpaceSpec &geometry,
                                           const Array<int> &degrees);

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

   /** @brief A new space of the same type (and rationality, map type) as
       this one with the spec @a s on the mesh extension @a m. */
   SpaceExtension *NewLike(const MeshExtension &m, const SpaceSpec &s) const
   {
      return (type == SpaceType::H1) ? new SpaceExtension(m, s, rational) :
             new SpaceExtension(m, s, type, l2_map_type);
   }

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

   SpaceType Type() const { return type; }
   /// Number of components: dim for H(div) and H(curl), 1 otherwise.
   int NumComponents() const { return ncomp; }
   /** @brief Knot vector of component @a c of patch @a p in direction @a d
       (for H1 and L2 the patch knot vectors). */
   const Knots &ComponentKnots(int c, int p, int d) const;
   /** @brief True if component @a c uses the derivative scaled basis
       (Group1D::SpanScale()) in direction @a d: the reduced directions of
       the de Rham spaces (H(div): d != c, H(curl): d == c, L2 with map
       INTEGRAL: all). The DOFs of these spaces are the coefficients of the
       scaled basis, also in the transfer. */
   bool IsDerivativeScaled(int c, int d) const
   {
      switch (type)
      {
         case SpaceType::HDiv: return d != c;
         case SpaceType::HCurl: return d == c;
         case SpaceType::L2: return l2_map_type == FiniteElement::INTEGRAL;
         default: return false;
      }
   }
   /** @brief Patch-local tensor index of component @a c -> signed global
       DOF (-1-k: DOF k with a sign flip). For H1 the PatchDofMap(). */
   const Array<int> &ComponentDofMap(int c, int p) const;

   int GetNDofs() const
   { return (type == SpaceType::H1) ? dof_numbering->Size() : ndofs; }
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
   SpaceType type = SpaceType::H1;
   int l2_map_type = 0;
   int ncomp = 1;

   // L2, H(div), H(curl): per component and patch, the knot vectors in the
   // patch directions and the signed DOF map of the tensor grid
   struct ComponentPatch
   {
      std::vector<Knots> kv;
      Array<int> map;
   };
   std::vector<std::vector<ComponentPatch>> comp; // [component][patch]
   std::vector<Knots> class_knots_up;  // class knots one degree higher
   int ndofs = 0;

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

   // L2, H(div), H(curl) (space_ext_derham.cpp)
   bool Elevated(int c, int d) const;
   bool Stitched(int c, int d) const;
   void BuildComponents();
   void BuildComponentElementTables();
   void BuildComponentBdrElementTables();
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
       patches with an element on this rank, whole or in boxes), between
       local DOF numberings: @a from_g2l and @a to_g2l map the DOFs of the
       spaces to local DOFs (-1: not local), @a nfrom_local and @a nto_local
       are the local sizes. Every local target DOF must be in one of the
       patches. A patch is applied on the bounding box of its local target
       DOFs; the source DOFs these need are verified to be local. */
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
      Array<int> from_sign, to_sign; // +1 or -1 per tensor index
      Array<int> from_n, to_n;       // tensor sizes
      std::vector<std::unique_ptr<SparseMatrix>> T; // one per direction
      Array<bool> owner;             // to DOF written by this patch
   };
   std::vector<std::unique_ptr<PatchData>> pd;

   int VIndex(int dof, int comp, int ndofs) const;
   void Init(const SpaceExtension &from, const SpaceExtension &to,
             const Array<int> &patches, const Array<int> *from_g2l,
             const Array<int> *to_g2l);
};

} // namespace nurbs

} // namespace mfem

#endif
