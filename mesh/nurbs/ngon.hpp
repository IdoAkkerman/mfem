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

#ifndef MFEM_NURBS_NEW_NGON
#define MFEM_NURBS_NEW_NGON

#include "../../config/config.hpp"
#include "../../general/array.hpp"
#include "../../linalg/densemat.hpp"
#include "../../fem/geom.hpp"

#include <iosfwd>
#include <memory>
#include <string>
#include <vector>

namespace mfem
{

class Mesh;

namespace nurbs
{

/** @brief The smoothing matrix E of one row across a cut (ngon/DESIGN 2.2).

    The smooth knot vector near the cut is kl, c^(p-k), kr: the @a p knots
    @a kl before the cut value @a c (ascending, all < c), the cut with
    multiplicity p - k (continuity C^k) and the @a p knots @a kr after it
    (ascending, all > c). Inserting c k more times (Boehm) gives the C0
    representation. E is (2k+1) x (k+1): the coefficients of the 2k+1 C0
    B-splines next to the cut (in increasing parameter, the cut function in
    the middle) in terms of the k+1 smooth B-splines whose support contains
    c in its interior. */
void SmoothingMatrix(const Vector &kl, real_t c, const Vector &kr, int p,
                     int k, DenseMatrix &E);

/// Construction of an n-gon cell from blocks (ngon/IMPLEMENTATION.md).
enum class NGonKind
{
   Corner = 0,   ///< one block per corner (polygons, tets, simple polyhedra)
   Extruded = 1, ///< polygon blocks x interval (prisms, extruded polygons)
   Pyramid = 2   ///< pyramid (milestone 6b)
};

/// Name of a kind in the file format ("corner", "extruded", "pyramid").
const char *NGonKindName(NGonKind k);
/// Kind from its name; aborts on an unknown name.
NGonKind NGonKindFromName(const std::string &name);

/** @brief A cut: the interface between two blocks of a cell. Block
    blocks[block[s]] of the cell has the cut at the high end of its local
    direction dir[s]. */
struct NGonCut
{
   int block[2];
   int dir[2];
};

/** @brief An n-gon cell: one element of the user's patch topology that is
    made of ordinary quad/hex blocks (ngon/IMPLEMENTATION.md, section 1).

    Block conventions: local vertex 0 is the cell corner; every cut
    direction runs from the corner (index 0) to the cut (high end). */
struct NGonCell
{
   int element = -1;      ///< element of the user topology
   Geometry::Type geom = Geometry::INVALID;
   NGonKind kind = NGonKind::Corner;
   /// Continuity k_g of the geometry across the cuts (C^k_g).
   int continuity = -1;
   /// The blocks: patches of the expanded topology, in corner order.
   Array<int> blocks;
   /** @brief blocks.Size() x dim: the cell-local half carried by each block
       direction, or -1 for a full direction (the extrusion direction). */
   Array<int> half;
   int nhalves = 0;
   std::vector<NGonCut> cuts;

   int Half(int b, int d, int dim) const { return half[b*dim + d]; }
};

/** @brief One expanded face on one side of a composite interface. It covers
    the rectangle [lo, hi] of the interface frame [0,1]^(dim-1). Interface
    axis a is patch direction dir[a], increasing with the axis if sgn[a] > 0.
    The face is the end @a normal_side (0: low, 1: high) of direction
    @a normal_dir of the patch. */
struct CompositePiece
{
   int patch = -1;
   int normal_dir = 0, normal_side = 0;
   int dir[2] = {0, 0};
   int sgn[2] = {1, 1};
   real_t lo[2] = {0.0, 0.0};
   real_t hi[2] = {1.0, 1.0};
};

/** @brief A composite interface: a user edge (2D) / face (3D) whose two
    sides are not the same faces of the expanded topology (a crack). It is
    coupled conformingly through the smooth prolongation P where the two
    sides match, else by DG.

    @warning The DG coupling of a composite interface in an H1 space is a
    stopgap: it is not the desired result and needs further research
    (conforming coupling without propagation). */
struct CompositeInterface
{
   int user_face = -1;   ///< edge (2D) or face (3D) of the user topology
   std::vector<CompositePiece> side[2];
   bool conforming = false;
   bool pyramid_base = false; ///< the quad base of a pyramid (always DG)
};

/** @brief The n-gon cells of a mesh extension, the user topology they come
    from, and the composite interfaces (ngon/IMPLEMENTATION.md).

    Owned by nurbs::MeshExtension, whose topology is the expanded one. */
class NGonData
{
public:
   /// @a cells: the user topology (copied).
   explicit NGonData(const Mesh &cells);
   NGonData(const NGonData &other);
   ~NGonData();

   const Mesh &Cells() const { return *cells; }
   int Dimension() const;

   int NumNGons() const { return static_cast<int>(ngons.size()); }
   const NGonCell &NGon(int i) const { return ngons[i]; }
   NGonCell &NGon(int i) { return ngons[i]; }
   void AddNGon(const NGonCell &c) { ngons.push_back(c); }

   int NumComposite() const { return static_cast<int>(composite.size()); }
   const CompositeInterface &Composite(int i) const { return composite[i]; }
   CompositeInterface &Composite(int i) { return composite[i]; }
   void AddComposite(const CompositeInterface &c) { composite.push_back(c); }

   /// The expanded patches of user cell @a e (one for an ordinary cell).
   const Array<int> &CellPatches(int e) const { return cell_patches[e]; }
   void SetCellPatches(int e, const Array<int> &patches);
   /// The n-gon cell of expanded patch @a p, or -1.
   int PatchNGon(int p) const { return patch_ngon.Size() ? patch_ngon[p] : -1; }
   /// The user cell of expanded patch @a p.
   int PatchCell(int p) const { return patch_cell[p]; }
   /// Build PatchNGon/PatchCell from the cell patches and the n-gon cells.
   void FinalizeMaps(int npatches);

   /** @brief Write the sections "ngon_user_topology", "ngon_cell_patches",
       "ngon_cells" and "composite_interfaces" of an "MFEM NURBS mesh v1.3"
       file (ngon/IMPLEMENTATION.md, section 5). */
   void Print(std::ostream &os) const;
   /// Read the sections written by Print(). Caller owns the result.
   static NGonData *Load(std::istream &is);

   /** @brief Check the data against the mesh extension @a mext (patch
       indices, the two sides of every cut in the same knot class with the
       same orientation, the halves of a cell consistent, the pieces of the
       composite interfaces on the boundary of their patches). Aborts with a
       message on failure. */
   void Verify(const class MeshExtension &mext) const;

   /** @brief True if some composite interface is DG coupled (in H1 a
       stopgap: not the desired result, needs further research). */
   bool HasDGComposite() const;
   /** @brief True if the spaces need the smooth prolongation P: there are
       n-gon cells (their cuts) or conforming composite interfaces. False in
       the DG mode (MakeDG()). */
   bool NeedsSmoothSpace() const;
   /** @brief The DG mode (Mesh::DetachNURBSInterfaces() on an n-gon mesh):
       forget the n-gon cells (their blocks become independent patches, the
       cuts are detached faces of the mesh extension) and couple every
       composite interface by DG. The user topology and the cell patches are
       kept. */
   void MakeDG();
   /** @brief The one-line note listing the interfaces that fall back to DG
       (empty if none). */
   std::string DGFallbackNote() const;

private:
   Mesh *cells;
   std::vector<NGonCell> ngons;
   std::vector<CompositeInterface> composite;
   std::vector<Array<int>> cell_patches;
   Array<int> patch_ngon, patch_cell;
};

} // namespace nurbs

} // namespace mfem

#endif
