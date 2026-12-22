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

#ifndef MFEM_NURBS_NEW_MESH_EXT
#define MFEM_NURBS_NEW_MESH_EXT

#include "../../config/config.hpp"
#include "knots.hpp"

#include <memory>
#include <vector>

namespace mfem
{

class Mesh;
class Element;

namespace nurbs
{

/** @brief The distinct knot values of one knot class, in the class
    direction, each marked coarse or inserted. The two end values are always
    coarse. */
struct Breakpoints
{
   Vector values;
   Array<bool> inserted;

   int NumSpans() const { return values.Size() - 1; }
   int NumValues() const { return values.Size(); }
};

/// A parametric direction of a (boundary) patch in terms of knot classes.
struct ClassDirection
{
   int kclass = -1;       ///< knot class
   bool reversed = false; ///< the direction runs against the class direction
};

/** @brief Global numbering of the points of a tensor grid on every patch.

    The number of points along a knot class is given per class (n >= 2: the
    two end points are on the patch boundary). Points on shared vertices,
    edges and faces get one global number, found by comparing vertex numbers
    of the patch topology (DESIGN.md, "Knot vectors and orientation").
    Numbering: topology vertices, then the interior points of each topology
    edge (along the edge from its lower to its higher vertex), then the
    interior points of each topology face (in the face's own frame), then
    the interior points of each patch.

    Used for the mesh vertices (n = spans + 1) and for the H1 DOFs
    (n = number of basis functions). */
class EntityNumbering
{
public:
   /// The numbering for the counts @a n_per_class on the topology of @a mext.
   EntityNumbering(const class MeshExtension &mext,
                   const Array<int> &n_per_class);

   /// Total number of points.
   int Size() const { return size; }

   /** @brief The global number of every point of the grid of patch @a p, in
       the patch's own directions, first direction fastest. */
   const Array<int> &PatchMap(int p) const { return patch_map[p]; }

   /// Like PatchMap() for boundary patch @a b, in its own directions.
   const Array<int> &BdrPatchMap(int b) const { return bdr_map[b]; }

   /// Grid sizes of patch @a p.
   void PatchSizes(int p, Array<int> &n) const;
   /// Grid sizes of boundary patch @a b.
   void BdrPatchSizes(int b, Array<int> &n) const;

private:
   const class MeshExtension &mext;
   Array<int> npc;
   int size = 0;
   Array<int> e_offset, f_offset, p_offset;
   std::vector<Array<int>> patch_map, bdr_map;

   int NumAlong(int kclass) const { return npc[kclass]; }
   void BuildPatchMaps();
   void BuildBdrMaps();
};

/** @brief The mesh extension of the new NURBS core (DESIGN.md, "Mesh and
    space", decision 4 of the user).

    Owns the patch topology (a coarse Mesh: connectivity only, with boundary
    patches) and the breakpoints of each knot class, marked coarse or
    inserted. Everything else is derived from these two facts and can be
    rebuilt: the knot classes, the direction of every patch relative to its
    classes, the mesh elements (one per knot span) and boundary elements,
    and the mesh vertices.

    It holds no degrees, multiplicities, control points or weights: those
    belong to the spaces. */
class MeshExtension
{
public:
   /** @brief Build from the patch topology @a topology (copied). The knot
       classes are derived here; the breakpoints must be set with
       SetBreakpoints() for every class before Finalize(). */
   explicit MeshExtension(const Mesh &topology);

   MeshExtension(const MeshExtension &other);
   ~MeshExtension();

   /// Topological dimension (1, 2 or 3).
   int Dimension() const;
   const Mesh &Topology() const { return *topo; }

   int NumPatches() const;
   int NumBdrPatches() const;
   int NumClasses() const { return nclasses; }

   /// Class and orientation of direction @a d of patch @a p.
   ClassDirection PatchDirection(int p, int d) const
   { return patch_dir[p*Dimension() + d]; }

   /// Class and orientation of direction @a d of boundary patch @a b.
   ClassDirection BdrPatchDirection(int b, int d) const
   { return bdr_dir[b*(Dimension() - 1) + d]; }

   /** @brief The class of topology edge @a e (in 1D: of patch @a e), and
       whether the edge, from its lower to its higher vertex, runs against
       the class direction. */
   ClassDirection EdgeDirection(int e) const { return edge_dir[e]; }

   const Breakpoints &GetBreakpoints(int c) const { return bp[c]; }
   void SetBreakpoints(int c, const Breakpoints &b);

   /** @brief Breakpoints of direction @a d of patch @a p in the patch's own
       direction (reversed values u -> lo + hi - u if needed). */
   void GetPatchBreakpoints(int p, int d, Vector &values) const;
   /// Like GetPatchBreakpoints() for a boundary patch.
   void GetBdrPatchBreakpoints(int b, int d, Vector &values) const;

   /// Number of knot spans of patch @a p in its direction @a d.
   int PatchSpans(int p, int d) const
   { return bp[PatchDirection(p, d).kclass].NumSpans(); }
   int BdrPatchSpans(int b, int d) const
   { return bp[BdrPatchDirection(b, d).kclass].NumSpans(); }

   /** @brief Generate the derived data (elements, vertices) after the
       breakpoints have been set or changed. */
   void Finalize();

   /// @name Mesh elements: one per knot span, patch by patch.
   ///@{
   int GetNE() const { return el_offset.Last(); }
   int GetNBE() const { return bel_offset.Last(); }
   int GetNV() const { return vertex_numbering->Size(); }
   /// The elements of patch p are el_offset[p] ... el_offset[p+1]-1.
   int PatchElementOffset(int p) const { return el_offset[p]; }
   int BdrPatchElementOffset(int b) const { return bel_offset[b]; }
   /// Patch of element @a e and its span indices @a ijk in patch directions.
   int GetElementPatch(int e, int ijk[3]) const;
   /// Boundary patch of boundary element @a be and its span indices.
   int GetBdrElementPatch(int be, int ijk[2]) const;
   /** @brief Generate the element objects (caller owns them). The local
       vertex order follows the patch directions. */
   void GetElementTopo(Array<Element*> &elements) const;
   void GetBdrElementTopo(Array<Element*> &boundary) const;
   /// The numbering of the mesh vertices (corners of the knot spans).
   const EntityNumbering &VertexNumbering() const { return *vertex_numbering; }
   ///@}

   /// @name Refinement (h): insert breakpoints, marked inserted.
   ///@{
   /// Insert the @a values (in the class direction) into class @a c.
   void InsertBreakpoints(int c, const Vector &values);
   /// Split every span of every class into @a rf equal parts.
   void UniformRefinement(int rf = 2);
   ///@}

   /// True if any class has an inserted breakpoint.
   bool HasInsertedBreakpoints() const;

private:
   Mesh *topo;
   int nclasses = 0;
   std::vector<ClassDirection> edge_dir;
   std::vector<ClassDirection> patch_dir, bdr_dir;
   std::vector<Breakpoints> bp;

   // derived
   Array<int> el_offset, bel_offset;
   std::unique_ptr<EntityNumbering> vertex_numbering;

   void DeriveClasses();
   void DeriveBdrDirections();
};

} // namespace nurbs

} // namespace mfem

#endif
