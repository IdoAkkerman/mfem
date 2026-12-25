# N-gon NURBS patches on the new core: implementation plan

Job `ngon-patches` (branch `ngon-patches`, from `nurbs-dg`, with `ngon-geom`
merged). Read with `DESIGN_mfem_ngon_nurbs.md` (the mathematics),
`nurbs-redesign/IMPLEMENTATION.md` and `nurbs-dg/IMPLEMENTATION.md`. Only the
new core is touched; the old NURBS classes do not change.

The user's decisions of 2026-12-25 (job prompt) override the design where
they differ. In particular design section 4 ("split the neighbour") is
rejected: a neighbour is never split and its knots never change.

> **DG fallback is a stopgap.** In an H1 space, every interface that falls
> back to DG coupling (nonmatching n-gon/neighbour interfaces, the pyramid's
> base) is **not the desired result and needs further research**
> (conforming coupling without propagation; a conforming pyramid base). The
> code says so where the choice is made (`nurbs::NGonData::Classify`), the
> generator and the reader print a one-line note listing these interfaces,
> and the report repeats it.

## 1. Data model: cells, blocks, expanded topology

Terms:

- **cell**: an element of the user's patch topology (the file's `elements`).
  An *ordinary* cell is a quad (2D) or hex (3D) patch. An **n-gon cell** is
  a triangle, polygon, tetrahedron, prism, extruded polygon, simple
  polyhedron or pyramid.
- **block**: one ordinary quad/hex patch inside an n-gon cell, one per corner
  (prisms and extruded n-gons: one per corner of the base polygon, extending
  over the full height). Blocks are ordinary patches of the new core
  (`Patch2D`/`Patch3D`, knots, transfer, elements, all unchanged).
- **half**: the knot vector of one cut direction of a cell (one per facet
  for simple cells: design 2.6). It runs from the cell boundary (index 0) to
  the cut (the high end). A block direction either carries a half, or (the
  extrusion direction of a prism) a *full* class without a cut.
- **cut**: an interface between two blocks of one cell. It is C^k across the
  cut outside the cap (section 2).
- **expanded topology**: the user topology with every n-gon cell replaced by
  its blocks: new vertices at the edge cuts, face centres and cell centres.
  **This is the topology of `nurbs::MeshExtension`**, so knot classes,
  DOF numbering, elements, refinement, transfer and the DG interface cells
  of nurbs-dg all work on blocks without change.

Block conventions (fixed, also used by the file format): local vertex 0 is
the cell corner; every cut direction runs from the corner (index 0) to the
cut (high end). 2D n-gon with vertices v_0..v_{n-1} (counterclockwise), cut
c_i on edge e_i = (v_i, v_{i+1}), centre o: block i = quad
(v_i, c_i, o, c_{i-1}); direction 0 carries half H_{i-1}, direction 1 half
H_i; cut i = (block i, direction 0) | (block i+1, direction 1); edge
e_i = H_{i-1} | rev(H_{i+1}), so n_i = s_{i-1} + s_{i+1}. 3D: section 6.

**Interfaces between cells.** Two cells that share a user edge (2D) or face
(3D):

| Sides | Expanded topology | Coupling |
|---|---|---|
| ordinary / ordinary | shared face | as before (glued, or detached by nurbs-dg) |
| n-gon / n-gon, same cut data (3D: up to rotation/reflection) | shared sub-faces | glued (C0 level), smooth by P |
| n-gon / ordinary, or n-gon / n-gon with different cuts | **crack**: two sets of faces, no shared face | a *composite interface*: **conforming** through P where the sides match, else **DG** |

A crack is two (or more) boundary faces of the expanded topology without a
boundary element, like a detached face of nurbs-dg; `EntityCopies` splits
its vertices and edges for the same reason (no glued face joins the sides).

A composite interface is described by **pieces**: each side is one or more
expanded faces, each covering an axis-aligned rectangle of the interface's
frame [0,1]^(d-1) (2D: the user edge from its first vertex; 3D: the user
quad face from its first vertex). Conforming means (decision 3): the
neighbour's face knot vectors equal the concatenation of the n-gon side's
halves (values up to a translation, degrees equal, multiplicity at the cut
= q - k_g, see section 2). The reader and the generator decide; the
decision is stored. DG pieces are added to `nurbs::InterfaceCells` (the
overlay of the pieces' breakpoints in the interface frame), so the
nurbs-dg forms and integrators see them as ordinary interface cells.

New class `nurbs::NGonData` (`mesh/nurbs/ngon.{hpp,cpp}`), owned by
`nurbs::MeshExtension` (copied with it, so refinement and detaching keep
it):

```cpp
struct NGonCell
{
   int element;            // user topology element
   Geometry::Type geom;    // TRIANGLE, POLYGON, TETRAHEDRON, PRISM, POLYHEDRON, PYRAMID
   int kind;               // Corner, Extruded, Pyramid (construction)
   int continuity;         // k_g: continuity of the geometry across the cuts (default q-1)
   Array<int> blocks;      // expanded patches
   Array<int> block_half;  // blocks x dim: cell-local half id per block direction, -1: full
   std::vector<Cut> cuts;  // (block a, dir a, block b, dir b)
};
struct CompositePiece { int patch; int face; real_t lo[2], hi[2]; int ori; };
struct CompositeInterface
{
   int user_face;                         // user edge (2D) / face (3D)
   std::vector<CompositePiece> side[2];
   bool conforming;                       // false: DG (stopgap)
};
class NGonData
{
   Mesh cells;                            // the user topology (polygons etc.)
   std::vector<NGonCell> ngons;
   std::vector<CompositeInterface> composite;
   ...
};
```

## 2. The smooth space: P and R

**Cap (no stored data).** For a half of a space of degree p with continuity
k across its cut: n basis functions in the block direction, rows j (DOF
index along the half). At the coarse level (breakpoints not marked
inserted) the smooth rows are j < m_0 = n_0 - (k + 1), the most that do not
overlap the rows of the neighbouring cut (design 2.3 with k = p-1 gives
m_0 = v). t_c = K_0[m_0] is the cap's fixed parametric size. On a refined
mesh m = #{i : K[i] < t_c} if t_c > K[0], else m = m_0 (rows starting at
the boundary). This is exactly the design's nesting rule, recomputed from
the knots (as the design's data model asks) instead of tracked by the
refinement code. The generator makes the cap small by placing the last
coarse breakpoints of each half close to the centre (parameter, section 7).

**Continuity.** k = min(p - 1, k_g). With the geometry-respecting space of
degree p >= q this is q - 1, which equals the neighbour's continuity at the
cut (multiplicity 1 + p - q), so composite interfaces stay conforming for
every p. E for C^k is (2k+1) x (k+1): Boehm insertion of the cut from
multiplicity p - k to p, built from the p knots on either side of the cut
(`nurbs::SmoothingMatrix`, Boehm; tested against `Transfer1D` and
`verify_design.py`).

**Rows.** A row is the 2k+1 C0 DOFs crossing a cut at fixed running indices
(2D: one index; 3D: two). Smooth iff every running index is below the m of
its half (full classes: all rows). Rows of one cell never overlap
(asserted). Rows that appear in two cells (on a shared glued face) are the
same relation and are used once (key: the sorted DOF list; E compared).

**Composite conforming interfaces.** The n-gon side DOFs are a Kronecker
product of 1D insertions times the neighbour's DOFs (2D: one direction with
the cut; 3D prism side: cut direction x identity). Rows that lie on such an
interface are implied by it and skipped.

**P** (C0 DOFs x smooth DOFs, sparse) and the true DOFs:
- a C0 DOF on the n-gon side of a conforming composite interface: its row
  of the Kronecker product, in the columns of the neighbour's DOFs;
- the 2k+1 DOFs of a row: E times k+1 new smooth DOFs;
- every other DOF: itself (identity column).
**R** (R P = I): select for identity columns; (E^T E)^-1 E^T on the row for
the k+1 DOFs of a row. In boolean arithmetic R and P^T mark the same DOFs
(MFEM's debug check in `GetEssentialTrueDofs`): a row lies entirely on a
boundary face or entirely off it.

**Rational weights.** The new core uses homogeneous DOFs (u = sum d_i N_i / W)
and the weight W is itself a function of the space. The constraint is linear
in d, so **P acts on the homogeneous DOFs unchanged**; design 2.4's
`Prat = diag(w)^-1 P diag(what)` is the same space written in the old
core's classic DOFs and is not needed. The geometry check is
`|| P R x - x || <= tol` for x = (w x_1, ..., w x_d, w).

**Plug-in point.** The new core has no `Conforming()` problem:
`FiniteElementSpace::Conforming()` is `NURBSext != NULL || (mesh->Conforming()
&& cP == NULL)`, and `NURBSext` is null on the new core. So
`FiniteElementSpace::UpdateNURBSCore()` sets `cP`, `cR` (with
`cP_is_set = true`, the vdim version by `ordering`) when the mesh extension has
n-gon data, and everything above uses them: `GetTrueVSize`,
`FormLinearSystem` (P^T A P), `GetEssentialTrueDofs` (R),
`GridFunction::GetTrueDofs/SetFromTrueDofs`, `RecoverFEMSolution`.
`Update()` after refinement: the clamped C0 transfer of the new core (exact,
patch by patch) maps a smooth function onto the refined smooth space
(nesting); `UpdateNURBSCore` rebuilds P and R. The C0 DOFs are the local
DOFs ("vdofs"); the smooth DOFs are the true DOFs.

**Parallel** (milestone 3). All blocks of an n-gon cell on one rank (the
patch partitioning works on cells: ordinary patches and n-gon cells as
units, never split into boxes). The core is global and replicated, so every
rank builds the global P and R. A smooth DOF is owned by the lowest rank
that holds all C0 DOFs of its R row; global true DOFs are numbered by owner
rank. `ParFiniteElementSpace` gets P as a `HypreParMatrix` (local C0 DOFs x
global smooth DOFs) and R (local smooth DOFs x local C0 DOFs) from these.

## 3. Mesh-level API

- `Mesh::HasNURBSNGons()`; `nurbs::MeshExtension::GetNGonData()` (null if
  none).
- The reader for the new file version (section 4) builds the expanded
  topology, the mesh extension, the geometry spec and the control nets
  directly (the old core cannot read the file).
- The writer (`PrintNURBSCore`) writes v1.3 when the mesh has n-gon cells.
- `Mesh::DetachNURBSInterfaces()` (pure DG mode of nurbs-dg) also detaches
  the glued n-gon/n-gon faces and marks every composite interface DG; the
  internal cuts of a cell stay smooth. Detached meshes cannot be written
  (as in nurbs-dg).
- `Mesh::NURBSDGFallbackNote()` returns the one-line note listing the
  interfaces that fell back to DG; the reader and generator print it.
- H(curl), H(div), L2 de Rham spaces on a mesh with n-gon cells: refused with
  a clear message (decision 5). L2 per patch is the DG mode above.

## 4. File format: `MFEM NURBS mesh v1.3`

Written only when the mesh has n-gon cells; every other mesh is written as
before (v1.1/v1.2). v1.3 = the v1.1 patch-format layout with:

```
MFEM NURBS mesh v1.3
dimension
2
elements                 # user cells, ngon-geom syntax (16: polygon, 17: polyhedron)
2
1 2 0 1 2                # triangle
1 3 1 3 4 2              # quad
boundary
...                      # user boundary elements
vertices
5
ngon_cells               # NEW: one line per n-gon cell
1
# element kind continuity nblocks blocks...
0 corner 1 3 0 1 2
composite_interfaces     # NEW: the crack interfaces and their coupling
1
# user-face conforming|dg
1 conforming
patches                  # one per expanded patch (block or ordinary), expanded order
...                      # knotvectors + controlpoints (homogeneous), as v1.1
inserted_breakpoints     # optional, as v1.2, per expanded knot class
...
```

No `edges` section: the knot classes are derived from the expanded topology
(the file's patch knot vectors are checked against each other with
`KnotMatch`, as the v1.1 reader does). The reader verifies: block counts
and conventions; halves equal along every class (KnotMatch); for every
composite interface the conforming rule (it recomputes the decision and
refuses a file that claims conforming where the sides differ; a file may
claim DG where they match: the user may want DG); the geometry in the
smooth space (P R x = x, relative 1e-10); positive Jacobian at the element
centres. Expanded patch order: user elements in order, an ordinary cell
gives one patch, an n-gon cell its blocks in corner order.

## 5. Generator

`nurbs::NGonMeshBuilder` (`mesh/nurbs/ngon_builder.{hpp,cpp}`), usable from a
miniapp:
- input: vertices; cells (quads, triangles, polygons; 3D: hexes, prisms,
  extruded polygons, tets, polyhedra, pyramids); span count per user edge;
  optional edge curves (NURBS curves, rational allowed); degree q; cap
  size; k_g = q - 1;
- halves: solve n_i = s_(i-1) + s_(i+1) per n-gon (tet n_ab = x_a + x_b; one
  half per facet in general); reject non-integer or < 1 solutions; for n
  divisible by 4 the system is singular: the generator picks the solution
  with the smallest maximum |s_i - n/2-mean| deviation and says so;
- knot vectors: halves uniform with the last breakpoints graded into the
  cap; user edges = concatenations; ordinary classes from their edges;
  conflicting requirements -> DG composite interface (note);
- control points in the smooth space (design open question 1): boundary
  DOFs from the edge curves (exact, also rational); interior DOFs by a
  least-squares fit, in the smooth space, of the C0 bilinear (trilinear)
  split of the cell, with the boundary fixed; homogeneous coordinates
  (w fitted first, then w x). The Jacobian is checked at quadrature points;
  a non-positive Jacobian is an error. 3D: faces first (shared faces fitted
  once), then interiors.

## 6. 3D cells

- Prism / extruded n-gon: blocks = 2D blocks x [bottom, top]; the vertical
  class is full (no cut); P = 2D rows x all vertical indices.
- Tetrahedron / simple polyhedron: one hex per corner; at corner a the three
  directions point to the cuts of its three edges, ordered right-handed from
  the cell's outward face orientation; the half of a direction is that of the
  facet *not* containing it (design 2.6). Cuts: the blocks of adjacent
  corners. Rows (j1, j2) smooth iff both running indices are below their
  halves' m: the C0 region is a tube around each centre line.
- Faces: a triangular/n-gon face of a cell is split into one sub-quad per
  corner. Two cells glue (share sub-faces) when the face's cut data agree up
  to rotation/reflection. Quad faces of prisms (2 pieces) and of general
  polyhedra (4 pieces) against a hex face are composite interfaces.
  Nonmatching triangular/n-gon faces between n-gon cells would need an
  overlay of two different sub-quad decompositions: refused (open
  question).
- Pyramid: construction chosen after the NumPy comparison of milestone 6b;
  its quad base is a composite interface that is always DG (decision 3).

## 7. Tests per milestone

Tag `[NGon]` (`tests/unit/fem/test_nurbs_ngon.cpp`; parallel ones also
`[Parallel]`), miniapp `miniapps/nurbs/nurbs_ngon.cpp` (generator +
convergence table + ex1-type solve), registered in ctest and in the makefile
`mfem-test` targets.

1. Triangle, serial: P agrees with `verify_design.py` (columns compared up to
   numbering) to 1e-12 for p = 2, 3, 4; rank, PoU, non-negative, R P = I;
   Poisson (generic path, `FormLinearSystem`) on a triangle and on a
   triangle + quads mesh: H1 rate p, L2 rate p + 1 for p = 2, 3, 4;
   refinement keeps the geometry (1e-12); file round trip (same P, same
   geometry); patch test (linear u exact to round-off).
2. 2D n-gons: pentagon, hexagon, octagon, mixed quad + triangle + pentagon +
   hexagon; same criteria; NumPy study of cap smoothness (`ngon/cap_study.py`);
   disc/sector with rational weights exact (boundary on the circle, area,
   linear patch test).
3. Parallel 2D: ex1p-type solve and the convergence miniapp in parallel,
   identical results (errors, true size, x^T A x) for np = 1, 2, 4.
4. Prism and extruded n-gons mixed with hexes.
5. Tetrahedron: NumPy first (`ngon/tet_study.py`: fit, Jacobian, L2 rate),
   then C++; tet + prism + hex with a rotated shared triangular face.
5b. DG fallback: 2D and 3D meshes with matching and nonmatching composite
   interfaces (note lists the DG ones; optimal rates); the same meshes in the
   pure DG mode.
6. Dodecahedron, truncated tetrahedron, two pentagonal-faced cells sharing a
   rotated face.
6b. Pyramid: NumPy comparison (`ngon/pyramid_study.py`), C++, hex + pyramid
   + tet mesh, base DG-coupled.
7. Parallel 3D: np = 1, 2, 4 identical.

## 8. As built

### Milestone 1 (triangle, serial)

- **Cap rule (changed from section 2).** The rule "k = min(p-1, k_g),
  m_0 = n_0 - (k+1) of the space's own coarse knots" is wrong for p > q:
  the order-p space then did not contain the degree-q geometry
  (|PRx - x|/|x| = 5e-3, patch test failed, rates ~p/2). The cap is now
  defined by the **geometry**: at the coarse level the geometry (degree q,
  continuity k_g across the cuts) has the smooth rows m_0 = n_0^g - (k_g+1);
  a row j of any space (degree p, its knots K) is smooth iff, in the exact
  1D transfer T (Transfer1D) from the coarse geometry knots K_0^g to K, row j
  depends only on geometry rows < m_0 (and it does not overlap the rows of
  the neighbouring cuts, m <= n - (k+1)). For p = q this is exactly the
  design's t_c rule (checked against verify_design.py on refined meshes);
  for p > q it keeps the geometry in the space (tested to 1e-12) and the
  spaces nested (T is non-negative and banded, so smooth rows of a coarse
  space map to smooth rows of the refined one). `SmoothProlongation` takes
  the geometry spec (`Mesh::GetNURBSGeometrySpec()`).
- **Interior control points (design open question 1).** The least-squares
  fit to the C0 bilinear split gave a negative Jacobian for unequal halves
  (halves (3,2,1), q = 3). The default is now a **harmonic fit**: minimise
  the parametric Dirichlet energy sum_blocks int |grad_xi x|^2 over the free
  smooth DOFs, boundary of the cell fixed (the bilinear split of the cell's
  boundary edges; edge curves: milestone 2). Least squares stays available
  (`NGonMeshBuilder::SetFit`). Jacobian min/max ratio of the test triangle:
  0.24 (halves 1,1,1, q = 2), 0.10 (2,1,1, q = 3), 0.07 (3,2,1, q = 3),
  0.0017 (3,3,3 with the graded cap 0.25: the cap blocks are small).
- **File format (deviation from section 4).** v1.3 = the complete v1.2 file
  of the *expanded* patch topology (elements, boundary, edges with knot
  classes, vertices, patches, inserted_breakpoints) followed by the n-gon
  sections `ngon_user_topology` (dimension, user cells as vertex loops,
  user boundary, user vertex coordinates), `ngon_cell_patches`,
  `ngon_cells` (element kind continuity geometry nblocks blocks nhalves
  halves ncuts cuts) and `composite_interfaces` (user face, conforming|dg,
  pyramid flag, pieces). Writing the expanded topology reuses the v1.1/v1.2
  reader and the legacy translation unchanged and makes the patch order
  explicit; the user topology is kept for the conforming/DG decisions and
  for output. The reader refuses the old core, checks the cell data
  against the knot classes (`NGonData::Verify`: blocks carrying the same
  half have the same class and orientation), the composite knots (when P
  is built: the trace knots must match), and P R x = x for the geometry
  (1e-10), and prints the DG note. It does not yet recompute the
  conforming/DG decision from the user topology (open).
- **Cell/space plumbing.** `FiniteElementSpace::UpdateNURBSCore` sets cP/cR
  for serial spaces; a `ParFiniteElementSpace` on an n-gon mesh aborts
  ("not implemented yet") until milestone 3. Paths that assumed
  `Nonconforming()` implies an NCMesh are guarded (GetEssentialVDofs,
  boundary closure, GridFunction/ComplexGridFunction load paths).

### Milestone 2 (2D n-gons)

- Pentagon, hexagon, heptagon, octagon (4 | n: the generator picks the
  halves with the smallest spread and says so) and a mixed mesh (hexagon
  with a quad, a triangle and a pentagon) work with the same code: patch
  test exact (p = q, q+1, ...), optimal rates.
- Edge curves (`NGonMeshBuilder::SetEdgeCurve`): transferred exactly onto
  the edge knots (C0 at the cut, split between the two blocks), checked to
  be in the space and to end at the vertices with weight 1. Patches get the
  Coons patch of their sides; n-gon interiors are fitted (harmonic) as
  before; the fixed boundary DOFs must survive the smoothing (an edge curve
  must be C^(q-1) at the cut points). Unit disc as a triangle/pentagon with
  three/five rational arcs and the quarter disc: boundary on the circle to
  1e-15, area pi to 1e-15, optimal rates, Neumann patch test exact (up to
  the quadrature of the rational terms).
- Found and fixed (separate commit) a new-core bug outside the n-gon code:
  the boundary linear-form integrators used B-splines without 1/W on
  rational spaces (Neumann data wrong on every rational new-core mesh).
- Cap smoothness: NumPy study ngon/cap_study.py, results in
  ngon/CAP_STUDY.md: keep the C0 cap.

### Milestone 3 (parallel 2D)
- Partitioning: `Mesh::GenerateNURBSCorePartitioning` partitions the *user*
  cells (n-gon cells and ordinary patches) with the generic partitioner of
  a mesh made of the user cells; all blocks of an n-gon cell go to the
  same rank. More parts than cells is refused with a clear message (an
  n-gon cell is never split). The box partitioning of ordinary patches is
  not used for meshes with n-gon cells.
- P and R are built globally and replicated on every rank (they are small
  and sparse; built from the patch knots only, so every rank computes the
  same matrices).
- Owner of a smooth DOF: the lowest rank that holds all C0 DOFs of its R
  row (exists since all blocks of a cell are on one rank; ordinary DOFs
  keep the usual owner). True DOF offsets follow from the owned counts.
- `ParFiniteElementSpace::BuildTrueNURBSNGonDofs` builds the
  HypreParMatrix P (rows: local C0 DOFs, columns: smooth true DOFs) and the
  local R, and sets `nonconf_P = true` (as for nonconforming meshes), so
  the generic code uses P/R. The C0 group communicator is kept for
  `Synchronize`. `ldof_ltdof` is -1 everywhere (GetLocalTDofNumber is not
  meaningful for n-gon spaces).
- Serial spaces on a ParMesh (e.g. the weights space) stay plain C0
  spaces.
- Tested: serial == parallel (1e-9) for np = 1..4 (Dirichlet and Neumann,
  p = 2, 3, parallel uniform refinement), ex1p on ngon-mixed.mesh.

### Milestone 4 (prisms and extruded n-gons, with hexahedra)
- Generator: `nurbs::ExtrudeNGonMesh(mesh2d, levels, spans, bottom_attr,
  top_attr)` (mesh/nurbs/ngon_builder.hpp) extrudes a 2D n-gon mesh (from
  `NGonMeshBuilder`, or read from a v1.3 file) into layers: quadrilaterals
  become hexahedra, triangles prisms, polygons extruded polygons (user
  topology: HEXAHEDRON, PRISM, POLYHEDRON). Expanded topology: every 2D
  patch x every layer is a hex patch (directions 0, 1 from 2D, 2 = z).
  Cells: `NGonKind::Extruded`, halves per block (h0, h1, -1); cuts as in
  2D. Composite interfaces: the 2D ones on every layer, the user face is
  the side quad; pieces get axis 1 = patch direction 2 (z, full, [0, 1]).
  Cells of neighbouring layers share their faces (glued; the rows on a
  shared face are generated once). The z map is linear (degree q, uniform
  spans per layer), so the geometry is the 2D smooth geometry times a
  polynomial in z: in the smooth space exactly.
- `SmoothProlongation` needed no change: the rows loop runs over all
  running directions (z rows: all indices) and the composite code over
  both interface axes (z: single piece, identity transfer).
- File format: the element lines of `ngon_user_topology` now use the
  "MFEM mesh v1.4" (ngon-geom) syntax `<attr> <geometry> <vertices>`
  (POLYGON 16 / POLYHEDRON 17 with their counts), as in the plan, for 2D
  and 3D (the two 2D sample meshes were converted). Mesh::PrintElement /
  ReadElement are used (NGonData is a friend of Mesh).
- File knot vectors in 3D: an edge of the expanded topology can be shared
  by two patches on the two sides of a crack (the vertical edges of an
  extruded n-gon next to a hexahedron); EntityCopies gives it two copies in
  two knot classes, but the file has one knot vector per topology edge
  (and the legacy reader checks that per patch). The writer
  (`Mesh::MergeNGonFileKnotVectors`, n-gon meshes in 3D only) merges such
  classes into one file knot vector after checking that their knots
  agree. The reader derives the classes from the topology again (the same
  ones) and their knots from the patches, so the round trip is exact.
- Tested: P 1 = 1, P >= 0, R P = I, geometry in the spaces p = q, q+1,
  linear patch test, v1.3 round trip (nodes and P), refinement keeps the
  volume, for prisms + hexahedra and pentagon/hexagon prisms + triangle
  prism + hexahedron, q = 2, 3; rates of a prism with 2 layers. The miniapp
  `nurbs_ngon -ez N` runs all 2D meshes extruded.

### Milestones 5 and 6 (tetrahedra, simple polyhedra; serial)
- NumPy first: `ngon/tet_study.py`, `ngon/TET_STUDY.md` (one tet: fit,
  Jacobian, optimal L2 rates; the harmonic fit stays valid where the C0
  trilinear split folds).
- Generator `NGonMeshBuilder(3)` (`mesh/nurbs/ngon_builder3d.cpp`):
  `AddHex`, `AddTet`, `AddPrism`, `AddPolyhedron(faces)`,
  `SetBoundaryAttribute(face, attr)`, `SetEdgeSpans`. One construction for
  tets and all simple polyhedra (`NGonKind::Corner`): one hex block per
  corner; at corner v the three edges ordered right-handed (geometrically),
  direction d along edge d carries the half of the face containing the two
  other edges; one half per face; the halves solve n_vw = x_F(v) + x_F(w)
  (least squares closest to equal halves, rounded, checked exactly; else a
  clear error). Prisms use the extruded construction (2D triangle blocks x
  height, `NGonKind::Extruded`), so a prism next to a hexahedron along its
  height shares the height class.
- Faces between cells: two n-gon cells are glued when the cut data agree
  on every edge of the face (compared edge by edge in physical terms, so
  rotations/reflections of the vertex lists do not matter); a hexahedron
  next to a quadrilateral n-gon face (prism side: 2 pieces; polyhedron
  quad face: 4 pieces) is a composite interface, conforming when the
  hexahedron's edge knots are the concatenated halves (the hexahedron's
  knot classes take the n-gon's requirement, as in 2D), else DG. A
  non-matching triangular/polygonal face between n-gon cells is refused
  (open question: overlay of two sub-quad decompositions); a non-matching
  quadrilateral face between n-gon cells becomes a DG composite.
- Expanded vertices: edge cuts and face centres are per (cell, edge/face),
  merged across glued faces only, so cells that only share an edge do not
  share sub-edges. Quadrilateral face centres are the bilinear point at the
  cut positions (so the bilinear face map is in the smooth trace space).
- Control points: per patch the trilinear map of its 8 corners at the
  normalised Greville points; fixed: hexahedra, the edges and the
  quadrilateral faces of the n-gon cells; then the polygonal faces
  (harmonic in the smooth space, the sum of the 2D parametric energies of
  the block faces), then the interiors (3D parametric energy, all faces
  fixed). The fixed DOFs are checked to be reproduced (1e-10), and the
  Jacobian to be positive.
- 3D cells have straight edges and planar polygonal faces (no edge curves
  in 3D).
- Tested: single tet (q = 2, 3; equal halves: 151 smooth DOFs for p = 2 as
  in tet_study.py; unequal halves (3, 2, 1, 2)), hex + prism + tet (tet
  sharing the prism's top triangle, listed rotated), dodecahedron,
  truncated tetrahedron, dodecahedron + pentagonal prism (corner polyhedron,
  glued on a rotated pentagon) + hexahedron on a prism side (4-piece
  conforming composite): P 1 = 1, P >= 0, R P = I, geometry in the spaces,
  linear patch test, round trip, refinement keeps the volume; tet rates.

### Milestone 5b (DG fallback, DG mode)
- DG composite interfaces become `nurbs::InterfaceCells` (after the cells of
  the detached faces): for every pair of pieces of the two sides whose
  rectangles overlap in the interface frame, the normalized breakpoints of
  both pieces' patches are mapped affinely to the frame and merged on the
  overlap; the cells are the products. Each cell records the composite
  (`InterfaceCell::composite`). The corner order is chosen so that the
  normal (computed in side 0's reference space, positive Jacobians) points
  out of side 0. `Mesh::GetNURBSInterfaceCells()` builds them when
  `MeshExtension::HasDGInterfaces()`; the nurbs-dg forms
  (`AddInterfaceFaceIntegrator`, interior face integrators) and the parallel
  shared-cell exchange use them unchanged. The DG coupling of a composite
  in H1 is a stopgap (documented in interface.hpp, ngon.hpp, the generator
  note and the report).
- **DG mode**: `Mesh::DetachNURBSInterfaces()` on an n-gon mesh detaches
  every interior face of the expanded topology (also the cuts and the glued
  faces of n-gon cells), forgets the n-gon cells (`NGonData::MakeDG`) and
  makes every composite DG. `NGonData::NeedsSmoothSpace()` is then false:
  no smooth prolongation (P = I), NURBS L2 spaces are allowed (H(curl),
  H(div) still refused), `NURBSNGonGeometryError()` is 0. Detaching a
  subset of faces on an n-gon mesh is allowed only between ordinary
  patches (the n-gon cells stay).
- nurbs_ngon: `-m square2` (two triangles whose cuts of the diagonal differ:
  a DG composite), `-dg` (DG mode); SIPG (sigma = -1, kappa = 2(p+1)^2) on
  the interface cells whenever there are any.
- Tested: two triangles and two prisms with a DG composite (both side
  orders; 3 / 6 interface cells, gap 4e-16), patch test p = 2, 3 (1e-14),
  rates 3.04 / 2.02 (L2 / H1, p = 2); DG mode on the mixed mesh, the two
  triangles, the extruded prisms and a tet: H1 patch test, P = I, NURBS L2
  space with Dirichlet SIPG patch test, rates.

### Milestone 6b (pyramid)
- NumPy first: `ngon/pyramid_study.py`, `ngon/PYRAMID_STUDY.md`: two tets
  (split along the base diagonal) vs a collapsed hexahedron: both optimal
  L2 rates; the collapsed hex is singular at the apex (Jacobian ratio ~h^2)
  and needs degenerate patches. Choice: two tets.
- `NGonMeshBuilder::AddPyramid(v)` (MFEM order: base, apex): two tets
  (v0, v1, v2, v4), (v0, v2, v3, v4) through the tet construction, 8
  blocks, two `NGonCell`s of kind `Pyramid` (geometry PYRAMID) with the
  same user element (a PYRAMID element of the user topology, whose cell
  patches are the 8 blocks). The halves of the two tets agree on the inner
  triangle by construction, so it always glues. Lateral faces behave as tet
  faces (glue to tets, prism triangles, other pyramids when the cut data
  agree).
- **Base (deviation, open question).** The base may be on the boundary
  (one quadrilateral boundary element of the user topology; its boundary
  attribute applies to both triangles) or glued to the base of another
  pyramid split along the same diagonal (octahedron). A base shared with a
  quadrilateral face (hexahedron, prism side, polyhedron face) is refused
  with a message: its DG coupling would need an overlay of the neighbour's
  face with the 6 sub-quads of the two base triangles, which are neither
  frame rectangles nor affinely parametrized in the frame. So decision 2's
  "base quad always DG-coupled" is not met; needs further research.
- Tested: pyramid, pyramid + tet on a lateral face, two pyramids sharing
  the base: P 1 = 1, P >= 0, R P = I, geometry in the spaces p = 2, 3,
  patch test, round trip, refinement keeps the volume (exact volumes);
  rates 3.21 / 2.08 (p = 2).

### Milestone 7 (parallel 3D)
- Nothing new in the library: the parallel construction of milestone 3
  (user-cell partitioning, replicated global P/R, owner rule) is dimension
  generic, and the DG cells (composite and DG mode) use the nurbs-dg
  parallel exchange. `ParFiniteElementSpace` builds the n-gon true DOFs
  only when `NeedsSmoothSpace()`.
- Tested (`NGon parallel 3D and DG`, np = 1, 2, 4; meshes with fewer user
  cells than ranks skipped): extruded mixed mesh (8 cells), hex + prism +
  tet + hex (4 cells), two triangles / two prisms with a DG composite, the
  DG mode of the mixed mesh, pyramid + tet: serial and parallel true size
  equal, L2 and H1 errors equal to 1e-9.
