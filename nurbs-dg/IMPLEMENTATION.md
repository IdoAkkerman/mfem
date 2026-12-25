# NURBS DG coupling on the new core: implementation plan

Job `nurbs-dg` (branch `nurbs-dg`, from `nurbs-redesign`). Read with
`nurbs-redesign/DESIGN.md` and `nurbs-redesign/IMPLEMENTATION.md`. Only the
new core (`mesh/nurbs`, `fem/nurbs`) is touched; the old NURBS classes do not
change.

> **Stopgap.** In an H1 problem, a DG-coupled interface is not the result we
> want. It is used only where the two sides cannot be matched (different
> knot vectors, degrees or weights). Conforming coupling across such
> interfaces needs further research. The code says the same at the place
> where an interface is detached (`nurbs::MeshExtension::SetDetached`,
> `Mesh::DetachNURBSInterfaces`).

## 1. What the user asked for (2026-12-25)

1. An L2 NURBS space: smooth inside every patch (the ordinary NURBS space),
   discontinuous between patches, coupled by symmetric interior penalty
   (SIPG; NIPG/IIPG through the sigma parameter of MFEM's integrator).
   Poisson must be solvable as in ex14.
2. Mixed: an H1 NURBS space that is conforming across every interface
   except the marked ones, which are DG-coupled.
3. Marked interfaces may be nonmatching: different breakpoints, span counts,
   degrees and weights on the two sides. The face terms are integrated on the
   overlay of the two traces' span grids. The geometry of the two sides must
   agree; the code checks this and reports the gap.
4. Stopgap, documented (box above).

## 2. One mechanism: detached interfaces

A **detached interface** is an interior face of the patch topology (2D: an
edge, 3D: a quad face, 1D: a vertex) that the mesh extension does not glue.
The set of detached faces is a fact owned by `nurbs::MeshExtension`, next to
the topology and the breakpoints. Everything else is derived from it:

- **Knot classes are not linked across a detached face.** The two sides can
  have different breakpoints (mesh), degrees and multiplicities (space).
- **Mesh vertices are not shared across it.** The mesh elements on the two
  sides have no common face. MFEM sees two boundary faces there, which have
  no boundary element (so no boundary condition applies to them).
- **No space is continuous across it.** H1 DOFs (including the `Nodes`
  space, so the geometry and its weights may differ) are numbered per side.
- **The two sides are coupled by interface cells** (section 4), which the
  bilinear forms visit together with the interior faces (section 5).

The two modes of the user are then:

| Mode | Mesh | Space |
|---|---|---|
| L2 per patch (DG) | every interior topology face detached: `Mesh::DetachNURBSInterfaces()` | the natural NURBS space, `NURBSFECollection(p)` |
| Mixed H1 | the marked faces detached: `Mesh::DetachNURBSInterfaces(faces)` | the same |

Inside a patch, the space is the ordinary (geometry-respecting, rational)
NURBS space. Since nothing in the space knows about the marking, the mixed
mode with every interface marked *is* the DG mode, and with no interface
marked it is the ordinary H1 space.

**Why the mesh, not the space.** Nonmatching sides need split knot classes,
and the knot classes and breakpoints belong to the mesh. The geometry
(`Nodes`) must also be allowed to differ (different degrees or weights), so
the `Nodes` space must be discontinuous there too, and that space is built
from the mesh. A space-level marking (an L2 space on a conforming mesh) would
only cover matching interfaces, would need a second coupling path (MFEM
interior faces, and in parallel MFEM's face-neighbour exchange for NURBS),
and would duplicate the first. *Proposal / open question:* a space-level
variant (`EntityNumbering` takes the detached set as an argument, so only the
collection and the parallel face-neighbour data are missing) can be added if
an H1 and a DG space are wanted on the same mesh.

### 2.1 Which entities are split: groups around an entity

Detaching a face must not split more than necessary. In 3D, a detached face
A-B whose edge is also shared by patches C and D with conforming faces
A-C, C-D, D-B stays continuous along that edge (A and B are glued through C
and D). In 2D, a detached edge between two interior vertices keeps both
vertices shared if the patches around each vertex are connected otherwise.

The rule: for each entity X of the topology (vertex, edge, face), the
patches incident to X form **groups**: two patches are in one group if they
share a non-detached face that contains X (transitively). Each group gets its
own copy of X. With nothing detached, every entity has one group and the
copy number of X is X, so all numberings are exactly as before.

Implementation: `nurbs::EntityCopies` (in `mesh_ext.hpp`), a union-find over
the incidences (entity, patch), joined over every non-detached interior face
F for F and every vertex and edge of F. Copies are numbered: the group with
the smallest patch keeps the entity number, the others are appended.
Orientation is still taken from the original vertex numbers (the copies of a
vertex have the same number for that purpose), so the frames of the two sides
do not change.

- `DeriveClasses` links patch directions through edge copies instead of
  edges, so classes split across a detached face exactly where the sides are
  not connected otherwise.
- `EntityNumbering` numbers vertex, edge and face copies. The mesh vertices
  and every H1 DOF numbering use it, so both are split.
- Boundary patches take the copies of their patch.

A topology that cannot be represented by duplicating vertices (the 2D
example above) is represented correctly by this rule. This is why the
detachment is not done by editing the topology mesh.

### 2.2 Detaching an existing mesh

`Mesh::DetachNURBSInterfaces(const Array<int> &faces)` (and the overload
without arguments: all interior topology faces). Serial only; build the
`ParMesh` afterwards.

1. A new `MeshExtension` with the same topology and the detached set. Each
   new class lies in one old class (with a known relative direction); it gets
   the old class's breakpoints and the geometry spec's degree and
   multiplicities (reversed if needed).
2. The element topology is rebuilt; the element numbering does not change
   (patch by patch, span by span).
3. The `Nodes` and the weights are copied patch by patch through the patch
   DOF maps (both numberings list the same tensor coefficients per patch).
   The geometry is exactly the same.

Afterwards, the sides can be refined independently:
`Mesh::InsertNURBSBreakpoints(kclass, values)` inserts breakpoints into one
knot class and moves `Nodes` and weights with the exact transfer, as
`UniformRefinement()` does. Spaces of different degree per class are built
from `nurbs::SpaceExtension::GeometryRespectingSpec(mext, geom, degrees)`
(one degree per class), with the existing `FiniteElementSpace(mesh, sext,
fec)` constructor.

Not available on a detached mesh (clear error): the de Rham spaces (their
stitching reads the topology directly), the mesh writer (the file format has
one knot vector per topology edge; see open questions), and `SubMesh`.

## 3. Faces of the new core

### 3.1 Interior faces (and detached boundary faces)

Before this job, `FiniteElementSpace::GetFaceElement` on the new core
supported boundary faces only, so `Mesh::GetFaceTransformation` failed on
interior faces. DG integrators need them (also inside patches, where the
jump terms vanish for a smooth space).

The trace of an element on a face is, in homogeneous coordinates (W x, W), a
polynomial of degree p per direction on every span. It is therefore exactly
represented by a Lagrange element (`H1_SegmentElement` /
`H1_QuadrilateralElement` of the element's degree, Gauss-Lobatto nodes) with
the point matrix x and the weights W at its nodes, both evaluated through
element 1 and Loc1. The rational branch of `IsoparametricTransformation`
then gives the exact face map, normal and weight.

- `Mesh::GetFaceTransformation`: on the new core, a face without a face
  element (interior faces, and boundary faces without a boundary element,
  i.e. detached ones) takes this path. Boundary faces with a boundary element
  keep the existing path (boundary element DOFs).
- `FiniteElementSpace::GetFaceElement` returns `nullptr` there instead of
  failing (it used to abort, so no working path changes).
- By construction Face = Elem1 o Loc1, so the normal points out of element 1
  (MFEM's convention).

### 3.2 Interface cells (detached faces)

`nurbs::InterfaceCells` (`mesh/nurbs/interface.{hpp,cpp}`), built lazily by
the mesh, lists for every detached face the cells of the overlay of the two
sides' span grids. A cell knows: element 1 (side A, the topology face's first
patch), element 2 (side B), and the corners of the cell in the reference
coordinates of both elements.

- **Orientation from the topology.** The topology mesh still contains the
  face, with both patches. Its `GetFaceElementTransformations(f)` gives Loc1
  and Loc2 at patch level: maps from the face frame to the reference
  coordinates of patch A and patch B, with the orientation of the two sides
  derived from vertex numbers by MFEM's own code. A u/v swap or a reversal
  across the interface is handled here.
- **Overlay.** Each face-frame axis is one patch direction on each side
  (with a sign). The breakpoints of both sides, normalized to [0, 1], are
  mapped to the face axis and merged (tolerance 1e-10). The cells are the
  products of the merged intervals (3D: a tensor overlay, since both span
  grids are tensor grids in the same face frame).
- **Assumption, checked.** The two sides parametrize the interface in the
  same way up to the orientation and the normalization (true when both come
  from one geometry by refinement or elevation, as in every mesh this job
  builds). `Mesh::NURBSInterfaceGap()` returns the largest distance between
  the two sides' points over all cells (at the face nodes); building the
  cells warns if it exceeds 1e-10 times the mesh size. A curve that is
  parametrized differently on the two sides needs a point inversion, which is
  not done.
- **Transformations.** `Mesh::GetNURBSInterfaceFaceTransformations(i)` fills
  a `FaceElementTransformations` like an interior face: `Elem1`, `Elem2` (the
  element transformations), `Loc1`/`Loc2` (bilinear maps of the cell corners
  into the two elements; affine), and the face map Elem1 o Loc1 restricted to
  the cell (section 3.1, exact). Integrators see an ordinary interior face
  and need no change for nonmatching sides.

Why not MFEM's nonconforming faces: they integrate over a whole slave face
that lies inside a master face. In an overlay of two unrelated span grids,
neither side's face is inside the other's, and adding fake faces to the
mesh's face tables would break their invariants. The interface cells are a
separate list next to the faces.

## 4. Forms and integrators

- `BilinearForm::Assemble`: the interior face integrators also run on the
  interface cells (they are interior faces of the domain). Without detached
  faces the list is empty, so nothing changes for other meshes.
- New `BilinearForm::AddInterfaceFaceIntegrator(bfi)`: runs only on the
  interface cells. This is the mixed H1 mode: the H1 problem plus the face
  terms on the marked interfaces only.
- `DGDiffusionIntegrator` and `DGDirichletLFIntegrator`: for elements with
  map type `RATIONAL_VALUE`, values and reference gradients come from
  `CalcPhysShape` and `CalcMappedRefDShape` (the quotient rule). Other map
  types keep the existing code exactly.
- **Penalty.** `DGDiffusionIntegrator(Q, sigma, kappa)`: the penalty is
  kappa times the average over the two sides of |n|^2 / det J_i, i.e. of
  1/h_i measured in each side's own element (not in the cell), as in ex14.
  The miniapp uses kappa = (p_max + 1)^2 with p_max the larger degree of the
  space. Each side's term uses its own h; with the average instead of the
  maximum the penalty differs from "the larger side" by at most a factor 2,
  which kappa absorbs. A per-side degree inside the integrator would need a
  new integrator; not done (open question).
- **Boundary (Nitsche).** `DGDiffusionIntegrator` on boundary faces plus
  `DGDirichletLFIntegrator` on the right-hand side, as ex14; usable for both
  modes. Boundary face transformations already work on the new core.

## 5. Parallel (milestone 4, as built)

The new core keeps the patch topology, the breakpoints and the detached set
global and replicated on every rank, so every rank can list every interface
cell (`nurbs::InterfaceCells` is built from the global core on every rank).

- **Local cells.** `Mesh::GetNumNURBSInterfaceFaces()` counts the cells with
  both elements on this rank (all cells in serial).
  `Mesh::GetNURBSInterfaceFaceTransformations(i)` maps their core elements to
  local elements (`nurbs_el_g2l`, from `nurbs_el_map`). `BilinearForm::
  Assemble` handles them as in serial.
- **Shared cells** have their two elements on different ranks. Both ranks
  compute the full cell matrix, and each adds only the rows of its own side
  (plan: the rank of element 1 assembles the cell; changed because MFEM's
  face-neighbour path also adds local rows only, and the off-rank rows would
  need a second exchange).
- **Exchange.** Every rank can compute the sorted list of elements in
  cross-rank cells (`ParMesh::GetNURBSInterfaceCrossElements()`) and their
  owners (`nurbs_elem_rank`), so it knows what every rank sends. One
  `MPI_Allgatherv` per kind of data suffices; there are no point-to-point
  messages:
  - `ParMesh::ExchangeNURBSInterfaceData()` sends each element's attribute,
    Cartesian control points and weights. A remote element is numbered
    `GetNE() + k` (k = its index in `GetNURBSInterfaceRemoteElements()`),
    and `GetSharedNURBSInterfaceFaceTransformations(i)` builds its
    transformation from the received data with the FE of the global Nodes
    space extension. Side 0 stays topology element 1 (Elem1), so the cell
    and its normal are the same as in serial.
  - `ParFiniteElementSpace::ExchangeNURBSInterfaceData()` sends each
    element's global ldof numbers (`GetMyDofOffset() + vdof`). They are
    merged into a sorted list of distinct columns
    (`GetNURBSNbrGlobalDofMap()`), and the remote element vdofs are stored
    as indices into it. The FE of a remote element is
    `nurbs_sext->GetElement(global)`.
  - The data volume is the interface elements of all ranks, not of the
    neighbours only. This is fine for interface-sized data. A scalable
    variant would use neighbour-only messages.
- **Assembly.** `ParBilinearForm::Assemble`, when the form has interior or
  interface face integrators and the mesh has detached faces:
  - exchanges, if the data is not current (mesh and space sequence);
  - allocates a dynamic local matrix of width `width (+ face-neighbour vsize)
    + GetNURBSNbrVSize()`;
  - after the serial loop, `AssembleSharedNURBSInterfaces` adds the local
    side's rows, with the remote DOFs as columns past the local (and
    face-neighbour) columns.
  `ParallelAssemble` maps those columns to global ldofs and uses the
  off-diagonal path whenever the form has NURBS interfaces. The choice
  depends only on global data, so it is the same on all ranks (ranks without
  shared cells must take the same path: a mismatch hung the collectives).
  `keep_nbr_block` is refused.
- **Interior face integrators in parallel.** MFEM's face-neighbour data
  (`ExchangeFaceNbrData`) does not support the new core: a face-neighbour
  element gets a bare NURBS FE. A face shared between ranks inside a patch,
  or across a non-detached interface, therefore cannot be assembled.
  `ParBilinearForm::Assemble` refuses interior face integrators on a
  new-core space if the ParMesh has shared faces, and the message points to
  `AddInterfaceFaceIntegrator`. With whole patches per rank and every
  interface between ranks detached there are no shared faces, and
  `AddInteriorFaceIntegrator` works.
- **Gap.** `ParMesh::GlobalNURBSInterfaceGap()` covers local and shared
  cells and reduces over the ranks.
- **Acceptance (met).** `nurbs_dgp` gives identical tables (size, errors,
  gap) for np = 1, 2, 4 and matches serial `nurbs_dg`. This holds with
  METIS partitions (patches split into boxes), whole patches, empty ranks
  (np 4 on two patches), nonmatching sides, mixed mode and 3D. The unit test
  `NURBS DG parallel SIPG` compares x^T A x and b(x) for a fixed vector given
  by the global DOF numbers (1e-11 relative, independent of the solver), the
  true size, and the errors (1e-7) against the serial solve. It does so for
  three partitionings (whole patches, round robin, METIS) on six cases, and
passes for np = 1, 2, 3, 4.

## 6. Milestones and tests

Unit tests: `tests/unit/fem/test_nurbs_dg.cpp`, tag `[NURBSDG]` (parallel
ones also `[Parallel]`). Miniapp: `miniapps/nurbs/nurbs_dg.cpp`, Poisson by
SIPG in both modes, registered in ctest and in the makefile `mfem-test`
targets.

0. **Plan** (this file).
1. **L2 per patch, matching, serial.** Copies and split classes, detaching,
   face transformations, interface cells, forms and integrators. Tests:
   - copies: nothing detached gives the same numbering as before; the 2D
     interior-vertex case; class counts;
   - detaching keeps the geometry pointwise (1e-14);
   - every cell passes `CheckConsistency` (1e-12): Face = Elem1 o Loc1 =
     Elem2 o Loc2;
   - SIPG Poisson with a smooth exact solution on beam-quad (2 patches),
     square-disc (4), two-squares-rot (u/v swap), beam-hex (2), pipe (4),
     two-cubes-rot (rotated): broken H1 error O(h^p), L2 error O(h^(p+1)),
     p = 2, 3, 4 (3D: p = 2, 3, smaller levels).
2. **Nonmatching.** Per-class breakpoint insertion and per-class degrees.
   Tests: two patches with different breakpoints and degrees on the two sides
   (2D and 3D, also rational); the overlay cell count; gap at round-off; the
   same rates; a patch test (u linear, homogeneous DOFs of a linear
   function in the space) solved to round-off.
3. **Mixed.** Some interfaces detached. Tests: all detached equals milestone
   1 (same matrix up to round-off); none detached with
   `AddInterfaceFaceIntegrator` equals the ordinary H1 result; partially
   detached converges at the optimal rates.
4. **Parallel.** As in section 5.

Regression before finishing: as nurbs-redesign (full serial and `[Parallel]`
unit tests, the NURBS examples on the old path, `[NURBSNew]`, the new-core
ex1/ex3/ex4/ex5 runs) plus `[NURBSDG]` and the miniapp runs.

## 7. As built (milestones 1-4)

DG coupling of patches is a **stopgap** for interfaces that cannot be matched.
It is not the desired result: conforming coupling across such interfaces
needs further research. The code comments, the miniapps and the report say
so.

- **M1** (0af29d301):
  - `nurbs::EntityCopies` and the detached set in `nurbs::MeshExtension`.
    Nothing detached gives exactly the old numbering, checked by
    `[NURBSNew]`.
  - `Mesh::DetachNURBSInterfaces` and `Mesh::InsertNURBSBreakpoints`.
  - The face transformation of faces without a face element (the trace of
    Elem1, exact).
  - `nurbs::InterfaceCells` and `nurbs::TraceElement`.
  - `BilinearForm::AddInterfaceFaceIntegrator`; interface cells in the
    interior-face loop.
  - The rational branch (`DGFaceShapes`) of `DGDiffusionIntegrator` and
    `DGDirichletLFIntegrator`.
  - `FiniteElementSpace::GetFaceElement` returns null for faces without a
    boundary element on the new core (it used to abort).
- **M2** (811e78b22): `Mesh::ElevateNURBSGeometry` (exact per-class degree
  elevation of the geometry: the two sides can then differ in geometry
  degree and weights) and `GeometryRespectingSpec` with per-class degrees.
  The patch test is exact on polynomial geometry. On rational geometry it
  holds only up to the quadrature error of the rational integrands.
- **M3** (f2f7aff92): mixed mode is the same mechanism with some faces
  detached. H(div)/H(curl) spaces, the SubMesh and the writer refuse
  detached meshes.
- **M4** (3206a0662): section 5. Also `Mesh::NURBSInterfaceGap` now covers
  the local cells only (in parallel), and the ParMesh refinement resets the
  cell list.
- **Not done / limitations:**
  - There is no space-level DG variant: the marking lives in the mesh.
  - Detached meshes cannot be written to a file.
  - The overlay assumes both sides parametrize the interface alike (checked
    by the gap).
  - The interior face integrators in parallel need whole patches (above).
  - The parallel exchange is all-to-all.

