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

## 5. Parallel (milestone 4)

The new core keeps the patch topology, the breakpoints and the detached set
global and replicated on every rank, so every rank can list every interface
cell. Plan:

- A cell is assembled by the rank that owns element 1.
- If element 2 lies on another rank, the rank needs its geometry (control
  points and weights) and the global true DOF numbers of its DOFs. Both are
  obtained by one exchange of the needed entries, after which the cell is
  assembled into the same off-diagonal block that MFEM uses for face
  neighbours (`ParBilinearForm::ParallelAssemble`, columns past the local
  size mapped to global true DOFs).
- Interior faces inside patches split between ranks (boxes) are shared faces
  in MFEM's sense; with a smooth space their DG terms vanish, so the parallel
  example uses `AddInterfaceFaceIntegrator` only and needs no face-neighbour
  data for them.
- Acceptance: the same problem size and solution for np = 1, 2, 4, with an
  interface on a rank boundary.

The detailed choice is made at milestone 4 and recorded here.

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
