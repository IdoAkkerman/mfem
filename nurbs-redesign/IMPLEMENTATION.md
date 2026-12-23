# NURBS redesign: implementation plan

This file turns `DESIGN.md` (the specification) and the user's decisions of 2026-12-22
(job prompt `nurbs-redesign.md`) into a class layout and a sequence of milestones.
Items marked **Proposal** answer open questions of DESIGN.md that the decisions do not
settle. They are the most conservative choice I could find; each is cheap to change.

## 1. Layout

The new core lives in the namespace `mfem::nurbs`, in two new directories. Nothing in the
old classes (`KnotVector`, `NURBSPatch`, `NURBSExtension`, `NURBSFECollection`, the
`NURBS*FiniteElement` classes) is changed except where noted in section 4.

| File | Contents |
|---|---|
| `mesh/nurbs/knots.{hpp,cpp}` | `nurbs::Knots` (degree + knot values, open or clamped at either end), `KnotMatch`, 1D B-spline evaluation, `Breakpoints` (distinct values + coarse/inserted flag) |
| `mesh/nurbs/orientation.{hpp,cpp}` | signed DOF permutations for edges and quad faces from (n1, n2, orientation); patch-direction frames of the reference hex faces |
| `mesh/nurbs/tensor.{hpp,cpp}` | `ApplyAlongDirection`: apply a 1D operator (sparse, n_out x n_in) along direction d of a coefficient tensor |
| `mesh/nurbs/transfer1d.{hpp,cpp}` | 1D banded operators: collocation matrix, banded solve, `Transfer1D(A -> B)` by interpolation at Greville points, the left inverses (interpolation and L2), the geometry-respecting knot vector |
| `mesh/nurbs/patch.{hpp,cpp}` | `Patch` (abstract), `Patch1D`, `Patch2D`, `Patch3D`: knot vectors in the patch's own directions, local tensor numbering, boundary DOFs per entity, Kronecker application of 1D operators |
| `mesh/nurbs/mesh_ext.{hpp,cpp}` | `nurbs::MeshExtension`: patch topology (a coarse `Mesh`), knot classes derived from it, breakpoints per class, per-patch (class, reversed) per direction, element and boundary element tables (element -> patch, span ijk), the reader/writer translation |
| `fem/nurbs/basis.{hpp,cpp}` | `Group1D` (normalized local knot window of a span, degree; owns its 1D basis), `GroupTable` (dedup by relative knot pattern) |
| `fem/nurbs/elements.{hpp,cpp}` | thin, immutable elements: `H1Element`, `HDivElement`, `HCurlElement`, `L2Element` (1D/2D/3D), each holding only pointers to its `Group1D` objects |
| `fem/nurbs/space_ext.{hpp,cpp}` | `nurbs::SpaceExtension`: degree and multiplicity per breakpoint (per knot class), the patches of the space, global DOF numbering and stitching, element/bdr-element DOF tables, element -> triple table, thin element cache, transfer operators for `Update()` |
| `fem/nurbs/transfer.{hpp,cpp}` | `nurbs::TransferOperator` (an `Operator`): patchwise Kronecker application of 1D transfers, joined by the DOF tables |
| `fem/nurbs/pspace_ext.{hpp,cpp}` | (milestone 6) parallel boxes |
| `mesh/nurbs/submesh.{hpp,cpp}` | (milestone 7) NURBS submesh |

Unit tests: `tests/unit/mesh/test_nurbs_new.cpp` (foundations, transfer, topology, reader),
`tests/unit/fem/test_nurbs_new_space.cpp` (spaces, elements, comparison with the old core),
tag `[NURBSNew]`; parallel ones also `[Parallel]`.

## 2. Ownership (decision 4: one source for every fact)

| Fact | Owner | Derived from it |
|---|---|---|
| Patch topology (coarse mesh, vertex numbers) | `MeshExtension::topo` | knot classes, (class, reversed) per patch direction, edge/face orientations |
| Breakpoints per knot class, coarse/inserted flag | `MeshExtension` | mesh elements, vertices, element -> (patch, ijk) |
| Degree and multiplicity per breakpoint, per class | `SpaceExtension` | patch knot vectors (`Patch`), DOF counts and tables, 1D groups, thin elements |
| Geometry | `Mesh::Nodes` (vector grid function in a NURBS space) | `PointMat` of the transformations |
| Rational weights | one scalar grid function owned by the mesh, in the scalar version of the Nodes space | W and grad W at points, via `IsoparametricTransformation` |

Patch knot vectors are built on demand from (breakpoints, degree, multiplicities, reversed)
and never stored as a second truth inside the mesh. `Patch` objects belong to a space and are
rebuilt by `Update()`.

**Default DOFs (proposal, one switch).** All new spaces use the homogeneous DOFs d
(u = sum d_i N_i / W). The choice lives behind `nurbs::RationalDofs` (enum in
`space_ext.hpp`, values `Homogeneous`, `Classic`). `Classic` would add a diagonal
per-element `DofTransformation` (d = D_w c) and the two scalings in the transfer; it is not
implemented in this job and `Classic` is rejected with an error. The `Nodes` grid function
uses d as well, so `Nodes` is an ordinary vector grid function of its space. `PointMat` gets
the Cartesian control points c = d / w (see 4.2).

## 3. Elements (decision 3)

- Per knot class direction of a space, each nonzero span gets a `Group1D` key: the degree and
  the 2p knots t_{s-p+1} .. t_{s+p} around span s, normalized by the span
  ((t_j - t_s)/(t_{s+1} - t_s)). Equal keys (relative tolerance 1e-12) share one `Group1D`.
  Uniform clamped knots give 2p - 1 groups per direction. The `GroupTable` is shared by all
  patches of a space.
- A thin element is created on demand per (group u, group v, group w) triple that occurs. It
  holds only the group pointers. `GetFE(i)` returns `cache[triple_of_element[i]]`; it loads
  nothing.
- The element evaluates B-splines only. For H1 its map type is the new
  `FiniteElement::RATIONAL_VALUE` (u = u_hat / W) when the mesh is rational, else `VALUE`.
  W and grad_ref W come from the transformation.
- Boundary elements and face elements: the same scheme with the boundary patch's directions.
- Optional tabulation at quadrature points: later (section 6).

## 4. Changes to shared classes (all no-ops for non-NURBS code)

1. `FiniteElement::MapType`: new value `RATIONAL_VALUE`. `CalcPhysShape`, `CalcPhysDShape`
   (and the Hessian variant) divide by W with the quotient rule. Integrators that use
   reference derivatives with the VALUE assumption get a branch where needed for the
   acceptance examples (`DiffusionIntegrator`, the gradient in `GridFunction`). Every other
   VALUE-only branch is listed in the report when found.
2. `IsoparametricTransformation`: optional `Vector weights` (empty = polynomial map), set by
   `Mesh::Get{,Bdr}ElementTransformation`. With weights, x and J follow from the homogeneous
   map. `GetPointMat` returns Cartesian points (**proposal**). New virtual on
   `ElementTransformation`: `RationalWeight()` and `RationalWeightGrad()` (reference
   gradient), 1 and 0 by default. `OrderJ`/`OrderW` keep the polynomial estimates of the
   element degree (**proposal**: this matches the quadrature of the old path exactly, so old
   and new can be compared to round-off; a rational-aware estimate can be added later).
3. `Mesh`: owns `nurbs::MeshExtension *nurbs_core` and the weights grid function.
   `IsNURBS()` is true for both cores; `NURBSExt()` stays the old extension (nullptr on the new
   core). Each `IsNURBS()` site is checked and routed (refinement, printing, transformations).
   Reader flag: `Mesh::LoadOldNURBSCore` (a static/global-free argument, see 4.5).
4. `FiniteElementSpace`: owns `nurbs::SpaceExtension *nurbs_sext`, built in `Constructor`
   when the mesh has the new core and the collection is a NURBS collection
   (`NURBSFECollection`, `NURBS_HDivFECollection`, `NURBS_HCurlFECollection`, or the L2 one).
   `GetFE`, `GetBE`, `GetFaceElement` return thin elements.
5. Reader flag (decision 1): `Mesh(const std::string &file, int generate_edges, int refine,
   bool fix_orientation, NURBSCore core = NURBSCore::New)`-style argument on the file
   constructors and `Load`, default new. Files the new core cannot handle (NC-patch meshes;
   files with spacing formulas, see open questions) go to the old core automatically, with
   no warning, so nothing that works today stops working.
6. `Mesh::NewNaturalFECollection(int order, int basis_type)` (decision 2): a NURBS space of
   degree `order` on a NURBS mesh, `H1_FECollection(order, dim, basis_type)` otherwise; for
   `order <= 0` a copy of the Nodes collection (isoparametric), as ex1 does today.

## 5. Milestones and tests

Each milestone is committed, tested and reported before the next.

0. **Plan** (this file).
1. **Foundations.** `Knots` (open/clamped at each end), `KnotMatch`, edge and face DOF
   permutations, `ApplyAlongDirection`.
   Tests `[NURBSNew]`: every face of the reference hex in all 8 orientations (the permutation
   agrees with the geometric map of face points, compared through MFEM's own
   `GetLocalFaceTransformation` frames); edges in both directions; non-square n1 x n2; open
   and clamped knot vectors (span search, basis partition of unity, derivatives vs finite
   differences, agreement with the old `KnotVector` on clamped vectors); `KnotMatch` with
   reversal; `ApplyAlongDirection` against an explicit Kronecker product.
2. **Transfer operators.** Collocation at Greville points, banded solve, insertion,
   elevation, geometry-respecting construction, R (interpolation and L2), patch Kronecker.
   Tests: agree with `NURBSPatch::KnotInsert`/`DegreeElevate`; R T = I; nestedness
   (T_{A->C} = T_{B->C} T_{A->B}); quarter circle weights (1, 0.854, 0.854, 1); open knot
   vectors.
3. **Topology, knot classes, Patch1D/2D/3D, reader.** Every NURBS mesh in `data/` and
   `miniapps/nurbs/meshes` loads through the new reader (NC-patch files excepted, decision 6).
   Tests: knot classes and directions agree with the old code's on all of them; geometry
   agrees pointwise with the old core.
4. **H1.** Mesh elements, H1 space, DOF tables, weights through the transformation, refinement
   (mesh inserts breakpoints, `Update()` through the transfer), new core as default.
   Acceptance: ex1 on the NURBS meshes with no NURBS code; same solution as the old path for
   the same discrete space; ex1p with whole patches per rank.
5. **H(div), H(curl), L2.** Stitching by the design's table, no normal-direction assumption.
   Acceptance: ex3, ex4, ex5 on NURBS meshes, including a mesh with u on one side = v on the
   other.
6. **Parallel boxes.** Same discrete problem for np = 1, 2, 4.
7. **NURBS submesh** with the trace table and a Lagrange-multiplier example.

## 6. Where later work plugs in (decision 6)

- **Partial assembly / libCEED:** the 1D groups are the extraction classes. A PA kernel takes
  the group of each direction as the basis key (the same grouping as libCEED's mixed
  operators); W and grad W become quadrature data next to det J.
- **Hybridization:** `SpaceExtension` builds the unstitched DOFs per patch first and the
  interface identification second (`BuildInterfaceMap`). The hybridized form keeps the
  unstitched numbering and turns the identification into multiplier constraints.
- **Nonconforming patches:** the interface identification becomes an interface operator
  (a matrix instead of a signed permutation); the patch side does not change.
- **Patch-level assembly:** the patch view is a second read-only view of the same
  `Patch` objects; nothing in the element view depends on it.

## 7. Proposed answers to the open questions of DESIGN.md

- Breakpoints: option A, decided (decision 4).
- Knot insertion and degree elevation: the mesh inserts breakpoints per knot class
  (`MeshExtension::InsertBreakpoints`, `UniformRefinement`), marked inserted; every space
  derives its multiplicities by the table "end p+1, coarse m+(p-q), inserted 1" and moves its
  data with `nurbs::TransferOperator` in `FiniteElementSpace::Update()`.
- Which `Mesh` members need the concrete `IsoparametricTransformation`: `Transformation`,
  `Transformation2`, `BdrTransformation`, `FaceTransformation`, `EdgeTransformation` and the
  `FaceElemTr` element transformations. They all get the weights from the same helper.
- `OrderJ`/`OrderW` for a rational map: polynomial estimate of the element degree (see 4.2).
- d or c: d (section 2).
- The order-changing `NURBSExtension(parent, newOrder)` constructor uses
  `KnotVector::DegreeElevate`: it repeats only the end knots (interior multiplicities kept,
  so maximal smoothness) and sets all weights to 1, so on a rational mesh it gives a B-spline
  space that is not isogeometric. The mesh-level `Mesh::DegreeElevate` calls
  `NURBSPatch::DegreeElevate`, which raises every interior multiplicity with the degree, so
  continuity and geometry are kept. Confirmed in `mesh/nurbs.cpp` (lines ~407 and ~5557).
  Consequence for testing: "the same discrete space" as the old path with p != mesh degree is
  the new space option `MaxSmooth + VALUE` (B-spline, weights 1).
- Parallel box corners: answered in milestone 6.
- Patch FE: the `Patch` class itself (it knows its knot vectors and thus every count); the
  space type only selects which component tensor spaces a patch has.
- ex1 order: decided (decision 2).
- Normal-direction assumption: not in the `.mesh` format (it stores only edges with knot
  vector indices); it is in the old stitching code (`GetDivExtension` and
  `GetCurlExtension` are single-patch only).
- NURBS submesh cross-point modification: left to the application (proposal); a submesh does
  not follow refinement (design: it is a snapshot).

## 8. As built: milestone 4 (deviations from sections 4 and 5)

- `Mesh::IsNURBS()` and `FiniteElementSpace::IsNURBS()` keep meaning "old core" (about 90
  call sites use them to reach the old extension). New: `Mesh::HasNURBSCore()`,
  `GetNURBSCore()`, `IsAnyNURBS()` (either core); `FiniteElementSpace::GetNURBSCore()`.
- The reader flag is the enum `NURBSCoreType { New, Old }`, a trailing argument of the
  file/stream constructors, `LoadFromFile` and `Load`.
- File format: the writer writes v1.1 (patch format: topology, edges with signed knot
  classes, per patch knot vectors and homogeneous control points). A mesh with inserted
  breakpoints is written as v1.2: v1.1 followed by the optional section
  `inserted_breakpoints` (number of knot classes, then per class the number of inserted
  breakpoints and their values in the class direction). The reader skips only `#` comment
  lines and reads the sections in a fixed order (checked in `NURBSExtension(istream&)`), so
  an unknown section would fail on v1.0/v1.1; hence the new version number. v1.2 is read by
  both cores; the old core ignores the flags. No data in comments.

### Parallel (whole patches per rank)

- `ParMesh(comm, mesh)` on a new-core mesh partitions the **patch topology**
  (`Mesh::GenerateNURBSCorePartitioning`, METIS on the patch graph); a given partitioning is
  accepted if it keeps every patch on one rank. Otherwise (more ranks than patches, or a
  partitioning that splits patches) the parallel mesh is built on the **old core** from a
  copy of the serial mesh written and read back (`Mesh::NewOldNURBSCoreCopy`), so every run
  that worked before still works.
- The core (patch topology, breakpoints, geometry spec) is global and replicated on every
  rank, as the old `ParNURBSExtension` keeps global tables. The ParMesh stores local
  element/boundary element -> core element maps and the rank of every patch.
- Spaces are a restricted view of the global `SpaceExtension`: the local DOFs are the global
  DOFs of the local elements, in increasing global order (consistent across ranks). The
  group of a DOF is the set of ranks of the patches of its elements; the true DOFs and the
  communicator are built from these groups (same scheme as the old core's
  `ConstructTrueNURBSDofs`, with its own `GroupTopology`).
- Refinement: the global core is refined on every rank; the local topology and the shared
  entities come from a `ParMesh` of the refined global topology with the patch partitioning;
  the spaces transfer patch by patch (each rank owns whole patches, so the transfer is local).
- Memory: replicating the global core costs O(global elements) integers per rank (as the old
  core). A distributed core is the natural next step (milestone 6 territory).

## 9. As built: milestone 5 (H(curl), H(div), L2)

- **Spaces.** `nurbs::SpaceExtension(mext, spec, SpaceType, l2_map)` with
  `SpaceType {H1, L2, HDiv, HCurl}` (code in `fem/nurbs/space_ext_derham.cpp`).
  The base spec is `DeRhamSpec(p)`: the multiplicities of the geometry-respecting
  spec of degree p + 1, at degree p. H(div) component c has degree p + 1 in
  direction c, H(curl) component c has degree p + 1 in the other directions; the
  interior multiplicities are the same. Not rational: L2, H(div) and H(curl) see
  the geometry only through their maps.
- **Stitching and signs.** These follow the DESIGN table, with no assumption on
  normal directions:
  - H(div): the normal component on the face grid. The DOF is the flux out of
    the face's first element.
  - H(curl): the tangential components. In 3D these are the face families per
    face axis plus the edges along the component. A sign is -1 where the patch
    direction runs against the entity axis (axes from vertex numbers).
  - L2: no stitching.
  - Signed DOFs are encoded as -1-k, as in MFEM. The FES restricted view and
    `ParFiniteElementSpace` decode them.
- **Derivative-scaled basis (not in DESIGN.md).** The elements are built from
  normalized knot windows, so they do not know the span size, while the Piola
  maps act in the patch parameter. In the reduced directions the spaces
  therefore use the Curry-Schoenberg scaled B-splines
  D_i = (p+1)/(t_{i+p+1}-t_i) N_i:
  - H(div): the directions other than the component.
  - H(curl): the component's own direction.
  - L2 with map INTEGRAL: all directions.

  In the span coordinate the scaling factors depend only on the normalized
  knots t_{s-p}..t_{s+p+1}, so `Group1D` gains an optional scale vector and the
  elements stay shared by relative knot pattern. The transfer applies
  S_to^-1 T S_from. With this basis the discrete gradient, curl and divergence
  are incidence matrices; nothing uses that yet.
  Without the scaling, uniform spans hide the error (a constant per patch) and
  refinement exposes it (factors 2^k), as do non-uniform knots, where the space
  is not conforming.
- **Transfer1D across discontinuities.** At an interior knot of multiplicity
  p + 1, two Greville points coincide. The collocation now evaluates one-sided
  limits there, so it is block diagonal over the C^-1 pieces. The de Rham
  spaces need this for the L2-like directions at coarse geometry knots.
- **FE collections and generic calls.**
  - `NURBS_HCurlFECollection(p)` and `NURBS_HDivFECollection(p)` select the
    new-core spaces of base degree p.
  - New `NURBS_L2FECollection(p, map)`, with names `NURBS_L2_p` and
    `NURBS_L2I_p`. Its `GetContType()` is CONTINUOUS: inside a patch the DOFs
    are shared, so MFEM's DG paths must not be used.
  - `Mesh::NewNaturalNDFECollection(k)` returns NURBS_HCurl(k-1), as
    ND_FECollection(k).
  - `NewNaturalRTFECollection(k)` returns NURBS_HDiv(k).
  - `NewNaturalL2FECollection(k, btype, map)` returns NURBS_L2.
  - On the old core and on non-NURBS meshes these calls return
    ND/RT/L2_FECollection. The old NURBS vector collections need an explicit
    NURBSExtension, so the generic call cannot hand them out.
- **The H1 space of the sequence** is the non-rational pushforward
  `SpaceExtension(mext, GeometryRespectingSpec(p+1), false)`. The natural
  (rational) H1 space of a NURBS mesh is not part of the exact sequence on a
  rational geometry: its gradient is not in the H(curl) space. There is no
  FE-collection name for the non-rational H1 space yet.
- **Examples.**
  - ex3, ex4, ex5 and ex5p use the generic calls.
  - ex3p and ex4p keep ND/RT_FECollection. AMS/ADS need a discrete gradient
    and curl and a Nedelec/RT interpolation (`HypreAMS::MakeGradientAndInterpolation`,
    `HypreADS`), and these do not exist for the NURBS spaces.
  - Plug-in point: the gradient and curl are Kronecker products of 1D
    difference matrices in the scaled basis. Pi needs a design that is
    consistent across rotated patches.
  - Static condensation, hybridization and -pa are not available for the
    NURBS vector spaces (decision 6).

## 10. As built: milestone 6 (parallel boxes)

- **Partitioning** (`Mesh::GenerateNURBSCorePartitioning`):
  - With at least as many patches as ranks: whole patches (METIS on the patch
    graph), as in milestone 4.
  - With fewer patches than ranks: boxes (`GenerateNURBSCoreBoxPartitioning`).
    Each patch gets ranks in proportion to its elements (at least one), then
    is split into boxes of knot spans by recursive bisection. A box is one
    range of spans per direction, and the boxes tile the patch. A pure
    Cartesian grid is not always possible (e.g. 5 ranks on a 4 x 4 patch).
  - With more ranks than elements: one element per rank; the other ranks are
    empty.
  - Cuts fall only on existing knots. The space is never changed.
- **Any element partitioning works.** The ParMesh keeps the rank of every
  element of the core (it used to keep patch ranks). DOF groups are the ranks
  of the elements in a DOF's support. At a cut this gives the band of p
  shared DOFs automatically, with no identification logic of its own.
  - The old-core fallback of milestone 4 is gone: a new-core mesh stays on the
    new core for any partitioning, including a METIS element partitioning.
  - `NewOldNURBSCoreCopy` remains for comparisons.
- **Refinement.** A fine element inherits the rank of the coarse span that
  contains it (found from the patch breakpoints).
  - The transfer of a patch that is split between ranks uses the bounding box
    of the local target DOFs and the source range their 1D rows need.
  - **Box corners (DESIGN open question): no data beyond the band is needed.**
    For knot insertion, a source function that a target function depends on
    has a support containing the target's support. That support meets a local
    element, so the source DOF is local. `TransferOperator::Init` verifies
    this for every local target DOF.
- **Deviation from DESIGN ("the serial extension is the local piece").** The
  core is still global and replicated on every rank, so memory per rank is
  O(global elements), as with the old core. Boxes are realized as element
  partitions of that global core, not as local patches with open knot
  vectors.
  - The discrete problem is the same, and the tensor structure of a box is
    used by the transfer.
  - A distributed core (local boxes as open-knot patches) is the next step.
    It would plug in below `ParMesh::SetupNURBSCore` and
    `FiniteElementSpace::UpdateNURBSCore`; nothing above them depends on the
    core being global.

## 11. As built: milestone 7 (NURBS SubMesh)

- **Interface: unchanged.**
  - `SubMesh::CreateFromBoundary` and `CreateFromDomain` on a parent with the
    new core return a NURBS mesh on the new core.
  - `ParSubMesh::Create*` on a new-core `ParMesh` return a distributed one.
- **Structure: a branch, not an internal extension class.** `SubMesh` and
  `ParSubMesh` call `InitNURBSCore()` (`mesh/submesh/submesh_nurbs_core.cpp`).
  - With the new core there is no `NURBSExtension` to derive from, so
    DESIGN's "internal `NURBSSubMesh`, derived from `NURBSExtension`" (the
    `NCSubMesh` pattern) does not apply.
  - The sub core is an ordinary `nurbs::MeshExtension`, built by
    `SubMeshUtils::BuildNURBSSubCore`, the same in serial and parallel.
  - The map from sub patches to parent patches (or boundary patches) is
    `NURBSSubCore::sel`.
- **Construction** (DESIGN steps 1–4):
  1. *Whole patches.* Every (boundary) element must have its patch's
     attribute selected exactly when the patch's attribute is selected
     (`MFEM_VERIFY`; in parallel each rank checks its own elements).
  2. *Sub topology.* The selected patch (or boundary patch) elements keep
     their vertex order. Topology vertices are numbered in increasing parent
     order. The boundary of the sub topology gets SubMesh's attributes: the
     parent boundary attribute where there is one, else max + 1.
  3. *Knot classes.* Each sub class gets the breakpoints of the parent
     class, and the geometry spec gets the parent's degree and
     multiplicities. Both are reversed when the sub class runs against the
     parent class. Several parent directions in one sub class must agree. A
     KnotMatch check compares every sub patch direction with the parent.
  4. *Elements.* Sub element (patch, span) is parent (boundary) element
     (parent patch, same span); this fills `parent_element_ids_` and is
     verified. Vertex, edge and face maps follow from the elements.
     `parent_face_ori_` stays empty, since the orientations agree and NURBS
     spaces have no DOF transformations.
  5. *Nodes and weights.* The parent's DOFs are copied through the
     element-local correspondence (`SubMeshUtils::BuildVdofToVdofMap`). The
     geometry is the exact trace; no interpolation is involved.
- **Transfer stays the existing signed DOF copy** (`TransferMap`,
  `ParTransferMap`) with no NURBS code. Sub element j and parent boundary
  element j list their DOFs in the same order with the same reference
  directions, and the signs multiply. Trace spaces:

  | Parent space | Trace on the surface |
  |---|---|
  | H1 | H1 |
  | H(curl) | H(curl) (on a curve: L2 `INTEGRAL`, the tangential component) |
  | H(div) | L2 `INTEGRAL` (the normal flux, along the outward normal) |

  The tests check the trace values against the parent at points.
- **New public helper: `TransferMap::GetCopyMatrix(SparseMatrix &S)`.** It
  gives the signed copy S for B = M S, and verifies that no DOF
  transformation is involved. Parallel has no equivalent yet; see the open
  questions in the report.
- **Bug found and fixed for the new core: boundary orientation.**
  - Boundary patches in mesh files may be oriented against their patch's
    face; for example, the first boundary of `cube-nurbs.mesh` is inward.
  - The face transformation of a NURBS boundary face is built from the
    boundary element DOFs, so it follows the boundary element's vertex
    order. Loc1 follows the face, which is created from the element.
  - `GetBdrFaceTransformations` therefore paired different points: 0.29 apart
    on the unit cube. **The old core has the same bug.** It is reported, not
    fixed, because the old classes stay unchanged.
  - Fix: `nurbs::MeshExtension` gives every boundary patch of its topology
    the vertex order of its patch's local face (`FaceOrientedTopology`). This
    is done in place, so the file's edge numbering, and with it the vertex
    numbering, are kept.
  - Everything else is derived from the topology. Boundary elements now have
    their face's vertex order, `Loc1` and the geometry agree, and the
    boundary normal points out of the domain. The writer prints the
    reoriented boundary.
- **Parallel.** `ParSubMesh::InitNURBSCore` builds the global sub core on
  every rank, like the parent.
  - A sub element gets the rank of its parent element. For a boundary
    submesh, that is the owner of the parent boundary element
    (`ParMesh::NURBSCoreBdrOwner`).
  - `ParMesh(comm, sub topology, part)` gives the local mesh and the shared
    entities, through the new helper `ParMesh::TakeNURBSCoreTopology`, which
    is shared with refinement.
  - Every local sub element has its parent element on the same rank, so the
    Nodes are copied from local parent DOFs.
  - A rank can hold surface DOFs without a surface element. Copying back to
    the parent uses the existing group communication of `ParTransferMap`.
    That averages a shared DOF over its group (sum, then divide), so the
    result is exact up to rounding (1e-16).
- **Not done.**
  - A submesh is a snapshot: it does not follow refinement of the parent
    (DESIGN).
  - A serial `SubMesh` of a distributed parent is refused; use `ParSubMesh`.
  - Nested transfer from a submesh to its own sub-submesh through
    `SubMesh::Transfer` goes through the root parent, which is the existing
    `TransferMap` design and wrong for nested maps. Its Nodes are built from
    the direct parent and are correct (tested).
- **Example: `miniapps/nurbs/nurbs_lagrange.cpp`.** Poisson with u = g
  imposed by a multiplier on boundary attributes, B = M S, and MINRES with an
  ex5-style block-diagonal preconditioner.
  - The multiplier space is NURBS L2 of degree p − 2: splines on each
    boundary patch, discontinuous between patches.
  - A continuous multiplier space (the natural H1 space of the submesh)
    cannot jump at the corners of a square, so λ converges only like
    h^(1/2).
  - Degree > p − 2 without the cross-point modification makes B
    rank-deficient at the cross points. MINRES then stalls; u is still
    fine. The miniapp warns in that case.
  - Rates on square-disc:
    - p = 2, λ degree 0: u O(h²), λ O(h).
    - p = 3, λ degree 1: u about O(h⁴), λ O(h²).
  - ctest: `nurbs_lagrange_ser`, `nurbs_lagrange_3d_ser`; makefile:
    `nurbs_lagrange-test-seq`.
- **Tests** (`tests/unit/fem/test_nurbs_new_submesh.cpp`, `[NURBSNew][SubMesh]`;
  the cases are those of the nurbs-proj-submesh branch, plus the ball and the
  boundaries of the rotated meshes):
  - Trace values equal the parent at the same physical points for H1 (order
    2 and 3, vdim 1 and 2), H(curl) and H(div).
  - Exact geometry.
  - Round trips; the parent keeps its DOFs off the submesh.
  - The trace of a linear field is exact.
  - A submesh of a submesh.
  - `GetCopyMatrix`.
  - `[Parallel]`: `ParSubMesh` equals the serial `SubMesh` through the global
    DOF numbers, for library partitions and a scattered element partition,
    with np 1 to 5 and 8.
