# Review: nurbs-proj-submesh
Base: tudship @ d3bb76f60 (parent of 165c5b60d); own commits: 8 (165c5b60d..3188eefb0);
size: 28 files, +4099/-5.
Purpose: project a high-order NURBS field onto a linear NURBS space, serial and parallel, also on a
NURBS submesh of whole (boundary) patches (job nurbs-proj). Adds DOF-compatible partitioning,
`NURBSPatchEvaluator`, `Mesh::GetLinearNURBSMesh`, `NURBSGridTransfer`, `NURBSSubMesh` /
`ParNURBSSubMesh`, miniapps `nurbs_bdr_proj(p)` and `nurbs_ex1p -lin`.
Verdict: **needs work**. On meshes whose knot vectors are not symmetric, the linear mesh and the
submesh get the wrong geometry (B1). The rest is solid, well tested and opt-in.
Counts: bug 1, should fix 7, nit 9

Checks I ran (using the existing build at head 3188eefb0 in
/hdd/ido/fork/tudship-wt/nurbs-proj-submesh-build, scratch drivers in
review-branches-build/nurbs/proj/):
`punit_tests [NURBSSubMesh]` on 2 ranks and `[NURBSTransfer]` on 4 ranks pass. `ParNURBSSubMesh`
also works with empty ranks (12 ranks for an 8-element boundary submesh: ranks 8-11 get 0 elements,
and Transfer completes on every rank).

## Bugs
### B1. Wrong geometry for patches that run against a non-symmetric knot vector  (confidence: high; verified: yes, scratch drivers t2/t3/t4)
`mesh/nurbs_interp.cpp:254 @3188eefb0` (`GetLinearNURBSMesh`) and
`mesh/submesh/nurbs_submesh.cpp:349` (`NURBSSubMesh` ctor) build the new mesh with
`NURBSExtension(patch_topo, patches)`. Each patch is passed with knot vectors in its local
direction: for parent patches whose local direction runs against the edge knot vector, these are
the flipped knot vectors. The constructor (`mesh/nurbs.cpp:3036`, pre-existing) then copies one
"representative" patch knot vector per unique knot vector and ignores the orientation, so the flip
is lost. The control points stay in local order, so they are paired with mirrored knots.

How to reproduce: take `square-disc-nurbs.mesh` and elevate it to order 3. Insert the knots
{0.17, 0.31} in every knot vector, print the mesh, and read it back. This gives a valid file whose
knot vectors are `0 0 0 0 .17 .31 1 1 1 1`; patch 3 runs against them (its local knot vector is
`... .69 .83 ...`).
- `NURBSSubMesh::CreateFromDomain(mesh, {1})` (all patches): the submesh's patch 3 gets
  `.17 .31` instead of `.69 .83`. Its points are up to 0.06 away from the parent geometry, and
  `Transfer` aborts in `GetDofMap` with "knot vectors of submesh patch 3 differ".
  `CreateFromBoundary` on square-disc and on cube-nurbs, and domain submeshes of
  two-squares/two-cubes-rot, abort in the same way.
- `mesh.GetLinearNURBSMesh()`: patch 3 of the linear mesh has the unflipped Demko points. The
  linear mesh nodes differ from the interpolated parent nodes by 0.37 (max norm). On the
  unmodified mesh the difference is 6e-17. The corner points are 4.8e-4 off the parent geometry.
- beam-hex and pipe pass with the same knot insertion, so only meshes with flipped patch
  orientations are affected.

All unit tests use uniformly refined data meshes, where every knot vector is symmetric, so the
flip cannot be seen. The report's claim "flipped patch orientations ... tested" holds only for
symmetric knots.
Fix: in the `NURBSExtension(const Mesh*, const Array<const NURBSPatch*>&)` constructor, flip the
representative knot vector when the representative patch's direction is negative in
`edge_to_ukv`, or check the knot vectors of all patches that share an edge. Alternatively, build
both meshes from the parent's unique knot vectors and orientations. Add a test with an asymmetric
knot insertion (for example `KnotInsert` with {0.17, 0.31}) on square-disc and two-cubes-rot, for
`[NURBSInterp]`, `[NURBSTransfer]` and `[NURBSSubMesh]`.

## Should fix
### S1. Parallel boundary-selection check only compares counts  (confidence: high; verified: no, code reading)
`nurbs_submesh.cpp:153-188`. `ParNURBSExtension` has no boundary-element-to-patch map, so in
parallel the check is only "number of selected boundary elements == number in the selected boundary
patches". Here is a selection that passes but is not whole patches: one element of selected patch A
gets another attribute, and one element of an unselected patch B gets the selected attribute.
The class doc (nurbs_submesh.hpp, "Other selections are rejected with an error") claims more than
the code checks.
Fix: check per boundary element, using the boundary element's parent face → element → patch
(`GetElementPatch` is available in parallel) and the face's position in the patch. At least, change
the doc to say what is checked.

### S2. Default solver tolerance 1e-14 with print level -1: no convergence reports  (confidence: medium)
`fem/nurbs_transfer.hpp:89`, `rel_tol = 1e-14`, `print_level = -1`. The CG/GMRES inside the
L2 projection and the backward operators may not reach 1e-14: this is not reachable in a float
build, and is hard on ill-conditioned meshes such as pipe. With print level -1 nothing is printed,
and the operators return the result after `max_iter` without a warning. Suggest a default of about
1e-12, and `MFEM_WARNING` or `MFEM_VERIFY(GetConverged())` in the operators' `Mult`, or at least a
documented getter.

### S3. "G is integrated exactly" is false for rational bases; the order formula is not general  (confidence: high)
`nurbs_transfer.hpp:52` and `nurbs_transfer.cpp:528`. With non-unit weights, the domain and range
bases (and det J) are rational, so Gauss rules do not integrate them exactly. Also,
`order = p_h + 2 p_l + dim - 1` uses the range *space* order. The Jacobian degree depends on the
range *mesh* order: per direction the integrand degree is p_h + p_l + (dim·p_g − 1), with p_g the
mesh order. With p_l = p_g, this exceeds the code's order when p_l ≥ 4 in 3D (and p_l ≥ 3 in 2D).
Fix the doc ("exact for polynomial B-splines on a mesh of order ≤ …"), and use the order of the
range mesh nodes for the Jacobian term.

### S4. `TrueBackwardOperator` always builds the mixed mass matrix  (confidence: high)
`nurbs_transfer.cpp:667-668`. `BuildMassMatrices()` assembles M *and* G. G is the expensive
sub-cell quadrature, and the backward INTERPOLATION paths never use it (only M in the general case,
nothing in the SameDofs case). Split this into `BuildMassMatrix()` and `BuildMixedMassMatrix()`.

### S5. Periodic NURBS spaces are silently accepted  (confidence: medium)
`NURBSGridTransfer`, `NURBSSubMesh` and `GetLinearNURBSMesh` do not support `ConnectBoundaries`
(report, open question 4). Only `nurbs_ex1p -lin` rejects such spaces. Add
`MFEM_VERIFY(ext->GetMaster().Size() == 0, ...)` in `NURBSSpaceInfo::Init` and the submesh ctor.

### S6. `ParMesh(const ParFiniteElementSpace&, Mesh&)`: API shape and doc  (confidence: medium, opinion)
`mesh/pmesh.hpp:361`.
- Opinion: this is a special-purpose (low-order refined NURBS) partitioning, and making it a
  `ParMesh` constructor that takes a space as its first argument is surprising. A
  `ParMesh(comm, mesh, ParMesh::GetDofCompatiblePartitioning(...).GetData())` call or a named static
  factory would make the intent clear.
- Observation: the doc does not say that `lor_mesh` cannot be partitioned again (ParMesh takes
  over its patch topology, as the report's "lessons" note).
- Observation: `pmesh.cpp:119` says "must be a scalar NURBS space", but vector spaces are accepted.
  Say "a NURBS space".

### S7. `NURBSPatchEvaluator` with partly active DOFs returns garbage silently
`mesh/nurbs_interp.cpp:62-71`. Without global weights, inactive DOFs get weight 0. `CalcShape`
then divides by a wrong sum, which may be 0. The header documents this, but the "requires all
active" VERIFY of commit 0fa1c09c0 was removed in 31c273b8e. Add
`MFEM_ASSERT(weights(dofs[i]) > 0, ...)` in `CalcShape`.

## Nits
### N1. Test tag string
`test_pmesh.cpp` (165c5b60d) uses `"[Parallel], [ParMesh], [NURBS]"`: commas and spaces between
the tags. Use `"[Parallel][ParMesh][NURBS]"`. The test name `ParMeshDofCompatiblePartitioning` is
not a phrase (B22).
### N2. Docs
- New miniapps are not listed in `doc/CodeDocumentation.dox` (written rule 0.10).
- `nurbs_bdr_proj(p)` have no `-p/--send-port` option (A14).
### N3. Long lines
astyle 3.1 is clean on all new files. A few lines exceed 80 columns: nurbs_transfer.cpp (4),
nurbs_submesh.hpp (1), nurbs_bdr_proj(p).cpp (4 each), test_nurbs_transfer.cpp (6),
test_nurbs_interp.cpp (2).
### N4. Domain submesh in 1D
The class doc says "2D and 3D only", but a 1D domain submesh is not rejected
(nurbs_submesh.cpp:123 checks only boundary submeshes).
### N5. Two deep copies of the patch topology
`ext->GetPatchTopology()` deep-copies the patch topology twice in the submesh ctor (lines 117 and
130). Use `topo.Dimension()`.
### N6. Interface attribute
`iface_attr` uses `topo.bdr_attributes.Max()+1`, not the parent mesh's boundary attributes
(nurbs_submesh.cpp:227). The doc says "max(parent boundary attributes) + 1". This can collide if
the user has changed the parent's boundary attributes.
### N7. Parent lifetime and cost
- `NURBSSubMesh`/`ParNURBSSubMesh` keep a non-owning `parent_`. Say in the doc that the parent must
  outlive them (B7).
- `Transfer` rebuilds two evaluators, the DOF map and three global gathers on every call. Fine at
  the intended sizes. Mention the cost or cache the map.
### N8. `GetBdrElementPatch(be)`
nurbs.hpp:1213 is only valid in serial: `bel_to_patch` is empty for `ParNURBSExtension`. Add an
`MFEM_ASSERT` or a doc note.
### N9. Behaviour change in `ParNURBSExtension(parent, par_parent)`
The ctor (nurbs.cpp:5886) now copies the global `partitioning` into every NURBS space extension.
This changes existing objects: O(global NE) memory per space. It is needed for
`GetDofCompatiblePartitioning`, but deserves a comment.

## Names
| current | suggested | reason |
|---|---|---|
| `NURBSGridTransfer(ho_fes, lo_fes)` params, `data->ho/lo` | `dom_fes`/`ran_fes` or `src`/`dst` | the doc says the range can have any order; "lo" means "range" here |
| `ParMesh(const ParFiniteElementSpace &ho_fes, Mesh &lor_mesh)` | static `ParMesh::MakeDofCompatible(...)` | the ctor overload hides a special partitioning |
| `nurbs_interp.cpp` (also holds `GetBdrPatchDofs`, linear mesh) | ok; or `nurbs_eval.cpp` | minor |
| `GetParentPatchIDMap` | `GetParentPatchIds` | it is an array, not a map (it does mirror `SubMesh::GetParentElementIDMap`, so it is acceptable) |

## Good
- Everything is opt-in. Existing `SubMesh`, `InterpolationGridTransfer` and the
  `L2ProjectionGridTransfer` classes are unchanged. The reason for a separate submesh class is
  documented in the header.
- Parallel design is consistent: every collective call is reached by all ranks (whole-patch checks
  use Allreduce before `MFEM_VERIFY`; the empty selection is decided from global topology). Empty
  ranks work (verified).
- The parallel transfer handles independent partitions with a permutation, and builds
  HypreParMatrix objects correctly (local rows, then Pᵀ G).
- Thorough tests (serial = parallel exactly, round trips, convergence rates) with reusable helpers.
  CMake/makefile/ctest/.gitignore/CHANGELOG wiring is complete.
- Commit messages give provenance and reasons; the report is honest about limits (O(global DOFs)
  memory, no negative tests without exceptions).

## Notes / open questions
- O(global DOFs) data on every rank in the transfer and the submesh. Acceptable for now; documented.
- The `GetDofCompatiblePartitioning` claim (the lowest common rank gives the same owners) holds when
  every low-order element is a span between consecutive control points and the high-order order is
  ≥ 1. I checked the argument; the doc could state this assumption.
- Negative (abort) tests are missing because `MFEM_USE_EXCEPTIONS` is off. Consider
  `#ifdef MFEM_USE_EXCEPTIONS` tests with `REQUIRE_THROWS`.
