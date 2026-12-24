# Review: nurbs-redesign
Base: tudship-next @ f96125b0e; own commits: 10 (8cf9adea1..279f63d5d, linear); size: 129 files, +12610/-169.
Purpose: a second NURBS core (`mesh/nurbs/`, `fem/nurbs/`, namespace `mfem::nurbs`) next to `NURBSExtension`, and the **default** for NURBS files (job decision 1). Covers H1, H(curl), H(div), L2, parallel boxes and NURBS SubMesh (milestones 1-7 of `nurbs-redesign/IMPLEMENTATION.md`).
Verdict: **needs work**. The core is well built and well tested on the paths it was checked against (ex1/3/4/5). But with the new core on by default, several standard integrators silently give wrong results on rational geometry (B1, verified). The rename `IsNURBS()` → `IsAnyNURBS()` also missed callers (B2).
Counts: bug 2, should fix 9, nit 8

Coverage: read in depth: the shared-class diffs (`mesh.hpp/.cpp`, `fespace.*`, `pfespace.*`, `pmesh.*`, `eltrans.*`, `fe_base.*`, `gridfunc.cpp`, `bilininteg.cpp`, `fe_coll.*`, `transfermap.*`, `submesh.cpp`); `mesh/nurbs/{knots,orientation,transfer1d,spec}.*`; `mesh/mesh_nurbs_core.cpp`; `mesh/pmesh_nurbs_core.cpp`; `fem/nurbs/elements.hpp`, `space_ext.hpp`; every 2-line example/miniapp/test edit; build/test wiring.
Only skimmed or not read: `mesh/nurbs/mesh_ext.cpp`, `patch.cpp`, `legacy.cpp`, `tensor.cpp`, `fem/nurbs/elements.cpp`, `space_ext.cpp`, `space_ext_derham.cpp` (the stitching and orientation tables of H(div)/H(curl)), `submesh_nurbs_core.cpp`, `nurbs_lagrange.cpp`, and the bodies of the 4 new test files.
Verification: I linked small programs against the job's own build of the branch head (`/hdd/ido/fork/tudship-wt/nurbs-redesign-build/libmfem.a`). Sources are in `/hdd/ido/fork/tudship-wt/review-branches-build/redesign/` (t.cpp, t2.cpp, t3.cpp, tp.cpp). astyle 3.1 with `config/mfem.astylerc` leaves all 112 changed C++ files unchanged.

## What the many small edits are
- **`IsNURBS()` → `IsAnyNURBS()`** in 16 examples, 8 miniapps and 2 tests: ex3p–ex30, ex6, ex9, ex14, ex15, ex17, ex21, ex41, mandel, mondrian, shaper, volta, tesla, maxwell, mesh-explorer, performance/ex1p, test_pa_coeff, test_quadf_coef, and `linearform.cpp:113`. `Mesh::IsNURBS()` still means "old core" (`mesh.hpp:1469`). A default-loaded NURBS mesh now answers `IsNURBS() == false`. These call sites use the test to mean "NURBS → refine and `SetCurvature()`".
- **`Mesh(file, 1, 1)` → `Mesh(file, 1, 1, true, NURBSCoreType::Old)`** in every `miniapps/nurbs/*` app, rbvms/rbvms-ls, reflector and the fluids rbvms. In the tests it covers test_nurbs (15×), test_physhessian, test_calchessian, test_calcdvshape and test_transfer. These are the users of the old API (`NURBSext`, `DegreeElevate`, `KnotInsert`).
- My judgement: the break is real. It follows from user decision 1 (new core on by default), so it is justified in principle. It is **not complete** (B2, S2), and the chosen name split is error-prone (S1).

## Bugs
### B1. Scalar integrators ignore `RATIONAL_VALUE`: wrong results on rational NURBS meshes by default (confidence: high; verified: yes, with test programs)
`fem/nurbs/space_ext.cpp:222`, `fem/fespace.cpp:2766` @ 279f63d5d.
- The default H1 NURBS space (`NURBSFECollection`, `Mesh::NewNaturalFECollection`) is rational with map type `RATIONAL_VALUE`: u = û/W.
- Only these were ported to `CalcMappedRefDShape`/`CalcPhysShape`: `DiffusionIntegrator::AssembleElementMatrix(2)`, a few `GridFunction` gradient routines and the `CalcPhys*` functions.
- Every integrator that calls `el.CalcShape(ip, …)` / `el.CalcDShape(ip, …)` directly now computes with û instead of û/W, with no warning. By reading, this includes:
  - `BoundaryLFIntegrator` (`lininteg.cpp:163,197`), and the other boundary LF integrators at lines 236-503;
  - `ConvectionIntegrator` and `GroupConvectionIntegrator` (`bilininteg.cpp:1562,1603`);
  - `GradientIntegrator` (870);
  - `DiffusionIntegrator::AssembleElementVector` (1136) and `ComputeElementFlux` (1223);
  - `VectorDiffusionIntegrator` (3246, 3332), `ElasticityIntegrator` (3418, 3503);
  - the DG face integrators.

Measured on default-loaded meshes, after one refinement, with the natural space of degree 2:

| test | new core | old core / exact |
|---|---|---|
| disc-nurbs: ∫∂Ω 1 via `BoundaryLFIntegrator`·x(=1) | 16.0 | 17.77 |
| square-disc-nurbs: same | 5.131 | 5.257 |
| disc-nurbs: ‖C·1‖∞, `ConvectionIntegrator` (should be 0) | 5.8e-2 | 2e-16 |
| square-disc-nurbs, vdim 2: ‖A·t‖∞ for a rigid translation t, `ElasticityIntegrator` | 0.70 | 0 |
| same, `VectorDiffusionIntegrator` | 0.35 | 0 |

`DomainLFIntegrator` and `MassIntegrator` are correct (they use `CalcPhysShape`).
- ex1 passes because it uses only Diffusion + DomainLF. Any Neumann condition, convection or elasticity on disc/pipe/ball/square-disc gives a wrong answer.
- Fix: either (a) audit and port every scalar integrator that uses reference shapes (use `CalcPhysShape`/`CalcMappedRefDShape`) and add a test per integrator on a rational mesh; or (b) until then, have integrators that do not support `RATIONAL_VALUE` stop with an `MFEM_VERIFY`. A guard in `BilinearFormIntegrator`/`LinearFormIntegrator` dispatch is enough. Option (c), a non-rational default, would lose the isogeometric property and is not recommended.

### B2. The rename is incomplete: `examples/{sundials,hiop,petsc,pumi}` still test `mesh->NURBSext` (confidence: high for petsc/ex6p, medium for the others; verified: no, those TPLs are not built)
Their main-example twins were changed to `IsAnyNURBS()` because, per the report, "20 of them aborted" otherwise. Not changed:
- `examples/sundials/ex9.cpp:247`, `sundials/ex9p.cpp:363`, `hiop/ex9.cpp:301`, `hiop/ex9p.cpp:339`, `petsc/ex9p.cpp:278`. All have `disc-nurbs` sample runs in their headers. They now skip `SetCurvature()` and run DG on a new-core mesh. Interior face transformations are not supported there, which is the same failure ex9 had.
- `examples/petsc/ex6p.cpp:111-116`: the NURBS branch is skipped, then `mesh->EnsureNCMesh()` hits `MFEM_VERIFY(!IsAnyNURBS(), "Cannot convert a NURBS mesh to an NC mesh…")` (`mesh.cpp:11983`). This aborts on any NURBS input.
- `examples/petsc/ex2p.cpp:140,178` and `pumi/ex2.cpp:262,371`: silent change of method, as for ex2 (S1).
- `miniapps/meshing/mesh-explorer.cpp:1449-1457`: the HDF5 save option is no longer offered for NURBS meshes (see S2).

Fix: apply the same edit (`IsAnyNURBS()`, or `NURBSCoreType::Old` where the old API is used). Then grep `NURBSext\b|IsNURBS()` over `examples/*/`.

## Should fix
### S1. `IsNURBS()` now answers false for NURBS meshes (API design)
`mesh.hpp:1462-1469`, `fespace.hpp` (`IsAnyNURBS`).
- Observation: 93 call sites keep `IsNURBS()` with the meaning "old core". The report says ex2/ex2p/ex12p/ex28p now solve a different discrete problem on NURBS meshes, with no message (`ex2.cpp:88,113`).
- Opinion: the name now says the opposite of what a user expects, and user code breaks silently.
- Better: `IsNURBS()` = either core (what users mean). Callers that need the old extension test `NURBSext`/`NURBSExt()` directly, or a new `HasLegacyNURBSExtension()`. Most of the 93 call sites already dereference `NURBSext` right after the test. At least decide the open question of the ex2 family (report option (b)/(c)) instead of leaving the silent change.

### S2. `Mesh::SaveNURBSHDF5` aborts on every default-loaded NURBS mesh
`mesh_hdf5.cpp:259` (`MFEM_VERIFY(NURBSext, …)`). The HDF5 test was moved to `NURBSCoreType::Old` (`test_nurbs.cpp:169-178`), so nothing covers the default path. Fix: print through `Printer()` (which already handles the new core, `mesh.cpp:12669`) and test HDF5 round trip on the new core.

### S3. `nurbs::TransferOperator` has the same name as `mfem::TransferOperator`
`fem/nurbs/space_ext.hpp:236` vs `fem/transfer.hpp:661`. Inside `namespace nurbs` an unqualified `TransferOperator` silently means the other class. This is a trap with `using namespace`. Suggest `nurbs::KnotTransfer` or `nurbs::RefinementTransfer` (A5/C11: names should say what the thing is).

### S4. Library docs cite job-internal notes
22 header comments cite "decision N of the user" or `DESIGN.md` (e.g. `mesh.hpp:55`, `fem/nurbs/elements.hpp:29,109`, `space_ext.hpp`). `nurbs-redesign/DESIGN.md` is not part of MFEM's documentation, and "the user" means nothing to a reader of `mesh.hpp`. State the rule itself instead (rule 0.7).

### S5. One fact, three owners (DESIGN principle 1)
- The geometry spec lives in `Mesh::nurbs_geom` (`mesh_nurbs_core.cpp:312`), in the Nodes space's `SpaceExtension::spec`, and in the weights space's spec. `NURBSCoreUniformRefinement` must update all of them by hand (`*nurbs_geom = fine_geom` plus two `Update()` calls).
- `SpaceExtension` also stores `class_knots` and `Patch` knot vectors. `spec.hpp` says the knot vectors are "never stored". The reason (describing the old space after refinement) is valid; the doc should say so.
- Suggest `GetNURBSGeometrySpec()` returns `Nodes->FESpace()->GetNURBSCore()->Spec()`, and drop `nurbs_geom`.

### S6. Rational maps: quadrature-order estimates not adapted
DESIGN ("The rational branch has to define `OrderJ`, `OrderW` …") lists this as required. `eltrans.*` is unchanged there, so integration rules treat the rational map as a polynomial of the geometry degree. The report itself sees 1e-10 instead of 1e-14 on the rational disc. At least document it in `IsoparametricTransformation::SetWeights`, or add one extra order when `IsRational()`.

### S7. Parallel refinement builds the whole refined mesh on every rank
`pmesh_nurbs_core.cpp:153-194`. Each rank does `MakeNURBSCoreTopology(*fine…)` (a full serial `Mesh` with `FinalizeTopology`) plus a collective `ParMesh(MyComm, gtopo_mesh, part)` from it. Memory and time per rank are O(global elements) for each refinement, on top of the replicated global core. The report acknowledges this as a deviation from DESIGN ("the serial extension is the local piece"). Since this is now the default parallel NURBS path, the limit should be in the `ParMesh` Doxygen, not only in the report.

### S8. 1D transfer solve is dense
`transfer1d.cpp:104` converts the collocation RHS to a dense n×m matrix and solves every column over the full length: O(n·m) memory, O(n²·band) time per direction. Fine for tens of spans. Long knot vectors are realistic after a few refinements, since there is one knot class per direction for the whole mesh. For example, 4096 basis functions give a 134 MB temporary per call. Use the band structure: each column of E has p+1 nonzeros, and T is banded.

### S9. No CHANGELOG entry
A new default code path for every NURBS mesh, the new meaning of `-o` on NURBS meshes in ex1/ex1p/ex3/ex4/ex5, `NURBSCoreType`, and the new public `Mesh`/`FiniteElementSpace`/`FiniteElement` API all need an entry (rule 0.11).

## Nits
### N1. Build and wiring
- `.gitignore` has no `miniapps/nurbs/nurbs_lagrange` (rule 0.10).
- `tests/unit/CMakeLists.txt:95-98` lists the three `fem/test_nurbs_new_*` files inside the `mesh/` block.
- `fem/CMakeLists.txt` puts `nurbs/*` between `fe/fe_base` and `fe/fe_fixed_order`.
- The `makefile` DIRS line is over 80 columns.
### N2. Style
- 41 lines over 80 columns in the new core (21 in `space_ext_derham.cpp`, 11 in `space_ext.cpp`).
- Misaligned continuation lines in `test_nurbs.cpp:461,471` (astyle accepts them).
### N3. Pointless alias
`pmesh.cpp:127` `Mesh &mesh = mesh_in;`: the parameter is renamed only to be aliased back. Keep the old name.
### N4. Heap allocations in hot paths
- `FiniteElement::CalcMappedRefDShape` and `CalcMappedRefHessian` allocate `Vector R(dof)` and `DenseMatrix dR` per call (`fe_base.cpp:258`).
- `IsoparametricTransformation::EvalHessian` allocates `d2s` and `ds` per call (`eltrans.cpp:634`).
- `H1TensorElement` overrides the first, so only other `RATIONAL_VALUE` elements pay.
### N5. `InsertKnots` checks nothing
`transfer1d.cpp:270` does not check that the values are inside the domain or that multiplicity stays ≤ p+1. `Knots(int, const Vector&)` does not check multiplicity either. `MergedBreakpoints` does check, so only direct callers are exposed.
### N6. Update after every refinement, even without a transform
`FiniteElementSpace::Update` stops with "the NURBS space must be updated after each refinement" (`fespace.cpp:4512`) even when `want_transform == false`, where no transfer is needed.
### N7. `KnotMatch` mixes exact and tolerant comparison
Values are compared with a tolerance, multiplicities with exact `==` (`knots.cpp`, `KnotMatch`). Knots repeated with round-off (0.5 vs 0.5+1e-14) give "no match". The reader de-duplicates first, so this is low risk.
### N8. Duplicate `Load` overload
The 5-argument `Mesh::Load` is non-virtual and only forwards. The virtual 4-argument one now calls it. A derived class that overrides `Load(…4 args)` hides the new overload. Consider an `nurbs_core` member set before `Load` instead of widening every constructor.

## Names
| current | suggested | reason |
|---|---|---|
| `NURBSCoreType::{New, Old}` | `NURBSCore::{Patchwise, Legacy}` (or `Default`/`Legacy`) | "new/old" ages badly; the enum outlives the transition |
| `Mesh::IsNURBS()` (old core) / `IsAnyNURBS()` | `IsNURBS()` (any) / `HasLegacyNURBSExtension()` | see S1 |
| `Mesh::NewOldNURBSCoreCopy()` | `NewLegacyNURBSCopy()` | "NewOld" reads as a typo |
| `Mesh::GetNURBSCore()` → `nurbs::MeshExtension*`; `FiniteElementSpace::GetNURBSCore()` → `nurbs::SpaceExtension*` | `GetNURBSMeshExtension()` / `GetNURBSSpaceExtension()` | same name for two different types; the type is the extension, not a "core" |
| `nurbs::TransferOperator` | `nurbs::KnotTransfer` | S3 |
| `FiniteElement::CalcMappedRefDShape` | `CalcRefDShapeOfMapped` or doc as "reference gradient of the mapped shape" | the current name hides that it applies the rational quotient rule |
| `test_nurbs_new*.cpp`, tag `[NURBSNew]`, guards `MFEM_NURBS_NEW_*` | `test_nurbs_core*.cpp`, `[NURBSCore]`, `MFEM_NURBS_KNOTS` etc. | "new" goes stale once the old core is gone |

## Good
- The foundations are clean and small: `Knots` (open or clamped, plain value), signed quad/edge permutations computed from (n1, n2, o) (`orientation.cpp`, correct against `Mesh::GetQuadOrientation` conventions), `KnotMatch` with direction, and one interpolation-at-Greville routine for insertion, elevation and restriction. This matches DESIGN closely.
- Thin immutable elements with `GetFE()` loading nothing. The report has measured memory (4 B/el uniform, 369 B/el irregular).
- Parallel works with whole patches or boxes. A rank with no elements works: I checked `segment-nurbs` (1 element) at np 4, which assembled, solved and refined without error. The DOF groups come from the element ranks, so any partitioning works.
- Rational `IsoparametricTransformation`: one branch, no-op when `weights` is empty, Cartesian `GetPointMat` documented, and a Hessian by the quotient rule. `SetCurvature()` on a new-core mesh gives the same geometry as the old core (verified: disc area 25.1091 both).
- Extensive tests (old vs new to round-off, R T = I, exact sequence, parallel = serial for np 1–8). They are registered in CMake, and the makefile picks them up by wildcard. The report states the deviations honestly.

## Notes / open questions
- "Old path unchanged by default": with `NURBSCoreType::Old` the only behaviour change I found is the 1D `ParMesh::BuildLocalBoundary` fix (`pmesh.cpp:510`), which is correct. Non-NURBS code pays one `ClearWeights()` per transformation and one extra virtual call in `DiffusionIntegrator`/`CalcPhysDShape`. That is negligible.
- Files the new core cannot hold (NC patches, periodic, spacing formulas) silently stay on the old core. The same call site can then see `IsNURBS()` true or false depending on the file (S1 makes this worse).
- The nested-degree statement of DESIGN is wrong, as the report says. The report's open questions need the user: ex2 family, AMS/ADS for NURBS spaces, parallel copy matrix, and the old-core boundary-orientation bug.
