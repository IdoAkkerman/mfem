# Review: nurbs-periodic-smooth
Base: edf39a4fa; own commits: 5 (d77094f9c, 877ab1f6d, a9ce2110e, 186383774, 32f39b661);
size: 7 files, +1651/-90 (mesh/nurbs.{hpp,cpp}, nurbs_ex1{,p}.cpp, miniapp CMake/makefile,
tests/unit/mesh/test_nurbs.cpp).
Purpose: opt-in C^{p-1} periodic NURBS spaces (`ConnectBoundaries(master, slave, true)`:
unclamped knots + p identified control-point layers), `-psm` in nurbs_ex1/ex1p, and exact
field transfer by knot insertion (`NURBSExtension::KnotInsertionTransfer`) (job L2/L2b).
Verdict: ready after small fixes — the math and dof identification are correct and well
tested; but a saved smooth-periodic GridFunction reloads silently as a C^0 space, and there
is no CHANGELOG entry.
Counts: bug 1, should fix 4, nit 6

## Bugs
### B1. Save/Load of a smooth periodic space reloads it as a C^0 periodic space  (confidence: high; verified: yes)
fem/fespace.cpp:4564-4570 and 4922-4930 @ 32f39b661 (not changed by the branch, but the branch
makes them wrong). `FiniteElementSpace::Save` writes `NURBS_periodic` + master/slave only;
`Load` calls `nurbs_ext->ConnectBoundaries(master, slave)`, i.e. `smooth = false`.
Verified: ran the branch's own build of `nurbs_ex1 -m meshes/square-nurbs.mesh -r 4 -o 3 -pm 1
-ps 2 -psm` (in review-branches-build/nurbs/periodic/). `sol.gf` holds 304 values; reloading
it with `GridFunction(&mesh, istream)` gives a space with 342 dofs, `Size() == 342`, and no
error (it reads past the end of the data). So GLVis (`-vis`, or `glvis -m refined.mesh -g
sol.gf`) and any restart from file show garbage. Same for the parallel `sol.<rank>` files of
nurbs_ex1p. Fix: write a marker when `NURBSext->IsPeriodicSmooth()` (e.g. a new section
`NURBS_periodic_smooth` with the same master/slave payload) and call
`ConnectBoundaries(master, slave, true)` for it in `Load`; add a save/load round-trip test.
At minimum `MFEM_VERIFY(!NURBSext->IsPeriodicSmooth(), ...)` in `Save`.

## Should fix
### S1. No CHANGELOG entry  (all commits)
New public API (`KnotVector::MakePeriodic/IsPeriodic`, `ConnectBoundaries(.., bool smooth)`,
`IsPeriodicSmooth`, `KnotInsertionTransfer`) and a new miniapp option, but CHANGELOG is not
touched (C-level MFEM convention for new features).

### S2. `KnotInsertionTransfer` is wrong for rational (non-unit-weight) spaces, silently  (confidence: high by reading; verified: no)
mesh/nurbs.cpp `NURBSExtension::KnotInsertionTransfer` @ 186383774. Boehm insertion is applied
to the plain coefficients. For a rational space u = sum c_i w_i N_i / W, the correct transfer
inserts on (c_i w_i) and w_i and divides. The periodic path is safe (smooth periodicity
verifies weights == 1), but the clamped path accepts any extension, e.g. an isoparametric one
(`order = -1`, mesh weights) or one loaded with `NURBS_weights`. Add
`MFEM_VERIFY` that both extensions have unit weights (tolerance like fespace.cpp:4529), or
transfer in homogeneous form; state it in the Doxygen of nurbs.hpp.

### S3. Off-flag of `-psm` breaks the `-x`/`-no-x` convention  (A14)
miniapps/nurbs/nurbs_ex1.cpp:206 and nurbs_ex1p.cpp:171 @ 877ab1f6d use
`"-psm", "--periodic-smooth", "-pc0", "--periodic-c0"`. Use `"-no-psm",
"--no-periodic-smooth"`. The help text "Use C^{p-1} (smooth) or C^0 periodic BCs." is fine.

### S4. Leftover `ConnectBoundaries2D/3D` wrappers and the `&& !periodic_smooth` loop  (clarity)
mesh/nurbs.cpp @ d77094f9c: `ConnectBoundaries2D` and `ConnectBoundaries3D` now only call
`ConnectBoundaries1D`, which is no longer 1D-specific (it applies `GetBoundaryDofPairs` for any
dim). Replace the three by one `ConnectBoundaryPair(bnd0, bnd1)` (protected, so no API break)
and drop the dimension `switch` in `ConnectBoundaries()`. Also
`if (periodic_smooth) { ConnectBoundariesSmooth(); } for (...; i < master.Size() && !periodic_smooth; ...)`
reads like a bug at first glance; write `if (...) {...} else { for ... }`.

## Nits
### N1. Exact `weights(i) == 1.0` in `ConnectBoundariesSmooth` (d77094f9c)
Use the same 5e-14 tolerance as `FiniteElementSpace::Save` (fem/fespace.cpp:4529); weights read
from file or copied from a parent may differ by round-off.
### N2. State after a failed `ConnectBoundaries(.., true)`
`periodic_smooth = smooth` is set before `ConnectBoundariesSmooth()` runs its checks; with
exceptions on, a failed check leaves the extension flagged smooth with some knot vectors
unclamped and `d_to_d` half built. Harmless without exceptions (abort). Set the flag after
success, or document "object unusable after an error".
### N3. `FindPatchFace` cost
Rebuilds a hash map of all dofs of every patch for each of the 2*npairs calls
(O(npairs * total dofs)). Fine for the supported single-patch-per-direction meshes; a comment
saying so would help.
### N4. Duplicated Boehm insertion
`BoehmInsertKnot` (anonymous namespace, 186383774) duplicates the insertion in
`NURBSPatch::KnotInsert`; reuse is awkward because the latter uses `GetSpan` on a clamped
`KnotVector`. Acceptable; add a one-line why-comment.
### N5. Debug-only compatibility block uses `mfem::out` + `mfem_error` (A10)
Moved, not new (from the old ConnectBoundaries2D/3D), so not required; while touching it,
`MFEM_VERIFY` with a streamed message would be shorter.
### N6. Error message prefixes
New messages mix `"NURBSExtension::ConnectBoundaries: ..."` with
`"KnotInsertionTransfer: ..."` (no class) and `"Bdr 0 not found"` (copied). Minor (C5).

## Names
| current | suggested | reason |
|---|---|---|
| `KnotVector::MakePeriodic()` | `Unclamp()` or keep + alias | it changes only the knots (ghost knots); the dof identification is done elsewhere. "Periodic" on a knot vector is OK but "unclamp" says what it does. Optional. |
| `-pc0/--periodic-c0` | `-no-psm/--no-periodic-smooth` | A14 |
| `ConnectBoundaries1D` (now dim-independent) | `ConnectBoundaryPair` | name no longer matches content (S4) |
| `KnotInsertionMatrix` (local) | `KnotInsertionMatrix1D` | it is per direction |

## Good
- Clean opt-in: default `smooth = false`; the C^0 code was refactored to `GetBoundaryDofPairs`
  with the same assignment order (`d_to_d[dofs0[i]] = d_to_d[dofs1[i]]` sequentially), and the
  report's byte-identical output check against edf39a4fa is credible from the code.
- Layer identification is correct for both master sides: side 0 gives l <-> ncp-ord+l = N+l,
  side 1 gives N+p-1-l <-> p-1-l; tangential correspondence reuses the C^0 pairing, so okv/kvdir
  orientation is handled; union-find handles corners of fully periodic patches.
- Unwrapping in the transfer is right: window t_{p-2N}..t_{p+3N} keeps all insertions
  (images at -L, 0, +L) more than p spans from the ends; fine control point j maps to window
  index (index of knot a) - p + j; coarse class = window index mod N.
- Strong guards (refine/elevate/coarsen/knot-insert/new extension from a smooth parent, geometry
  extension, N <= p, shared unique knot vector) with a `MFEM_USE_EXCEPTIONS` test; serial,
  H2-convergence and `[Parallel]` tests, sample runs in both CMake and makefile.
- Periodic `KnotVector::Flip` is consistent with unclamping the flipped clamped vector, so
  comprehensive (possibly flipped) and unique knot vectors agree.

## Notes / open questions
- Mesh refinement after building the space is not guarded in `FiniteElementSpace::Update`
  (same as the C^0 path; documented in L2-REPORT). Worth an `MFEM_VERIFY` in the follow-up.
- Only single-patch-per-periodic-direction meshes are supported (beam-hex fails with a clear
  error). Documented in the Doxygen of `ConnectBoundaries`.
- Parallel: `ParNURBSExtension` copies `periodic_smooth` and swaps the (unclamped) knot vectors;
  shared dofs come from element-dof connectivity, so p-deep identification across ranks works.
  Not re-run here; the report's np = 1, 3, 4 tests cover strip partitions with the seam across
  ranks (medium confidence from reading).
- Verification artefacts: /hdd/ido/fork/tudship-wt/review-branches-build/nurbs/periodic/
  (load.cpp, sol.gf, refined.mesh), built against the existing branch build
  /hdd/ido/fork/tudship-wt/nurbs-periodic-smooth-build (read only).
