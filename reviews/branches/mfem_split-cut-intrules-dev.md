# Review: mfem/split-cut-intrules-dev
Base: merge of mfem/split-elements-dev @ ab1491aa1 and mfem/linear-cut-intrules-dev @ 21856bec5
(merge 0f42cdb1f); own commits: 8 (81e209799..b6ae78162) + merge resolution; size (net
0f42cdb1f..b6ae78162): 8 files, +1066/-106.
Purpose: extend `LinearCutIntRules` to segments/squares/cubes whose level set is linear on each
sub-simplex of the GetSplitRule split (H1Split/H1SplitReduced GridFunctions). Add the serial
miniapp `miniapps/shifted/lsf_split_integral` (disk/ball volume and area, conservation check).
Verdict: ready after small fixes (correct and well tested; mostly cost and duplication)
Counts: bug 0, should fix 2, nit 5

Merge 0f42cdb1f: the only conflict was CHANGELOG, resolved by keeping both entries in order.
tests/unit/CMakeLists.txt lists both new test files. Clean.

Checks done: per-sub-simplex cutting reuses the verified simplex code (see the
linear-cut-intrules review), with index offsets (fem/intrules_cut.cpp `CutSimplex`). The
split sub-simplices use the same vertex order as `IntegrationRules::GetSplitRule`, so an
uncut element gets the same points as GetSplitRule, as documented. A cut through the element
centre (phi=0 at a split vertex) was traced by hand on a square: the cut length is right and
the degenerate pieces are skipped. Tests built and run (serial, debug): all
`[CutIntegrationRules]`, `[SplitElements]` and `[SplitRules]` tests pass (760k assertions, 17
cases). Parallel test not run. astyle clean. Miniapp wired into makefile (SEQ_MINIAPPS,
clean), CMake (+ test with -no-vis) and .gitignore. CHANGELOG has a library entry and a
miniapp entry.

## Bugs
none

## Should fix
### S1. Surface weights locate each point by searching all sub-simplices with a tolerance
fem/intrules_cut.cpp:2233-2275 @ b6ae78162. `GetSurfaceWeights` inverts all sub-simplex
matrices (24 `CalcInverse` calls on a cube) on every call. It then finds, for each point, the
sub-simplices that contain it within `tol_1`, and takes the one with the largest gradient.
The argument in the comment holds for points exactly on a shared face. But a point of a sliver
cut face within `tol_1` (1e-12) of a split face is also accepted by the neighbour, and if the
neighbour's gradient is larger, the neighbour's normal direction is used. This is a low-impact
edge case (confidence: low that it matters in practice). It is also an extra design cost.
Since this class builds the surface rule itself, it could record the sub-simplex of each
surface point in `GetSurfaceIntegrationRule` (e.g. a member `Array<int>`, valid for the last
element/rule), or precompute the inverses once in `SetSplit`, which depends only on the
geometry. At least move `CalcInverse` of `A` into `SetSplit`: A depends only on `split_pts`.
### S2. The linearity check costs 159 coefficient evaluations per call on a cube
fem/intrules_cut.cpp:1924-1948 @ b6ae78162. Each call does 15 vertex evaluations plus
24 x 6 sub-simplex edge midpoints, many of them duplicates (shared edges). The miniapp makes 4
calls per element (volume +, volume -, surface rule, surface weights), so about 600
evaluations per hex. Deduplicate the edges (one table per geometry in `SetSplit`), and/or make the check
optional (debug-only or a setter). Also, as in the base branch, the check is edges-only (see
linear-cut-intrules S1). For split elements it does catch Q1 level sets, because the
sub-simplex diagonals see the bilinear term, which is good.

## Nits
### N1. Third copy of the split geometry
`SetSplit` (fem/intrules_cut.cpp:~1826-1898) repeats the split of
`IntegrationRules::GetSplitRule` (fem/intrules.cpp) and of `fe_split.cpp`. The comment
"as in GetSplitRule" relies on these staying in sync. A shared helper (e.g.
`Geometry`/`GeometryRefiner`-level `GetSplitSimplices(geom, pts, simplices)`) would remove the
duplication.
### N2. Miniapp flag pair
lsf_split_integral.cpp:78: `-reduced/-split`. MFEM pairs are `-x/-no-x` (A14). Use
`-reduced/-no-reduced`, or keep the pair but name both forms in the help text (already done).
### N3. Miniapp missing from the documentation index
doc/CodeDocumentation.dox has no entry for the miniapp (written rule 10). `lsf_integral` has
none either, so this is consistent with the neighbour.
### N4. Miniapp hard-codes the conservation tolerance
lsf_split_integral.cpp:209: `cons_tol = 1e3*eps`. This is fine as a regression guard; add a
comment that it is round-off from summing about 100-1000 sub-simplex weights.
### N5. `split_geom` default initialiser
The new members mix in-class initialisation (`split_geom = Geometry::INVALID`) with
constructor init. This is fine in C++11 (consistency nit only).

## Names
| current | suggested | reason |
|---|---|---|
| `vert_ls` | `split_vert_ls` | now holds values at all split vertices, not only element vertices |
| `CutSimplex(sv, off)` | ok | clear |
| `lsf_split_integral` | ok | parallels `lsf_integral` |

## Good
- Clean generalisation: the simplex cutter is reused per sub-simplex with offsets, and the
  public API is unchanged.
- The surface-weight comment explains why the largest gradient is chosen (a level set that is
  zero on a whole sub-simplex).
- Tests: exactness on box/plane/saddle cuts, uncut = GetSplitRule, a cut along a split face,
  a curved split element, serial and parallel mesh conservation.
- The miniapp fails (exit 1) when conservation is lost, so CTest really checks something.

## Notes / open questions
- The miniapp rebuilds the space after each refinement (split spaces are not nested). This is
  correct and commented.
