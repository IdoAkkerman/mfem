# Review: mfem/linear-cut-intrules-dev
Base: master @ b4e31481f; own commits: 5 (239949fd6..21856bec5); size: 5 files, +1197/-8.
Purpose: add `CutIntegrationRules::Region` (POSITIVE/NEGATIVE/BOTH), with `SetRegion`/`GetRegion`,
and `LinearCutIntRules`: exact cut-volume and cut-surface rules on segments, triangles and
tets for a level set that is linear in reference coordinates (works on curved meshes with a P1
level set). Algoim and MomentFitting reject regions other than POSITIVE.
Verdict: ready after small fixes (geometry verified correct; doc over-claims the linearity check)
Counts: bug 0, should fix 2, nit 4

Checks done:
- Tet subdivision (fem/intrules_cut.cpp:1978-2010 @ 21856bec5) verified numerically
  (script, 2e5 random level sets, including exact zeros at vertices). npos 1/3 case: corner
  tet + 3 corner tets + 4 octahedron tets. npos 2 case: two wedges, each split into 2 corner
  tets + a pyramid split into 2 tets. Sum of |vol| = 1/6 to 1e-16, so there is no overlap.
  The positive volume matches the closed form sum_i phi_i^3/prod(phi_i-phi_j) to 1e-13.
- Degenerate cuts: zero counts as positive. Cut points then land on vertices, and zero-size
  sub-simplices or faces are skipped by `zero_tol` (absolute, in reference coordinates, which
  is fine because those are O(1)). A face with phi=0 and phi<0 on both sides is reported by
  both neighbours; with phi>0 on both sides it is reported by neither. This is documented in
  the class Doxygen. `t = ls_i/(ls_i-ls_j)` cannot divide by 0, because the signs differ.
- Weights: volume pieces use |det A| times standard simplex weights. Surface pieces use the
  length (2D) or |cross| (3D). The surface weight factor uses Nanson
  (det J |J^{-T} n| / |n|), and the 1D point case gives 1. Correct.
- Tests (serial, debug) built and run: all `[CutIntegrationRules]` pass (17 cases together
  with branches 1, 2 and 4). A parallel conservation test exists (not run). astyle clean;
  test registered in CMake; CHANGELOG present.

## Bugs
none

## Should fix
### S1. The linearity check only checks edges, but the Doxygen says it "verifies" linearity
fem/intrules_cut.cpp:1846-1866 and fem/intrules_cut.hpp:751 @ 21856bec5. The check compares
the value at each edge midpoint with the average of the vertex values. A level set that is
linear on every edge but not inside passes. Examples: the cubic bubble l1*l2*l3 on a triangle,
or face/interior bubbles of P3+ GridFunctions on tets. For such a level set, the rules silently
integrate the planar interpolant. Either add one interior check (centroid, plus face centroids
in 3D), or reword the doc to "checks along the edges".
### S2. `GetSurfaceWeights` divides by a gradient norm that can be zero
fem/intrules_cut.cpp:2114 @ 21856bec5: `weights(i) = |J^{-T} g| / ref_norm`, with no guard
for `ref_norm == 0` (constant level set on the element). This is reached only if the caller
passes a non-empty `sir` for an uncut element, e.g. a rule built for another element or
another level set. Add `MFEM_VERIFY(ref_norm > 0, ...)`. Branch 4 adds exactly this check in
its rewrite, so this is fixed later in the chain; mention it only if this branch goes upstream
alone.

## Nits
### N1. More sub-simplices than needed
fem/intrules_cut.cpp:1962-1976 and 1978-1992. On the larger side, 2D uses 3 triangles
(through the uncut-edge midpoint) where 2 would do. 3D npos 1/3 uses 7 tets for the truncated
tet (a prism-like 6-vertex polytope), where 3 would do. Volume rules therefore have about
1.5-2.3x more points than needed. This is correct, but add a why-comment (symmetry? simplicity
of reusing the red-refinement pattern?) or reduce the count.
### N2. Every call evaluates the level set again
`GetVolumeIntegrationRule`, `GetSurfaceIntegrationRule` and `GetSurfaceWeights` each re-run
`EvalLevelSet` (nv + nv(nv-1)/2 coefficient evaluations) and `Subdivide`. This is fine, but
note the cost in the doc, or cache per `Tr.ElementNo`.
### N3. Sign rule depends on bit-identical vertex values
Zero counts as positive. If the level set is a FunctionCoefficient evaluated at physical
vertex positions, two neighbours may compute the shared vertex with different rounding, and
a cut along a mesh face can then be counted twice or not at all. A P1 GridFunction is immune.
Mention this next to the zero rule.
### N4. `SetRegion` is virtual, but no class overrides it
Algoim and MomentFitting verify the region only at use time. Either drop `virtual`, or
override it in those two classes so they fail at SetRegion time.

## Names
| current | suggested | reason |
|---|---|---|
| `LinearCutIntRules` | ok | matches `AlgoimIntegrationRules`/`MomentFittingIntRules` (the existing naming is itself mixed) |
| `Region::BOTH` | ok (or `ALL`) | fine; the doc explains that the rule is a union of both parts |
| `planar_tol` | `linear_tol` | it tests linearity, not planarity of a surface |

## Good
- The decomposition is simple and verifiably correct. Zero-size pieces are skipped instead of
  special-casing degenerate sign patterns.
- Very clear Doxygen on supported level sets, shared-face conventions, single precision and
  ownership.
- Tests cover exactness per region, divergence-theorem consistency, curved elements, mesh
  conservation including cuts along faces, and parallel runs.
- The Region switch is added without changing default behaviour; other implementations refuse
  unsupported regions.

## Notes / open questions
- The rules are "exact" in reference coordinates. On curved meshes, physical integrands with
  det J are only approximated (the doc states "in reference coordinates", OK).
