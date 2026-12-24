# Review: mfem/split-elements-dev
Base: mfem/split-intrules-dev @ bf03cfbb7; own commits: 5 (bf907054b..ab1491aa1); size: 10 files, +1360/-3.
Purpose: split linear (P1-on-sub-simplex) H1 elements on segments/quads/hexes
(`SplitLinearFiniteElement`, `H1Split_*Element`, `H1SplitReduced_*Element`) and the collections
`H1Split_FECollection(dim)` and `H1SplitReduced_FECollection`.
Verdict: ready after small fixes (math checked and correct; doc and robustness nits)
Counts: bug 0, should fix 2, nit 4

Checked by hand: the barycentric formulas in `SplitBarycentric`
(fem/fe/fe_split.cpp:89-160 @ ab1491aa1). On segment, square and cube they sum to 1, are 1 at
their own split vertex and 0 at the others, and the gradients match. `RefVertex` and `CubeFace`
match MFEM's reference numbering and `Constants<CUBE>::FaceVert`. The face-centre dofs are in
reference face order, as `FiniteElementSpace` expects (vertices, edges, faces, interior). The
3D face trace is the 2D split quad element, and the 2D edge trace is linear, so the spaces are
conforming. The face split is invariant under the square symmetries, so face orientation does
not matter. Tests built and run (serial, debug): `[SplitElements]` passes. These tests cover
conformity under all 4/24 orientation pairs, Poisson rates, FECollection::New round-trip, and
rejection of simplex meshes. A parallel test exists (MPI not run by me). astyle clean. CMake
updated; makefiles use wildcards. CHANGELOG entry present.

## Bugs
none

## Should fix
### S1. "Exact" integration holds only on affine elements
fem/fe/fe_split.hpp:49-52, fem/fe_coll.hpp (H1Split_FECollection doc), CHANGELOG @ ab1491aa1.
The docs say GetSplitRule "is exact for these elements". On bilinear quads or trilinear hexes,
the mass integrand contains det J and the stiffness integrand contains J^{-1} J^{-T} det J.
Neither is piecewise polynomial, so the rule is only accurate there. Add "on affine
(parallelogram/parallelepiped) elements", or "in reference coordinates". The tests use
Cartesian meshes, so they do not show this.
### S2. `DofForGeometry` aborts on other geometries, `FiniteElementForGeometry` does not
fem/fe_coll.cpp:1624-1636 and 1670-1682 @ ab1491aa1. `FiniteElementForGeometry` honours
`error_mode == RETURN_NULL`, but `DofForGeometry` calls `MFEM_ABORT` for TRIANGLE and others.
Some library paths query `DofForGeometry(Geometry::TRIANGLE)` unconditionally, e.g.
`ParFiniteElementSpace::GetGhostFaceDofs` (fem/pfespace.cpp:2340). That path is reached only
with non-conforming meshes, which are documented as unsupported, so this is not a bug today.
Other collections (e.g. `LinearFECollection`) return 0 for geometries without dofs. Either
return 0 for TRIANGLE/PRISM/PYRAMID (keeping the abort in `FiniteElementForGeometry`), or check
the mesh geometries up front. In both cases make sure simplex meshes are still rejected at
space construction (test_fe_split.cpp:~624). I have not checked which call throws there today.
(confidence: medium)

## Nits
### N1. CHANGELOG line wrap
CHANGELOG:37 @ ab1491aa1: "vertex averages). They support full" followed by "assembly on the
CPU". This is a reflow leftover; rewrap the paragraph.
### N2. Uniform refinement plus `fes.Update()` is not rejected
`NodalFiniteElement::GetLocalInterpolation` gives a nodal interpolation, not an exact
prolongation, because the split spaces are not nested. The docs say "AMR not supported", and
the miniapp in branch 4 rebuilds the space for this reason. Also say "uniform refinement plus
Update() interpolates, it is not exact".
### N3. Hot-path cost in `CalcShape`/`CalcDShape` (reduced variant)
These call `SplitVertexAverage`, which rebuilds small vertex lists for every point and every
lambda. This is fine for full assembly, but a short comment or a precomputed table would make
the intent clear.
### N4. Unused `Or` parameters
`DofOrderForOrientation` returns `{0}` or NULL without using `Or`. This matches existing
collections; fine.

## Names
| current | suggested | reason |
|---|---|---|
| `H1SplitReduced_FECollection` / `"H1SplitReduced"` | keep, or `H1SplitVertex_FECollection` | "Reduced" does not say what is reduced; the doc explains it. Optional. |
| `SplitBarycentric` | `CalcSplitBarycentric` | MFEM verb style for compute-into-outputs (B1). Optional. |

## Good
- The sort-by-distance-from-1/2 characterisation of the sub-simplex is compact and has a
  thorough comment. Tie-breaking is deterministic.
- Very strong tests: nodal basis, partition of unity, FD gradients, continuity across kinks,
  all face orientations, serial = parallel Poisson errors.
- Doxygen in the headers covers limitations (single geometry, no PA/device, not usable as
  mesh nodes).

## Notes / open questions
- Mixed quad/triangle meshes are rejected. A natural extension is to return the standard P1
  element on simplices, since GetSplitRule already returns the standard rule there.
