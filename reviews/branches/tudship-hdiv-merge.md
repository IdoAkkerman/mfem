# Review: tudship-hdiv-merge
Base: tudship @ c30dfc34c; own commits: 2 merge commits (2ebfa8e06, 838643cfc);
reviewed only the conflict resolutions (`git show --cc`) and the merged result
around them. Net diff vs c30dfc34c: 37 files, about +8 370 / -45 (all of it
comes from the merged branches, which are reviewed separately).
Purpose: bring rbvms-ls-hdiv-par-dev (H(div) RBVMS apps, split/cut rules,
split elements) and surface-weight-accuracy-dev into tudship.
Verdict: ready (both conflict resolutions keep both sides. No lost changes and no
stale names introduced by the merge.)
Counts: bug 0, should fix 0, nit 2

## Bugs
None.

## Should fix
None.

## Nits
### N1. Split rules are cached even when the simplex rule is user-set (confidence: medium; verified: no)
fem/intrules.cpp:1403-1456 @ 838643cfc. This is a new interaction between the two sides of 2ebfa8e06.
tudship (LLNL) added `IsUserSet()`, and its doc (fem/intrules.hpp:543-548) says
that user-set rules "can change after they are registered, so data cached from
them can go stale". `GetSplitRule()` (branch side) builds the square/cube split
rule from `Get(TRIANGLE/TETRAHEDRON, Order)` and caches it in
`SplitSquareIntRules`/`SplitCubeIntRules`. If a user calls `Set(TRIANGLE, p, ir)`
after the split rule was built, the split rule keeps the old copy. Nothing in the
repo does that today. Fix: either document this in the GetSplitRule doc
("built from the simplex rule at the first call"), or skip the cache when
`IsUserSet(sub_geom, Order)`.

### N2. Inherited build failure (not caused by this merge)
miniapps/nurbs/nurbs_ex24p.cpp:158,160 still uses `pmesh->NURBSext`. That member no
longer exists in `Mesh` (it is `NURBSExt()`, mesh/mesh.hpp:1390). It was already broken on
tudship c30dfc34c (and `NURBSext` was already gone from mesh.hpp there), so this is not a merge
error. small-fixes 3d9452347 fixes it. The other `mesh->NURBSext` uses
(examples/petsc, hiop, pumi, sundials, general/adios2stream.cpp:243,
miniapps/meshing/mesh-explorer.cpp:1449 under MFEM_USE_HDF5, rbvms-ls/supg-ls.cpp
which is not built) are also inherited and only build with optional packages.

## Checked hunks
- 2ebfa8e06 CHANGELOG: tudship entries (Nedelec delta fix, pyramid refinement)
  and the 4 branch entries (GetSplitRule, split elements, LinearCutIntRules,
  split LinearCutIntRules) are all present.
- 2ebfa8e06 fem/intrules.hpp: keeps `user_set_rules` (tudship), the three
  `Split*IntRules` arrays (branch), `mutable IntRuleLocks` (tudship, needed by
  `IsUserSet() const`), the `Set()` doc line and both new method docs.
- 2ebfa8e06 fem/intrules.cpp: `IsUserSet()` and `SplitIntegrationRule()` /
  `GetSplitRule()` sit next to each other. The auto-merged constructor
  (line 1139: `user_set_rules(Geometry::NUM_GEOMETRIES)`, lines 1174-1181:
  split arrays) and destructor (lines 1485-1487) have both sides. The locks in
  `GetSplitRule` still work with tudship's `Get()`: the sub-rule is fetched before
  the lock is taken.
- 838643cfc CHANGELOG: both entries kept (the marked PA/EA diagonal fix and the 3x2 Jacobian
  accuracy).
- rbvms-ls/: tudship had no changes since the merge base d3bb76f60, so the
  rbvms-ls.cpp diff vs c30dfc34c (removal of the force/energy columns) belongs
  to the hdiv branch (15faac32c), not to the merge.
- Stale names: the new code uses `ParFiniteElementSpace::StealNURBSext()` (fespace
  API, still present). No `Mesh::NURBSext` in the newly merged files.

## Good
- Merge messages list the conflicting files and how each was resolved.
- Only the conflict hunks were edited. No unrelated changes slipped in.

## Notes / open questions
- Build/tests were not re-run for this review. merge-REPORT.md says tudship-next
  (which contains this branch) builds and passes unit/punit/ctest.
