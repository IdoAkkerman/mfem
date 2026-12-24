# Review: mfem/rbvms-ls-split-output-dev
Base: mfem/rbvms-ls-hdiv-sharp-dev @ 683677711; own commits: 4 (6cfbec0d3..33d1c2058)
+ merge a0538bedb, which merged without conflicts (`git show --cc` is empty).
Size: 6 files, +314/-3.
Purpose: VisIt cannot read the split FE collections. `SplitVisItOutput`
therefore writes a split field, exactly, as a linear H1 field on a mesh of the
split simplices. The split and sharp drivers write φ to `step_split`.
Verdict: ready after small fixes. The code is small and correct. App code
should not be in `namespace mfem`.
Counts: bug 0, should fix 1, nit 3

## Bugs
None found. I checked:
- tet orientation: `(fv[i+1], fv[i], face_center, center)` with outward-CCW
  face vertices gives a positive volume;
- vertex numbering is consistent between `GetSplitPoints` and
  `GetSplitVertices`;
- the H1 order-1 vdof equals the vertex index;
- `unique_ptr` fields keep their pointers stable when the `std::vector` grows;
- the reduced space's centre value is reproduced by `GetValue`, so the output
  is exact as claimed.

## Should fix
### S1. App classes are in `namespace mfem`
`rbvms-ls/split_output.hpp:17-95 @33d1c2058`. `MakeSplitSimplexMesh` and
`SplitVisItOutput` are app code. The other rbvms-ls helpers use
`RBVMS_HDiv`/`RBVMS`. Putting them in `mfem::` risks name clashes when the
library later gets a similar function, and suggests they are library API.
- Move them to the app namespace.
- Or, if the intent is to upstream them, move them to `fem/` with tests
  (B15, A15). `MakeSplitSimplexMesh` would fit next to `Mesh::MakeSimplicial`.

## Nits
- N1. Periodic meshes are "not supported" in the doc, but nothing checks for
  them. A vertex written twice silently takes the last position. Check it:
  verify that a vertex that is set again gets the same coordinates (within a
  tolerance) in the loop at `split_output.cpp:84-95`.
- N2. `MapField` calls `GridFunction::GetValue(e, ip)` once per split vertex.
  Each call refetches the element transformation and dofs. That is fine for
  output, but `GetValues(e, points, vals)` would do one fetch per element.
- N3. In 2D the README calls the simplices straight-sided "only on curved
  meshes", but this holds for any NURBS mesh with non-affine elements. Wording
  only.

## Names
| current | suggested | reason |
|---|---|---|
| `SplitVisItOutput` | ok | clear |
| `split_vdc` (driver) | `split_output` | it is not a `VisItDataCollection` |

## Good
- A small, well-documented class. It deletes copy operations because of
  internal pointers.
- The output is exact for split fields, and the README explains which file to
  open for which field.
- par-dev (b61012f47) later removes the unused serial constructor. Good
  follow-up.
