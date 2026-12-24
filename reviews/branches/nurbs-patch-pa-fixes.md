# Review: nurbs-patch-pa-fixes
Base: tudship @ b4e31481f; own commits: 1 (274a276ff); size: 7 files, +183/-11.
Purpose: fix two bugs in patch-wise DiffusionIntegrator assembly on NURBS meshes:
(1) geometry/coefficient were evaluated at knot coordinates instead of element
reference coordinates; (2) patch-wise PA kept one `pa_data` for all patches.
Verdict: ready after small fixes (fix is correct and tested; small test-coverage and safety gaps)
Counts: bug 0, should fix 2, nit 4

## Bugs
None found.

Checked:
- The new element coordinate `(ip.x - kv0) / (kv1 - kv0)` (fem/intrules.cpp:2933-2935 @ 274a276ff)
  is computed in the same loop that already picks the knot span, so the span and the
  coordinate always agree. Points on an interior knot go to the right span with coordinate 0.
  The last point goes to the last span with coordinate 1 (`rightEnd`). Both are valid.
- The weights stay the knot-space 1D weights, and the Jacobian is now taken with respect to the
  element reference coordinates. For affine geometry this is what the old code effectively
  did, because a constant Jacobian does not depend on where it is evaluated. So the
  convention matches `pB`/`pG` as before, and the test confirms it.
- Per-patch data: `AssemblePatchPA` resizes `ppa_data` and fills `ppa_data[patch]`
  (fem/integ/bilininteg_diffusion_pa.cpp:196-199). `AddMultPatchPA` reads `ppa_data[patch]`
  (line 253). The patch-matrix paths keep using `pa_data` as scratch, which is fine because
  they use it right away.
- The diffusion patch code is the only user of patch points. `git grep IntegrationPointFrom1D`
  finds no other integrator that needs the same fix.
- Verified: in the existing build of this branch line
  (/hdd/ido/fork/tudship-wt/nurbs-patch-pa-fixes-build, built at 0c8161211, which contains
  274a276ff), `./unit_tests "NURBS patch-wise diffusion assembly"` passes: 8 assertions,
  1 test case. I did not re-run the test on the parent commit to confirm the commit message's
  claim that it fails there.

## Should fix
### S1. The changed matrix and vector coefficient paths are not tested
fem/integ/bilininteg_diffusion_patch.cpp:324, 360, 389 @ 274a276ff. The fix touches five call
sites: the Jacobian, SMQ, MQ, VQ and Q. The test (tests/unit/mesh/test_nurbs.cpp, new
`TEST_CASE("NURBS patch-wise diffusion assembly")`) uses only a scalar `FunctionCoefficient`.
Add a `GENERATE` over a scalar, a diagonal `VectorFunctionCoefficient` and a full
`MatrixFunctionCoefficient`. Comparing against element assembly needs only a few more lines.

### S2. `AddMultPatchPA` does not check that the patch was assembled
fem/integ/bilininteg_diffusion_pa.cpp:253 @ 274a276ff. `ppa_data[patch]` is indexed without a
check. If `AddMultPatchPA` runs for a patch that `AssemblePatchPA` has not set up, it reads out
of range: this is undefined behaviour, where the old code read stale data. Add
`MFEM_ASSERT(patch < (int) ppa_data.size() && ppa_data[patch].Size() > 0, "AssemblePatchPA not called for this patch")` (MFEM_ASSERT for an internal precondition).

## Nits
### N1. Duplicated weight code
`GetElementIntegrationPointFrom1D` (fem/intrules.cpp:2827-2847) copies the weight product
from `GetIntegrationPointFrom1D` (lines 2805-2825). This is acceptable at this size. A shared
private helper `GetWeightFrom1D(patch,i,j,k)`, or an `element_coords` flag, would keep the
two from drifting apart.

### N2. `ppa_data` is never cleared
`ppa_data` only grows. After re-assembly on a mesh with fewer patches, stale entries stay in
memory. This is harmless, but `ppa_data.resize(numPatches)` in the assemble loop would be
cleaner.

### N3. `AddAbsMultPA` still uses `pa_data`
fem/integ/bilininteg_diffusion_pa.cpp:208 uses `pa_data`, so in patch-wise PA mode it sees no
data. This is inherited, not introduced here, but it is worth a follow-up note now that patch
data lives in `ppa_data`.

### N4. Constness differs
The new method is `const`, while the existing `GetIntegrationPointFrom1D` is not. Make the old
one `const` too, for consistency.

## Names
| current | suggested | reason |
|---|---|---|
| `ppa_data` | `patch_pa_data` | Clearer. The `p` prefix matches `pQ1D`/`pB`, so `ppa_data` is acceptable too |
| `GetElementIntegrationPointFrom1D` | ok | Says what it returns. The pair with `GetIntegrationPointFrom1D` is clear and documented |

## Good
- The commit message explains both bugs precisely, and why the old code looked correct (affine
  geometry with a constant coefficient).
- The regression test is strong: single-patch and two-patch meshes, straight and curved
  geometry, a non-constant coefficient, and both the patch matrix and patch PA, compared with
  element assembly using the same Gauss rule per span, to 1e-12.
- The fix is minimal and keeps element-wise assembly unchanged. It has a CHANGELOG entry and
  Doxygen on the new method and member.

## Notes / open questions
- Patch PA is 3D only (`MFEM_VERIFY(Q1D.Size() == 3)`), so the test is 3D only. That is
  consistent.
- `CurveNodes` assumes a 3D vector `Nodes` space. That is fine for the meshes used.
