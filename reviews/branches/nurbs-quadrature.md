# Review: nurbs-quadrature
Base: nurbs-patch-pa-fixes @ 274a276ff; own commits: 5 (51a1c3ad2, 0cfaeb5b7, 1aaa7f18a, d56079a0b, 0c8161211); size: 10 files, +1650/-1.
Purpose: two new classes. SplineSpace1D is a 1D spline space with Product/Union/Derivative operations. NURBSPatchRule1D builds 1D patch quadrature rules with a fixed number Q of points per element (types GAUSS, FREE, SHARED_POINTS, SHARED_POINTS_WEIGHTS). It uses Gauss-Newton with exactness on a target space S, and can fit an extra space T. Includes the miniapp nurbs_quad_rules. No job prompt or report in library-jobs/ covers this branch, so intent comes from the commits and the Doxygen only.
Verdict: needs work. The solver silently returns rules that are far from exact, even in the default setup on uniform knots once a patch has about 180 elements, and nothing (`ExactOnS()` included) tells the caller. The code also does not build with MFEM_USE_SINGLE.
Counts: bug 3, should fix 6, nit 6

Line numbers refer to files at the branch head 0c8161211.

## Bugs

### B1. Default (RELATIVE norm) FREE rule fails on larger patches, and the failure is silent  (confidence: high; verified: yes)
fem/nurbs_quadrature.cpp:547-759 (`Iterate`), 618-654 (KKT solve) @ 0c8161211.
Setup: S = splines of degree 8, C^3 on uniform breakpoints (the mass-matrix space of a p=4 maximum-continuity knot vector), FREE, Q=3, default settings. I built it standalone against the branch sources and timed it:
```
ne=120..160 rel: hard=1 err~5e-14  minw=0.162
ne=180      rel: hard=1 err=3.79e-01 it=25 minw=-2.50e-01
ne=200      rel: hard=1 err=3.80e-01 it=20 minw=-1.83e-01
ne=180/200  abs: hard=1 err~9e-17  minw=0.161
```
With the RELATIVE norm (the default), the rule ends with a 38% error and negative weights. With ABSOLUTE it converges. SetTolerance(1e-11) does not change this, so the stopping test is not the cause. My guess (not confirmed) is the conditioning of the dense saddle-point solve: `K(i,i) += reg` uses reg = 1e-12*max(1, diag H), which is 1e-12 when H = 0. `K(n+k,n+k) = -1e-14` is an absolute value that does not scale with JS, and the result is inverted with `DenseMatrixInverse` (LU) on an (n+mS)^2 ≈ 2100^2 matrix.
Suggested fixes:
- When T is not fitted, compute the step as the minimum-norm solution J^T (J J^T)^{-1} r, as `RestoreS` already does, or use a QR/SVD least-squares solve.
- Scale both regularizations with ||JS||^2.
- After `Compute()`, check `MaxError(space_S)` and report the result (see S1). A test with ne ≥ 200 should be added.

### B2. Setters do not invalidate the cached rule  (confidence: high; verified: yes)
fem/nurbs_quadrature.hpp: `SetTargetSpace`, `SetExtraSpace`, `SetNorm`, `SetMaxIter`, `SetTolerance`; nurbs_quadrature.cpp:499 `if (computed) { return; }`.
`ErrorS()`, `MinWeight()`, `NewPatchRule()` and the other getters call `Compute()` once. A later `SetExtraSpace(T)` is then silently ignored. Test: S(4,C^1), 8 elements, FREE Q=2. Calling `ErrorS()`, then `SetExtraSpace(T)`, then `ErrorT()` gives 1.392, the error of the rule that was not fitted to T. Setting T first gives 1.619. Fix: set `computed = false;` in every setter.

### B3. Does not compile with MFEM_USE_SINGLE  (confidence: high; verified: yes, 3-line g++ test)
fem/nurbs_quadrature.cpp:580 `std::max(real_t(1e-12), 10.0 * rS.Normlinf())`. With real_t = float the second argument is a double, so the call is `max(float, double)` and g++ reports "no matching function". Fix: `real_t(10) * rS.Normlinf()`. Rule ids: B-rules on real_t (see mfem-conventions).

## Should fix

### S1. `ExactOnS()` returns true for rules that are not exact; there is no convergence status
nurbs_quadrature.hpp `ExactOnS()` / cpp:552 `hard_S = (mS <= n)`.
`hard_S` only records that the free parameters can be counted against the constraints. I scanned 2412 configurations (degree 2..10, all continuities, FREE/SHARED types, Q ≤ d/2+1, grades 1/1.5/3, 10 elements). 58 of them have `ExactOnS()==true` with errors from 1e-2 to 0.99. Examples: d=8 r=7 Q=1 err 0.96; d=10 r=5 Q=3 err 0.22. In these cases the iteration stalls at the Gauss starting rule: d=10 r=5 Q=3 has the same 0.2217 error as GAUSS. `Compute()` gives no warning and has no `Converged()` flag.
The miniapp prints this flag in its "hard" column and `test_nurbs_quadrature.cpp:174` asserts it, which reinforces reading it as "the rule is exact".
Suggestion: rename it to `ExactnessImposedOnS()` or similar. Add `bool Converged()` (for example ErrorS() < tol_exact when hard), and/or call `MFEM_WARNING` when a hard constraint is not met.

### S2. A point at the end of an element can be assigned to the wrong element with a rescaled weight
nurbs_quadrature.cpp:839-843 (`NewPatchRule`).
For a point with xi == 1 the weight is multiplied by h_e/h_{e+1}, on the assumption that `NURBSMeshRules::Finalize` (intrules.cpp, `kv0 <= x < kv1`) will put it in element e+1. The position, however, is computed as `elem_a(e) + elem_h(e)*1`, and in floating point this can come out below the next knot. In a random test, `a + (b-a) < b` happened in about 0.9% of pairs. The point then stays in element e but carries element e+1's weight scaling, which is wrong whenever h_e ≠ h_{e+1}.
I did not see this happen in my scan: 79 configurations had boundary points, none fell below the knot. So the mechanism is real but rare (confidence medium).
Fix: for xi >= 1 and e+1 < ne, use x = elem_a(e+1) exactly. It is also worth stating in the Doxygen that the point count per element in the patch rule can differ from Q.

### S3. Negative weights and rules worse than the start are returned without notice
The class Doxygen says weights are not constrained to be positive and points out `MinWeight()`. In my scan 70 of 2412 rules had negative weights, including the B1 case on uniform knots. Neither `Compute()` nor the miniapp warns. At least the miniapp should flag minw < 0. Consider a line-search safeguard that keeps the best iterate measured by the S error.

### S4. Dense O((n+mS)^3) solves per iteration
cpp:589-683. The Gauss-Newton matrix is assembled in O(n^2 mT) with triple loops, and the KKT/normal system is inverted with `DenseMatrixInverse`. Timing for FREE Q=3, degree 8: ne=100 takes 1.5 s, ne=200 takes 19.8 s, and ne=200 also fails (B1). The Jacobian is banded (each point touches p+1 B-splines), so a sparse or banded solve would scale linearly. If that is not done, the header should state that the class is meant for small patches.

### S5. Thin tests for the new fallback paths
tests/unit/fem/test_nurbs_quadrature.cpp covers only mild grading (1.0, 1.1) and only FREE with the minimal Q, plus Gauss-equivalent cases. Not tested:
- the active-set fallback (0cfaeb5b7);
- the T-first path (0c8161211);
- the ABSOLUTE norm;
- C^{-1} targets;
- a point at xi=1 in `NewPatchRule`;
- SHARED_POINTS / SHARED_POINTS_WEIGHTS with fewer than Gauss points;
- larger patches (B1);
- the setters after Compute (B2).

The test comment at :143-145 admits that stronger grading fails. That failure mode should be detected and reported (S1), not avoided in the tests.

### S6. No input checks on the domain or knot vector
- `Error(X)` (cpp:806) evaluates any X. If X lives on a different domain, `FindSpan` clamps silently. `MergeBreakpoints` already verifies the domain, and the same check belongs here.
- The KnotVector constructor (cpp:350-375) builds S from all knots but the elements only from [kv[p], kv[n]]. For a non-clamped knot vector the integrals in `GetBasisIntegrals` (cpp:336-344, the formula is only valid for an open knot vector) do not match the rule's domain. Add `MFEM_VERIFY` that the knot vector is open.

## Nits
- N1. `NewPatchRule()` does not call `SetOrder`. `ApplyToKnotIntervals` does, so the two paths give rules that are not interchangeable.
- N2. `NewPatchRule()` says "The caller owns the rule". When the rule is passed to `NURBSMeshRules::SetPatchRules1D`, ownership moves (its destructor deletes it). Say so, since the unit test relies on it.
- N3. `GetElementRule(e)` can return a point at xi=1. For a C^{-1} target, `Residual` evaluated that point in element e+1, so the element rule used on its own (not through NURBSMeshRules) is not exact. Document this.
- N4. Magic numbers in the solver: mu=1e6, 1e-10 (cpp:516, a different threshold from `tol`), 1e-12, 1e-14, 40 line-search halvings, 10 restore steps. Add a short why-comment or named constants.
- N5. `Iterate()` is 210 lines with two capturing lambdas that change the outer `phi` and `theta_new`. Splitting out `SolveStep` and `LineSearch` as private members would make the control flow easier to follow.
- N6. `nurbs_quad_rules` is not added to .gitignore; the other nurbs miniapps (nurbs_surface, nurbs_mesh_info) are listed there.

## Names
| current | suggested | reason |
|---|---|---|
| `ExactOnS()` | `ExactnessImposedOnS()` (+ `Converged()`) | currently true for non-exact rules (S1) |
| `GetNPoints()` | `GetNPointsPerElement()` | `IntegrationRule::GetNPoints()` is the total count; here it is Q |
| `NURBSPatchRule1D` | (acceptable) `SplinePatchRule1D` | no NURBS weights are involved; the current name does match `NURBSMeshRules`, so keeping it is defensible |
| `Iterate(bool fit_T)` | `GaussNewton(bool fit_T)` | says what it does |

## Good
- The SplineSpace1D algebra (Product/Union/Derivative/IsSubspaceOf) is clean and correct as far as I checked. The unit tests check the semiring and product-rule identities.
- The Doxygen in the header is complete and explains the purpose of each type and space.
- The wiring is complete: CMake, fem.hpp, CHANGELOG entry, miniapp in CMake and the makefile with sample runs, and the test in tests/unit/CMakeLists.txt (the makefile picks it up by wildcard). astyle (config/mfem.astylerc) leaves all four new files unchanged, and no lines are over 80 columns.
- The end-to-end test checks patch-wise and element-wise assembly with the new rules against Gauss assembly.

## Notes / open questions
- How I checked: I compiled fem/nurbs_quadrature.cpp from `git archive nurbs-quadrature` standalone and linked it against an existing libmfem.a (/hdd/ido/fork/tudship/build, used read-only). The test programs are in /hdd/ido/fork/tudship-wt/review-branches-build/nurbs/quad/ (t.cpp..t6.cpp; scan output in t2.out).
- I have not found the root cause of B1. Conditioning is my hypothesis; it should be checked by replacing the KKT solve.
- `ExactOnS()` true together with large errors (S1) occurs mostly where the counting argument n ≥ dim S holds but the problem is infeasible, for example Q=1 with high smoothness. This is expected mathematically, but the API should report it.
