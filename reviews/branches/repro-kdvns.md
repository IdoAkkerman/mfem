# Review: repro-kdvns
Base: tudship-next @ f96125b0e; own commits: 6 (0adf9c494..22c0be97d, linear); size: 33 files,
+2809 (11 PNG ≈ 1.9 MB, 1 `.pyc`, 4 small `.dat`).
Purpose: CPU reproduction of Gómez–Hughes–Nogueira–Calo 2010 (isothermal NSK, weak form (19),
periodic C¹ splines, adaptive generalized-α from the CH paper), cases K0–K4, block-AMG
preconditioners, post-processing (Young–Laplace fit).
Verdict: ready after small fixes (the physics is right; the same rejection-rule defect as CH,
copied code, a `.pyc`, and the labelling of the 3D results need attention.)
Counts: bug 1, should fix 5, nit 5

## Bugs
### B1. A failed Newton attempt does not give "e = 4 tol"  (confidence: high; verified: yes, by reading the code)
`kdvns/kdvns.cpp:544-548` (comment: "set to 4 tol (reject) after a failed Newton solve") vs
`559-562`: `return std::max(nrm, 4.0*tol*last_xnorm);`. A diverged companion solve gives e ≫ 4 tol
and an extreme Δt cut. This is the same defect as repro-cahnHilliard B1, copied. Fix: return
`4.0*tol*last_xnorm`.

## Should fix
### S1. Code copied from cahnHilliard (and also present in vapor)  (confidence: high)
`kdvns.cpp:53-93` (NURBS box strings, `MakeBox`, `PeriodicPairs`), `160-219`
(`WriteKnotValues`, a variant), `532-566` (adaptive-norm lambda with `norm_calls % 2`, see
repro-cahnHilliard S1 on why this hidden state is fragile), the stop-file/wall/snapshot loop,
`solvers.hpp:30-83` (`GuardedSolver`, `CountingGMRES`; the file comment says "as in the
cahnHilliard driver"), `integrator.cpp:19-24, 95-125` (`GaussRule`, shape cache). PLAN.md §4/§7
asks to reuse the CH driver pieces. Put them in one shared header (or the library for the guard
and the attempt check).

### S2. Stale-prone `__pycache__/kd_post.cpython-310.pyc` committed  (confidence: high)
Added in 22c0be97d (a results commit). It embeds the absolute local path. Remove it and ignore
`__pycache__/`.

### S3. The shape cache is on by default; only the run script protects 3D runs  (confidence: high)
`integrator.hpp:50` `use_cache = true`. The cache needs `(1 + nd(1+dim+nh))·nq` reals per element:
271·27 ≈ 58 KB in 3D, which is ~120 GB at 128³. `run_k34.sh` adds `-no-cache` for N3 ≥ 64, but a
direct `kdvns -ic 3 -n 128` runs out of memory. Let the driver decide (by size or a memory cap).

### S4. The committed 3D results do not reproduce the paper and are not labelled as such  (confidence: high)
`results/k3_32_stats.*`, `results/k4_32_stats.*` come from 32³ runs in which "the reduced runs do
not keep any bubble" (job report, Deviation 11 / Open question 5). As committed, they look like K3/K4
results. Add a README line in `results/` (or drop them), and give the full-size command.

### S5. `kd_post.py` defects  (confidence: high)
- Lines 28-29: dead loop (`for tok in …: pass`).
- `young_laplace` (145-150): the bilinear interpolation at the fitted centre indexes
  `p[j0, i0+1]`. It raises IndexError for cx ≥ 1 − 1/N and silently wraps for cx < 0 (a bubble
  across the periodic seam). The "longest contour" (133) is not checked for closure. The
  thresholds `d > R + 0.15` and period 1 are hard-coded.
- `table` (191-192) clamps to the last row without saying so (ch_post prints "beyond the run").
- `ch_post.py` and `kd_post.py` solve the same tasks (load knots, stats panels, table) with two
  different CLIs (manual parsing vs argparse) and file formats. One shared module would do.

## Nits
### N1. `kd_qf_test` checks the AD, not the transcription
The tangent is obtained by dual numbers on the same residual, so "tangent vs FD" tests
`kd_dual`, not the physics. The physics checks are the thermodynamic identities and the energy
decay smoke test. Fine, but the report should not count the tangent test as a physics check.
### N2. Clarity
`kdvns.cpp:336-339` calls `MakeIC(ic, 1.0, d)` only to get `dim`, then calls it again. Use a
small `CaseDim(ic)` instead. `GetRule(el)` here vs `GetRule(el, Tr)` in CH (same helper, two
signatures).
### N3. `BlockNewton` replaces `NewtonSolver::Mult` entirely
`solvers.hpp:216-263` drops `Monitor`, the adaptive linear tolerance and `print_options`. It also
adds a floor `max(‖R_b,0‖, floor‖R_0‖)` that is not in the paper (reported as Deviation 2).
Acceptable; say in the class comment which `NewtonSolver` features are ignored.
### N4. `double` vs `real_t`
`integrator.hpp:41` has `double in[KD_NIN], …` filled from `real_t` data. The monitor uses
`double` and `MPI_DOUBLE` throughout. App-level; document "double only".
### N5. Root CMakeLists.txt
`add_subdirectory(kdvns)` sits on the same line as cahnHilliard's, so merging the branches gives
a conflict (verified).

## Names
| current | suggested | reason |
|---|---|---|
| `-al/--alpha` | `-ia/--interface-alpha` | α is also the generalized-α parameter in the same driver |
| `-hN` | `-hn/--h-elements` | the mixed-case short option is unusual (A14: lower-case kebab) |
| `BlockAMG` | `FieldSplitAMG` / `BlockGaussSeidelAMG` | the default mode is a block Gauss–Seidel, not a block AMG |
| `GuardedSolver` | `OverflowGuardSolver` | (as in CH) |

## Good
- `qf_kdvns.h` matches (19) term by term. I checked: ∇(∇ρ·w)·∇ρ = (Hρ ∇ρ)·w + ∂_iρ ∂_jρ ∂_j w_i;
  the τ deviatoric part; the sign of each Korteweg term; the Hessian index map `kd_hidx`.
  p = ρW' − W holds for (34)/(37).
- One residual function, templated, with the tangent from dual numbers: no second copy of the
  physics (G1). The libCEED job reused it unchanged.
- The paper's per-equation Newton rule (R^C, R^M separately) is implemented and documented,
  including the zero-initial-block case.
- Results include the small `*_stats.dat` tables, not only images. The report compares p_in/p_out
  and Young–Laplace with the paper's numbers.

## Notes / open questions
- `BlockAMG` assumes byNODES true dofs [ρ | u_1 | …] per rank; the driver verifies this
  (`kdvns.cpp:422-427`). Good.
- The report's Open question 1 (K1 Δp 0.6 % high, still oscillating at t = 100) remains a physics
  question. It is not a code issue I could find.
