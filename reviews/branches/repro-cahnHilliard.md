# Review: repro-cahnHilliard
Base: tudship-next @ f96125b0e; own commits: 16 (ded318bde..c792a13a3, linear); size: 39 files,
+2121 (22 PNG + 1 `.pyc` binary, 3.7 MB of PNG).
Purpose: CPU reproduction of Gómez–Calo–Bazilevs–Hughes 2008 (Cahn–Hilliard, primal H² form,
periodic C¹ splines, adaptive generalized-α), cases CH1–CH8, post-processing, committed figures.
Verdict: ready after small fixes (the physics is right; fix the rejection rule, remove the `.pyc`,
and decide on shared code and the committed figures before merging).
Counts: bug 1, should fix 6, nit 7

## Bugs
### B1. A failed Newton attempt does not give "e = 4 tol"; Δt can collapse by 1e-8 in one step  (confidence: high; verified: yes, by reading the code + report)
`cahnHilliard/cahn-hilliard.cpp:535-540 @ c792a13a3` — the comment says "e is set to 4 tol, so
Algorithm 1 retries with 0.9 (1/4)^(1/2) dt". The code returns `std::max(nrm, 4.0*tol*last_xnorm)`.
When the backward-Euler companion diverged, `nrm = ‖x_BE − x_α‖` is huge, so e ≫ 4 tol and
F(e, Δt) cuts Δt by orders of magnitude. The job report shows this: "e = 10…5e10 … F cuts Δt to
1e-9…4e-13". The rejection works (no wrong results), but the step-size history (Fig. 16/20) gets
artificial dips and many steps are wasted. Fix:
```cpp
if (reject_nonconv && attempt_failed) { return 4.0*tol*last_xnorm; }
```
The same code is in kdvns (see that review).

## Should fix
### S1. The rejection rule depends on how often the library calls the norm  (confidence: high)
`cahn-hilliard.cpp:508-542`: the lambda counts its own calls (`norm_calls++ % 2`). It assumes
that `AdaptiveGeneralizedAlphaSolver::Step` (linalg/ode.cpp:1141, inherited) calls `Norm` exactly
twice per attempt, first ‖x_α‖ and then ‖diff‖. That is true today. Any extra `Norm` call in the
library (print, Run(), a future dt_min check) would swap the roles silently: ‖x‖ would get
floored or rejected. A non-converged consistent-start solve would also be counted against the
first attempt. This hidden state is copied verbatim into kdvns. Better: a small library hook in
L3, e.g. `AdaptiveGeneralizedAlphaSolver::SetAttemptCheck(std::function<bool()>)` (reject if it
returns false) plus an `e_min` floor. The job report suggests the same (Open question 4a/4b).
Until then, assert the call order (for example, check that the 2nd call's argument is not `x`).

### S2. Code copied between the repro apps instead of shared  (confidence: high)
These parts are copied (almost) verbatim into `kdvns/kdvns.cpp` / `kdvns/solvers.hpp`, and partly
into `vapor/vapor.cpp` (repro-vapor):
the NURBS box strings and `MakeBox`/`PeriodicPairs` (cahn-hilliard.cpp:48-89), `GuardedSolver`,
`CountingGMRES` (98-131, 167-181), `WriteKnotValues` (185-241), the adaptive-norm lambda
(508-542), the stop file / wall limit / snapshot loop, `GaussRule` and the per-element shape cache
(integrator.cpp:19-82), and `run_common.sh`. PLAN.md §7 says "Generic pieces (periodic C¹ NURBS,
the adaptive generalized-α driver) are shared with kdvns/". Move them into one header, e.g.
`repro-common/repro_util.hpp`, or into the library (the guard and the attempt check, S1). Bug B1
shows the cost: the same defect now has two copies.

### S3. Stale `__pycache__/ch_post.cpython-310.pyc` committed  (confidence: high)
Added in 46f4c18cb. `ch_post.py` changed three times after that, so the file is stale. It also
embeds the absolute local path of the build directory. Remove it and add `__pycache__/` to
`.gitignore`.

### S4. Committed results: 3.7 MB of PNG, no data  (confidence: high)
`cahnHilliard/results/` holds 22 PNGs (`ch2_128_snaps.png` 993 KB, `ch3_128_snaps.png` 782 KB,
`ch1_64_snaps.png` 666 KB). None of the small `*_stats.dat` files used to draw them is committed,
so no figure can be rebuilt or checked without the user's build directory. For an MFEM fork:
commit the stats tables (text, small, diffable; kdvns does this) and only a few reduced-dpi
figures, or keep the figures outside the repo.

### S5. The shape cache is on by default and will not fit at the paper's 3D size  (confidence: high)
`integrator.hpp:43` (`use_cache = true`), `integrator.cpp:51-82`. Per element it stores
`(1 + nd(dim+2))·nq` reals: 3D, p = 2 gives 136·27 = 3672 doubles ≈ 29 KB. At 128³ (CH6/CH7 paper
size, which `run_ch67.sh` offers with `N3=128`) that is ≈ 62 GB in total. kdvns turns the cache
off in its 3D script for N ≥ 64. Here nothing does. Make the driver choose (for example, no cache
for dim 3 and N ≥ 64, or a memory cap) instead of relying on the run script.

### S6. The Newton divergence check runs one iteration late  (confidence: medium)
`cahn-hilliard.cpp:145-155`: `ComputeScalingFactor` tests `r`, the residual *before* the update,
and `c`. If an update gives a finite `c` but a residual that overflows, `NewtonSolver::Mult`
stops at `MFEM_VERIFY(IsFinite(norm))` (linalg/solvers.cpp, inherited) before the guard sees it.
The report says the guard was added after such aborts. kdvns's `BlockNewton` checks the new
residual at the top of each iteration. Two different guards for the same problem (see S2):
keep one, and check the residual after the update.

### S7. `ch_post.py` defects  (confidence: high)
- `table`: the docstring (lines 14-15) says "interpolated in log t". The code (259-270) prints
  the first row with t ≥ t_s and does no interpolation.
- `stats` with one panel (`--moments=M2`): `plt.subplots(1, 1)` returns one Axes, so
  `zip(axs, panels)` (line 61) raises TypeError.
- `snaps`: `tlabel` (289) labels a time as "final" iff t ≥ 1e3, which fits only `TF=1e3`. The
  extent is fixed to (0,1)² (300), so CH8 on (0,2)² is drawn with the wrong extent.

## Nits
### N1. Option names clash with standard MFEM flags (A14)
`-d` is `--dim` (MFEM: device), `-rs` is ρ_s (MFEM: refine-serial), `-s` is s_λ (MFEM:
ode-solver). The ceed branch then has to use `-dev`. See Names.
### N2. Integrator internals
`integrator.cpp:153-159`: `T` is a `DenseMatrix` used as a raw row-major buffer and then copied
into `Tm`. Size it `T(CH_NIN, CH_NOUT)`, which is the same memory as row-major NOUT×NIN, and use
its transpose, or just use a plain array. `AssembleElementGrad` allocates `Bk`, `Bout` and `Tm`
on every element (146).
### N3. `real_t` vs `double`
`integrator.cpp:124` passes `in.GetData()` (`real_t*`) as `const double*` (single-precision
builds do not compile). `monitor.cpp:88-91` packs `real_t` into a `{double, int}` for
`MPI_DOUBLE_INT`. Acceptable for an app; say "double only" in the README/PLAN or copy to double.
### N4. "monotone decay" while E is NaN
`cahn-hilliard.cpp:641` skips steps with E = NaN, so a run where c leaves (0,1) can still print
"monotone decay" (703-704). The smoke test regex relies on that message. Also print the number of
steps where E is NaN.
### N5. `ch_qf_test` is registered only in MPI builds
CMakeLists.txt: `add_test(ch_qf_test)` is inside `if (MFEM_USE_MPI)`, although the binary is
serial.
### N6. Small code items
Redundant nested braces at cahn-hilliard.cpp:428-432. Header guards are `CAHN_HILLIARD_*`, not
`MFEM_*` (B13; fine for an app). `WriteKnotValues` gathers 2·8·NE doubles on rank 0 also in 3D
for the final file (679): about 270 MB at 128³.
### N7. Root CMakeLists.txt
The `add_subdirectory(cahnHilliard)` line conflicts with kdvns (and every other repro branch),
because all of them add a line at the same spot (verified: `git merge-file` conflict). Trivial to
resolve, but expect it at every merge.

## Names
| current | suggested | reason |
|---|---|---|
| `-d/--dim` | `-dim/--dimension` | `-d` is `--device` in all MFEM examples |
| `-rs/--rho-s` | `-rhos/--rho-s` | `-rs` is `--refine-serial` |
| `-s/--s-lambda` | `-sl/--s-lambda` | `-s` is `--ode-solver` |
| `-L/--amplitude` vs `-dl/--domain-length` | `-amp` | `L` reads as the domain length (it is the paper's symbol, but `-dl` sits next to it) |
| `GuardedSolver` | `OverflowGuardSolver` | says what it guards against |
| `CountingNewton` | `GuardedNewtonSolver` | it also stops diverging solves, which is the important part |

## Good
- `qf_cahn_hilliard.h` matches (14) exactly. I checked the signs of the integration by parts,
  M_c μ' = 3α[1/(2θ) − 2c(1−c)] (no logarithm in the residual) and the tangent entries.
  `ch_qf_test` also checks the gradient-flow identity δE/δc = (2θ/3α)(μ − Δc).
- The physics is only in the header (G1). The libCEED job reused it unchanged.
- The IC is generated once on the coarse mesh and transferred by knot insertion; the seed and
  the PRNG are printed.
- The guards are collective-safe (decisions on global sums), counted, and printed in the final
  summary. The report states openly which runs they affected.

## Notes / open questions
- The rejection rate (24–31 % vs. "< 10 %" in the paper) is an open question in the report.
  Part of it comes from B1 (huge Δt cuts followed by fast regrowth with F's ρ_s = 0.9). Re-check
  the rate after fixing B1.
- `CalcPhysLaplacian` ignores the second derivatives of the map. That is fine here: the box is
  affine (uniform knots, weight 1).
