# Branch review — overview (2026-12-24)

Reviewed: 35 branches of /hdd/ido/fork/tudship (all local branches except `master`, `alpha`,
`tudship` and `review-*`). Each branch was reviewed on **its own commits only**: the commits
that no other local branch it builds on already contains. The list is in
[`branch-scope.md`](branch-scope.md). For merge commits, only the conflict resolution was
reviewed (`git show --cc`). Yardsticks: `reviews/mfem-conventions.md` (rule ids A1…, B1…, C1…)
and `reviews/coding-principles.md` on the `review-*` branches. Per-branch files:
[`branches/`](branches/). A mechanical astyle check is in [`astyle-check.md`](astyle-check.md).

**How it was done.** Nine reviewer subagents, one per group of related branches, all briefed
the same way. I spot-checked the most important claims myself (marked ✔ below).
- Most findings come from reading the code.
- Where a finding says "verified", the reviewer ran a test or a small program. Test programs are
  in `/hdd/ido/fork/tudship-wt/review-branches-build/<group>/`.
- The unit-test counts claimed in the job reports were not re-run, except for the cut/split
  chain (serial build, tests pass) and a few NURBS tests.

**Skipped.** `nurbs-patch-elem` points at the same commit as `tudship`, so it has no commits of
its own. The `mfem/*-dev` branches come from the user's second fork and are not upstream
mirrors, so they were reviewed.

## Branch topology (short)

```
alpha ── tudship(=nurbs-patch-elem) ── tudship-hdiv-merge ── tudship-next ─┬─ nurbs-redesign ── small-fixes
  │        │                              ▲ merges mfem/* chain            ├─ rbvms-hdiv-ceed ── rbvms-ls-hdiv-ceed (+ rbvms-ls-ceed)
  │        ├─ nurbs-proj-submesh          ▲                                ├─ rbvms-ls-ceed
  │        └─ mfem/rbvms-ls-hdiv-dev ─ split ─ sharp ─ split-output ─ par   ├─ repro-{cahnHilliard,kdvns,shakib,vapor} ── *-ceed
  │              └─ radaptive                                               
  ├─ mfem/split-intrules ─ split-elements ─┐                                  tudship-next merges: evolution-consistent-start (L1),
  ├─ mfem/linear-cut-intrules ─────────────┴ split-cut-intrules               nurbs-periodic-smooth (L2), ode-adaptive-genalpha (L3),
  ├─ mfem/surface-weight-accuracy                                             timedep-bdr-reaction (L4), nurbs-hdiv-hessian (L5),
  ├─ nurbs-patch-pa-fixes ── nurbs-quadrature                                 ceed-timedep-rbvms (G)
  └─ (L1..L5, G branches listed on the right)
```

## Overview table

Size = the branch's own diff (files, +/−) against its parent branch. B / S / N = number of
findings: bug / should fix / nit.

| Branch | Parent | Own commits | Size | Verdict | B | S | N |
|---|---|---|---|---|---|---|---|
| **Library — cut / split integration** | | | | | | | |
| mfem/split-intrules-dev | alpha | 4 | 4 f, +471 | ready | 0 | 0 | 4 |
| mfem/split-elements-dev | split-intrules | 5 | 10 f, +1360/−3 | ready after small fixes | 0 | 2 | 4 |
| mfem/linear-cut-intrules-dev | alpha | 5 | 5 f, +1197/−8 | ready after small fixes | 0 | 2 | 4 |
| mfem/split-cut-intrules-dev | split-elements + linear-cut | 8 + merge | 8 f, +1066/−106 | ready after small fixes | 0 | 2 | 5 |
| mfem/surface-weight-accuracy-dev | alpha | 1 | 9 f, +112/−27 | ready | 0 | 0 | 3 |
| **Library — time-dependent forms, ODE** | | | | | | | |
| evolution-consistent-start (L1) | alpha | 5 | 10 f, +615/−7 | ready after small fixes | 0 | 3 | 5 |
| ode-adaptive-genalpha (L3) | alpha | 3 | 7 f, +952/−47 | **needs work** | 1 | 4 | 6 |
| timedep-bdr-reaction (L4) | alpha | 6 + merge | 20 f, +3067/−546 | ready after small fixes | 0 | 4 | 6 |
| small-fixes | nurbs-redesign | 4 | 9 f, +249/−51 | ready after small fixes | 0 | 2 | 4 |
| **Library — libCEED** | | | | | | | |
| ceed-timedep-rbvms (G) | alpha | 8 + merge | 35 f, +6274/−981 | ready after small fixes | 0 | 7 | 9 |
| **Library — NURBS** | | | | | | | |
| nurbs-hdiv-hessian (L5) | alpha | 6 | 8 f, +1777/−161 | ready after small fixes | 0 | 2 | 7 |
| nurbs-periodic-smooth (L2) | alpha | 5 | 7 f, +1651/−90 | ready after small fixes | 1 | 4 | 6 |
| nurbs-patch-pa-fixes | alpha | 1 | 7 f, +183/−11 | ready after small fixes | 0 | 2 | 4 |
| nurbs-quadrature | nurbs-patch-pa-fixes | 5 | 10 f, +1650/−1 | **needs work** | 3 | 6 | 6 |
| nurbs-proj-submesh | tudship | 8 | 28 f, +4099/−5 | **needs work** | 1 | 7 | 9 |
| nurbs-redesign | tudship-next | 10 | 129 f, +12610/−169 | **needs work** | 2 | 9 | 8 |
| **Apps — rbvms-ls chain** | | | | | | | |
| mfem/rbvms-ls-hdiv-dev | tudship | 6 + merge | 9 f, +1889/−35 | **needs work** | 1 | 5 | 6 |
| radaptive (user's own) | ac3e59fb1 | 3 | 7 f, +718 | **needs work** | 2 | 6 | 5 |
| mfem/rbvms-ls-hdiv-split-dev | hdiv-dev + split-cut | 5 + 2 merges | — | ready after small fixes | 0 | 3 | 3 |
| mfem/rbvms-ls-hdiv-sharp-dev | hdiv-split | 4 + merge | — | ready after small fixes | 0 | 3 | 4 |
| mfem/rbvms-ls-split-output-dev | hdiv-sharp | 4 + merge | — | ready after small fixes | 0 | 1 | 3 |
| mfem/rbvms-ls-hdiv-par-dev | split-output | 4 | — | ready | 0 | 1 | 3 |
| **Apps — libCEED variants** | | | | | | | |
| rbvms-ls-ceed | tudship-next | 4 | 19 f, +6373/−1121 | ready after small fixes | 0 | 4 | 6 |
| rbvms-hdiv-ceed | tudship-next | 8 | 49 f, +6211/−44 | ready after small fixes | 0 | 4 | 9 |
| rbvms-ls-hdiv-ceed | rbvms-hdiv-ceed (+ rbvms-ls-ceed) | 5 + merge | — | ready after small fixes | 0 | 1 | 5 |
| **Apps — reproductions** | | | | | | | |
| repro-cahnHilliard | tudship-next | 16 | 39 f, +2121 | ready after small fixes | 1 | 6 | 7 |
| repro-cahnHilliard-ceed | repro-cahnHilliard | 4 | 14 f, +927/−13 | ready after small fixes | 0 | 3 | 5 |
| repro-kdvns | tudship-next | 6 | 33 f, +2809 | ready after small fixes | 1 | 5 | 5 |
| repro-kdvns-ceed | repro-kdvns | 6 | 39 f, +1799/−16 | ready after small fixes | 0 | 2 | 4 |
| repro-shakib | tudship-next | 13 | 63 f, +7895 | ready after small fixes | 2 | 6 | 7 |
| repro-shakib-ceed | repro-shakib | 6 | 23 f, +1463/−54 | ready after small fixes | 0 | 5 | 8 |
| repro-vapor | tudship-next | 8 | 28 f, +3530 | ready after small fixes | 2 | 5 | 8 |
| repro-vapor-ceed | repro-vapor | 5 | 16 f, +1454/−26 | ready after small fixes | 0 | 4 | 6 |
| **Merge branches** | | | | | | | |
| tudship-hdiv-merge | tudship | 2 merges | (merges only) | ready | 0 | 0 | 2 |
| tudship-next | tudship-hdiv-merge | 7 merges | (merges only) | ready | 0 | 1 | 3 |
| **Total (35)** | | | | 7 need work, 22 small fixes, 6 ready | **17** | **121** | **189** |

"—" in the size column: the branch's own changes are mixed with merges; see the per-branch file.

## Top findings across all branches

Ordered by impact: wrong results that are on, or close to, default paths come first.

1. **nurbs-redesign B1 — wrong results on the default NURBS path** (verified by running code).
   The new core is now the default for NURBS files. Its H1 space uses map type `RATIONAL_VALUE`,
   but only `DiffusionIntegrator` and a few `GridFunction` routines were ported to that map type.
   Every other integrator that calls `CalcShape`/`CalcDShape` directly silently computes û
   instead of û/W: `BoundaryLFIntegrator` (`fem/lininteg.cpp:163`), convection
   (`bilininteg.cpp:1562`), gradient, vector diffusion, elasticity, DG faces and
   `ComputeElementFlux`. Measured on disc-nurbs: boundary length 16.0 instead of 17.77; a rigid
   translation gives an elastic residual of 0.70 instead of 0. Related: `IsNURBS()` is now false
   for NURBS meshes loaded the default way, so ex2/ex2p/ex12p/ex28p silently solve another
   problem (S1). The `IsAnyNURBS` rename also missed the sundials, hiop and petsc examples (B2).
   → Make the new core opt-in until the integrators are ported, or abort with `MFEM_VERIFY`.
2. **mfem/rbvms-ls-hdiv-dev B1 — level-set τ has units s², not s** ✔.
   `tau_ls = 1/(Ct/dt² + u·G·u)` at `rbvms-ls/integrator_hdiv.cpp:160-173 @855321371`; the
   square root is missing. The formula is copied from the inherited `rbvms-ls/integrator.cpp`
   (`tau_ls = 1.0/(tau_ls)`, line ~146 @tudship). It is therefore present in every rbvms-ls
   driver, including the libCEED port (`qf_rbvms_ls.h`). Effect: the level-set SUPG term is about
   100× too weak in the README dambreak, and the result depends on the choice of units.
3. **ode-adaptive-genalpha B1 + S1 — the adaptive solver aborts or deadlocks instead of retrying**.
   - A NaN or inf error estimate aborts in `MFEM_VERIFY` instead of cutting dt
     (`linalg/ode.cpp:1133-1219 @26e3de95d`).
   - In parallel the default norm is rank-local, so ranks can make different accept/reject
     decisions and then hang in collective calls.
   - `Step()` returns the proposed next dt, which breaks the `ODESolver::Step` contract.
   - The repro apps work around this with hidden-state hacks (`norm_calls % 2` in
     cahnHilliard/kdvns), and their own failed-Newton error value is wrong too:
     repro-cahnHilliard B1 at `cahn-hilliard.cpp:535-540`, copied into kdvns. There it makes Δt
     collapse to 1e-9…4e-13.
4. **nurbs-proj-submesh B1 — mirrored knots** (reproduced). `GetLinearNURBSMesh` and the
   `NURBSSubMesh` constructor use `NURBSExtension(patch_topo, patches)`. That constructor ignores
   edge orientation, so knot vectors that are not symmetric come out mirrored: the geometry is off
   by 0.06–0.37 and `Transfer` aborts. The tests only use symmetric knots.
5. **nurbs-quadrature B1–B3** (verified).
   - The FREE rule silently returns wrong rules on large patches: degree 8 and ≥ 180 elements
     give error 0.38 and negative weights.
   - Setters have no effect after the first getter.
   - The code does not compile with `MFEM_USE_SINGLE`.
   - `ExactOnS()` only counts unknowns; it never checks the result.
6. **nurbs-periodic-smooth B1 — Save/Load round trip broken** (verified). A smooth periodic
   GridFunction reloads as a C⁰ space (304 vs 342 dofs) and Load reads past the end of the data
   (`fem/fespace.cpp:4564-4570, 4922-4930`). Also, `KnotInsertionTransfer` works on the plain
   coefficients, which is wrong for weights ≠ 1.
7. **Library changes to `fem/ceed/interface/timedep.cpp` are spread over four app branches.**
   - The same "test functions with Hessians" commit is on two app branches (08ac2eaf3 and its
     cherry-pick 2559acb96).
   - The commits on repro-shakib-ceed (8ce50f8fa, 0ad42fd25) and repro-vapor-ceed (52c8dfe90)
     touch the same code.
   - A trial merge (`git merge-file`) shows:
     - shakib-ceed + vapor-ceed: 2 conflicts; even after resolution, the hand-written field
       count misses the "qd" input and `~Group()` ignores `keep_ops`.
     - vapor-ceed + kdvns-ceed: merges **cleanly but wrongly**; the count misses the Hessian
       fields, so the libCEED-1.1.2 destroy crash can silently come back.
   → Put all `library:` commits on one library branch and count the fields with
   `CeedQFunctionGetFields`.
8. **radaptive B1 — `GridFunction::GetLaplacian` reads component −1** ✔. The header has
   `comp = 0` (0-based) and the .cpp has `DofsToVDofs(vdim-1)` (1-based)
   (`fem/gridfunc.hpp:277`, `gridfunc.cpp:480-485 @1714d0d5c`). Scalar spaces work only by luck.
9. **tudship-next S1 — libCEED and boundary reactions do not combine**.
   `GetBoundaryReaction` swaps markers temporarily (`fem/nonlinearform.cpp:2476, 3060`), but the
   libCEED operators were built from the old markers (`timedep.cpp:248`). With `UseCeed()` the
   reaction is wrong. Today's apps do not trigger it.
10. **ceed-timedep-rbvms S1/S2 — lifetime of the libCEED objects**.
    - `TimeDepOperator` owns raw Ceed handles but can be copied, so a copy destroys them twice.
    - `Update()` does not reset `ceed_ops`/`ceed_ready`: after a space change it aborts, and
      after mesh motion it silently uses stale geometry.
    - The QFunction context is a snapshot, so parameter setters called later reach only the CPU
      path. This holds in rbvms, rbvms-ls and rbvms-hdiv.
11. **Inherited bug, still live on some branches** ✔. `rbvms-ls/rbvms-ls.cpp:567 @tudship` uses
    `dx_phi[2]` while `nstate == 1`, which is out of bounds on restart. small-fixes 39ce68d37
    fixes it in rbvms-ls.cpp. It is still present in `supg-ls.cpp:562` and on
    rbvms-ls-ceed / rbvms-ls-hdiv-ceed (line 587), because those branches do not contain
    small-fixes.
12. **repro-shakib B1/B2 and repro-vapor B1/B2**.
    - shakib: the leading edge and the corner of the S7/H5 meshes are not mesh nodes; the
      geometric error is as large as the agreement with the paper that the report quotes.
    - shakib: the default `-dcz 1` is non-conservative, while every committed run uses `-dcz 0`.
    - vapor: `-wall` can hang under MPI (each rank checks its own clock).
    - vapor: the CTests use `PASS_REGULAR_EXPRESSION`, so a failing run still passes.

## Patterns that repeat across branches

| # | Pattern | Where (examples) | Suggestion |
|---|---|---|---|
| P1 | **Docs claim more than the code checks**: "exact", "verifies", "used by gen-alpha", "empty otherwise", "1 iteration", `ExactOnS`. | split-elements S1, linear-cut S1, evolution-consistent-start S1, timedep-bdr-reaction S2, nurbs-quadrature S1, nurbs-proj-submesh S3 | State the condition under which a claim holds; add a test for every claim the docs make. |
| P2 | **Copy-paste instead of shared code.** A bug fixed in one copy stays in the others. | rbvms-ls-hdiv drivers share 541–625 of ~650 lines, so tau_ls, the VisIt pressure and kdc0 are wrong in all of them. Repro apps: GuardedSolver, dual numbers, ILU, NURBS box meshes, the `norm_calls` hack (cahnHilliard B1 copied into kdvns). Split geometry is coded 3× in the cut chain. `CompareForms` and `SkipOnGen` are copied too. | One rbvms-ls-hdiv driver with options; a `repro-common/` header; a shared split-geometry helper. |
| P3 | **Library commits on app branches.** | `library:` commits on 5 repro/rbvms -ceed branches; one commit cherry-picked onto two branches; `GetLaplacian` on radaptive. | Put library changes on library branches (as L0–L5 do) and rebase the apps on top. |
| P4 | **No CHANGELOG entry** on most library branches. | All timedep branches, ceed-timedep-rbvms, nurbs-hdiv-hessian, nurbs-periodic-smooth, nurbs-redesign. Exceptions that do have one: the cut/split chain and nurbs-proj-submesh. | Add one per new public API or changed result. |
| P5 | **Job-internal references in library code**: "L0", "decision N of the user", `DESIGN.md`, `reproductions-overview.md` in Doxygen and test comments. | nurbs-redesign S4 (22 places), evolution-consistent-start S2 | Describe the reason itself; job ids mean nothing upstream. |
| P6 | **Silent failure.** Iterative solvers stop at max_iter without warning; Newton failures are accepted with exit code 0; CTests match a regex and ignore the exit code; fixed tolerances and regularizations. | nurbs-proj-submesh S2, nurbs-quadrature B1, repro-shakib, repro-vapor B2 | Check `GetConverged()`, return a non-zero exit code, use `MFEM_VERIFY`. |
| P7 | **Tests only cover mild cases**: symmetric, uniform knots; scalar coefficients; 2D only; small patches; byNODES ordering only. | nurbs-proj-submesh B1 was missed this way; also nurbs-patch-pa-fixes S1, rbvms-hdiv-ceed S1 (no 3D Hessian test), nurbs-quadrature | Add one asymmetric/curved/3D case per feature. |
| P8 | **MPI correctness left to the caller**: rank-local norms by default, per-rank clocks, block markers that must match on all ranks. | ode-adaptive-genalpha S1, repro-vapor B1, timedep-bdr-reaction nit | Make defaults collective-safe, or verify. |
| P9 | **Option names off MFEM convention (A14)**: off-flags not named `-no-x` (`-pc0`, `-reduced/-split`); clashes with standard flags (`-d`, `-rs`, `-s`, `-sc`); `--dt_vis` written with an underscore. | nurbs-periodic-smooth S3, split-cut, repro apps, rbvms-ls drivers | Follow A14. |
| P10 | **Hidden state and one-time snapshots**: QFunction context copied once; `computed` not reset by setters; `norm_calls % 2`; stale `bdr_flux`. | ceed-timedep-rbvms S3, rbvms-ls-ceed S1, nurbs-quadrature B2, repro-cahnHilliard S1, timedep-bdr-reaction S2 | Invalidate caches in setters; add library hooks instead of counters. |
| P11 | **Time-relative and very short names**: `NURBSCoreType::New/Old`, `[NURBSNew]`; `zr`, `zj`, `nct`, `HA/HB/BO`, `prim5`, `jac2`, `-crows`. | nurbs-redesign, ceed-timedep-rbvms, repro-shakib | Name by what the thing is: e.g. `NURBSCoreType::Patch` / `Legacy`. |
| P12 | **Repository hygiene**: `__pycache__/*.pyc` with absolute paths committed; PNG results without the data behind them; scripts with hard-coded `/hdd/...` build paths; large frozen reference copies compiled by default (1.8k and 3.6k lines). | repro-cahnHilliard, repro-kdvns, repro-shakib-ceed, rbvms-*-ceed | Add `.gitignore` entries; commit the data, not only the figures; use relative paths; gate the reference copies behind testing. |

**What is consistently good.**
- The math is careful. Derivations are written as comments, and reviewers re-derived the Piola,
  Hessian, quotient-rule and cut-geometry formulas by hand and found them correct.
- The CPU and libCEED paths are compared at round-off level.
- Defaults are kept unchanged. nurbs-redesign is the big exception: it switches the default core.
- Formatting is clean: 32 of 33 branches have no new astyle issues in library files; see
  `astyle-check.md`.
- The job reports document their deviations honestly.

## Suggested order of action (opinion)

1. Before anything builds on nurbs-redesign, make the new core opt-in, or abort for
   integrators that are not ported (Top 1).
2. Fix `tau_ls` in all rbvms-ls code, including qf_rbvms_ls.h, and re-run the dambreak (Top 2).
3. Merge small-fixes into the rbvms-ls -ceed branches, or cherry-pick the restart fix (Top 11).
4. Collect the `library:` libCEED commits on one branch, with the field count taken from the
   QFunction, before merging any two -ceed branches (Top 7).
5. Make the adaptive gen-α step robust (non-finite error → shrink dt, global norm, a hook for
   apps) and drop the app-side hacks (Top 3).
6. Fix nurbs-proj-submesh orientation, nurbs-quadrature and periodic Save/Load before using them
   in the paper work.
