# Review: repro-kdvns-ceed
Base: repro-kdvns @ 22c0be97d; own commits: 6 (2559acb96, 5f6d4b870, 1d2182aab, dccfb8ed2,
a785b35d7, 823c6fd65); size: 39 files, +1799/−16 (library: 2 commits; results: 23 small text
files).
Purpose: optional libCEED evaluation of the NSK residual and Jacobian action, reusing `qf_kdvns.h`.
Library: Hessian test functions (2559acb96) and 4-component fields (5f6d4b870).
Verdict: ready after small fixes (the library changes are correct. 2559acb96 is a duplicate of
08ac2eaf3 and must land only once.)
Counts: bug 0, should fix 2, nit 4

## 2559acb96 vs 08ac2eaf3 (same title)
**The same change, duplicated (cherry-pick), not diverging versions.** Evidence:
- 2559acb96's message ends "(cherry picked from commit 08ac2eaf35e5…)";
- `git patch-id` of both is 065a53777d20…;
- `diff` of the two `git show` patches is empty.

Merging repro-cahnHilliard-ceed and repro-kdvns-ceed: the library sources merge cleanly
(`timedep_qf.h` 0 conflicts, the only extra change is `CEEDTD_MAX_COMP`). But
`tests/unit/ceed/test_ceed_timedep.cpp` gives 3 conflict hunks, because 5f6d4b870 appends the
vector test right next to the Hessian test, and the root `CMakeLists.txt` gives 1 (verified with
`git merge-file` on base f96125b0e and the two heads). All are trivial ("take theirs" / keep
both lines). Recommended: one `library:` branch with 08ac2eaf3 + 5f6d4b870, and both apps rebased
onto it.
For the review of the Hessian-test code itself, see repro-cahnHilliard-ceed (correct).

## Bugs
None found.

5f6d4b870 (CEEDTD_MAX_COMP 3 → 4): the only uses are the per-point work arrays in `timedep_qf.h`
(`CeedTDValues`), the `vdim <= CEEDTD_MAX_COMP` VERIFY in `timedep.cpp:248`, and app/test arrays.
No other limit depends on 3. Existing fields are unchanged; the arrays grow from 30 to 40 doubles
per evaluation, which adds a little register/stack use for rbvms on /gpu/cuda/gen. The unit test
covers vdim 3 and 4, both orderings, essential dofs, rational and 3D NURBS.

## Should fix
### S1. Land the library commits once  (confidence: high)
See above. Also, the 4-component test integrator `TDVecIntegrator`
(`tests/unit/ceed/test_ceed_timedep.cpp`, +196 lines) is the scalar `TDHessIntegrator` again with a
component loop. With `nc = 1` it covers the Hessian test too. Keep one of them.

### S2. The `NAN` fallback and the Hessian-diagonal helpers are duplicated across the apps  (confidence: high)
1d2182aab adds the same `#ifndef NAN #define NAN (nan(""))` as 60f8f5983 on the CH branch.
`kd_hidx` / `ch_ceed_diag` / `tdhess_isdiag` encode the same symmetric-index rule as the library's
`ceedtd_hpair`. Put one JIT-compat define and `ceedtd_hidx(dim,i,j)` / `ceedtd_hdiag(dim,h)` in
`timedep_qf.h`.

## Nits
### N1. Test style
`test_ceed_timedep.cpp` (CompareVecForms) prints every case with `mfem::out` (§0.12: use
`INFO`/`CAPTURE`). `TDVecPoint` uses literal `[4]` / `[6]` instead of `CEEDTD_MAX_COMP` /
`CEEDTD_MAX_NH` (`qf_timedep_vec_test.h`).
### N2. `HostRead()` calls are sprinkled through the driver
a785b35d7/823c6fd65 add `HostRead()/HostReadWrite()` before host loops in `kdvns.cpp`,
`monitor.cpp` and `solvers.hpp`. This is correct and needed with CUDA. The CH-ceed driver has
none (see that review, S3). Use one rule in both apps.
### N3. `ceed_cmp.py` / `ceed_cmp.sh` differ from the CH versions
Different interfaces and metrics for the same task (CPU vs libCEED log comparison). Merge them
into one script with an app-specific column map.
### N4. Results size
`results/ceed/*.txt` (19 files of 7-56 lines) plus `ceed_comparison.md` add 425 lines. That is
fine. The `.md` table already holds the numbers, so the raw `*_cmp.txt` could be dropped.

## Good
- `qf_kdvns_ceed.h` holds no physics. The grad(div w) test is mapped correctly to the symmetric
  Hessian component (k, i) of velocity component i, counted once per (j, i) exactly as in the CPU
  integrator (`integrator.cpp:219` vs `qf_kdvns_ceed.h`, `rh[1+i][kd_hidx(dim,j,i)]`).
- The operator checks reach ~1e-15 on /cpu/self and all three CUDA backends, 2D and 3D, np 1-4.
  The FD Jacobian check of the libCEED path reproduces the CPU numbers.
- The device fixes are no-ops on the host (the commit says the statistics stay byte-identical).
  The CTests are guarded by `MFEM_USE_CEED`.

## Notes / open questions
- As for CH, `-ceed` requires `-pc 0`, so the libCEED path is a correctness check only at these
  sizes.
