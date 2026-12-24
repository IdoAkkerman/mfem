# Review: repro-cahnHilliard-ceed
Base: repro-cahnHilliard @ c792a13a3; own commits: 4 (08ac2eaf3, cba8059fb, 60f8f5983,
a6b951197); size: 14 files, +927/−13 (library: 5 files, +534/−11).
Purpose: optional libCEED evaluation of the CH residual and Jacobian action, reusing
`qf_cahn_hilliard.h`. Library commit 08ac2eaf3 adds Hessian *test* functions to the libCEED
time-dependent forms.
Verdict: ready after small fixes (the library commit is correct and well tested. Move it, with
its identical copy on repro-kdvns-ceed, to one library branch.)
Counts: bug 0, should fix 3, nit 5

## Bugs
None found.

Library check (08ac2eaf3): I derived the transpose of `ceedtd_eval` by hand and compared it with
`ceedtd_write_test_hess` (`fem/ceed/interface/timedep_qf.h:352-419`). It is correct:
- a = L·r_h;
- the geometry term T_H (gp_d −= Σ_r a_r T_H[d][r]);
- J⁻¹ on the gradient;
- the transposed quotient rule: the Hessian terms are moved onto the gradient and value
  coefficients before those are scaled. The diagonal term gets the factor 2 through the (i, j)
  double update.
- the hb part is zero for components ≥ nh.

The output bases BOA/BOB (EVAL_GRAD with the HA/HB tables, used in transpose) are created and
destroyed next to BO (timedep.cpp, `Group::~Group`). Existing users are unchanged: `test_hess`
empty → `thess = false`. The unit tests compare CPU and libCEED on affine, curved, simplex,
rational and 3D meshes, with essential dofs, to 1e-11.

## Should fix
### S1. The library commit is duplicated on repro-kdvns-ceed  (confidence: high; verified: yes)
2559acb96 on repro-kdvns-ceed is `git cherry-pick` of 08ac2eaf3: same patch-id (065a5377…), and
its message ends "(cherry picked from commit 08ac2eaf3…)". The library code merges cleanly, but
merging the two -ceed branches conflicts in `tests/unit/ceed/test_ceed_timedep.cpp` (3 hunks,
because kdvns adds the 4-component test next to it) and in the root `CMakeLists.txt` (verified
with `git merge-file` on the three blobs). Put 08ac2eaf3 + 5f6d4b870 on one `library:` branch
(the job rules ask the user to do this) and rebase both apps onto it.

### S2. The "is this Hessian component diagonal?" helper exists three times  (confidence: high)
`ch_ceed_diag` (`cahnHilliard/qf_cahn_hilliard_ceed.h:40`), `tdhess_isdiag`
(`tests/unit/ceed/qf_timedep_hess_test.h`), and `kd_hidx` in kdvns. A Laplacian test is the
common use of `test_hess`. Add `ceedtd_hdiag(dim, h)` (next to `ceedtd_hpair`) and perhaps
`ceedtd_laplacian()` to `timedep_qf.h`, and use them in both apps and the test.

### S3. Host/device consistency is not handled like in kdvns-ceed  (confidence: low; verified: no)
kdvns-ceed needed `HostRead()` in the monitor, the knot output and the IC loops
(a785b35d7, 823c6fd65). Here there are none. The CH monitor and `WriteKnotValues` use
`GridFunction::GetValue/GetGradient`, which go through `GetSubVector` and probably sync. The
CUDA runs in `results/ceed_comparison.md` agree to 0 in the stats, which supports that. Still,
add the same explicit `c.HostRead()` before the host loops (no-op on the CPU), so the two apps
follow one rule.

## Nits
### N1. The unit test prints with `mfem::out` (§0.12)
`tests/unit/ceed/test_ceed_timedep.cpp:379` prints each case. Use `INFO`/`CAPTURE`, so the values
show only on failure.
### N2. The rational restriction should be in the header documentation
`timedep.cpp:246-247` aborts when a rational field is tested with Hessians but does not read one
(the Hessian of W comes from the input Hessian bases). Say so in the `test_hess` comment in
`timedep.hpp`.
### N3. `ceed_cmp.py:16` bug
`first_diff = first_diff or i`: if the first difference is at line 0, it is overwritten by later
indices. Use `if first_diff is None: first_diff = i`. The script also has no `main`, no argparse,
and a different interface from `kdvns/ceed_cmp.py` (duplicated purpose).
### N4. The `NAN` fallback is duplicated
`qf_cahn_hilliard.h` and `qf_kdvns.h` both add `#define NAN (nan(""))`. It belongs in
`timedep_qf.h` or a small shared JIT-compat header.
### N5. Integrator context
`ceed_ctx` is a `std::vector<char>` filled through `reinterpret_cast` (integrator.cpp). It works,
because `new` alignment is enough, but a `#ifdef MFEM_USE_CEED CHCeedContext ceed_ctx;` member
would be clearer. `-check-ceed` calls `form.UseCeed()` again when `-ceed` is also given; that is
harmless.

## Good
- G1 is respected: the QFunction only maps stacked field data to the slots and calls
  `ch_residual`/`ch_jvp_rate`. The only header change is the `NAN` fallback. The report says
  the CPU path stays byte-identical.
- `-check-ceed` and the CTests (`cahn-hilliard-ceed-check_np2`, `-smoke_np2`) are guarded by
  `MFEM_USE_CEED`. Defaults are unchanged.
- `results/ceed_comparison.md` is small, explains the expected round-off differences with a CPU
  np 2 vs np 4 baseline, and includes "tight" runs that agree to 1e-10.

## Notes / open questions
- The libCEED path requires `-pc 0` (matrix-free Jacobian, unpreconditioned GMRES), so it is a
  correctness check only, not usable for the paper runs. That is in line with the job prompt.
