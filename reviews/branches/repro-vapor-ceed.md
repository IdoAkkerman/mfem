# Review: repro-vapor-ceed
Base: repro-vapor @ 24c28876c. Own commits: 5 (52c8dfe90..0b7fb0a23, linear).
Size: 16 files, +1454/-26.
- Library: fem/ceed/interface/timedep.cpp, tests/unit/ceed/*.
- App: vapor/integrator.*, qf_vapor_ceed.h, vapor.cpp, ceed_cmp.{sh,py}, CMakeLists.txt, results/ceed_*.

Purpose: optional libCEED evaluation of the vapor integrator (residual and matrix-free Jacobian
action), with one library workaround. In 52c8dfe90, CeedOperators with more than 16 fields are
kept alive (leaked) because CeedOperatorDestroy in libCEED 1.1.2 crashes on them.

Verdict: **ready after small fixes**. The app part is clean and well verified. The library
workaround is correct for this branch alone, but its hand-written field count is fragile and
becomes wrong when merged with the sibling ceed branches (S1, S2).
Counts: bug 0, should fix 4, nit 6

## Bugs
None found.

## Should fix

### S1. 52c8dfe90: the field count is duplicated by hand, and the leak happens for every libCEED version  (confidence: high; verified: yes, I read libCEED-src v1.1.2 interface/ceed-operator.c:2836,2851)
The libCEED bug is real:
- `CeedOperatorDestroy` loops `i < (*op)->num_fields` over `input_fields` and `output_fields`.
- Each of these arrays is allocated with `CEED_FIELD_MAX` = 16 entries (ceed-operator.c:804-805).

Problems with the workaround (fem/ceed/interface/timedep.cpp @52c8dfe90 ~l.362-372):
1. `n_qf_fields` rebuilds by hand the list of fields that the QFunction loop creates a few lines further down. Any change to that loop makes the count wrong without warning. Two such changes already exist on sibling branches (S2).
   Fix: after creating each QFunction, query it with `CeedQFunctionGetFields(qf, &nin, NULL, &nout, NULL)` (public API in ceed.h), and decide `keep_ops` for each operator (res, jac, and op_lin once merged).
2. The leak is unconditional. Guard it with the libCEED version macro (`CEED_VERSION_GE`, ceed.h:178) once the upstream fix version is known, or patch the bundled libCEED. Either way, add a TODO that links the upstream issue.
3. Kept operators also hold references to their bases, restrictions and vectors, so the whole group setup leaks. The commit message says "leak at form destruction". That is fine for apps, but a long-running code that rebuilds forms (AMR, `-check-ceed` loops) grows without bound.

### S2. Merge risk with repro-shakib-ceed (8ce50f8fa, 0ad42fd25) and repro-{kdvns,cahnHilliard}-ceed (2559acb96 / 08ac2eaf3)  (confidence: high; verified: yes, `git merge-file` against base f96125b0e in review-branches-build/repro2/merge)

Results of merging fem/ceed/interface/timedep.cpp pairwise:

| merge | text result | problem |
|---|---|---|
| vapor-ceed + shakib-ceed | 2 conflicts: `Group` members (`keep_ops` against `op_lin/qd_r/qd`) and the QFunction loop head in `Setup()` (`n_qf_fields` against `nqd`, `j < 3`) | after resolution, `jac_qf` has one more input ("qd"), which `n_qf_fields` does not count; `~Group()` destroys `op_lin` without checking `keep_ops` |
| vapor-ceed + kdvns-ceed (same for cahnHilliard) | merges with **no** conflict | semantically wrong: kdvns adds `hav`/`hbv` outputs per Hessian-tested field and sets `tg = test_grad \|\| th`. The count in 52c8dfe90 misses up to 3 fields per such field, so an operator with more than 16 fields can again be destroyed and crash |

Other files:
- timedep.hpp and timedep_qf.h merge cleanly.
- tests/unit/ceed/test_ceed_timedep.cpp conflicts only because both sides append a TEST_CASE (and an `#include`). Keep both.

The fix from S1 (count from the QFunction object) removes both semantic problems. Whoever merges the ceed branches must apply it.

### S3. vapor-ceed-smoke_np2 cannot fail on a Newton failure  (confidence: high; verified: no, CTest semantics)
- vapor/CMakeLists.txt @292393926 copies the `PASS_REGULAR_EXPRESSION "monotone entropy decay"` pattern from repro-vapor (that review's B2).
- With a pass regex, CTest ignores the exit code, and the driver prints that phrase even when it stops after a non-converged step.

Drop the regex, or add `FAIL_REGULAR_EXPRESSION "not converged|FAILED"`. vapor-ceed-check_np2 is fine: it uses the exit code.

### S4. The run script does not check whether runs succeeded  (confidence: medium)
- vapor/ceed_cmp.sh @b0df7ba22 ignores the exit codes of both `mpirun` calls.
- ceed_cmp.py pairs Newton lines and stats rows with `zip`, so when one run stops early the comparison is silently cut short. It does print the line and row counts, but nothing marks the result as failed.

Fix: `set -e` (or check `$?`), and flag a length mismatch as DIFFERENT.

## Nits

### N1. QFunction context copied once
`VaporIntegrator::GetCeedInfo()` copies `par` into `ceed_ctx` once (integrator.cpp @292393926). Only t, dt and dim are refreshed from the header. If any other `VaporParams` field changes after the form is built, the libCEED path silently uses the old value. This is latent: nothing changes them today. Add a comment or refresh in `qcoeff_set_time`.

### N2. `-check-ceed` relative difference
`rel()` in vapor.cpp @292393926 divides by ‖a‖ without a zero guard. The tolerance 1e-12 is hard-coded.

### N3. Option names differ from shakib
- `-dev` here, `-d` in shakib.
- "No preconditioner" is `-pc 0` here and `-pc -1` in shakib.

Pick one convention for the repro apps.

### N4. Header comment
qf_vapor_ceed.h says "the Laplacian of rho at n+1/2". The value comes from the library's state x. Say which level that is in the form (as in the CPU integrator's comment).

### N5. Committed logs
results/ceed_*.log/txt total about 650 lines. That is acceptable, but `ceed_comparison.md` already summarises them. The logs could stay in the build directory, as shakib-ceed's README does.

### N6. "many fields" test
- It checks the libCEED Jacobian only against FD (tolerance 1e-7), because the CPU test integrator has no `AssembleElementGrad`. This is acceptable.
- It uses raw `new`/`delete fec`. Use `unique_ptr`.

## Names
| current | suggested | reason |
|---|---|---|
| `keep_ops` | `leak_ops_libceed_bug` or `skip_op_destroy` | says that it is a workaround, not a feature |
| `n_qf_fields` | (remove, see S1) | |
| `-dev` | `-d/--device` | MFEM examples and shakib use `-d` |

## Good
- The QFunctions call the same `vapor_residual`/`vapor_jvp` as the CPU path, so there is one copy of the physics.
- The library fix comes with a regression test. The test runs on 1D segments (not covered before), quads and NURBS, builds and destroys the operator three times, and was confirmed to SIGSEGV without the fix (job report).
- Strong verification:
  - `-check-ceed` on /cpu/self and all three CUDA backends, 35 runs, ≤ 2.5e-14;
  - FD Jacobian identical to 2 digits;
  - identical Newton patterns in the time-stepping comparison, including the B1 MMS errors.
- The device syncs in vapor.cpp (3fcd105c9) are minimal and placed where block aliases are written.
- The defaults are unchanged (CPU path unless `-ceed`/`-check-ceed`).

## Notes / open questions
- `Device device(...)` is created after `ParseCheck`. On `-dev cpu` the device is not printed. Fine.
- I did not re-run the report's "all ctests pass" claim (11/11 CEED, 7/7 CUDA).
