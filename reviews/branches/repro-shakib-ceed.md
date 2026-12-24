# Review: repro-shakib-ceed
Base: repro-shakib @ 4cd073048; own commits: 6 (8ce50f8fa..d9550061c, linear).
Size: 23 files, +1463/-54.
- Library: fem/ceed/interface/timedep.{hpp,cpp}, tests/unit/ceed/*.
- App: shakib/integrator.*, qf_shakib_ceed.h, shakib.cpp, run/*, results/ceed/*.

Purpose: an optional libCEED evaluation of the shakib volume integrator. It needs two library
extensions to the libCEED time-dependent forms:
- 8ce50f8fa: optional L-vector maps `map_state` / `map_dir` / `map_out` around the QFunctions;
- 0ad42fd25: an optional stored linearization (`n_qdata` qdata);
- 5ecddf241: a fix to the unit test.

Verdict: **ready after small fixes**. The library changes are correct, and the default paths
(no maps, `n_qdata = 0`) are unchanged. The risk is merging: these library commits conflict with
repro-vapor-ceed and the kdvns/cahnHilliard ceed branches, and a merge that looks clean is
semantically wrong (S1).
Counts: bug 0, should fix 5, nit 8

## Bugs
None found.

## Should fix

### S1. Merge risk with repro-vapor-ceed (52c8dfe90) and repro-{kdvns,cahnHilliard}-ceed (2559acb96 / 08ac2eaf3)  (confidence: high; verified: yes, `git merge-file` of fem/ceed/interface/timedep.cpp against base f96125b0e, in review-branches-build/repro2/merge)

**Text conflicts in fem/ceed/interface/timedep.cpp:**
- **shakib-ceed + vapor-ceed: 2 conflicts.**
  - `Group` members: `op_lin`/`qd_r`/`qd` against `keep_ops`.
  - The QFunction loop in `Setup()`: `nqd` and `j < 3` against the `n_qf_fields` count.
- **shakib-ceed + kdvns-ceed: 1 conflict.** The per-field output loop is now inside `else` (j != 2) here (0ad42fd25, timedep.cpp ~l.403). kdvns adds the `hav`/`hbv` Hessian test outputs to the same loop. Resolution: put kdvns's version of the loop inside the `else`.
- **vapor-ceed + kdvns-ceed: no text conflict**, but see the semantic problems below.
- timedep.hpp and timedep_qf.h merge cleanly.
- tests/unit/ceed/test_ceed_timedep.cpp: both sides append TEST_CASEs at the end of the file (and kdvns adds an `#include`). Keep both.

**Semantic problems after a "clean" resolution:**
1. 52c8dfe90 counts the QFunction fields by hand (`n_qf_fields`, timedep.cpp @52c8dfe90 ~l.362). That count does not include:
   - the extra `"qd"` input of the Jacobian operator when `n_qdata > 0` (this branch);
   - the `hav`/`hbv` outputs or `tg = test_grad || th` (kdvns/cahnHilliard).

   The count is therefore too low, and the libCEED 1.1.2 destroy crash can come back without warning.
2. `~Group()` destroys `op_lin` (0ad42fd25) without checking `keep_ops`. An `op_lin` with more than 16 fields (inputs + 1 output) would crash the same way.

**Fix (whoever merges):** compute `keep_ops` from the QFunction itself, separately for each of `res_qf`, `jac_qf`, `lin_qf`, using `CeedQFunctionGetFields(qf, &nin, NULL, &nout, NULL)`, and apply it to `op_lin` as well (see repro-vapor-ceed S1).

### S2. The context refresh depends on an undocumented call order  (confidence: medium; verified: no)
shakib/integrator.cpp @00119ad91 `CeedMapState()` copies `P` into `ceed_ctx` because `map_state` happens to run before `UpdateContext()` copies `info.ctx` (timedep.cpp @8ce50f8fa `AddMult`, `SetLinearizationPoint`).
- `AddMultJacobian()` calls `UpdateContext()` without calling `map_state`, so the Jacobian QF sees whatever `P` the last `map_state` call wrote.
- This is harmless today because the Jacobian reads only the stored tangent. Without `n_qdata` it would be fragile, for example after a C_tau change between a residual and a Jacobian action.

Either state in timedep.hpp that `map_state` is called before the context is copied, or give the library an explicit "update context" hook.

### S3. `map_dir` does not get the linearization state; the test does not cover this  (confidence: medium; verified: no)
- timedep.hpp @8ce50f8fa: `map_dir(d, dm)` has no access to x. A nonlinear map has to keep dφ/dY from the last `map_state(jac = true)` call, as shakib does with `S_lin` (integrator.cpp @00119ad91).
- The contract is documented ("called after the map_state() of the linearization point"). But the unit test "L-vector maps" (test_ceed_timedep.cpp @8ce50f8fa) uses a `map_dir` that does not depend on the state, so the contract is not tested.

Make the test's `map_dir` use the derivative of `fx` at the stored linearization state, i.e. (1 + 0.6 x_i) d_i.

### S4. Hard-coded absolute paths in run scripts  (confidence: high)
- shakib/run/cpu_unchanged.sh:5-6 @d0e20bc56 defaults `OLD`/`NEW` to `/hdd/ido/fork/tudship-wt/repro-shakib{,-ceed}-build/...`.
- shakib/run/ceed_cmp.sh:5 defaults to `../../../repro-shakib-ceed-build`, a worktree-specific sibling directory.

Require `BIN`, `OLD` and `NEW` to be set and print usage if they are missing. Also check the exit codes of the `mpirun` calls (today a crashed run is only seen later, when `ceed_cmp.py` fails on missing files).

### S5. The uniform-state Jacobian is O(1) wrong on both paths (exposed by this branch, cause inherited)  (confidence: high; verified: committed results)
- results/ceed/check_cpu_np1.txt @d0e20bc56: at k = 0 the Jacobians differ by 0.4 to 0.76, and both differ from the FD of the residual by O(1) (README).
- The cause is the DC ν, which is homogeneous of degree 0 in ∇Y, so its tangent at ∇Y = 0 is set by round-off.
- Because of this, `run/ceed_cases.sh` needs a C_tau ramp (`-cfl0 1 -cflg 1.5`): "at C_tau = 10 the CPU run itself does not converge Newton in the first pseudo-step".

This is a physics/linearization problem in qf_shakib.h (repro-shakib), and the ramp hides it. A small regularization of ν near |∇Y| = 0 (or dropping its derivative there) would make the first Newton solve well defined. The k = 0 rows of `-check-ceed` are deliberately left out of PASS/FAIL (shakib.cpp `if (kz)`), which is acceptable only because this is documented.

## Nits

### N1. QFunctions (qf_shakib_ceed.h @00119ad91)
- `shakib_jac_qf` hard-codes `in[8]` for "qd". Derive it from the cursor after `shk_ceed_inputs`.
- `sqrt(-1.0)` is used as NaN. Use `NAN` or `0.0/0.0` with a comment.
- The Jacobian QF evaluates Y, ∇Y, Y_old and the geometry at every point although it uses only the direction and qd. This costs time on the GPU.

### N2. `-check-ceed` block (shakib.cpp @00119ad91)
- The `for kz` / `for dtc` loops have no braces, and the body is indented one level too little.
- The largest-difference diagnostic (d0e20bc56) maps a true dof to a node with `GetLocalTDofNumber(node) == node`. This is right only in serial and is not explained.

### N3. Library unit test
"stored linearization" uses raw `new`/`delete fec`, which leaks when a `REQUIRE` fails. Use `std::unique_ptr` (B-rules on ownership).

### N4. No CHANGELOG entry for the two new `TimeDepIntegratorInfo` features
The new fields are `map_state`/`map_dir`/`map_out` and `n_qdata`/`linearize_*` (rule B-CHANGELOG). The fork may be skipping CHANGELOG entries on purpose.

### N5. Short names
- Work vectors `mx, mk, md, mo` (timedep.hpp @8ce50f8fa). Names like `map_x, map_k, map_d, map_y` would say what they hold.
- `lpos` (integrator.hpp).

### N6. `ceed_cmp.py` prints a sentinel as a value
When every solve differs it prints "max rel diff -1.0e+00" (cmp_gen_np1.txt, H3Upaper line). Print "n/a" instead. `x > 1e-6*x[0]` fails on an empty solve.

### N7. Host loops in the maps on GPU backends
`CeedMapState`/`CeedMapDir`/`CeedMapOut` run on the host (HostRead/HostWrite of full L-vectors). Every residual and Jacobian action on `/gpu/cuda/*` therefore moves the whole L-vector across. This is fine for correctness, but say it in the header if GPU timings are reported.

### N8. Committed failing result
results/ceed/check_cpu_np1.txt shows S7/U "check-ceed FAILED" (Jacobian 7.8e-9). The README explains it as τ conditioning. That is acceptable, but the CTest checks only S5/U, so this case is not guarded.

## Names
| current | suggested | reason |
|---|---|---|
| `map_out` | `map_output` or `map_residual` | it maps the operator's contribution (residual or Jacobian action), not "out" in general |
| `mx, mk, md, mo` | `map_x, map_k, map_d, map_y` | say what they hold |
| `lpos` | `node_ldofs` | the L-vector positions of the 4 components of each node |
| `-pc -1` (shakib) vs `-pc 0` (vapor) for "no preconditioner" | one convention | the same option has different meanings in sibling apps |
| `-d` (shakib) vs `-dev` (vapor) | `-d/--device` (MFEM examples) | consistency |

## Good
- Both library extensions leave the default path unchanged: with no maps and `n_qdata = 0`, `AddMult`/`AddMultJacobian` take exactly the old code path. They are documented in timedep.hpp and each has a unit test with a negative check.
- The QFunctions call the same `shk_residual`/`shk_tangent` as the CPU path. There is no second copy of the physics.
- Thorough verification:
  - `-check-ceed`, with an FD reference and timings;
  - per-case Newton-history comparison on /cpu/self and /gpu/cuda/gen;
  - a byte-identical check that the CPU path is unchanged (`cpu_unchanged.sh`).
- The README under results/ceed explains every deviation (k = 0, S7/U, H3 paper mode).
- 5ecddf241 is a correct, minimal test fix (host read after a device apply).

## Notes / open questions
- With stored qdata, `SetLinearizationPoint` now runs a QFunction. It calls `UpdateQCoeff(t)`/`UpdateContext(t, dt)` first, so the stored tangent uses the coefficients at the linearization time (correct).
- `Linearize()` uses `CeedOperatorApply` (overwrite) into `g->qd`: correct. The direction slot of `zj` is stale at that point, which the header documents.
- The report's test counts (166/166 on ref/shared, 130/130 on gen) were not re-run.
