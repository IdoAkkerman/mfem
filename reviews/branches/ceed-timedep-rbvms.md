# Review: ceed-timedep-rbvms
Base: origin/alpha @ edf39a4fa (+ merge of add-time-dep-nlform 5a98a8483, b0e2b6aeb); own commits: 8
(0a1e3aade, 0321ec700, 518429bfe, fbdfd1c6a, 711be83a3, 43bea9e9e, 02f1e4ded, ff9498ece) + merge
resolution b0e2b6aeb; size: 28 files, +4638/-549.
Purpose: opt-in libCEED path (`UseCeed()`) for the residual and matrix-free Jacobian of
(Par)(Block)TimeDepNonlinearForm, incl. Hessian bases and rational NURBS (job G); rbvms physics moved
to pointwise `qf_rbvms.h` and run through that path; device fixes for rbvms under CUDA.
Verdict: ready after small fixes — the library path is careful and well tested (CPU vs libCEED to
1e-15 on H1/NURBS, serial/parallel); missing: copy protection, reset on Update(), docs/CHANGELOG.
Counts: bug 0, should fix 7, nit 9

## Bugs
None found. I checked: QFunction field sizes and eval modes vs `timedep_qf.h`, layouts of
interp/grad/geo/qc (strides {1,Q,Q*QD}), restrictions (byNODES and byVDIM offsets/compstride),
the quotient rule (value, gradient, Hessian) and the rational test transform, the Hessian map vs
`FiniteElement::CalcPhysHessian` (same 1e-10 curvature threshold, same LHM inverse), Ceed object
lifetimes (each object destroyed once, `SetArray(USE_POINTER)`/`TakeArray` paired), the
essential-dof treatment of `TimeDepCeedGradient` (columns zeroed, identity rows = DIAG_ONE),
`#ifdef MFEM_USE_CEED` stubs, empty ranks (no collective calls in setup), and that the
residual/Jacobian use separate stacked vectors (a residual call between GetGradient and the
Jacobian actions, e.g. line search, does not corrupt the linearization point).

## Should fix
### S1. Raw Ceed handles in copyable classes  (confidence: high; verified: no, by reading)
fem/ceed/interface/timedep.hpp:110-173 @ ff9498ece — `TimeDepOperator` owns CeedQFunction,
CeedQFunctionContext, CeedVectors and `Group*` and destroys them in the destructor, but has the
implicit copy constructor/assignment; a copy destroys everything twice. Same for `Group`
(timedep.cpp:129). `TimeDepCeedGradient` (nonlinearform.hpp:625) holds non-owned pointers, fine.
Fix: `TimeDepOperator(const TimeDepOperator &) = delete; TimeDepOperator &operator=(const
TimeDepOperator &) = delete;` (B8).

### S2. libCEED operators are not reset by Update() / mesh motion  (confidence: high; verified: no)
fem/nonlinearform.cpp:2303 (`SetupCeed`, `ceed_ready`), 3416 @ ff9498ece. `NonlinearForm::Update()`,
`BlockNonlinearForm::Update()` and the Par versions do not delete `ceed_ops` or clear `ceed_ready`.
After a space change, `AddMult` aborts on its size check (timedep.cpp:705); after moving mesh nodes
(same sizes) the cached geometry (w det J, J^{-1}, Hessian map, timedep.cpp:469-534) is silently
stale. Fix: reset the libCEED state in the forms' `Update()` (call `UseCeed(use_ceed)`), and
document in `UseCeed()` that the geometry is frozen at setup (or check
`mesh->GetNodesSequence()`/`fes->GetSequence()` in `SetupCeed`).

### S3. Context is a snapshot taken in GetCeedInfo  (confidence: high; verified: no)
miniapps/fluids/rbvms/integrator.cpp:399 @ ff9498ece — `c.prm.jac = jac` (and dim/hess) is written
once when the form builds its operators (first Mult). The library copies `info.ctx` before every
apply, but the integrator never refreshes `ceed_ctx`, so a later `SetJacobianType()` (or any other
parameter setter) changes the CPU path only. Same pattern in rbvms-ls (GetParams). Fix: rebuild
`ceed_ctx` in the setters / `SetTime()`, or document in `TimeDepIntegratorInfo::ctx` that the
integrator must keep that buffer current.

### S4. `TimeDepFieldUse::value/grad` flags are ignored  (confidence: high)
fem/ceed/interface/timedep.hpp:37-43, timedep.cpp:228-237, 367-381 @ ff9498ece — only `.hess` (and
`test_value/test_grad`) are used; every field always gets a value and a gradient input, whatever
`state/rate/dir[s].value/grad` say. The API suggests selectivity that does not exist, and the
QFunction must know the input layout anyway. Either drop the value/grad flags (keep `hess`), or
document "only hess changes the layout; value/grad are informational".

### S5. No check of the element type  (confidence: medium)
fem/ceed/interface/timedep.cpp:246-296, 445-449 — the path is only right for scalar H1-type
elements with `map_type == VALUE` (CalcShape is used as the physical basis). An L2 space with
INTEGRAL map type, or ND/RT spaces with non-negative dofs on some elements, would give wrong
results silently (only `dof >= 0` is checked). Add `MFEM_VERIFY(fe->GetMapType() ==
FiniteElement::VALUE && fe->GetRangeType() == FiniteElement::SCALAR, ...)` in Setup.

### S6. JIT source paths only work in the source tree  (confidence: medium; verified: no)
miniapps/fluids/rbvms/qf_rbvms_ceed.h:27 includes `"../../../fem/ceed/interface/timedep_qf.h"`,
and `info.residual_loc = rbvms_res_qf_loc` relies on `__FILE__` (relative in makefile builds,
resolved against the run directory). MFEM's own ceed integrators use `ceed::GetCeedPath()`
(util.cpp:255, install or source dir). For an installed MFEM or an out-of-tree app the GPU JIT
will not find the file. Since later jobs reuse this pattern, document it in `timedep.hpp`
(how an app should give `*_loc` and include `timedep_qf.h`), or add the MFEM ceed path as a JIT
source root so apps can `#include "interface/timedep_qf.h"`.

### S7. Docs: CHANGELOG, rbvms README/sample runs, gradient shape in parallel
- No CHANGELOG entry for `UseCeed()`/`ceed::TimeDepOperator`/`GetCeedInfo()` (rule 11).
- `ParBlockTimeDepNonlinearForm::GetGradient()` returns a 1x1 BlockOperator in the libCEED mode
  (pnonlinearform.cpp:1476-1493) instead of nblocks x nblocks; callers using `GetBlock(i,j)`
  (block preconditioners) break. Say so in the header doc of `UseCeed()`/`GetGradient()`.
- rbvms README and the sample-run header of rbvms.cpp/prbvms.cpp do not mention `-d`, `-ceed`,
  `-jac`, `-pc` (only CMake/makefile tests do).

## Nits
### N1. Line length / style
astyle-clean, but lines > 80 col: timedep.cpp:152, 387-388 (106/109), 429-433; timedep_qf.h:301.
### N2. Dead code
`ceed::TimeDepJacobian` (timedep.hpp:176-185, timedep.cpp:28-36) is unused and untested;
`TimeDepOperator::ctx_data` is only used once in Setup (could be a local).
### N3. Duplication
`UseCeed/SetupCeed/HasCpuIntegrators/CeedHandles` are written twice (TimeDepNonlinearForm and
BlockTimeDepNonlinearForm, nonlinearform.cpp:2295-2330 and 3408-3440); BlockTimeDepNonlinearForm::
GetGradient builds bx/bdx/Prolongate twice (3329-3341). `SkipOnGen` is copied in both test files.
### N4. Grouping key tolerance
`AppendKey` (timedep.cpp:100) groups NURBS elements whose tabulated bases agree to 1e-10 absolute
and uses the first element's basis: fine, but say so in a comment (an error up to ~5e-11 is
possible for graded knots).
### N5. `double` in `CeedTDHeader`/`CeedTDGeo` (timedep_qf.h:69-94) instead of `CeedScalar`;
mismatch if libCEED is built in single precision.
### N6. Unused parameters in default `GetCeedInfo()` (nonlininteg.hpp:221, 325): unnamed or
`MFEM_CONTRACT_VAR` to avoid -Wunused-parameter.
### N7. Tests print with `mfem::out` (test_ceed_timedep.cpp:96-101) instead of INFO/CAPTURE (rule
12); `fec` leaks when a REQUIRE fails (use unique_ptr). Only `Ordering::byNODES` is tested; the
byVDIM restriction branch has no test.
### N8. rbvms.cpp:151 `if (true)` left over from the parallel copy; `-jac` values other than 0/1/2
are not rejected (`-jac 3` behaves as 1). qf_rbvms.h:497 comment "Convection (inflow part)"
is under `uun >= 0` (outflow); the physics equals the original code, only the comment is wrong.
### N9. Merge b0e2b6aeb: tests/unit/CMakeLists.txt puts `test_timedep_nonlinearform.cpp` after
`test_tmop.cpp` (not alphabetical). Separate `pceed_tests` file/binary deviates from A16 (parallel
tests in the same file), justified because ceed_tests has a serial main.

## Names
| current | suggested | reason |
|---|---|---|
| `zr`, `zj`, `zr_x`, `zj_d` | `stack_res`, `stack_jac`, `stack_res_pos_x`... | say what they are (stacked work vectors / positions) |
| `nct`, `zb`, `HA`, `HB`, `BO`, `RZ`, `R` (Group) | `ncomp_stacked`, `stack_offset`, `hess_basis_a`, ..., `out_restr` | very terse; only comments explain them |
| `Num()` (timedep.cpp:124) | `std::to_string` directly | trivial wrapper |
| `GetCeedInfo` | `GetCeedTimeDepInfo` | the integrator base classes may get other ceed hooks |
| `CeedOnDevice()` | ok | — |

## Good
- One physics implementation: CPU integrators and QFunctions call the same templated pointwise
  functions; the exact tangent is dual numbers on the residual (no second copy).
- Faithfulness is designed in: same rule via `info.rule`, Hessian map copied from
  CalcPhysHessian incl. the curvature threshold, and the report's checks are direct (residual and
  Jacobian action vs CPU, 7e-16).
- Default builds/paths unchanged: everything behind `use_ceed`, stubs without MFEM_USE_CEED.
- Clear ownership doc (form owns ops; integrator owns context) and explicit host/device handling
  with `mfem::Read(mem, n, dev)` independent of UseDevice flags.
- The SparseMatrix not-finalized host-pointer fixes (sparsemat.cpp:1189, 2452, 2536) are real bug
  fixes for device runs.

## Notes / open questions
- The libCEED Jacobian has no active input, so no diagonal/Jacobi preconditioner; `-ceed` needs
  `-pc 0`, which limits it to small meshes (report says so).
- CPU AssembleElementGrad of rbvms now builds the element matrix from n_in unit-direction jvp
  calls per point (15 in 2D, 34 in 3D, each exact one with dual numbers); not timed. Worth a quick
  timing before making it the only CPU path.
- rbvms CFL is no longer computed on the libCEED path (cfl2 discarded); the drivers do not use
  it (`form.GetCFL()` is commented out), so no effect today.
