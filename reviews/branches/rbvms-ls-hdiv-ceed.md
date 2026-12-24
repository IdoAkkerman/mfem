# Review: rbvms-ls-hdiv-ceed
Base: rbvms-hdiv-ceed @ ecafc4d9c, plus merge 6d0e24407 of rbvms-ls-ceed @ 5aeff5d40. Own commits: 5
(eee466f3c..1d2414876) plus the merge. Size of the own commits: 34 files, +5186/-425. Of that, about 1.8k lines
are frozen reference copies (`rbvms-ls/test/ref_integrator_hdiv*`) and about 0.95k are results.
Purpose: G1 refactor of the rbvms-ls H(div) integrators (smooth, split and sharp) into the
pointwise header `qf_rbvms_ls_hdiv.h`, the libCEED path of the interior integrator, and new driver
options (device, `-ceed`, `-cc`, `-jac`, `-pc`, `-kd`), with tests and results.
Verdict: **ready after small fixes**. The refactor is checked against a frozen copy of the
original to round-off, and the libCEED path is checked against the CPU path. One latent trap: the sharp integrator inherits `GetCeedInfo`.
Counts: bug 0, should fix 1, nit 5

## Merge 6d0e24407
`git show --cc 6d0e24407` shows no hunks. The merge was clean and has no hand-made conflict
resolution. Nothing to review.

## Bugs
None found.

## Should fix
### S1. `SharpRBVMSIntegrator` inherits `RBVMSIntegrator::GetCeedInfo()`  (confidence: high that it is inherited, medium on the impact; verified: by reading)
`rbvms-ls/integrator_hdiv_sharp.hpp:132` @ 1d2414876 derives from `RBVMSIntegrator`, which
overrides `GetCeedInfo` (`integrator_hdiv.hpp:207`, `integrator_hdiv.cpp:388`). The sharp class
does not override it. If someone calls `UseCeed()` on a form with the sharp integrator, libCEED
would evaluate the smooth-rule QFunction with sign-based properties. The cut-cell rules and the
interface Jacobian terms would then be dropped without any error. The sharp driver has no `-ceed` today
(a483742f7 adds only `-jac` there), so nothing calls this path now. Fix (one line in the sharp class):
```cpp
   bool GetCeedInfo(const Array<FiniteElementSpace *> &,
                    ceed::TimeDepIntegratorInfo &) override { return false; }
```
(or `MFEM_ABORT("no libCEED path for the sharp integrator")`). The split rules
(`GetRule(..., split)`) are fixed per geometry, so the split integrator is fine.

## Nits
### N1. `CompareForms` is copied
`rbvms-ls/rbvms-ls-hdiv.cpp:125` @ 1d2414876 is almost the same as the one in
`rbvms-hdiv/rbvms-hdiv.cpp`, and rbvms-ls has one too. Move it to `tudship-util.hpp`.
### N2. The frozen reference copies are bulky
`rbvms-ls/test/ref_integrator_hdiv{,_sharp}.{cpp,hpp}` (about 1.8k lines, eee466f3c) keep the
pre-refactor integrators so that the identity test can run. That is a good way to check the refactor. But say
in the CMake comment or the README that they are frozen on purpose and must not be edited, and decide when to
remove them (for example once the README cases have been re-baselined).
### N3. Results
`rbvms-ls/results/hdiv/*` (about 950 lines of text) is fine in size. The scripts (`cases.sh`,
`ceed_cases*.sh`) point to the job's build directory (results/hdiv/README.md says so), so they
do not run as-is elsewhere.
### N4. 3D is excluded with no early check
The `qf_rbvms_ls_hdiv_ceed.h` header comment says that 3D needs 17 fields, more than libCEED 1.1.2 allows. With `-ceed` in
3D, the driver hits the library's `MFEM_VERIFY` in `TimeDepOperator::Setup` (the message is clear).
It would be friendlier to check `dim == 2 || !use_ceed` with the option parsing in `rbvms-ls-hdiv.cpp`.
### N5. The parameters are copied once
`GetCeedInfo` copies the parameters (`GetParams(c.prm)`, `integrator_hdiv.cpp:400`) once, at `SetupCeed`
time. Changes made later with `SetJacobianType`/`SetInconsistentDC` would not reach libCEED (dt
comes from the header, so dt is fine). The driver sets everything before `UseCeed()`. Put a one-line note in the header doc.

## Names
| current | suggested | reason |
|---|---|---|
| `w2` (rbvms-ls-hdiv.cpp, the CPU copy of the weak BC) | `weak_int_cpu` | matches `cpu_int` / `form_cpu` |
| `LSH_FLOW`, `LSH_LS` | fine | |

## Good
- G1 identity is shown properly: the element and boundary residuals and Jacobians agree with the frozen original to
  1e-15..7e-14 for smooth, split and sharp, in 2D and 3D, on rational meshes (results/hdiv/rbvms_ls_hdiv_test.txt).
  The README cases give identical logs with the default options (driver-defaults-vs-g1.txt).
- The legacy tangent is kept as the default, and its approximations are listed exactly in the doc of
  `lsh_jvp_legacy()`. The exact tangent uses dual numbers on the same residual, so there is no second copy of the physics.
- The libCEED QFunction is a thin adapter. It puts r.rdiv on the diagonal of the gradient coefficient,
  which is right because div w = tr(grad w). It uses the H(div) Piola helpers of the library commit.
- The new options keep the old behaviour by default (`-kd 50`, `-pc 1`, `-jac 0`). The device syncs
  (`SyncFromBlocks`/`SyncToBlocks`) are put where the blocks are written.
- The ctests cover the pointwise test, the libCEED test on /cpu/self, a dambreak with libCEED and `-cc`, and an np4 CPU dambreak.

## Notes / open questions
- The weak BC here has no convective boundary term. That is consistent, because the momentum equation is
  in advective form and the normal velocity is strong. So the change of rbvms-hdiv f90562b74 is not needed here.
- `/gpu/cuda/gen` fails at kernel launch (results/hdiv/hdiv_ceed_test-cuda-gen.txt). This is the same libCEED
  shared-memory limit as in rbvms-hdiv-ceed.
