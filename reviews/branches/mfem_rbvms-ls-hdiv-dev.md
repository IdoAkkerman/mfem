# Review: mfem/rbvms-ls-hdiv-dev
Base: tudship @ ac3e59fb1; own commits: 6 (a539caa5b..855321371) + merge 1a914816b
(tudship d3bb76f60 merged in; it merged without conflicts, and `git show --cc` is empty);
size: 9 files, +1889/-35.
Purpose: a level-set RBVMS solver with a NURBS H(div) velocity and a compatible
pressure, so div u_h = 0. It drops PSPG, imposes the tangential velocity with
Nitsche, and uses a block lower-triangular preconditioner with a scaled
pressure-mass Schur complement. Serial only at this point.
Verdict: needs work. The level-set stabilisation parameter has the wrong
dimension (copied from integrator.cpp), so SUPG on the level set almost vanishes
for small dt. The pressure written for VisIt is dp/dt, not p. Everything else is
clean and well documented.
Counts: bug 1, should fix 5, nit 6

## Bugs
### B1. tau_ls has units of time^2, not time  (confidence: high on the units, medium that it is unintended; verified: no, from reading the code)
`rbvms-ls/integrator_hdiv.cpp:160-173 @855321371` (later `GetInvTauLS()`,
`integrator_hdiv.cpp:218-230 @683677711`):
`tau_ls = 1.0/(Ct/(dt*dt) + u.G.u)`. This has units of s^2. The SUPG weight
`tau_ls u.grad v` must be dimensionless, so `tau_ls` must be in seconds. The
standard form, also used for `tau_m` two lines below, is
`(Ct/dt^2 + u.G.u)^(-1/2)`.
- Effect: in the README dambreak (SI units, dt = 0.01) tau_ls ≈ dt^2 = 1e-4
  where about 1e-2 is expected. The level-set SUPG term is about 100 times
  too weak.
- The result also changes with the choice of units.
- The formula is copied from `integrator.cpp:146` (`IncNavStoIntegrator`,
  inherited), so rbvms-ls has the same issue.
- Fix: `tau_ls = 1.0/sqrt(GetInvTauLS())`. Keep the Jacobian factor
  `test_phi` as it is. Fix integrator.cpp as well, or state in a comment why
  the squared form is wanted.

## Should fix
### S1. The VisIt pressure is (p^{n+1} - p^n)/dt, not p  (confidence: medium)
`rbvms-ls/rbvms-ls-hdiv.cpp:614 @855321371`:
`add(-1.0/dt, xp0.GetBlock(1), 1.0/dt, xp.GetBlock(1), xpi.GetBlock(1))`.
- The integrator uses the state `elsol[1]` as the pressure
  (`integrator_hdiv.cpp:142`, Jacobian factor dt at :367). So the written
  field `p` is the pressure rate.
- `rbvms/rbvms.cpp:501` interpolates the state, as is done here for u and phi.
- The line is copied from `rbvms-ls.cpp:811`. It is copied again into the
  split and sharp drivers.
- Fix: `add(fac, xp0.GetBlock(1), 1.0-fac, xp.GetBlock(1), ...)`, or document
  that the field is the pressure rate.

### S2. The inconsistent DC adds a kinematic viscosity to a dynamic one  (confidence: high on the units)
`integrator_hdiv.cpp:192-198 @855321371`: `mu += kdc0*h*h*|grad u| + ...`.
- The `kdc0` term has units m^2/s, which is a kinematic viscosity, but `mu`
  is dynamic. The `kdc1` term does have dynamic units.
- The README dambreak needs `-nsk0 1` to stay stable. In water (rho = 1000)
  the added viscosity is therefore 1000 times smaller than in air, relative
  to rho.
- Copied from `integrator.cpp:175`.
- Fix: multiply by `rho`, or document the convention.

### S3. The Jacobian does not match the residual for some terms; this is not documented
`integrator_hdiv.cpp:353-387 @855321371`. The following are left out:
- the Newton part of the convection, i.e. Picard (this one is documented);
- the derivative of the SUPG test function with respect to u;
- the derivatives of `tau_m`, `tau_ls` and `kdc` with respect to u;
- the momentum-level-set coupling through `mu` and through the SUPG term
  (only `drho` in the Galerkin term is kept).

This is fine for an inexact Newton method. The help text and README say
"Newton", though, and the driver uses `Newton_RelTol` 1e-3 with at most 10
iterations. Say in the class comment which terms are dropped. That helps
whoever later reads a convergence history.

### S4. The pressure constant is not fixed
The normal velocity is strong on all boundaries (`rbvms-ls-hdiv.cpp:467-475`),
so the Jacobian has a one-dimensional null space: constant pressure.
- FGMRES with `iterative_mode=false` usually copes with this.
- The CG Schur solve on the mass matrix is not singular.
- But the pressure level can drift from step to step. That drift then shows
  up in S1's output and in any force computation.
- Fix: either pin a pressure dof, or remove the mean after each step. Then
  document the choice.

### S5. Large duplication between drivers; the shared structure needs a plan
By the end of the chain (d36223045), `rbvms-ls-hdiv-split.cpp` shares 625 of
its 671 lines with `rbvms-ls-hdiv.cpp`, and `rbvms-ls-hdiv-sharp.cpp` shares
541 of its 649 lines. All three repeat about 400 lines of `rbvms-ls.cpp`:
`CheckBoundaries`, `OutputData`, `CountingResidualMonitor`, option parsing,
the time loop and the VisIt interpolation (counted with `diff | grep -c '^>'`).
- Each fix has to be made 3-4 times. S1, B1 and S2 above are already copied
  into every driver.
- Suggested structure: one `rbvms-ls-hdiv.cpp` with `--level-set
  nurbs|split|split-reduced` and `--interface smooth|sharp`. Alternatively,
  move a `struct HDivOptions` (parsing), a `class HDivSolver` (spaces, form,
  preconditioner, Newton) and a `class StepOutput` into `rbvms_ls_hdiv_app.hpp`.
  The drivers would then only pick the level-set space, the integrators and
  the volume correction.
- `CheckBoundaries` and `OutputData` could go into `tudship-util.hpp`.

## Nits
### N1. `mfem_error` is used in `CheckBoundaries` (`rbvms-ls-hdiv.cpp:54,58`), copied code (A10). Prefer `MFEM_VERIFY` with the attribute in the message.
### N2. The option names `-sc/--schur-scaling` clash with the standard `-sc --static-condensation` (A14). `--dt_vis` uses an underscore, and `-r` is used where MFEM uses `-rs`. Suggested: `-schur`, `--dt-vis`.
### N3. `using namespace mfem;` at header scope in `integrator_hdiv.hpp:13`. It is the same in `integrator.hpp`, but avoid it in new headers (B17 spirit).
### N4. The `OutputData` constructor of `rbvms-ls.cpp` still takes `dim` and `bdr_attr`, which are no longer used after 15faac32c.
### N5. `ConvectionDistanceSolver::ComputeVolume` is now public but has a side effect: it sets the zero level set of the redistancing integrator (documented in `dist_solver.hpp`). A `const`, side-effect-free volume function would be safer. The current call order in the driver is fine, because `ComputeScalarDistance` sets the level set again.
### N6. The header says the velocity gradients come from `CalcPhysDVShape`, which is exact only for affine maps. Fine as a known limit. nurbs-hdiv-hessian 8e5e96d9c later fixes the curved case, so the README limitation can then be removed.

## Names
| current | suggested | reason |
|---|---|---|
| `GetTau(tau_m, tau_c, tau_ls, ...)` | split as later done (`GetInvTauLS`) | done in 6b5c6bdff |
| `JacobianPreconditioner` | `HDivBlockPreconditioner` | every preconditioner preconditions a Jacobian; the name should say what is special |
| `-sc` | `-schur` | clash with the MFEM standard flag |
| `xp`, `xp0`, `xpi` | `x`, `x_old`, `x_vis` | inherited, but the meaning is unclear |

## Good
- Clear class docs. The Schur-scaling derivation in `integrator_hdiv.hpp`
  (`SchurScaleCoefficient`) checks out: S ≈ dt²/(ρh² + dt μ) M_p, sign and
  scaling correct.
- I checked every residual and Jacobian term against each other except those
  listed in S3. The level-set Jacobian fix in 855321371
  (`test_phi (sh_phi + dt u.grad sh_phi)^T`) is correct.
- The symmetric Nitsche terms and the penalty Cb μ/h_n are correct. g.n has
  to match the strong normal velocity, and the docs say so.
- Useful diagnostics: volume after flow, redistancing and correction, ‖div u‖,
  and iteration counts. A manufactured Stokes case: I checked mms.c's force
  against -Δu.
- The serial/parallel level-set mirror is checked at run time (true sizes and
  dof order).

## Notes / open questions
- `SerialHypreSolver` (removed later in par-dev) wraps the momentum block in a
  `HypreParMatrix` that shares its data and reorders the diagonal in place. It
  is documented and harmless for `SparseMatrix::Mult`.
- The volume is the smoothed-Heaviside volume (`form.GetEnergy`). The "volume
  after flow" and "after redistance" values therefore also change when |∇φ|
  changes, not only when the interface moves. Worth a sentence in the README.
- The volume correction aims at the start-of-step volume, not at `vol_init`,
  so drift can build up. The sharp driver aims at `vol_init`, which is better.
