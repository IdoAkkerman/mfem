# Review: small-fixes
Base: tudship-next @ f96125b0e; own commits: 4 (3d9452347, eb567a9ee, 39ce68d37, db526a71e); size: 9 files, +249/-51.
Purpose: four separate fixes:
1. nurbs_ex24p compiles again, and its runs are registered;
2. NURBS H(curl) `CalcPhysDVShape` now includes the Piola-map derivatives;
3. rbvms-ls restarts the gen-α rate correctly;
4. L3's adaptive Evolution test uses the L1 consistent start.
Verdict: ready after small fixes (fixes 1–3 are correct and well checked; fix 4 uses the consistent start outside its documented preconditions, and the same rbvms-ls bug is left in supg-ls.cpp)
Counts: bug 0, should fix 2, nit 4

## Bugs
None found.

Checked:
- **Fix 2 maths** (fem/fe/fe_base.cpp:1534-1595 @ eb567a9ee). With u_i = Jinv_ai v_a and
  ∂Jinv/∂ξ_b = −Jinv ∂_bJ Jinv:
  ∂u_i/∂ξ_b = Jinv_di (∂v_d/∂ξ_b − Γ_adb v_a), where Γ_adb = Jinv_ac ∂²x_c/∂ξ_d∂ξ_b.
  This matches the code. Index 2 is the component and index 3 the derivative, as in
  `CalcPhysDVShape`. The fourth-order FD tests on distorted, curved and rational meshes (in 2D
  and 3D, at three scales) confirm it.
- **Fix 3** (rbvms-ls/rbvms-ls.cpp:505, 550-554, 712 @ 39ce68d37). `dx_phi[2]` was an
  out-of-bounds read with nstate = 1. `Append` after `Init` is right, because
  `GeneralizedAlphaSolver::Init` → `ODEStateDataVector::SetSize` sets the count back to 0.
  `dxp` is not touched between the read and the `Append`. `ode_solver_ws` is non-null whenever
  nstate == 1.

## Should fix
### S1. Fix 4 uses the consistent start on a DAE, which its doc excludes  (confidence: medium)
tests/unit/linalg/test_ode.cpp:997 and 1048-1064 @ db526a71e.
- The test form is the mixed Cahn–Hilliard form, where μ is algebraic. At dt = 0 the μ rows of
  dR/dk are exactly zero, so the Newton Jacobian is singular.
- `Evolution::SetConsistentStart` says "Not valid for DAEs" (nonlinearform.hpp, see the
  evolution-consistent-start review).
- The test passes only because:
  - μ0 was made consistent by hand, so the μ rows of the right-hand side are about 0;
  - GMRES then converges on a singular but consistent system.
- The μ part of k0 is whatever GMRES returns, which is not a defined quantity. Gen-α then uses
  it in its first update of μ.
- The test checks only the c part (`kc`) and the residual. A change of linear solver or
  preconditioner (for example a direct solver) can make it fail.

Options:
- (a) Keep the zero start here. The test is about the adaptive driver, not L1.
- (b) Keep the consistent start, but state in the comment that this relies on GMRES with a
  consistent singular system, and also check that k0 is finite.
- (c) Better: test the consistent start with the adaptive driver on a non-DAE form (primal
  heat/Allen–Cahn).

### S2. supg-ls.cpp still has both restart bugs  (confidence: high, by reading)
rbvms-ls/supg-ls.cpp:562 (`dx_phi[2]->GetTrueDofs`) and :564 (`GetState().Append` before
`ode_solver->Init` at :663) @ db526a71e. These are the same two bugs as fix 3. The report notes
this but leaves them, because the brief named only rbvms-ls.cpp. Apply the same three-line fix,
so that the apps do not drift apart.

## Nits
### N1. The nurbs_ex24p header lists runs that are not registered
miniapps/nurbs/nurbs_ex24p.cpp:5-25. The "Sample runs" header is still the ex24p list
(star.mesh, beam-tet, ...), not the five NURBS runs now registered in CMake and the makefile.
Add those runs to the header (rule 0.10 / A13).

### N2. Surface meshes only checked in debug builds
fem/fe/fe_base.cpp:1538. `CalcPhysDVShape_ND` checks `Trans.GetSpaceDim() == dim` with
`MFEM_ASSERT` only. The old formula used `InverseJacobian()` and ran (approximately) on surface
meshes. In release builds, a surface NURBS H(curl) mesh now reads `PiolaFactors` for the wrong
size. Use `MFEM_VERIFY`, or say in the docs of `NURBS_HCurl*::CalcPhysDVShape` that surface
meshes are not supported.

### N3. Restart flag name
rbvms-ls/rbvms-ls.cpp:505. The name `restart_rate` (a bool) reads like a value. Suggest
`have_restart_rate`.

### N4. Long line in the test
tests/unit/fem/test_physhessian.cpp has one line longer than 80 columns
(`if (kind == MeshKind::NURBSRational) { return MakeMesh(...); }`).

## Names
| current | suggested | reason |
|---|---|---|
| `restart_rate` | `have_restart_rate` | it is a flag, not the rate |
| `CheckVectorGrad` / `VectorErrors` (test renames) | keep | the names fit both the H(div) and the H(curl) maps |

## Good
- One fix per commit, with commit messages that give the cause, the maths and the check. This
  makes the library fixes easy to cherry-pick.
- Fix 2 is a shared helper next to L5's `CalcPhysDVShape_RT`, which removes two copies of the
  old formula. The FD tests failed before the fix and pass after it.
- The rbvms-ls fix found the second, real cause (`Append` before `Init`) and proved the result
  with a bitwise comparison of restarted and uninterrupted runs.
- The changed results on curved H(curl) meshes (nurbs_vector_diffusion on the disc now
  converges) are reported, and so is the ball case that still breaks down (Nitsche penalty).

## Notes / open questions
- The ball/Nitsche indefiniteness (report open question 2) is outside this branch, but now
  happens for both H(div) and H(curl).
