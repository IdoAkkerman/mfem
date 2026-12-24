# Review: rbvms-ls-ceed
Base: tudship-next @ f96125b0e; own commits: 4 (5f2ad07f1, 079968973, ec51b0a78, 5aeff5d40); size:
19 files, +6373/-1121 (of which test/ref_integrator.* = 3556 lines, a frozen copy of the old code).
Purpose: move the rbvms-ls physics (RBVMS + level-set SUPG, weak normal BC, Heaviside) into
pointwise `qf_rbvms_ls.h`, plug the interior integrator into job G's libCEED path, add
`-d/-ceed/-jac/-pc/-kd` options, tests and results. Application code: loose MFEM rules.
Verdict: ready after small fixes — physics checked against the original (frozen copy, 4e-15) and
libCEED vs CPU (<= 6e-13); stale-context hazard and the bulky frozen copy should be addressed.
Counts: bug 0, should fix 4, nit 6

## Bugs
None found in the own commits. Residual in qf_rbvms_ls.h:305-362 matches the original
`RBVMSIntegrator::AssembleElementVector` (f96125b0e integrator.cpp:1615-1770): rho/mu from H,
res_m = rho(acc) + grad p with f per unit mass, tau before the DC viscosity, flux
-p~ I + 2 mu sym(grad u) - rho u' u^T, PSPG, level-set Galerkin + SUPG. QFunction field order,
rational bits (u=bit0, p=bit1, phi=bit2) and test outputs in qf_rbvms_ls_ceed.h agree with
`GetCeedInfo` (integrator.cpp:1804-1855) and the library layout.

## Should fix
### S1. libCEED context is a snapshot  (confidence: high; verified: no)
rbvms-ls/integrator.cpp:1818 @ 5aeff5d40 — `GetParams(c.prm)` copies kdc0, kdc1, Cd, Ct, jac,
Heaviside eps at the first Mult. `SetKDCParams`, `SetConsistentDC`, `SetJacobianType` or a change
of `Heaviside::eps` afterwards affect only the CPU path. The driver sets everything before the
first step, so no effect today. Refresh `ceed_ctx` in the setters/`SetTime()` or document it
(same issue as ceed-timedep-rbvms S3).

### S2. 3556-line frozen copy of the original integrator in the default build
rbvms-ls/test/ref_integrator.cpp/.hpp (5f2ad07f1), built by `add_mfem_miniapp(rbvms_ls_test)`
(CMakeLists.txt:87). Useful as oracle for the refactor, but it is a second copy of the physics
(incl. the known exchanged-shape bugs) that must be compiled and kept building. Suggest: after
the refactor is accepted, replace it by stored reference element vectors/matrices, or build the
test only with MFEM_ENABLE_TESTING.

### S3. "One physics implementation" is not complete
rbvms-ls/integrator.cpp:92-180 @ 5aeff5d40 — `IncNavStoIntegrator` (GetTau, GetTauB, GetKdc) and
`OutflowIntegrator` (:1857) keep their own copies of tau/DC formulas. The report says they are
unused (supg-ls.cpp does not build). Delete them or port them; otherwise the next change of tau
has to be made in three places.

### S4. No dt > 0 guard in tau (preserved from original)
qf_rbvms_ls.h:252 `tm0 = prm->Ct/(dt*dt)` — dt = 0 (e.g. an energy/initial evaluation) gives
inf/NaN, unlike qf_rbvms.h:175 (`dt > 0 ? ... : 1e-10`). Original code did the same, so CPU
output is unchanged either way; worth aligning the two headers.

## Nits
### N1. Option naming: `rbvms_ls_test -d <data dir>` but `rbvms_ls_ceed_test -d <device> -dd <data>`
(CMakeLists.txt:108-112) — use the same flag for the data directory in both.
### N2. `-jac` values outside 0..2 are not rejected (rbvms-ls.cpp:729-734); `-kd` is not a standard
MFEM flag (examples use `-kdim`? none fixed) — fine, but list it in the README options.
### N3. `rbvms-ls-dambreak-ceed` ctest is outside `if (MFEM_USE_MPI)` while rbvms-ls needs MPI
(CMakeLists.txt:113-121); harmless if the directory is only added with MPI.
### N4. `const_cast<real_t*>(r.HostRead())` in tudship-util.hpp:244 — a `const Vector r_i` view
from `HostRead()` would not need the cast (minor).
### N5. Legacy tangent keeps the original's exchanged level-set/velocity shape functions
(qf_rbvms_ls.h:417-428, verified by a same-basis MFEM_VERIFY at integrator.cpp:1671). Correctly
documented; consider making `-jac 2` the default once histories are accepted.
### N6. Results files (results/*.txt, ~180 lines) are small and fine; README section clear.

## Names
| current | suggested | reason |
|---|---|---|
| `hv_tiny` / `Heaviside::epsilon`, `hv_eps` / `Heaviside::eps` | `hv_floor`, `hv_halfwidth` | `eps` vs `epsilon` are easy to swap |
| `rls_*` prefix | ok | short, unique |

## Good
- Strong evidence of faithfulness: element-level comparison against the frozen original (8
  meshes, interior + boundary), FD checks of the exact tangents, and CPU vs libCEED block by block,
  incl. the dambreak initial state and rational NURBS.
- Minimal driver changes, defaults bitwise identical (report), explicit block/base syncs.
- Uses job G's library path without library changes; QFunction is a thin unpacking layer.

## Notes / open questions
- Pre-existing (not in own commits, high confidence): rbvms-ls.cpp:587
  `dx_phi[2]->GetTrueDofs(...)` with `dx_phi(nstate)` and nstate == 1 is out of bounds on restart;
  should be `dx_phi[0]` (introduced in fe402a5af).
- Pre-existing astyle issues in integrator.hpp:104 and rbvms-ls.cpp (not changed by this branch);
  test/ref_integrator.hpp is not astyle-clean because it is a verbatim copy.
- Redistancing and weak BC stay on the CPU; `-ceed` needs `-pc 0` and `-kd 1000` (restarted
  unpreconditioned FGMRES stalls) — usable only on small meshes, as the report says.
