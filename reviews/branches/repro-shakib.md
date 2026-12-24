# Review: repro-shakib
Base: tudship-next @ f96125b0e; own commits: 13 (518d63a54..4cd073048, linear); size: 63 files,
+7895/-0 (shakib/ only, plus one `add_subdirectory(shakib)` line in CMakeLists.txt).
Purpose: CPU reproduction of Shakib–Hughes–Johan (1991) [S] and Hauke–Hughes (1998) [H]:
space-time GLS for compressible flow as a conservative backward-Euler step, four variable sets
(V, U, (ρ,u,T), (p,u,T)), nodal constraints in any set, cases S1–S7, H1–H5, results and scripts.
Verdict: **ready after small fixes** — the pointwise physics matches PLAN.md and is well tested;
fix the corner-case mesh (leading edge and corner are not mesh nodes) and the unsafe defaults
before results are quoted.
Counts: bug 2, should fix 6, nit 7

The pointwise physics was checked line by line against PLAN.md §1–§3 (qf_shakib.h @ 4cd073048):
- V(q) and q(V) match S(2.15)–(2.20) with s0 = 0 (lines 213–295).
- F, F^d, κ = γc_vμ/Pr and λ = −2μ/3 match (lines 328–371).
- Galerkin sign: rg = F^d − F. Boundary term: +(F − F^d)·n.
- Low-order LS term: Ã_jᵀτ̃R with R = Σ F_j,Y Y_,j, which is the same vector in every set (PLAN §2.4).
- τ_HM is L⁻ᵀ M^{-1/2} L⁻¹ with M = c0 I + α_ss B_s² + α_nn B_n², B = L⁻¹ÃL⁻ᵀ, i.e. S(3.44) with
  α_sn = 0. The coth correction σ_i = Φᵀ K̃_g Φ / d matches S(3.39)–(3.42), and the series limits
  are right.
- Metric: g^{jl} = JJᵀ/4 and g_kl = 4J⁻ᵀJ⁻¹, i.e. the ξ ∈ [−1,1] convention.
- ν_quad, ν_HM H(9), ν_min H(11), DC-Lin S(3.70) and the DC operator g^{jl}W_,j·A0Y_,l = H(14)
  all match.
- Jump term: (U(Y) − U(Y_old))/Δt_loc, where Y_old = elfun − dt·elrate.

I found no sign or scaling error.

## Bugs
### B1. Corner meshes S7/H5: the leading edge and the corner are not mesh nodes  (confidence: high; verified: yes, arithmetic + committed results)
`shakib/cases.hpp:257-281 @ 888fb965b` (the S7/H5 branch of `make_case`) places the nodes at
x = x0 + (x1 − x0)·j/104:
- **H5** (x0 = −0.1, Δx = 0.018269): x = −0.00865 and 0.00962 lie around the leading edge, and
  0.99615 and 1.01442 around the corner.
- **S7** (x0 = −0.2, Δx = 0.019231): the corresponding nodes are −0.00769 / 0.01154 and
  0.99231 / 1.01154.

Two consequences:
- **Leading edge.** The wall/symmetry split uses the centre of each boundary edge (xc < 0 →
  attribute 5). So the edge that straddles x = 0 becomes wall, and the no-slip plate starts at
  x = −0.0087 (H5) or −0.0077 (S7). `results/H5_wall.png.txt` indeed starts with a wall node at
  x = −0.00865 (C_p = 0.57).
- **Corner.** It falls inside an element: the wall goes from (0.996, 0) to
  (1.014, tan10°·0.0144). That is a ≈ 7.9° segment followed by the 10° ramp, instead of a kink at
  x = 1.

Why it matters: the reported separation and reattachment points (0.888 / 1.165 vs [S] 0.88 /
1.17) are compared at the 0.01 level, and the errors here are of that size (about half an
element). [H] and [S] place nodes at the leading edge and at the corner.

Fix: grade or split x so that x = 0 and x = 1 are nodes. For example, use two uniform pieces
[x0, 0] and [0, 1.8] with a node count proportional to their lengths, or snap the nearest
column to 0 and to 1. Then rerun S7/H5.

### B2. Default `-dcz 1` (and `-dc min` + `-dcz 1`) gives a non-conservative scheme, and the documented sample run uses it  (confidence: high; verified: no, the evidence is the branch's own report)
`shakib/shakib.cpp:157` sets `dc_zeroth = 1`, and the sample runs at `shakib.cpp:19-21` do not
override it. The job report (shakib-REPORT.md, "S2") shows that with the zeroth-order term S2
converges to a wrong downstream state (ρ = 2.43 instead of 2.667). Every committed run passes
`-dcz 0`, so the default never matches the published results.

There is a second problem in `qf_shakib.h:1062-1063` @ c3f316645: the zeroth-order operator
term `rv += nu*A0V` is also enabled for `SHK_DC_MIN`, which is [H]'s DC. [H](5) has no
zeroth-order term, and with ν_min = ν_HM the denominator does not contain it either.

Fix: default `-dcz 0`; restrict `zo` to `SHK_DC_LIN`/`SHK_DC_QUAD` (the [S] operators); keep
`-dcz 1` as an explicit option for the Q4 comparison runs.

## Should fix
### S1. A Newton step that does not converge is accepted silently; failures still exit with code 0
`shakib.cpp:96-140` (`SafeNewton::Mult`) sets `failed` only for a non-finite residual. A step
that reaches `max_iter` with a finite residual is accepted: it only gets a `*` on the console,
and nothing in `_hist.txt`.
- For the steady cases this is harmless, because the next pseudo-steps correct it.
- For the transient S6a table ("Newton converged each step") nothing enforces convergence.

In addition, a break on failure (`shakib.cpp:579-583`) prints "Newton failed (non-finite
residual)" even when the cause was the residual-growth guard, and `main` returns 0 unless
`-check` is given.

Fix:
- in transient runs, abort (or count and report) non-converged steps;
- return nonzero after a "stop";
- print the actual reason.

### S2. Pseudo-time guard and C_τ ramp are not logged
The guard (`shakib.cpp:567-590`: retry with C_τ/4 when the steady residual grows by more than
100×, at most 20 retries per run, never reset) and the ramp (`-cfl0`, `-cflg`) are acceptable
for steady runs, because the converged solution does not depend on the path.

But `_hist.txt` (`shakib.cpp:607`) records neither the current C_τ nor the retries. The
residual-history plots (H3_residual_paper.png, H4/H5_residual.png) are compared with [H]
Figs. 7/14/22, so a reader cannot see where the path was altered.

Fix: add `cfl_cur` and a retry flag to the history columns.

Note on "do they hide problems": as coded, the guard cannot change a converged steady answer.
It can only hide an early-transient Newton divergence, and the report states which runs needed
it (S4, H4 V/U, H5).

H5/S7 stop at a relative residual of 8e-6 to 2e-5 (not the 1e-8 target). Their results are
presented as "wall quantities converged", but no check of that claim is committed, for example
the separation point at 500 vs 1000 steps. Add one, or state the claim as unverified.

### S3. The "raw free rows" constraint treatment drops a different conservation equation per variable set when p is prescribed
`integrator.cpp:41-61` (`DepSlots`) maps the dependent slot to the dropped equation:
- prescribed p in V, (ρ,u,T) and (p,u,T) → slot 0, so the mass equation is replaced;
- prescribed p in U (without T) → slot 3, so the energy equation is replaced.

So at the H1 exit the four sets solve different discrete boundary equations. That alone may
explain part of the cross-set spread in `results/H1_table_crows1.txt`, which the report reads
as a variable-set effect.

The report's statement "raw rows give correct consistent fluxes in every set" holds for walls
with u and T prescribed, where the dependent slots coincide in all sets. It does not hold for
p/ρ conditions.

Fix: make the equation-to-condition assignment explicit and independent of the set (e.g. a
p condition always replaces the same equation), or document this caveat next to the H1
table.

### S4. `Constraints::Set` merges masks at equal priority but replaces the prescribed values
At `integrator.cpp:22-37`, with `b.prio == prio` the mask becomes `mask | b.mask`, but `g` is
overwritten by the new values. The bits that came from the earlier condition then take their
values from the other condition's function. Today every merge point uses the same function
(H1 corner `ex`/`ex`, the S2 all-node merge), so it is latent.

Fix: copy only the components of the new mask (`for k: if (mask_new & (1<<k)) g[k] = ...`).

### S5. Duplicated infrastructure across the repro apps
Each app has its own:
- forward-mode dual: `shk_dual` (qf_shakib.h:111) vs `vapor_dual`/`vapor_mdual` (repro-vapor
  `vapor/qf_vapor.h:103,145`) vs `kd_dual` (repro-kdvns `kdvns/qf_kdvns.h:117`);
- monolithic block-ILU preconditioner: `MonolithicPrec` (shakib.cpp:39) vs
  `MonolithicPreconditioner` (repro-vapor `vapor/vapor.cpp:311`);
- Newton subclass that counts and guards: `SafeNewton` vs `CountingNewton` (vapor.cpp:365);
- `MPI_Gatherv` node dump.

Not a blocker for a reproduction branch, but a shared `repro-common/` header (dual numbers,
`HypreParMatrixFromBlocks` + ILU/AMG wrapper, guarded Newton) would remove about 300 lines per
app and keep the fixes in one place (coding principles: one implementation).

### S6. Run scripts assume this worktree's layout; build wiring is incomplete
- `run/common.sh:4` defaults `BUILD=$HERE/../../../repro-shakib-build`, a sibling directory of
  the job's worktree. It is overridable, but it fails silently elsewhere: `mpirun` gets a
  missing executable, and the scripts pipe through `grep`, which hides the error.
  Fix: require `BUILD` or check that `$EXE` exists, and `set -e -o pipefail`.
- PLAN.md:7-11 says the papers are "in this directory" and refers to an untracked `.scratch/`.
  Neither is in the branch (correctly, for the PDFs); reword this.
- There is no GNU `makefile` for shakib (rbvms on the base has one).
- `add_subdirectory(shakib)` is unconditional, although `shakib.cpp` needs MPI/HYPRE. This is
  the same pattern as rbvms, but a serial CMake build will fail here.

## Nits
### N1. Style
56 lines over 80 columns in shakib.cpp, 29 in shakib_qf_test.cpp and 20 in qf_shakib.h (one-line
lambdas, `AddOption` lines). Not astyle-formatted (B-rules loosely apply to app dirs).
### N2. Dead code
- `integrator.cpp:377` `double ba[...]` with `(void) ba`.
- `qf_shakib.h:1076-1082`: a loop that only zeroes `w` under a stale comment, before the real
  computation.
- `SlabConstIntegrator::Failures()` / `fail` is never read (pointwise failures surface only as
  NaN residuals). Report the count or remove it.
### N3. `cs.exact(xx, -1e9, q0)` as "rest state"
At `shakib.cpp:715` this is a magic-time hack. Add a `rest` PrimFun to `Case`.
### N4. Hard-coded viscosity constants in `run/plot_wall.py:21`
`mu0 = 0.0906` is valid only for S5/H4. The corner scripts pass `--no-classical`, so nothing is
wrong today; take the constants from the wall file header (the driver already writes
`rho_inf`, ...).
### N5. Steady residual norm is the plain Euclidean norm of mixed-unit components
At `shakib.cpp:457-463`. PLAN §4.2 asks to also log the Ã0⁻¹-weighted norm used by [S]
Fig. 4.3.4; it is not logged.
### N6. Global retry counter
`retries` (`shakib.cpp:551`) is never reset, so 20 retries spread over a long run stop it.
Reset it after N good steps, or count only consecutive retries.
### N7. Committed results
13 PNGs, ≈ 1.0 MB in total (largest S1_errors.png, 163 KB), each with a `.png.txt` data
companion. That is acceptable, and the data files make the plots regenerable. Consider dropping
the PNGs in favour of the .txt files plus the plot scripts if the repository size matters.

## Names
| current | suggested | reason |
|---|---|---|
| `-crows` / `Constraints::rows` | `-cons-eq` / `kept_equations` (enum RAW_ROWS, ST_R) | "rows" is an implementation detail; the option selects which equations hold at constrained nodes |
| `SlabConstIntegrator` | `ConstSlabIntegrator` | reads as "constant-in-time slab integrator" |
| `shk_eig_split` | `shk_eig_align_degenerate` | it rotates eigenvectors inside degenerate pairs |
| `SafeNewton` | `GuardedNewtonSolver` | says what it does (reports non-finite residuals) |
| `prim5`, `jac2`, `interp` (integrator.cpp) | `prim_and_jacobian`, `jacobian_2d`, `interp_state` | short names in a shared namespace |

## Good
- One pointwise physics header with every coefficient matrix obtained by automatic
  differentiation (none transcribed), so it can be reused by libCEED.
- The cross-set residual-invariance test (`shakib_qf_test.cpp:193`) checks PLAN §2.4
  numerically, which is the key claim of the variable-set-general formulation.
- Thorough unit tests: round trips, AD vs FD, structure (SPD/symmetric/PSD), the τ identity,
  tangents vs FD for all sets × DC types, and constraint S vs FD.
- The report is honest. It documents the non-conservation of the zeroth-order DC term as a
  finding rather than tuning it away, and it lists the deviations (local Δt formula, τ floor,
  degenerate-eigenvector rotation, mesh rebuild).
- Consistent wall fluxes go through the L4 library API instead of app-side post-processing.

## Notes / open questions
- The local Δt uses u_τ = (u² + 1.5c² + c√(16u² + c²))^{1/2} (`qf_shakib.h:974`), whereas PLAN
  §3.3 writes (u² + 2c² + c√(u² + 4c²))^{1/2}. This affects only the pseudo-time path, and the
  report lists it as a deviation; worth a second look at the paper.
- Parallel constraints are built from each rank's own boundary elements
  (`shakib.cpp:247-262`). A rank whose element touches a constrained boundary node only at a
  vertex would treat that node as unconstrained (no φ, S = I) in its element integrals. With
  the structured meshes used here this cannot happen; general meshes would need a
  `Synchronize` of the constraint table. Low confidence that it matters.
- The τ tangent ignores the derivative of the degenerate-pair rotation (documented,
  `qf_shakib.h:573`), so "exact tangent" is exact only for the inviscid τ.
- Not verified: `ctest -R shakib` 3/3 and the 137 checks (no build done).
