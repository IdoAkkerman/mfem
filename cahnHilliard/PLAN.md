# cahnHilliard: reproduction plan

Paper: Gómez, Calo, Bazilevs, Hughes, *Isogeometric analysis of the Cahn–Hilliard phase-field
model*, CMAME 197 (2008) 4333–4352 (`cahnHil.pdf`). Equation, figure and section numbers refer to
this paper.

Goal: reproduce the paper **as close as reasonable**. The equation, weak form, discretization,
time integrator, adaptive time step, parameters and test cases are copied as they are. Only the
Krylov solver, preconditioner and parallel layout may differ.
Shared infrastructure, solver policy and risks are in `../reproductions-overview.md`.

---

## 1. Model

**Dimensional (1), (2), (3):** c_t = ∇·(M_c ∇(μ_c − λΔc)), with M_c = D c(1−c) (degenerate
mobility) and
`μ_c = (1/(2θ)) log(c/(1−c)) + 1 − 2c`, θ = T_c/T.

**Dimensionless (9)–(12)**, used for all computations: x* = x/L0, t* = t/T0, T0 = L0⁴/(Dλ).
```
c_t = ∇·( M_c ∇(μ_c* − Δc) )
M_c  = c(1−c)
μ_c* = μ_c L0²/λ = 3α μ_c = 3α [ (1/(2θ)) log(c/(1−c)) + 1 − 2c ]
α    = L0²/(3λ)        sharpness; interface thickness ∝ α^{-1/2}
θ    = 3/2             all cases
```
Checked against the rendered PDF (p. 4335).

**Free energy (11)**, the Lyapunov functional:
```
E* = ∫ c log c + (1−c) log(1−c) + 2θ c(1−c) + (θ/(3α)) |∇c|² dx
```
Consistency check: δE*/δc = (2θ/(3α))(μ_c* − Δc), so (10) is a gradient flow of (11) and
dE*/dt = −(2θ/(3α)) ∫ M_c |∇(μ_c* − Δc)|² ≤ 0.
Code μ_c* and E* exactly as above. A wrong factor breaks this decay without any solver bug.

**BCs:** periodic in all directions, on Ω = (0,1)^d (Section 4).

## 2. Spatial discretization (Sections 3.1–3.2)

- **Primal weak form (14), H²:** find c ∈ V such that for all w ∈ V:
  ```
  (w, c_t) + (∇w, M_c ∇μ_c* + ∇M_c Δc) + (Δw, M_c Δc) = 0
  ```
  with ∇M_c = (1−2c)∇c and ∇μ_c* = (dμ_c*/dc)∇c, where dμ_c*/dc = 3α[1/(2θ c(1−c)) − 2].
  Only Δw and Δc are needed, not the full Hessian. Use `CalcPhysLaplacian`.
- **Space:** quadratic B-splines, C¹ at knots, **periodic** (Fig. 1 shows periodic C¹ quadratic
  basis functions). Uniform meshes. Also quartic C³ for Fig. 7 and 9.
- Pure Galerkin, no stabilization.
- **Quadrature (Remark 6, Section 4.1.1):** Gauss; 3 and 4 points per direction gave
  indistinguishable statistics. Use 3 (p = 2) and check against 4.

## 3. Time integration (Section 3.3)

- **Generalized-α** (20)–(23), ρ∞ = 0.5:
  α_m = ½(3−ρ∞)/(1+ρ∞), α_f = 1/(1+ρ∞), γ = ½ + α_m − α_f.
  α_m = α_f = γ = 1 gives backward Euler.
- **Predictor (24):** C_{n+1,(0)} = C_n and Ċ_{n+1,(0)} = ((γ−1)/γ) Ċ_n.
- **Corrector (25)–(27):** Newton on ΔĊ_{n+1} with consistent tangent (28),
  K = α_m ∂R/∂Ċ + α_f γ Δt ∂R/∂C.
- **Newton stopping:** residual reduced to 1e-4 of its initial value (2–4 iterations).
- **Paper's linear solver:** GMRES to 1e-4 with a diagonal preconditioner (30–40 iterations).
  We may change this.
- **Adaptive Δt, Algorithm 1 (Section 3.3.2):**
  1. C^{BE}_{n+1} ← backward Euler step with Δt_n
  2. C^{α}_{n+1} ← generalized-α (ρ∞ = 0.5) step with Δt_n
  3. e = ‖C^{BE}_{n+1} − C^{α}_{n+1}‖ / ‖C^{α}_{n+1}‖ (norm of the control-variable vector)
  4. if e > tol: Δt_n ← F(e, Δt_n) and go back to 1; otherwise accept and set Δt_{n+1} = F(e, Δt_n)
  5. F(e, Δt) = ρ_s (tol/e)^{1/2} Δt, with **ρ_s = 0.9 and tol = 1e-3** (defaults from [57])
  - Two nonlinear solves per step. Fewer than 10% of steps are rejected. Runs go to t ≈ 10¹⁰⁰
    (steady state).
  - Remark 1 (Section 4.1.1): tol = 1e-3 vs. smaller values gave the same statistics.
  - Remark 5: the predicted Δt is nearly mesh-independent (Fig. 16, two meshes).

**MFEM mapping:** `TimeDepNonlinearForm` + `Evolution` + `GeneralizedAlphaSolver`
(`ODESolver::Select(45)` for ρ∞ = 0.5). The backward-Euler companion step is the
`GeneralizedAlphaSolver` with α_m = α_f = γ = 1. That is not in `Select`, so construct it
directly, or use `BackwardEulerSolver` (`Select(21)`) on the same `Evolution`. Both steps start
from copies of (C_n, Ċ_n). Keep only the α result and its Ċ state; on rejection, restore the
copies.
- Newton start point: MFEM's `Evolution::ImplicitSolve` starts Newton from k = 0, not from the
  paper's predictor (24), k = ((γ−1)/γ)Ċ_n. Accepted for now; see overview **D1** (revisit later).
- Ċ_0: `GeneralizedAlphaSolver` starts from `f->Mult(x)` (ode.cpp:1043), but `Evolution::Mult` is a stub returning 0, so Ċ_0 is effectively 0. **Decided:**
  use the consistent start: `evo.SetConsistentStart(true)` (library item L1), so Ċ_0 solves
  R(C_0, Ċ_0) = 0, i.e. a mass-matrix solve. See overview **D2**.

## 4. Initial conditions (30) and randomness

- c0 = c̄ + r, with r uniform in [−L, L] and L = 0.05 by default (Remark 8).
- Perturb **control variables** on the **coarsest** mesh and transfer to finer meshes by knot
  insertion (exact, because the spaces are nested). Never re-randomize per mesh, or the energies
  are not comparable. The transfer is library item **L2b** (periodic knot insertion; see
  overview §6).
- Remark 8: L = 5e-4 gives the same dynamics with different statistics. L = 5e-5 gives **no phase
  separation**. This is a useful sanity check.
- Use a statistically sound PRNG with a fixed seed, recorded in the output.

## 5. Outputs

- Statistical moments M_k = ∫ (c − c̄)^k dΩ for k = 2, 3, 4, 5, 10.
- Ginzburg–Landau free energy E*(t) from (11). It is undefined if c leaves (0,1): log the time
  and position when that happens. The 32² mesh does this in CH1, which is the expected behaviour
  (Remark 2).
- Δt(t) on a log–log plot (Fig. 16, 20).
- Snapshots, cutlines through knots (Fig. 8, 9), and the steady-state topology.

## 6. Test cases

All periodic, θ = 3/2, quadratic C¹ unless stated otherwise.

| # | Section / figures | d | α | c̄ | Mesh | Reproduce |
|---|---|---|---|---|---|---|
| CH1 | 4.1.1(a), Fig. 2–9, 16 | 2 | 3000 | 0.63 | 32², 64², 128² (+ 64² quartic C³) | M2, M3, M10 and E converge from 64²; 32² leaves [0,1]; steady state is a **circle**; layers within 4 (C¹) or 4–5 (C³) elements |
| CH2 | 4.1.1(b), Fig. 10–15 | 2 | 6000 | 0.63 | 64², 128², 256² | 128² ≈ 256²; separation faster than CH1 |
| CH3 | 4.1.2, Fig. 17–21 | 2 | 3000 | 0.50 | 128² | M2–M5 and E; steady state is a **strip**; smoother E and Δt (no nucleation) |
| CH4 | 4.1.4, Fig. 22 | 2 | λ = s h², s = 1 | 0.63 | 32², 64², 128² | Mesh-independent scaling vs. fixed λ = s h₁₂₈²; topology invariant |
| CH5 | 4.1.4, Fig. 23 | 2 | λ = s h², s = 2.5 | 0.50 | 32², 64², 128² | as CH4 |
| CH6 | 4.2.1, Fig. 24–27 | 3 | 200 | 0.63 | 128³ | M2, M3, M4, E; interconnected pattern then a steady **cylinder**; no nucleation |
| CH7 | 4.2.2, Fig. 28–31 | 3 | 600 | 0.75 | 128³ | M2, M3, M4, E; nucleation; steady **cylinder** |
| CH8 | Remark 9 | 2 | as CH1 | 0.63 | Ω = (0,2)² | statistics similar to CH1 |

**CH4 and CH5, the mesh-independent model (32):** λ = s h². With L0 = 1 this gives α = 1/(3 s h²),
where h is the uniform element size (1/N). The reference ("fixed") runs use λ = s h₁₂₈² on every
mesh, i.e. α = 128²/(3s): 5461 for s = 1 and 2185 for s = 2.5. The initial condition is generated
on 32² and transferred. The paper's finding: with s fixed and λ ∝ h², the steady topology is the
same on all meshes; with λ fixed, it is not. s must grow as c̄ approaches 0.5.

**Section 4.1.3, isoperimetric check (2D):** on the periodic unit square, a circle is optimal for
c̄ ≤ 1/π or c̄ ≥ 1 − 1/π, and a strip otherwise. CH computes a circle at c̄ = 0.63 even though
1 − 1/π ≈ 0.682, so the isoperimetric answer would be a strip. The paper attributes this to θ = 3/2
not being large enough (binodal points away from the pure phases). Reproduce the circle; do not
"correct" it.

## 7. Code layout (this directory)

**One physics implementation (G1, decided 2026-12-22; overview §8).** The physics lives only in pointwise functions in `qf_cahn_hilliard.h`, which follow the rules of overview §8 G1. They are GPU-compilable C (no MFEM classes, no allocation), take point values, physical gradients and Hessians/Laplacians of c, rate, t, dt and geometry data, and return the coefficients of the test functions plus the pointwise tangent. `integrator.cpp` only maps shape functions, calls these functions and tests; it holds no physics. The libCEED QFunction of the GPU job calls the same header. Add a unit test of the tangent against finite differences at a point. Inputs: c, ∇c, Δc (or Hess c) and ċ. Outputs: the coefficients of v, ∇v and Δv in (14). The random initial condition and the adaptive Δt are driver code, not physics.

Follow the `rbvms-ls` layout:
- `CMakeLists.txt`
- `cahn-hilliard.cpp`: driver with options for α or s, c̄, seed, L, mesh refinement, order,
  tol and ρ_s
- `integrator.hpp/.cpp`: one `TimeDepNonlinearFormIntegrator` for (14), with residual and
  consistent Jacobian
- `monitor.hpp/.cpp`: moments, energy, Δt log
- run scripts, one per case CH1–CH8

Generic pieces (periodic C¹ NURBS, the adaptive generalized-α driver) are shared with `kdvns/`.
See the overview for where they live.

## 8. Order of work

1. Periodic C¹ spline space (overview, R1) and an H² check: a manufactured biharmonic problem
   with the expected rates.
2. The (14) integrator with a finite-difference check of the Jacobian.
3. Generalized-α at fixed Δt with a tiny CH problem; energy decays.
4. Algorithm 1 adaptive Δt.
5. CH1 (32², 64²), then CH3, CH2, CH4 and CH5, CH8.
6. CH6 and CH7 in 3D, which needs a scalable preconditioner (BoomerAMG on the Jacobian is a
   first try).
