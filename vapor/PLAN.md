# vapor: reproduction plan (thermal Navier–Stokes–Korteweg, entropy-stable)

Paper: Liu, Landis, Gomez, Hughes, *Liquid–vapor phase transition: thermomechanical theory,
entropy stable numerical formulation, and boiling simulations*, CMAME 297 (2015) 476–553
(`vapor.pdf`). Equation numbers refer to this paper.

Goal: reproduce **as close as reasonable**. Only the Krylov solver, preconditioner and parallel
layout may differ. Shared infrastructure, solver policy and risks are in
`../reproductions-overview.md`.

Unlike `cahnHilliard` and `kdvns`, the time integrator is **not** generalized-α. It is the
paper's own entropy-stable midpoint-type scheme (§4), run under MFEM's `ImplicitMidpointSolver`
(§4b). Fixed Δt; no adaptivity.

---

## 1. Unknowns: entropy variables plus density (125)
```
Y1 = ρ
Y2..Y4 = u/θ
Y5 = −1/θ
Y6 = V      (auxiliary variable = functional entropy variable conjugate to ρ)
```
All six use the same C¹ quadratic NURBS space (Remark 16). Recovered quantities:
u = −Y_{2..4}/Y5 and θ = −1/Y5.
In 3D there are 6 fields, in 2D there are 5.

## 2. Dimensionless constitutive relations (91–103), b = 1, θ_ref = θ_c
```
p     = 8θρ/(27(1−ρ)) − ρ²
τ     = (1/Re)(∇u + ∇uᵀ − (2/3)∇·u I)
ς     = (1/We)((ρΔρ + ½|∇ρ|²) I − ∇ρ⊗∇ρ)
q     = −κ∇θ
Π     = (1/We) ρ (∇·u) ∇ρ                     (interstitial working)
H     = (8/27) ρ [ log(ρ/(1−ρ)) − log(θ)/(γ−1) ]       (mathematical entropy, = −ρs)
Ψloc  = −ρ + (8/27)θ log(ρ/(1−ρ)) − (8/(27(γ−1))) θ log θ + (8/(27(γ−1))) θ
ν_loc = −2ρ + 8θ/(27(1−ρ)) + (8/27)θ log(ρ/(1−ρ)) − (8/(27(γ−1))) θ log θ + (8/(27(γ−1))) θ
ρE    = ρΨloc − θH + ½ρ|u|² + (1/(2We))|∇ρ|²        (142)
```
Parameters: Re, We, γ = 1.333, κ. In the boiling runs μ̄ = C_μ ρ and κ = C_κ ρ.

## 3. Weak form, semi-discrete (138–141)
For all test functions (w1, w, w5, w6):
```
(w1, ρ_t) − (∇w1, ρu) = 0

(w, (ρu)_t) − (∇w, ρu⊗u)
  − (∇·w, ρVθ + ½ρ|u|² + (1/We) ρθ ∇·(∇ρ/θ))
  − (w, (Vθ + ½|u|² + (1/We) θ ∇·(∇ρ/θ)) ∇ρ)
  − (w, H∇θ) + (∇w, τ) + (∇w, ς) = (w, ρb)

(w5, (ρE)_t) − (∇w5, (ρVθ − θH + (1/(2We))|∇ρ|² + ρ|u|² + (1/We) ρθ ∇·(∇ρ/θ)) u)
  + (∇w5, τu) + (∇w5, ςu) − (∇w5, q) − (∇w5, Π) = (w5, ρb·u) + (w5, ρr)

(w6, V) = (w6, (ν_loc − ½|u|²)/θ) + (∇w6, ∇ρ/(We θ))
```
Here ∇·(∇ρ/θ) = Δρ/θ − ∇ρ·∇θ/θ². This needs the Hessian of ρ, and ς needs Δρ, so C¹ is still required
for ρ. The **test functions** only need first derivatives.

## 4. Fully discrete scheme (152–164): the part that must be copied exactly
Not a standard ODE method. With Y_{n+½} := ½(Y_n + Y_{n+1}):
- Midpoint quantities come from the **midpoint of the Y-variables**, not from averaged primitives:
  ρ_{n+½} = Y1_{n+½}, u_{n+½} = −Y_{2..4,n+½}/Y5_{n+½}, θ_{n+½} = −1/Y5_{n+½}.
  τ, ς, q, Π and H at n+½ are built from these (160–164).
- Every flux and volume term in (152–154) is evaluated at n+½, as in the semi-discrete form.
- The time derivatives become jumps divided by Δt:
  - mass: [[ρ]] = ρ_{n+1} − ρ_n
  - momentum: [[ρu]] = ρ_{n+1}u_{n+1} − ρ_n u_n (primitive variables at n and n+1)
  - energy (146), split into four parts:
    ```
    [ρΨloc] = ρΨloc(ρ_{n+½}, θ_{n+1}) − ρΨloc(ρ_{n+½}, θ_n)
            + ρΨloc(ρ_{n+1}, θ_{n+½}) − ρΨloc(ρ_n, θ_{n+½})
    [θH]    = θ_{n+½} (H(ρ_{n+1},θ_{n+1}) − H(ρ_n,θ_n))
            + ½[[θ]] (H(ρ_{n+½},θ_{n+1}) + H(ρ_{n+½},θ_n))
            − ([[θ]]³/12) ∂²H/∂θ²(ρ_{n+½}, θ_{n+1})
    [½ρ|u|²]          = ½(ρ_{n+1}|u_{n+1}|² − ρ_n|u_n|²)
    [|∇ρ|²/(2We)]     = (|∇ρ_{n+1}|² − |∇ρ_n|²)/(2We)
    [ρE] = [ρΨloc] − [θH] + [½ρ|u|²] + [|∇ρ|²/(2We)]
    ```
    *Checked against the rendered PDF (p. 506).*
- Auxiliary equation (155), read from the rendered PDF:
  ```
  (w6, V_{n+½}) − (w6, (1/θ_{n+½}) [ ½(ν_loc(ρ_n,θ_{n+½}) + ν_loc(ρ_{n+1},θ_{n+½}))
                                      − ([[ρ]]²/12) ∂²ν_loc/∂ρ²(ρ_n, θ_{n+½}) ])
    + (w6, u_n·u_{n+1} / (2θ_{n+½})) − (∇w6, ∇ρ_{n+½}/(We θ_{n+½})) = 0
  ```
  Notes: the kinetic term is u_n·u_{n+1}, not |u_{n+½}|². The argument ρ_n of ∂²ν_loc/∂ρ² is
  intentional: it is the Taylor point of the quadrature rule. With f = ρΨloc(·, θ) and Δ = [[ρ]],
  f(ρ_{n+1}) − f(ρ_n) = Δ·[½(f′(ρ_n) + f′(ρ_{n+1})) − Δ²/12·f‴(ρ_n)] − Δ⁴/24·f⁗(ξ).
  For van der Waals, f⁗ = (8θ/27)(2/ρ³ + 2/(1−ρ)³) > 0, so the remainder is ≤ 0 and has a
  definite (dissipative) sign.
  **Checked numerically** (scratch script, 2·10⁵ random samples with ρ ∈ (0.02, 0.98) and
  θ ∈ (0.6, 1.2)): the maximum remainder is +1e-16, i.e. round-off. ν_loc and ∂²ν_loc/∂ρ² also
  match finite differences of ρΨloc.
- The cubic term in (149) (for H in θ) is a different kind of term. The paper calls it a
  "third-order perturbation" whose role is explained in **Lemma 6**: it is what makes the entropy
  inequality (Theorem 6) close. It is *not* a correction toward the exact jump of θH. At fixed ρ,
  the first two terms of (149) already equal θ_{n+1}H_{n+1} − θ_nH_n exactly, and the cubic term
  adds an O(Δt³) deviation. Checked numerically: the deviation shrinks by a factor of 8 when Δθ is
  halved. Do not "fix" it.
- **Conservation:** mass and momentum are exactly conservative (true jumps [[ρ]] and [[ρu]],
  flux form). **Total energy is not.** By Lemma 7, [ρE] equals the true jump of ρE plus O(Δt³)
  per step, so energy drifts at O(Δt²) over a fixed time. Entropy is the quantity with a discrete
  guarantee (Theorem 6): H(n+1) − H(n) = −(physical dissipation) − (numerical dissipation).
- V appears **only at n+½**, so the unknown solved for each step is (Y1..Y5)_{n+1} together with
  V_{n+½}. No time-level value of V is needed.
- The result is second order and unconditionally entropy-dissipative (Theorems 6–7). It is
  *not* proven uniquely solvable (Remark 22).
- **Fixed Δt** in all of the paper's runs. There is no adaptivity.

Why not a generic ODE/DAE integrator (midpoint, generalized-α, BDF) on the semi-discrete form?
It would be consistent and second order, but **not** entropy-stable. In the semi-discrete form,
(ρu)_t and (ρE)_t are nonlinear in Y and in ∇ρ, so a generic method discretizes them through the
chain rule at one stage point. Testing with the entropy variables then leaves an O(Δt³)
remainder in the entropy balance, and its sign is undetermined because the van der Waals
potential is non-convex. The scheme instead uses true jumps for mass and momentum and specially
designed jumps for energy (146) and for the V equation (155). Their remainders are either of
definite sign (the ρ rule) or cancel in the entropy proof (the θ rule, Lemma 6).

## 4b. MFEM implementation of the vapor time scheme (checked against the fork's code)

**Classes**, all existing:
`TimeDepNonlinearForm` (or `BlockTimeDepNonlinearForm`) + `Evolution` (or `BlockEvolution`)
+ `ImplicitMidpointSolver` (`ODESolver::Select(32)`). Newton + FGMRES are wired exactly as in
`rbvms-ls`. Only the integrators are new.

**Call chain, as verified in the source:**
1. `ImplicitMidpointSolver::Step(x, t, Δt)` (`linalg/ode.cpp:712`): `f->SetTime(t + Δt/2)`,
   then `f->ImplicitSolve(Δt/2, x, k)`, then `x += Δt·k` (SLOPE mode, which is the default).
2. `Evolution::ImplicitSolve(dt, u0, dudt)` (`fem/nonlinearform.cpp:3336`):
   `form->SetTimeAndStep(t, dt)` with dt = Δt/2, then `form->SetInitialSolution(u0)` with u0 = Y_n,
   then sets dudt = 0 and runs Newton.
   → Newton's initial guess is k = 0, i.e. Y_{n+1} = Y_n. The paper gives no predictor;
   see overview **D1** for possible improvements (revisit later).
3. `TimeDepNonlinearForm::Mult(k)` (`fem/nonlinearform.cpp:1817`): x = x0 + dt·k, then
   `AssembleElementVector(fe, T, elfun = x|_e, elrate = k|_e, ...)`.
   → elfun = Y_{n+½} and elrate = (Y_{n+1} − Y_n)/Δt.
4. `TimeDepNonlinearForm::GetGradient(k)` (`fem/nonlinearform.cpp:2050`): same x = x0 + dt·k,
   then `AssembleElementGrad(fe, T, elfun, elrate, elmat)`. elmat is added **unscaled**, so the
   integrator must return the full d/dk = ∂R/∂rate + dt·∂R/∂state. This is the `rbvms-ls`
   convention: its Jacobian multiplies state-derivative blocks by `dt` (e.g. `mat_wp *= dt`).
5. The integrator's `dt` member (`TimeDepNonlinearFormIntegrator::SetTimeStep`) is the
   **same Δt/2**, so inside the integrator:
   ```
   Y_half = elfun
   Y_n    = elfun − dt*elrate
   Y_np1  = elfun + dt*elrate
   Δt     = 2*dt
   ```
   Each term of (152–155) then follows from shape functions applied to these three element
   vectors. Use gradients for ∇ρ, ∇u and ∇θ, and `CalcPhysHessian`/`CalcPhysLaplacian` for Δρ and
   ∇(∇·(∇ρ/θ)).

**Equivalence with generalized-α at ρ∞ = 1.** `GeneralizedAlphaSolver(1.0)`, i.e.
`Select(50)`, gives α_m = α_f = γ = ½. Then y = x and dt_eff = Δt/2 in
`GeneralizedAlphaSolver::Step`, which is algebraically the same call. The same integrators would
also work under ID 50, but use 32 to avoid generalized-α's state bookkeeping.

**Usage rules and pitfalls:**
- The integrators are only valid with ODE type 32 (or 50). With any other solver, Y_n and Y_{n+1}
  reconstruct wrongly and nothing fails visibly. Pass a flag or assert on the solver type in the
  driver.
- V block: after each `Step`, overwrite the V block of x with V_{n+½} (= x_old + (Δt/2)k).
  Otherwise x holds 2V_{n+½} − V_n, which is useless for output and a poor Newton starting point
  for the next step (Newton starts from the state Y_n). The residual never uses V_n, so this does
  not change the solution.
- Time-dependent sources (the manufactured forcing in B1, r, b) are evaluated at t_{n+½},
  because `SetTime(t + Δt/2)` is called. This matches (153–154), where all sources sit at n+½.
- Dirichlet data (Y5 = −1/θ_h,c on walls, Y_{2..4}·n = 0): essential dofs of k are held at 0
  (initial guess 0 with residual rows zeroed), so Y stays at its initial value on Γ_D. The
  initial condition must already satisfy the Dirichlet data. This is fine for the paper's
  time-independent BCs, the same as in `rbvms-ls`.
- `Evolution::Mult` is a stub that returns 0. That is fine for midpoint, which never calls it,
  and also fine for ID 50, where it multiplies a zero coefficient.
- ODE ids: 45 for kdvns and Cahn–Hilliard (generalized-α, ρ∞ = 0.5, as `rbvms-ls/run.sh` already
  uses), 32 for vapor. (Aside: the `rbvms-ls` default of 35 is not in `ODESolver::Select`; the
  run scripts override it with `-s 45`.)

## 5. Boundary conditions used in Section 5
The method sections assume periodic BCs. The applications use:
- **Slip walls**: u·n = 0, which means Y_{2..4}·n = 0. On axis-aligned boxes this is a per-component
  Dirichlet condition.
- **90° contact angle**: ∇ρ·n = 0. This should be natural through the (∇w6, ∇ρ/(Weθ)) term.
  Check the boundary terms that integration by parts drops in (127)–(128) once the domain is no
  longer periodic.
- **Temperature**: Y5 = −1/θ_h on the bottom wall (θ_h = 0.950) and −1/θ_c on the top
  (θ_c = 0.775), plus perturbations δY5(x); adiabatic side walls.
- Gravity b = (0, −0.025) in 2D and (0, 0, −0.025) in 3D.

## 6. Test cases

| # | Case | Domain / mesh | Parameters | Checks |
|---|---|---|---|---|
| B1 | Manufactured, 1D (4.1) | (0,1), Δx = 1e-3, p = 2 and 3, periodic | Re = We = κ = 1, γ = 1.333; ρ = .5+.1 sin(πt)cos(2πx), u = sin(πt)cos(2πx), θ = .85+.1 sin(πt)sin(4πx) | O(Δt²) in Table 1 (L² error for p=2, H¹ error for p=3) |
| B2 | Two bubbles merging, 1D (4.2) | 104 quadratic basis functions | Re = 400, We = 1.6e5, κ = 1, θ0 = .95; C = .39, .61, R = .1 | Entropy decreasing; Δt sweep; T = 10 |
| B3 | Evaporation and condensation (5.1) | 512², quadratic | Re = 1.451e3, We = 5.263e5, κ = 1.378e-3, Δt = 1e-3, T = 200 | Interface width vs. θ (Fig. 13) |
| B4 | Bubble in a temperature gradient, 2D (5.2.1) | 1024² | Re = 1.738e4, We = 3.277e6, κ = 3.453e-3, Δt = 5e-4, T = 500 | Bubble migrates |
| B5 | Bubble in a temperature gradient, 3D (5.2.2) | 128×128×256 | Re = 3.570e3, We = 1.383e5, κ = 1.681e-2, Δt = 1e-3, T = 200 | |
| B6 | Boiling mesh sensitivity, 2D (5.3.1) | (0,1)×(0,.5), 800×400 up to 4096×2048 | We = 2.103e6, C_μ = 2.298e-4, C_κ = 3.448e-5, Δt = 1e-4, T = 35 | Solution independent of mesh |
| B7 | Nucleate boiling, 2D (5.3.2) | 2048×1024 | We = 8.401e6, C_μ = 1.150e-4, C_κ = 1.725e-5, Δt = 5e-4, T = 100 | |
| B8 | Film boiling, 2D (5.3.3) | 2048×1024 | as B7 but C_μ = 4.600e-4 | |
| B9 | Boiling, 3D (5.3.4) | 600×300×150 | We = 6.533e5, C_μ = 1.289e-4, C_κ = 7.732e-5, Δt = 2e-3, T = 20 | |

Initial conditions and perturbations δY5 for B3–B9 are in the paper sections listed, as tanh
profiles. Copy them from there when each case is set up.

## 7. Code layout (this directory)

**One physics implementation (G1, decided 2026-12-22; overview §8).** The physics lives only in pointwise functions in `qf_vapor.h`, which follow the rules of overview §8 G1. They are GPU-compilable C (no MFEM classes, no allocation), take point values, physical gradients, rate, t, dt and geometry data, and return the coefficients of the test functions plus the pointwise tangent. `integrator.cpp` only maps shape functions, calls these functions and tests; it holds no physics. The libCEED QFunction of the GPU job calls the same header. Add a unit test of the tangent against finite differences at a point. `thermo.hpp` becomes part of this layer and must follow the same style rules. The Y_n/Y_{n+½}/Y_{n+1} reconstruction (§4b) and the quadrature rule in ρ are pointwise as well, so they belong here too.

`CMakeLists.txt`, `vapor.cpp` (driver; asserts ODE type 32), `integrator.hpp/.cpp` (one
integrator implementing (152)–(155) through the Y_n / Y_{n+½} / Y_{n+1} reconstruction in §4b,
with residual and Jacobian), `thermo.hpp` (pointwise van der Waals functions: p, Ψloc, ν_loc,
∂²ν_loc/∂ρ², H, ∂²H/∂θ²), `monitor.hpp/.cpp` (entropy ∫H, mass, momentum, energy drift,
min/max of ρ and θ), and run scripts B1–B9.

`thermo.hpp` should be unit-tested against finite differences first (see
`/tmp/claude-1002/s/674319685274/scratchpad/quadcheck.py` for the checks already done in Python).

## 8. Order of work
After the shared C¹ infrastructure is in place (overview):
1. `thermo.hpp` and its unit tests; the ρ quadrature rule's remainder ≤ 0.
2. The (152)–(155) integrator in 1D with a finite-difference Jacobian check.
3. B1: temporal order 2 (Table 1).
4. B2: entropy decreases for all Δt; energy drift O(Δt²).
5. B3, B4 in 2D; then the wall BCs (§5) and B6–B8.
6. B5, B9 in 3D (stretch).
