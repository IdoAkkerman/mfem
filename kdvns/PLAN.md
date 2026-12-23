# kdvns: reproduction plan (isothermal Navier–Stokes–Korteweg)

Paper: Gomez, Hughes, Nogueira, Calo, *Isogeometric analysis of the isothermal Navier–Stokes–
Korteweg equations*, CMAME 199 (2010) 1828–1840 (`kdvns.pdf`). Equation numbers refer to this
paper. Ref. [35] is the Cahn–Hilliard paper (see `../cahnHilliard/`), which supplies the time
integrator and the adaptive time step.

Goal: reproduce **as close as reasonable**. Only the Krylov solver, preconditioner and parallel
layout may differ. Shared infrastructure, solver policy and risks are in
`../reproductions-overview.md`.

(`kdvns/cahnHil.pdf` is an identical copy of `../cahnHilliard/cahnHil.pdf`.)

---

## 1. Unknowns and space
U = {ρ, u} (primitive variables), both in the same quadratic C¹ periodic NURBS/B-spline space
X^h ⊂ H². Test functions are W = {q, w} ∈ X^h. Pure Galerkin.

## 2. Dimensionless strong form (34)
Length L0, mass b·L0³, time L0/√(ab), temperature θ_c; Stokes hypothesis (33):
```
ρ_t + ∇·(ρu) = 0
(ρu)_t + ∇·(ρu⊗u + pI) − (1/Re) ∇·τ − Ca² ρ ∇(Δρ) = 0
p   = 8θρ / (27(1−ρ)) − ρ²
τ   = ∇u + ∇uᵀ − (2/3)(∇·u) I
Re  = L0 b √(ab) / μ ,   Ca = √(λ/a) / L0
```
θ = 0.85 is constant in all runs, and ρ ∈ (0,1).

## 3. Weak form (19), dimensionless
Find U ∈ X^h such that, for all W ∈ X^h:
```
  (q, ρ_t) + (w, u ρ_t) + (w, ρ u_t)
− (∇q, ρu) − (∇w, ρ u⊗u) − (∇·w, p) + (1/Re)(∇w, τ)
− Ca² [ (∇(∇·w), ρ∇ρ) + (∇·w, |∇ρ|²) + (∇(∇ρ·w), ∇ρ) ] = 0
```
- The time derivative of ρu is expanded with the product rule, so the residual is R(U̇, U).
- The capillarity terms need ∇(∇·w) (the Hessian of the **velocity test function**) and
  ∇(∇ρ·w) (the Hessian of ρ). Both fields must be C¹. Use `CalcPhysHessian`.
- Checked: integrating −(w, Ca² ρ∇Δρ) by parts gives exactly the bracket above.

**Free energy (36)**, the stability monitor (must not increase):
`E = ∫ W(ρ) + Ca²/2 |∇ρ|² + ½ρ|u|² dx`, with `W(ρ) = (8/27) θ ρ log(ρ/(1−ρ)) − ρ²` (37).

## 4. Time integration (Section 3.3): identical to ../cahnHilliard
- Generalized-α on V = {ρ, u}, ρ∞ = 0.5 (24)–(27); predictor (28); Newton corrector (29)–(31);
  tangent (32).
- **Newton stopping:** reduce the continuity and momentum residuals *separately* to 1e-3 (or
  1e-4) of their initial values. 2–4 iterations.
- **Paper's linear solver:** GMRES to 1e-3 with a diagonal preconditioner (30–40 iterations).
  We may change this.
- **Adaptive Δt:** Algorithm 1 of [35], exactly as in `../cahnHilliard/PLAN.md` §3, with
  e computed on the full vector {ρ, u}.
- **MFEM:** `TimeDepNonlinearForm` (or the block version) + `Evolution` + `GeneralizedAlphaSolver`
  (`Select(45)`), reusing the adaptive driver from `cahnHilliard`. **Consistent start** (`SetConsistentStart(true)`, L1):
  U̇_0 solves R(U_0, U̇_0) = 0, a ρ-weighted mass solve (needs ρ > 0). See overview **D2**.
  Newton starts from k = 0 instead of predictor (28); see overview **D1** (revisit later).

## 5. Interface scaling (Section 4.2): mesh invariance
```
Ca = h / L0                  (38)
Re = α / Ca,  α = 2          (39, 41)
h  = ½ max_i √A_i            (42)  (Fig. 3 comparison only)
h  = max_i V_i^{1/d}         (43)  (all examples)
L0 = 1
```
This is the NSK counterpart of `cahnHilliard` CH4/CH5 (λ = s h²).

## 6. Test cases (periodic unit square or cube, θ = 0.85, quadratic C¹, zero initial u)

| # | Section | Mesh | Initial ρ | Reproduce |
|---|---|---|---|---|
| K0 | 4.2, Fig. 3–5 | 64², 128², 256² | *not given; design a comparable IC* | Cutlines at y = 0.5 for fixed vs. scaled Ca and Re |
| K1 | 5.1, Fig. 6–9 | 256² | (44): ρ0 = −0.15 + 0.25 Σ tanh((d_i−R_i)/(2Ca)); C = (.75,.5), (.25,.5), (.40,.75); R = .10, .15, .08 | Small bubbles vanish; E decreasing; Δt drops at the vanishing events; p_in ≈ 1.85455e-2, p_out ≈ 1.78861e-2 |
| K2 | 5.2, Fig. 10–13 | 256² | (45): ρ0 = 0.10 + 0.25 Σ tanh(...); C = (.40,.5), (.78,.5); R = .25, .10 | p_in ≈ 1.85825e-2, p_out ≈ 1.81005e-2 |
| K1+K2 | Remark, (46)–(47) | | Circle fit to the ρ = 0.353 contour | Δp₁R₁ = Δp₂R₂ (Δp₁ ≈ 6.594e-4, Δp₂ ≈ 4.820e-4, R₁ ≈ 0.19835, R₂ ≈ 0.27140), relative error ≈ 1.7e-4 |
| K3 | 5.3, Fig. 14–17 | 128³ | (48), C = (.75,.5,.25), (.30,.5,.5), (.40,.75,.70); R = .10, .20, .08 | Qualitative; E decreasing; Δt drops |
| K4 | 5.4, Fig. 18–21 | 128³ | (49), C = (.40,.5,.6), (.75,.5,.5); R = .25, .10 | Qualitative; E decreasing |

## 7. Code layout (this directory)

**One physics implementation (G1, decided 2026-12-22; overview §8).** The physics lives only in pointwise functions in `qf_kdvns.h`, which follow the rules of overview §8 G1. They are GPU-compilable C (no MFEM classes, no allocation), take point values, physical gradients and Hessians of ρ (Korteweg term), rate, t, dt and geometry data, and return the coefficients of the test functions plus the pointwise tangent. `integrator.cpp` only maps shape functions, calls these functions and tests; it holds no physics. The libCEED QFunction of the GPU job calls the same header. Add a unit test of the tangent against finite differences at a point. The weak form (19) needs Hess ρ and the coefficients of Hess v or Δv.

`CMakeLists.txt`, `kdvns.cpp` (driver), `integrator.hpp/.cpp` (weak form (19) with residual and
Jacobian), `monitor.hpp/.cpp` (E, mass, min/max ρ, pressure in and out, circle fit), and run
scripts K0–K4. The time integrator and adaptive driver are shared with `cahnHilliard` (see the
overview).

## 8. Order of work
After `cahnHilliard` stages 1–4 are done:
1. The (19) integrator with a finite-difference check of the Jacobian.
2. K1 at fixed Δt on a coarse mesh; E decays.
3. Switch on adaptive Δt; K1 and K2 at 256²; Young–Laplace check.
4. K0 (mesh invariance).
5. K3 and K4 in 3D.
