# shakib: reproduction plan (space-time GLS for compressible flow, any variable set)

Papers (in this directory):
- **[S]** F. Shakib, T.J.R. Hughes, Z. Johan, *A new finite element formulation for computational
  fluid dynamics: X. The compressible Euler and Navier–Stokes equations*, CMAME 89 (1991) 141–219
  (`1-s2.0-0045782591900414-main.pdf`; PDF page = journal page − 140).
- **[H]** G. Hauke, T.J.R. Hughes, *A comparative study of different sets of variables for solving
  compressible and incompressible flows*, CMAME 153 (1998) 1–44
  (`1-s2.0-S0045782597000431-main.pdf`; PDF page = journal page).

Equation numbers are written S(3.8) and H(14). Page numbers are journal pages. "**to verify**" marks
anything that could not be read reliably or that the papers leave open. Renders and text extracts
are in `.scratch/` (untracked).

Goal: reproduce both papers **as close as reasonable**. The weak forms, τ, discontinuity capturing
(DC), time discretization, parameters and test cases are copied. Only the Krylov solver,
preconditioner, the Newton/predictor multi-corrector details (§5) and the parallel layout may
differ. Shared policy, solvers, deviations D1/D2 and library items L0–L3 are in
`../reproductions-overview.md`. Extensions come later.

**Summary of the key decision (§4):** every example in both papers except two uses
**constant-in-time slabs**. Algebraically, a constant-in-time slab is a backward-Euler step in
*conservation form* with the entropy (or Y) variables as unknowns. It maps exactly onto
`TimeDepNonlinearForm` + `Evolution` + `BackwardEulerSolver` (ODE id 21), with an integrator that
rebuilds Y_n from (elfun, elrate, dt). The two linear-in-time cases (acoustic wave S6b, cylinder
S9) use the same vehicle on a **doubled state** [V_{n+1}⁻; V_n⁺] with a two-block
`BlockTimeDepNonlinearForm`. No extruded space-time mesh is needed.

---

## 1. Equations and variable sets

### 1.1 Conservation laws S(2.1)–(2.9), H(1), H(A.1)–(A.7)
```
U_,t + F_i,i = F^d_i,i + 𝓕
U  = ρ (1, u1, u2, u3, e)ᵀ             e = ι + |u|²/2 (total energy per unit mass)   S(2.2)
F_i = ρ u_i (1, u1, u2, u3, e)ᵀ + p (0, δ1i, δ2i, δ3i, u_i)ᵀ                         S(2.3)
F^d_i = (0, τ1i, τ2i, τ3i, τij u_j)ᵀ + (0, 0, 0, 0, −q_i)ᵀ                          S(2.4)
𝓕 = ρ (0, b1, b2, b3, b_i u_i + r)ᵀ                                                 S(2.5)
ι = c_v θ,  p = (γ−1) ρ ι,  τij = λ u_k,k δij + μ(u_i,j + u_j,i),  q_i = −κ θ,i     S(2.6)–(2.9)
```
- κ = γ c_v μ / Pr S(A.22). H uses the same laws, with λ̄ := λ + 2μ H(A.8).
- **Unknown in the papers: λ.** Neither paper gives λ. Use Stokes' hypothesis λ = −2μ/3
  (**to verify**; it is the standard choice and consistent with the Carter/Holden references).
- **Pr:** S does not state it. H p. 12: Pr = 0.72 for all compressible runs and Pr = 1.0 for
  incompressible runs. Use 0.72 for the S cases as well (**to verify** for S).
- **Gas constants:** γ = 1.4 and c_v = 716.5 (S p. 163). This reproduces all S temperatures, for
  example θ∞ = p∞/((γ−1)ρ∞c_v) = 2.769e-4 at M = 3, ρ = u = 1, and θ = 24.92 for the M = 0.01
  cylinder. H uses the same values for the flat plate and the corner (T = 2.769e-4, 7.754e-4).
  But H's inviscid cases (shock T = 0.61941e-3, double ellipse T = 3.731e-5) imply R = p/(ρT) ≈
  288.3, i.e. c_v ≈ 720.7 (**to verify**). For inviscid flow the gas constant only rescales T, so
  ρ, u, p and the figures are unaffected. Use the values that reproduce each paper's stated T.
- No source terms in any example (b = r = 0, so C̃ = 0). Implement C̃ S(A.32) anyway, but treat
  it as untested.

### 1.2 Quasi-linear forms and coefficient matrices
For any variable set Y (H(2), H(13)):
```
A0 = U_,Y,   A_i = F_i,Y = F_i,U A0,   K_ij Y_,j = F^d_i,   (C Y = −𝓕)
A0 Y_,t + A_i Y_,i = (K_ij Y_,j)_,i + 𝓕
```
Four sets are compared in H §5:

| Set | Y | A0 | Source in paper |
|---|---|---|---|
| conservation | U = ρ(1,u,e) | I | H(A.62)–(A.80) |
| entropy | V | Ã0 = U_,V (SPD) | S(2.15)–(2.24), S(A.1)–(A.32); H(3), H(43), H(A.81)–(A.83) |
| density primitive | (ρ, u, T) | H(A.29), inverse H(A.30) | H(A.28)–(A.44) |
| pressure primitive | (p, u, T) | H(A.46), inverse H(A.47) | H(A.45)–(A.61) |

**Entropy variables, two scalings.**
- S(2.12)–(2.17): H = −ρ(s − s0), with s = ln(p/ρ^γ) nondimensional.
  V = (1/ρι)(−U5 + ρι(γ + 1 − s + s0), U2, U3, U4, −U1)ᵀ, with ρι = U5 − (U2²+U3²+U4²)/(2U1).
  The inverse is S(2.18)–(2.20): U = ρι(−V5, V2, V3, V4, 1 − (V2²+V3²+V4²)/(2V5)), with
  ρι = ((γ−1)/(−V5)^γ)^{1/(γ−1)} exp((−s+s0)/(γ−1)) and s = γ − V1 + (V2²+V3²+V4²)/(2V5).
  Then u_i = −V_{i+1}/V5 and c_v θ = −1/V5 S(A.18)–(A.19), so V5 = −1/(c_vθ). s0 plays no role
  (S Remark 2.1) and is set to 0. But see Q4: S's DC operator is **not** s0-invariant.
- H(3): V = (1/T)(μ̃ − |u|²/2, u1, u2, u3, −1)ᵀ with μ̃ = e + p/ρ − Ts, i.e. H's V is the
  dimensional version, V_H = c_v · V_S (up to the entropy reference). The two scalings give the
  same discrete solution (the weak form is invariant to a constant scaling of the test space, and
  τ ∝ Ã0⁻¹ scales consistently). Use S's scaling in code; the H runs use the same code.
- S matrices: Ã0 and Ã0⁻¹ S(A.8)–(A.9), Ã_i S(A.12)–(A.14), K̃_ij S(A.24)–(A.29), C̃ S(A.32),
  written with the auxiliary k1..k5, c_i, d_i, e_i of S(A.7). **Do not transcribe these by hand.**
  Derive all of them by automatic or symbolic differentiation from U(V), F_i(U), F^d_i, and check
  them against the appendix entries that are legible (S(A.12) partly; **to verify** the rest).
  The structural checks are: Ã0 is SPD, Ã_i is symmetric, K̃ = [K̃_ij] is symmetric PSD
  (S p. 146, (i)–(iii)).

**Primitive variables, general EOS (H §3, H(A.9)–(A.27)).** Thermodynamics enter only through
α_p = −(1/ρ)(∂ρ/∂T)_p and β_T = (1/ρ)(∂ρ/∂p)_T H(26)–(27), c_p, c_v and e(p,T). For the ideal gas
α_p = 1/T and β_T = 1/p. Example: (p,u,T)
```
A0 = [ ρβ_T        0    0    0   −ρα_p
       ρβ_T u1     ρ    0    0   −ρα_p u1
       ρβ_T u2     0    ρ    0   −ρα_p u2
       ρβ_T u3     0    0    ρ   −ρα_p u3
       e1^p       ρu1  ρu2  ρu3   e4^p ]                         H(A.46)
e1^p = ρβ_T e1 − α_p T,   e4^p = −ρα_p e1 + ρc_p,   e1 = h + |u|²/2   H(42), H(A.22)–(A.25)
```
with A_1 given in H(42)/H(A.48). DC metric: A0^DC = V_,Yᵀ A0 H(20), listed for (ρ,u,T) in
H(A.44) and for (p,u,T) in H(A.61). V_,Y is given in H(A.43) and H(A.60).

**Incompressible EOS (H §3).** ρ = const, de = c_v dT, c_p = c_v, α_p = β_T = 0 H(21)–(33), with
e = c_vT, h = c_vT + p/ρ, s = c_v ln T, μ̃ = c_vT + p/ρ − c_vT ln T. The limit is regular for V and
for (p,u,T) (H(42), H(43) after multiplying by β_T). It is singular for U and (ρ,u,T) H(38)–(39).
Then A0 and Ã0 have rank 4 (H §3 Remark 3), so the system becomes a DAE in time, see §4.6.

### 1.3 Viscosity laws per example
- S flat plate S5: Sutherland μ = 0.0906 θ^{1.5}/(θ + 0.0001406), which gives μ∞ = 1.0e-3, i.e.
  Re = 1000 per unit length. Checked numerically.
- S Mach 3 corner S7: S p. 200 prints the **same** 0.0906 coefficient, which gives Re = 1000, not
  the stated 16,800. H p. 18 prints μ = 0.00539 θ^{1.5}/(θ + 0.0001406), which gives
  Re = 16,800. **Use 0.00539 for S7 and H5**; S's coefficient is a misprint (decision Q1).
- S Holden S8: μ = 0.04428 θ^{1.5}/(θ + 3.113e-5). With θ∞ = 1.827e-5 (M = 11.68, ρ = u = 1,
  c_v = 716.5) this gives Re = 14,290 per unit length × 17.4 = 248,600. Checked.
- S cylinder S9: μ = 0.01 constant. H cavity and cylinder: constant μ, with Re as stated.

---

## 2. Weak form

### 2.1 Space-time GLS in entropy variables, S(3.8) (= H(5))
Slab Q_n = Ω × I_n, P_n = Γ × I_n S(3.1)–(3.3). Trial and test functions are C⁰ in space-time within
a slab and discontinuous across slab interfaces S(3.4)–(3.7). Find V^h ∈ 𝒮_n such that for all
W^h ∈ 𝒱_n:
```
∫_Qn ( −W_,t·U(V) − W_,i·F_i(V) + W_,i·K̃_ij V_,j + W·C̃V ) dQ             (Galerkin)
+ ∫_Ω ( W(t_{n+1}⁻)·U(V(t_{n+1}⁻)) − W(t_n⁺)·U(V(t_n⁻)) ) dΩ                (time jump)
+ Σ_e ∫_Qⁿe (𝓛W)·τ(𝓛V) dQ                                                 (least squares)
+ Σ_e ∫_Qⁿe ν^h ∇̂_ξ W·[diag Ã0] ∇̂_ξ V dQ                                  (DC)
= ∫_Pn W·(−F_i(V) + F^d_i(V)) n_i dP                                     S(3.8)
𝓛 = Ã0 ∂_t + Ã_i ∂_i − ∂_i(K̃_ij ∂_j) + C̃                                   S(3.10)
```
- The fluxes, including the time flux, are integrated by parts. This makes the scheme conservative
  under inexact quadrature (S p. 150). The jump term weakly imposes the slab initial condition
  S(3.9).
- [diag Ã0] is block-diagonal with Ã0 blocks S(3.11). ∇̂_ξ = {I; ∇_ξ'; ∇²_ξ} is the generalized
  local-coordinate gradient: identity, space-time first derivatives, second derivatives
  S(3.16)–(3.19). **Local coordinates are ξ ∈ [−1,1]** (Mallet convention; **to verify** but
  implied by ∂ξ0/∂x0 = 2/Δt for the time element). MFEM's reference element is [0,1], so
  ∂ξ_paper/∂x = 2 ∂ξ_mfem/∂x. This matters in τ and in the DC (ν's identity term has no derivative).
- **Low-order simplification S(4.10)–(4.15)**, used in all runs (bilinear quads / linear triangles):
  the second-derivative terms are dropped from 𝓛 in **both** slots of the least-squares term and
  from ∇̂_ξ in the DC: 𝓛_A = Ã_i N_A,i + C̃ N_A, and ∇̂_ξ N_A = {N_A, N_A,ξ1..ξd}. K̃_ij V_,j stays
  in the Galerkin term. S justifies this with a mixed method using an element-constant diffusive
  flux S(4.12)–(4.14). This is part of the scheme and must be copied.

### 2.2 τ, S §3.3
- **General design (S §3.3.1, S(3.16)–(3.35)), not used for the results.** Generalized Jacobian
  A_ξ S(3.20), K̂_ξ = A_ξ τ A_ξᵀ S(3.23) designed as (A_ξ Ã0⁻¹ A_ξᵀ)^{1/2} S(3.24), which leads to
  ```
  τ = Ã0⁻¹ ( C² + (∂ξ0/∂x0)² I + (∂ξ_i/∂x_j)(∂ξ_i/∂x_k) A_j A_k
             + (∂ξ_i/∂x_k)(∂ξ_i/∂x_l)(∂ξ_j/∂x_m)(∂ξ_j/∂x_n) K_kl K_mn )^{−1/2}           S(3.35)
  ```
  with non-tilde matrices A = Ã Ã0⁻¹, K = K̃ Ã0⁻¹, C = C̃ Ã0⁻¹. The inverse square root is evaluated
  in the Ã0 metric via a symmetric decomposition L Lᵀ = Ã0 S(3.29)–(3.30). For steady problems the
  (∂ξ0/∂x0)² term "may be set to zero" (S p. 155).
- **Hughes–Mallet design (S §3.3.2), used for every S result (S p. 156: "All the results presented
  herein are based on this formulation").**
  ```
  τ_adv = Ã0⁻¹ ( (∂ξ0/∂x0)² I + (∂ξ_i/∂x_j)(∂ξ_i/∂x_k) A_j A_k )^{−1/2}                 S(3.36)
  τ_adv = Σ_i τ_i^adv Φ_i Φ_iᵀ,   Φᵀ Ã0 Φ = I                                           S(3.37)–(3.38)
  σ_i = (1/d) Σ_{j,k,l} Φ_iᵀ ( (∂ξ_j/∂x_k)(∂ξ_j/∂x_l) K̃_kl ) Φ_i                       S(3.39)
  α_i = 1/(τ_i^adv σ_i)   (element Péclet number per mode)                              S(3.40)
  τ_i = τ_i^adv ξ̃(α_i),   ξ̃(α) = coth α − 1/α                                          S(3.41)–(3.42)
  τ = Σ_i τ_i Φ_i Φ_iᵀ                                                                  S(3.43)
  ```
  **Simplification that defines the results:** τ_adv is evaluated in streamline coordinates (s, n)
  as τ_s^adv = Ã0⁻¹((∂ξ0/∂x0)² I + α_ss A_sA_s + α_sn A_sA_n + α_ns A_nA_s + α_nn A_nA_n)^{−1/2}
  S(3.44), with α_ss = ξ_i,s ξ_i,s, α_sn = α_ns = ξ_i,s ξ_i,n, α_nn = ξ_i,n ξ_i,n S(3.45), **and
  α_sn = α_ns = 0** (unlike Mallet, S does *not* also set α_ss = α_nn = (2/h)²). S decomposed the
  simplified matrix analytically; that decomposition is not given. Implementation: compute the
  same matrix numerically with a symmetric eigensolver on L⁻¹(·)L⁻ᵀ (m = 4 in 2D). This is
  algebraically the same τ. Choosing a numerical rather than analytic eigensolver is not a
  deviation.
  Open details (**to verify**, Q3): the direction s where u = 0 (walls, stagnation points; use the
  global x axis), and degenerate eigenvalues.
- **The time term (∂ξ0/∂x0)².** For linear-in-time slabs it is (2/Δt)². For constant-in-time
  *steady* runs it must be **zero**. Otherwise S's statement that local time stepping gives the same
  steady solution as global stepping (S p. 179) would be false. For constant-in-time *transient*
  runs (S6a), S does not say: default (2/Δt)², with a flag (**to verify**).
- 1D model problem (S §3.3.3, S(3.46)–(3.59)): τ_opt (coth), τ_adv, τ_gen = ((2a/h)² + (4κ/h²)²)^{−1/2}
  S(3.56), τ_mod with factor 9 S(3.58). For quadratic elements τ is halved (S p. 158). Used only in
  case S1.

### 2.3 Discontinuity capturing, S §3.4 and H(9)–(11)
With R := 𝓛V (no source in the examples) and |R|²_τ = R·τR:
- **DC-Linear** S(3.12), S(3.60)–(3.70): ν = |R|_τ / |[diag Ã0] ∇̂_ξ V|_τ, final form S(3.70).
  How τ acts on the stacked vector ∇̂_ξV is **to verify** (block-diagonal τ assumed).
- **DC-Quad** (preferred by S, p. 162) S(3.13), S(3.71)–(3.73): ν = 2|R|²_τ / |∇̂_ξ V|²_{Ã0}.
  The constant-in-time element form S(4.24) is
  ```
  ν^e = 2 (Ã_iV_,i + C̃V)·τ(Ã_jV_,j + C̃V) / ( V_,ξk·Ã0V_,ξk + V·Ã0V )
  ```
  and the element term in S(4.23) is ν(N_a,ξi Ã0 V_,ξi + N_a Ã0 V).
  **Note the zeroth-order part** (from the I row of ∇̂_ξ): V·Ã0V in the denominator and N_aÃ0V in
  the operator. S applies it consistently (also in S(4.50) and S(4.53)). V·Ã0V = ρ(1 + (s0 − s +
  γ̄)²/γ̄) S(3.87) depends on s0, so S's DC is not invariant to the entropy reference (Q4).
- **DC-Mallet** S(3.74)–(3.75): τ_D = max(|R|_{Ã0⁻¹}/|ξ_,x∇V|_{Ã0} − |R|²_τ/|∇V|²_{Ã0}, 0) with
  the global ∇ in the operator. The legible, unambiguous version is H(9):
  ν_HM = max(0, [R·Ã0⁻¹R / (g^{ij}V_,i·Ã0V_,j)]^{1/2} − R·τR / (g^{ij}V_,i·Ã0V_,j)). Use H(9) for
  both papers (**to verify** that S(3.75)'s mixed local/global norms are a typesetting artefact).
- **H's DC** H(5), H(8)–(11): term Σ_e ∫ ν g^{ij} W_,i·Ã0 V_,j, with g^{ij} = [ξ_k,i ξ_k,j]⁻¹ H(8),
  i.e. g^{ij} = x_i,ξk x_j,ξk. This is the same metric as S's ∇_ξ·∇_ξ but **without** S's
  zeroth-order term. Versions: ν_HM H(9), ν_quad H(10), ν_min = min(ν_HM, ν_quad) H(11).
  H uses ν_HM for inviscid runs, ν_min for Navier–Stokes runs, and none for incompressible runs
  (H p. 12). H double ellipse: also with 2× DC (H Fig. 26).
- Which DC S used in S7, S8: not stated (S6 cylinder: none). Default DC-Quad, the stated preference
  (**to verify**, Q2).

### 2.4 Variable-set-general form, H(12)–(20)
Change variables under the integral, with V_,i = V_,Y Y_,i H(12) and Ã0V_,Y = A0, Ã_iV_,Y = A_i,
K̃_ijV_,Y = K_ij H(13). Find Y ∈ 𝒮_Y such that for all W ∈ 𝒱_Y:
```
∫_Qn ( −W_,t·U(Y) − W_,i·F_i(Y) + W_,i·K_ij Y_,j − W·𝓕 ) dQ
+ ∫_Ω ( W(t_{n+1}⁻)·U(Y(t_{n+1}⁻)) − W(t_n⁺)·U(Y(t_n⁻)) ) dΩ
+ Σ_e ∫ (𝓛ᵀW)·τ(𝓛Y − 𝓕) dQ + Σ_e ∫ ν g^{ij} W_,i·A0 Y_,j dQ
= ∫_Pn W·(−F_i(Y) + F^d_i(Y)) n_i dP                                      H(14)
𝓛 = A0∂_t + A_i∂_i − ∂_i(K_ij∂_j),   𝓛ᵀ = A0ᵀ∂_t + A_iᵀ∂_i − ∂_i(K_ijᵀ∂_j)    H(15)–(16)
τ = Y_,V τ̃   (τ̃ = the entropy-variable τ; neglects ∂_i V_,Y from diffusion)  H(17)
ν_HM, ν_quad as H(9)–(10) with g^{ij}Y_,i·A0^DC Y_,j and A0^DC = V_,Yᵀ A0       H(18)–(20)
```
Implementation notes:
- 𝓛Y is the **same residual vector** as 𝓛̃V (Ã_iV_,Y = A_i). With τ = Y_,V τ̃,
  (𝓛ᵀW)·τR = (A_iᵀW_,i)·Y_,Vτ̃R = (Ã_iW_,i)·τ̃R, because V_,Y Y_,V = I. So the LS term is the
  entropy-variable LS term with W in the V-test slot, and the ν denominators are invariant
  (g^{ij}Y_,i·A0^DC Y_,j = g^{ij}V_,i·Ã0V_,j). **One integrator** with a pluggable variable-set
  object (U(Y), Y_,V, A0, A_i, K_ij, A0^DC) covers all four sets.
- The DC operator term uses A0 (not A0^DC) in the bilinear slot H(14). Copy literally
  (**to verify**: A0 is not symmetric for Y ≠ V).
- The compressible τ̃ in H is not written out. H §4 says it "closely follows" S, so use the S
  Hughes–Mallet τ (§2.2) as τ̃ (**to verify**, Q5). Incompressible runs use τ_inc (§2.5).

### 2.5 Incompressible τ, H §3 Remark 7, H(44)–(59)
- Diagonal (p,u,T) version τ_inc = diag(τ_c, τ_m, τ_m, τ_m, τ_e) H(44), with
  τ_c = (|u| h1/2) min(1, Re^h) H(45),
  τ_m = min(Δt/ρ, h2/(2ρ|u|), m(h3)²/(4μ)) H(46),
  τ_e = min(Δt/(ρc_v), h2/(2ρc_v|u|), m(h3)²/(4κ)) H(47),
  Re^h = ρ|u|h1/(2μ) H(48), h1|u| = 2(u_i g^{ij} u_j)^{1/2} H(49),
  |u|/h2 = ½(u_i g_ij u_j)^{1/2} H(50), h3 = h2 H(51), m = min(1/3, 2C^e) (m = 1/3 for bilinear,
  **to verify** C^e). Drop the Δt entries for steady runs (H p. 9).
- New (p,u,T) version H(54) (upper row ρu_iτ_m, last row −ē1τ_e, −u_iτ_e) and entropy version
  τ̃_inc = V_,Yτ_inc H(55)–(57), ē1 = h − |u|²/2, with the factorization H(52)–(53), H(58)–(59).
- The diagonal entropy version diag(V_,Y τ_inc) "is not good" (H Table 2). Reproduce it as the
  negative result.
- The compressible/incompressible blend H(60) is described as a "first attempt" and is not used in
  any example (**to verify**). Not planned.

---

## 3. Time discretization in the papers

### 3.1 Constant-in-time slabs (S §4.1, H §5)
V^h(x,t) = Σ_A N_A(x) v_A^{(n+1)} on Q_n S(4.1)–(4.2). Then −W_,t·U vanishes inside the slab, V_,t = 0
inside the slab, and S(3.8) becomes, per element (S(4.23), after dQ = Δt dΩ):
```
R_a = ∫ N_a (U(V) − U(V_(n))) dΩ                                       (jump)
    + Δt ∫ (−N_a,i F_i(V) + N_a,i K̃_ij V_,j + N_a C̃V) dΩ               (Galerkin)
    + Δt ∫ (N_a,i Ã_i + N_a C̃)·τ(Ã_j V_,j + C̃V) dΩ                     (LS, no time term)
    + Δt ∫ ν (N_a,ξi Ã0 V_,ξi + N_a Ã0 V) dΩ                            (DC, S(4.24))
    + Δt ∫_Γ N_a (F_i(V) − F^d_i(V)) n_i dΓ                              (boundary)   S(4.23)
```
All terms are evaluated at the new V = V_{n+1}. V_(n) is the previous slab's end value. This is
used by: S2–S5, S7, S8 (steady, pseudo-time), S6a (transient, 1st order) and **all H examples**
(H p. 12: "constants in time", including the transient H9 cylinder Re = 100).

### 3.2 Linear-in-time slabs (S §4.2)
```
V^h = Σ_A N_A(x) ( π(t) v_A^{(n+1)} + π̃(t) ṽ_A^{(n)} ),   π = (t−t_n)/Δt,  π̃ = (t_{n+1}−t)/Δt   S(4.35)–(4.37)
W^h = Σ_A N_A(x) ( w_A + (π̃(t) − π(t)) w̃_A )                                            S(4.38)
```
- v is V at t_{n+1}⁻ and ṽ is V at t_n⁺: **two unknown time levels per slab**, i.e. twice the
  unknowns. The test space {1, π̃ − π} spans the same space as {π, π̃}. The "preconditioner" is
  only a change of test basis and does not change the Galerkin solution.
- Primary equation (test function 1), with V̄ = ½(V + Ṽ) and V̂ = ½(V − Ṽ) S(4.45)–(4.46):
  ```
  R_a = ∫ N_a(U(V) − U(V_(n))) dΩ
      + Δt ∫ (−N_a,i F̄_i + N_a,i K̃_ij V̄_,j + N_a C̃V̄) dΩ
      + Δt ∫ (N_a,i Ã_i + N_a C̃)·τ( (2/Δt) Ã0 V̂ + Ã_j V̄_,j + C̃V̄ ) dΩ
      + Δt ∫ ν (N_a,ξi Ã0 V̄_,ξi + N_a Ã0 V̄) dΩ
      + Δt ∫_Γ N_a (F̄_i − K̃_ij V̄_,j) n_i dΓ                                        S(4.49)
  ν = 2 (2Ã0V̂/Δt + Ã_iV̄_,i + C̃V̄)·τ(same) / ( V̂·Ã0V̂ + V̄_,ξk·Ã0V̄_,ξk + V̄·Ã0V̄ )   S(4.50)
  ```
- Secondary equation (test function π̃ − π):
  ```
  R̃_a = ∫ (−N_a U(V) − N_a U(V_(n))) dΩ + ∫ 2 N_a Ū dΩ
       + Δt ∫ (−N_a,i F̂_i − ⅓ N_a,i K̃_ij V̂_,j − ⅓ N_a C̃V̂) dΩ
       + ∫ (−2 N_a Ã0)·τ( (2/Δt)Ã0V̂ + Ã_jV̄_,j + C̃V̄ ) dΩ
       + Δt ∫ (−⅓ N_a,i Ã_i − ⅓ N_a C̃)·τ(Ã_jV̂_,j + C̃V̂) dΩ
       + Δt ∫ ν (−⅓ N_a,ξi Ã0 V̂_,ξi − (4/3) N_a Ã0 V̂) dΩ
       + Δt ∫_Γ N_a (F̂_i + ⅓ K̃_ij V̂_,j) n_i dΓ                                       S(4.53)
  Ū = ∫_In U dt/Δt,   F̄_i = ∫_In F_i dt/Δt,   F̂_i = ∫_In (π̃ − π) F_i dt/Δt
  ```
  I re-derived the ⅓ and 4/3 coefficients from S(3.8) (−4/3 = DC time-derivative part −1 plus the
  identity part −⅓). They match the rendered page 182.
- **Approximations that are part of the scheme (copy them):** all Jacobians (Ã0, Ã_i, K̃_ij, C̃),
  τ and ν are frozen at the mid-slab value V̄ ("assuming the Jacobian matrices are constant in time
  as evaluated at the mid-time", S p. 181). Only F̄_i, F̂_i (and Ū) are integrated nonlinearly, with
  **2-point Gauss in time**; 1-point "degrades accuracy" (S p. 182). The quadrature for Ū is not
  stated; assume 2-point Gauss (**to verify**). With Ṽ = V the residual reduces to S(4.23).
- Used by: S6b (acoustic wave, "third order") and S9 (cylinder). τ includes (2/Δt)².

### 3.3 Steady problems, local time stepping (S §4.1.3, H p. 12)
Pseudo-time marching with constant-in-time slabs from free-stream initial data. The paper reports
one corrector pass per step and a fixed algorithmic Courant number
C_τ = 2(Δt/h²) max(2μ/ρ, κ/(c_vρ)) + (Δt/h) u_τ S(4.30)–(4.33), u_τ = (u² + 2c² + c√(u²+4c²))^{1/2}
in 2D S(4.34) (**to verify** the exact u_τ form; legibility is poor). For **local** time stepping
Δt is chosen per node so that C_τ equals a target value, interpolated (or held constant) per
element. Then R and M are pre-divided by Δt, so Δt appears only in the jump/mass term and the
steady solution is independent of Δt (S p. 179). H uses local time stepping with "CFL" 10 (5 for
conservation variables on the flat plate). Whether H's CFL is C_τ is **to verify**; assume it is.

---

## 4. Mapping onto MFEM (the key design question), checked against the fork

### 4.1 Infrastructure as found in this checkout
- `TimeDepNonlinearForm::Mult(dx)` (`fem/nonlinearform.cpp:1817`): `x = x0 + dt·dx`, then
  `AssembleElementVector(fe, T, el_x, el_dx, el_y)`, i.e. elfun = state and elrate = rate
  (`:1880`ff.). The same applies to boundary (`tbnfi`) and boundary-face (`tbfnfi`,
  `AssembleFaceVector`) integrators (`:1985`–`:2030`).
- `TimeDepNonlinearForm::GetGradient` (`:2050`) uses the same `x = x0 + dt·dx`. The element matrix
  is added unscaled, so the integrator returns dR/dk = ∂R/∂rate + dt·∂R/∂state (the `rbvms-ls`
  convention, `rbvms-ls/integrator.cpp`).
- `Evolution::ImplicitSolve(dt, u0, dudt)` (`fem/nonlinearform.cpp:3336`): `SetTimeAndStep(t, dt)`,
  `SetInitialSolution(u0)`, `dudt = 0`, Newton, then `ConservativeFlux(dudt, bdr_flux)`.
  The block version is at `:3358`.
- `BackwardEulerSolver::Step` (`linalg/ode.cpp:689`): `f->SetTime(t+dt)`,
  `f->ImplicitSolve(dt, x, k)`, `x += dt·k` (SLOPE mode), `t += dt`. Selected by
  `ODESolver::Select(21)` (`linalg/ode.cpp:83`).
- Integrator API: `TimeDepNonlinearFormIntegrator` (`fem/nonlininteg.hpp:166`) has `dt`,
  `SetTimeStep` (`:212`), `SetTime`, and element/face vector and gradient methods with
  (elfun, elrate). The block version `BlockTimeDepNonlinearFormIntegrator` is at `:266`.
  Parallel: `ParTimeDepNonlinearForm` and `ParBlockTimeDepNonlinearForm`
  (`fem/pnonlinearform.hpp:198`, `:255`).
- **Bugs that matter here, fixed on the unmerged L0 branch** (`library-jobs/L0-REPORT.md`, branch
  `add-time-dep-nlform-gradfix`): attribute markers read `dnfi_marker`/`bnfi_marker` instead of
  `tdnfi_marker`/`tbnfi_marker` (`:1853`), and boundary-face loops use `bfnfi.Size()` instead of
  `tbfnfi.Size()` (`:1990` here, plus `GetGradient`). We need boundary-face integrators restricted
  to boundary attributes (inflow/outflow/wall), so **L0 must be merged first**. So must the
  `GetGradient` prolongation fixes, needed for parallel runs.
- `TimeDepNonlinearForm` has no `ConservativeFlux` (it inherits the empty
  `NonlinearForm::ConservativeFlux`, `fem/nonlinearform.hpp:211`). The block version
  (`fem/nonlinearform.cpp:2797`) re-evaluates the residual without essential BCs and **sums** it
  over each boundary attribute's dofs. That gives integrated reactions (forces), not the pointwise
  C_f(x), C_h(x) of S §5.3 (see L4).

### 4.2 Option A, recommended: constant-in-time slab = conservative backward-Euler step
With BE, `ImplicitSolve(Δt, V_n, k)` gives elfun = V_n + Δt·k = V_{n+1} and elrate = k. Inside the
integrator (dt = Δt):
```
Y_new = elfun,   Y_old = elfun − dt·elrate   (= V_(n), exactly)
R_a / Δt = ∫ N_a (U(Y_new) − U(Y_old))/dt dΩ + [Galerkin + LS + DC + boundary](Y_new)
```
This is S(4.23) divided by Δt, **exactly**, including conservation: the jump uses the true
U(V_{n+1}) − U(V_n), not the chain rule Ã0 V_t. The Jacobian is
dR/dk = dt·∂R/∂Y_new |_{Y_old fixed}. ∂R/∂rate contributes nothing extra, because Y_old does not
depend on k. So the jump block is Ã0(Y_new)·dt/dt = A0(Y_new), and the others are dt × (spatial
Jacobian).
- It is **not** "BE applied to the semi-discrete form". A generic integrator on
  Ã0(V)V_t + … = 0 would discretize the time term through the chain rule and lose conservation.
  The integrator is therefore **only valid with ODE id 21**: assert the solver type in the driver,
  as vapor does with id 32.
- **Predictor:** `ImplicitSolve` starts Newton from k = 0, i.e. V_{n+1}^{(0)} = V_n. This is
  **exactly** S's predictor (Box 4.1.1: v^{(0)} = v_(n)), so deviation D1 does not apply here.
- **Local time stepping:** the driver runs BE with a nominal global Δt. The integrator rebuilds
  Y_old with that dt but divides the jump by the local Δt_loc(x) (an element or nodal field from
  S(4.33) with target C_τ). Δt_loc enters nothing else, and τ uses no Δt in steady mode. At
  steady state the result is independent of both Δt's, exactly as in S.
- **Steady convergence:** stop when the global residual of the steady problem (the Galerkin + LS +
  DC + boundary part, i.e. R with the jump removed) has dropped by a set factor. S Fig. 4.3.4 and
  H Figs. 7, 14, 22 plot it down to 1e-5…1e-8 (normalized, Ã0⁻¹-norm in S). Use a relative drop of
  1e-8 and also log the Ã0⁻¹-weighted norm for the plots.
- **What is exact and what is a deviation:** the converged discrete solution is exactly the
  paper's. Only the iteration path differs (§5).

### 4.3 Option B, recommended for S6b and S9: linear-in-time slab on a doubled state
Unknowns per slab: v = V(t_{n+1}⁻) and ṽ = V(t_n⁺). Use a `BlockTimeDepNonlinearForm` with **two
blocks on the same H1 space (vdim m each)**, `BlockEvolution`, and `BackwardEulerSolver`, with the
state x = [V; Ṽ]:
```
ImplicitSolve(Δt, x_n = [V_n; Ṽ_prev], k):  elfun = [V_n + Δt k_V ; Ṽ_prev + Δt k_Ṽ]
integrator:  V = elfun_V,  Ṽ = elfun_Ṽ,  V_(n) = elfun_V − dt·elrate_V
residuals:   block 0 = S(4.49)/Δt,  block 1 = S(4.53)/Δt
Jacobian:    dR/dk = dt·∂R/∂(V, Ṽ) with V_(n) held fixed
```
- The old Ṽ value never enters the residual; it is only Newton's starting point. Before each
  `Step`, the driver copies the V block into the Ṽ block, so the start is ṽ^{(0)} = v_(n), which is
  S's predictor in Box 4.2.1.
- Algebraically exact for S(4.39)–(4.40), including the frozen-mid-slab Jacobians and the 2-point
  time Gauss rule for F̄, F̂ and Ū.
- Cost: twice the unknowns; one coupled 2m×2m-per-node Newton system. S solves it as a block
  Gauss–Seidel (primary for v, then secondary for ṽ, Box 4.2.1). That is a solver choice (§5).
  Needs L0's block `GetGradient` fix.
- Output: V(t_{n+1}⁻) is the V block. Monitors also log the slab jump ‖ṽ_{n+1} − v_n‖, which S
  uses as the dissipation mechanism.
- One integrator implements both slab types: with Ṽ = V (single block) S(4.49) reduces to S(4.23),
  which S itself notes (p. 182). Still, keep the constant-in-time path separate and simple (A), and
  test that B with Ṽ ≡ V reproduces A to round-off.

### 4.4 Option C, rejected: extruded (d+1) space-time mesh
`Extrude2D` (`mesh/mesh.hpp:3290`) could build one layer of Q1×P1 hexes per slab. Then each slab is a
stationary `NonlinearForm` with the jump as a face term on the bottom face and V_(n) transferred
from the previous slab's top face. Arguments against:
1. It doubles the spatial dimension of all element work (3D quadrature for 2D flows).
2. It needs custom gradients that separate ∂_t from ∂_x.
3. It needs top/bottom face transfers.
4. Most importantly, with tensor quadrature in time it evaluates Ã0, τ and ν pointwise in t instead
   of frozen at V̄, which is **not** S's scheme S(4.47).

It has no advantage over B, which has the same unknowns and the same algebra.

### 4.5 Option D, rejected: generic MFEM time integrators on the semi-discrete form
For example SDIRK or generalized-α on Ã0V_t + Ã_iV_,i + … = 0. It is not conservative in time
(chain rule), has a different τ time term, and is not a space-time slab. That would be a
formulation change, which is not allowed in the reproduction phase.

### 4.6 Incompressible runs (H7–H9)
A0 (or Ã0) has rank 4. The pressure has no rate, so the constant-in-time step is a DAE solve; the
jump term then involves U(Y) = ρ(1, u, e) only. The BE mapping (A) is still exact, since the jump
uses U(Y_new) − U(Y_old) and needs no Ẏ. The steady cases need no start-up rate. **Do not** enable
L1's consistent start (it requires a nonsingular ∂R/∂rate). Pressure level: fix p at one node in
the cavity (H p. 23); the cylinder has p = 0 at the exit (H Fig. 35).

---

## 5. Predictor multi-corrector vs. Newton (S §4.1.2, §4.2.2; H §4)

S Box 4.1.1: predictor v = v_(n). Then i_max corrector passes, each M*Δv = −R(v), v += Δv, with M*
re-formed every i_freq. M* choices:
- **implicit:** the consistent tangent S(4.25)–(4.27), but with the *non-integrated-by-parts*
  convective Galerkin term and **without** boundary terms (S p. 178);
- **explicit:** the nodal-quadrature lumped jump matrix α_A Ã0(v_A) S(4.28)–(4.29).

Box 4.2.1 (linear-in-time): alternate primary and secondary solves with M* = the first-order
tangent with Δt → Δt/2. H §4: one Newton iteration per step for steady runs; GMRES(10), 2 cycles,
tolerance 0.1; nodal block-diagonal LU plus EBE (GS-EBE or NC-EBE) preconditioning
H(61)–(63); for H9, Krylov 20 and 5 cycles until t = 4, then 15 iterations per step.

| Item | Numerics only (we may replace it) | Affects the result |
|---|---|---|
| Predictor v^{(0)} = v_(n) | — (and it equals MFEM's default anyway) | — |
| M* (approximate tangent, lumped explicit) vs exact Jacobian | yes, when iterated to convergence | — |
| GMRES, EBE/block preconditioners, Krylov dimension | yes | — |
| Local time stepping, C_τ, number of pseudo-steps (steady) | yes: steady solution independent | — |
| Block Gauss–Seidel between primary/secondary (Box 4.2.1) | yes, if converged | — |
| **Fixed i_max in transient runs** (S6 passes 1–5, S9 i_max = 4, H9 one iteration with GMRES tol ε) | no | **yes**: the step is not converged. S Table 4.3.1 temporal orders depend on #passes; H Table 4 depends on ε |
| BC transformation S(5.29)–(5.30) | — | yes (defines the discrete equations, §6.1) |
| Frozen Jacobians S(4.47), 2-point time Gauss, low-order 𝓛 S(4.10) | — | yes (part of the scheme) |

**Plan:** Newton with the exact Jacobian (from `AssembleElementGrad`, verified by finite
differences) + FGMRES/GMRES + a preconditioner (first try nodal block-Jacobi, which matches H's
first level, then BoomerAMG on the block system, then block ILU). Steady runs: Newton to
convergence per pseudo-step is allowed, but for the convergence-history plots (S Fig. 4.3.4,
H Figs. 7, 14, 22) add a **"paper mode"** with one Newton iteration per pseudo-step (`maxit = 1`,
no failure abort). For the transient tables, run **both**:
1. converged Newton: the scheme's true answer, recorded as the reproduction;
2. paper mode with the paper's fixed number of passes (S6: 1–5 passes; S9: 4; H9: 1 iteration).

The tangent then differs (exact vs. S's M*), so paper-mode iterates are close to S's but not
bitwise equal. This is a recorded deviation, **D3**. H's GMRES-tolerance study (Table 4) is not
reproduced as such: we report the converged limit, which H extrapolates (T → 5.6 for pressure
variables).

---

## 6. Boundary conditions

### 6.1 Nonlinear essential BCs in entropy variables (S §5.1, S(5.1)–(5.31), S App. B)
Prescribed q ∈ {ρ, u_r, u_s, u_t (rotated components), θ, p} S(5.2)–(5.5). Each prescription
constrains one V component, written as an explicit function of the others and of g S(5.8)–(5.9):
```
θ:   V5 = −1/(c_v g5)
u_r: V2 = −(C^r_2/C^r_1)V3 − (C^r_3/C^r_1)V4 − (g2/C^r_1)V5      (and V3, V4 for u_s, u_t)
ρ:   V1 = γ − ln γ̄ + γ̄ ln g1 + ln(−V5) + ½(V2²+V3²+V4²)/V5        (γ̄ = γ − 1)
p:   V1 = γ − γ ln γ̄ + γ̄ ln g6 + γ ln(−V5) + ½(V2²+V3²+V4²)/V5      S(5.9)  (to verify the ρ and p lines)
```
Rules: apply them in the order θ, then velocities, then ρ or p; ρ and p cannot both be prescribed;
reconcile two rotated velocities via S(5.14)–(5.17). The test functions lie in the tangent space,
δq = 0 S(5.18)–(5.19), applied as element transformations S(5.22)–(5.30): M^e → (S^e)ᵀM^eS^e and
R^e → (S^e)ᵀR^e, with a nonzero diagonal on the constrained dof. The constrained V dofs are reset
from S(5.9) after every update. Remark 5.2 (second-derivative term) is optional (numerics).

**This changes the discrete equations** when the transformation is not a plain row deletion. That
happens when ρ or p is prescribed without the full state, or u ≠ 0 is prescribed without θ: then
the free rows become R_f + (∂φ/∂V_f)ᵀR_c. Check per example: inflow with (ρ, u, θ) or all four
prescribed → all dofs constrained; no-slip wall with θ → V2 = V3 = 0 and V5 fixed (plain deletion);
slip/symmetry with u_n = 0 on an axis-aligned boundary → V3 = 0 (plain deletion).

**MFEM implementation (directory-local, no Newton hook needed):** treat constrained components as
*dependent*. The driver marks them as essential true dofs (rows zeroed, identity diagonal; the
fork's `Mult` zeroes `ess_tdof_list` rows, `:2040`). The integrator, given a per-dof constraint
table (looked up from `Tr.ElementNo` and the element vdofs), first overwrites the element state's
constrained entries by φ(free entries; g), then evaluates, then returns SᵀR^e and SᵀJ^eS (S is
nodal and linear, so the assembled result equals Sᵀ Σ R^e). The stored values of constrained dofs
are then irrelevant to the residual; after each step the driver writes φ into them (output and next
Newton start). Since the unknown is the rate k, "write φ" means k_c = (φ − V_n,c)/dt, or simply
overwrite x after `Step`. In primitive variables (H) every BC is a plain Dirichlet value: S = I.
Library generalization: optional item L6.

### 6.2 Boundary integral and natural BCs (S §5.2, S(5.32)–(5.39), H p. 12)
Include ∫_Γ N(F_i − F^d_i)n_i on the **whole** boundary (needed for conservation, S p. 197),
evaluated from the current V, except that prescribed natural data replace the corresponding flux:
normal mass flux, pressure, normal viscous flux, normal heat flux S(5.34)–(5.37).
- **Symmetry:** u_n = 0 (essential), τ_sn = q_n = 0 (natural) S(5.38)–(5.39).
- **Outflow:** nothing prescribed, but keep the viscous and heat terms in the boundary integral. S
  Fig. 5.2.1 shows the corner-element oscillation when they are dropped (traction-free = wrong
  weak condition). Reproduce Fig. 5.2.1 as a check of this.
- **Cylinder S9 outflow:** τ12 = q1 = 0 and total normal stress prescribed: "τ11 + p = 7,143" as
  printed. Physically p − τ11 = p∞ = 1/(γM²) = 7142.9 (sign **to verify**; the effect is tiny since
  τ11 ≪ p). On top/bottom the same normal stress is listed together with u2 = 0, which makes it
  inactive in the momentum rows.
- **Implementation:** a `TimeDepNonlinearFormIntegrator` on boundary faces
  (`AddTimeDepBdrFaceIntegrator` with an attribute marker, needs L0), with a per-attribute BC
  descriptor.

### 6.3 Consistent boundary fluxes (S §5.3, S(5.40)–(5.44); H p. 12)
After convergence, solve S(5.43) for the wall flux f^h = (0, h^v, h^h) in the continuous trace
space S(5.44): the full weak residual tested with W whose wall constraints are released. With
nodal quadrature on the left-hand side the nodal values decouple:
f_A = R_A(V^h)/∫_Γ N_A. That is the reaction of the released rows divided by the lumped boundary
mass. Then C_f = τ_wall/(½ρ∞u∞²) and C_h = −q_wall/(½ρ∞u∞³) (S p. 200; H uses the same with
C_p = (p − p∞)/(½ρ∞u∞²)). H computes all its wall quantities this way. In MFEM: evaluate the
residual with the essential lists emptied, as the block `ConservativeFlux` does, but keep the
nodal vector and divide by the lumped boundary mass. Also provide the "classical" derivative-based
flux for S Fig. 5.3.1. Library item L4.

### 6.4 BCs per example
See the table in §7 (column "BCs").

---

## 7. Test cases

All use bilinear quadrilaterals with 2×2 Gauss quadrature (S pp. 163, 182, 200; H p. 12), except
where noted (H6 is probably linear triangles with 3-point quadrature; H9 uses 1-point quadrature).
Equal-order interpolation everywhere. "Steady" means pseudo-time with constant-in-time slabs and
no (2/Δt)² in τ.

### 7.1 Shakib et al.

| # | Case | Geometry / mesh | Parameters | BCs | Time / iteration | Compare with | Difficulty |
|---|---|---|---|---|---|---|---|
| S1 | 1D advection–diffusion model (§3.3.3) | (0,1), nested meshes from 2 elements; linear and quadratic | a = 100, κ = 1; τ_opt, τ_adv, τ_gen, τ_mod, τ = 0 (quadratic: τ/2) | u(0)=0, u(1)=1 | steady, linear | Figs. 3.3.1–3.3.3: L2 and H1 error vs h, slopes (linear: 2 for α<1, τ_adv 1; quadratic: 3) | **easy**; scalar unit test of τ formulas |
| S2 | 1D steady shock M = 2 (§3.5.1) | [−19.5,19.5]×[−0.5,0.5], 39×1 squares | (3.76)/(3.77): ρ = 1 / 2.66667, u = 1 / 0.375, p = 0.17857 / 0.80357, γ = 1.4, c_v = 716.5 | all data at both ends; u2 = 0 everywhere | steady | Figs. 3.5.1–3.5.2: density near shock for LS, DC-Lin, DC-Quad, DC-Mallet; shock stays put (conservation) | **easy** |
| S3 | Oblique shock M = 2, wedge 10° (§3.5.2) | unit square, 20×20; wedge node at inflow moved to (0, 0.025) | inflow (3.78); exact outflow (3.79): M = 1.64052, ρ = 1.45843, u1 = 0.88731, p = 0.30475; shock 29.3° | 4 conditions left and top; u2 = 0 on the wall; outflow free | steady | Fig. 3.5.4: ρ along x = 0.9, three DCs vs exact | **easy** |
| S4 | Shock reflection M = 2.9 (§3.5.3) | [0,4.1]×[0,1], 60×20 | (3.80)–(3.82): region 1 M = 2.9, ρ = 1, u = (2.9,0), p = 0.71429; region 2 ρ = 1.7, u = (2.61934, −0.50632), p = 1.52819; region 3 ρ = 2.68728, u = (2.40140, 0), p = 2.93407; incident angle 29° | 4 conditions left and top (top = region 2 state, **to verify**); slip wall; outflow free | steady | Fig. 3.5.6: ρ along y = 0.25 | **easy** |
| S5 | Flat plate (Carter), M = 3, Re = 1000 (§4.3.1, §5.2, §5.3.2) | [−0.2,1.2]×[0,0.8], plate from x = 0; nested 14×8, 28×16, 56×32, 112×64, 224×128 (h = 0.1…0.00625) | ρ = u1 = 1, u2 = 0, θ = 2.769e-4; Sutherland (0.0906); Pr 0.72 (**to verify**); θ_stag = θ∞(1 + ½(γ−1)M²) = 7.754e-4 | inflow and top: ρ, u1, u2, θ; symmetry for x < 0; plate: u = 0, θ = θ_stag; outflow free | steady; LS and DC-Quad; 1 pass, global Δt (Figs. 4.3.3–4.3.5) | Fig. 4.3.2 (Mach, p on 112×64); Fig. 4.3.4 residual vs step for C_τ ∈ {50, 100, 500} (C_opt ≈ 70, unstable ≥ 80 for LS); Fig. 4.3.6 L2/H1 error vs h (order 1 → 1.5, with/without shock layer); Fig. 5.2.1; Fig. 5.3.1 C_f, C_h consistent vs classical vs Carter | **medium**: the steady fields and C_f/C_h are easy; the stability/Courant curves (Figs. 4.3.3–4.3.5) depend on S's M* and explicit algorithm (paper mode only, approximate) |
| S6 | 1D acoustic wave (§4.3.2) | [−λ,3λ]×(1 element), 400×1 squares (100 per λ) | ρ0 = c0 = 1, inviscid; IC (4.54)–(4.55): u1 = c0S, ρ = ρ0(1+S), p = ρ0c0²(1+S), S = (ρ0/1000)(1 − cos(2πx/λ)) on [0,λ] | boundary values = rest state; u2 = 0 | T = λ/c0; C_Δt = Δtc0/h ∈ {100, 50, 25, 12.5, 6.25, 2.5}; **S6a** constant-in-time, **S6b** linear-in-time; 1–5 passes | Fig. 4.3.8 (density at T, 4-pass linear-in-time LS); Fig. 4.3.9 error vs Δt/T; Table 4.3.1 temporal orders (linear-in-time Galerkin 1.96/2.28/2.41/2.40/2.35, GLS 1.41/1.99/2.35/2.33/2.23 for 1–5 passes; constant-in-time 0.83 Galerkin, 0.50 GLS); Table 4.3.2 explicit stability (optional) | **easy–medium**. IC ambiguities: the base pressure ρ0c0² gives c ≠ c0 unless p0 = ρ0c0²/γ; the S amplitude (max 2e-3) does not match Fig. 4.3.7 (max 1e-3) (**to verify**, Q6). Recommend p = ρ0c0²(1/γ + S) and report against the exact linear solution |
| S7 | Compression corner M = 3, 10°, Re = 16,800 (§6.1) | x ∈ [−0.2,1.8], height 0.575 above the wall, corner at x = 1; meshes (a) 104×39 = 4056, Δy_min = 6.47e-4, AR ≤ 26; (b) 4095 elements, Δy_min = 3.25e-4, AR ≤ 51 | as S5, but μ coefficient 0.00539 (Q1); θ_wall = θ_stag = 7.754e-4 | as S5 | steady; DC: not stated (DC-Quad assumed, Q2) | Fig. 6.1.3 fields (Mach max 4.04, ρ 0.41–2.47, p 0.07–0.42, θ 1.91e-4–7.75e-4 on 4056); Fig. 6.1.4 C_p, C_f, C_h vs Hung–MacCormack and Carter; Table 6.1.1: separation 0.88, reattachment 1.17 (4095 mesh; H–MC 0.89/1.18, Carter 0.84/1.22) | **medium–hard**: mesh grading law not given (rebuild from Δy_min, AR and Fig. 6.1.2); reference curves must be digitized |
| S8 | Holden M = 11.68, 15°, Re = 248,600 (§6.2) | x ∈ [−1.74, 28], y ∈ [0, 5.5] on the plate (adjusted past the corner), corner at 17.4; meshes 4056 and 14,144, parabolic in y, Δy_min 0.00562 / 0.00125; the finest only to height 4.5 | Sutherland 0.04428, 3.113e-5; θ∞ = 1.827e-5 (64.6 K); wall θ = 8.412e-5 | as S5, cooled wall | steady | Fig. 6.2.3 fields; Fig. 6.2.4 C_p, C_f, C_h vs Holden experiment (data not in the paper; digitize) | **hard**: strong shock, mesh rebuild, digitized experimental data, robustness (admissibility, R3) |
| S9 | Cylinder M = 0.01, Re = 100 (and 1000) (§6.3) | [−4.5,15.5]×[−4.5,4.5], D = 1 at the origin; 4936 bilinear elements, 5063 nodes (O-grid in a square block + Cartesian wake, Fig. 6.3.2) | ρ = u1 = 1, u2 = 0, θ = 24.92 (p = 7143); μ = 0.01; Pr 0.72 (**to verify**) | inflow ρ, u, θ (all 4); top/bottom u2 = τ12 = q2 = 0 + σ22; outflow τ12 = q1 = 0, σ11 = 7143; cylinder u = 0, q_n = 0 | **linear-in-time**, Δt = 0.1, 4 passes, LS without DC; max C_τ = 656 at t = 0; to t ≈ 100 | Fig. 6.3.3 streamlines (t = 10, 35, 65); Fig. 6.3.4 C_D, C_L vs t; period T = 6.4, **St = 0.156**; Re = 1000: St = 0.217; the 1436-element mesh fails to shed. Note C_D = ∫σ dφ/(πρu²) ≈ C_D,std/π (plot 0.43–0.51, **to verify**) | **medium–hard**: mesh rebuild, M = 0.01 conditioning, cost of the doubled system |

### 7.2 Hauke & Hughes
Every H case is run with **all four variable sets** (U, V, (ρ,u,T), (p,u,T)) unless noted, with
constant-in-time slabs, local time stepping and free-stream start (H p. 12).

| # | Case | Geometry / mesh | Parameters | BCs | Time / iteration | Compare with | Difficulty |
|---|---|---|---|---|---|---|---|
| H1 | Poiseuille (§5.1) | unit square, 4×5 | M = 0.1, Re = 10⁴ (channel width, centreline velocity) | walls u = 0, T = 0.25; inlet parabolic u, T; exit constant p | steady | Fig. 3: p max/min. Exact 71.0008/71.0000; V 71.0281/70.9890; U 71.0005/70.9883; (ρ,u,T) 71.0136/71.0000; (p,u,T) 71.0007/71.0000 | **easy**, but the scaling (ρ, p level 71.0 vs 1/(γM²) = 71.43, T = 0.25, which width/axis) is **to verify** (Q7) |
| H2 | 1D shock M = 2 (§5.2) | [−2.1,2.1]×[−0.1,0.1], 21×1 | as S2; T = 0.61941e-3 / 0.10453e-2 | inflow ρ, u, T; outflow T; u2 = 0 | 100 steps, CFL 1 | Fig. 4: ρ per variable set, shock fixed | **easy** |
| H3 | Oblique shock (§5.3) | as S3, 20×20 | T = 6.194e-4 | ρ, u, T at inflow and top; u2 = 0 wall; exit free | CFL 10, ~100 steps | Fig. 6 ρ at x = 0.9; Fig. 7 residual history (U oscillates) | **easy** |
| H4 | Flat plate M = 3, Re = 1000 (§5.4) | as S5, 112×64 (h = 0.0125) | as S5 | as S5; **U only**: ∂T/∂n = 0 at the subsonic exit | CFL 10 (U: 5), ~200 steps | Figs. 9–12 Mach/p contours; Fig. 13 C_p, C_f, C_h per set (V slightly worse C_p, C_f; U worse C_h); Fig. 14 residual to 1e-8 | **medium** |
| H5 | Compression corner M = 3, Re = 16,800 (§5.5) | x ∈ [−0.1,1.8]; y ∈ [0,0.575] for x ≤ 1, [tan10°(x−1), 0.575 + tan10°(x−1)] for x > 1; 104×39, Δy_min 6.47e-4, AR 26 (Fig. 16) | μ coefficient 0.00539; T∞ = 2.769e-4, wall 7.754e-4 | as S7 | CFL 10, ~500 steps | Figs. 17–20 (leading-edge over/undershoots; V best); Fig. 21 C_p, C_f, C_h; Fig. 22 residual | **medium** (same mesh as S7a; note H's domain starts at −0.1, S's at −0.2) |
| H6 | Double ellipse M = 8.15, α = 30° (§5.6) | HERMES double ellipse (geometry only in Fig. 23); 4448 elements, 2350 nodes (likely linear triangles) | ρ = 1, u = (0.8660254, 0.5), T = 3.731e-5; Euler; ν_HM, also 2× DC | all at inlet; none at exit; u·n = 0 on the wall | ~300 steps | Fig. 25 Mach contours (V vs (ρ,u,T)); Fig. 26 with 2× DC; Fig. 27 wall C_p; Fig. 28 residual (U stalls at 2 orders; U and (p,u,T) diverge without 2× DC) | **hard**: geometry must come from the external workshop definition (Q8); mesh rebuild |
| H7 | Driven cavity, incompressible (§5.7) | unit square; h = 1/20, 1/40; Re = 400 mesh refined at the top corners (Fig. 32) | Re = 1, 400; Pr = 1; incompressible EOS | u = 0 except top u1 = 1; reference T; p fixed at one node | steady; V and (p,u,T); τ H(54)/(55) and the diagonal versions | Table 1 (Re = 1, center ψ, ω; e.g. (p,u,T) h = 1/40: −0.100092, −3.34077); Table 2 (Re = 400; e.g. (p,u,T) h = 1/40: −0.113802, −2.30023; diagonal entropy τ fails: −0.059078, −1.55160); Ghia benchmark | **medium**: incompressible EOS, τ_inc, DAE start; Re 400 grading not given |
| H8 | Cylinder Re = 40, incompressible (§5.8) | as S9 mesh (4936 / 5063) | Re = 40, Pr = 1 | inlet u = 1, T = T0; top/bottom u2 = 0, τ12 = q2 = 0; exit p = 0, zero traction and heat flux; cylinder u = 0, q = 0 | steady; V and (p,u,T) | Table 3: wake length 2.10, separation 54.0° (both sets; experiment 2.13, 53.5°); Fig. 41 C_f | **medium** (shared mesh with S9) |
| H9 | Cylinder Re = 100, incompressible (§5.9) | as H8 | Re = 100 | as H8; start from uniform u, constant p | constant-in-time, **1-point quadrature**, 1 iteration per step; Δt ∈ {0.1, 0.05, 0.025} | Table 4 ((p,u,T): Δt = 0.025 → T = 5.825, St = 0.172; extrapolated T → 5.6); V: Δt = 0.025 → T = 6.025, St = 0.166; Figs. 42–47 | **medium**: transient incompressible; the ε-dependence is a solver artefact (§5, D3) |

### 7.3 Meshes
All S/H meshes must be **rebuilt**; none are distributed. Structured cases (S1–S6, H1–H4) use
`Mesh::MakeCartesian2D` (`mesh/mesh.hpp:896`) plus node moves (S3). The corners, Holden and the
cylinder are made with gmsh scripts in this directory (gmsh is installed at
`~/.local/bin/gmsh`), matching the element counts, Δy_min and aspect ratios. Grading laws are
fitted (geometric in y) and recorded. The cylinder mesh is shared by S9, H8 and H9; it can also be
compared with `miniapps/fluids/rbvms/von-karman-nurbs.mesh` (different domain).

---

## 8. Relation to the other reproductions and library items

### 8.1 What is shared
- **vapor:** same "rebuild Y_old from (elfun, elrate, dt) and use true jumps" pattern
  (`vapor/PLAN.md` §4b). Here it is BE (id 21) instead of midpoint (id 32), with the same
  solver-type assertion. Both use entropy variables, but vapor's are those of a van der Waals
  Korteweg fluid with a density slot (ρ, u/θ, −1/θ, V), while S's are ideal-gas V. The thermodynamics
  code is not shared (and no cross-directory includes are allowed). The design of `thermo.hpp`
  (pointwise functions + finite-difference unit tests) and the entropy monitor ∫H dΩ are copied.
- **RBVMS** (`rbvms-ls/`, `miniapps/fluids/rbvms/`): H's incompressible (p,u,T) limit with τ_inc
  H(44)–(54) is a GLS method on the same equations as RBVMS but with a different τ: H's τ_m uses
  min() of Δt, advective and diffusive scales, while `rbvms-ls/integrator.cpp:89–146` uses the
  Shakib/Tezduyar-style square-root sum with C_t/Δt² etc. Cross-check H8/H9 against the
  `miniapps/fluids/rbvms` von Kármán case on the rebuilt mesh. This is a sanity check, not part of
  the reproduction. The overview's D2 conclusion (no consistent start for DAEs) carries over.
- **kdvns, cahnHilliard:** nothing beyond the solver policy.

### 8.2 New library items (following the overview's testing policy)
- **Prerequisite: L0** (unmerged branch `add-time-dep-nlform-gradfix`) must be merged into
  `alpha`/`tudship`. It fixes the attribute markers and boundary-face loop bounds used by all BC
  integrators here, and the block `GetGradient` needed for option B. L1–L3 are not needed.
- **L4: consistent boundary flux / boundary reactions for `TimeDepNonlinearForm`** (and a pointwise
  version for the block form). API sketch: `GetBoundaryReaction(const Vector &dx, Vector &r)`
  returns the residual with the essential lists emptied, as a full nodal vector. Plus a helper that
  divides by the lumped boundary mass to give nodal fluxes, and a per-attribute sum (the existing
  block behaviour). Fix the non-block `ConservativeFlux` to return the per-attribute sums like the
  block one.
  - *Unit tests* (`[BdrReaction]`): Poisson with a known solution, where the nodal flux converges to
    ∂u/∂n at the expected rate and the per-attribute sum equals ∫ f (global balance) to round-off;
    serial and `[Parallel]`; block and non-block agree.
  - *Sample run:* ex50/ex51 option `-flux` printing the boundary reactions, registered in both
    build systems.
- **L6 (optional; decide after the directory version works): nonlinear nodal constraints for
  `(TimeDep)NonlinearForm`**, i.e. dependent dofs V_c = φ(V_f; g) at a node with the Sᵀ R, SᵀJS
  transformation (S §5.1). A generic version would be a constraint callback on the form. Start
  directory-local (§6.1); promote only if another user appears.
  - *Unit tests:* a linear φ reproduces standard Dirichlet elimination; a nonlinear φ gives a
    Jacobian that matches finite differences.
  - *Sample run:* an example with a nonlinear boundary relation.
- Not library work: τ/DC, variable sets, local time stepping, meshes. These are directory code.

---

## 9. Code layout (this directory, `rbvms-ls` layout)

**One physics implementation (G1, decided 2026-12-22; overview §8).** The physics lives only in pointwise functions in `qf_shakib.h`, which follow the rules of overview §8 G1. They are GPU-compilable C (no MFEM classes, no allocation), take point values, physical gradients (and Hessians for the viscous terms in the LS operator, if used), rate, t, dt and geometry data, and return the coefficients of the test functions plus the pointwise tangent. `integrator.cpp` only maps shape functions, calls these functions and tests; it holds no physics. The libCEED QFunction of the GPU job calls the same header. Add a unit test of the tangent against finite differences at a point. `gas.hpp`, `varset`, `tau` and `dc` are pointwise and become this layer, in the same style (fixed-size 5×5 arrays; the Denman–Beavers iteration with a fixed maximum number of iterations). The boundary-flux integrator gets its own pointwise boundary function. The entropy-variable constraint transformation Sᵀ R, Sᵀ J S (§6.1, L6) acts per node, not per quadrature point. It stays outside the pointwise layer, and the GPU job applies it at the dof level. E1 (H(div) velocity) on the GPU needs a NURBS H(div) libCEED basis, which comes later.

- `CMakeLists.txt` (add_mfem_miniapp, smoke test via `add_test`).
- `shakib.cpp`: driver. Options: variable set (`-vars V|U|rho|p`), slab type (`-slab const|linear`),
  steady/transient, local time stepping and target C_τ, DC type (`none|lin|quad|mallet|hm|min`),
  τ type (`hm|gen|inc|incdiag`, `gen` with the Denman–Beavers inverse square root), Newton mode
  (`--nl newton|paper|pmc`, `--nl-passes N`), DC zeroth-order term (`--dc-zeroth-order 1|0`),
  quadrature (2×2 | 1-pt). It asserts ODE id 21.
- **Spaces per field from the start (for E1, §12):** u, p, T each get their own
  `FiniteElementSpace` (one block each in `BlockTimeDepNonlinearForm`), and every integrator takes
  the per-block `FiniteElement`s and evaluates u through a small interface (scalar-vdim H1/NURBS or
  H(div) with `CalcPhysVShape`/`CalcPhysDVShape`). Options `--vel-space h1|hdiv`,
  `--temp-space pressure|velocity`; in the reproduction all are the same equal-order space and
  only `-vars p` (Y = (p, u, T)) supports `hdiv`.
- `gas.hpp`: ideal gas and incompressible EOS; U(Y), Y(U), α_p, β_T, Sutherland.
- `varset.hpp/.cpp`: one class per variable set providing U(Y), U_,Y = A0, F_i, A_i, K_ij, V(Y),
  V_,Y, Y_,V, A0^DC; generated or checked against automatic differentiation (`mfem::future::dual`,
  `linalg/dual.hpp`, or finite differences in tests).
- `tau.hpp/.cpp`: S(3.35), S(3.36)–(3.45) with the α_sn = 0 simplification, H(44)–(59), and the 1D
  model τ's.
- `dc.hpp/.cpp`: DC-Lin, DC-Quad (with S's zeroth-order term, flag), Mallet/HM, min.
- `integrator.hpp/.cpp`: `SlabConstIntegrator` S(4.23)/H(14), `SlabLinearIntegrator` S(4.49),
  S(4.53) (block); residual and exact Jacobian; low-order 𝓛 S(4.10).
- `boundary.hpp/.cpp`: boundary-flux integrator with natural data S(5.32)–(5.39); entropy-variable
  constraint table and S-transformation S(5.9), S(5.19), App. B; consistent and classical wall
  fluxes.
- `monitor.hpp/.cpp`: steady residual (and the Ã0⁻¹ norm), entropy ∫H, mass/energy balance,
  C_p/C_f/C_h extraction, C_D/C_L, separation points, line cuts.
- `meshes/`: gmsh `.geo` for S7/H5, S8, S9/H8/H9, H6; generators for the Cartesian cases.
- `run/`: one script per case (S1–S9, H1–H9), and `reference/` with values from §7 and digitized
  curves.

Unit tests (directory, Catch2-style or a test driver):
1. U ↔ V and U ↔ Y round trips.
2. A0, A_i, K_ij vs finite differences, for every variable set.
3. Symmetry/positivity of Ã0, Ã_i, K̃.
4. Cross-set invariance: for the same physical state, the Galerkin residual of every set is the
   same after the change of test basis.
5. τ: S(3.29) vs S(3.35) and the 1D limits S(3.52)–(3.59).
6. Integrator Jacobian vs finite differences (constant and linear slabs).
7. Option B with Ṽ ≡ V equals option A.
8. BC S-transformation vs finite differences.

---

## 10. Risks and open questions

**Decisions needed from the user (Q):**
- **Q1** S7 viscosity: use H's 0.00539 (consistent with Re = 16,800) instead of S's printed 0.0906.
  *Recommended: yes.*
- **Q2** DC operator for S7/S8 (not stated). *Recommended: DC-Quad* (S's stated preference).
- **Q3** τ: implement S's Hughes–Mallet τ with α_sn = 0 numerically (eigen-decomposition), as
  the reproduction τ; keep S(3.35) as an option. Direction s at u = 0: global x.
- **Q4** S's DC zeroth-order term (V·Ã0V and N_aÃ0V in S(4.23)–(4.24)): keep it literally
  (*recommended*, with s0 = 0 as S states), or drop it as in H(5)? It makes the S DC depend on s0.
- **Q5** H compressible τ̃ = S's Hughes–Mallet τ (not written in H). *Recommended: yes.*
- **Q6** S6 initial pressure and amplitude (p0 = 1 vs 1/γ; S amplitude vs Fig. 4.3.7).
  *Recommended:* p = ρ0c0²(1/γ + S), compare normalized errors.
- **Q7** H1 Poiseuille scaling (ρ, pressure level 71.0, which coordinate is the channel width).
  The paper's data are incomplete; reconstruct ρ = 1, p_exit = 71.0, T from p = ρRT, and accept
  some mismatch in absolute levels.
- **Q8** H6 double-ellipse geometry: needs the external HERMES/INRIA workshop definition. Is
  fetching it acceptable, or should H6 be dropped/deferred?
- **Q9** λ = −2μ/3 and Pr = 0.72 for the S cases (not stated in S).
- **Q10** "Paper mode" for transient tables (fixed passes with the exact tangent) as the stand-in
  for S's predictor multi-corrector, recorded as deviation **D3**.

**Decisions (user, 2026-12-21):**
- **Q1:** use Hauke's Sutherland coefficient 0.00539 for S7 (Re = 16,800).
- **Q2:** DC-Quad for S7/S8 (Shakib's stated preference).
- **Q3:** reproduction τ = the Hughes–Mallet τ with α_sn = 0 (S(3.36)–(3.45)), as the paper
  states all its results use it (S p. 156). It needs the **eigenvectors** of τ_adv (in the Ã0
  metric), because the coth correction S(3.41) is applied per mode, so it is computed with a
  symmetric eigensolver on L⁻¹(·)L⁻ᵀ, L Lᵀ = Ã0. Add the general τ S(3.35) as an option
  (`--tau general`), computed with a **Denman–Beavers** (Newton-type) inverse square root, which
  S p. 155 explicitly allows ("iteratively by using some form of Newton's algorithm"): symmetrize
  with L, iterate on the SPD matrix L⁻¹ M L⁻ᵀ, transform back. Guard: S(3.35) takes the root "on
  the nondegenerate part"; Denman–Beavers needs a nonsingular matrix, so for steady runs (time
  term 0) at stagnation points regularize with a small multiple of the largest eigenvalue or fall
  back to the eigensolver, and test both paths against each other on nonsingular samples.
- **Q4:** keep Shakib's DC zeroth-order term by default, with a CLI flag to switch it off
  (`--dc-zeroth-order 1|0`, default 1 = Shakib; 0 = Hauke H(5)).
- **Q5:** Hauke's compressible τ̃ = Shakib's Hughes–Mallet τ.
- **Q6:** S6 initial condition p = ρ0c0²(1/γ + S); compare normalized errors (see §7.1, S6).
- **Q7:** reconstruct the H1 Poiseuille data (ρ = 1, p_exit = 71.0, T from p = ρRT) and document
  the reconstruction.
- **Q8:** H6 (double ellipse) is **deferred**: kept in the plan, not scheduled.
- **Q9:** λ = −2μ/3, Pr = 0.72 for the S cases.
- **Q10:** the default nonlinear solve is **full Newton to convergence** (exact Jacobian, residual
  tolerance), which gives the true solution of the discrete equations. Paper mode (fixed number
  of passes) is an option for the transient tables and convergence-history plots (deviation D3).
  Optionally a third mode with S's approximate tangent M* (non-integrated-by-parts convective
  term, no boundary terms) to follow S's iterates more closely. CLI: `--nl newton|paper|pmc`,
  `--nl-passes N`.

**Risks:**
- **R1 (admissibility):** V requires V5 < 0 (θ > 0) and finite ρ. Newton overshoots at strong
  shocks (S8, H6, the corner leading edges) can leave the admissible set. The papers mention no
  safeguard; a damped/limited Newton update would be a recorded deviation (as overview R3). The
  primitive sets are more forgiving (H reports divergence for U and (p,u,T) in H6).
- **R2 (conditioning):** M = 0.01 (S9) and the incompressible runs (H7–H9) are badly conditioned
  (H §4 Remarks 1–2: nodal blocks not positive-definite; zero-velocity start breaks the LU). The
  preconditioner work is in scope (solvers may differ), but it may dominate the effort. Start from
  a small nonzero velocity if the block factorization fails, as H suggests.
- **R3 (missing data):** mesh grading laws (S7, S8, H5, H7 Re = 400), the S9/H8 mesh topology,
  the H6 geometry, the digitized reference curves (Carter, Hung–MacCormack, Holden, Ghia,
  Coutanceau–Bouard). Comparisons on rebuilt meshes are expected to match qualitatively and to
  within a few percent in integral quantities (separation points, St), not bitwise.
- **R4 (parts that cannot be read reliably):** S(A.8)–(A.29) entries; S(4.34) u_τ; S(3.12)'s
  τ-norm of a stacked vector; S(5.9) ρ/p lines. Mitigated by deriving every matrix from U(Y), F,
  F^d with automatic differentiation, and by checking against the legible entries.
- **R5 (local coordinates):** the [−1,1] convention enters τ and the DC; a factor-2 error would
  silently change the stabilization. Pin it with the 1D test S1 (nodally exact τ_opt
  superconvergence) and a 2D patch test.
- **R6 (cost):** S9 with the doubled system (2×4 dofs per node, ~5000 nodes) is small; all cases
  are 2D with ≤ 15k elements. Cost is not a concern; robustness is.

---

## 11. Order of work
Library first: merge **L0**. Then, in this directory:
1. `gas.hpp`, `varset` for V and (p,u,T) (later U and (ρ,u,T)), with unit tests 1–4.
2. `tau` + **S1** (1D scalar model: τ_opt nodal exactness, Figs. 3.3.2–3.3.3 slopes). This pins
   the ξ ∈ [−1,1] convention.
3. Constant-in-time integrator (option A) with exact Jacobian and FD check; boundary-flux integrator;
   simple Dirichlet BCs in (p,u,T).
4. **S6a** smooth 1D acoustic wave (inviscid, no shocks, constant-in-time): checks the transient
   path and the first-order rate (Table 4.3.1, bottom rows).
5. **S2/H2** (1D shock, conservation), then **S3/H3, S4** (DC operators).
6. Entropy-variable essential BCs (S §5.1 transformation), with FD tests.
7. **S5/H4** flat plate: viscous terms, local time stepping, consistent fluxes (L4), Fig. 5.2.1.
8. **H1** Poiseuille (all four sets), **S7/H5** corner (mesh), the variable-set comparison plots.
9. Option B (linear-in-time block integrator), **S6b** (Table 4.3.1 top rows, Fig. 4.3.9),
   then **S9** cylinder (mesh, M = 0.01).
10. Incompressible EOS + τ_inc: **H7** cavity, **H8**, **H9** cylinder.
11. Stretch: **S8** Holden, **H6** double ellipse (after Q8).

Smoke test for `add_test`: S2 on 39×1 for 20 pseudo-steps; check that the shock does not move and
the residual decreases.

---

## 12. Extension E1 (requested 2026-12-21): separate velocity and thermodynamic spaces, NURBS H(div) velocity

**Goal.** Choose the velocity space independently of the thermodynamic fields; in particular
NURBS H(div) velocity with the compatible scalar NURBS space for pressure, so that the discrete
velocity is exactly (pointwise) divergence free in the low-Mach / incompressible limit. This is an
**extension**, not part of the faithful reproduction (the papers use one equal-order H1 space for
all variables). But the code is laid out for it from the start (§9): every field gets its own
`FiniteElementSpace` and the integrators take per-block `FiniteElement`s.

**Prior art in this fork:** `rbvms-ls-hdiv` (worktree `/hdd/ido/fork/wt/rbvms-ls-hdiv-dev`,
`rbvms-ls/rbvms-ls-hdiv.cpp`, `integrator_hdiv.*`) and `miniapps/nurbs/nurbs_stokes.cpp`:
`NURBS_HDivFECollection(order, dim)` for u and `NURBSFECollection(order)` for p (same `order`,
div V_h = Q_h), no PSPG, grad-div kept, normal velocity strong, tangential velocity by Nitsche,
`CalcPhysVShape`/`CalcPhysDivShape`/`CalcPhysDVShape` for the velocity. Reuse its patterns.

**1. Variable set: primitive Y = (p, u, T) only.** Entropy variables (V2..4 = u/T) and conservation
variables (ρu) do not contain u as a separate unknown, so they cannot put u alone in H(div). Hauke
& Hughes' variable-set-general GLS (§2.4) in (p, u, T) is the base; it is also the set H shows to
have a well-defined incompressible limit.

**2. Spaces (CLI):**
- `--vel-space h1|hdiv` (default h1 = the reproduction).
- hdiv: u in `NURBS_HDivFECollection(k)`, p in `NURBSFECollection(k)` (forced: the compatible
  space).
- Temperature: `--temp-space pressure|velocity`. Default `pressure`: T in the same space as p
  (one "thermodynamic" space; the equation of state ρ(p, T) and the continuity residual use the
  same space). Option `velocity`: scalar NURBS of degree k+1 (the velocity's normal degree), for
  better accuracy of heat transport. Neither choice affects the divergence property (point 3).
- For k = 1 the pressure space is C⁰ linear: second derivatives vanish, so the diffusive part of
  the strong residual is lost for fields in that space; prefer k ≥ 2.

**3. Why the divergence is exact.** The continuity equation is tested with all q ∈ Q_h = div V_h.
Written for an ideal gas, it reads (1/p)Dp/Dt − (1/T)DT/Dt + div u = 0, so the discrete
equation gives div u_h = Π_Q[(1/T)DT/Dt − (1/p)Dp/Dt] pointwise (Π_Q = L² projection onto Q_h). In
the isothermal low-Mach limit the right-hand side vanishes and div u_h ≡ 0 pointwise. With heat
addition, div u_h equals the projection of the thermal expansion exactly. For the conservative
continuity form (ρ_t + div(ρu), H's globally conservative choice), the identity holds in the
limit ρ → const; with variable ρ it is (q, ρ div u_h + …) = 0, which is not a pointwise statement.
Plan: implement the conservative form (mass conservation) and, as an option, the
non-conservative pressure form above; compare.

**4. Stabilization must not touch the continuity equation (the essential change; deferred as research, user 2026-12-21).** H's τ is a
full matrix coupling all equations, and the least-squares term (𝓛ᵀW, τ Res) adds τ-weighted terms
tested with ∇q to the continuity equation (PSPG-like). Those terms make div u_h ≠ Π_Q(…) and
destroy exactness. With the inf-sup stable H(div)/Q_h pair they are not needed. So in hdiv mode:
- drop all least-squares and DC contributions in the continuity (q) test row;
- keep SUPG/GLS and DC in the momentum and energy rows, and grad-div (tested with div w), which
  does not affect the continuity equation;
- as rbvms-ls-hdiv does. Recorded as part of E1, not a reproduction deviation.

**5. Boundary conditions.** Normal velocity strong (H(div) dofs); tangential velocity (no-slip)
weakly by Nitsche (symmetric, penalty ~ (k+1)²/h, as rbvms-ls-hdiv). Multi-patch meshes: the
tangential velocity is discontinuous across patch interfaces, so the viscous term needs an
interior-penalty (SIPG) face term there. The far-field/characteristic BCs of §6 apply to p and T
as before and to the normal velocity.

**6. Missing pieces (possible library items).**
- **Second derivatives of H(div) shape functions** (Piola-mapped Hessians, `CalcPhysVHessian`) do
  not exist in MFEM. The GLS strong residual needs div(σ(u)) (viscous term). Options: (a) drop the
  viscous term from the strong residual in hdiv mode (common, consistent for k = 1, a small
  consistency error otherwise; record it); (b) library item **L5** (job `library-jobs/L5.md`, branch `nurbs-hdiv-hessian`, started 2026-12-21): physical Hessians of
  NURBS H(div) shapes, including the geometry terms, with unit tests against finite differences.
  Start with (a), do (b) when the convergence study shows the effect.
- **Parallel:** rbvms-ls-hdiv is serial because `ParFiniteElementSpace` did not support NURBS
  H(div). Check whether the merged `vfe-nurbs-par` in alpha (and the `rbvms-ls-hdiv-par-dev`
  worktree) has changed this before planning parallel runs.
- **Periodic H(div):** L2 covers scalar NURBS spaces only. Smooth periodic H(div) would need the
  same layer identification per vector component, which is an extension of L2 (not needed for the
  shakib cases).

**7. Tests and cases for E1.**
- Unit: div u_h at round-off (‖div u_h‖_∞ ~ 1e-12) for an incompressible run; the identity
  div u_h = Π_Q(rhs) for a thermally driven run.
- Low-Mach sweep: H7 (driven cavity) at M = 0.1, 0.01, 0.001 in hdiv and h1 mode; report
  ‖div u_h‖, the Ghia comparison, and Newton/GMRES behaviour (H(div) pairs are inf-sup stable, so
  the pressure block conditioning at M → 0 should improve versus equal-order GLS).
- H8/H9 cylinder (incompressible) in hdiv mode against the h1 reproduction and the references.
- Convergence on a smooth manufactured low-Mach solution, k = 2, 3, both T-space options.

**Status (user, 2026-12-21):** the space choice (points 1–2, 5) is wanted; point 4 (a
continuity-row-free stabilization that keeps div u_h exact) is research for later. Until then hdiv
mode runs with the papers' full τ, so div u_h is not exactly Π_Q(…); report ‖div u_h‖ as a
diagnostic.

**Order:** after the h1 reproduction of H7 works (§11), because hdiv mode reuses all of it and
changes only spaces, the continuity-row stabilization and the BCs.
