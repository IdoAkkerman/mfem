# Review: nurbs-hdiv-hessian
Base: origin/alpha @ edf39a4fa; own commits: 6 (18ce6f02c..1a22511df, linear);
size: 8 files, +1777/-161 (906 of them the new test file).
Purpose (job L5): clean up the scalar `CalcPhysHessian`/`CalcPhysLaplacian`, fix NURBS
H(div) `CalcPhysDVShape` on curved geometry (full Piola derivative), add d³x/dξ³
(`CalcD3Shape`, `ElementTransformation::ThirdDerivative`), and add reference and physical
vector Hessians (`CalcVHessian`, `CalcPhysVHessian`) for NURBS H(div).
Verdict: **ready after small fixes**. The math is correct (I checked every formula by hand)
and the tests are strong. Missing: a CHANGELOG entry for the new API and the intended
change in results, and the unit test prints to stdout.
Counts: bug 0, should fix 2, nit 7

## Bugs
None found.

What I checked (observations, confidence high):
- Scalar chain rule, `PhysHessianFactors` / `RefToPhysHessian` (fe_base.cpp @ d6ed05fe1):
  d²u/dx_k dx_l = Σ_ab J⁻¹_ak J⁻¹_bl (Ĥ_ab − Σ_c ∂_c û Γ_c,ab), with Γ = J⁻¹ d²x. This
  matches the derivative of J⁻¹ (−J⁻¹ ∂J J⁻¹). For packed off-diagonal entries the
  coefficient is symmetrised (`c += Jinv(b,k)*Jinv(a,l)`), which is right because h[ab]
  stands for both ab and ba. The Laplacian weights (doubled off the diagonal) and
  `t[c] = Σ w Γ_c` are consistent with the Hessian.
- Affine shortcut `IsAffine` (|Γ| ≤ 16 eps): both paths give the right answer, so the
  shortcut only affects speed. A false "non-affine" (e.g. an affine high-order mesh far
  from the origin) only costs time; a false "affine" drops a term of relative size
  ≤ 16 eps. This is an improvement over the old absolute thresholds 1e-10 / 1e-20.
- Piola gradient `PiolaFactors::RefGrad` (8e5e96d9c): ∂_b(sJv) with ∂_b s = −s g_b,
  g_b = J⁻¹_ai ∂_b J_ia (Jacobi's formula). `Trans.Weight()` is the signed det J when
  dim == space dim, so s carries the sign correctly.
- Second Piola derivative `RefHessian` / `InitSecond` (1a22511df):
  ∂_bc s = s(g_b g_c − ∂_c g_b) and ∂_c g_b = J⁻¹_ai ∂_bc J_ia − tr(J⁻¹∂_cJ J⁻¹∂_bJ).
  `M[c][a][f] = (J⁻¹ ∂_c J)_af` and `v -= M[c][a][f]*M[b][f][a]` is that trace. d²P has
  all four terms. The scalar chain rule is then applied per component, with g = du[i].
- In-place reuse in `CalcPhysVHessian_RT`: `RefHessian` reads row nd of `vhessian` for all
  components before anything is written back. Safe.
- Quotient rule in `NURBSFiniteElement::CalcRationalD3` (0848d261b): the 8 terms of
  (RS)_abc = W_abc are all there. In 1D/2D the unused directions loop once with index 0.
- `KnotVector::CalcDnShape(…, 3, …)` on degree 1/2 knot vectors (affine NURBS meshes): I
  traced the loop bounds. No out-of-range `ndu` access happens for n > p, and the final
  factor Π(p−k) is 0, so it returns 0 as it should.
- `vshape`/`tshape` members: sized in the ctor / `SetOrder()` (fe_nurbs.cpp `SetOrder`
  sets `vshape.SetSize(dof, dim)`). `MFEM_THREAD_SAFE` locals are declared in every new
  routine.
- Ran `./unit_tests "[PhysHessian]"` from the author's existing build at 1a22511df
  (/hdd/ido/fork/tudship-wt/nurbs-hdiv-hessian-build): all passed (14700 assertions,
  5 test cases), 0.5 s. astyle 3.1 with config/mfem.astylerc: all 6 changed source files
  unchanged.

## Should fix
### S1. No CHANGELOG entry, although behaviour changes and public API is added  (rule: CONTRIBUTING / A-section "CHANGELOG")
None of the 6 commits touches CHANGELOG. Two things need one:
- New public API: `FiniteElement::CalcD3Shape`, `CalcVHessian`, `CalcPhysVHessian`, and
  `ElementTransformation::ThirdDerivative`.
- Intended changes in results that are not opt-in: (a) NURBS H(div) `CalcPhysDVShape` on
  curved meshes, which changes `VectorFEDiffusionIntegrator`, the DG variants and
  rbvms-ls-hdiv (L5-REPORT: disc error 3.3% → 1e-4); (b) `CalcPhysHessian` no longer
  drops the geometric term below the old absolute threshold (ex42 changes at 1e-6).

Users need to read about (a) in the CHANGELOG.

### S2. The unit test prints to stdout on every run
tests/unit/fem/test_physhessian.cpp:498, 570, 677, 739, 879-888 @ 1a22511df print
unconditionally with `std::cout`, on every GENERATE combination: about 100 lines per
`unit_tests` run. MFEM unit tests are normally silent, and the values are already captured
with `CAPTURE`. Remove the prints, or put them behind a `verbose` flag or `INFO(...)`.

## Nits
### N1. Duplicated packed-index helpers
- fe_base.cpp has `sym_i`/`sym_j`, `SymIndex` and `SymIndex3`.
- fe_nurbs.cpp `CalcRationalD3` (0848d261b) builds its own `t2`/`t3` tables and a `p2`
  lambda with the same formula as `SymIndex`.
- `SymIndex3` is a linear search over the triples, called dim⁴ times per point in
  `InitSecond`. This is cheap, but a 3×3×3 lookup table built once (or shared with
  `CalcRationalD3`) would be clearer.
### N2. `RefGrad` duplicates the first half of `RefHessian`
fe_base.cpp `PiolaFactors::RefGrad` vs `RefHessian` @ 1a22511df: the du loop is the same
code. `RefHessian` could call `RefGrad`, or both could share a helper computing P, dP.
### N3. Small local oddities in `CalcPhysDVShape_RT` (fe_base.cpp @ 8e5e96d9c)
- `const int D = dim;` is only an alias.
- A local `real_t s` in the k loop has the same name as `pf.s` (= 1/det J) with a different
  meaning. Rename it to `sum`.
### N4. Inconsistent abort messages
`CalcD3Shape`'s default names the geometry and order, while the new `CalcVHessian` /
`CalcPhysVHessian` defaults say only "method is not implemented for this class"
(fe_base.cpp @ f3745fca3, 1a22511df). Pick one style (C5).
### N5. Overrides are re-documented (B20)
fe_nurbs.hpp @ f3745fca3 and 1a22511df: the NURBS_HDiv2D/3D overrides of `CalcVHessian`
and `CalcPhysVHessian` repeat the base documentation. A one-liner "see
FiniteElement::..." is enough, or drop it.
### N6. `CalcRationalD3(int dim, …)` takes `dim` although `FiniteElement::dim` is a member
fe_nurbs.hpp @ 0848d261b. Passing it is redundant and invites a mismatch.
### N7. Notation of the layout differs between headers
eltrans.hpp `ThirdDerivative()` doc writes the 2D layout as {aaa, aab, abb, bbb}, while
fe_base.hpp `CalcD3Shape` writes {u_xxx, u_xxy, …}. Use one notation.

## Names
| current | suggested | reason |
|---|---|---|
| `IsAffine(dim, Gamma)` (anon. ns) | `IsAffineToRoundoff` | it is a round-off test on Γ, not a geometric property |
| `PiolaFactors::InitSecond` | `InitSecondDerivatives` | "Second" alone is unclear |
| `CalcD3Shape` | keep (or `CalcThirdDerivatives`) | matches `KnotVector::CalcD2Shape/CalcDnShape`; the author lists it as open |
| `d3_1d` (member) | `shape1d_d0_3` or `bspline1d` | holds 1D values and derivatives of orders 0-3, not only third |

`ThirdDerivative()`/`THIRD_DERIV_MASK`, `CalcVHessian`/`CalcPhysVHessian`, and
`CalcPhysDVShape_RT`/`CalcPhysVHessian_RT` follow the existing `Hessian()`/`CalcHessian`/
`CalcVShape_RT` names: fine.

## Good
- Tests-first commit with recorded failures, then `[!mayfail]` removed by the fixing
  commits. The FD tests use physical coordinates (inverse map) and check scale invariance
  (1e-4, 1e4). The report also describes a mutation check (d³x set to 0) showing that the
  test detects the third-derivative term.
- The scalar cleanup is faster (1.4-4.5×), drops the per-call 4-tensor inversion and the
  scale-dependent thresholds, and keeps the API and packed layout.
- The derivations are written as comments next to the code (fe_base.cpp `RefHessian`,
  `InitSecond`, `CalcPhysDVShape_RT`), so the formulas can be checked.
- `EvalThirdDerivative` is virtual but not pure, with an aborting default, so external
  `ElementTransformation` subclasses still compile.
- Test registered in tests/unit/CMakeLists.txt; the makefile globs `*/*.cpp`.

## Notes / open questions
- `CalcPhysVHessian` works only on NURBS geometry: `CalcD3Shape` aborts for every
  non-NURBS element. This is documented in the eltrans.hpp / fe_base.hpp docs. It is
  enough for NURBS H(div), which always lives on NURBS meshes.
- Pre-existing, outside this branch: `NURBS_HCurl2D/3DFiniteElement::CalcPhysDVShape` has
  the same affine-only formula that H(div) had (also listed in L5-REPORT). It should be a
  follow-up item.
- `d3_1d` adds 12 `Vector`s to every NURBS element, H(div)/H(curl) included. This follows
  the existing mutable-scratch style of fe_nurbs, so it is not a concern.
