# Review: mfem/split-intrules-dev
Base: master @ b4e31481f; own commits: 4 (fefe22942..bf03cfbb7); size: 4 files, +471/-0.
Purpose: add `IntegrationRules::GetSplitRule(geom, order)`: simplex rules mapped onto a
symmetric split of segment (2), square (4 triangles) and cube (24 tets), for integrands that
are piecewise polynomial on the sub-simplices (split linear elements, later branches).
Verdict: ready (small, correct, well tested and documented; only nits)
Counts: bug 0, should fix 0, nit 4

Checked: astyle 3.1 clean (intrules.cpp/hpp, test_intrules.cpp). Unit tests built and run
(serial, debug), together with branches 2-4: `[SplitRules]` passes. Weights sum to the
reference volume and the rule is symmetric (both tested). Exactness for piecewise polynomials
is tested with max-norm monomials that kink on the sub-simplex faces. Ownership: the split
arrays are deleted in the destructor even when `own_rules` is false (correct, they are always
generated here). Locking: the sub-rule is fetched before taking the lock, so for segments
there is no self-deadlock (fem/intrules.cpp:1410-1416 @ bf03cfbb7).

## Bugs
none

## Should fix
none

## Nits
### N1. Duplicate rules per order
fem/intrules.cpp:1418-1422 @ bf03cfbb7 — `Get()` lets several orders share one rule (e.g.
orders 2 and 3 on triangles), but `GetSplitRule` builds a new copy for each `Order`. So
`GetSplitRule(SQUARE,2)` and `(SQUARE,3)` are identical but separate objects. This is
harmless (only memory), but you could store the rule under every order in
`[Order, sub_ir.GetOrder()]`. `DeleteIntRuleArray` already handles shared pointers.
### N2. No default case in the switch
fem/intrules.cpp:~1383-1404 @ bf03cfbb7 — with an out-of-range int `GeomType`, `ir_array`
stays NULL and is then dereferenced. `Get()` has the same pattern, so this follows existing
code. A `default: MFEM_ABORT` would cost nothing.
### N3. The Doxygen could say exactness is in reference coordinates
fem/intrules.hpp (GetSplitRule doc) — "exact for products of shape functions" holds in
reference space. On non-affine (bilinear/trilinear) elements, the integrand also contains
det J (and J^{-1}) and is not piecewise polynomial. One sentence would help.
### N4. Duplicated split geometry
The split geometry (vertices of the 24 tets) is coded again in fem/fe/fe_split.cpp and in
`LinearCutIntRules::SetSplit` (later branches). A shared helper (e.g. a static
`Geometry`-level function that returns the sub-simplex vertices) would keep the three
consistent. This matters more for the later branches.

## Names
| current | suggested | reason |
|---|---|---|
| `SplitIntegrationRule` (static) | `MakeSplitIntegrationRule` | it allocates and returns an owned rule; the verb makes that clear |

## Good
- Clear Doxygen. It explains why the rule must be set explicitly with SetIntRule, and the
  single-geometry limitation.
- Strong tests: exactness on kinked functions, symmetry, caching, GLL closed rules, and
  rejection of prisms and pyramids.
- Thread-safety handled like `Get()`.

## Notes / open questions
- With closed 1D rule types, the split segment rule has two coincident points at x=1/2
  (documented, tested).
