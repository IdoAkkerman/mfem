# Review: mfem/rbvms-ls-hdiv-split-dev
Base: mfem/rbvms-ls-hdiv-dev @ 855321371, with mfem/split-cut-intrules-dev (b6ae78162)
merged in c53ab86d3. Own commits: 5 (05f4da6af..1d6d4c1fd) + merges c53ab86d3 and
769bdd824. Both merged without conflicts; `git show --cc` is empty for both.
Size: 6 files, +741/-8.
Purpose: rbvms-ls-hdiv with the level set in a split linear space (H1Split or
H1SplitReduced). The RBVMS, weak-BC, redistancing and volume integrals can use
`IntRules.GetSplitRule()`.
Verdict: ready after small fixes. The code is correct, but the rule order is
computed from the H(div) element order, which is one higher than the comment
assumes. The rules are therefore larger than needed, and the README cost
figures are wrong.
Counts: bug 0, should fix 3, nit 3

## Bugs
None found.

## Should fix
### S1. Split/standard rule order uses `GetOrder()` of the H(div) element (k+1), not k  (confidence: high; verified: yes, small test against the split-cut-intrules-dev build)
`rbvms-ls/integrator_hdiv.cpp:39-43 @1d6d4c1fd` (`GetRule`, later
`GetSplitRuleOrder`) gets `p = el[0]->GetOrder()`. For
`NURBS_HDiv2DFiniteElement` that is `max(orders)+1` (`fe_nurbs.cpp:609`).

The comment reasons about a mass integrand of degree 2p+2 in one direction and
2p in the others, which holds for p = k (the knot order). With `-o 1` on
square-nurbs I measured:

| rule | order used | points | needed (from the comment) |
|---|---|---|---|
| standard | 2·2+2 = 6 | 16 | order 4 → 9 |
| split | 2·2·2+2 = 10 | 100 | order 6 → 48 |

So both rules over-integrate. The split rule costs about 2× more than its own
design intends (100 vs 48 points).
- Fix: pass the scalar order (`el[1]->GetOrder()`, the pressure, = k), or use
  `GetOrder()-1` for H(div).
- The standard path in rbvms-ls-hdiv then changes too. Do it on purpose and
  rerun the cases.

### S2. The README cost figures do not match the code
`rbvms-ls/README.md:194 @1d6d4c1fd`: "48 points per element instead of 9, and
a time step costs about 5 times as much". As measured in S1, the code uses 100
and 16 points. Either fix S1, which makes the README right, or update the
numbers and rerun the timing.

### S3. A copy of rbvms-ls-hdiv.cpp with about 46 lines changed
`rbvms-ls-hdiv-split.cpp` (656 lines) differs from `rbvms-ls-hdiv.cpp` only
in:
- the level-set collection;
- `--reduced`;
- three `UseSplitRule`/`SetIntRule` calls;
- the dist rule.

A `--level-set nurbs|split|split-reduced` option in rbvms-ls-hdiv would
remove the whole file. Every issue of the hdiv driver (tau_ls units, VisIt
pressure, see mfem_rbvms-ls-hdiv-dev.md) is now duplicated.

## Nits
- N1. `GetRule` is a file-static free function with a generic name. If it
  stays shared (as in the sharp branch), call it `GetVelocityRule`.
- N2. `-reduced/--reduced` paired with `-split/--split`. "split" is the
  default space, so the negative flag reads oddly. `-lss/--level-set-space
  split|reduced` would be clearer.
- N3. `dist_ir` order `2*GetMaxElementOrder()` (`rbvms-ls-hdiv-split.cpp:~392`).
  The Heaviside integrand is not polynomial, so order 2 is a choice, not
  "exact". Fine; say so in the comment.

## Names
| current | suggested | reason |
|---|---|---|
| `use_split_rule` / `UseSplitRule(bool)` | ok (renamed in 74fdfb3b7) | — |
| `GetRule` | `GetVelocityRule` | says which order it assumes (S1) |

## Good
- Defaults are unchanged. rbvms-ls and rbvms-ls-hdiv only get optional
  setters (`UseSplitRule`, `SetIntRule`).
- The comments state clearly why simplex rules need total degree (2dp+2). The
  reasoning is right; only the value of p is off.
- Run-time checks of the serial/parallel space match, as in hdiv-dev.

## Notes / open questions
- The branch merges a library branch (split-cut-intrules-dev) into an app
  branch. The library branch has to land first.
