# Review: mfem/rbvms-ls-hdiv-sharp-dev
Base: mfem/rbvms-ls-hdiv-split-dev @ 1d6d4c1fd; own commits: 4 (6b5c6bdff..683677711)
+ merge 5f60ee1a5, which merged without conflicts (`git show --cc` is empty).
Size: 7 files, +1635/-222.
Purpose: refactors the H(div) integrators into point-wise parts, and adds
rbvms-ls-hdiv-sharp. In that driver the density and viscosity follow the sign
of a split linear level set. Cut elements are integrated with
LinearCutIntRules, the Jacobian has the interface (shape-derivative) term, and
the volume is kept with a constant level-set shift instead of redistancing.
Verdict: ready after small fixes. The refactor preserves the old terms (I
checked them one by one). The interface Jacobian and the Illinois volume shift
are correct. What remains is integration-order cost (inherited from split-dev)
and duplication.
Counts: bug 0, should fix 3, nit 4

## Bugs
None found.

## Should fix
### S1. Cut and split rules use order 2d(k+1)+2 (inherited over-integration)
`integrator_hdiv_sharp.cpp:111,148,200 @683677711` call
`GetSplitRuleOrder(geom, el[0]->GetOrder())` with the H(div) order k+1, the
same as in split-dev S1. The level-set loop always uses a 100-point split rule
for `-o 1` in 2D, and every cut element builds a cut rule of order 10.
- The README says the dambreak needs dt = 0.005, so the cost matters.
- The level-set terms (linear φ times velocity) need much less than the
  velocity-mass order.
- Suggest: the scalar order for flow terms. For level-set terms, the velocity
  order plus 1 (the level set is linear on each sub-simplex).

### S2. No redistancing: φ is only advected and shifted
That is by design (driver header, README). But |∇φ| can drift far from 1 over
time:
- `ShiftToVolume` starts its bracket from `1e-3*‖φ‖∞`
  (`integrator_hdiv_sharp.cpp:359`);
- the interface Jacobian divides by |∇φ| (`:214-217`).

Both become badly conditioned when |∇φ| drifts. Suggest printing min/max
|∇φ| at the interface in the output file, so a user sees when this happens.
Also note in the README that long runs may need redistancing.

### S3. A third copy of the driver
`rbvms-ls-hdiv-sharp.cpp` shares about 541 of its 609 lines (649 after
par-dev) with rbvms-ls-hdiv.cpp. The differences are:
- integrator types;
- two options;
- `ComputePositiveVolume`/`ShiftToVolume` instead of `dist_solver`;
- extra output columns.

See mfem_rbvms-ls-hdiv-dev.md S5 for a shared structure. The VisIt pressure
line (`(p-p0)/dt`) is copied here too.

## Nits
- N1. `CutRules` keys its cache by `Tr.ElementNo`. For
  `SharpWeakBCIntegrator` that is a face number. This works only because each
  integrator owns its own `CutRules`. Say so in the class doc ("one instance
  per element or face loop").
- N2. `CutRules::GetTime()` is not `const`.
- N3. The `GetVolumeRule` doc says the rule is "valid until the next call for
  the same @a Tr". In `AssembleElementGrad`, `GetSurfaceRule` is called for
  the same `Tr` while `flow_ir` is no longer used, so this is fine. It still
  becomes a trap if someone reorders the loops. A comment at the call site
  would help.
- N4. "zero counts as positive" appears in three places: `IsCut`,
  `FluidProperties::Rho`, and the LinearCutIntRules doc. Fine, but `IsCut`
  calls an element with min < 0 and max == 0 cut, so it builds a cut rule
  whose positive part has zero measure. Harmless.

## Names
| current | suggested | reason |
|---|---|---|
| `FluidProperties::sharp` | ok; or `use_sharp_interface` | a bool member read as a flag |
| `ComputePositiveVolume` | ok | clear |
| `ShiftToVolume` | ok | clear |
| `CutRules` | `CutRuleCache` | it is a cache around LinearCutIntRules |

## Good
- The refactor (6b5c6bdff) keeps every term of hdiv-dev:
  `AddMomentumResidual`, `AddFlowGrad`, `AddLevelSetGrad` and the `drho` term
  in `AssembleElementGrad` match the earlier code.
- The interface Jacobian is derived and documented correctly:
  ∫_Γ (F₁−F₀) ψ/|∇φ|, with τ and DC evaluated per fluid. The weak-BC version
  projects ∇φ onto the face and uses linearity in μ. Points where |∇φ| = 0 are
  skipped.
- `ShiftToVolume`: the bracketing and Illinois iteration are correct, and the
  11 doublings cover 2.05·‖φ‖∞. φ ≡ 0 ends in a clear `MFEM_VERIFY`.
- The cut-rule cache with a dof-equality check is a cheap, correct reuse
  between residual and Jacobian. Rules are freed when an element stops being
  cut.
- The volume is corrected towards `vol_init`, so drift does not build up.

## Notes / open questions
- `ComputePositiveVolume` uses `max(1, Tr.OrderW())`. The volume is exact
  only for affine maps, which is documented.
