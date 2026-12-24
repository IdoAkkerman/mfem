# Review: timedep-bdr-reaction
Base: origin/alpha @ edf39a4fa, plus the merge of add-time-dep-nlform 5a98a8483 (merge 1f8a8a81e); own commits: 6 after the merge (1d572e644..09f3f2ef2) plus the merge resolution; size (1f8a8a81e..09f3f2ef2): 12 files, +1436/-118.
Purpose: L4. Adds boundary reactions (`GetBoundaryReaction`), nodal boundary fluxes
(`GetBoundaryFlux`, `LumpedBoundaryMass`), a real non-block `ConservativeFlux` with an MPI
reduction, an on/off switch for the per-step flux in Evolution/BlockEvolution, and `-flux` in
ex50/ex51(p).
Verdict: ready after small fixes (the logic and the parallel reductions are correct, and the defaults keep existing behaviour; the doc wording, the non-ASCII Doxygen and the asymmetric defaults need attention)
Counts: bug 0, should fix 4, nit 6

## Merge 1f8a8a81e (conflict resolution only)
- tests/unit/CMakeLists.txt keeps both entries (`test_timedep_nonlinearform.cpp` and
  `test_tmop.cpp`). Correct.
- examples/makefile differs from both parents only by one blank line, moved from after
  `PAR_EXAMPLES` to after `SEQ_EXAMPLES`. Harmless, but needless churn (nit).

## Bugs
None found.

Checked:
- **Global attribute count:** `NumBdrAttributes` uses `bdr_attributes`, which `ParMesh` makes
  global (mesh/pmesh.cpp:1604-1611 `DistributeAttributes`). So the `MPI_Allreduce` count
  (fem/pnonlinearform.cpp:1292-1301) is the same on every rank, including ranks with empty
  partitions.
- **Collective calls:** `GetEssentialTrueDofs` (collective for a ParFES) is called
  nbdr × vdim times on every rank. `LumpedBoundaryMass` uses Pᵀ, which is collective, and every
  rank reaches it.
- **Restore:** the swap and restore of the essential lists, and the RAII `ReactionMarkers`
  (fem/nonlinearform.cpp:2287-2315), restore everything on the normal path.
- **Sign:** the reaction is the residual r_A ≈ ∫_Γ N_A ∂u/∂n (outward) for the Poisson form
  used in the tests, which check Σ r = −(f,1).
- **Block results unchanged:** the block `ConservativeFlux` gives the same per-attribute sums as
  before. The report shows bit-identical rbvms output.

## Should fix
### S1. Opposite defaults of `SetComputeBoundaryFlux`  (confidence: high)
fem/nonlinearform.hpp:800 (`Evolution`, false) and :844 (`BlockEvolution`, true) @ 09f3f2ef2.
- The two defaults keep old behaviour and cost. But two sibling classes now have opposite
  defaults for the same setter, and the header has to explain this.
- Suggestion: make both opt-in (false), and add `SetComputeBoundaryFlux(true)` in the three
  known users that read `bdr_flux` (miniapps/fluids/rbvms, prbvms, tudship rbvms-ls). This
  avoids paying an extra residual evaluation per stage by default in block users that never
  read the flux.
- If the opposite defaults stay, leave the note as it is.
- Also: the setter has no default argument, while `SetConsistentStart(bool cs = true)` on the
  same classes has one. Pick one style.

### S2. The `bdr_flux` doc is wrong after the flux is switched off  (confidence: high)
fem/nonlinearform.hpp:806 and :850 say the flux is "Only computed if enabled ...; empty
otherwise". It is not emptied: after `SetComputeBoundaryFlux(false)` it keeps the values of the
last computed step. For `BlockEvolution` it is computed by default anyway. Reword it to
"not updated when disabled", or clear it in the setter.

### S3. Non-ASCII maths in a library header and the tests  (confidence: high)
fem/nonlinearform.hpp:426-436 and the `GetBoundaryReaction`/`GetBoundaryFlux` docs use `∫_Γ`,
`≈`, `Δ` (also in test_timedep_bdr_reaction.cpp). MFEM library sources are ASCII, and Doxygen
maths must be written as `$..$` (written rule 0.4). Use `$m_A = \int_\Gamma N_A$`,
`$r_A \approx \int_\Gamma N_A\, q$`.

### S4. Where `LumpedBoundaryMass` lives and how it is shaped  (confidence: medium)
fem/nonlinearform.hpp:436 declares a free function, `LumpedBoundaryMass(FiniteElementSpace &fes,
...)`, in nonlinearform.hpp.
- It has nothing to do with nonlinear forms. A home next to the linear forms or the fespace
  helpers (or a static method) would be easier to find.
- It takes `fes` by non-const reference only because `LinearForm` needs a non-const pointer.
  Say so, or wrap a `const_cast` internally, so that callers with a const space can use it.
- It also silently gives a "scalar" mass per component for vdim > 1. This is documented, so
  only a naming question.

## Nits
### N1. Inconsistent zeroing before `Mult`
The block `GetBoundaryReaction` sets `r = 0.0` before `Mult` (fem/nonlinearform.cpp:2970); the
scalar one does not (:2399-2411). `Mult` overwrites in both cases, so drop one or add one.

### N2. Collective requirement on the block markers is not documented
In the block `GetBoundaryFlux`, a `NULL` marker skips the block. In parallel the NULL pattern
must be the same on all ranks, because `LumpedBoundaryMass` is collective. Add that to the doc.

### N3. Repeated scans per attribute
`BoundaryAttributeSums` calls `GetEssentialTrueDofs` nbdr × vdim times per step, and each call
scans all boundary elements. This was already so in the old block code. For many attributes,
one pass that builds attribute→tdof lists would be cheaper.

### N4. `-flux` changes the problem, which the help text hides
`-flux` also makes the whole boundary essential. The help string says so ("Fix the solution on
the whole boundary"). The name `--boundary-flux` hides it. Acceptable for an example.

### N5. Long makefile lines
The makefile recipe lines are longer than 80 columns. Use an `EX50_FLUX_ARGS :=` variable, as
in the `ARGS_n` pattern of the other branches.

### N6. No CHANGELOG entry
None was added for the new public API (`GetBoundaryReaction`, `GetBoundaryFlux`,
`LumpedBoundaryMass`, `SetComputeBoundaryFlux`).

## Names
| current | suggested | reason |
|---|---|---|
| `ConservativeFlux` (existing) | keep (but see note) | it returns integrated *reactions* per attribute; `GetBoundaryReactionSums` would say what it is. It is an existing API, so leave it |
| `SetComputeBoundaryFlux` / `GetComputeBoundaryFlux` | keep, or `SetComputeBoundaryFlux` / `ComputesBoundaryFlux` | `Get` + verb reads oddly; MFEM uses `Get…` mostly for values |
| `ReactionMarkers` (anon helper) | `ScopedReactionMarkers` | says it is an RAII guard |

## Good
- The old ~120-line block `ConservativeFlux` with four copies of the marker logic became one
  RAII helper plus small functions. The scalar and block paths now share code.
- The marker convention (entry 2 = in the solve, not in the reaction) and the double counting
  of corners are documented and pinned by tests.
- Meshes without boundary attributes no longer crash: `bdr_attributes.Max()` on an empty array
  was a bug in the old block code.
- Good tests:
  - an exact balance Σ r = −(f,1);
  - the convergence rate of the nodal flux;
  - block agrees with scalar, and parallel agrees with serial (np 1–4);
  - a NURBS case.
- The parallel bug (the non-block form had no reduction) was confirmed by a run before the fix.

## Notes / open questions
- With multistage ODE solvers (ex50 default `-s 32`), `bdr_flux` is the reaction of the last
  *stage* solve, not of the step. The report says so. Worth one line in the `bdr_flux` Doxygen.
- `GetBoundaryReaction` is not exception-safe (the essential lists are swapped back by hand, not
  by RAII). This is irrelevant in MFEM practice, unless `MFEM_USE_EXCEPTIONS` and a throwing
  integrator are combined.
