# Review: evolution-consistent-start
Base: origin/alpha @ 3eeb49f57; own commits: 5 (46c1b6f67..ceb288bdf); size: 10 files, +615/-7.
Purpose: L1. `Evolution::Mult` / `BlockEvolution::Mult` can solve R(x,k)=0 for the rate at dt=0
(the "consistent start"), switched on by `SetConsistentStart()`. Adds unit tests and `-cs` in ex50/ex51(p).
Verdict: ready after small fixes (the default is unchanged and the library change is small and correct; the docs and comments need some work)
Counts: bug 0, should fix 3, nit 5

## Bugs
None found.

Checked:
- The default is off, and `Mult` then returns k = 0 exactly as before.
- `GeneralizedAlphaSolver::Step` calls `f->SetTime(t)` before `f->Mult`, so the `t` used in
  `Evolution::Mult` is correct.
- With dt = 0, `add(x0, 0, k, x)` gives the state x0.
- The essential-dof rate stays 0, because Newton starts from k = 0 and the residual rows are
  zeroed. This is the same convention as `ImplicitSolve`.
- On a rank with no dofs, the Newton solve is collective in the same way as `ImplicitSolve`.

## Should fix
### S1. The switch changes every `Mult` call, not only the start (confidence: high)
fem/nonlinearform.hpp:697 and :741 @ ceb288bdf.
- The doc says the switch is "used e.g. by GeneralizedAlphaSolver to compute the initial rate",
  and the `-cs` help text says "used by the generalized-alpha solvers, -s 40..49".
- What it really does: every caller of `TimeDependentOperator::Mult` now gets a full Newton
  solve at dt = 0. That includes the explicit RK solvers (ex50 `-s 1..4`) and the start-up of
  the Adams solvers.
- With `-cs`, explicit methods therefore run with the real rate instead of 0. That works, but it
  is undocumented, and each stage costs a Newton solve.

Fix: say in the doc and the help text that `Mult(x,k)` then always returns the rate defined by
R(x,k)=0. A name that says what `Mult` does may also be better (see Names).

### S2. Test comments refer to internal job documents (confidence: high)
tests/unit/fem/test_evolution_consistent_start.cpp:392-398 @ ceb288bdf.
- The comment says "on this branch ... GetGradient(dx) ignores dx ... (fixed by L0, see
  reproductions-overview.md section 6)".
- That file is not in the repo, and once L0 is merged (as on tudship-next) the comment is
  false.

Fix: remove it, or rewrite it as a statement about the test integrator (its Jacobian does not
depend on the rate).

### S3. The Doxygen precondition does not match what callers actually do (confidence: medium)
fem/nonlinearform.hpp:694-700.
- The doc says the switch is "Not valid for DAEs".
- small-fixes db526a71e uses it on a mixed (DAE) Cahn–Hilliard form, where the μ rows of dR/dk
  are zero (see small-fixes S1). That works only because μ0 was made consistent by hand and
  GMRES copes with the singular Jacobian.

Fix: make the precondition precise: "dR/dk must be nonsingular; for algebraic unknowns the result
is undefined and Newton may fail". Better still, verify it, for example by checking the result
for NaN before the `MFEM_VERIFY`.

## Nits
### N1. Wrong comment on the Newton solve
fem/nonlinearform.cpp:3355 and :3392 say "R is linear in k -> 1 iteration". That is false for
ex50/ex51, where τ and the DC term depend on the rate. Use "(1 iteration if R is linear in k)".

### N2. Duplicated `Mult` bodies
`Evolution::Mult` and `BlockEvolution::Mult` are copies of each other, and so are the two
`ImplicitSolve`s. This is an existing pattern, so OK for now. A small shared helper or base
class would remove four copies.

### N3. makefile comment overwritten
examples/makefile:171. The new block replaced the existing line `# Testing: optional tests`, so
the STRUMPACK/SuperLU block below lost its header. Re-add it.

### N4. Long lines
The `MFEM_VERIFY` message strings at fem/nonlinearform.cpp:3357-3359 and :3394-3396 are longer
than 80 columns. astyle does not break them, so split them by hand.

### N5. No CHANGELOG entry
None was added (the report says this was on purpose, to avoid conflicts).

## Names
| current | suggested | reason |
|---|---|---|
| `SetConsistentStart` / `GetConsistentStart` | keep, or `SetComputeRate` / `ComputesRate` | the flag changes `Mult` for every caller, not only the first step (S1); if kept, fix the doc |
| `-cs/--consistent-start` | keep | follows A14 (paired `-no-cs`) |

## Good
- The default is unchanged. The report checked this with bit-identical serial outputs.
- The `MFEM_VERIFY` message names the two likely causes (a DAE, or dt used in a coefficient).
- The tests have an exact reference: the discrete eigenvalue on a periodic Q1 mesh. They cover
  serial, parallel, block, gen-α convergence order, and a negative test under
  `MFEM_USE_EXCEPTIONS`.
- The sample runs are registered in both CMake and the makefile.

## Notes / open questions
- After `Mult`, the form is left with dt = 0 and x0 = x until the next `ImplicitSolve`. This is
  harmless today, but code that reads the form's state between `Init` and the first `Step` sees
  dt = 0.
- dt = 0 with integrators whose τ ~ dt^2 gives 0·inf. This is documented, with no guard.
