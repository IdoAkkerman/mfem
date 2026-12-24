# Review: ode-adaptive-genalpha
Base: origin/alpha @ edf39a4fa; own commits: 3 (a3b6fcfc1, 5a9e6fc2f, 26e3de95d); size: 7 files, +952/-47.
Purpose: L3. `AdaptiveGeneralizedAlphaSolver` implements Algorithm 1 of Gomez et al. (2008):
gen-α with a backward-Euler companion step, e = |x_BE − x_α|/|x_α|, dt_new = ρ_s (tol/e)^½ dt,
and rejection with an exact restore. Adds unit tests [ODEAdaptive] and `-adt` in ex50/ex51.
Verdict: needs work (the core algorithm and the restore logic are correct, but a diverged attempt aborts instead of being retried, parallel use can deadlock by default, and Step() breaks the ODESolver dt contract)
Counts: bug 1, should fix 4, nit 6

## Bugs
### B1. A failed attempt (NaN or inf error) aborts with a misleading message instead of shrinking dt  (confidence: high; verified: no, follows from IEEE comparisons)
linalg/ode.cpp:1133-1138 and 1180-1219 @ 26e3de95d.

If Newton diverges in the BE or gen-α attempt, x holds NaN/inf, so e is NaN or inf:
- **e = NaN:** `accept = (e <= tol)` is false, so the step is rejected (correct). But
  `NewStepSize` returns `rho_s*sqrt(tol/NaN)*dt` = NaN, and `MFEM_VERIFY(dt_new >= dt_min)` fails
  (NaN >= 0 is false). The run aborts with "the step size nan is below the minimum 0".
- **e = inf:** dt_new = 0 passes the check (0 >= 0), so the retry runs with dt = 0. With dt = 0,
  e = 0 is accepted, t does not advance, and the next `Step` aborts on `MFEM_VERIFY(dt > 0)`.

Too large a first dt, or a hard transient, is exactly the case that an adaptive driver should
survive. Suggested fix:
```cpp
real_t dt_new;
if (!std::isfinite(e)) { dt_new = 0.25*dt; }      // failed attempt: cut hard
else if (e > 0.0)      { dt_new = rho_s*std::sqrt(tol/e)*dt; }
else                   { dt_new = dt; }
dt_new = std::min(dt_new, dt_max);
```
Also consider treating a non-converged Newton solve as a rejection. Today a non-converged
attempt is accepted if e ≤ tol, because `Evolution::ImplicitSolve` does not check
`GetConverged()`.

## Should fix
### S1. In parallel the default norm is rank-local, and that can deadlock  (confidence: high)
linalg/ode.cpp:1111-1118 (`Norm`) and linalg/ode.hpp:690 (`SetComm`).
- Without `SetComm`, each rank computes its own e and decides accept/reject on its own.
- If the ranks disagree, they call `ImplicitSolve` with different dt, and different numbers of
  times. The collective Newton/Krylov calls then mismatch, and the run hangs or gives garbage.
- The class doc mentions `SetComm`, but the failure mode is silent, and the ex50p/ex51p users of
  tudship (cahnHilliard, kdvns) will hit it.

Options:
- (a) Make the decision collective: Allreduce e (MAX) whenever a comm is known.
- (b) Make it hard to forget: take the comm in a parallel constructor, or get it from the
  operator if possible.
- (c) At least say in the doc that a custom `SetNorm` function must return the same value on
  all ranks.

There is no `[Parallel]` test (the report admits this).

### S2. `Step()` breaks the documented `ODESolver::Step` dt contract  (confidence: high)
linalg/ode.hpp:608-612; the base doc is at linalg/ode.hpp:150-154 @ edf39a4fa.
- The base doc says: "The output dt [out] is the last time step taken by the method".
- The new solver returns the *proposed next* dt instead. This is documented in a `@note`.
- Generic code that relies on t_out = t_in + dt_out (the base `Run` rules, user loops that
  print dt, ex50's `done` test) silently gets the wrong value.

Fix: keep the MFEM contract (dt_out = the step taken), and add `GetNextStepSize()` (or keep an
internal proposed dt that the next `Step` uses when the caller passes the same dt back). The
report lists this as open question 1. I recommend the contract-conforming variant before the
class goes upstream.

### S3. No limit on step growth  (confidence: medium)
linalg/ode.cpp:1133-1138.
- With e ≪ tol, F = ρ_s sqrt(tol/e) can be huge. For example, e = 1e-12 with tol = 1e-3 gives
  a factor of about 3e4. This can happen after a consistent start, or near a steady state.
- The next attempt is then rejected, possibly several times. Each rejection costs two nonlinear
  solves.

The paper has no limit, but almost every practical controller caps growth at 2–5x. Add
`SetMaxGrowthFactor()`, with a default of inf to keep the paper's behaviour, or a conservative
value.

### S4. The ex50/ex51 `-adt` sample runs depend on the "proposed dt" convention
examples/ex50.cpp:392-396 and ex51.cpp:376-380 do `if (adaptive_solver) { dt = dt_real; }`.
- This is fine as written.
- If S2 changes the convention, these loops must use `GetNextStepSize()`.
- The `-adt` help text says that `-s` is ignored. The code does that, but silently; print a
  note when both are given.

## Nits
### N1. "more than N rejections" is off by one
linalg/ode.cpp:1211. `MFEM_VERIFY(rej + 1 < max_rejections, "more than " << max_rejections ...)`
fires at exactly `max_rejections` rejections, not after more than that. Either use `<=` or fix
the message.

### N2. Run() can carry a tiny dt into the next call
linalg/ode.cpp:1223-1237. `Run` returns the dt proposed after the *shortened* last step. When
Run is called again from tf (output intervals), the next segment starts from that reduced dt.
It recovers quickly through the growth factor (or very fast, see S3). Document this, or keep the
pre-shortening proposal.

### N3. `Root()` could be `IsRoot()`
B2 suggests `Is…` for boolean queries.

### N4. A fem-based test lives under tests/unit/linalg
The "with Evolution" test (Cahn–Hilliard form) is in tests/unit/linalg/test_ode.cpp, but it
depends on `TimeDepNonlinearForm`/`Evolution`. tests/unit/fem/ is the better place (A15). The
`TODO` that referred to L1 is resolved on small-fixes.

### N5. The `-adt` name suggests a step size
`-adt/--adaptive-dt` takes a *tolerance* (examples/ex50.cpp:170-176). `-adt-tol` /
`--adaptive-tolerance` would read better. The value 0 meaning "off" is fine.

### N6. No CHANGELOG entry
None was added. The class is not in `ODESolver::Select` (the report says this was on purpose).
That is fine, but mention it in the class doc.

## Names
| current | suggested | reason |
|---|---|---|
| `Root()` | `IsRoot()` | B2 boolean query |
| `-adt/--adaptive-dt <tol>` | `-adt-tol/--adaptive-tolerance` | the value is a tolerance, not a dt |
| `rate0`, `x0` | `rate_n`, `x_n` | they are the saved step-start values (x_n, ẋ_n) used in the doc; `x0` usually means the initial condition |

## Good
- The save/restore is complete and in the right order:
  - x_n, the gen-α rate (`state.Set(0, rate0)`) and t are restored on rejection;
  - BE runs first and gen-α last, so the operator's internal state (`Evolution` form x0/dt,
    `bdr_flux`) belongs to the accepted gen-α step;
  - the bitwise-restore test (`GENERATE(0, 5)`) checks this with memcmp.
- If the user has set the rate (restart, consistent start), the class uses it. Otherwise it
  computes the rate as `GeneralizedAlphaSolver` does. Delegating `GetState()` keeps rbvms-ls
  style restarts working.
- The doc gives the full formula and cites the paper. The setters follow B9.
- The tests check the convergence order (error ∝ tol, dt ∝ tol^-½), not only "it runs".

## Notes / open questions
- `e = 0` keeps dt, and `‖x_α‖ = 0` falls back to the absolute error. Both are reasonable and
  documented in the code, but should also be in the class Doxygen.
- For DAE/mixed forms the algebraic start must be consistent, or no step is ever accepted (see
  the L3 report). Worth one line in the class doc.
