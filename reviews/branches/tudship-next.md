# Review: tudship-next
Base: tudship-hdiv-merge @ 838643cfc; own commits: 7 merge commits
(9f73648aa L0, 2965db2a8 L1, 971dc66b7 L2, 74fd51e2a L3, 5c7a81a4d L5,
285a460d6 G, f96125b0e L4). Reviewed only the conflict resolutions
(`git show --cc`) and how the merged features work together. No fix commits.
Purpose: one branch with all library jobs L0-L5 and G (job prompt
library-jobs/merge.md, report merge-REPORT.md).
Verdict: ready (every conflict hunk keeps both sides, defaults give the old
behaviour, no stale names. One open interaction G x L4 is real but no current
code path triggers it.)
Counts: bug 0, should fix 1, nit 3

## Bugs
None found.

## Should fix
### S1. libCEED operators ignore the reaction markers of GetBoundaryReaction (G x L4)  (confidence: high on the mechanism; verified: by reading, not run)
fem/nonlinearform.cpp:2476 and :3060 @ f96125b0e (`GetBoundaryReaction`, L4)
swap in `ReactionMarkers` (only marker entries equal to 1 stay active), then
call `Mult`. With `UseCeed()` (G) the domain integrators that libCEED handles are
skipped in the CPU loop (`if (CeedHandles(k)) continue;`) and evaluated by
`ceed_ops[k]`. Those were built once in `SetupCeed()` from the marker that was
active then (fem/ceed/interface/timedep.cpp:248: element kept if marker != 0).
So with UseCeed, a domain marker with an entry like 2 or -1 is still active in the
"reaction". The CPU path would drop it, so the two paths give different results.
Today nothing triggers this: rbvms/prbvms add the RBVMS domain integrator without
a marker (miniapps/fluids/rbvms/rbvms.cpp:304, prbvms.cpp:363), and `UseCeed` is
off by default. But BlockEvolution has `compute_flux = true` by default
(fem/nonlinearform.hpp:976), so every libCEED rbvms step goes through this
path. The merge report lists this as open question 1. Suggested minimal fix
(conservative): in both `GetBoundaryReaction`s,
```cpp
MFEM_VERIFY(!use_ceed || DomainMarkersAreBinary(),
            "GetBoundaryReaction with UseCeed() needs 0/1 domain markers");
```
or rebuild the affected ceed operators (`UseCeed(true)`; `SetupCeed()`) around
the call.

## Nits
### N1. Makefile targets without .PHONY (merged as is)
examples/makefile @ f96125b0e: the `ex50-test-cs`, `ex51-test-cs`, `ex5?p-test-cs`
targets (L1) have no `.PHONY`, while the L4 block right below declares its targets
`.PHONY`. Harmless, but not consistent. The merge report says the makefile `mfem-test`
targets were never run. Only CMake/ctest was exercised.

### N2. ex50/ex51 option combination not tested
examples/ex50.cpp:418-446 @ f96125b0e: `-cs`, `-adt` and `-flux` are combined
correctly. `SetConsistentStart`/`SetComputeBoundaryFlux` are called before
`ode_solver->Init`. The adaptive solver runs GA last on accepted steps
(linalg/ode.cpp:1141ff), so `adv.bdr_flux` belongs to the accepted GA step and not
to the BE estimate. No ctest combines two of them (e.g.
`-adt 1e-3 -flux -m ../data/inline-quad.mesh`). One such run would cover
the merge.

### N3. Report wording
merge-REPORT.md says "A script checked that every line each branch added to
CHANGELOG is in the merged CHANGELOG". I re-ran that check for all 7 inputs
(diff from merge-base with 838643cfc to each tip): no line is missing.
Correct. The nurbs_ex24p failure is inherited, as the report says
(`Mesh::NURBSext` was already gone on tudship c30dfc34c; small-fixes 3d9452347
fixes it).

## Checked hunks
- 9f73648aa (L0): tests/unit/CMakeLists.txt keeps `test_timedep_nonlinearform`
  and `test_tmop`. OK.
- 2965db2a8 (L1): fem/nonlinearform.hpp hunks taken from L1. `git diff
  5a98a8483 2965db2a8 -- fem/nonlinearform.hpp` shows only L1's
  `consistent_start` additions, so L0's other header changes are not lost.
  L0's .cpp fixes (`Prolongate(x0_)`, `tdnfi_marker`/`tbnfi_marker` instead of
  `dnfi_marker`/`bnfi_marker`, `InvTransformPrimal(el_dx)`) are in the result.
  The ex5x headers keep `-np 4` and add the `-cs` run, and the `mpiruni` typo is gone.
- 74fd51e2a (L3): ex50/ex51 keep both options. examples/CMakeLists.txt has the `_cs`
  and `_adt` tests, and the makefile has `-test-cs` plus the `ex5?-test-seq` with
  `EX5?_ARGS_2` (defined at examples/makefile:133-134).
- 971dc66b7 (L2), 5c7a81a4d (L5): no combined-diff hunks (clean merges).
  285a460d6 (G): no combined-diff hunks. The CMakeLists reordering equals one side.
- f96125b0e (L4): nonlinearform.cpp keeps G's include/UseCeed/SetupCeed/
  CeedGradient, L4's helpers, `BlockTimeDepNonlinearForm::Mult` with G's
  `SyncFromBlocks/SyncAliasMemory`, and L1's out-of-line `Evolution::Mult`. The
  header keeps `consistent_start` and `compute_flux`. The CMake `endforeach()`
  fix is correct (each foreach is closed). `ParTimeDepNonlinearForm::ConservativeFlux`
  (L4 Allreduce, fem/pnonlinearform.cpp:1306) sits next to G's parallel
  `CeedGradient`, and `ConservativeFlux` is virtual (nonlinearform.hpp:664/899),
  so the Allreduce is reached from Evolution.
- Stale names: no `Mesh::NURBSext` in any merged library or job file. The remaining
  uses are inherited (see tudship-hdiv-merge N2).

## Good
- Each merge message names every conflicting file and the choice made. The
  report lists the same and flags the one real cross-job issue (S1) without
  guessing a fix.
- Defaults stay as before: `-cs`, `-adt`, `-flux` are off, and `UseCeed` is off.
- The merges are in a sensible order (L0 first). Only conflict hunks were edited.

## Notes / open questions
- Build and tests were not re-run for this review. The report claims unit_tests,
  punit_tests (np 4), ceed/pceed tests, the tagged tests and examples/miniapps ctest
  all pass with CPU libCEED. The CUDA libCEED build and the makefile test targets
  were not run.
