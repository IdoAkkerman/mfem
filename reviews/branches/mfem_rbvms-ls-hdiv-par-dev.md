# Review: mfem/rbvms-ls-hdiv-par-dev
Base: mfem/rbvms-ls-split-output-dev @ a0538bedb; own commits: 4 (16d95d3fd..d36223045);
size: 10 files, +306/-306.
Purpose: the three H(div) drivers run in parallel. They use parallel NURBS
H(div) spaces from mfem#5098, which tudship gets through the vfe-nurbs-par
merge. `SerialHypreSolver` is gone, the Schur mass matrix is a `HypreParMatrix`,
the sharp volume and shift are global, and only rank 0 prints.
Verdict: ready. The conversion is careful: all ranks reach every collective
call, and the global volume makes the shift identical on all ranks. The
rank dependence that the README describes (iteration counts) is expected and
not a bug.
Counts: bug 0, should fix 1, nit 3

## Bugs
None found.

## Rank dependence (asked: is it a bug?)
README (`rbvms-ls/README.md:125-130 @d36223045`): "results do not depend on
the number of ranks, up to the solver tolerances. The iteration counts do,
because the preconditioners depend on the partition."
- `HypreILU` is ILU per rank, i.e. block Jacobi across ranks. Its quality,
  and so the FGMRES counts, depend on the partition. So does the l1-GS
  `HypreSmoother` in the Schur CG.
- The solution differs only within the Newton/FGMRES tolerances. Newton
  rel 1e-3 is loose, so a difference of about 1e-3 relative per step is
  possible and can grow in a chaotic dambreak. That is expected behaviour,
  not a bug.
- I found no rank-dependent logic:
  - `ComputePositiveVolume` does an Allreduce (`integrator_hdiv_sharp.cpp:337`).
  - `ShiftToVolume` takes all its decisions from global values, and
    `phi_max` uses `GlobalLpNorm` (`:361`).
  - `ComputeDivError` and `ComputeL2Error` are global.
  - The NURBS `ProjectCoefficient` for the initial condition goes through
    `ProjectCoefficientElementL2`, followed by a group Max reduce.
  - The cut-rule count and timings are reduced explicitly.
- The only rank-dependent outputs are timings and iteration counts, as
  documented.

## Should fix
### S1. The README should say that differences scale with the Newton tolerance, not the "solver tolerance"
The default Newton tolerance is 1e-3 (`rbvms-ls-hdiv.cpp:203 @d36223045`). A user
comparing 1 and 4 ranks will see differences around 1e-3 and may think it is
a bug. Say "up to the Newton and linear tolerances (`-nt`, `-lt`); use e.g.
`-nt 1e-8` to compare partitions".

## Nits
- N1. With fewer elements than ranks, `GetTypicalElementGeometry()` in
  rbvms-ls-hdiv-split (for `dist_ir`) runs on a rank without elements. Add an
  `MFEM_VERIFY(pmesh.GetGlobalNE() >= Mpi::WorldSize())` or use the global
  geometry.
- N2. `schur_form.Finalize()` before `ParallelAssemble()` is not needed
  (`integrator_hdiv.cpp:~721`). Harmless.
- N3. The many `if (Mpi::Root()) { ... cout ... }` blocks, three copies each
  in three drivers, could become one `Report()` helper. Part of the
  duplication noted in mfem_rbvms-ls-hdiv-dev.md S5.

## Good
- `SerialHypreSolver`, which shared data with the Jacobian and reordered its
  diagonal, is removed. The preconditioner now works directly on
  `HypreParMatrix` blocks with local offsets.
- The level set lives in one parallel space. The serial/parallel mirror and
  its run-time check go away.
- Global sizes and output use `GlobalTrueVSize`, `Mpi::Root()` and the
  monitor print level -1 on non-root ranks. The sum and max reductions are
  described in the README.
- The unused serial `SplitVisItOutput` constructor is removed.

## Notes / open questions
- Not run. Correctness rests on mfem#5098's parallel NURBS H(div) spaces.
  Their single-patch limitation stays in the README.
