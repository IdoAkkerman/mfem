# Review: repro-vapor
Base: tudship-next @ f96125b0e; own commits: 8 (3b594b47f..24c28876c, linear); size: 28 files, +3530/-0
(1 line in the top-level CMakeLists.txt, everything else new under vapor/).
Purpose: reproduce Liu, Landis, Gomez, Hughes (CMAME 2015), a thermal Navier-Stokes-Korteweg
model with an entropy-stable fully discrete scheme (152)-(155), run under ImplicitMidpointSolver.
B1/B2 are reproduced in full, B3/B4 only as reduced runs; B6-B8 are set up but not run; B5/B9 (3D)
are missing.
Verdict: ready after small fixes. The physics matches the paper. Two test/driver problems should be
fixed first: an MPI-divergent wall-time stop, and a CTest regex that hides Newton failures.
Counts: bug 2, should fix 5, nit 8

I checked the pointwise physics term by term against PLAN.md §2-4 and against the paper's
(152)-(155), read from /hdd/ido/fork/tudship/vapor/vapor.pdf with pdftotext. Everything matches:
- the signs of every flux term
- ρ|u|²u, not ½ρ|u|²u, in the energy flux of (154)
- q = −κ∇θ entering as +κ∇θ·∇w5
- −(∇w5, Π)
- the ρ and θ jump rules (148)/(149)
- the Taylor point ρ_n in ∂²ν/∂ρ²
- the kinetic term u_n·u_{n+1} in (155)
- ∇θ = ∇Y5/Y5² and ∇u = Y∇θ + θ∇Y
- ν_loc, ∂²ν_loc/∂ρ², ∂²H/∂θ² (derived by hand)

The case setups agree with §4.1-5.3.3: ICs, BCs (no-slip for 5.1/5.2, slip + gravity for 5.3),
parameters, and T = 500 for film boiling. PLAN.md's table omits T for B8, but the code is right.
This method has no tau or SUPG stabilization, so there is nothing to check there.

## Bugs
### B1. `-wall` time limit is decided per rank: ranks can diverge and hang  (confidence: medium; verified: no)
vapor/vapor.cpp:1114-1118 @ 24c28876c
```cpp
if (max_wall > 0.0 && tic_toc.RealTime() > max_wall) { ... break; }
```
Each rank reads its own clock. When the limit falls between two ranks' checks, one rank leaves the
loop and enters `save(t)`, which calls `SampleLine` (FindPoints + MPI_Allreduce) and
`WriteKnotValues` (MPI_Gather). The other ranks enter `ode->Step` (Newton, hypre). The collectives
then mismatch: the run hangs, or worse, matches the wrong messages. The race window is small, but
run_b3.sh and run_b4.sh use `-wall` in every reduced run, so it is hit eventually. The STOP-file
check a few lines below does this correctly with MPI_Bcast. Fix: decide on rank 0 and broadcast,
in the same block as the STOP file:
```cpp
int stop = 0;
if (root) { stop = (max_wall > 0.0 && tic_toc.RealTime() > max_wall) ? 1 : 0;
            if (!stop && step % 10 == 0) { stop = 2*ifstream(...).good(); } }
MPI_Bcast(&stop, 1, MPI_INT, 0, MPI_COMM_WORLD);
```

### B2. Smoke and wall CTests pass even when Newton fails  (confidence: high; verified: no, CTest semantics)
vapor/CMakeLists.txt:45-60 @ 24c28876c. `vapor-smoke_np*` and `vapor-walls-2d_np2` set
`PASS_REGULAR_EXPRESSION "monotone entropy decay"`. With PASS_REGULAR_EXPRESSION, CTest ignores the
exit code. The driver prints "monotone entropy decay" whenever `n_increase == 0`
(vapor.cpp:1231-1232), and that includes runs that stopped at the first non-converged step:
`failed = true; break;` at vapor.cpp:1106, then return code 2. So a Newton regression that breaks
at step 1 still passes both tests. Fix: add
`FAIL_REGULAR_EXPRESSION "did not converge|FAILED"`, or print a single "PASSED" token only when
`!failed && n_increase == 0` and match on that.

## Should fix
### S1. The Newton guard does not do what its comment says
vapor/vapor.cpp:370-377. The comment says: "A non-finite residual or update (rho outside (0,1) or
theta <= 0 in a logarithm) ends the solve as not converged". In the base NewtonSolver::Mult
(linalg/solvers.cpp:2097 @ f96125b0e), the residual of the new iterate goes through
`MFEM_VERIFY(IsFinite(norm))` *before* ComputeScalingFactor is called. So when an update pushes ρ
outside (0,1), the log gives NaN and the whole MPI job aborts. There is no "did not converge"
message, no final save, and no stats line. `Norm(r)` inside the override is always finite. Only a
non-finite *linear-solver output* c is caught. Either:
- make the guard real: evaluate the residual at x − c inside ComputeScalingFactor and halve, or
  return 0 when it is non-finite (as the shakib `SafeNewton` does), or
- correct the comment to say that inadmissible states abort.

On the other point the code is fine: there is no hidden C_tau or dt retry here, and a failure
stops the run by default (`-sf`). That is the right policy for a reproduction.

### S2. An unconverged step is kept and written out
vapor.cpp:1066-1107. `ode->Step` has already added Δt·k to X before `conv` is checked. With `-sf`
(the default), the loop breaks, but `save(t)` (line 1129) and `-save` (line 1173) then write the
unconverged state at time t as if it were valid. With `-no-sf` the run goes on from it and only the
counter shows it. Options:
- keep a copy of X and restore it on failure, or
- write "unconverged" in the file headers and logs, and skip `-save` when `failed`.

### S3. Duplication with the sibling repro apps
The same infrastructure is written four times, slightly differently each time:
- forward-mode dual numbers: `vapor_dual` / `vapor_mdual` here (qf_vapor.h:103-210), `kd_dual`
  (repro-kdvns:kdvns/qf_kdvns.h:117), `shk_dual` (repro-shakib:shakib/qf_shakib.h:113), plus
  rbvms/qf_rbvms.h
- inline single-patch NURBS box meshes: vapor.cpp:61-137 here, and the same strings in
  repro-cahnHilliard:cahnHilliard/cahn-hilliard.cpp:49-61 and repro-kdvns:kdvns/kdvns.cpp:54-66
- `CountingNewton`: vapor.cpp:365 here and cahn-hilliard.cpp:134
- the monolithic HypreParMatrixFromBlocks + ILU preconditioner: vapor.cpp:311-362 here and
  repro-shakib:shakib/shakib.cpp:62

When the branches are merged, move this into one shared header, e.g. `repro-common/` with
`qf_dual.h`, `nurbs_box.hpp` and `solvers.hpp`. Otherwise the four apps will drift apart; the
Newton guards already differ (see S1).

### S4. The per-element shape-data cache grows with the mesh size and is on by default
integrator.hpp:50-53, integrator.cpp:37-70. The cache stores 1 + D + nd(D+2) reals per quadrature
point, for every element. For the B7/B8 meshes (2048×1024, nd = 9, 9 points) that is
39·9·8 B ≈ 2.8 kB per element, about 5.9 GB in total. For B6 at 4096×2048 it is 4× that. The
cache key is only `Tr.ElementNo` plus a size check, so it goes stale if the mesh or quadrature
changes. Document the cost in the `-cache` help, or switch it off by default above some element
count.

### S5. The preconditioner treats a non-hypre block as zero without saying so
vapor.cpp:332-335. If a block is not a `HypreParMatrix`, the `dynamic_cast` returns nullptr, and
HypreParMatrixFromBlocks treats nullptr as a zero block. The preconditioner then quietly drops that
coupling. Add `MFEM_VERIFY(blocks(i,j), ...)` for blocks that are not zero blocks.

## Nits
### N1. real_t and double are mixed
- `VaporParams` and `src` are double, while the integrator uses real_t.
- SampleLine sends `DenseMatrix` (real_t) data as `MPI_DOUBLE` (vapor.cpp:480).
- `-save`/`-load`/`-ref` write `sizeof(real_t)` per entry, but b2_post.py reads float64.

All of this breaks only with MFEM_USE_SINGLE, but MFEM rule B-real_t asks for consistency. Use
`MPITypeMap<real_t>::mpi_type`, and record the element size in the vector file header.
### N2. Dead code and missing include
`const char *fname[]` with `(void) fname;` is dead code (vapor.cpp:946, 956). `strlen` is used, but
`<cstring>` is not included.
### N3. Lines over 80 columns
vapor.cpp has 40 lines over 80 columns (e.g. :683, :1012, :1112), and qf_vapor.h has 7 (e.g. :525).
Run astyle (MFEM rule A1).
### N4. WriteKnotValues header is wrong in 3D
`WriteKnotValues` (vapor.cpp:542) writes only N[0] and N[1] into the header, even in 3D.
### N5. Final snapshot can be written twice
`save(t)` after the loop (vapor.cpp:1129) writes a second snapshot when the last step was already
saved by `-sdt`/`-ve`. The cycle numbers then no longer follow t.
### N6. b4_post.py fragility
b4_post.py runs at module level (no `main` guard). Its column filter `abs(x-0.5) < 1e-12` finds no
column when N is odd, and the script then prints NaN rows without a warning. b3_post.py picks the
first and last crossing on the whole line and assumes exactly one bubble on it; this is fine for
B3, but the assumption is not written down.
### N7. Commit messages do not match their content
4d44001d0 ("faster element Jacobian, ILU(0) default, -load") also adds b2_post.py (110 lines).
af47b1d25 changes the default to ILU(1) one commit later.
### N8. PLAN.md is stale
- It still describes a separate `thermo.hpp`, which was folded into qf_vapor.h (lines 209-222).
- It points to a deleted scratch path, `/tmp/claude-1002/s/.../quadcheck.py` (line 218).
- Its B8 row has no T (the paper gives 500).

## Names
| current | suggested | reason |
|---|---|---|
| `vapor_ns`, `vapor_no` | `vapor_num_inputs`, `vapor_num_outputs` | "ns"/"no" read as "n s"/"no" |
| `Problem::wall` (0/1/2) | `enum class WallBC { None, NoSlip, Slip }` | magic ints; also clashes in meaning with the `-wall` option |
| `-wall/--max-wall` | `-max-time/--max-wall-time` | "wall" already means the boundary walls in this driver |
| `CountingGMRES` | `CountingFGMRES` | it derives from FGMRESSolver |
| `Dq`, `cw`, `cd`, `fs` (qf_vapor.h:368, 395-396, 440) | `div_grad_rho_th`, `coef_grad_rho`, `coef_div_w`, `energy_flux_coef` | they appear in the paper-equation comments but are cryptic in the code |
| `HashUniform` | `HashUniform11` or comment "in [-1,1]" | the range is part of the meaning (already in the doc comment; fine) |

## Good
- The physics lives in a single pointwise header (G1) that is templated on the scalar type. The
  exact tangent comes from multi-direction duals, so there is no second hand-written copy of the
  physics to drift.
- The tests check the things that matter for this scheme:
  - the ρ-rule remainder sign on 2·10⁵ samples
  - the θ-rule cubic ratio → 8
  - the tangent against FD in D = 1, 2, 3
  - JVP = T·dir
  - the assembled Jacobian against FD in 1D and 2D under MPI
- The driver asserts the ODE type (32/50), which PLAN.md §4b requires because the reconstruction
  is only valid for those. I checked that GeneralizedAlphaSolver(1.0) really reduces to the same
  call. The V_{n+½} restore after each step is correct: (x_V + V_n)/2 = V_n + (Δt/2)k_V.
- The report is honest about deviations and open questions. Its B1 and B2 numbers match the
  committed results/*.md. The results are small: 4 PNGs of 37-77 kB, plus text.
- The boundary perturbations are reproducible across rank counts, because they are hashed on the
  position of the boundary control point rather than drawn from a per-rank RNG.

## Notes / open questions
- B1 Y3 offset: our Y3 error is a constant 4.5 % (L2) or 15 % (H1, p = 3) above the paper.
  Candidate cause: in 1D we use the 3D bulk viscosity, τ = (4/3)μu_x (Deviation 11 of the report),
  both in mms_gen.py and in the scheme. The report says the offset does not depend on γ or κ but
  never tried μ. Viscous heating feeds mostly Y3 = −1/θ, so this is worth one run with τ = 2μu_x or
  μu_x in both places.
- B2 Table 2: our error constants are 4-30× the paper's at the same order 2. The paper's numbers
  have Y1 < Y2 at Δt = 0.05, ours have Y1 ≫ Y2. A different norm or scaling per variable in the
  paper seems more likely than a physics error, since B1 and the B2 physical states (θ = 0.876 at
  t = 1, 0.898 at t = 10) match. Not resolved.
- Entropy check in open systems: the driver prints "monotone entropy decay" also for open systems
  (Dirichlet θ walls), where ∫H is not a Lyapunov functional. The tests use `-adiab` or periodic
  runs, which is correct. For B3/B4 output the line could say "(closed system only)".
- Reduced B3/B4 runs use a GMRES rtol of 1e-4 inside Newton (rtol 1e-6). Mass is then conserved
  only to about 1e-10 instead of round-off. The report says so. This is acceptable, but entropy
  stability holds only for the converged discrete system.
- No hard-coded absolute paths in code or scripts; the run scripts find `vapor` relative to
  themselves. The top-level `add_subdirectory(vapor)` is unconditional, like rbvms. There is no
  GNU-make wiring (CMake only, as for rbvms).
