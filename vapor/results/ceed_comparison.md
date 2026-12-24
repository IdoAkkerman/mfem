# vapor: CPU path vs libCEED path

The CPU binary is in `<wt>-build` (CPU + libCEED 1.1.2). The CUDA binary is in `<wt>-build-cuda`
(Quadro P2200, sm_61, CUDA 12.6). Raw outputs are in this directory:
- `ceed_check_cpu_self.log`, `ceed_check_gpu.log` (`-check-ceed`)
- `ceed_fdjac.log` (`-check-jac`)
- `ceed_cmp_cpu_self.txt`, `ceed_cmp_gpu_gen.txt` (`ceed_cmp.sh` / `ceed_cmp.py`)

## 1. Operators at the initial condition (`-check-ceed`)
`vapor <case> -dev <device> -check-ceed` builds a second form with the CPU integrator. It compares
the residual and the Jacobian action. The state is the IC with V0, plus a random rate
(0.01/dt × U(−½,½)) and a random direction, at dt = 1e-3, 0.1 and 1. The table gives the
relative l2 differences, maximised over the three dt.

Cases:
- bubbles: n 64, 1D periodic
- mms: n 50, 1D periodic, with sources
- boil: n 8, We 2000, slip walls, gravity, C_mu/C_kappa
- evap0.80: n 8, We 500, no-slip walls, Dirichlet θ
- tgrad: n 8, We 1000

| backend | ranks | cases | residual | Jacobian |
|---|---|---|---|---|
| /cpu/self | 1, 2, 4 | all 5 | ≤ 2.5e-14 | ≤ 8.8e-15 |
| /cpu/self, `-nq 4`, `-o 3` | 2 | bubbles, boil, mms | ≤ 2.5e-14 | ≤ 8.8e-15 |
| /gpu/cuda/ref | 1 | all 5 | ≤ 2.5e-14 | ≤ 6.6e-15 |
| /gpu/cuda/shared | 1 | all 5 | ≤ 2.5e-14 | ≤ 6.6e-15 |
| /gpu/cuda/gen | 1 | all 5 | ≤ 2.4e-14 | ≤ 6.6e-15 |
| /gpu/cuda/ref | 2 | bubbles, boil | ≤ 1.1e-14 | ≤ 8.8e-15 |

All 35 runs print PASSED (tolerance 1e-12).

Why the residual differences are larger than the Jacobian ones (~1e-14 vs ~1e-15):
- The residual is a sum of large, nearly cancelling terms. Examples are the jump terms
  [[ρΨ]]/Δt and [[θH]]/Δt of (154), and the near-equilibrium IC.
- The Laplacian of ρ comes from CalcPhysLaplacian on the CPU, but from the trace of the Hessian
  map on the libCEED side.

Element groups (one CeedOperator each):
- 1 for the 1D periodic knot vectors
- 9 for the clamped 2D meshes on one rank (3 distinct 1D bases per direction for p = 2)
- 6 per rank on 2 ranks

## 2. Finite-difference check of the libCEED Jacobian (`-check-jac`)
`mpirun -np 2 vapor <case> -dev ceed-cpu -ceed -pc 0 -check-jac`. The relative FD error at the
best eps is the same as on the CPU path to 2 digits:

| case | dt | CPU path | libCEED |
|---|---|---|---|
| bubbles n64 | 1e-3 | 1.61e-10 | 1.57e-10 |
| bubbles n64 | 0.1 | 1.64e-11 | 1.68e-11 |
| boil n16 We 2000 | 1e-3 | 3.53e-11 | 3.75e-11 |
| boil n16 We 2000 | 0.1 | 9.27e-11 | 9.29e-11 |
| evap0.80 n8 We 500 | 1e-3 | 2.84e-11 | 2.87e-11 |
| evap0.80 n8 We 500 | 0.1 | 3.26e-11 | 3.27e-11 |

## 3. Time stepping, CPU path vs libCEED path (`ceed_cmp.sh`)
Both paths use the same quadrature and FGMRES without a preconditioner (`-pc 0`).
- FGMRES is not restarted (`-kd 2000 -li 2000`, more than the number of unknowns), so that the
  unpreconditioned linear solves converge. With the default restart of 200 they stall (see the
  report).
- Newton tolerances: B1 1e-9/1e-11 with GMRES 1e-13 (`run_b1.sh`); B2 1e-7/1e-10 with GMRES 1e-10
  (`run_b2.sh`); 2D cases default 1e-6/1e-12 with GMRES 1e-10.

Cases:

| name | options | steps |
|---|---|---|
| b1 | `-p mms -n 50 -dt 1e-2 -tf 0.1` | 10 |
| b2 | `-p bubbles -n 100 -We 400 -dt 1e-2` | 20 |
| b3 | `-p evap0.80 -n 16 -We 500 -dt 1e-2` | 5 |
| b4 | `-p tgrad -n 16 -We 1000 -dt 1e-2` | 5 |
| boil | `-p boil -n 16 -We 2000 -dt 1e-3` | 5 |
| adiab | `-p tgrad -n 16 -We 500 -Re 100 -adiab -dt 1e-2` | 5 |

How to read the result tables:
- "Newton": the per-solve Newton iteration pattern.
- "‖r₀‖": the first Newton residual of every solve (6 printed digits).
- "‖r‖": all Newton residuals above 1e-8 ‖r₀‖.
- "GMRES its": total FGMRES iterations.
- "final ΔY": the L2 norms of the differences of the final fields (Y1, Y2[, Y3], Y5, V).
- "stats": the largest difference in mass, H, E, ρ and θ bounds and |u|max, relative to the
  column's scale. Momentum components that are zero up to round-off (~1e-17) are left out.

### /cpu/self (np 2 for 1D, np 4 for 2D; adiab np 2)
| case | Newton | ‖r₀‖ | ‖r‖ | GMRES its | final ΔY (largest) | stats |
|---|---|---|---|---|---|---|
| b1 | identical (30) | identical | identical | 26286 / 26284 | 8.5e-13 (V), others ≤ 2.6e-15 | ≤ 3e-14 |
| b2 | identical (48) | identical | ≤ 7.0e-6 | 142953 / 142937 | 1.3e-13 (V), 3.6e-14 (Y2) | ≤ 3.5e-13 |
| b3 | identical (10) | identical | identical | 13919 / 13917 | 6.4e-15 | ≤ 4.5e-14 |
| b4 | identical (10) | identical | identical | 18221 / 18220 | 3.3e-15 | ≤ 4.4e-14 |
| boil | identical (10) | identical | identical | 20312 / 20312 | 1.6e-16 | ≤ 3e-14 |
| adiab | identical (10) | identical | ≤ 2.8e-6 | 13779 / 13782 | 3.7e-15 | ≤ 6.3e-14 |

B1, MMS errors at t = 0.1: identical on both paths (L2 1.58888e-06 3.28548e-05 5.52546e-06,
H1-semi 8.15909e-05 0.0010988 0.000914187).

### /gpu/cuda/gen (np 1; the reference is the CPU path of the host build, np 1)
| case | Newton | ‖r₀‖ | ‖r‖ | GMRES its | final ΔY (largest) |
|---|---|---|---|---|---|
| b1 | identical (30) | identical | identical | 26424 / 26329 | 1.1e-12 (V), others ≤ 4.0e-15 |
| b2 | identical (48) | identical | ≤ 1.2e-5 | 142954 / 142941 | 1.4e-13 (V), 6.7e-14 (Y2) |
| b3 | identical (10) | identical | identical | 13901 / 13911 | 6.7e-15 |
| b4 | identical (10) | identical | identical | 18221 / 18221 | 7.6e-16 |
| boil | identical (10) | identical | identical | 20312 / 20312 | 5.7e-16 |
| adiab | identical (10) | identical | identical | 13779 / 13769 | 4.1e-15 |
| b3 on /gpu/cuda/ref | identical (10) | identical | identical | 13901 / 13903 | 3.8e-15 |

B1 MMS errors on the GPU: identical to the CPU path (same digits as above).

Why some numbers differ at all:
- **‖r‖ lines in b2 and adiab (up to 1e-5):** the differing lines are the last Newton
  iterations before convergence (‖r‖/‖r₀‖ ~ 1e-6 to 1e-8). Their size is set by the residual of
  the preceding linear solve at 1e-10. The difference in GMRES iteration counts shows the same
  thing.
- **V in B1 and B2:** V is larger and stiffer. The difference stays at 1e-13 to 1e-12 after 10 to
  20 steps.

## 4. Wall times (for information only; no profiling on the P2200)
| case | CPU path | libCEED /cpu/self | CPU path np 1 | libCEED /gpu/cuda/gen np 1 |
|---|---|---|---|---|
| b1 | 0.48 s | 1.05 s | 0.37 s | 9.7 s |
| b2 | 1.7 s | 4.2 s | 1.6 s | 24.7 s |
| b3 | 2.9 s | 9.0 s | 4.1 s | 77 s (ref: 32 s) |

The GPU times include the JIT compilation of the QFunctions (about 15–20 s). The rest is mostly
GMRES without restart on the device: FP64 on the P2200 runs at 1/32 rate, and up to 2000 Krylov
vectors are kept.
