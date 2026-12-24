# CPU path vs libCEED path (job cahnHilliard-gpu, 2026-12-24)

Both paths use the same Gauss rule (p+1 points per direction), unpreconditioned GMRES(200)
(`-pc 0`), Newton rel. tol 1e-4 and GMRES rel. tol 1e-6 (the paper settings of the CPU job),
unless "tight" (`-nt 1e-10 -lt 1e-12 -li 4000`). Runs: `ceed_cmp.sh`, comparison:
`ceed_cmp.py`. Logs in `<build>/runs-ceed/`. "Counts" = accepted/rejected steps, Newton solves
and iterations, total GMRES iterations. "Stats" = max relative difference over all steps of t,
dt, M2..M10, E, mass, min/max c in `<out>_stats.dat` (printed with 11 digits; 0 = identical
text). The baseline is the CPU path with another rank count (np 2 vs np 4), i.e. the same code
with a different summation order.

## Direct check of the operators (`-check-ceed`, IC, random rate and direction)

Relative l2 difference, libCEED vs CPU integrator, dt = 0, 1e-6, 1e-3, 1:

| case | backend | residual | Jacobian action |
|---|---|---|---|
| 2D 8², p 2, np 1/2/4 | /cpu/self | ≤ 2.3e-15 | ≤ 1.3e-15 |
| 2D 8², p 2, nq 4 | /cpu/self | 8.2e-16 (dt 1) | 9.5e-16 |
| 2D 8², p 4 (C³) | /cpu/self | 5.3e-16 (dt 1) | 5.4e-16 |
| 3D 4³, p 2, np 2 | /cpu/self | ≤ 5.2e-16 | ≤ 4.6e-16 |
| 2D 8², p 2 | /gpu/cuda/ref, shared, gen | ≤ 2.3e-15 | ≤ 1.1e-15 |
| 2D 8², p 2, np 2 | /gpu/cuda/ref | 1.0e-15 (dt 1) | 1.2e-15 |
| 3D 4³, p 2 | /gpu/cuda/ref, shared, gen | ≤ 7.2e-16 | ≤ 5.2e-16 |

FD check of the libCEED Jacobian (`-ceed -pc 0 -check-jac`, np 2, dt = 1): 7.6e-7, 7.6e-9,
7.7e-11 for eps = 1e-2, 1e-3, 1e-4 (CPU job: 7.6e-7, 7.6e-9, 7.8e-11).

## Time-stepping runs (adaptive generalized-alpha, Algorithm 1)

| case | backend, np | counts | Newton log lines identical | stats CPU vs libCEED | stats baseline np4 vs np2 |
|---|---|---|---|---|---|
| 16², α 300, 30 steps | /cpu/self, 4 | identical (61 solves, 95 its, 1392 GMRES) | 143/156 | 1.5e-7 (M5), t 3.1e-8 | 9.2e-7 (M5), t 1.2e-7 |
| same, tight | /cpu/self, 4 | identical | 147/212 | 7.6e-11 | 0 |
| CH1 setup 64², IC 32², α 3000, c̄ 0.63, 40 steps | /cpu/self, 4 | identical (81, 153, 2202) | 227/234 | 0 | 0 |
| CH1 setup, 300 steps (to t = 3.0e-4, separation) | /cpu/self, 4 | identical (300 acc., 73 rej., 747 solves, 2025 its, 78826 GMRES) | (not printed) | 6.1e-11 (dt) | – |
| 3D 8³, α 200, c̄ 0.63, 15 steps | /cpu/self, 4 | Newton identical, GMRES 1494 vs 1495 | 40/72 | 6.2e-6 (M3), t 2.7e-6 | 1.1e-6 (M3), GMRES 1494 vs 1495 |
| same, tight | /cpu/self, 4 | Newton identical | 63/96 | 0 (GMRES counts differ by 0.5%) | – |
| 16², p 4 (C³), 15 steps | /cpu/self, 4 | identical | 54/66 | 5.2e-7 (t) | 1.7e-8 |
| same, tight | /cpu/self, 4 | identical | 61/93 | 2.3e-11 | – |
| 16², α 300, 30 steps | /gpu/cuda/gen, 1 | identical | 146/156 | 2.5e-7 (M5), t 2.4e-8 | – |
| same | /gpu/cuda/gen, 2 | identical | 142/156 | 1.4e-6 (M5), t 1.8e-7 | 9.2e-7 (M5) |
| same, tight | /gpu/cuda/gen, 1 | identical | 145/212 | 7.6e-11 | – |
| CH1 setup 64², 40 steps | /gpu/cuda/gen, 1 | identical | 227/234 | 0 | – |
| 3D 8³, 15 steps | /gpu/cuda/gen, 1 | Newton identical | 40/72 | 5.3e-6 (M3), t 2.4e-6 | 1.1e-6 |
| 3D 8³, tight | /gpu/cuda/ref, 1 | Newton identical | 63/96 | 0 | – |

The Newton lines that differ are the converged ones (||r||/||r0|| ≈ 1e-6 or below), whose
norm is set by the GMRES residual of the previous solve; they differ by the same amount between
two CPU runs with different rank counts. With tight tolerances the statistics agree to 1e-10
or better, so the differences at the paper's tolerances are round-off amplified by the
inexact Newton/GMRES solves and by the step-size control (dt depends on the difference of two
solutions), not a discrepancy of the libCEED operators.

The CPU path of this branch (default options, BoomerAMG) gives byte-identical logs and
statistics to the CPU job's binary (2D 32², α 3000, 40 steps; 3D 8³, 10 steps), and
`ch_qf_test` prints identical output.
