# kdvns: libCEED path vs CPU path

All runs: GMRES(200), rel. tol 1e-6, no preconditioner (`-pc 0`) on both sides, same Gauss rule
(3 points per direction unless noted), Newton R^C and R^M to 1e-4 (paper rule), adaptive
generalized-α (Algorithm 1, tol 1e-3, ρ∞ 0.5), consistent start, unless noted.
Command: `ceed_cmp.sh NAME NP DEV <options>` (runs both paths, then `ceed_cmp.py`). Raw
outputs: `ceed/*_cmp.txt`; logs in the build directories (`kdvns/runs-ceed/`).

"Newton diff" = max over all Newton lines of |r_CPU − r_CEED| / (first residual of that solve),
per block (R^C, R^M). "stats" = max over all steps and the columns t, dt, E, Ekin, mass, ρ
min/max, max |u|, p min/max of the difference scaled by the column's maximum. Momentum is
exactly conserved and starts at 0 (values ~1e-8), so it is reported as an absolute difference.

## Operators at the IC with a random velocity (`-check-ceed`, dt = 0, 1e-6, 1e-3, 0.1, 1)

| case | backend | np | residual rel. diff | Jacobian rel. diff |
|---|---|---|---|---|
| 2D 8², p 2 | /cpu/self | 1, 2, 4 | ≤ 9.9e-16 | ≤ 1.1e-15 |
| 2D 8², `-nq 4` | /cpu/self | 2 | ≤ 5.4e-16 | ≤ 8.1e-16 |
| 2D 8², p 3 (C²) | /cpu/self | 2 | ≤ 6.0e-16 | ≤ 6.8e-16 |
| 3D 4³ (ic 3, 4) | /cpu/self | 2, 4 | ≤ 4.1e-16 | ≤ 8.2e-16 |
| 2D 8² | /gpu/cuda/ref, shared, gen | 1 | ≤ 9.2e-16 | ≤ 1.0e-15 |
| 2D 8² | /gpu/cuda/ref, gen | 2 | ≤ 7.0e-16 | ≤ 1.1e-15 |
| 3D 4³ (ic 3) | /gpu/cuda/ref, shared, gen | 1 | ≤ 3.4e-16 | ≤ 8.9e-16 |
| 3D 4³ (ic 4) | /gpu/cuda/gen | 2 | ≤ 3.5e-16 | ≤ 7.5e-16 |

FD check of the libCEED Jacobian (`-check-jac -dev ceed-cpu -ceed -pc 0`, np 2, 8²), dt = 0.1:
6.19e-8, 6.19e-10, 7.77e-12 for ε = 1e-2, 1e-3, 1e-4 (CPU job: 6.2e-8, 6.2e-10, 7.7e-12).

## Time-stepping runs

| name | case | backend | np | counts (Newton, GMRES, rejected, fails) | Newton diff | stats | momentum abs. | final knots ρ, u, p abs. |
|---|---|---|---|---|---|---|---|---|
| k1_16_30 | K1 16², 30 steps | /cpu/self | 4 | identical (118, 6093, 0, 0) | 9.6e-8 | 4.8e-11 | 7.7e-14 | 6e-12, 9e-13, 5e-13 |
| k1_16_30_baseline | CPU np 4 vs CPU np 2 | – | – | identical | 9.9e-9 | 1.4e-11 | 5.1e-15 | 1e-12, 2e-13, 1e-13 |
| k1_16_tight | K1 16², 30 steps, `-nt 1e-10 -lt 1e-12` | /cpu/self | 4 | Newton identical, GMRES 18979 vs 18980 | 1.5e-14 | 7.3e-13 | 6e-18 | 0, 1e-15, 0 |
| k1_16_p3 | K1 16², p 3, 15 steps | /cpu/self | 4 | identical (56, 5787) | 9.6e-10 | 2.3e-11 | 1.2e-14 | 2e-12, 3e-13, 1e-13 |
| k1_16_fixed_zs | K1 16², fixed Δt 1e-3, zero start, 20 steps | /cpu/self | 4 | identical (29, 1517) | 1.2e-7 | 3.1e-9 | 5.5e-13 | 2e-11, 1e-11, 4e-12 |
| k2_32 | K2 32², 40 steps (t = 15.3) | /cpu/self | 4 | identical (169, 16464) | 6.9e-10 | 3.8e-14 | 4e-17 | 0, 1e-15, 1e-14 |
| k2_32_t5 | K2 32², to t = 5.1 (34 steps) | /cpu/self | 4 | identical (143, 11497) | 6.9e-10 | 0 (12 digits) | 2e-17 | 0, 1e-15, 0 |
| k1_32_t3 | K1 32², to t = 3.0 (42 steps) | /cpu/self | 4 | identical (184, 11058, 2 rejected) | 7.2e-14 | 0 (12 digits) | 4e-18 | 0, 1e-14, 1e-14 |
| k3_8 | K3 (3D) 8³, 10 steps | /cpu/self | 4 | identical (38, 3138) | 3.4e-9 | 9.4e-9 | 2.1e-13 | – |
| k3_8_baseline | CPU np 4 vs CPU np 2 | – | – | identical | 9.3e-9 | 2.6e-8 | 1.6e-13 | – |
| k1_16_30_gen_np1 | K1 16², 30 steps | /gpu/cuda/gen | 1 | identical | 1.1e-7 | 4.4e-11 | 8.1e-14 | 5e-12, 8e-13, 4e-13 |
| k1_16_30_gen_np2 | same | /gpu/cuda/gen | 2 | identical | 9.2e-8 | 4.6e-11 | 6.8e-14 | 6e-12, 9e-13, 5e-13 |
| k1_16_30_ref_np1 | same | /gpu/cuda/ref | 1 | identical | 8.1e-8 | 5.1e-11 | 5.6e-14 | 2e-12, 7e-13, 2e-13 |
| k1_16_tight_gen | K1 16², tight | /gpu/cuda/gen | 1 | Newton identical, GMRES 18980 vs 18979 | 3.9e-14 | 7.3e-13 | 8e-18 | 0, 1e-14, 0 |
| k2_32_gen | K2 32², 40 steps | /gpu/cuda/gen | 1 | identical (169, 16464) | 1.2e-12 | 3.8e-14 | 1.1e-16 | 1e-12, 1e-15, 1e-13 |
| k1_32_t3_gen | K1 32², to t = 3.0 | /gpu/cuda/gen | 1 | identical (184, 11058, 2 rejected) | 7.2e-14 | 0 (12 digits) | 1.6e-17 | 0, 1e-14, 1e-13 |
| k3_8_gen | K3 8³, 10 steps | /gpu/cuda/gen | 1 | identical (38, 3138) | 4.3e-9 | 1.2e-8 | 9.7e-14 | – |
| k3_8_ref | same | /gpu/cuda/ref | 1 | identical | 7.6e-9 | 2.1e-8 | 1.2e-13 | – |

GPU runs compare against the CPU path with the same number of ranks. The first Newton residual
of every solve agrees to all 6 printed digits in every run.

Young–Laplace post-processing (`kd_post.py yl`) of the final states of k2_32_gen and
k1_32_t3_gen: p inside/outside, Δp, Δp·R and the p range agree to all 7 printed digits.

## CPU path unchanged
CPU job binary (`repro-kdvns-build/kdvns/kdvns`) vs this branch (CEED build, device cpu),
default options (block upper GS AMG), `-pl 1`: K1 32² 15 steps np 4 and K3 8³ 5 steps np 4:
logs identical except the option echo, the new "integrator:" line and wall times;
`_stats.dat` and `_knots_final.dat` byte-identical. `kd_qf_test` output identical. The CPU path
of the CUDA build (device cpu) gives the same Newton log and statistics as the CEED build.
