# libCEED path of the shakib volume integrator: checks

Scripts in `shakib/run/`. The raw logs stay in the build directories.

| file | what | command |
|---|---|---|
| `cpu_unchanged.txt` | CPU path unchanged. Old binary (4cd073048) vs new binary, 9 cases, np 4, default ILU. `_hist`, `_nodes` and `_wall` files are byte-identical. The 3 differing log lines are the new option lines and the "volume integrator" line. | `run/cpu_unchanged.sh` |
| `check_cpu_np{1,2,4}.txt` | `-check-ceed` on `/cpu/self`. Relative difference of the libCEED and CPU residual and Jacobian action at random states (dt = 1e-3, 0.1, 1). PASS means both are < 1e-10. The k=0 values are information only (see below). | `run/ceed_check_all.sh` |
| `check_gen_np1.txt`, `check_ref_np2.txt` | The same check on `/gpu/cuda/gen` (np 1, full matrix) and `/gpu/cuda/ref` (np 2, subset). | `DEV=ceed-cuda:/gpu/cuda/gen NP=1 run/ceed_check_all.sh` |
| `cmp_cpuself_np2.txt` | Time stepping, CPU integrator vs libCEED on `/cpu/self`, np 2. Both use GMRES without a preconditioner (`-pc -1`) and tight Newton tolerances. Compared per Newton solve. | `DEV=ceed-cpu NP=2 run/ceed_cases.sh` |
| `cmp_gen_np1.txt` | The same comparison on `/gpu/cuda/gen`, np 1. | `DEV=ceed-cuda:/gpu/cuda/gen NP=1 run/ceed_cases.sh` |

## Findings

- **Residual and Jacobian action match to round-off.** Every case, variable set and
  constrained-row treatment passes on all three backends: residual ≤ 5e-14, Jacobian ≤ 1e-13.
  - Exception: S7 with the U set at np 1, on `/cpu/self` (Jacobian 7.8e-9) and on `/gpu/cuda/gen` (1.6e-9). This is τ conditioning. On the CPU path, a 1e-14 change of k moves the U-set Jacobian by 1.1e-11, against 3e-14 for the V set. The difference goes away with `-tau none`.
- **k = 0 (uniform state).** The Jacobians differ by O(1) for all uniform initial conditions. The DC ν is homogeneous of degree 0 in ∇Y, so its tangent at ∇Y = 0 is set by round-off. Both Jacobians then differ from the central FD of the residual by O(1) as well.
  - With `-dc none` the two match to 2e-15.
  - H1 and H1b start non-uniform and match there too (1e-15).
- **Time stepping.** Both backends show the same picture:
  - Solve 1 starts from the uniform state, so its Newton history differs (the k=0 effect above).
  - After that, Newton histories are identical to the printed digits, except near the round-off floor in H1 (M = 0.1).
  - Final nodal values agree to ≤ 1e-10 relative. Wall fluxes agree to ≤ 4e-9 (H1) and ≤ 1e-11 (the other cases).
  - The S6 errors are identical.
  - H3 in paper mode (one Newton pass per step) keeps the solve-1 difference: nodes 7e-5. Without DC (H3Upaper_nodc) the results are identical.
