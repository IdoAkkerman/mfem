# Results of the G1 refactor and the libCEED path of rbvms-ls-hdiv

Scripts (run from a directory with ldc.so, mms.so, dambreak.so compiled from
the case files; paths inside point to the job's build directory):
- `cases.sh`: README cases of rbvms-ls-hdiv, -split, -sharp, shortened (G1
  identity: original vs refactored binaries).
- `ceed_cases.sh`, `ceed_cases_tight.sh`: CPU path vs libCEED path of
  rbvms-ls-hdiv, small meshes, `-pc 0`, default and tight (`-lt 1e-12`)
  linear tolerance.
- `compare.py`: compares two run directories (Newton norms, FGMRES counts,
  per-step output, fields); `newton_table.py`: table of several comparisons.

Results:
- `rbvms_ls_hdiv_test.txt`: G1 unit test (pointwise tangents vs FD, element
  identity vs the frozen original, exact element Jacobians vs FD).
- `g1-identity-np1.txt`, `g1-identity-np4.txt`: README cases, original vs
  refactored binary.
- `driver-defaults-vs-g1.txt`: final driver with default options vs the G1
  binary.
- `hdiv_ceed_test-*.txt`: rbvms_ls_hdiv_ceed_test on /cpu/self (np 1, 2),
  /gpu/cuda/ref, /gpu/cuda/shared, /gpu/cuda/gen (fails at kernel launch).
- `ceed-cpu-self.txt`: full comparison output, CPU vs /cpu/self.
- `cpu-np1-vs-np2.txt`: CPU np 1 vs CPU np 2 (reference for solver
  sensitivity).
- `ceed-newton-summary.md`: tables of all CPU vs libCEED comparisons.
