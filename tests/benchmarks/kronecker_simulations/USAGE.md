# Quick start

Run all commands from the MFEM repository root with Python 3.11+ (`numpy`, `pandas`, `matplotlib`) active. You only need a compiled `nurbs_kronecker` binary to **run** benchmarks. 

**Plotting** only needs a `results.db` file.

To build 
`cmake -B build -DCMAKE_BUILD_TYPE=Release -DMFEM_USE_LAPACK=Yes
cmake --build build --target nurbs_kronecker -j 8`


`kronecker_simulations.py` has --help support.

## To run and plot immediately

```bash
./tests/benchmarks/kronecker_simulations/kronecker_simulations.py \
  --run example --plot excel -j 4
```

* `--run <name>` loads `configs/runs.<name>.toml`.
* `--plot <name>` loads `configs/plots.<name>.toml`.
* `-j <N>` sets the number of parallel workers. Very bad for heavy runs, due to thrashing, so for `extreme` config only use -j 1.
* Add `--skip-plot` to run benchmarks without generating figures.

Outputs are written to `results/<timestamp>_<experiment_name>/`, including a self-contained SQLite database at **`results/<timestamp>_<experiment_name>/results.db`**.

## Resume After a Crash, Timeout, or `Ctrl+C`

Every finished run is saved immediately to `runs/*.json`, so stopping early or crashing never loses completed results. Resume the folder with:

```bash
./tests/benchmarks/kronecker_simulations/kronecker_simulations.py \
  --run extreme --resume --plot excel -j 4
```

* Skips all `ok` runs automatically and retries unfinished/failed cases.
* Add `--skip-failed` to also skip previous `timeout`, `oom`, and `crash` runs. Only reason not to do this is if you increase the timeout and want to rerun failed timeouts.
* Target a specific folder directly with `--resume results/<folder_name>`.

## Plot and existing `results.db`

Once a sweep finishes, **`results.db` is all you need** to re-render or design new plots—you do not need `runs/*.json` or an MFEM build, and you can share just `results.db` with teammates.

**Using a shared `results.db`:**

1. Drop `results.db` into any subfolder inside `results/`:
   ```text
   results/shared_suite/results.db
   ```
2. Run the plotter with `--skip-run` (use `-j` to render figures in parallel—it is much faster):
   ```bash
   ./tests/benchmarks/kronecker_simulations/kronecker_simulations.py \
     --plot excel --skip-run -j 4
   ```
3. Pick your folder at the prompt. Rendered figures are saved to `results/<folder>/plots/`. You will be asked if you want the latest folder, if you pick `n` then you can pick a number to choose the folder you want.

## Heavy / Extreme Runs (Cap Memory & Single Thread)

For large legacy `SparseMatrix` sweeps that can exhaust RAM, cap virtual memory per child process with `ulimit -v` (in KiB; `7340032` $\approx$ 7 GB) and force `-j 1` so only one solver runs at a time (prevents swap thrashing and keeps wall-clock timings clean):

```bash
(ulimit -v 7340032 && ./tests/benchmarks/kronecker_simulations/kronecker_simulations.py \
  --run extreme --plot excel -j 1)
```

## Other

```bash
./tests/benchmarks/kronecker_simulations/kronecker_simulations.py --generate-docs
```

Writes the up-to-date schema and TOML field reference under `tests/benchmarks/kronecker_simulations/docs/`. Probably best given to AI.
