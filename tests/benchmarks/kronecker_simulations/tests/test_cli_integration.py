"""End-to-end integration tests wiring all 8 parts through kronecker_simulations.py."""

from __future__ import annotations

import shutil
import stat
import subprocess
import sys
from pathlib import Path

from kronecker_simulations.kronecker_simulations import (
    main,
    select_benchmark_folder,
)

PNG_MAGIC = b"\x89PNG\r\n\x1a\n"


def _create_workspace(tmp_path: Path) -> tuple[Path, Path, Path, Path]:
    cfg_dir = tmp_path / "configs"
    docs_dir = tmp_path / "docs"
    results_dir = tmp_path / "results"
    cfg_dir.mkdir()

    fake_bin = tmp_path / "mini_bench.py"
    fake_bin.write_text(
        f"""#!{sys.executable}
import json, sys
args = sys.argv[1:]
kv = {{}}
i = 0
while i < len(args):
    a = args[i]
    if a == "--quiet":
        i += 1
    elif a.startswith("--"):
        kv[a[2:].replace("-", "_")] = args[i + 1]
        i += 2
    else:
        i += 1
p = int(kv["p"])
prec = kv["prec"]
dofs = (p + 2) ** 2
iters = 1 if prec == "kronecker-fd" else p * 5
payload = {{
    "schema_version": "1",
    "run_id": kv["run_id"],
    "status": "ok",
    "params": {{"p": p, "prec": prec}},
    "metrics": {{"num_free_dofs": dofs, "iterations": iters, "converged": True}},
    "timings": {{
        "operator_assembly": 0.002 * p,
        "solve": 0.001 * iters,
    }},
    "series": {{"residual": [1.0, 1e-6, 1e-11]}},
}}
with open(kv["out_file"], "w", encoding="utf-8") as fh:
    json.dump(payload, fh)
""",
        encoding="utf-8",
    )
    fake_bin.chmod(fake_bin.stat().st_mode | stat.S_IEXEC)

    (cfg_dir / "style.global.toml").write_text(
        """
[theme]
preset = "paper"
dpi = 100

[aliases]
p = "Polynomial order ($p$)"
num_free_dofs = "Free DoFs ($N$)"
solve = "Solve time (s)"

[series."kronecker-fd"]
label = "Kronecker-FD"
color = "blue"
linestyle = "-"
marker = "o"

[series."none"]
label = "Unpreconditioned"
color = "vermillion"
linestyle = "--"
marker = "s"
""",
        encoding="utf-8",
    )

    (cfg_dir / "program.demo.toml").write_text(
        """
[cli]
allowlist = ["p", "prec"]

[presets]
precs = ["none", "kronecker-fd"]

[views]
runs_fast = "SELECT * FROM runs_ok WHERE solve > 0"
""",
        encoding="utf-8",
    )

    (cfg_dir / "runs.demo.toml").write_text(
        f"""
[experiment]
name = "demo_e2e"
executable = "{fake_bin}"
program = "demo"
output_root = "{results_dir}"
timeout_sec = 10.0
strict_cli = true

[[sweeps]]
name = "p_sweep"
p = "2..6:2"
prec = "@precs"
""",
        encoding="utf-8",
    )

    (cfg_dir / "plots.demo.toml").write_text(
        """
out_dir = "plots"
tables_dir = "tables"

[[plots]]
name = "solve_vs_dofs"
kind = "line"
title = "Solve Time vs. Free DoFs"
xscale = "log"
yscale = "log"
sql = "SELECT prec AS series, solve AS y, num_free_dofs AS x FROM runs_fast ORDER BY prec, num_free_dofs"

[[plots]]
name = "stage_breakdown"
kind = "stacked"
title = "Stage Share"
normalize = true
sql = "SELECT 'p=' || r.p AS x, t.stage AS stage, t.seconds AS y FROM runs_ok r JOIN timings t ON t.run_id = r.run_id WHERE r.prec = 'kronecker-fd'"

[[plots]]
name = "summary_tbl"
kind = "table"
title = "Summary"
value_fmt = "iters_and_time"
highlight_best = "min"
write_markdown = true
sql = "SELECT prec AS row_key, 'p=' || p AS col_key, iterations AS val, solve AS secondary_val FROM runs_ok"
""",
        encoding="utf-8",
    )
    return tmp_path, cfg_dir, docs_dir, results_dir


def test_cli_validation_enforces_mandatory_flags(tmp_path: Path) -> None:
    logs: list[str] = []
    assert main(["--run", "demo"], project_root=tmp_path, output_fn=logs.append) == 2
    assert main(["--plot", "demo"], project_root=tmp_path, output_fn=logs.append) == 2
    assert (
        main(["--skip-run", "--skip-plot"], project_root=tmp_path, output_fn=logs.append)
        == 2
    )


def test_cli_end_to_end_run_and_plot_and_skip_run_picker(tmp_path: Path) -> None:
    root, cfg_dir, docs_dir, results_dir = _create_workspace(tmp_path)
    logs: list[str] = []

    rc_docs = main(
        ["--generate-docs"],
        project_root=root,
        configs_dir=cfg_dir,
        docs_dir=docs_dir,
        results_root=results_dir,
        output_fn=logs.append,
    )
    assert rc_docs == 0
    assert (docs_dir / "PLOTS_TOML.md").is_file()
    assert "Polynomial order ($p$)" in (docs_dir / "STYLE_TOML.md").read_text(
        encoding="utf-8"
    )

    rc_both = main(
        ["--run", "demo", "--plot", "demo", "-j", "2"],
        project_root=root,
        configs_dir=cfg_dir,
        docs_dir=docs_dir,
        results_root=results_dir,
        output_fn=logs.append,
    )
    assert rc_both == 0
    run_folders = sorted(results_dir.iterdir())
    assert len(run_folders) == 1
    run_dir = run_folders[0]
    assert (run_dir / "results.db").is_file()
    assert (run_dir / "plots" / "solve_vs_dofs.png").read_bytes().startswith(PNG_MAGIC)
    assert (run_dir / "plots" / "stage_breakdown.png").read_bytes().startswith(PNG_MAGIC)
    assert (run_dir / "tables" / "summary_tbl.png").read_bytes().startswith(PNG_MAGIC)
    assert (run_dir / "tables" / "summary_tbl.md").is_file()

    rc_plot_only = main(
        ["--plot", "demo", "--skip-run"],
        project_root=root,
        configs_dir=cfg_dir,
        docs_dir=docs_dir,
        results_root=results_dir,
        input_fn=lambda _prompt: "y",
        output_fn=logs.append,
    )
    assert rc_plot_only == 0


def test_interactive_folder_picker_enumerates_on_no_and_handles_empty(
    tmp_path: Path,
) -> None:
    empty_root = tmp_path / "empty_results"
    msgs: list[str] = []
    assert select_benchmark_folder(empty_root, output_fn=msgs.append) is None
    assert any("No benchmark folders found" in m for m in msgs)

    res_root = tmp_path / "results"
    f_old = res_root / "20261218_090000_old"
    f_new = res_root / "20261219_010000_new"
    for f in (f_old, f_new):
        (f / "runs").mkdir(parents=True)
        (f / "runs" / "r1.json").write_text(
            '{"run_id":"r1","status":"ok"}', encoding="utf-8"
        )

    answers = iter(["n", "2"])
    out_lines: list[str] = []
    chosen = select_benchmark_folder(
        res_root, input_fn=lambda _p: next(answers), output_fn=out_lines.append
    )
    assert chosen == f_old
    assert any("[1] 20261219_010000_new" in line for line in out_lines)
    assert any("[2] 20261218_090000_old" in line for line in out_lines)


def test_cpp_report_emitter_compiles_if_compiler_present(tmp_path: Path) -> None:
    compiler = shutil.which("g++") or shutil.which("clang++")
    header = Path(__file__).resolve().parent.parent / "cpp" / "report_emitter.hpp"
    if compiler is None or not header.is_file():
        return
    src = tmp_path / "emit.cpp"
    exe = tmp_path / "emit"
    out = tmp_path / "out.json"
    src.write_text(
        f"""
#include "{header}"
int main(int /*argc*/, char **argv) {{
   ks::ReportEmitter rep("cpp_ok");
   rep.Param("p", 4);
   rep.Metric("iters", 1);
   rep.Timing("solve", 0.003);
   rep.Series("residual", {{1.0, 1e-12}});
   rep.WriteFile(argv[1]);
   return 0;
}}
""",
        encoding="utf-8",
    )
    build = subprocess.run(
        [
            compiler,
            "-std=c++17",
            "-Wall",
            "-Wextra",
            "-Werror",
            str(src),
            "-o",
            str(exe),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert build.returncode == 0, build.stderr
    run = subprocess.run(
        [str(exe), str(out)], capture_output=True, text=True, check=False
    )
    assert run.returncode == 0
    assert out.is_file()
