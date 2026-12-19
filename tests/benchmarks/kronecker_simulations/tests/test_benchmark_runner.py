# tests/benchmarks/kronecker_simulations/tests/test_benchmark_runner.py
"""Isolated unit tests for BenchmarkRunner (parallelism, timeouts, crashes, resume)."""

from __future__ import annotations

import json
import stat
import sys
from pathlib import Path

import pytest

from kronecker_simulations.benchmark_runner import (
    RunnerError,
    build_command,
    run_benchmarks,
)
from kronecker_simulations.schemas.program_schema import ProgramCliConfig
from kronecker_simulations.schemas.runs_schema import (
    CaseConfig,
    ExperimentConfig,
    RunCase,
    RunsConfig,
    SweepConfig,
)


def _write_fake_binary(path: Path) -> Path:
    script = f"""#!{sys.executable}
import json, sys, time
args = sys.argv[1:]
kv = {{}}
i = 0
while i < len(args):
    a = args[i]
    if a == "--quiet":
        i += 1
    elif a.startswith("--no-"):
        kv[a[5:].replace("-", "_")] = False
        i += 1
    elif a.startswith("--"):
        if i + 1 < len(args) and not args[i + 1].startswith("--"):
            kv[a[2:].replace("-", "_")] = args[i + 1]
            i += 2
        else:
            kv[a[2:].replace("-", "_")] = True
            i += 1
    else:
        i += 1

mode = kv.get("mode", "ok")
if mode == "timeout":
    time.sleep(2.0)
if mode == "crash":
    sys.stderr.write("intentional crash\\n")
    sys.exit(2)

order = int(kv.get("order", 2))
payload = {{
    "schema_version": "1",
    "run_id": kv.get("run_id", ""),
    "status": "ok",
    "params": {{"order": order, "mode": mode}},
    "metrics": {{"num_free_dofs": order * 16, "iterations": 1, "converged": True}},
    "timings": {{"operator_assembly": 0.001 * order, "solve": 0.002 * order}},
    "series": {{"residual": [1.0, 1e-11]}},
}}
with open(kv["out_file"], "w", encoding="utf-8") as fh:
    json.dump(payload, fh)
"""
    path.write_text(script, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return path


def test_build_command_kebab_case_and_bool_flags(tmp_path: Path) -> None:
    case = RunCase(
        run_id="s__1234",
        sweep_name="s",
        cli_params={"ref_levels": 4, "verify": True, "record_residuals": False},
        metadata={},
        resolved_paths={},
    )
    cmd = build_command(
        tmp_path / "solver", case, tmp_path / "out.json", ProgramCliConfig()
    )
    assert "--ref-levels" in cmd and "4" in cmd
    assert "--verify" in cmd
    assert "--no-record-residuals" in cmd
    assert "--out-file" in cmd and "--run-id" in cmd and "--quiet" in cmd


def test_runner_parallel_timeout_crash_and_resume(tmp_path: Path) -> None:
    fake_bin = _write_fake_binary(tmp_path / "fake_solver.py")
    (tmp_path / "meshes").mkdir()
    (tmp_path / "meshes" / "unit.mesh").write_text("dummy", encoding="utf-8")

    cfg = RunsConfig(
        experiment=ExperimentConfig(
            name="unit_test",
            executable=str(fake_bin),
            working_dir=str(tmp_path),
            output_root=str(tmp_path / "results"),
            timeout_sec=0.35,
            env={"TEST_RUNNER_FLAG": "1"},
            required_metrics=["num_free_dofs", "solve"],
        ),
        path_aliases={"mesh": {"unit": "meshes/unit.mesh"}},
        path_metadata={"mesh": {"unit": {"separable": True}}},
        sweeps=[
            SweepConfig(
                name="ok_sweep",
                params={"mesh": "unit", "order": [2, 4], "mode": "ok"},
            )
        ],
        cases=[
            CaseConfig(
                name="slow_case", params={"mesh": "unit", "order": 6, "mode": "timeout"}
            ),
            CaseConfig(
                name="bad_case", params={"mesh": "unit", "order": 8, "mode": "crash"}
            ),
        ],
    )

    logs: list[str] = []
    summary = run_benchmarks(cfg, jobs=2, project_root=tmp_path, log_fn=logs.append)
    assert summary.total == 4
    assert summary.ok == 2
    assert summary.failed == 2
    assert summary.status_counts["timeout"] == 1
    assert summary.status_counts["crash"] == 1
    assert (summary.run_dir / "env_metadata.json").is_file()

    ok_jsons = [r.json_path for r in summary.results if r.status == "ok"]
    assert len(ok_jsons) == 2
    data = json.loads(ok_jsons[0].read_text(encoding="utf-8"))
    assert data["metadata"]["mesh_name"] == "unit"
    assert data["metadata"]["separable"] is True

    # Default resume (retry_failed=True): skips ok runs, retries timeout & crash
    resumed = run_benchmarks(
        cfg,
        jobs=1,
        project_root=tmp_path,
        resume_dir=summary.run_dir,
        log_fn=lambda _: None,
    )
    assert resumed.skipped == 2
    assert resumed.failed == 2

    # Resume with retry_failed=False: skips all 4 already-recorded runs
    skipped_all = run_benchmarks(
        cfg,
        jobs=1,
        project_root=tmp_path,
        resume_dir=summary.run_dir,
        retry_failed=False,
        log_fn=lambda _: None,
    )
    assert skipped_all.skipped == 4
    assert skipped_all.failed == 0


def test_runner_preflight_rejects_missing_executable_path_and_invalid_resume(
    tmp_path: Path,
) -> None:
    bad_exec = RunsConfig(
        experiment=ExperimentConfig(name="x", executable=str(tmp_path / "no_such_bin")),
        cases=[CaseConfig(name="c1", params={"order": 2})],
    )
    with pytest.raises(RunnerError, match="Executable not found"):
        run_benchmarks(bad_exec, project_root=tmp_path)

    fake_bin = _write_fake_binary(tmp_path / "fake.py")
    bad_mesh = RunsConfig(
        experiment=ExperimentConfig(name="x", executable=str(fake_bin)),
        path_aliases={"mesh": {"missing": "meshes/does_not_exist.mesh"}},
        cases=[CaseConfig(name="c1", params={"mesh": "missing"})],
    )
    with pytest.raises(RunnerError, match="Path alias for parameter 'mesh' not found"):
        run_benchmarks(bad_mesh, project_root=tmp_path)

    valid_cfg = RunsConfig(
        experiment=ExperimentConfig(name="x", executable=str(fake_bin)),
        cases=[CaseConfig(name="c1", params={"order": 2})],
    )
    not_a_bench_dir = tmp_path / "empty_dir"
    not_a_bench_dir.mkdir()
    with pytest.raises(RunnerError, match="missing 'runs/' subdirectory"):
        run_benchmarks(valid_cfg, project_root=tmp_path, resume_dir=not_a_bench_dir)
