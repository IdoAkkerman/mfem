"""Dedicated pytest suite thoroughly verifying Stage 1 (config_schema.py + run_benchmarks.py)."""

from __future__ import annotations

from datetime import datetime
import json
import os
from pathlib import Path
import signal
import stat
import subprocess
import sys
import time
from typing import Any

import pytest

_BENCH_DIR = Path(__file__).resolve().parent
if str(_BENCH_DIR) not in sys.path:
    sys.path.insert(0, str(_BENCH_DIR))

import build_db  # noqa: E402
import config_schema  # noqa: E402
import db  # noqa: E402
import plot_results  # noqa: E402
import run_benchmarks  # noqa: E402


PNG_MAGIC = b"\x89PNG\r\n\x1a\n"


def _write_file(path: Path, content: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    return path


def _make_fake_executable(path: Path, script_body: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"#!{sys.executable}\n{script_body}", encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


def _base_experiment_toml(
    exe: Path,
    working_dir: Path,
    output_root: Path,
    *,
    name: str = "runner_suite",
    timeout_sec: float = 10.0,
    openblas_threads: int = 1,
    omp_threads: int = 1,
    extra_exp_lines: str = "",
) -> str:
    return f"""
[experiment]
name = "{name}"
executable = "{exe.as_posix()}"
working_dir = "{working_dir.as_posix()}"
output_root = "{output_root.as_posix()}"
timeout_sec = {timeout_sec}
openblas_threads = {openblas_threads}
omp_threads = {omp_threads}
{extra_exp_lines}
"""


# -----------------------------------------------------------------------------
# 1. config_schema.py: Structural, Reserved-Key & Metadata Guardrails
# -----------------------------------------------------------------------------
def test_config_schema_validation_errors(tmp_path: Path) -> None:
    mesh_file = _write_file(tmp_path / "sq.mesh", "dummy\n")
    exe = tmp_path / "fake"
    out_root = tmp_path / "out"
    header = _base_experiment_toml(exe, tmp_path, out_root)

    # Unknown top-level section
    p_top = _write_file(
        tmp_path / "bad_top.toml",
        header + f'\n[bogus]\nx = 1\n\n[[cases]]\nmesh = "{mesh_file.name}"\n',
    )
    with pytest.raises(ValueError, match="unknown top-level section.*bogus"):
        config_schema.load_and_expand_config(p_top)

    # Unknown [experiment] key
    p_exp = _write_file(
        tmp_path / "bad_exp.toml",
        _base_experiment_toml(exe, tmp_path, out_root, extra_exp_lines='typo_key = 1')
        + f'\n[[cases]]\nmesh = "{mesh_file.name}"\n',
    )
    with pytest.raises(ValueError, match="Unknown key\\(s\\) in \\[experiment\\].*typo_key"):
        config_schema.load_and_expand_config(p_exp)

    # Missing required [experiment] key
    p_miss = _write_file(
        tmp_path / "miss_exp.toml",
        """
[experiment]
name = "incomplete"
executable = "echo"
working_dir = "."
output_root = "out"
timeout_sec = 5.0
openblas_threads = 1

[[cases]]
mesh = "sq.mesh"
""",
    )
    with pytest.raises(ValueError, match="Missing required key.*omp_threads"):
        config_schema.load_and_expand_config(p_miss)

    # Neither [[sweeps]] nor [[cases]]
    p_empty = _write_file(tmp_path / "empty_plan.toml", header)
    with pytest.raises(ValueError, match="at least one \\[\\[sweeps\\]\\] or \\[\\[cases\\]\\]"):
        config_schema.load_and_expand_config(p_empty)

    # Reserved keys rejected in [defaults], [[sweeps]], [[cases]], [[sweeps.exclude]]
    for reserved in ("out_file", "run_id", "quiet", "sweep_name"):
        p_res_def = _write_file(
            tmp_path / f"res_def_{reserved}.toml",
            header
            + f'\n[defaults]\n{reserved} = "x"\n\n[[cases]]\nmesh = "{mesh_file.name}"\n',
        )
        with pytest.raises(ValueError, match=f"reserved parameter key.*{reserved}"):
            config_schema.load_and_expand_config(p_res_def)

        p_res_excl = _write_file(
            tmp_path / f"res_excl_{reserved}.toml",
            header
            + f'\n[[sweeps]]\nname = "s"\nmesh = "{mesh_file.name}"\n'
            + f'[[sweeps.exclude]]\n{reserved} = "x"\n',
        )
        with pytest.raises(ValueError, match=f"reserved parameter key.*{reserved}"):
            config_schema.load_and_expand_config(p_res_excl)

    # "mesh" forbidden in [experiment].metadata_keys
    p_meta_mesh = _write_file(
        tmp_path / "meta_mesh.toml",
        _base_experiment_toml(
            exe,
            tmp_path,
            out_root,
            extra_exp_lines='metadata_keys = ["mesh_name", "mesh"]',
        )
        + f'\n[[cases]]\nmesh = "{mesh_file.name}"\n',
    )
    with pytest.raises(ValueError, match="metadata_keys cannot include.*mesh"):
        config_schema.load_and_expand_config(p_meta_mesh)

    # "mesh" forbidden in [mesh_metadata.<alias>]
    p_mm_mesh = _write_file(
        tmp_path / "mm_mesh.toml",
        header
        + f'\n[meshes]\nsq = "{mesh_file.name}"\n'
        + '[mesh_metadata.sq]\nmesh = "override.mesh"\n'
        + '[[cases]]\nmesh = "sq"\n',
    )
    with pytest.raises(ValueError, match="reserved/CLI-required key"):
        config_schema.load_and_expand_config(p_mm_mesh)

    # Unknown mesh alias in [mesh_metadata] and in [[sweeps]]
    p_unk_mm = _write_file(
        tmp_path / "unk_mm.toml",
        header
        + f'\n[meshes]\nsq = "{mesh_file.name}"\n'
        + '[mesh_metadata.missing_alias]\ndistortion = 0.1\n'
        + '[[cases]]\nmesh = "sq"\n',
    )
    with pytest.raises(ValueError, match="unknown mesh alias 'missing_alias'"):
        config_schema.load_and_expand_config(p_unk_mm)

    p_unk_sw = _write_file(
        tmp_path / "unk_sw.toml",
        header
        + f'\n[meshes]\nsq = "{mesh_file.name}"\n'
        + '[[sweeps]]\nname = "s"\nmesh = "nope"\n',
    )
    with pytest.raises(ValueError, match="unknown mesh alias 'nope'"):
        config_schema.load_and_expand_config(p_unk_sw)


# -----------------------------------------------------------------------------
# 2. Excludes (Alias/Path/Strict Bool), Unnamed Cases, Deduplication & Varying Keys
# -----------------------------------------------------------------------------
def test_excludes_strict_bool_mesh_matching_and_deduplication(tmp_path: Path) -> None:
    m1 = _write_file(tmp_path / "a.mesh", "dummy\n")
    m2 = _write_file(tmp_path / "b.mesh", "dummy\n")
    cfg = _write_file(
        tmp_path / "excl.toml",
        _base_experiment_toml(tmp_path / "fake", tmp_path, tmp_path / "out")
        + f"""
[meshes]
alias_a = "{m1.name}"
alias_b = "{m2.name}"

[[sweeps]]
name = "main_sweep"
mesh = ["alias_a", "alias_b"]
order = [2, 3]
verify = [true, false]

# Rule 1: matches alias_a by alias + verify=true
[[sweeps.exclude]]
mesh = "alias_a"
order = 2
verify = true

# Rule 2: matches alias_b by resolved path
[[sweeps.exclude]]
mesh = "{m2.name}"
order = 3
verify = false

# Rule 3: strict bool equality — integer 0 must NOT match verify=false
[[sweeps.exclude]]
mesh_name = "alias_a"
order = 3
verify = 0

# Duplicate of an existing sweep run -> must deduplicate (first wins: sweep_name="main_sweep")
[[cases]]
name = "dup_case"
mesh = "alias_a"
order = 3
verify = true

# Unnamed unique case -> auto-named "case_1"
[[cases]]
mesh = "alias_b"
order = 4
verify = false
""",
    )

    plan = config_schema.load_and_expand_config(cfg)
    # 2 meshes * 2 orders * 2 verify = 8 sweep combos, minus 2 valid excludes = 6
    # + 0 from dup_case + 1 from unnamed case = 7 total runs
    assert plan.excluded_count == 2
    assert len(plan.runs) == 7

    # Rule 3 (verify = 0) did NOT exclude (alias_a, order=3, verify=False)
    assert any(
        r.meta_params["mesh_name"] == "alias_a"
        and r.cli_params["order"] == 3
        and r.cli_params["verify"] is False
        for r in plan.runs
    )

    # First-wins deduplication kept sweep_name="main_sweep" over "dup_case"
    dup_match = [
        r
        for r in plan.runs
        if r.meta_params["mesh_name"] == "alias_a"
        and r.cli_params["order"] == 3
        and r.cli_params["verify"] is True
    ]
    assert len(dup_match) == 1
    assert dup_match[0].sweep_name == "main_sweep"

    # Unnamed case got auto-named case_1
    assert any(r.sweep_name == "case_1" and r.cli_params["order"] == 4 for r in plan.runs)

    # varying_keys omits raw "mesh" when "mesh_name" exists, and excludes "sweep_name"
    assert "mesh_name" in plan.varying_keys
    assert "mesh" not in plan.varying_keys
    assert "sweep_name" not in plan.varying_keys
    assert "order" in plan.varying_keys
    assert "verify" in plan.varying_keys


# -----------------------------------------------------------------------------
# 3. build_cli_args Flag & Type Formatting
# -----------------------------------------------------------------------------
def test_build_cli_args_flags_and_types(tmp_path: Path) -> None:
    spec = config_schema.RunSpec(
        sweep_name="s1",
        cli_params={
            "mesh": "meshes/sq.mesh",
            "ref_levels": 4,
            "rtol": 1e-8,
            "verify": True,
            "record_residuals": False,
        },
        meta_params={"mesh_name": "sq", "distortion": 0.25},
        run_id="sq_r4__deadbeef",
    )
    out_file = tmp_path / "out.json"
    argv_q = config_schema.build_cli_args(Path("/opt/bench"), spec, out_file, quiet=True)
    assert argv_q[0] == "/opt/bench"
    assert "--mesh" in argv_q and argv_q[argv_q.index("--mesh") + 1] == "meshes/sq.mesh"
    assert "--ref-levels" in argv_q and argv_q[argv_q.index("--ref-levels") + 1] == "4"
    assert "--rtol" in argv_q and argv_q[argv_q.index("--rtol") + 1] == repr(1e-8)
    assert "--verify" in argv_q and "--no-verify" not in argv_q
    assert "--no-record-residuals" in argv_q and "--record-residuals" not in argv_q
    assert "--out-file" in argv_q and argv_q[argv_q.index("--out-file") + 1] == str(out_file)
    assert "--run-id" in argv_q and argv_q[argv_q.index("--run-id") + 1] == "sq_r4__deadbeef"
    assert argv_q[-1] == "--quiet"
    assert "--mesh-name" not in argv_q and "--distortion" not in argv_q

    argv_v = config_schema.build_cli_args(Path("/opt/bench"), spec, out_file, quiet=False)
    assert argv_v[-1] == "--no-quiet"


# -----------------------------------------------------------------------------
# 4. Pre-Flight Checks: Paths, Permissions, >64KB NURBS2 Streaming & Warnings
# -----------------------------------------------------------------------------
def test_preflight_checks_errors_and_warnings(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # Mimic real repo layout: <repo>/build/miniapps/nurbs/fake_bench.py + <repo>/build/CMakeCache.txt
    repo = tmp_path / "repo"
    build_dir = repo / "build"
    exe = _make_fake_executable(
        build_dir / "miniapps" / "nurbs" / "nurbs_kronecker",
        "import sys; sys.exit(0)\n",
    )
    # Large (>70 KB) NURBS2 mesh so FiniteElementCollection appears past 64 KB
    padding = ("# " + "x" * 98 + "\n") * 750
    big_nurbs2 = _write_file(
        repo / "meshes" / "big_nurbs2.mesh",
        f"MFEM NURBS mesh v1.0\n{padding}\nFiniteElementSpace\nFiniteElementCollection: NURBS2\n",
    )
    assert big_nurbs2.stat().st_size > 70_000

    # 4a. --jobs 0 rejected
    ok_cfg = _write_file(
        repo / "ok.toml",
        _base_experiment_toml(
            Path("build/miniapps/nurbs/nurbs_kronecker"),
            Path("."),
            Path("out"),
        )
        + '\n[[cases]]\nmesh = "meshes/big_nurbs2.mesh"\nref_strategy = "h"\norder = -1\n',
    )
    capsys.readouterr()
    assert run_benchmarks.main([str(ok_cfg), "--repo-root", str(repo), "-j", "0"]) == 1
    assert "--jobs must be >= 1" in capsys.readouterr().err

    # 4b. Missing working_dir
    bad_wd = _write_file(
        repo / "bad_wd.toml",
        _base_experiment_toml(exe, repo / "no_such_dir", repo / "out")
        + '\n[[cases]]\nmesh = "meshes/big_nurbs2.mesh"\n',
    )
    capsys.readouterr()
    assert run_benchmarks.main([str(bad_wd), "--dry-run"]) == 1
    assert "working_dir does not exist" in capsys.readouterr().err

    # 4c. Missing executable
    bad_exe = _write_file(
        repo / "bad_exe.toml",
        _base_experiment_toml(repo / "no_such_bin", repo, repo / "out")
        + '\n[[cases]]\nmesh = "meshes/big_nurbs2.mesh"\n',
    )
    capsys.readouterr()
    assert run_benchmarks.main([str(bad_exe), "--dry-run"]) == 1
    assert "Executable not found" in capsys.readouterr().err

    # 4d. Non-executable binary (skip only if running as root where X_OK may bypass)
    non_exec = _write_file(repo / "non_exec.sh", "#!/bin/sh\nexit 0\n")
    non_exec.chmod(0o644)
    if not os.access(non_exec, os.X_OK):
        bad_perm = _write_file(
            repo / "bad_perm.toml",
            _base_experiment_toml(non_exec, repo, repo / "out")
            + '\n[[cases]]\nmesh = "meshes/big_nurbs2.mesh"\n',
        )
        capsys.readouterr()
        assert run_benchmarks.main([str(bad_perm), "--dry-run"]) == 1
        assert "not executable" in capsys.readouterr().err

    # 4e. Missing mesh file
    bad_mesh = _write_file(
        repo / "bad_mesh.toml",
        _base_experiment_toml(exe, repo, repo / "out")
        + '\n[[cases]]\nmesh = "meshes/does_not_exist.mesh"\n',
    )
    capsys.readouterr()
    assert run_benchmarks.main([str(bad_mesh), "--dry-run"]) == 1
    assert "Mesh file not found" in capsys.readouterr().err

    # 4f. >64KB NURBS2 mesh catches order < base_order (order=1) and h-ref elevation (order=3)
    bad_low_order = _write_file(
        repo / "low_order.toml",
        _base_experiment_toml(exe, repo, repo / "out")
        + '\n[[cases]]\nmesh = "meshes/big_nurbs2.mesh"\norder = 1\n',
    )
    capsys.readouterr()
    assert run_benchmarks.main([str(bad_low_order), "--dry-run"]) == 1
    assert "less than NURBS mesh" in capsys.readouterr().err

    bad_href_elev = _write_file(
        repo / "href_elev.toml",
        _base_experiment_toml(exe, repo, repo / "out")
        + '\n[[cases]]\nmesh = "meshes/big_nurbs2.mesh"\nref_strategy = "h"\norder = 3\n',
    )
    capsys.readouterr()
    assert run_benchmarks.main([str(bad_href_elev), "--dry-run"]) == 1
    assert "prohibits degree elevation" in capsys.readouterr().err

    # Valid order=-1 and order=2 on >64KB NURBS2 pass --dry-run
    ok_h2 = _write_file(
        repo / "ok_h2.toml",
        _base_experiment_toml(exe, repo, repo / "out")
        + '\n[[cases]]\nmesh = "meshes/big_nurbs2.mesh"\nref_strategy = "h"\norder = 2\n',
    )
    assert run_benchmarks.main([str(ok_h2), "--dry-run"]) == 0

    # 4g. CMakeCache.txt Debug warning vs Release silence + --jobs > 1 contention warning
    cmake_cache = _write_file(build_dir / "CMakeCache.txt", "CMAKE_BUILD_TYPE:STRING=Debug\n")
    capsys.readouterr()
    assert run_benchmarks.main([str(ok_cfg), "--repo-root", str(repo), "--dry-run", "-j", "2"]) == 0
    err = capsys.readouterr().err
    assert "CMAKE_BUILD_TYPE='Debug'" in err
    assert "Running with --jobs 2" in err

    cmake_cache.write_text("CMAKE_BUILD_TYPE:STRING=Release\n", encoding="utf-8")
    capsys.readouterr()
    assert run_benchmarks.main([str(ok_cfg), "--repo-root", str(repo), "--dry-run", "-j", "1"]) == 0
    err_rel = capsys.readouterr().err
    assert "CMAKE_BUILD_TYPE" not in err_rel
    assert "Running with --jobs" not in err_rel


# -----------------------------------------------------------------------------
# 5. Thread Pinning, --repo-root, --verbose-cpp & C++ JSON Merge Precedence
# -----------------------------------------------------------------------------
def test_runner_env_pinning_cpp_merge_and_verbose_repo_root(tmp_path: Path) -> None:
    repo = tmp_path / "repo"
    work_dir = repo / "work"
    _write_file(work_dir / "meshes" / "sq.mesh", "dummy\n")
    probe_file = tmp_path / "probe.json"

    exe = _make_fake_executable(
        repo / "bin" / "fake_cpp",
        f"""
import json, os, pathlib, sys

args = sys.argv[1:]
out_file = pathlib.Path(args[args.index("--out-file") + 1])
run_id = args[args.index("--run-id") + 1]

probe = {{
    "cwd": os.getcwd(),
    "argv": args,
    "env": {{
        "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS"),
        "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS"),
        "MKL_NUM_THREADS": os.environ.get("MKL_NUM_THREADS"),
        "NUMEXPR_NUM_THREADS": os.environ.get("NUMEXPR_NUM_THREADS"),
    }},
}}
pathlib.Path({str(probe_file)!r}).write_text(json.dumps(probe), encoding="utf-8")
print("VERBOSE_CPP_BANNER")

# Emit legacy schema_version="1.0" and resolved order=2 (overriding CLI order=-1)
payload = {{
    "schema_version": "1.0",
    "run_id": "ignored_by_runner",
    "status": "ok",
    "config": {{"order": 2, "requested_order": -1}},
    "metadata": {{"cpp_extra": "from_cpp"}},
    "problem_stats": {{"dim": 2, "order": 2, "num_elements": 16, "num_free_dofs": 25}},
    "timings_sec": {{"operator_assembly": 0.01, "solve": 0.02, "total_sec": 0.03}},
    "convergence": {{"converged": True, "iterations": 4, "initial_norm": 1.0, "final_norm": 1e-10}},
    "verification": {{"enabled": False}},
    "system": {{"peak_rss_kb": 8192}},
}}
out_file.write_text(json.dumps(payload), encoding="utf-8")
""",
    )

    cfg = _write_file(
        tmp_path / "runs.toml",
        _base_experiment_toml(
            Path("bin/fake_cpp"),
            Path("work"),
            Path("results"),
            openblas_threads=3,
            omp_threads=2,
            extra_exp_lines='metadata_keys = ["mesh_name", "sweep_name", "continuity"]',
        )
        + """
[meshes]
sq = "meshes/sq.mesh"

[mesh_metadata.sq]
distortion = 0.15

[[cases]]
name = "merge_check"
mesh = "sq"
order = -1
continuity = "Cp-1"
""",
    )

    rc = run_benchmarks.main(
        [str(cfg), "--repo-root", str(repo), "--verbose-cpp"]
    )
    assert rc == 0

    probe = json.loads(probe_file.read_text(encoding="utf-8"))
    assert Path(probe["cwd"]).resolve() == work_dir.resolve()
    assert "--no-quiet" in probe["argv"]
    assert probe["env"] == {
        "OPENBLAS_NUM_THREADS": "3",
        "OMP_NUM_THREADS": "2",
        "MKL_NUM_THREADS": "3",
        "NUMEXPR_NUM_THREADS": "3",
    }

    res_dirs = list((repo / "results").iterdir())
    assert len(res_dirs) == 1
    run_files = list((res_dirs[0] / "runs").glob("*.json"))
    assert len(run_files) == 1
    data = json.loads(run_files[0].read_text(encoding="utf-8"))

    assert data["schema_version"] == "2.0"
    assert data["run_id"] == run_files[0].stem
    # C++ resolved order=2 wins over CLI order=-1, while CLI mesh is preserved
    assert data["config"]["order"] == 2
    assert data["config"]["requested_order"] == -1
    assert data["config"]["mesh"] == "meshes/sq.mesh"
    # Metadata merges runner meta_params + sweep_name + C++ metadata
    assert data["metadata"]["mesh_name"] == "sq"
    assert data["metadata"]["distortion"] == 0.15
    assert data["metadata"]["continuity"] == "Cp-1"
    assert data["metadata"]["sweep_name"] == "merge_check"
    assert data["metadata"]["cpp_extra"] == "from_cpp"


# -----------------------------------------------------------------------------
# 6. All Fault Stubs: OOM (137), Missing JSON, Invalid JSON, Non-Object JSON, Timeout Stderr
# -----------------------------------------------------------------------------
def test_runner_fault_modes_oom_invalid_json_missing_json_and_timeout_stderr(
    tmp_path: Path,
) -> None:
    mesh_file = _write_file(tmp_path / "sq.mesh", "dummy\n")
    exe = _make_fake_executable(
        tmp_path / "faulty_bench.py",
        """
import pathlib, sys, time

args = sys.argv[1:]
order = int(args[args.index("--order") + 1])
out_file = pathlib.Path(args[args.index("--out-file") + 1])

if order == 1:
    sys.stderr.write("Killed by OOM killer\\n")
    sys.exit(137)
elif order == 2:
    # Exit 0 without writing out_file
    sys.exit(0)
elif order == 3:
    out_file.write_text("{corrupt json", encoding="utf-8")
    sys.exit(0)
elif order == 4:
    out_file.write_text("[1, 2, 3]", encoding="utf-8")
    sys.exit(0)
elif order == 5:
    sys.stderr.write("pre-timeout diagnostic line\\n")
    sys.stderr.flush()
    time.sleep(5.0)
""",
    )

    out_root = tmp_path / "results"
    cfg = _write_file(
        tmp_path / "faults.toml",
        _base_experiment_toml(exe, tmp_path, out_root, timeout_sec=0.5)
        + f"""
[meshes]
sq = "{mesh_file.name}"

[[sweeps]]
name = "all_faults"
mesh = "sq"
order = "1..5"
prec = "none"
""",
    )

    rc = run_benchmarks.main([str(cfg), "-j", "1"])
    assert rc == 1

    rdir = next(out_root.iterdir())
    runs_dir = rdir / "runs"

    # Zero temp files left behind
    assert list(runs_dir.glob(".*.tmp")) == []

    by_order: dict[int, dict[str, Any]] = {}
    for jf in runs_dir.glob("*.json"):
        d = json.loads(jf.read_text(encoding="utf-8"))
        assert d["schema_version"] == "2.0"
        by_order[int(d["config"]["order"])] = d

    assert set(by_order.keys()) == {1, 2, 3, 4, 5}

    # 1 -> OOM
    assert by_order[1]["status"] == "oom"
    assert by_order[1]["error"]["returncode"] == 137
    assert "OOM killer" in by_order[1]["error"]["stderr_tail"]

    # 2 -> Missing JSON on exit 0 -> crash
    assert by_order[2]["status"] == "crash"
    assert by_order[2]["error"]["returncode"] == 0
    assert "Missing or invalid JSON" in by_order[2]["error"]["message"]

    # 3 -> Corrupt JSON -> crash
    assert by_order[3]["status"] == "crash"
    assert "Missing or invalid JSON" in by_order[3]["error"]["message"]

    # 4 -> Non-object JSON root -> crash
    assert by_order[4]["status"] == "crash"
    assert "root must be an object" in by_order[4]["error"]["message"]

    # 5 -> Timeout preserves pre-SIGTERM stderr
    assert by_order[5]["status"] == "timeout"
    assert "Exceeded timeout" in by_order[5]["error"]["message"]
    assert "pre-timeout diagnostic line" in by_order[5]["error"]["stderr_tail"]


# -----------------------------------------------------------------------------
# 7. required_json_fields (Warn-Once vs strict_required_fields Abort)
# -----------------------------------------------------------------------------
def test_runner_required_json_fields_warn_and_strict_abort(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    mesh_file = _write_file(tmp_path / "sq.mesh", "dummy\n")
    call_log = tmp_path / "calls.log"
    exe = _make_fake_executable(
        tmp_path / "minimal_bench.py",
        f"""
import json, pathlib, sys
args = sys.argv[1:]
out_file = pathlib.Path(args[args.index("--out-file") + 1])
run_id = args[args.index("--run-id") + 1]
with open({str(call_log)!r}, "a", encoding="utf-8") as fh:
    fh.write(run_id + "\\n")
out_file.write_text(json.dumps({{
    "schema_version": "2.0",
    "run_id": run_id,
    "status": "ok",
    "config": {{}},
    "problem_stats": {{"num_free_dofs": 16}},
}}), encoding="utf-8")
""",
    )

    # 7a. strict_required_fields = false -> warns once, runs both, exits 0
    cfg_warn = _write_file(
        tmp_path / "warn_req.toml",
        _base_experiment_toml(
            exe,
            tmp_path,
            tmp_path / "out_warn",
            extra_exp_lines=(
                'required_json_fields = ["num_free_dofs", "nonexistent_metric"]\n'
                "strict_required_fields = false"
            ),
        )
        + f'\n[[sweeps]]\nname = "s"\nmesh = "{mesh_file.name}"\norder = [2, 3]\n',
    )
    capsys.readouterr()
    assert run_benchmarks.main([str(cfg_warn)]) == 0
    err = capsys.readouterr().err
    assert err.count("missing required_json_fields") == 1
    assert "nonexistent_metric" in err
    assert len(call_log.read_text(encoding="utf-8").splitlines()) == 2

    # 7b. strict_required_fields = true -> aborts after 1st run, exits 1
    call_log.unlink()
    cfg_strict = _write_file(
        tmp_path / "strict_req.toml",
        _base_experiment_toml(
            exe,
            tmp_path,
            tmp_path / "out_strict",
            extra_exp_lines=(
                'required_json_fields = ["nonexistent_metric"]\n'
                "strict_required_fields = true"
            ),
        )
        + f'\n[[sweeps]]\nname = "s"\nmesh = "{mesh_file.name}"\norder = [2, 3]\n',
    )
    capsys.readouterr()
    assert run_benchmarks.main([str(cfg_strict)]) == 1
    assert "missing required_json_fields" in capsys.readouterr().err
    assert len(call_log.read_text(encoding="utf-8").splitlines()) == 1


# -----------------------------------------------------------------------------
# 8. --resume Preserves Snapshot/Env Metadata & Same-Second Dir Gets Suffix
# -----------------------------------------------------------------------------
def test_runner_resume_preserves_snapshot_and_unique_dir_suffix(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    mesh_file = _write_file(tmp_path / "sq.mesh", "dummy\n")
    exe = _make_fake_executable(
        tmp_path / "ok_bench.py",
        """
import json, pathlib, sys
args = sys.argv[1:]
out_file = pathlib.Path(args[args.index("--out-file") + 1])
run_id = args[args.index("--run-id") + 1]
out_file.write_text(json.dumps({
    "schema_version": "2.0",
    "run_id": run_id,
    "status": "ok",
    "config": {},
    "problem_stats": {"dim": 2, "order": 2, "num_elements": 4, "num_free_dofs": 9},
    "timings_sec": {"operator_assembly": 0.01, "solve": 0.01, "total_sec": 0.02},
    "convergence": {"converged": True, "iterations": 3, "initial_norm": 1.0, "final_norm": 1e-10},
}), encoding="utf-8")
""",
    )

    out_root = tmp_path / "results"
    cfg = _write_file(
        tmp_path / "runs.toml",
        _base_experiment_toml(exe, tmp_path, out_root, name="same_stamp")
        + f'\n[[cases]]\nmesh = "{mesh_file.name}"\norder = 2\n',
    )

    class _FixedDatetime:
        @classmethod
        def now(cls, tz: Any = None) -> datetime:
            return datetime(2026, 12, 18, 9, 0, 0, tzinfo=tz)

    monkeypatch.setattr(run_benchmarks, "datetime", _FixedDatetime)

    # First run creates 20261218_090000_same_stamp
    assert run_benchmarks.main([str(cfg)]) == 0
    dir1 = out_root / "20261218_090000_same_stamp"
    assert dir1.is_dir()

    # Second run at the exact same second gets _1 suffix without clobbering dir1
    assert run_benchmarks.main([str(cfg)]) == 0
    dir2 = out_root / "20261218_090000_same_stamp_1"
    assert dir2.is_dir()

    # Sentinel values in snapshot and env_metadata must NOT be overwritten on --resume
    snap = dir1 / "config_snapshot.toml"
    env_meta = dir1 / "env_metadata.json"
    snap.write_text("# original snapshot sentinel\n", encoding="utf-8")
    env_meta.write_text('{"sentinel": true}\n', encoding="utf-8")

    assert run_benchmarks.main([str(cfg), "--resume", str(dir1)]) == 0
    assert snap.read_text(encoding="utf-8") == "# original snapshot sentinel\n"
    assert json.loads(env_meta.read_text(encoding="utf-8")) == {"sentinel": True}


# -----------------------------------------------------------------------------
# 9. SIGINT Graceful Shutdown (Exit 130, No Failure Stub, No Leftover Temp Files)
# -----------------------------------------------------------------------------
def test_runner_sigint_graceful_shutdown(tmp_path: Path) -> None:
    mesh_file = _write_file(tmp_path / "sq.mesh", "dummy\n")
    ready_file = tmp_path / "child_started.flag"
    exe = _make_fake_executable(
        tmp_path / "slow_bench.py",
        f"""
import pathlib, time
pathlib.Path({str(ready_file)!r}).write_text("ready", encoding="utf-8")
time.sleep(30.0)
""",
    )

    out_root = tmp_path / "results"
    cfg = _write_file(
        tmp_path / "sigint.toml",
        _base_experiment_toml(exe, tmp_path, out_root, timeout_sec=60.0)
        + f'\n[[cases]]\nmesh = "{mesh_file.name}"\norder = 2\n',
    )

    proc = subprocess.Popen(
        [sys.executable, str(_BENCH_DIR / "run_benchmarks.py"), str(cfg)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    try:
        deadline = time.monotonic() + 8.0
        while not ready_file.exists():
            if proc.poll() is not None:
                out, err = proc.communicate()
                pytest.fail(f"Runner exited early ({proc.returncode}): {out}\n{err}")
            if time.monotonic() > deadline:
                proc.kill()
                out, err = proc.communicate()
                pytest.fail(f"Timed out waiting for child start: {out}\n{err}")
            time.sleep(0.05)

        proc.send_signal(signal.SIGINT)
        _stdout, stderr = proc.communicate(timeout=10.0)
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.communicate()

    assert proc.returncode == 130
    assert "--resume" in stderr

    res_dirs = list(out_root.iterdir())
    assert len(res_dirs) == 1
    runs_dir = res_dirs[0] / "runs"
    # Interrupted run must NOT leave a failure stub or temp files
    assert list(runs_dir.glob("*.json")) == []
    assert list(runs_dir.glob(".*.tmp")) == []


# -----------------------------------------------------------------------------
# 10. Full End-to-End Chaining: Stage 1 (Runner) -> Stage 2 (DB) -> Stage 3 (Plotter)
# -----------------------------------------------------------------------------
def test_full_stage1_to_stage2_to_stage3_chaining(tmp_path: Path) -> None:
    mesh_file = _write_file(
        tmp_path / "sq.mesh",
        "MFEM NURBS mesh v1.0\n\nFiniteElementSpace\nFiniteElementCollection: NURBS2\n",
    )
    exe = _make_fake_executable(
        tmp_path / "synth_cpp.py",
        """
import json, pathlib, sys
args = sys.argv[1:]
def get_arg(flag, default=None):
    return args[args.index(flag) + 1] if flag in args else default

out_file = pathlib.Path(get_arg("--out-file"))
run_id = get_arg("--run-id")
order = int(get_arg("--order", "2"))
r = int(get_arg("--ref-levels", "2"))
prec = get_arg("--prec", "kronecker-fd")

ne = 4 ** r
nfree = (2 ** r + order - 1) ** 2
t_solve = 0.005 * (2 ** r) * (3.0 if prec == "jacobi" else 1.0)
payload = {
    "schema_version": "2.0",
    "run_id": run_id,
    "status": "ok",
    "config": {"order": order, "ref_levels": r, "prec": prec},
    "problem_stats": {"dim": 2, "base_order": 2, "order": order, "num_elements": ne, "num_free_dofs": nfree},
    "timings_sec": {"operator_assembly": 0.01 * r, "prec_setup_total": 0.005 * r, "solve": t_solve, "total_sec": 0.015 * r + t_solve},
    "convergence": {"converged": True, "iterations": 8 if prec == "kronecker-fd" else 24, "initial_norm": 1.0, "final_norm": 1e-10},
    "verification": {"enabled": True, "prec_sym_err": 1e-15, "prec_stale_y_err": 0.0},
    "system": {"peak_rss_kb": 16384},
}
out_file.write_text(json.dumps(payload), encoding="utf-8")
""",
    )

    out_root = tmp_path / "results"
    runs_toml = _write_file(
        tmp_path / "runs.toml",
        _base_experiment_toml(exe, tmp_path, out_root, name="e2e_chain")
        + f"""
[meshes]
sq = "{mesh_file.name}"

[mesh_metadata.sq]
distortion = 0.0

[[sweeps]]
name = "chain_sweep"
mesh = "sq"
order = 2
ref_levels = "2..4"
prec = ["jacobi", "kronecker-fd"]
""",
    )

    plots_toml = _write_file(
        tmp_path / "plots.toml",
        """
[[plots]]
name = "chain_scaling"
kind = "line"
xscale = "log"
yscale = "log"
reference_slopes = [1.0]
sql = "SELECT num_free_dofs AS x, total_time_sec AS y, prec AS series FROM runs_ok ORDER BY prec, num_free_dofs"
""",
    )

    # Stage 1: Execute runner
    assert run_benchmarks.main([str(runs_toml)]) == 0
    res_dir = next(out_root.iterdir())

    # Stage 2: Build SQLite DB + CSV from Stage 1 output
    csv_path = res_dir / "summary.csv"
    assert build_db.main([str(res_dir), "--csv", str(csv_path), "--report"]) == 0
    db_path = res_dir / "results.db"
    assert db_path.is_file() and csv_path.is_file()

    conn = db.connect_db(db_path, read_only=True)
    try:
        cnt = conn.execute("SELECT COUNT(*) FROM runs_ok").fetchone()[0]
        assert cnt == 6
    finally:
        conn.close()

    # Stage 3: Render plot directly from Stage 2 DB
    assert plot_results.main([str(db_path), str(plots_toml)]) == 0
    png = res_dir / "plots" / "chain_scaling.png"
    assert png.is_file()
    assert png.read_bytes()[:8] == PNG_MAGIC
