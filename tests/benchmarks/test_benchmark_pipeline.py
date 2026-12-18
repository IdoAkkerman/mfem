"""Comprehensive end-to-end pytest acceptance suite for the 3-stage benchmark pipeline."""

from __future__ import annotations

import json
import math
from pathlib import Path
import stat
import sys
from typing import Any

import pytest

_BENCH_DIR = Path(__file__).resolve().parent
if str(_BENCH_DIR) not in sys.path:
    sys.path.insert(0, str(_BENCH_DIR))

import api_spec  # noqa: E402
import build_db  # noqa: E402
import config_schema  # noqa: E402
import db  # noqa: E402
import plot_results  # noqa: E402
import plotting  # noqa: E402
import run_benchmarks  # noqa: E402


PNG_MAGIC = b"\x89PNG\r\n\x1a\n"


def _write_file(path: Path, content: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    return path


def _make_fake_executable(tmp_path: Path, script_body: str) -> Path:
    exe = tmp_path / "fake_bench.py"
    exe.write_text(f"#!{sys.executable}\n{script_body}", encoding="utf-8")
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return exe


def _assert_valid_png(path: Path) -> None:
    assert path.is_file(), f"Missing PNG file: {path}"
    data = path.read_bytes()
    assert len(data) > 64, f"PNG file unexpectedly small: {path}"
    assert data[:8] == PNG_MAGIC, f"Invalid PNG magic header in {path}"


# -----------------------------------------------------------------------------
# Test 0: Exhaustive api_spec.toml, Numeric Shortcuts, and Strict No-WQ Policy
# -----------------------------------------------------------------------------
def test_api_spec_shortcuts_and_strict_validation(tmp_path: Path) -> None:
    spec = api_spec.load_api_spec()
    assert spec.schema_version == "2.0"

    # Exhaustive check: supported assemblies are ONLY legacy & kronecker (NO wq)
    assert spec.cli_params["assembly"].choices == ("legacy", "kronecker")
    assert "wq" not in spec.cli_params["assembly"].choices
    assert "wq_symmetrize" not in spec.cli_params
    assert "wq_interior_pts" not in spec.cli_params

    # Numeric shortcut expansion
    assert api_spec.expand_numeric_shortcut("2..6", spec) == [2, 3, 4, 5, 6]
    assert api_spec.expand_numeric_shortcut("2..6:2", spec) == [2, 4, 6]
    assert api_spec.expand_numeric_shortcut("0.0..0.5:0.25", spec) == [0.0, 0.25, 0.5]
    assert api_spec.expand_numeric_shortcut("log10(-4..-10:-2)", spec) == [
        1e-4,
        1e-6,
        1e-8,
        1e-10,
    ]
    assert api_spec.expand_numeric_shortcut("pow2(2..4)", spec) == [4, 8, 16]
    assert api_spec.expand_numeric_shortcut("@orders_even", spec) == [2, 4, 6]
    assert api_spec.expand_numeric_shortcut("@all_precs", spec) == [
        "none",
        "jacobi",
        "gs",
        "kronecker-fd",
    ]
    assert api_spec.expand_numeric_shortcut("plain_string", spec) is None
    assert api_spec.expand_numeric_shortcut("1...5", spec) is None

    # Overflow guard on functional shortcuts
    with pytest.raises(ValueError, match="overflow"):
        api_spec.expand_numeric_shortcut("log10(400..401)", spec)

    # Unsupported assembly="wq" rejected pre-flight
    with pytest.raises(ValueError, match="Unsupported value 'wq'"):
        api_spec.validate_cli_param_value("assembly", "wq", spec)

    # Order 0 rejected (must be -1 or >= 1)
    assert api_spec.validate_cli_param_value("order", -1, spec) == -1
    assert api_spec.validate_cli_param_value("order", 2, spec) == 2
    with pytest.raises(ValueError, match="order"):
        api_spec.validate_cli_param_value("order", 0, spec)

    # Incompatible combinations
    with pytest.raises(ValueError, match="kronecker_assembly_sparse_prec"):
        api_spec.validate_cli_combination(
            {"assembly": "kronecker", "prec": "jacobi"}, spec
        )
    with pytest.raises(ValueError, match="kronecker_assembly_sparse_prec"):
        api_spec.validate_cli_combination(
            {"assembly": "kronecker", "prec": "gs"}, spec
        )
    with pytest.raises(ValueError, match="zero_rtol_and_atol"):
        api_spec.validate_cli_combination({"rtol": 0.0, "atol": 0.0}, spec)

    # Tight tolerance (1e-16) must NOT be treated as 0.0
    api_spec.validate_cli_combination({"rtol": 1e-16, "atol": 0.0}, spec)
    api_spec.validate_cli_combination(
        {"assembly": "kronecker", "prec": "kronecker-fd"}, spec
    )

    # Verify shortcuts expand inside runs.toml sweeps
    mesh_file = _write_file(tmp_path / "m.mesh", "dummy\n")
    cfg_path = _write_file(
        tmp_path / "runs_shortcuts.toml",
        f"""
[experiment]
name = "shortcut_test"
executable = "echo"
working_dir = "{tmp_path.as_posix()}"
output_root = "{(tmp_path / 'out').as_posix()}"
timeout_sec = 10.0
openblas_threads = 1
omp_threads = 1

[meshes]
sq = "{mesh_file.name}"

[[sweeps]]
name = "s1"
mesh = "sq"
order = "2..6:2"
rtol = "log10(-4..-8:-2)"
prec = "@matrix_free_precs"
""",
    )
    plan = config_schema.load_and_expand_config(cfg_path)
    assert len(plan.runs) == 3 * 3 * 2
    assert sorted({r.cli_params["order"] for r in plan.runs}) == [2, 4, 6]
    assert sorted({r.cli_params["rtol"] for r in plan.runs}) == [1e-8, 1e-6, 1e-4]


# -----------------------------------------------------------------------------
# Test 1: Parameter Routing, [mesh_metadata], cli_allowlist, and [[plots]] Rejection
# -----------------------------------------------------------------------------
def test_parameter_routing_and_plots_rejection(tmp_path: Path) -> None:
    mesh_a = _write_file(tmp_path / "sq_a.mesh", "dummy\n")
    mesh_b = _write_file(tmp_path / "sq_b.mesh", "dummy\n")

    # 1a. Reject top-level [[plots]] in runs.toml
    bad_plots_cfg = _write_file(
        tmp_path / "bad_plots.toml",
        f"""
[experiment]
name = "bad"
executable = "echo"
working_dir = "{tmp_path.as_posix()}"
output_root = "{(tmp_path / 'out').as_posix()}"
timeout_sec = 10.0
openblas_threads = 1
omp_threads = 1

[[cases]]
mesh = "{mesh_a.name}"

[[plots]]
name = "nope"
kind = "line"
sql = "SELECT 1 AS x, 2 AS y"
""",
    )
    with pytest.raises(ValueError, match="plots\\.toml"):
        config_schema.load_and_expand_config(bad_plots_cfg)

    # 1b. Metadata keys and [mesh_metadata] excluded from CLI, persisted in metadata, affect run_id
    good_cfg = _write_file(
        tmp_path / "good_runs.toml",
        f"""
[experiment]
name = "routing_test"
executable = "echo"
working_dir = "{tmp_path.as_posix()}"
output_root = "{(tmp_path / 'out').as_posix()}"
timeout_sec = 10.0
openblas_threads = 1
omp_threads = 1
metadata_keys = ["mesh_name", "sweep_name", "continuity"]
cli_allowlist = ["mesh", "order", "ref_levels", "prec", "assembly", "solver"]

[meshes]
sq_a = "{mesh_a.name}"
sq_b = "{mesh_b.name}"

[mesh_metadata.sq_a]
distortion = 0.0

[mesh_metadata.sq_b]
distortion = 0.25

[[sweeps]]
name = "meta_sweep"
mesh = ["sq_a", "sq_b"]
continuity = ["C0", "Cp-1"]
order = 2
ref_levels = 3
prec = "kronecker-fd"
""",
    )
    plan = config_schema.load_and_expand_config(good_cfg)
    assert len(plan.runs) == 4
    run_ids = {r.run_id for r in plan.runs}
    assert len(run_ids) == 4  # continuity & distortion alter run_id

    for spec in plan.runs:
        assert "mesh_name" in spec.meta_params
        assert "continuity" in spec.meta_params
        assert "distortion" in spec.meta_params
        for mk in ("mesh_name", "continuity", "distortion", "sweep_name"):
            assert mk not in spec.cli_params
        argv = config_schema.build_cli_args(
            Path("/bin/true"), spec, tmp_path / "x.json"
        )
        argv_str = " ".join(argv)
        assert "--mesh-name" not in argv_str
        assert "--continuity" not in argv_str
        assert "--distortion" not in argv_str
        assert "--sweep-name" not in argv_str
        assert "--out-file" in argv
        assert "--run-id" in argv

    id1 = config_schema.compute_run_id({"order": 2}, {"distortion": 0.0})
    id2 = config_schema.compute_run_id({"order": 2}, {"distortion": 0.25})
    assert id1 != id2

    # 1c. cli_allowlist rejects disallowed flags
    bad_allow = _write_file(
        tmp_path / "bad_allow.toml",
        f"""
[experiment]
name = "allow_test"
executable = "echo"
working_dir = "{tmp_path.as_posix()}"
output_root = "{(tmp_path / 'out').as_posix()}"
timeout_sec = 10.0
openblas_threads = 1
omp_threads = 1
cli_allowlist = ["mesh", "order"]

[[cases]]
mesh = "{mesh_a.name}"
order = 2
ref_levels = 3
""",
    )
    with pytest.raises(ValueError, match="cli_allowlist"):
        config_schema.load_and_expand_config(bad_allow)


# -----------------------------------------------------------------------------
# Test 2: Runner Execution, Atomic Failure Stubs (ok/crash/timeout), and --resume
# -----------------------------------------------------------------------------
def test_runner_execution_fault_stubs_and_resume(tmp_path: Path) -> None:
    mesh_file = _write_file(tmp_path / "sq.mesh", "dummy\n")
    marker_file = tmp_path / "retry_fixed.flag"
    call_log = tmp_path / "calls.log"

    exe = _make_fake_executable(
        tmp_path,
        f"""
import json, pathlib, sys, time

args = sys.argv[1:]
def get_arg(flag, default=None):
    if flag in args:
        return args[args.index(flag) + 1]
    return default

prec = get_arg("--prec", "none")
out_file = pathlib.Path(get_arg("--out-file"))
run_id = get_arg("--run-id")
order = int(get_arg("--order", "2"))

with open({str(call_log)!r}, "a", encoding="utf-8") as logf:
    logf.write(f"{{run_id}}\\n")

fixed = pathlib.Path({str(marker_file)!r}).exists()

if prec == "jacobi" and not fixed:
    sys.stderr.write("MFEM abort: simulated crash failure\\n")
    sys.exit(2)

if prec == "gs" and not fixed:
    time.sleep(5.0)

payload = {{
    "schema_version": "2.0",
    "run_id": run_id,
    "status": "ok",
    "config": {{"order": order, "prec": prec}},
    "problem_stats": {{"dim": 2, "order": order, "num_elements": 64, "num_free_dofs": 81}},
    "timings_sec": {{"operator_assembly": 0.01, "prec_setup_total": 0.005, "solve": 0.02, "total_sec": 0.035}},
    "convergence": {{"converged": True, "iterations": 12, "initial_norm": 1.0, "final_norm": 1e-10, "residual_history": [1.0, 1e-5, 1e-10]}},
    "verification": {{"enabled": False, "prec_sym_err": None, "prec_stale_y_err": None}},
    "system": {{"peak_rss_kb": 16384}},
}}
out_file.write_text(json.dumps(payload), encoding="utf-8")
""",
    )

    out_root = tmp_path / "results"
    cfg_path = _write_file(
        tmp_path / "runs.toml",
        f"""
[experiment]
name = "runner_test"
executable = "{exe.as_posix()}"
working_dir = "{tmp_path.as_posix()}"
output_root = "{out_root.as_posix()}"
timeout_sec = 0.6
openblas_threads = 1
omp_threads = 1
metadata_keys = ["mesh_name", "sweep_name", "continuity"]

[meshes]
sq = "{mesh_file.name}"

[mesh_metadata.sq]
distortion = 0.0

[[sweeps]]
name = "faults"
mesh = "sq"
continuity = "Cp-1"
order = 2
ref_levels = 3
prec = ["kronecker-fd", "jacobi", "gs"]
""",
    )

    # Dry run first
    assert run_benchmarks.main([str(cfg_path), "--dry-run"]) == 0
    assert not out_root.exists()

    # Initial execution: 1 ok, 1 crash, 1 timeout -> exit code 1
    rc = run_benchmarks.main([str(cfg_path), "-j", "2"])
    assert rc == 1

    res_dirs = list(out_root.iterdir())
    assert len(res_dirs) == 1
    rdir = res_dirs[0]
    assert (rdir / "config_snapshot.toml").is_file()
    assert (rdir / "env_metadata.json").is_file()

    statuses = {}
    for jf in (rdir / "runs").glob("*.json"):
        d = json.loads(jf.read_text(encoding="utf-8"))
        assert d["schema_version"] == "2.0"
        assert d["metadata"]["mesh_name"] == "sq"
        assert d["metadata"]["distortion"] == 0.0
        assert d["metadata"]["continuity"] == "Cp-1"
        statuses[d["config"]["prec"]] = d["status"]
    assert statuses == {"kronecker-fd": "ok", "jacobi": "crash", "gs": "timeout"}

    first_calls = call_log.read_text(encoding="utf-8").splitlines()
    assert len(first_calls) == 3

    # Fix faults and --resume: skip 'ok' run and retry only the 2 failed runs
    marker_file.write_text("ok", encoding="utf-8")
    rc2 = run_benchmarks.main([str(cfg_path), "--resume", str(rdir)])
    assert rc2 == 0

    all_calls = call_log.read_text(encoding="utf-8").splitlines()
    assert len(all_calls) == 5

    for jf in (rdir / "runs").glob("*.json"):
        d = json.loads(jf.read_text(encoding="utf-8"))
        assert d["status"] == "ok"


# -----------------------------------------------------------------------------
# Test 3: Multi-Dir DB Builder, MEDIAN(), Derived runs_ok View, CSV & Report
# -----------------------------------------------------------------------------
def test_db_multi_dir_median_and_derived_view(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    d1 = tmp_path / "run_dir_1"
    d2 = tmp_path / "run_dir_2"
    (d1 / "runs").mkdir(parents=True)
    (d2 / "runs").mkdir(parents=True)

    _write_file(
        d1 / "env_metadata.json",
        json.dumps({"git_sha": "abcdef123456", "git_dirty": True, "cpu_model": "TestCPU"}),
    )

    def _ok_rec(
        run_id: str,
        solve_sec: float,
        *,
        h_val: float | None = None,
        num_elements: int = 64,
        hist: list[float] | None = None,
        sym_err: float = 1e-14,
    ) -> dict[str, Any]:
        ps: dict[str, Any] = {
            "dim": 2,
            "order": 2,
            "num_elements": num_elements,
            "num_free_dofs": 100,
            "full_sizes_1d": [12, 12],
            "free_sizes_1d": [10, 10],
            "matrix_nnz": 900,
        }
        if h_val is not None:
            ps["h"] = h_val
        return {
            "schema_version": "2.0",
            "run_id": run_id,
            "status": "ok",
            "config": {
                "mesh": "sq.mesh",
                "order": 2,
                "ref_levels": 3,
                "assembly": "legacy",
                "solver": "cg",
                "prec": "kronecker-fd",
                "rtol": 1e-10,
            },
            "metadata": {"mesh_name": "sq", "sweep_name": "s1", "distortion": 0.0},
            "problem_stats": ps,
            "timings_sec": {
                "operator_assembly": 0.1,
                "prec_setup_total": 0.05,
                "prec_univariate_assembly": 0.02,
                "prec_eigendecomp": 0.02,
                "prec_fd_construct": 0.005,
                "solve": solve_sec,
                "solve_repeats": [solve_sec * 0.9, solve_sec, solve_sec * 1.1],
                "total_sec": 0.15 + solve_sec,
            },
            "convergence": {
                "converged": True,
                "iterations": 10,
                "initial_norm": 2.0,
                "final_norm": 2e-10,
                "residual_history": hist if hist is not None else [2.0, 0.2, 0.02],
            },
            "verification": {
                "enabled": True,
                "prec_sym_err": sym_err,
                "prec_stale_y_err": 0.0,
            },
            "system": {"peak_rss_kb": 20480},
        }

    _write_file(d1 / "runs" / "run_dup_ok.json", json.dumps(_ok_rec("run_dup_ok", 1.0)))
    _write_file(
        d1 / "runs" / "run_dup_keep_ok.json",
        json.dumps(_ok_rec("run_dup_keep_ok", 0.5)),
    )
    _write_file(
        d1 / "runs" / "run_h_explicit.json",
        json.dumps(_ok_rec("run_h_explicit", 0.3, h_val=0.123, sym_err=1e-5)),
    )

    _write_file(d2 / "runs" / "run_dup_ok.json", json.dumps(_ok_rec("run_dup_ok", 2.0)))
    _write_file(
        d2 / "runs" / "run_dup_keep_ok.json",
        json.dumps(
            {
                "schema_version": "2.0",
                "run_id": "run_dup_keep_ok",
                "status": "timeout",
                "config": {"order": 2, "prec": "kronecker-fd"},
                "metadata": {"mesh_name": "sq"},
                "error": {"returncode": -15, "stderr_tail": "Error: timed out"},
            }
        ),
    )
    _write_file(d2 / "runs" / "run_extra.json", json.dumps(_ok_rec("run_extra", 4.0)))
    _write_file(
        d2 / "runs" / "run_crash.json",
        json.dumps(
            {
                "schema_version": "2.0",
                "run_id": "run_crash",
                "status": "crash",
                "config": {"order": 2, "prec": "jacobi"},
                "metadata": {"mesh_name": "sq"},
                "error": {
                    "returncode": 1,
                    "stderr_tail": "Verification failed: sparse matrix required",
                },
            }
        ),
    )

    out_db = tmp_path / "merged.db"
    out_csv = tmp_path / "summary.csv"
    assert (
        build_db.main(
            [str(d1), str(d2), "--out", str(out_db), "--csv", str(out_csv), "--report"]
        )
        == 0
    )
    assert out_db.is_file()
    assert out_csv.is_file()

    captured = capsys.readouterr()
    assert "Benchmark Report:" in captured.out
    assert "Verification Anomaly Digest" in captured.out
    assert "Failure & Non-Convergence Digest" in captured.out

    conn = db.connect_db(out_db, read_only=True)
    try:
        s_dup = conn.execute(
            "SELECT solve FROM runs_ok WHERE run_id='run_dup_ok'"
        ).fetchone()[0]
        assert math.isclose(s_dup, 2.0)
        s_keep = conn.execute(
            "SELECT solve, status FROM runs WHERE run_id='run_dup_keep_ok'"
        ).fetchone()
        assert s_keep[1] == "ok" and math.isclose(s_keep[0], 0.5)

        med_even = conn.execute("SELECT MEDIAN(solve) FROM runs_ok").fetchone()[0]
        assert math.isclose(med_even, 1.25)
        med_odd = conn.execute(
            "SELECT MEDIAN(solve) FROM runs_ok WHERE run_id != 'run_extra'"
        ).fetchone()[0]
        assert math.isclose(med_odd, 0.5)

        h_exp = conn.execute(
            "SELECT h_eff FROM runs_ok WHERE run_id='run_h_explicit'"
        ).fetchone()[0]
        h_comp = conn.execute(
            "SELECT h_eff FROM runs_ok WHERE run_id='run_dup_ok'"
        ).fetchone()[0]
        assert math.isclose(h_exp, 0.123)
        assert math.isclose(h_comp, 0.125)

        row = conn.execute(
            "SELECT p, peak_rss_mb, prec_other_setup, final_rel_residual "
            "FROM runs_ok WHERE run_id='run_dup_ok'"
        ).fetchone()
        assert row[0] == 2
        assert math.isclose(row[1], 20.0)
        assert math.isclose(row[2], 0.005)
        assert math.isclose(row[3], 1e-10)

        res = conn.execute(
            "SELECT iter, residual, rel_residual FROM residuals "
            "WHERE run_id='run_dup_ok' ORDER BY iter"
        ).fetchall()
        assert len(res) == 3
        assert math.isclose(res[0][2], 1.0)
        assert math.isclose(res[1][2], 0.1)
        assert math.isclose(res[2][2], 0.01)
    finally:
        conn.close()


# -----------------------------------------------------------------------------
# Test 4: Fail-Fast Validation Guards (Duplicates, Log Axes, Missing Cols, Typos)
# -----------------------------------------------------------------------------
def test_validation_duplicate_collision_and_log_guards(tmp_path: Path) -> None:
    import pandas as pd

    plotting.register_builtin_handlers()
    lh = plotting.get_handler("line")

    dup_df = pd.DataFrame(
        {"x": [10.0, 10.0, 20.0], "y": [1.0, 2.5, 3.0], "series": ["a", "a", "a"]}
    )
    spec = plotting.PlotSpec(name="dup_test", kind="line", sql="SELECT 1")
    with pytest.raises(plotting.ValidationError) as exc_info:
        lh.validate(dup_df, spec)
    msg = str(exc_info.value)
    assert "Duplicate rows" in msg and "10.0" in msg and "2.5" in msg

    bad_x_df = pd.DataFrame({"x": [0.0, 1.0], "y": [1.0, 2.0]})
    with pytest.raises(plotting.ValidationError, match="non-positive"):
        lh.validate(
            bad_x_df,
            plotting.PlotSpec(
                name="logx", kind="line", sql="SELECT 1", options={"xscale": "log"}
            ),
        )

    bad_y_df = pd.DataFrame({"x": [1.0, 2.0], "y": [1.0, -0.5]})
    with pytest.raises(plotting.ValidationError, match="non-positive"):
        lh.validate(
            bad_y_df,
            plotting.PlotSpec(
                name="logy", kind="line", sql="SELECT 1", options={"yscale": "log"}
            ),
        )

    miss_df = pd.DataFrame({"x": [1.0, 2.0], "z": [3.0, 4.0]})
    with pytest.raises(plotting.ValidationError, match="Missing required"):
        lh.validate(miss_df, spec)

    empty_df = pd.DataFrame(columns=["x", "y"])
    with pytest.raises(plotting.ValidationError, match="0 rows"):
        lh.validate(empty_df, spec)

    many_df = pd.DataFrame(
        {
            "x": [1.0, 2.0] * 4,
            "y": [1.0, 2.0] * 4,
            "series": ["s1", "s1", "s2", "s2", "s3", "s3", "s4", "s4"],
        }
    )
    with pytest.raises(plotting.ValidationError, match="max_series"):
        lh.validate(
            many_df,
            plotting.PlotSpec(
                name="card", kind="line", sql="SELECT 1", options={"max_series": 2}
            ),
        )

    typo_toml = _write_file(
        tmp_path / "typo_plots.toml",
        """
[[plots]]
name = "p1"
kind = "line"
xscal = "log"
sql = "SELECT 1 AS x, 2 AS y"
""",
    )
    with pytest.raises(ValueError, match="Did you mean.*xscale"):
        plotting.load_plots_config(typo_toml)


# -----------------------------------------------------------------------------
# Test 5: Label Renaming Precedence
# -----------------------------------------------------------------------------
def test_label_renaming_precedence() -> None:
    global_maps = {
        "series": {"kronecker-fd": "Global KFD", "jacobi": "Global Jacobi"},
        "x": {"k": "Global k-ref", "h": "Global h-ref"},
        "facet": {"square_affine": "Global Affine", "2": "Global Two"},
        "stage": {"solve": "Global Solve"},
    }
    spec = plotting.PlotSpec(
        name="lbl_test",
        kind="line",
        sql="SELECT 1",
        options={"facet_title_template": "Panel: {value}"},
        series_styles={"kronecker-fd": plotting.SeriesStyle(label="Per-Plot KFD")},
        positional_styles={2: plotting.SeriesStyle(label="Positional #2")},
        x_labels={"k": "Per-Plot k-ref"},
        facet_labels={"square_affine": "Per-Plot Affine"},
        stage_labels={"solve": {"label": "Per-Plot Solve", "color": "green"}},
    )
    lr = plotting.LabelResolver(global_maps, spec)

    assert lr.series_label("kronecker-fd", idx=0) == "Per-Plot KFD"
    assert lr.series_label("jacobi", idx=1) == "Positional #2"
    assert lr.series_label("jacobi", idx=0) == "Global Jacobi"
    assert lr.series_label("unmapped_s", idx=0) == "unmapped_s"

    assert lr.x_label("k") == "Per-Plot k-ref"
    assert lr.x_label("h") == "Global h-ref"
    assert lr.x_label("p") == "p"

    assert lr.facet_label("square_affine") == "Per-Plot Affine"
    assert lr.facet_label(2.0) == "Panel: Global Two"
    assert lr.facet_label(4.0) == "Panel: 4"

    assert lr.stage_label("solve") == "Per-Plot Solve"
    assert lr.stage_color("solve", "#000000") == plotting.NAMED_COLORS["green"]
    assert lr.stage_label("operator_assembly") == "Operator assembly"


# -----------------------------------------------------------------------------
# Test 6: PNG-Only Enforcement, --validate-only, and --inspect
# -----------------------------------------------------------------------------
def test_png_only_and_inspect_validate_only(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    rdir = tmp_path / "r1"
    (rdir / "runs").mkdir(parents=True)
    for r in (2, 3, 4):
        rec = {
            "schema_version": "2.0",
            "run_id": f"run_r{r}",
            "status": "ok",
            "config": {"order": 2, "ref_levels": r, "prec": "kronecker-fd"},
            "metadata": {"mesh_name": "sq"},
            "problem_stats": {
                "dim": 2,
                "order": 2,
                "num_elements": 4**r,
                "num_free_dofs": (2**r + 1) ** 2,
            },
            "timings_sec": {
                "operator_assembly": 0.01 * r,
                "prec_setup_total": 0.005 * r,
                "solve": 0.02 * r,
                "total_sec": 0.035 * r,
            },
            "convergence": {
                "converged": True,
                "iterations": 10 + r,
                "initial_norm": 1.0,
                "final_norm": 1e-10,
            },
            "verification": {"enabled": False},
            "system": {"peak_rss_kb": 10240},
        }
        _write_file(rdir / "runs" / f"run_r{r}.json", json.dumps(rec))

    db_path = tmp_path / "results.db"
    db.build_database([rdir], db_path)

    plots_toml = _write_file(
        tmp_path / "plots.toml",
        """
[[plots]]
name = "simple_line"
kind = "line"
tags = ["quick"]
xscale = "log"
yscale = "log"
sql = "SELECT num_free_dofs AS x, total_time_sec AS y, prec AS series FROM runs_ok ORDER BY num_free_dofs"
""",
    )

    out_plots = tmp_path / "out_plots"
    out_tables = tmp_path / "out_tables"

    rc_val = plot_results.main(
        [str(db_path), str(plots_toml), "--out-dir", str(out_plots), "--validate-only"]
    )
    assert rc_val == 0
    assert not out_plots.exists()

    rc_insp = plot_results.main(
        [str(db_path), str(plots_toml), "--inspect", "simple_line"]
    )
    assert rc_insp == 0
    insp_out = capsys.readouterr().out
    assert "Rows: 3" in insp_out
    assert "kronecker-fd" in insp_out
    assert "[PASS]" in insp_out

    rc_run = plot_results.main(
        [
            str(db_path),
            str(plots_toml),
            "--out-dir",
            str(out_plots),
            "--tables-dir",
            str(out_tables),
        ]
    )
    assert rc_run == 0
    files = list(out_plots.rglob("*"))
    pngs = [f for f in files if f.is_file() and f.suffix == ".png"]
    assert len(pngs) == 1
    _assert_valid_png(pngs[0])
    assert not any(
        f.suffix in {".pdf", ".svg", ".eps"} for f in files if f.is_file()
    )


# -----------------------------------------------------------------------------
# Test 7: Full End-to-End Acceptance Test Against configs/plots.example.toml (G01–G14 + Bonus)
# -----------------------------------------------------------------------------
def test_end_to_end_plots_example_toml_block_g(tmp_path: Path) -> None:
    rdir = tmp_path / "synth_suite"
    runs_dir = rdir / "runs"
    runs_dir.mkdir(parents=True)

    _write_file(
        rdir / "env_metadata.json",
        json.dumps(
            {
                "git_sha": "deadbeef1234",
                "git_dirty": False,
                "cpu_model": "Synthetic CPU",
            }
        ),
    )

    prec_factor = {"none": 12.0, "jacobi": 6.0, "gs": 3.5, "kronecker-fd": 1.0}
    mesh_dist = {
        "square_affine": 0.0,
        "square_dist": 0.35,
        "square_d010": 0.1,
        "square_d025": 0.25,
        "square_d050": 0.5,
    }

    written_ids: set[str] = set()

    def _emit_run(
        *,
        mesh_name: str,
        ref_strategy: str,
        continuity: str,
        order: int,
        ref_levels: int,
        assembly: str,
        prec: str,
        rtol: float = 1e-10,
        record_residuals: bool = True,
        status: str = "ok",
        converged: bool = True,
    ) -> None:
        distortion = mesh_dist[mesh_name]
        cli_p = {
            "mesh": f"meshes/{mesh_name}.mesh",
            "problem": "const-1",
            "ref_strategy": ref_strategy,
            "order": order,
            "ref_levels": ref_levels,
            "assembly": assembly,
            "solver": "cg",
            "prec": prec,
            "rtol": rtol,
            "atol": 0.0,
            "max_iter": 2000,
            "repeats": 3,
            "verify": True,
            "record_residuals": record_residuals,
        }
        meta_p = {
            "mesh_name": mesh_name,
            "continuity": continuity,
            "distortion": distortion,
        }
        run_id = config_schema.compute_run_id(cli_p, meta_p)
        if run_id in written_ids:
            return
        written_ids.add(run_id)

        if status != "ok":
            rec: dict[str, Any] = {
                "schema_version": "2.0",
                "run_id": run_id,
                "status": status,
                "config": cli_p,
                "metadata": {**meta_p, "sweep_name": "synthetic"},
                "problem_stats": None,
                "timings_sec": {"wall_runner_sec": 300.0},
                "convergence": None,
                "verification": None,
                "system": None,
                "error": {
                    "returncode": -15,
                    "message": "Simulated timeout",
                    "stderr_tail": "Error: timeout exceeded",
                    "command": ["fake_bench"],
                },
            }
            _write_file(runs_dir / f"{run_id}.json", json.dumps(rec))
            return

        ne = 4**ref_levels
        n1d = (2**ref_levels) + order + 1
        nfree = max(4, (n1d - 2) ** 2)
        pf = prec_factor[prec]
        dist_mult = 1.0 + 3.0 * distortion
        cont_mult = 1.4 if continuity == "C0" else 1.0
        rtol_mult = max(0.3, -math.log10(rtol) / 10.0)

        iters = max(
            4,
            int(
                round(
                    8
                    * pf
                    * dist_mult
                    * cont_mult
                    * rtol_mult
                    * (1.0 + 0.15 * order)
                    * (1.0 + 0.15 * ref_levels)
                )
            ),
        )
        if not converged:
            iters = 2000

        asm_time = (2.5e-5 if assembly == "legacy" else 4.0e-6) * nfree * (order**1.4)
        uni_t = 0.002 * (n1d**1.3) if prec == "kronecker-fd" else 0.0
        eig_t = 0.0015 * (n1d**1.5) if prec == "kronecker-fd" else 0.0
        fd_t = 0.0008 * n1d if prec == "kronecker-fd" else 0.0
        if prec == "none":
            setup_t = 0.0
        elif prec == "kronecker-fd":
            setup_t = uni_t + eig_t + fd_t
        else:
            setup_t = 0.001 * nfree * (1.5 if prec == "gs" else 0.8)

        solve_t = 1.5e-6 * nfree * iters * (1.0 + 0.05 * order)
        total_t = asm_time + setup_t + solve_t + 0.002
        init_norm = 1.0
        final_norm = (rtol * 0.65) if converged else (rtol * 50.0)

        hist: list[float] = []
        if record_residuals:
            n_steps = min(iters, 30)
            ratio = (final_norm / init_norm) ** (1.0 / max(1, n_steps))
            hist = [init_norm * (ratio**k) for k in range(n_steps + 1)]

        rec = {
            "schema_version": "2.0",
            "run_id": run_id,
            "status": "ok",
            "config": {**cli_p, "mesh_name": mesh_name, "requested_order": order},
            "metadata": {**meta_p, "sweep_name": "synthetic"},
            "problem_stats": {
                "dim": 2,
                "base_order": 2,
                "order": order,
                "num_elements": ne,
                "num_tdofs": n1d * n1d,
                "num_free_dofs": nfree,
                "num_ess_dofs": n1d * n1d - nfree,
                "full_sizes_1d": [n1d, n1d] if prec == "kronecker-fd" else [],
                "free_sizes_1d": [n1d - 2, n1d - 2] if prec == "kronecker-fd" else [],
                "matrix_nnz": nfree * (2 * order + 1) ** 2
                if assembly == "legacy"
                else 0,
            },
            "timings_sec": {
                "mesh_load": 0.0005,
                "refinement": 0.0005,
                "fespace_setup": 0.0005,
                "operator_assembly": asm_time,
                "rhs_assembly": 0.0005,
                "prec_setup_total": setup_t,
                "prec_univariate_assembly": uni_t,
                "prec_eigendecomp": eig_t,
                "prec_fd_construct": fd_t,
                "solve": solve_t,
                "solve_repeats": [solve_t * 0.98, solve_t, solve_t * 1.02],
                "solve_per_iter": solve_t / iters,
                "total_sec": total_t,
            },
            "convergence": {
                "converged": converged,
                "iterations": iters,
                "initial_norm": init_norm,
                "final_norm": final_norm,
                "avg_reduction_factor": (final_norm / init_norm) ** (1.0 / iters),
                "residual_history": hist,
            },
            "verification": {
                "enabled": True,
                "prec_sym_err": 1e-14 if prec != "none" else None,
                "prec_stale_y_err": 0.0 if prec != "none" else None,
            },
            "system": {"peak_rss_kb": 16384 + nfree * 4},
        }
        _write_file(runs_dir / f"{run_id}.json", json.dumps(rec))

    all_precs = ("none", "jacobi", "gs", "kronecker-fd")

    # 1. Scaling & Distortion sweeps (k-refinement, Cp-1)
    for m in (
        "square_affine",
        "square_dist",
        "square_d010",
        "square_d025",
        "square_d050",
    ):
        for p in (2, 4, 6):
            for r in (3, 4, 5):
                for prec in all_precs:
                    is_nc = (
                        m == "square_dist" and p == 4 and r == 5 and prec == "none"
                    )
                    _emit_run(
                        mesh_name=m,
                        ref_strategy="k",
                        continuity="Cp-1",
                        order=p,
                        ref_levels=r,
                        assembly="legacy",
                        prec=prec,
                        converged=not is_nc,
                    )

    # 2. Continuity (p-refinement, C0) + injected timeout
    for m in ("square_affine", "square_dist"):
        for p in (2, 4, 6):
            for prec in all_precs:
                is_timeout = m == "square_affine" and p == 4 and prec == "none"
                _emit_run(
                    mesh_name=m,
                    ref_strategy="p",
                    continuity="C0",
                    order=p,
                    ref_levels=4,
                    assembly="legacy",
                    prec=prec,
                    status="timeout" if is_timeout else "ok",
                )

    # 3. h-refinement baseline (order=2, r=4)
    for prec in all_precs:
        _emit_run(
            mesh_name="square_affine",
            ref_strategy="h",
            continuity="Cp-1",
            order=2,
            ref_levels=4,
            assembly="legacy",
            prec=prec,
        )

    # 4. Tolerance sweep (p=4, r=4)
    for m in ("square_affine", "square_dist"):
        for rtol in (1e-4, 1e-6, 1e-8, 1e-10):
            for prec in all_precs:
                _emit_run(
                    mesh_name=m,
                    ref_strategy="k",
                    continuity="Cp-1",
                    order=4,
                    ref_levels=4,
                    assembly="legacy",
                    prec=prec,
                    rtol=rtol,
                )

    # 5. Kronecker assembly comparison (strictly legacy vs kronecker — NO wq)
    for p in (2, 4, 6):
        for r in (3, 4, 5):
            _emit_run(
                mesh_name="square_affine",
                ref_strategy="k",
                continuity="Cp-1",
                order=p,
                ref_levels=r,
                assembly="kronecker",
                prec="kronecker-fd",
            )

    db_path = tmp_path / "results.db"
    assert build_db.main([str(rdir), "--out", str(db_path)]) == 0

    plots_example = _BENCH_DIR / "configs" / "plots.example.toml"
    assert plots_example.is_file()

    out_plots = tmp_path / "plots"
    out_tables = tmp_path / "tables"

    rc = plot_results.main(
        [
            str(db_path),
            str(plots_example),
            "--out-dir",
            str(out_plots),
            "--tables-dir",
            str(out_tables),
        ]
    )
    assert rc == 0

    expected_graphs = [
        "G01_total_time_vs_dofs",
        "G02_iterations_vs_dofs",
        "G03_setup_time_vs_dofs",
        "G04_total_time_vs_h",
        "G05_total_time_vs_p_continuity",
        "G06_iterations_vs_p_continuity",
        "G07_iterations_vs_distortion",
        "G08_total_time_vs_distortion",
        "G09_final_residual_vs_distortion",
        "G10_residual_convergence_distortion",
        "G11_iterations_vs_tolerance",
        "G12_final_residual_vs_tolerance",
        "G13_total_time_vs_ref_strategy",
        "G14_iterations_vs_ref_strategy",
        "laplace_2d_legacy_vs_kronecker_asm",
        "assembly_speedup_sql_join",
        "timing_breakdown_stacked",
    ]
    for name in expected_graphs:
        _assert_valid_png(out_plots / f"{name}.png")

    _assert_valid_png(out_tables / "table_2d_summary.png")
    md_file = out_tables / "table_2d_summary.md"
    assert md_file.is_file()
    md_text = md_file.read_text(encoding="utf-8")
    assert "Kronecker-FD" in md_text
    assert "**" in md_text


# -----------------------------------------------------------------------------
# Test 8: Direct Validation of Shipped configs/runs.example.toml
# -----------------------------------------------------------------------------
def test_runs_example_toml_valid_and_no_sweep_collisions() -> None:
    runs_example = _BENCH_DIR / "configs" / "runs.example.toml"
    assert runs_example.is_file()

    plan = config_schema.load_and_expand_config(runs_example)
    assert len(plan.runs) > 0
    assert plan.excluded_count == 3  # square_d050, ref_levels=5, prec=none across orders 2,4,6

    logical_keys: set[tuple[Any, ...]] = set()
    for spec in plan.runs:
        p = spec.all_params
        key = (
            p.get("mesh_name"),
            p.get("problem"),
            p.get("ref_strategy"),
            p.get("continuity"),
            p.get("order"),
            p.get("ref_levels"),
            p.get("assembly"),
            p.get("solver"),
            p.get("prec"),
            p.get("rtol"),
        )
        assert key not in logical_keys, f"Logical sweep collision detected: {key}"
        logical_keys.add(key)


# -----------------------------------------------------------------------------
# Test 9: Regression Tests for Subtle Edge Cases & Bug Fixes
# -----------------------------------------------------------------------------
def test_regression_edge_cases(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    import matplotlib.pyplot as plt
    import pandas as pd
    import plotting.bar_handler as bh_mod
    import plotting.line_handler as lh_mod

    plotting.register_builtin_handlers()

    # 9a. int vs float canonicalization produces identical run_id for float CLI params
    mesh_f = _write_file(tmp_path / "sq.mesh", "dummy\n")
    cfg_a = _write_file(
        tmp_path / "float_canon.toml",
        f"""
[experiment]
name = "canon"
executable = "echo"
working_dir = "{tmp_path.as_posix()}"
output_root = "{(tmp_path / 'out').as_posix()}"
timeout_sec = 10.0
openblas_threads = 1
omp_threads = 1

[[cases]]
name = "c1"
mesh = "{mesh_f.name}"
atol = 0

[[cases]]
name = "c2"
mesh = "{mesh_f.name}"
atol = 0.0
""",
    )
    plan = config_schema.load_and_expand_config(cfg_a)
    assert len(plan.runs) == 1

    # 9b. Pre-flight NURBS header inspection catches h-refinement elevation & order < base_order
    nurbs1 = _write_file(
        tmp_path / "square_nurbs1.mesh",
        "MFEM NURBS mesh v1.0\n\nFiniteElementSpace\nFiniteElementCollection: NURBS1\n",
    )
    exe = _make_fake_executable(tmp_path, "import sys; sys.exit(0)\n")
    bad_href = _write_file(
        tmp_path / "bad_href.toml",
        f"""
[experiment]
name = "bad_href"
executable = "{exe.as_posix()}"
working_dir = "{tmp_path.as_posix()}"
output_root = "{(tmp_path / 'out').as_posix()}"
timeout_sec = 10.0
openblas_threads = 1
omp_threads = 1

[[cases]]
mesh = "{nurbs1.name}"
ref_strategy = "h"
order = 2
ref_levels = 2
""",
    )
    assert run_benchmarks.main([str(bad_href), "--dry-run"]) == 1

    # 9c. SeriesStyle merge preserves positional linewidth when named override only sets label
    spec = plotting.PlotSpec(
        name="style_merge",
        kind="line",
        sql="SELECT 1",
        positional_styles={
            1: plotting.SeriesStyle(
                linewidth=3.2,
                alpha=0.6,
                _explicit_fields=frozenset({"linewidth", "alpha"}),
            )
        },
        series_styles={
            "legacy": plotting.SeriesStyle(
                label="Custom Legacy", _explicit_fields=frozenset({"label"})
            )
        },
    )
    resolved = plotting.resolve_series_style(
        "legacy",
        0,
        spec,
        plotting.PALETTES["okabe_ito"],
        plotting.LabelResolver({}, spec),
    )
    assert resolved.label == "Custom Legacy"
    assert math.isclose(resolved.linewidth, 3.2)
    assert math.isclose(resolved.alpha, 0.6)

    # 9d. 6-digit float precision & NaN safety in fmt_clean_scalar
    assert plotting.fmt_clean_scalar(1.0000001) != plotting.fmt_clean_scalar(1.0000002)
    assert plotting.fmt_clean_scalar(float("nan")) == ""

    # 9e. Log-scale xlim/ylim rejects <= 0 in validate()
    lh = plotting.get_handler("line")
    df_ok = pd.DataFrame({"x": [1.0, 10.0], "y": [1.0, 10.0]})
    with pytest.raises(plotting.ValidationError, match="ylim bounds must be > 0"):
        lh.validate(
            df_ok,
            plotting.PlotSpec(
                name="bad_ylim",
                kind="line",
                sql="SELECT 1",
                options={"yscale": "log", "ylim": [0, "auto"]},
            ),
        )

    # 9f. Multi-facet share_x=True + invert_x=True stays inverted on even facet counts
    df_mf = pd.DataFrame(
        {
            "x": [0.5, 0.25, 0.5, 0.25],
            "y": [1.0, 4.0, 2.0, 8.0],
            "facet": ["f1", "f1", "f2", "f2"],
        }
    )
    mf_spec = plotting.PlotSpec(
        name="mf_invert",
        kind="line",
        sql="SELECT 1",
        options={"share_x": True, "invert_x": True, "xscale": "log", "yscale": "log"},
    )
    captured_inv: list[bool] = []
    orig_save_png = lh_mod.save_png

    def _spy_save(fig: Any, out_path: Path, dpi: int = 300) -> Path:
        captured_inv.extend(ax.xaxis_inverted() for ax in fig.axes if ax.get_visible())
        return orig_save_png(fig, out_path, dpi=dpi)

    lh_mod.save_png = _spy_save
    try:
        lh.render(
            df_mf,
            mf_spec,
            plotting.PlotDefaults(),
            plotting.LabelResolver({}, mf_spec),
            tmp_path,
        )
    finally:
        lh_mod.save_png = orig_save_png
    assert captured_inv == [True, True]

    # 9g. SQLite read_only connection with spaces in path + metadata column named 'p'
    spaced_dir = tmp_path / "dir with spaces"
    (spaced_dir / "runs").mkdir(parents=True)
    _write_file(
        spaced_dir / "runs" / "r1.json",
        json.dumps(
            {
                "schema_version": "2.0",
                "run_id": "r1",
                "status": "ok",
                "config": {"order": 3, "prec": "none"},
                "metadata": {"mesh_name": "sq", "p": "custom_meta_p"},
                "problem_stats": {
                    "dim": 2,
                    "order": 3,
                    "num_elements": 16,
                    "num_free_dofs": 25,
                },
                "timings_sec": {
                    "operator_assembly": 0.1,
                    "solve": 0.2,
                    "total_sec": 0.3,
                },
                "convergence": {
                    "converged": True,
                    "iterations": 5,
                    "initial_norm": 1.0,
                    "final_norm": 1e-10,
                },
                "verification": {"enabled": False},
                "system": {"peak_rss_kb": 4096},
            }
        ),
    )
    spaced_db = spaced_dir / "results.db"
    db.build_database([spaced_dir], spaced_db)
    conn = db.connect_db(spaced_db, read_only=True)
    try:
        assert conn.execute("SELECT p FROM runs_ok").fetchone()[0] == 3
        csv_p = db.export_summary_csv(conn, spaced_dir / "summary.csv")
        assert csv_p.is_file()
    finally:
        conn.close()

    # 9h. TableHandler resets dark theme rcParams cleanly
    plotting.configure_matplotlib_theme(plotting.PlotDefaults(theme="dark"))
    th = plotting.get_handler("table")
    t_df = pd.DataFrame(
        {"row_key": ["a", "b"], "col_key": ["c1", "c1"], "val": [1, 2]}
    )
    t_spec = plotting.PlotSpec(name="white_tbl", kind="table", sql="SELECT 1")
    out_files = th.render(
        t_df,
        t_spec,
        plotting.PlotDefaults(theme="dark"),
        plotting.LabelResolver({}, t_spec),
        tmp_path,
    )
    _assert_valid_png(out_files[0])
    assert plt.rcParams["figure.facecolor"] == "white"

    # 9i. [mesh_metadata] overrides [defaults], and sweep/case overrides [mesh_metadata]
    meta_prec_cfg = _write_file(
        tmp_path / "meta_precedence.toml",
        f"""
[experiment]
name = "meta_prec"
executable = "echo"
working_dir = "{tmp_path.as_posix()}"
output_root = "{(tmp_path / 'out').as_posix()}"
timeout_sec = 10.0
openblas_threads = 1
omp_threads = 1
metadata_keys = ["mesh_name", "sweep_name", "distortion"]

[meshes]
sq_d = "{mesh_f.name}"

[mesh_metadata.sq_d]
distortion = 0.25

[defaults]
distortion = 0.0

[[cases]]
name = "uses_mesh_meta"
mesh = "sq_d"

[[cases]]
name = "case_overrides_mesh_meta"
mesh = "sq_d"
distortion = 0.5
""",
    )
    mp_plan = config_schema.load_and_expand_config(meta_prec_cfg)
    by_name = {r.sweep_name: r for r in mp_plan.runs}
    assert math.isclose(by_name["uses_mesh_meta"].meta_params["distortion"], 0.25)
    assert math.isclose(
        by_name["case_overrides_mesh_meta"].meta_params["distortion"], 0.5
    )

    # 9j. --resume fails cleanly on nonexistent directory instead of creating it
    resume_cfg = _write_file(
        tmp_path / "resume_check.toml",
        f"""
[experiment]
name = "resume_check"
executable = "{exe.as_posix()}"
working_dir = "{tmp_path.as_posix()}"
output_root = "{(tmp_path / 'out').as_posix()}"
timeout_sec = 10.0
openblas_threads = 1
omp_threads = 1

[[cases]]
mesh = "{mesh_f.name}"
""",
    )
    capsys.readouterr()
    nonexistent_resume = tmp_path / "does_not_exist_resume"
    assert (
        run_benchmarks.main([str(resume_cfg), "--resume", str(nonexistent_resume)]) == 1
    )
    assert "--resume directory does not exist" in capsys.readouterr().err
    assert not nonexistent_resume.exists()

    # 9k. BarHandler share_y=True applies log headroom once (not 2.2^k) and does not clip Panel 2
    bh = plotting.get_handler("bar")
    df_sy = pd.DataFrame(
        {
            "x": ["h", "h"],
            "y": [1.0, 100.0],
            "series": ["s1", "s1"],
            "facet": ["f1", "f2"],
        }
    )
    sy_spec = plotting.PlotSpec(
        name="bar_sharey",
        kind="bar",
        sql="SELECT 1",
        options={
            "share_y": True,
            "yscale": "log",
            "annotate_values": True,
        },
    )
    captured_ylim: list[tuple[float, float]] = []
    orig_bh_save = bh_mod.save_png

    def _spy_bh_save(fig: Any, out_path: Path, dpi: int = 300) -> Path:
        captured_ylim.extend(ax.get_ylim() for ax in fig.axes if ax.get_visible())
        return orig_bh_save(fig, out_path, dpi=dpi)

    bh_mod.save_png = _spy_bh_save
    try:
        bh.render(
            df_sy,
            sy_spec,
            plotting.PlotDefaults(),
            plotting.LabelResolver({}, sy_spec),
            tmp_path,
        )
    finally:
        bh_mod.save_png = orig_bh_save
    assert len(captured_ylim) == 2
    assert 150.0 <= captured_ylim[0][1] <= 450.0
    assert math.isclose(captured_ylim[0][1], captured_ylim[1][1])
