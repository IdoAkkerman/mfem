"""Isolated unit tests for DatabaseCatalog (dynamic JSON -> SQLite DDL)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from kronecker_simulations.database_catalog import (
    CatalogError,
    build_catalog,
    connect_db,
    format_catalog_summary,
)


def _write_run(run_dir: Path, name: str, payload: dict) -> None:
    runs_sub = run_dir / "runs"
    runs_sub.mkdir(parents=True, exist_ok=True)
    (runs_sub / f"{name}.json").write_text(json.dumps(payload), encoding="utf-8")


def test_dynamic_schema_and_arbitrary_new_timings_and_series(tmp_path: Path) -> None:
    rdir = tmp_path / "20261219_010000_exp"
    (rdir / "runs").mkdir(parents=True)
    (rdir / "env_metadata.json").write_text(
        json.dumps({"git_sha": "abc123", "cpu": "test-cpu"}), encoding="utf-8"
    )

    _write_run(
        rdir,
        "run_1",
        {
            "schema_version": "1",
            "run_id": "run_1",
            "status": "ok",
            "metadata": {"mesh_name": "square_affine", "separable": True},
            "params": {"order": 2, "prec": "none"},
            "metrics": {"num_free_dofs": 64, "iterations": 10, "converged": True},
            "timings": {"operator_assembly": 0.01, "solve": 0.02},
            "series": {"residual": [1.0, 1e-5, 1e-10]},
        },
    )
    _write_run(
        rdir,
        "run_2",
        {
            "schema_version": "1",
            "run_id": "run_2",
            "status": "ok",
            "metadata": {"mesh_name": "square_affine", "separable": True},
            "params": {"order": 4, "prec": "kronecker-fd"},
            "metrics": {
                "num_free_dofs": 256,
                "iterations": 1,
                "converged": True,
                "extra_metric": 3.5,
            },
            "timings": {
                "operator_assembly": 0.004,
                "brand_new_stage": 0.007,
                "solve": 0.001,
            },
            "series": {"residual": [1.0, 1e-12], "repeats": [0.0011, 0.0010]},
        },
    )
    _write_run(
        rdir,
        "run_3",
        {
            "schema_version": "1",
            "run_id": "run_3",
            "status": "timeout",
            "metadata": {"mesh_name": "square_affine"},
            "params": {"order": 8, "prec": "none"},
            "error": {"returncode": -15, "stderr": "killed"},
        },
    )

    manifest = build_catalog(
        [rdir],
        views={
            "custom_view": "SELECT run_id, num_free_dofs, brand_new_stage FROM runs_ok"
        },
    )
    assert manifest.total_runs == 3
    assert manifest.status_counts == {"ok": 2, "timeout": 1}
    assert manifest.timing_stages == ["brand_new_stage", "operator_assembly", "solve"]
    assert manifest.series_names == ["repeats", "residual"]
    assert "custom_view" in manifest.views
    assert "brand_new_stage" in format_catalog_summary(manifest)

    conn = connect_db(manifest.db_path, read_only=True)
    try:
        rows_r1 = conn.execute(
            "SELECT stage FROM timings WHERE run_id = 'run_1' ORDER BY stage"
        ).fetchall()
        assert [r["stage"] for r in rows_r1] == ["operator_assembly", "solve"]

        wide = {
            r["run_id"]: dict(r)
            for r in conn.execute("SELECT * FROM runs_ok").fetchall()
        }
        assert wide["run_1"]["brand_new_stage"] is None
        assert wide["run_2"]["brand_new_stage"] == pytest.approx(0.007)
        assert wide["run_2"]["total_timings_sec"] == pytest.approx(0.012)

        assert conn.execute("SELECT COUNT(*) FROM runs_full").fetchone()[0] == 3
        assert conn.execute("SELECT COUNT(*) FROM runs_ok").fetchone()[0] == 2

        med = conn.execute("SELECT MEDIAN(iterations) FROM runs_ok").fetchone()[0]
        assert med == pytest.approx(5.5)
        assert conn.execute("SELECT POWER(2, 3)").fetchone()[0] == pytest.approx(8.0)

        cv = conn.execute("SELECT COUNT(*) FROM custom_view").fetchone()[0]
        assert cv == 2
    finally:
        conn.close()


def test_catalog_widens_int_to_real_and_rejects_type_conflict(tmp_path: Path) -> None:
    rdir = tmp_path / "widen"
    _write_run(rdir, "a", {"run_id": "a", "status": "ok", "metrics": {"val": 1}})
    _write_run(rdir, "b", {"run_id": "b", "status": "ok", "metrics": {"val": 2.5}})
    manifest = build_catalog([rdir])
    val_col = next(c for c in manifest.columns if c.name == "val")
    assert val_col.sql_type == "REAL"

    bad_dir = tmp_path / "conflict"
    _write_run(bad_dir, "a", {"run_id": "a", "status": "ok", "params": {"x": 4}})
    _write_run(bad_dir, "b", {"run_id": "b", "status": "ok", "params": {"x": "four"}})
    with pytest.raises(CatalogError, match="type conflict for column 'x'"):
        build_catalog([bad_dir])


def test_catalog_rejects_duplicate_run_id_and_timing_collision(tmp_path: Path) -> None:
    d1 = tmp_path / "d1"
    d2 = tmp_path / "d2"
    _write_run(d1, "r1", {"run_id": "dup", "status": "ok"})
    _write_run(d2, "r1", {"run_id": "dup", "status": "ok"})
    with pytest.raises(CatalogError, match="Duplicate run_id"):
        build_catalog([d1, d2], db_path=tmp_path / "out.db")

    collide = tmp_path / "collide"
    _write_run(
        collide,
        "r1",
        {
            "run_id": "r1",
            "status": "ok",
            "metrics": {"solve": 1.0},
            "timings": {"solve": 1.0},
        },
    )
    with pytest.raises(CatalogError, match="collides with a column in 'runs'"):
        build_catalog([collide])
