"""Isolated unit tests for DataQuery, including column-order permutation invariance."""

from __future__ import annotations

import itertools
import json
from pathlib import Path

import pandas as pd
import pytest

from kronecker_simulations.database_catalog import build_catalog
from kronecker_simulations.data_query import (
    InputContract,
    QueryError,
    extract_column_sources,
    run_chart_query,
)

LINE_CONTRACT = InputContract(
    required=("x", "y"),
    optional=("series", "facet", "converged", "yerr"),
    unique_keys=("facet", "series", "x"),
    numeric_cols=("y", "yerr"),
)

BAR_CONTRACT = InputContract(
    required=("x", "y"),
    optional=("series", "facet", "status", "converged", "yerr"),
    unique_keys=("facet", "series", "x"),
    numeric_cols=("y", "yerr"),
    allow_non_ok_null_y=True,
)


def _make_sample_db(tmp_path: Path) -> Path:
    rdir = tmp_path / "run_sample"
    runs_sub = rdir / "runs"
    runs_sub.mkdir(parents=True)

    payloads = [
        {
            "run_id": "r1",
            "status": "ok",
            "params": {"p": 2, "prec": "none", "mesh": "affine"},
            "metrics": {"num_free_dofs": 64, "iterations": 10, "converged": True},
            "timings": {"solve": 0.01},
        },
        {
            "run_id": "r2",
            "status": "ok",
            "params": {"p": 2, "prec": "kronecker-fd", "mesh": "affine"},
            "metrics": {"num_free_dofs": 64, "iterations": 1, "converged": True},
            "timings": {"solve": 0.001},
        },
        {
            "run_id": "r3",
            "status": "ok",
            "params": {"p": 4, "prec": "none", "mesh": "affine"},
            "metrics": {"num_free_dofs": 256, "iterations": 40, "converged": True},
            "timings": {"solve": 0.05},
        },
        {
            "run_id": "r4",
            "status": "ok",
            "params": {"p": 4, "prec": "kronecker-fd", "mesh": "affine"},
            "metrics": {"num_free_dofs": 256, "iterations": 1, "converged": True},
            "timings": {"solve": 0.002},
        },
        {
            "run_id": "r5",
            "status": "timeout",
            "params": {"p": 8, "prec": "none", "mesh": "affine"},
            "error": {"returncode": -15, "stderr": ""},
        },
    ]
    for p in payloads:
        (runs_sub / f"{p['run_id']}.json").write_text(json.dumps(p), encoding="utf-8")

    manifest = build_catalog([rdir])
    return manifest.db_path


def test_column_order_permutation_invariance(tmp_path: Path) -> None:
    """Reordering columns in SQL SELECT must yield bit-for-bit identical ChartData."""
    db_path = _make_sample_db(tmp_path)
    projections = [
        "num_free_dofs AS x",
        "solve AS y",
        "prec AS series",
        "mesh AS facet",
        "converged",
    ]

    reference = run_chart_query(
        db_path,
        f"SELECT {', '.join(projections)} FROM runs_ok ORDER BY prec, num_free_dofs",
        LINE_CONTRACT,
        plot_name="perm_ref",
        positive_cols=("x", "y"),
    )
    assert reference.columns == ("x", "y", "series", "facet", "converged")
    assert reference.column_sources == {
        "x": "num_free_dofs",
        "y": "solve",
        "series": "prec",
        "facet": "mesh",
        "converged": "converged",
    }

    test_orders = [
        list(reversed(projections)),
        [projections[3], projections[1], projections[4], projections[0], projections[2]],
        [projections[2], projections[0], projections[3], projections[1], projections[4]],
    ]
    for perm in itertools.islice(itertools.permutations(projections), 12):
        test_orders.append(list(perm))

    for order in test_orders:
        sql = f"SELECT {', '.join(order)} FROM runs_ok ORDER BY prec, num_free_dofs"
        result = run_chart_query(
            db_path,
            sql,
            LINE_CONTRACT,
            plot_name="perm_test",
            positive_cols=("x", "y"),
        )
        assert result.columns == reference.columns
        assert result.column_sources == reference.column_sources
        pd.testing.assert_frame_equal(result.df, reference.df)


def test_extract_column_sources_handles_cte_table_prefix_and_expressions() -> None:
    sql = """
    -- Leading comment
    WITH filtered AS (SELECT * FROM runs_ok)
    SELECT
        f.p AS x,
        f."solve" AS y,
        f.num_free_dofs / f.iterations AS yerr,
        prec AS series
    FROM filtered f
    """
    src = extract_column_sources(sql)
    assert src == {"x": "p", "y": "solve", "series": "prec"}
    assert "yerr" not in src


def test_data_query_rejects_empty_missing_extra_and_duplicates(tmp_path: Path) -> None:
    db_path = _make_sample_db(tmp_path)

    with pytest.raises(QueryError, match="0 rows"):
        run_chart_query(
            db_path, "SELECT p AS x, solve AS y FROM runs_ok WHERE p = 999", LINE_CONTRACT
        )

    with pytest.raises(QueryError, match="Missing required SQL column"):
        run_chart_query(db_path, "SELECT p AS x FROM runs_ok", LINE_CONTRACT)

    with pytest.raises(QueryError, match="did you mean 'series'"):
        run_chart_query(
            db_path,
            "SELECT num_free_dofs AS x, solve AS y, prec AS serie FROM runs_ok",
            LINE_CONTRACT,
        )

    with pytest.raises(QueryError, match="Duplicate rows"):
        run_chart_query(
            db_path,
            "SELECT num_free_dofs AS x, solve AS y FROM runs_ok",
            LINE_CONTRACT,
        )


def test_data_query_log_positivity_min_points_and_cardinality(tmp_path: Path) -> None:
    db_path = _make_sample_db(tmp_path)

    with pytest.raises(QueryError, match="Log-scale column 'y'"):
        run_chart_query(
            db_path,
            "SELECT num_free_dofs AS x, 0.0 AS y, prec AS series FROM runs_ok",
            LINE_CONTRACT,
            positive_cols=("y",),
        )

    with pytest.raises(QueryError, match="min_points=3"):
        run_chart_query(
            db_path,
            "SELECT num_free_dofs AS x, solve AS y, prec AS series FROM runs_ok",
            LINE_CONTRACT,
            min_points=3,
        )

    with pytest.raises(QueryError, match="max_series=1"):
        run_chart_query(
            db_path,
            "SELECT num_free_dofs AS x, solve AS y, prec AS series FROM runs_ok",
            LINE_CONTRACT,
            max_series=1,
        )


def test_bar_contract_allows_null_y_on_timeout_rows(tmp_path: Path) -> None:
    db_path = _make_sample_db(tmp_path)
    data = run_chart_query(
        db_path,
        "SELECT p AS x, solve AS y, prec AS series, status FROM runs_full",
        BAR_CONTRACT,
        positive_cols=("y",),
    )
    assert data.row_count == 5
    timeout_row = data.df[data.df["status"] == "timeout"].iloc[0]
    assert pd.isna(timeout_row["y"])
