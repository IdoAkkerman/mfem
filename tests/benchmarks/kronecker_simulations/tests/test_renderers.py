"""Isolated unit tests for all 4 built-in Matplotlib chart renderers (zero SQLite)."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from kronecker_simulations.data_query import ChartData
from kronecker_simulations.renderers import (
    LineRule,
    get_chart_plugin,
    get_chart_schemas,
    get_table_kinds,
    register_builtin_charts,
)
from kronecker_simulations.renderers.bar import BarOptions
from kronecker_simulations.renderers.line import LineOptions
from kronecker_simulations.renderers.stacked import StackedOptions
from kronecker_simulations.renderers.table import TableOptions
from kronecker_simulations.schemas.plots_schema import load_plots_config
from kronecker_simulations.schemas.style_schema import (
    SeriesStyleConfig,
    StageStyleConfig,
    StyleConfig,
    ThemeConfig,
)
from kronecker_simulations.style_resolver import StyleResolver

PNG_MAGIC = b"\x89PNG\r\n\x1a\n"


def _make_style(preset: str = "paper") -> StyleResolver:
    cfg = StyleConfig(
        theme=ThemeConfig(preset=preset, dpi=100),
        aliases={"num_free_dofs": "Free DoFs ($N$)", "solve": "Solve time (s)"},
        series={
            "kronecker-fd": SeriesStyleConfig(
                label="Kronecker-FD", color="blue", marker="o"
            ),
            "none": SeriesStyleConfig(
                label="Unpreconditioned", color="vermillion", linestyle="--"
            ),
        },
        stages={
            "operator_assembly": StageStyleConfig(label="Assembly", color="blue"),
            "solve": StageStyleConfig(label="Solve", color="green"),
        },
    )
    return StyleResolver(cfg)


def test_registry_exposes_all_builtin_schemas_and_table_kinds() -> None:
    register_builtin_charts()
    schemas = get_chart_schemas()
    assert set(schemas) >= {"line", "bar", "stacked", "table"}
    assert "table" in get_table_kinds()


def test_line_renderer_log_facets_slopes_and_cleanup(tmp_path: Path) -> None:
    df = pd.DataFrame(
        {
            "x": [64, 256, 1024, 64, 256, 1024, 64, 256],
            "y": [0.001, 0.004, 0.016, 0.002, 0.015, 0.12, 0.0015, 0.006],
            "series": [
                "kronecker-fd",
                "kronecker-fd",
                "kronecker-fd",
                "none",
                "none",
                "none",
                "kronecker-fd",
                "kronecker-fd",
            ],
            "facet": [2, 2, 2, 2, 2, 2, 4, 4],
            "converged": [1, 1, 1, 1, 1, 0, 1, 1],
        }
    )
    data = ChartData(
        df=df,
        columns=("x", "y", "series", "facet", "converged"),
        column_sources={"x": "num_free_dofs", "y": "solve"},
        row_count=len(df),
    )
    opts = LineOptions(
        title="Scaling Test",
        xscale="log",
        yscale="log",
        reference_slopes=[1.0],
        slope_var="N",
        facet_title_template="Order $p = {value}$",
        hlines=[LineRule(val=0.01, label="10ms")],
    )
    plugin = get_chart_plugin("line")
    before_rc = dict(plt.rcParams)
    paths = plugin.render(data, opts, _make_style("dark"), tmp_path / "line_test")
    assert len(paths) == 1
    assert paths[0].is_file()
    assert paths[0].read_bytes().startswith(PNG_MAGIC)
    assert plt.get_fignums() == []
    assert plt.rcParams["figure.facecolor"] == before_rc["figure.facecolor"]


def test_bar_renderer_handles_failure_stubs_and_annotations(tmp_path: Path) -> None:
    df = pd.DataFrame(
        {
            "x": ["p=2", "p=2", "p=4", "p=4"],
            "y": [10.0, 1.0, float("nan"), 1.0],
            "series": ["none", "kronecker-fd", "none", "kronecker-fd"],
            "status": ["ok", "ok", "timeout", "ok"],
            "converged": [1, 1, 0, 1],
        }
    )
    data = ChartData(
        df=df,
        columns=("x", "y", "series", "status", "converged"),
        column_sources={},
        row_count=len(df),
    )
    opts = BarOptions(
        title="Bar Failure Stubs",
        annotate_values=True,
        annotate_fmt="int",
        show_failures=True,
    )
    paths = get_chart_plugin("bar").render(
        data, opts, _make_style(), tmp_path / "bar_test"
    )
    assert len(paths) == 1
    assert paths[0].read_bytes().startswith(PNG_MAGIC)
    assert plt.get_fignums() == []


def test_stacked_renderer_drops_zero_stages_and_normalizes(tmp_path: Path) -> None:
    df = pd.DataFrame(
        {
            "x": ["r=3", "r=3", "r=3", "r=4", "r=4", "r=4"],
            "stage": [
                "operator_assembly",
                "solve",
                "unused_stage",
                "operator_assembly",
                "solve",
                "unused_stage",
            ],
            "y": [0.01, 0.02, 0.0, 0.04, 0.06, 0.0],
            "dofs": [256, 256, 256, 1024, 1024, 1024],
        }
    )
    data = ChartData(
        df=df,
        columns=("x", "stage", "y", "dofs"),
        column_sources={},
        row_count=len(df),
    )
    opts = StackedOptions(
        title="Stage Share",
        normalize=True,
        annotate_totals=True,
        annotate_dofs=True,
    )
    paths = get_chart_plugin("stacked").render(
        data, opts, _make_style(), tmp_path / "stacked_test"
    )
    assert len(paths) == 1
    assert paths[0].read_bytes().startswith(PNG_MAGIC)
    assert plt.get_fignums() == []


def test_table_renderer_writes_booktabs_png_and_markdown_with_best_bold(
    tmp_path: Path,
) -> None:
    df = pd.DataFrame(
        {
            "row_group": ["p=2", "p=2", "p=4", "p=4"],
            "row_key": ["none", "kronecker-fd", "none", "kronecker-fd"],
            "col_key": ["r=4", "r=4", "r=4", "r=4"],
            "val": [20.0, 1.0, float("nan"), 1.0],
            "secondary_val": [0.05, 0.002, float("nan"), 0.005],
            "status": ["ok", "ok", "timeout", "ok"],
            "converged": [1, 1, 0, 1],
        }
    )
    data = ChartData(
        df=df,
        columns=(
            "row_group",
            "row_key",
            "col_key",
            "val",
            "secondary_val",
            "status",
            "converged",
        ),
        column_sources={},
        row_count=len(df),
    )
    opts = TableOptions(
        title="Summary Table",
        row_group_header="Order",
        row_header="Preconditioner",
        value_fmt="iters_and_time",
        highlight_best="min",
        write_markdown=True,
    )
    paths = get_chart_plugin("table").render(
        data, opts, _make_style("dark"), tmp_path / "tbl_test"
    )
    assert len(paths) == 2
    png_path = next(p for p in paths if p.suffix == ".png")
    md_path = next(p for p in paths if p.suffix == ".md")
    assert png_path.read_bytes().startswith(PNG_MAGIC)
    md_text = md_path.read_text(encoding="utf-8")
    assert "**1 (2.0ms)**" in md_text
    assert "TIMEOUT" in md_text
    assert plt.get_fignums() == []


def test_real_chart_schemas_parse_through_config_parser(tmp_path: Path) -> None:
    plots_toml = tmp_path / "plots.all.toml"
    plots_toml.write_text(
        """
[[plots]]
name = "l1"
kind = "line"
x_scale = "log"
y_scale = "log"
ylim = [0.0, "auto"]
hlines = [{ val = 1.0, label = "1x", color = "gray", ls = "--" }]
sql = "SELECT x, y FROM runs_ok"

[[plots]]
name = "b1"
kind = "bar"
annotate_values = true
sql = "SELECT x, y FROM runs_ok"

[[plots]]
name = "s1"
kind = "stacked"
normalize = true
sql = "SELECT x, stage, y FROM timings"

[[plots]]
name = "t1"
kind = "table"
value_fmt = "time_and_speedup"
highlight_best = "min"
sql = "SELECT row_key, col_key, val FROM runs_ok"
""",
        encoding="utf-8",
    )
    cfg = load_plots_config(
        plots_toml, get_chart_schemas(), table_kinds=get_table_kinds()
    )
    assert len(cfg.plots) == 4
    assert isinstance(cfg.plots[0].options, LineOptions)
    assert cfg.plots[0].options.hlines[0].val == 1.0
    assert isinstance(cfg.plots[1].options, BarOptions)
    assert isinstance(cfg.plots[2].options, StackedOptions)
    assert isinstance(cfg.plots[3].options, TableOptions)
