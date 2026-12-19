"""Isolated unit tests for StyleResolver (zero SQLite, zero Matplotlib figures)."""

from __future__ import annotations

from kronecker_simulations.schemas.plots_schema import ChartOptions, PlotDefinition
from kronecker_simulations.schemas.style_schema import (
    LabelsConfig,
    SeriesStyleConfig,
    StageStyleConfig,
    StyleConfig,
    ThemeConfig,
)
from kronecker_simulations.style_resolver import (
    StyleResolver,
    format_scalar_key,
    resolve_color,
)


def _sample_style() -> StyleConfig:
    return StyleConfig(
        theme=ThemeConfig(
            preset="paper",
            font_family="serif",
            font_size=10.0,
            dpi=300,
            palette="okabe_ito",
            grid="both",
            legend_loc="best",
            figsize=(6.4, 4.4),
            line_width=1.8,
            marker_size=5.5,
            despine=True,
        ),
        aliases={
            "p": "Polynomial order ($p$)",
            "num_free_dofs": "Free DoFs ($N$)",
            "solve": "Solve time (s)",
        },
        series={
            "kronecker-fd": SeriesStyleConfig(
                label="Kronecker-FD",
                color="blue",
                linestyle="-",
                marker="o",
                linewidth=2.2,
            ),
            "legacy": SeriesStyleConfig(
                color="vermillion",
                linestyle="--",
            ),
        },
        stages={
            "operator_assembly": StageStyleConfig(
                label="Operator Assembly",
                color="blue",
                hatch="//",
            ),
        },
        labels=LabelsConfig(
            series={"legacy": "Legacy SparseMatrix"},
            facet={"square_affine": "Affine Square"},
            x={"k": "$k$-ref"},
        ),
    )


def _sample_plot() -> PlotDefinition:
    return PlotDefinition(
        name="demo",
        kind="line",
        sql="SELECT p AS x, solve AS y FROM runs_ok",
        tags=(),
        subdir="",
        options=ChartOptions(dpi=150, grid="major", palette="grayscale"),
        series={
            "kronecker-fd": SeriesStyleConfig(
                label="FD (Custom)",
                color="#123456",
            )
        },
        stages={
            "operator_assembly": StageStyleConfig(color="green"),
        },
        labels=LabelsConfig(facet={"square_affine": "Unit Square"}),
        aliases={"p": "Spline degree ($p$)"},
    )


def test_series_precedence_plot_over_global_over_palette() -> None:
    resolver = StyleResolver(_sample_style(), _sample_plot())

    fd = resolver.resolve_series("kronecker-fd", index=0)
    assert fd.label == "FD (Custom)"
    assert fd.color == "#123456"
    assert fd.linestyle == "-"
    assert fd.marker == "o"
    assert fd.linewidth == 2.2

    unknown = resolver.resolve_series("brand_new", index=1)
    assert unknown.label == "brand_new"
    assert unknown.color == "#444444"
    assert unknown.linewidth == 1.8


def test_stage_and_label_precedence() -> None:
    resolver = StyleResolver(_sample_style(), _sample_plot())
    st = resolver.resolve_stage("operator_assembly", index=0)
    assert st.label == "Operator Assembly"
    assert st.color == resolve_color("green")
    assert st.hatch == "//"

    assert resolver.resolve_label("facet", "square_affine") == "Unit Square"
    assert resolver.resolve_label("x", "k") == "$k$-ref"
    assert resolver.resolve_label("series", "legacy") == "Legacy SparseMatrix"


def test_global_and_per_plot_argument_alias_resolution() -> None:
    style = _sample_style()
    plot = _sample_plot()

    global_only = StyleResolver(style)
    assert global_only.resolve_alias("p") == "Polynomial order ($p$)"
    assert (
        global_only.resolve_axis_label("x", "", {"x": "num_free_dofs"})
        == "Free DoFs ($N$)"
    )
    assert (
        global_only.resolve_axis_label("x", "Explicit X", {"x": "num_free_dofs"})
        == "Explicit X"
    )

    with_override = StyleResolver(style, plot)
    assert with_override.resolve_alias("p") == "Spline degree ($p$)"
    assert with_override.resolve_alias("solve") == "Solve time (s)"
    assert with_override.all_aliases()["p"] == "Spline degree ($p$)"
    assert with_override.all_aliases()["num_free_dofs"] == "Free DoFs ($N$)"


def test_theme_overrides_and_rc_params() -> None:
    resolver = StyleResolver(_sample_style(), _sample_plot())
    assert resolver.theme.dpi == 150
    assert resolver.theme.grid == "major"
    assert resolver.theme.palette == "grayscale"

    rc = resolver.matplotlib_rc_params()
    assert rc["savefig.dpi"] == 150
    assert rc["axes.spines.top"] is False
    assert rc["figure.facecolor"] == "#FFFFFF"

    dark_style = StyleConfig(theme=ThemeConfig(preset="dark", despine=False))
    dark_rc = StyleResolver(dark_style).matplotlib_rc_params()
    assert dark_rc["figure.facecolor"] == "#121212"
    assert dark_rc["axes.spines.top"] is True


def test_format_scalar_key_normalizes_numbers_and_bools() -> None:
    assert format_scalar_key(4.0) == "4"
    assert format_scalar_key(4) == "4"
    assert format_scalar_key(True) == "true"
    assert format_scalar_key(None) == ""
