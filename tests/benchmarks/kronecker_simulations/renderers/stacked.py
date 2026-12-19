"""Stacked breakdown bar chart plugin (works natively with tidy ``timings``)."""

from __future__ import annotations

import dataclasses
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes

from ..config_parser import opt
from ..data_query import ChartData, InputContract
from ..schemas.plots_schema import ChartOptions
from ..style_resolver import StyleResolver, format_scalar_key
from .registry import (
    ChartPlugin,
    apply_grid,
    apply_legend,
    atomic_save_figure,
    compute_facet_grid,
    compute_figure_size,
    format_facet_title,
    format_numeric_value,
    ordered_unique,
    register_chart,
)


@dataclasses.dataclass(frozen=True)
class StackedOptions(ChartOptions):
    """Typed options for ``kind = "stacked"`` breakdown bar charts."""

    normalize: bool = opt(
        False,
        help="Normalize each bar to 100% share instead of absolute values.",
    )
    annotate_totals: bool = opt(
        False,
        help="Print total unnormalized value above each stacked bar.",
    )
    annotate_dofs: bool = opt(
        False,
        help="Include optional 'dofs' column counts in x-axis tick labels.",
    )
    x_order: list[str] = opt(
        default_factory=list,
        help="Explicit order for X categories.",
    )
    series_order: list[str] = opt(
        default_factory=list,
        help="Explicit side-by-side series order within each X category.",
    )
    stage_order: list[str] = opt(
        default_factory=list,
        help="Explicit bottom-to-top stacking order for SQL 'stage' values.",
    )
    facet_order: list[str] = opt(
        default_factory=list,
        help="Explicit panel order for SQL 'facet' values.",
    )
    facet_cols: int | None = opt(
        None,
        min_val=1,
        help="Maximum number of subplot columns for faceted breakdowns.",
    )
    facet_title_template: str = opt(
        "{value}",
        help="Template for facet headers using '{value}' or '{raw}'.",
    )
    drop_zero_stages: bool = opt(
        True,
        help="Omit stages whose maximum value across all bars is <= 1e-12.",
    )
    allow_duplicates: bool = opt(
        False,
        help="Permit duplicate (facet, x, series, stage) rows.",
    )
    max_series: int = opt(
        12,
        min_val=1,
        help="Maximum allowed distinct side-by-side series.",
    )
    max_facets: int = opt(
        16,
        min_val=1,
        help="Maximum allowed facet panels.",
    )


@register_chart("stacked")
class StackedChartPlugin(ChartPlugin[StackedOptions]):
    """Renderer plugin for ``kind = "stacked"`` breakdown charts."""

    description = "Stacked stage breakdown (absolute or 100% share), ideal for tidy timings."
    options_cls = StackedOptions
    contract = InputContract(
        required=("x", "stage", "y"),
        optional=("series", "facet", "dofs"),
        unique_keys=("facet", "x", "series", "stage"),
        numeric_cols=("y", "dofs"),
        description="One row per (facet, x, series, stage) contribution.",
    )
    output_formats = ("png",)

    def render(
        self,
        data: ChartData,
        opts: StackedOptions,
        style: StyleResolver,
        out_path: Path,
    ) -> list[Path]:
        df = data.df
        has_facet = "facet" in df.columns
        has_series = "series" in df.columns
        has_dofs = "dofs" in df.columns

        raw_stages = ordered_unique(df["stage"].tolist(), opts.stage_order)
        if opts.drop_zero_stages:
            active_stages = [
                st
                for st in raw_stages
                if float(
                    df.loc[
                        df["stage"].map(format_scalar_key) == format_scalar_key(st),
                        "y",
                    ].max()
                )
                > 1e-12
            ]
            stages = active_stages if active_stages else raw_stages
        else:
            stages = raw_stages

        facets = (
            ordered_unique(df["facet"].tolist(), opts.facet_order)
            if has_facet
            else [None]
        )

        nrows, ncols = compute_facet_grid(len(facets), opts.facet_cols)
        figsize = compute_figure_size(
            style.theme.figsize, nrows, ncols, opts.figsize
        )
        xlabel = style.resolve_axis_label("x", opts.xlabel, data.column_sources)
        ylabel = (
            opts.ylabel
            if opts.ylabel
            else (
                "Share (%)"
                if opts.normalize
                else style.resolve_axis_label("y", "", data.column_sources)
            )
        )

        with plt.rc_context(style.matplotlib_rc_params()):
            fig, raw_axes = plt.subplots(
                nrows, ncols, figsize=figsize, squeeze=False
            )
            flat_axes: list[Axes] = list(raw_axes.ravel())
            used_axes = flat_axes[: len(facets)]
            for unused in flat_axes[len(facets) :]:
                unused.set_visible(False)

            legend_labeled: set[str] = set()

            for panel_idx, (ax, fval) in enumerate(zip(used_axes, facets)):
                sub = (
                    df[df["facet"].map(format_scalar_key) == format_scalar_key(fval)]
                    if has_facet
                    else df
                )
                x_cats = ordered_unique(sub["x"].tolist(), opts.x_order)
                x_keys = [format_scalar_key(c) for c in x_cats]
                panel_series = (
                    ordered_unique(sub["series"].tolist(), opts.series_order)
                    if has_series
                    else [None]
                )

                n_ser = max(1, len(panel_series))
                group_w = 0.78
                bar_w = group_w / n_ser

                val_map: dict[tuple[str, str, str], float] = {}
                dof_map: dict[str, int] = {}
                for _, row in sub.iterrows():
                    xk = format_scalar_key(row["x"])
                    sk = format_scalar_key(row["series"]) if has_series else ""
                    stk = format_scalar_key(row["stage"])
                    val_map[(xk, sk, stk)] = max(0.0, float(row["y"]))
                    if has_dofs and np.isfinite(row["dofs"]):
                        dof_map[xk] = int(round(float(row["dofs"])))

                for s_idx, s_val in enumerate(panel_series):
                    sk = format_scalar_key(s_val) if has_series else ""
                    offset = (s_idx - (n_ser - 1) / 2.0) * bar_w
                    xs = np.arange(len(x_keys), dtype=float) + offset
                    totals = np.array(
                        [
                            sum(
                                val_map.get((xk, sk, format_scalar_key(st)), 0.0)
                                for st in stages
                            )
                            for xk in x_keys
                        ],
                        dtype=float,
                    )
                    bottoms = np.zeros(len(x_keys), dtype=float)

                    for st_idx, st in enumerate(stages):
                        stk = format_scalar_key(st)
                        st_style = style.resolve_stage(st, index=st_idx)
                        raw_heights = np.array(
                            [val_map.get((xk, sk, stk), 0.0) for xk in x_keys],
                            dtype=float,
                        )
                        if opts.normalize:
                            heights = np.where(
                                totals > 0.0, 100.0 * raw_heights / totals, 0.0
                            )
                        else:
                            heights = raw_heights

                        lbl = st_style.label if stk not in legend_labeled else None
                        if lbl is not None:
                            legend_labeled.add(stk)

                        ax.bar(
                            xs,
                            heights,
                            bottom=bottoms,
                            width=bar_w * 0.88,
                            color=st_style.color,
                            hatch=st_style.hatch,
                            edgecolor="#FFFFFF",
                            linewidth=0.5,
                            label=lbl,
                            zorder=3,
                        )
                        bottoms += heights

                    if opts.annotate_totals:
                        for x_pos, top, tot in zip(xs, bottoms, totals):
                            if tot <= 0.0:
                                continue
                            top_txt = format_numeric_value(float(tot), "time")
                            if has_series and n_ser > 1:
                                top_txt = (
                                    f"{style.resolve_label('series', s_val)}\n{top_txt}"
                                )
                            ax.annotate(
                                top_txt,
                                xy=(x_pos, float(top)),
                                xytext=(0, 3),
                                textcoords="offset points",
                                ha="center",
                                va="bottom",
                                fontsize=max(6.8, style.theme.font_size * 0.74),
                            )

                tick_labels: list[str] = []
                for xk in x_keys:
                    base_lbl = style.resolve_label("x", xk)
                    if opts.annotate_dofs and xk in dof_map:
                        base_lbl = f"{base_lbl}\n({dof_map[xk]:,} DoFs)"
                    tick_labels.append(base_lbl)

                ax.set_xticks(range(len(x_keys)))
                ax.set_xticklabels(tick_labels)
                if opts.normalize:
                    ax.set_ylim(0.0, 118.0 if opts.annotate_totals else 105.0)
                else:
                    _, hi = ax.get_ylim()
                    ax.set_ylim(0.0, hi * 1.18 if hi > 0 else 1.0)
                apply_grid(ax, style.theme.grid)

                if has_facet:
                    ax.set_title(
                        format_facet_title(opts.facet_title_template, fval, style)
                    )
                row_i, col_i = divmod(panel_idx, ncols)
                if xlabel and (row_i == nrows - 1 or panel_idx + ncols >= len(facets)):
                    ax.set_xlabel(xlabel)
                if ylabel and col_i == 0:
                    ax.set_ylabel(ylabel)

            if opts.title:
                if len(used_axes) == 1 and not has_facet:
                    used_axes[0].set_title(opts.title)
                else:
                    fig.suptitle(opts.title, y=1.02)

            apply_legend(fig, used_axes, style.theme.legend_loc, opts.legend_title)
            fig.tight_layout()
            written = atomic_save_figure(fig, out_path, style.theme.dpi)
            return [written]
