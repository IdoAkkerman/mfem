"""Grouped categorical bar chart plugin with failure stubs and annotations."""

from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Literal

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes

from ..config_parser import opt
from ..data_query import ChartData, InputContract
from ..schemas.plots_schema import AxisLimit, ChartOptions
from ..style_resolver import StyleResolver, format_scalar_key
from .registry import (
    ChartPlugin,
    LineRule,
    apply_axis_limits,
    apply_grid,
    apply_legend,
    apply_reference_lines,
    atomic_save_figure,
    compute_facet_grid,
    compute_figure_size,
    format_facet_title,
    format_numeric_value,
    is_converged_flag,
    is_ok_status,
    ordered_unique,
    register_chart,
)


@dataclasses.dataclass(frozen=True)
class BarOptions(ChartOptions):
    """Typed options for ``kind = "bar"`` grouped bar charts."""

    yscale: Literal["linear", "log"] = opt(
        "linear",
        aliases=("y_scale",),
        help="Y-axis scale ('linear' or 'log').",
    )
    ylim: tuple[AxisLimit, AxisLimit] | None = opt(
        None,
        help="Explicit Y-axis limits [ymin, ymax] (either bound may be 'auto').",
    )
    x_order: list[str] = opt(
        default_factory=list,
        help="Explicit left-to-right order for categorical X labels.",
    )
    series_order: list[str] = opt(
        default_factory=list,
        help="Explicit order for grouped series bars.",
    )
    facet_order: list[str] = opt(
        default_factory=list,
        help="Explicit panel order for SQL 'facet' values.",
    )
    facet_cols: int | None = opt(
        None,
        min_val=1,
        help="Maximum number of subplot columns for faceted bar charts.",
    )
    facet_title_template: str = opt(
        "{value}",
        help="Template for facet headers using '{value}' or '{raw}'.",
    )
    share_y: bool = opt(
        True,
        help="Synchronize Y-axis limits across all facet panels.",
    )
    hlines: list[LineRule] = opt(
        default_factory=list,
        help="Horizontal reference guide lines.",
    )
    annotate_values: bool = opt(
        False,
        help="Print formatted numeric values above each bar.",
    )
    annotate_fmt: Literal["auto", "int", "float", "time", "sci"] = opt(
        "auto",
        help="Number format for bar value labels.",
    )
    show_failures: bool = opt(
        True,
        help="Render hatched TIMEOUT/CRASH/OOM stubs for non-ok rows when 'status' is present.",
    )
    allow_duplicates: bool = opt(
        False,
        help="Permit duplicate (facet, series, x) rows.",
    )
    max_series: int = opt(
        16,
        min_val=1,
        help="Maximum allowed distinct series per bar chart.",
    )
    max_facets: int = opt(
        16,
        min_val=1,
        help="Maximum allowed facet panels per bar chart.",
    )


@register_chart("bar")
class BarChartPlugin(ChartPlugin[BarOptions]):
    """Renderer plugin for ``kind = "bar"`` charts."""

    description = "Grouped categorical bar chart with optional failure stubs and value labels."
    options_cls = BarOptions
    contract = InputContract(
        required=("x", "y"),
        optional=("series", "facet", "status", "converged", "yerr"),
        unique_keys=("facet", "series", "x"),
        numeric_cols=("y", "yerr"),
        allow_non_ok_null_y=True,
        description="One row per (facet, series, x) bar; non-ok rows may have NULL y.",
    )
    output_formats = ("png",)

    def positive_cols(self, opts: BarOptions) -> tuple[str, ...]:
        return ("y",) if opts.yscale == "log" else ()

    def render(
        self,
        data: ChartData,
        opts: BarOptions,
        style: StyleResolver,
        out_path: Path,
    ) -> list[Path]:
        df = data.df
        has_facet = "facet" in df.columns
        has_series = "series" in df.columns
        has_status = "status" in df.columns
        has_conv = "converged" in df.columns
        has_yerr = "yerr" in df.columns

        facets = (
            ordered_unique(df["facet"].tolist(), opts.facet_order)
            if has_facet
            else [None]
        )
        all_series = (
            ordered_unique(df["series"].tolist(), opts.series_order)
            if has_series
            else [None]
        )
        series_index = {
            format_scalar_key(s): idx for idx, s in enumerate(all_series)
        }

        nrows, ncols = compute_facet_grid(len(facets), opts.facet_cols)
        figsize = compute_figure_size(
            style.theme.figsize, nrows, ncols, opts.figsize
        )
        xlabel = style.resolve_axis_label("x", opts.xlabel, data.column_sources)
        ylabel = style.resolve_axis_label("y", opts.ylabel, data.column_sources)

        with plt.rc_context(style.matplotlib_rc_params()):
            fig, raw_axes = plt.subplots(
                nrows, ncols, figsize=figsize, squeeze=False
            )
            flat_axes: list[Axes] = list(raw_axes.ravel())
            used_axes = flat_axes[: len(facets)]
            for unused in flat_axes[len(facets) :]:
                unused.set_visible(False)

            stub_records: list[tuple[Axes, float, float, str, str]] = []

            # Pass 1: plot ok bars and record failure stubs for Pass 2 height scaling.
            for panel_idx, (ax, fval) in enumerate(zip(used_axes, facets)):
                sub = (
                    df[df["facet"].map(format_scalar_key) == format_scalar_key(fval)]
                    if has_facet
                    else df
                )
                x_cats = ordered_unique(sub["x"].tolist(), opts.x_order)
                x_keys = [format_scalar_key(c) for c in x_cats]
                x_pos = {k: i for i, k in enumerate(x_keys)}
                panel_series = (
                    ordered_unique(sub["series"].tolist(), opts.series_order)
                    if has_series
                    else [None]
                )
                n_ser = max(1, len(panel_series))
                group_width = 0.78
                bar_w = group_width / n_ser

                for local_idx, s_val in enumerate(panel_series):
                    s_df = (
                        sub[
                            sub["series"].map(format_scalar_key)
                            == format_scalar_key(s_val)
                        ]
                        if has_series
                        else sub
                    )
                    if s_val is None:
                        s_style = style.resolve_series("series_0", index=0)
                        lbl = None
                    else:
                        s_style = style.resolve_series(
                            s_val, index=series_index[format_scalar_key(s_val)]
                        )
                        lbl = s_style.label

                    offset = (local_idx - (n_ser - 1) / 2.0) * bar_w
                    lbl_used = False

                    for _, row in s_df.iterrows():
                        cx = x_pos[format_scalar_key(row["x"])] + offset
                        status_val = row["status"] if has_status else "ok"
                        ok = is_ok_status(status_val)
                        y_val = row["y"]

                        if not ok:
                            if opts.show_failures:
                                tag = str(status_val).strip().upper()
                                stub_records.append(
                                    (ax, cx, bar_w * 0.9, s_style.color, tag)
                                )
                            continue

                        if np.isnan(y_val):
                            continue

                        conv = is_converged_flag(row["converged"]) if has_conv else True
                        yerr_v = (
                            float(row["yerr"])
                            if (has_yerr and np.isfinite(row["yerr"]))
                            else None
                        )
                        ax.bar(
                            cx,
                            float(y_val),
                            width=bar_w * 0.9,
                            color=s_style.color,
                            alpha=s_style.alpha if conv else 0.45,
                            edgecolor="#222222" if not conv else "none",
                            hatch="///" if not conv else None,
                            yerr=yerr_v,
                            capsize=3.0 if yerr_v is not None else 0.0,
                            label=(lbl if not lbl_used else None),
                            zorder=3,
                        )
                        lbl_used = True

                        if opts.annotate_values or not conv:
                            txt = (
                                format_numeric_value(float(y_val), opts.annotate_fmt)
                                if opts.annotate_values
                                else ""
                            )
                            if not conv:
                                txt = f"{txt} (NC)".strip()
                            ax.annotate(
                                txt,
                                xy=(cx, float(y_val)),
                                xytext=(0, 3),
                                textcoords="offset points",
                                ha="center",
                                va="bottom",
                                fontsize=max(7.0, style.theme.font_size * 0.78),
                            )

                if opts.yscale == "log":
                    ax.set_yscale("log")
                ax.set_xticks(range(len(x_keys)))
                ax.set_xticklabels([style.resolve_label("x", k) for k in x_keys])
                apply_reference_lines(ax, opts.hlines, ())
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

            # Pass 2: synchronize y-limits, add headroom, and draw failure stubs.
            if len(used_axes) > 1 and opts.share_y:
                y_mins = [min(ax.get_ylim()) for ax in used_axes]
                y_maxs = [max(ax.get_ylim()) for ax in used_axes]
                for ax in used_axes:
                    ax.set_ylim(min(y_mins), max(y_maxs))

            for ax in used_axes:
                lo, hi = ax.get_ylim()
                if opts.yscale == "log":
                    ax.set_ylim(max(lo, 1e-12), hi * 1.65)
                else:
                    ax.set_ylim(lo, hi * 1.15 if hi > 0 else hi + 1.0)
                apply_axis_limits(ax, "y", opts.ylim)

            for ax, cx, bw, color, tag in stub_records:
                lo, hi = ax.get_ylim()
                if opts.yscale == "log":
                    stub_h = lo * ((hi / max(lo, 1e-12)) ** 0.14)
                else:
                    stub_h = lo + 0.08 * (hi - lo)
                ax.bar(
                    cx,
                    stub_h - lo,
                    bottom=lo,
                    width=bw,
                    facecolor="none",
                    edgecolor=color,
                    hatch="xxx",
                    linewidth=1.1,
                    zorder=3,
                )
                ax.annotate(
                    tag,
                    xy=(cx, stub_h),
                    xytext=(0, 3),
                    textcoords="offset points",
                    ha="center",
                    va="bottom",
                    fontsize=max(6.5, style.theme.font_size * 0.72),
                    rotation=90,
                    color="#B00020",
                    fontweight="bold",
                )

            if opts.title:
                if len(used_axes) == 1 and not has_facet:
                    used_axes[0].set_title(opts.title)
                else:
                    fig.suptitle(opts.title, y=1.02)

            apply_legend(fig, used_axes, style.theme.legend_loc, opts.legend_title)
            fig.tight_layout()
            written = atomic_save_figure(fig, out_path, style.theme.dpi)
            return [written]
