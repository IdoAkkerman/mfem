"""Line / curve chart plugin (linear, log-log, semilog, categorical, and faceted)."""

from __future__ import annotations

import dataclasses
import math
from pathlib import Path
from typing import Literal

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.ticker import MaxNLocator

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
    is_converged_flag,
    ordered_unique,
    register_chart,
)


@dataclasses.dataclass(frozen=True)
class LineOptions(ChartOptions):
    """Typed options for ``kind = "line"`` charts."""

    xscale: Literal["linear", "log", "categorical"] = opt(
        "linear",
        aliases=("x_scale",),
        help="X-axis scale ('linear', 'log', or 'categorical').",
    )
    yscale: Literal["linear", "log"] = opt(
        "linear",
        aliases=("y_scale",),
        help="Y-axis scale ('linear' or 'log').",
    )
    invert_x: bool = opt(
        False,
        help="Invert X-axis direction (e.g. coarse -> fine mesh size h).",
    )
    invert_y: bool = opt(
        False,
        help="Invert Y-axis direction.",
    )
    xlim: tuple[AxisLimit, AxisLimit] | None = opt(
        None,
        help="Explicit X-axis limits [xmin, xmax] (either bound may be 'auto').",
    )
    ylim: tuple[AxisLimit, AxisLimit] | None = opt(
        None,
        help="Explicit Y-axis limits [ymin, ymax] (either bound may be 'auto').",
    )
    xticks: Literal["auto", "from_data", "integer"] = opt(
        "auto",
        help="X-axis tick placement: 'auto', 'from_data' (exact x values), or 'integer'.",
    )
    x_order: list[str] = opt(
        default_factory=list,
        help="Explicit category order when xscale = 'categorical'.",
    )
    series_order: list[str] = opt(
        default_factory=list,
        help="Explicit legend/drawing order for SQL 'series' values.",
    )
    facet_order: list[str] = opt(
        default_factory=list,
        help="Explicit panel order for SQL 'facet' values.",
    )
    facet_cols: int | None = opt(
        None,
        min_val=1,
        help="Maximum number of subplot columns for faceted charts.",
    )
    facet_title_template: str = opt(
        "{value}",
        help="Template for facet headers using '{value}' (resolved label) or '{raw}'.",
    )
    share_x: bool = opt(
        True,
        help="Synchronize X-axis limits across all facet panels.",
    )
    share_y: bool = opt(
        True,
        help="Synchronize Y-axis limits across all facet panels.",
    )
    reference_slopes: list[float] = opt(
        default_factory=list,
        help="Reference power-law slope lines drawn on log-log plots (e.g. [1.0, 2.0]).",
    )
    slope_var: str = opt(
        "x",
        help="Variable symbol used in reference-slope labels (e.g. 'N', 'h').",
    )
    hlines: list[LineRule] = opt(
        default_factory=list,
        help="Horizontal reference guide lines.",
    )
    vlines: list[LineRule] = opt(
        default_factory=list,
        help="Vertical reference guide lines.",
    )
    identity_line: bool = opt(
        False,
        help="Overlay a dashed y = x reference line.",
    )
    hollow_non_converged: bool = opt(
        True,
        help="Render points with converged == 0 as hollow markers.",
    )
    markevery: int | Literal["auto"] | None = opt(
        None,
        help="Marker decimation stride (positive integer or 'auto' for dense traces).",
    )
    allow_duplicates: bool = opt(
        False,
        help="Permit duplicate (facet, series, x) rows (off by default to catch bad SQL).",
    )
    min_points: int = opt(
        2,
        min_val=1,
        help="Minimum number of rows required per curve.",
    )
    max_series: int = opt(
        20,
        min_val=1,
        help="Maximum allowed distinct series per chart.",
    )
    max_facets: int = opt(
        16,
        min_val=1,
        help="Maximum allowed facet panels per chart.",
    )


def _format_slope_label(slope: float, var: str) -> str:
    if abs(slope - 1.0) < 1e-9:
        return rf"$\mathcal{{O}}({var})$"
    if abs(slope - round(slope)) < 1e-9:
        return rf"$\mathcal{{O}}({var}^{{{int(round(slope))}}})$"
    return rf"$\mathcal{{O}}({var}^{{{slope:g}}})$"


def _draw_reference_slopes(
    ax: Axes, slopes: list[float], slope_var: str, invert_x: bool
) -> None:
    if not slopes:
        return
    x_lo, x_hi = ax.get_xlim()
    y_lo, y_hi = ax.get_ylim()
    x0, x1 = min(x_lo, x_hi), max(x_lo, x_hi)
    y0, y1 = min(y_lo, y_hi), max(y_lo, y_hi)
    if x0 <= 0 or y0 <= 0 or x1 <= x0 or y1 <= y0:
        return

    log_x0, log_x1 = math.log10(x0), math.log10(x1)
    log_y0, log_y1 = math.log10(y0), math.log10(y1)

    for idx, slope in enumerate(slopes):
        xa = 10.0 ** (log_x0 + 0.55 * (log_x1 - log_x0))
        xb = 10.0 ** (log_x0 + 0.88 * (log_x1 - log_x0))
        if invert_x:
            xa, xb = xb, xa
        ymid = 10.0 ** (log_y0 + (0.22 + 0.14 * idx) * (log_y1 - log_y0))
        ya = ymid * ((xa / math.sqrt(xa * xb)) ** slope)
        yb = ymid * ((xb / math.sqrt(xa * xb)) ** slope)
        ax.plot(
            [xa, xb],
            [ya, yb],
            color="#555555",
            linestyle=":",
            linewidth=1.1,
            label=_format_slope_label(slope, slope_var),
            zorder=2,
        )


def _draw_identity_line(ax: Axes) -> None:
    x_lo, x_hi = ax.get_xlim()
    y_lo, y_hi = ax.get_ylim()
    lo = max(min(x_lo, x_hi), min(y_lo, y_hi))
    hi = min(max(x_lo, x_hi), max(y_lo, y_hi))
    if hi > lo:
        ax.plot(
            [lo, hi],
            [lo, hi],
            color="#777777",
            linestyle="--",
            linewidth=1.0,
            label="$y = x$",
            zorder=1,
        )


@register_chart("line")
class LineChartPlugin(ChartPlugin[LineOptions]):
    """Renderer plugin for ``kind = "line"`` charts."""

    description = "2D curves with optional facets, error bars, log scales, and reference slopes."
    options_cls = LineOptions
    contract = InputContract(
        required=("x", "y"),
        optional=("series", "facet", "converged", "yerr"),
        unique_keys=("facet", "series", "x"),
        numeric_cols=("y", "yerr"),
        description="One row per (facet, series, x) data point.",
    )
    output_formats = ("png",)

    def positive_cols(self, opts: LineOptions) -> tuple[str, ...]:
        cols: list[str] = []
        if opts.xscale == "log":
            cols.append("x")
        if opts.yscale == "log":
            cols.append("y")
        return tuple(cols)

    def render(
        self,
        data: ChartData,
        opts: LineOptions,
        style: StyleResolver,
        out_path: Path,
    ) -> list[Path]:
        df = data.df
        has_facet = "facet" in df.columns
        has_series = "series" in df.columns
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

        is_cat = opts.xscale == "categorical"
        cat_vals: list[str] = []
        cat_pos: dict[str, int] = {}
        if is_cat:
            raw_cats = ordered_unique(df["x"].tolist(), opts.x_order)
            cat_vals = [format_scalar_key(c) for c in raw_cats]
            cat_pos = {c: i for i, c in enumerate(cat_vals)}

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
            used_axes: list[Axes] = flat_axes[: len(facets)]
            for unused in flat_axes[len(facets) :]:
                unused.set_visible(False)

            # Pass 1: draw every panel's curves, error bars, and scales.
            for panel_idx, (ax, fval) in enumerate(zip(used_axes, facets)):
                sub = (
                    df[df["facet"].map(format_scalar_key) == format_scalar_key(fval)]
                    if has_facet
                    else df
                )
                panel_series = (
                    ordered_unique(sub["series"].tolist(), opts.series_order)
                    if has_series
                    else [None]
                )

                for s_val in panel_series:
                    s_df = (
                        sub[
                            sub["series"].map(format_scalar_key)
                            == format_scalar_key(s_val)
                        ]
                        if has_series
                        else sub
                    )
                    if s_df.empty:
                        continue

                    if is_cat:
                        x_arr = np.array(
                            [cat_pos[format_scalar_key(v)] for v in s_df["x"]],
                            dtype=float,
                        )
                    else:
                        x_arr = pd.to_numeric(s_df["x"], errors="raise").to_numpy(
                            dtype=float
                        )
                    y_arr = s_df["y"].to_numpy(dtype=float)

                    # Sort by x so connecting lines never zig-zag regardless of SQL ORDER BY.
                    order = np.argsort(x_arr, kind="mergesort")
                    x_arr = x_arr[order]
                    y_arr = y_arr[order]
                    yerr_arr = (
                        s_df["yerr"].to_numpy(dtype=float)[order]
                        if has_yerr
                        else None
                    )
                    conv_arr = (
                        np.array(
                            [is_converged_flag(v) for v in s_df["converged"]],
                            dtype=bool,
                        )[order]
                        if has_conv
                        else np.ones(len(x_arr), dtype=bool)
                    )

                    if s_val is None:
                        s_style = style.resolve_series("series_0", index=0)
                        lbl = None
                    else:
                        s_idx = series_index[format_scalar_key(s_val)]
                        s_style = style.resolve_series(s_val, index=s_idx)
                        lbl = s_style.label

                    markevery: int | None = None
                    if opts.markevery == "auto":
                        markevery = max(1, len(x_arr) // 12)
                    elif isinstance(opts.markevery, int):
                        markevery = max(1, opts.markevery)

                    marker_kw = None if s_style.marker == "none" else s_style.marker
                    ls_kw = "None" if s_style.linestyle == "none" else s_style.linestyle

                    if yerr_arr is not None and np.any(np.isfinite(yerr_arr)):
                        ax.errorbar(
                            x_arr,
                            y_arr,
                            yerr=np.where(np.isfinite(yerr_arr), yerr_arr, 0.0),
                            label=lbl,
                            color=s_style.color,
                            linestyle=ls_kw,
                            marker=marker_kw,
                            linewidth=s_style.linewidth,
                            markersize=s_style.markersize,
                            alpha=s_style.alpha,
                            zorder=s_style.zorder,
                            capsize=3.0,
                            errorevery=markevery or 1,
                            markevery=markevery,
                        )
                    else:
                        ax.plot(
                            x_arr,
                            y_arr,
                            label=lbl,
                            color=s_style.color,
                            linestyle=ls_kw,
                            marker=marker_kw,
                            linewidth=s_style.linewidth,
                            markersize=s_style.markersize,
                            alpha=s_style.alpha,
                            zorder=s_style.zorder,
                            markevery=markevery,
                        )

                    if opts.hollow_non_converged and np.any(~conv_arr):
                        nc_mask = ~conv_arr
                        ax.plot(
                            x_arr[nc_mask],
                            y_arr[nc_mask],
                            linestyle="None",
                            marker=marker_kw or "o",
                            markersize=s_style.markersize + 1.5,
                            markerfacecolor="white",
                            markeredgecolor=s_style.color,
                            markeredgewidth=1.4,
                            zorder=s_style.zorder + 1,
                        )

                if not is_cat and opts.xscale == "log":
                    ax.set_xscale("log")
                if opts.yscale == "log":
                    ax.set_yscale("log")

                if is_cat:
                    ax.set_xticks(range(len(cat_vals)))
                    ax.set_xticklabels(
                        [style.resolve_label("x", c) for c in cat_vals]
                    )
                elif opts.xticks == "from_data":
                    uniq_x = sorted(
                        set(pd.to_numeric(sub["x"], errors="coerce").dropna().tolist())
                    )
                    if uniq_x:
                        ax.set_xticks(uniq_x)
                        ax.set_xticklabels([format_scalar_key(v) for v in uniq_x])
                elif opts.xticks == "integer":
                    ax.xaxis.set_major_locator(MaxNLocator(integer=True))

                apply_reference_lines(ax, opts.hlines, opts.vlines)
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

            # Pass 2: synchronize shared limits, overlays, and axis inversions ONCE.
            if len(used_axes) > 1 and opts.share_x:
                x_mins = [min(ax.get_xlim()) for ax in used_axes]
                x_maxs = [max(ax.get_xlim()) for ax in used_axes]
                for ax in used_axes:
                    ax.set_xlim(min(x_mins), max(x_maxs))
            if len(used_axes) > 1 and opts.share_y:
                y_mins = [min(ax.get_ylim()) for ax in used_axes]
                y_maxs = [max(ax.get_ylim()) for ax in used_axes]
                for ax in used_axes:
                    ax.set_ylim(min(y_mins), max(y_maxs))

            for ax in used_axes:
                apply_axis_limits(ax, "x", opts.xlim)
                apply_axis_limits(ax, "y", opts.ylim)
                if opts.xscale == "log" and opts.yscale == "log" and opts.reference_slopes:
                    _draw_reference_slopes(
                        ax, opts.reference_slopes, opts.slope_var, opts.invert_x
                    )
                if opts.identity_line:
                    _draw_identity_line(ax)
                if opts.invert_x:
                    ax.invert_xaxis()
                if opts.invert_y:
                    ax.invert_yaxis()

            if opts.title:
                if len(used_axes) == 1 and not has_facet:
                    used_axes[0].set_title(opts.title)
                else:
                    fig.suptitle(opts.title, y=1.02)

            apply_legend(fig, used_axes, style.theme.legend_loc, opts.legend_title)
            fig.tight_layout()
            written = atomic_save_figure(fig, out_path, style.theme.dpi)
            return [written]
