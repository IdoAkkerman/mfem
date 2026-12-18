"""PNG-only BarHandler and StackedHandler for categorical comparisons and timing breakdowns."""

from __future__ import annotations

import math
from pathlib import Path
import sys
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .core import (
    LabelResolver,
    PlotDefaults,
    PlotHandler,
    PlotSpec,
    SeriesStyle,
    ValidationError,
    configure_matplotlib_theme,
    fmt_clean_scalar,
    resolve_output_path,
    resolve_palette,
    resolve_series_style,
    save_png,
    validate_cardinality,
    validate_columns,
    validate_no_duplicates,
)
from .line_handler import (
    _apply_grid,
    _apply_legend,
    _draw_hv_lines,
    _is_falsy_converged,
    _ordered_unique,
    _parse_limit_pair,
    _validate_figsize,
    _validate_hv_lines,
)


def _format_bar_value(val: float, fmt_mode: str) -> str:
    if fmt_mode == "int":
        return f"{int(round(val)):,}" if abs(val) >= 10000 else f"{int(round(val))}"
    if fmt_mode == "time":
        if abs(val) < 0.01 and val != 0.0:
            return f"{val:.4f}s"
        if abs(val) < 10.0:
            return f"{val:.3f}s"
        return f"{val:.1f}s"
    if fmt_mode == "float":
        return f"{val:.3g}"
    if float(val).is_integer() and abs(val) < 1e9:
        return f"{int(val):,}" if abs(val) >= 10000 else f"{int(val)}"
    return f"{val:.3g}"


def _format_compact_time(val: float) -> str:
    if abs(val) < 0.01 and val != 0.0:
        return f"{val:.4f}s"
    if abs(val) < 10.0:
        return f"{val:.2f}s"
    return f"{val:.1f}s"


def _status_tag(status_val: Any, converged_val: Any) -> str | None:
    if status_val is not None and pd.notna(status_val):
        st = str(status_val).strip().lower()
        if st and st != "ok":
            return st.upper()
    if converged_val is not None and pd.notna(converged_val):
        if _is_falsy_converged(converged_val):
            return "NC"
    return None


class BarHandler(PlotHandler):
    kind = "bar"
    required_columns = frozenset({"x", "y"})
    optional_columns = frozenset({"series", "facet", "status", "converged", "yerr"})
    allowed_options = frozenset(
        {
            "title",
            "xlabel",
            "ylabel",
            "legend_title",
            "yscale",
            "ylim",
            "x_order",
            "series_order",
            "facet_order",
            "facet_cols",
            "facet_title_template",
            "share_y",
            "figsize",
            "hlines",
            "annotate_values",
            "annotate_fmt",
            "show_failures",
            "allow_duplicates",
            "max_series",
            "max_facets",
            "grid",
            "legend_loc",
            "palette",
            "dpi",
        }
    )

    def validate(self, df: pd.DataFrame, spec: PlotSpec) -> pd.DataFrame:
        warnings = validate_columns(
            df, self.required_columns, self.optional_columns, spec.name
        )
        for w in warnings:
            print(w, file=sys.stderr)

        yscale = str(spec.options.get("yscale", "linear"))
        if yscale not in {"linear", "log"}:
            raise ValidationError(
                f"Plot '{spec.name}': yscale must be 'linear' or 'log' (got {yscale!r})."
            )
        annotate_fmt = str(spec.options.get("annotate_fmt", "auto"))
        if annotate_fmt not in {"auto", "int", "time", "float"}:
            raise ValidationError(
                f"Plot '{spec.name}': annotate_fmt must be auto/int/time/float "
                f"(got {annotate_fmt!r})."
            )

        ylim_pair = _parse_limit_pair(spec.options.get("ylim"), "ylim", spec.name)
        if yscale == "log" and ylim_pair is not None:
            if any(b is not None and b <= 0.0 for b in ylim_pair):
                raise ValidationError(
                    f"Plot '{spec.name}': ylim bounds must be > 0 when yscale='log' "
                    f"(got {ylim_pair})."
                )

        _validate_figsize(spec.options.get("figsize"), spec.name)
        _validate_hv_lines(spec.options.get("hlines"), "hlines", spec.name)

        max_series = int(spec.options.get("max_series", 12))
        max_facets = int(spec.options.get("max_facets", 12))
        validate_cardinality(df, "series", max_series, spec.name)
        validate_cardinality(df, "facet", max_facets, spec.name)

        if not bool(spec.options.get("allow_duplicates", False)):
            validate_no_duplicates(df, ["facet", "series", "x"], "y", spec.name)

        clean = df.copy()
        y_num = pd.to_numeric(clean["y"], errors="coerce")

        has_status = "status" in clean.columns
        if has_status:
            is_ok = clean["status"].fillna("ok").astype(str).str.lower() == "ok"
        else:
            is_ok = pd.Series(True, index=clean.index)

        bad_ok = is_ok & (~np.isfinite(y_num))
        if bool(bad_ok.any()):
            raise ValidationError(
                f"Plot '{spec.name}': Found {int(bad_ok.sum())} 'ok' row(s) with NULL or non-finite 'y'."
            )

        if yscale == "log":
            bad_log = is_ok & (y_num <= 0.0)
            if bool(bad_log.any()):
                raise ValidationError(
                    f"Plot '{spec.name}': Log-scale bar column 'y' has {int(bad_log.sum())} non-positive 'ok' value(s)."
                )

        clean["y"] = y_num
        if "yerr" in clean.columns:
            ye = pd.to_numeric(clean["yerr"], errors="coerce")
            bad_ye = is_ok & clean["yerr"].notna() & (~np.isfinite(ye) | (ye < 0.0))
            if bool(bad_ye.any()):
                raise ValidationError(
                    f"Plot '{spec.name}': Column 'yerr' has negative or non-finite values."
                )
            clean["yerr"] = ye

        return clean

    def render(
        self,
        df: pd.DataFrame,
        spec: PlotSpec,
        defaults: PlotDefaults,
        labels: LabelResolver,
        out_base_dir: Path,
    ) -> list[Path]:
        configure_matplotlib_theme(defaults)

        opts = spec.options
        yscale = str(opts.get("yscale", "linear"))
        palette = resolve_palette(opts.get("palette", defaults.palette))
        grid_mode = str(opts.get("grid", defaults.grid))
        legend_loc = str(opts.get("legend_loc", defaults.legend_loc))
        legend_title = opts.get("legend_title")
        dpi = int(opts.get("dpi", defaults.dpi))
        annotate_values = bool(opts.get("annotate_values", False))
        annotate_fmt = str(opts.get("annotate_fmt", "auto"))
        show_failures = bool(opts.get("show_failures", True))

        work = df.copy()
        has_series = "series" in work.columns
        if not has_series:
            work["series"] = spec.name

        global_series = _ordered_unique(
            work["series"].tolist(), opts.get("series_order")
        )
        style_map: dict[str, SeriesStyle] = {
            fmt_clean_scalar(sv): resolve_series_style(
                fmt_clean_scalar(sv), idx, spec, palette, labels
            )
            for idx, sv in enumerate(global_series)
        }

        has_facet = "facet" in work.columns
        facet_vals = (
            _ordered_unique(work["facet"].tolist(), opts.get("facet_order"))
            if has_facet
            else [None]
        )
        multi_facet = has_facet and len(facet_vals) >= 2
        share_y_active = multi_facet and bool(opts.get("share_y", False))

        if multi_facet:
            ncols = min(len(facet_vals), max(1, int(opts.get("facet_cols", 3))))
            nrows = math.ceil(len(facet_vals) / ncols)
            figsize = tuple(opts.get("figsize", (5.0 * ncols, 4.1 * nrows + 0.55)))
            fig, axes_grid = plt.subplots(
                nrows,
                ncols,
                figsize=figsize,
                sharey=share_y_active,
                squeeze=False,
            )
            axes = list(axes_grid.ravel())
        else:
            figsize = tuple(opts.get("figsize", (7.0, 4.8)))
            fig, ax_single = plt.subplots(1, 1, figsize=figsize)
            axes = [ax_single]

        ylim_pair = _parse_limit_pair(opts.get("ylim"), "ylim", spec.name)

        # Pass 1: Draw all bars, annotations, scales, and legends before finalizing y-limits
        panel_headroom_flags: list[tuple[Any, bool]] = []
        for panel_idx, fval in enumerate(facet_vals):
            ax = axes[panel_idx]
            if has_facet:
                fkey = fmt_clean_scalar(fval)
                panel_df = work[work["facet"].map(fmt_clean_scalar) == fkey]
            else:
                panel_df = work

            x_cats = _ordered_unique(panel_df["x"].tolist(), opts.get("x_order"))
            n_x = len(x_cats)
            n_s = max(1, len(global_series))
            group_width = 0.8
            bar_w = group_width / n_s
            x_idx = np.arange(n_x, dtype=float)

            row_map: dict[tuple[str, str], pd.Series] = {}
            for _, row in panel_df.iterrows():
                row_map[
                    (fmt_clean_scalar(row["series"]), fmt_clean_scalar(row["x"]))
                ] = row

            valid_ys = panel_df["y"].dropna()
            valid_ys = valid_ys[np.isfinite(valid_ys)]
            if yscale == "log":
                pos_ys = valid_ys[valid_ys > 0.0]
                stub_base = float(pos_ys.min()) * 0.5 if not pos_ys.empty else 1e-3
                stub_height = stub_base * 0.6
            else:
                ymax_ref = float(valid_ys.max()) if not valid_ys.empty else 1.0
                stub_base = 0.0
                stub_height = max(0.03 * ymax_ref, 0.02)

            failure_annotations: list[tuple[float, float, str]] = []

            for s_i, sval in enumerate(global_series):
                skey = fmt_clean_scalar(sval)
                st = style_map[skey]
                offset = (s_i - (n_s - 1) / 2.0) * bar_w

                xs_ok: list[float] = []
                ys_ok: list[float] = []
                yerr_ok: list[float] = []
                has_yerr_vals = False

                for x_i, xval in enumerate(x_cats):
                    xkey = fmt_clean_scalar(xval)
                    xpos = x_idx[x_i] + offset
                    row = row_map.get((skey, xkey))
                    if row is None:
                        continue

                    status_val = row["status"] if "status" in row.index else "ok"
                    conv_val = row["converged"] if "converged" in row.index else None
                    tag = _status_tag(status_val, conv_val)
                    yval = row["y"]
                    is_failed_status = (
                        status_val is not None
                        and pd.notna(status_val)
                        and str(status_val).strip().lower() != "ok"
                    )

                    if is_failed_status:
                        if show_failures and tag:
                            ax.bar(
                                [xpos],
                                [stub_height],
                                bottom=stub_base,
                                width=bar_w * 0.9,
                                facecolor="#F8E8E8",
                                edgecolor="#B03030",
                                hatch="///",
                                linewidth=0.9,
                                zorder=3,
                            )
                            failure_annotations.append(
                                (xpos, stub_base + stub_height, tag)
                            )
                        continue

                    if pd.notna(yval) and math.isfinite(float(yval)):
                        xs_ok.append(xpos)
                        ys_ok.append(float(yval))
                        if "yerr" in row.index and pd.notna(row["yerr"]):
                            yerr_ok.append(float(row["yerr"]))
                            has_yerr_vals = True
                        else:
                            yerr_ok.append(0.0)
                        if show_failures and tag == "NC":
                            failure_annotations.append((xpos, float(yval), "NC"))

                if xs_ok:
                    bars = ax.bar(
                        xs_ok,
                        ys_ok,
                        width=bar_w * 0.92,
                        color=st.color,
                        alpha=st.alpha,
                        edgecolor="#222222",
                        linewidth=0.6,
                        yerr=yerr_ok if has_yerr_vals else None,
                        capsize=3.0 if has_yerr_vals else 0.0,
                        label=st.label if has_series else None,
                        zorder=st.zorder,
                    )
                    if annotate_values:
                        for b, yv in zip(bars, ys_ok):
                            va = "bottom" if yv >= 0.0 else "top"
                            dy = 3 if yv >= 0.0 else -3
                            ax.annotate(
                                _format_bar_value(yv, annotate_fmt),
                                xy=(b.get_x() + b.get_width() / 2.0, yv),
                                xytext=(0, dy),
                                textcoords="offset points",
                                ha="center",
                                va=va,
                                fontsize=7.5,
                            )
                elif has_series:
                    ax.bar(
                        [],
                        [],
                        color=st.color,
                        alpha=st.alpha,
                        edgecolor="#222222",
                        linewidth=0.6,
                        label=st.label,
                    )

            if yscale == "log":
                if valid_ys.empty and not failure_annotations:
                    ax.set_ylim(0.1, 1.0)
                ax.set_yscale("log")

            for fx, fy, tag in failure_annotations:
                dy = 14 if (annotate_values and tag == "NC") else 4
                ax.annotate(
                    tag,
                    xy=(fx, fy),
                    xytext=(0, dy),
                    textcoords="offset points",
                    ha="center",
                    va="bottom",
                    fontsize=7.2,
                    fontfamily="monospace",
                    fontweight="bold",
                    color="#B03030",
                    rotation=90 if n_s >= 4 else 0,
                    zorder=6,
                )

            _draw_hv_lines(ax, opts.get("hlines"), "h")
            ax.set_xticks(x_idx)
            ax.set_xticklabels([labels.x_label(v) for v in x_cats])
            _apply_grid(ax, grid_mode)

            if opts.get("xlabel"):
                ax.set_xlabel(str(opts["xlabel"]))
            if opts.get("ylabel"):
                ax.set_ylabel(str(opts["ylabel"]))

            if multi_facet:
                ax.set_title(labels.facet_label(fval))
            else:
                title = str(opts.get("title", ""))
                if has_facet and fval is not None and (
                    spec.facet_labels or opts.get("facet_title_template")
                ):
                    flab = labels.facet_label(fval)
                    if flab and flab not in title:
                        title = f"{title} ({flab})" if title else flab
                if title:
                    ax.set_title(title)

            _apply_legend(ax, legend_loc, legend_title, [])
            panel_headroom_flags.append(
                (ax, bool(annotate_values or failure_annotations))
            )

        # Pass 2: Finalize y-limits and annotation headroom once for shared y-axes
        visible_axes = [ax for ax, _ in panel_headroom_flags]
        if ylim_pair is not None:
            for ax in (visible_axes[:1] if share_y_active else visible_axes):
                cur_lo, cur_hi = ax.get_ylim()
                ax.set_ylim(
                    ylim_pair[0] if ylim_pair[0] is not None else cur_lo,
                    ylim_pair[1] if ylim_pair[1] is not None else cur_hi,
                )

        if ylim_pair is None or ylim_pair[1] is None:
            if share_y_active:
                if any(r for _, r in panel_headroom_flags) and visible_axes:
                    ax0 = visible_axes[0]
                    cur_lo, cur_hi = ax0.get_ylim()
                    if yscale == "log" and cur_hi > 0.0:
                        ax0.set_ylim(cur_lo, cur_hi * 2.2)
                    elif cur_hi > cur_lo:
                        ax0.set_ylim(cur_lo, cur_hi + 0.18 * (cur_hi - cur_lo))
            else:
                for ax, needs_room in panel_headroom_flags:
                    if not needs_room:
                        continue
                    cur_lo, cur_hi = ax.get_ylim()
                    if yscale == "log" and cur_hi > 0.0:
                        ax.set_ylim(cur_lo, cur_hi * 2.2)
                    elif cur_hi > cur_lo:
                        ax.set_ylim(cur_lo, cur_hi + 0.18 * (cur_hi - cur_lo))

        if multi_facet:
            for unused in axes[len(facet_vals) :]:
                unused.set_visible(False)
            if opts.get("title"):
                fig.suptitle(str(opts["title"]), y=0.995)
            fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.96 if opts.get("title") else 1.0))
        else:
            fig.tight_layout()

        out_path = resolve_output_path(out_base_dir, spec.subdir, spec.name, ".png")
        return [save_png(fig, out_path, dpi=dpi)]


class StackedHandler(PlotHandler):
    kind = "stacked"
    required_columns = frozenset({"x", "stage", "y"})
    optional_columns = frozenset({"series", "facet", "dofs"})
    allowed_options = frozenset(
        {
            "title",
            "xlabel",
            "ylabel",
            "legend_title",
            "normalize",
            "ylim",
            "x_order",
            "series_order",
            "stage_order",
            "facet_order",
            "facet_cols",
            "facet_title_template",
            "figsize",
            "annotate_totals",
            "annotate_dofs",
            "allow_duplicates",
            "max_series",
            "max_facets",
            "grid",
            "legend_loc",
            "palette",
            "dpi",
        }
    )

    def validate(self, df: pd.DataFrame, spec: PlotSpec) -> pd.DataFrame:
        warnings = validate_columns(
            df, self.required_columns, self.optional_columns, spec.name
        )
        for w in warnings:
            print(w, file=sys.stderr)

        _parse_limit_pair(spec.options.get("ylim"), "ylim", spec.name)
        _validate_figsize(spec.options.get("figsize"), spec.name)

        clean = df.copy()
        y_num = pd.to_numeric(clean["y"], errors="coerce")
        bad_y = ~np.isfinite(y_num) | (y_num < 0.0)
        if bool(bad_y.any()):
            raise ValidationError(
                f"Plot '{spec.name}': Stacked column 'y' has {int(bad_y.sum())} "
                f"negative, NULL, or non-finite value(s)."
            )
        clean["y"] = y_num.astype(float)

        max_series = int(spec.options.get("max_series", 12))
        max_facets = int(spec.options.get("max_facets", 12))
        validate_cardinality(clean, "series", max_series, spec.name)
        validate_cardinality(clean, "facet", max_facets, spec.name)

        if not bool(spec.options.get("allow_duplicates", False)):
            validate_no_duplicates(
                clean, ["facet", "series", "x", "stage"], "y", spec.name
            )

        return clean

    def render(
        self,
        df: pd.DataFrame,
        spec: PlotSpec,
        defaults: PlotDefaults,
        labels: LabelResolver,
        out_base_dir: Path,
    ) -> list[Path]:
        configure_matplotlib_theme(defaults)

        opts = spec.options
        normalize = bool(opts.get("normalize", True))
        annotate_totals = bool(opts.get("annotate_totals", True))
        annotate_dofs = bool(opts.get("annotate_dofs", True))
        palette = resolve_palette(opts.get("palette", defaults.palette))
        grid_mode = str(opts.get("grid", defaults.grid))
        legend_loc = str(opts.get("legend_loc", defaults.legend_loc))
        legend_title = opts.get("legend_title")
        dpi = int(opts.get("dpi", defaults.dpi))

        work = df.copy()
        has_series = "series" in work.columns
        if not has_series:
            work["series"] = "__single__"

        # Drop stages whose values across the entire figure are <= 1e-12
        stage_max = work.groupby(work["stage"].map(fmt_clean_scalar))["y"].max()
        active_stage_keys = {k for k, v in stage_max.items() if float(v) > 1e-12}
        if active_stage_keys:
            work = work[work["stage"].map(fmt_clean_scalar).isin(active_stage_keys)]

        stages = _ordered_unique(work["stage"].tolist(), opts.get("stage_order"))
        global_series = _ordered_unique(
            work["series"].tolist(), opts.get("series_order")
        )

        stage_colors: dict[str, str] = {}
        stage_disp: dict[str, str] = {}
        for i, st_val in enumerate(stages):
            st_key = fmt_clean_scalar(st_val)
            stage_colors[st_key] = labels.stage_color(
                st_val, palette[i % len(palette)]
            )
            stage_disp[st_key] = labels.stage_label(st_val)

        has_facet = "facet" in work.columns
        facet_vals = (
            _ordered_unique(work["facet"].tolist(), opts.get("facet_order"))
            if has_facet
            else [None]
        )
        multi_facet = has_facet and len(facet_vals) >= 2

        if multi_facet:
            ncols = min(len(facet_vals), max(1, int(opts.get("facet_cols", 3))))
            nrows = math.ceil(len(facet_vals) / ncols)
            figsize = tuple(opts.get("figsize", (5.4 * ncols, 4.3 * nrows + 0.55)))
            fig, axes_grid = plt.subplots(
                nrows,
                ncols,
                figsize=figsize,
                sharey=False,  # Independent y-axes for faceted stacked plots
                squeeze=False,
            )
            axes = list(axes_grid.ravel())
        else:
            figsize = tuple(opts.get("figsize", (7.4, 5.0)))
            fig, ax_single = plt.subplots(1, 1, figsize=figsize)
            axes = [ax_single]

        ylim_pair = _parse_limit_pair(opts.get("ylim"), "ylim", spec.name)

        for panel_idx, fval in enumerate(facet_vals):
            ax = axes[panel_idx]
            if has_facet:
                fkey = fmt_clean_scalar(fval)
                panel_df = work[work["facet"].map(fmt_clean_scalar) == fkey]
            else:
                panel_df = work

            x_cats = _ordered_unique(panel_df["x"].tolist(), opts.get("x_order"))
            n_x = len(x_cats)
            n_s = max(1, len(global_series))
            bar_w = 0.78 / n_s
            x_idx = np.arange(n_x, dtype=float)

            val_map: dict[tuple[str, str, str], float] = {}
            dofs_by_x: dict[str, int] = {}
            for _, row in panel_df.iterrows():
                xk = fmt_clean_scalar(row["x"])
                sk = fmt_clean_scalar(row["series"])
                stk = fmt_clean_scalar(row["stage"])
                val_map[(sk, xk, stk)] = float(row["y"])
                if (
                    "dofs" in row.index
                    and pd.notna(row["dofs"])
                    and xk not in dofs_by_x
                ):
                    try:
                        dofs_by_x[xk] = int(round(float(row["dofs"])))
                    except (TypeError, ValueError):
                        pass

            panel_totals: list[float] = []
            labeled_stages: set[str] = set()

            for s_i, sval in enumerate(global_series):
                sk = fmt_clean_scalar(sval)
                offset = (s_i - (n_s - 1) / 2.0) * bar_w
                xs = x_idx + offset

                raw_totals = np.zeros(n_x, dtype=float)
                for x_i, xval in enumerate(x_cats):
                    xk = fmt_clean_scalar(xval)
                    raw_totals[x_i] = sum(
                        val_map.get((sk, xk, fmt_clean_scalar(st_v)), 0.0)
                        for st_v in stages
                    )
                panel_totals.extend(t for t in raw_totals.tolist() if t > 0.0)

                bottoms = np.zeros(n_x, dtype=float)
                for st_v in stages:
                    stk = fmt_clean_scalar(st_v)
                    heights = np.zeros(n_x, dtype=float)
                    for x_i, xval in enumerate(x_cats):
                        xk = fmt_clean_scalar(xval)
                        v = val_map.get((sk, xk, stk), 0.0)
                        if normalize:
                            heights[x_i] = (
                                (100.0 * v / raw_totals[x_i])
                                if raw_totals[x_i] > 0.0
                                else 0.0
                            )
                        else:
                            heights[x_i] = v

                    lbl = stage_disp[stk] if stk not in labeled_stages else None
                    labeled_stages.add(stk)
                    ax.bar(
                        xs,
                        heights,
                        bottom=bottoms,
                        width=bar_w * 0.9,
                        color=stage_colors[stk],
                        edgecolor="#222222",
                        linewidth=0.45,
                        label=lbl,
                        zorder=3,
                    )
                    bottoms = bottoms + heights

                if annotate_totals:
                    s_disp = labels.series_label(sval, idx=s_i) if has_series else ""
                    rot = 40 if n_s > 3 else 0
                    for x_i, tot in enumerate(raw_totals):
                        if tot <= 0.0:
                            continue
                        top_y = bottoms[x_i]
                        txt = (
                            f"{s_disp}\n{_format_compact_time(tot)}"
                            if s_disp
                            else _format_compact_time(tot)
                        )
                        ax.annotate(
                            txt,
                            xy=(xs[x_i], top_y),
                            xytext=(0, 3),
                            textcoords="offset points",
                            ha="center",
                            va="bottom",
                            fontsize=7.2,
                            rotation=rot,
                        )

            if not normalize and not multi_facet and len(panel_totals) >= 2:
                tmin, tmax = min(panel_totals), max(panel_totals)
                if tmin > 0.0 and (tmax / tmin) > 20.0:
                    print(
                        f"[WARN] Plot '{spec.name}': Stacked raw totals span a ratio of "
                        f"{tmax / tmin:.1f}x (>20x). Consider normalize=true or faceting.",
                        file=sys.stderr,
                    )

            if normalize:
                ax.set_yticks([0, 20, 40, 60, 80, 100])
                ax.set_ylim(0.0, 122.0)

            if ylim_pair is not None:
                cur_lo, cur_hi = ax.get_ylim()
                ax.set_ylim(
                    ylim_pair[0] if ylim_pair[0] is not None else cur_lo,
                    ylim_pair[1] if ylim_pair[1] is not None else cur_hi,
                )

            if (
                not normalize
                and annotate_totals
                and (ylim_pair is None or ylim_pair[1] is None)
            ):
                cur_lo, cur_hi = ax.get_ylim()
                if cur_hi > cur_lo:
                    ax.set_ylim(cur_lo, cur_hi + 0.22 * (cur_hi - cur_lo))

            tick_labels: list[str] = []
            for xv in x_cats:
                xk = fmt_clean_scalar(xv)
                base_lbl = labels.x_label(xv)
                if annotate_dofs and xk in dofs_by_x:
                    base_lbl = f"{base_lbl}\n({dofs_by_x[xk]:,} DoFs)"
                tick_labels.append(base_lbl)

            ax.set_xticks(x_idx)
            ax.set_xticklabels(tick_labels)
            _apply_grid(ax, grid_mode)

            if opts.get("xlabel"):
                ax.set_xlabel(str(opts["xlabel"]))
            default_ylabel = "Share of wall time (%)" if normalize else "Time (s)"
            ax.set_ylabel(str(opts.get("ylabel", default_ylabel)))

            if multi_facet:
                ax.set_title(labels.facet_label(fval))
            else:
                title = str(opts.get("title", ""))
                if has_facet and fval is not None and (
                    spec.facet_labels or opts.get("facet_title_template")
                ):
                    flab = labels.facet_label(fval)
                    if flab and flab not in title:
                        title = f"{title} ({flab})" if title else flab
                if title:
                    ax.set_title(title)

            _apply_legend(ax, legend_loc, legend_title, [])

        if multi_facet:
            for unused in axes[len(facet_vals) :]:
                unused.set_visible(False)
            if opts.get("title"):
                fig.suptitle(str(opts["title"]), y=0.995)
            fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.96 if opts.get("title") else 1.0))
        else:
            fig.tight_layout()

        out_path = resolve_output_path(out_base_dir, spec.subdir, spec.name, ".png")
        return [save_png(fig, out_path, dpi=dpi)]
