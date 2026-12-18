"""PNG-only LineHandler supporting linear/log/categorical axes, slopes, facets, and non-converged markers."""

from __future__ import annotations

from fractions import Fraction
import math
from pathlib import Path
import sys
from typing import Any

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from .core import (
    VALID_LINESTYLES,
    LabelResolver,
    PlotDefaults,
    PlotHandler,
    PlotSpec,
    SeriesStyle,
    ValidationError,
    configure_matplotlib_theme,
    fmt_clean_scalar,
    resolve_color,
    resolve_output_path,
    resolve_palette,
    resolve_series_style,
    save_png,
    validate_cardinality,
    validate_columns,
    validate_no_duplicates,
    validate_positive_log,
)


def _is_falsy_converged(val: Any) -> bool:
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return False
    if isinstance(val, (bool, np.bool_)):
        return not bool(val)
    if isinstance(val, (int, np.integer, float, np.floating)):
        return float(val) == 0.0
    if isinstance(val, str):
        return val.strip().lower() in {"0", "false", "no", "nc"}
    return False


def _ordered_unique(values: list[Any], explicit_order: list[Any] | None) -> list[Any]:
    seen: list[Any] = []
    seen_str: set[str] = set()
    for v in values:
        sv = fmt_clean_scalar(v)
        if sv not in seen_str:
            seen_str.add(sv)
            seen.append(v)

    if not explicit_order:
        return seen

    by_key = {fmt_clean_scalar(v): v for v in seen}
    ordered: list[Any] = []
    used: set[str] = set()
    for item in explicit_order:
        key = fmt_clean_scalar(item)
        if key in by_key and key not in used:
            ordered.append(by_key[key])
            used.add(key)
    for v in seen:
        key = fmt_clean_scalar(v)
        if key not in used:
            ordered.append(v)
            used.add(key)
    return ordered


def _parse_limit_pair(
    raw_lim: Any, name: str, plot_name: str
) -> tuple[float | None, float | None] | None:
    if raw_lim is None:
        return None
    if not isinstance(raw_lim, (list, tuple)) or len(raw_lim) != 2:
        raise ValidationError(
            f"Plot '{plot_name}': {name} must be a 2-element list [min, max]."
        )
    out: list[float | None] = []
    for item in raw_lim:
        if item is None:
            out.append(None)
        elif isinstance(item, str) and item.strip().lower() in {
            "",
            "null",
            "none",
            "auto",
        }:
            out.append(None)
        elif (
            isinstance(item, (int, float))
            and not isinstance(item, bool)
            and math.isfinite(float(item))
        ):
            out.append(float(item))
        else:
            raise ValidationError(
                f"Plot '{plot_name}': invalid {name} bound {item!r} "
                f"(use finite number or 'auto')."
            )
    return (out[0], out[1])


def _validate_figsize(raw: Any, plot_name: str) -> None:
    if raw is None:
        return
    if (
        not isinstance(raw, (list, tuple))
        or len(raw) != 2
        or any(
            isinstance(v, bool)
            or not isinstance(v, (int, float))
            or not math.isfinite(float(v))
            or float(v) <= 0.0
            for v in raw
        )
    ):
        raise ValidationError(
            f"Plot '{plot_name}': figsize must be [width, height] with finite values > 0 "
            f"(got {raw!r})."
        )


def _validate_hv_lines(lines: Any, opt_name: str, plot_name: str) -> None:
    if lines is None:
        return
    items = lines if isinstance(lines, list) else [lines]
    allowed_keys = {"val", "label", "color", "linestyle"}
    for i, item in enumerate(items):
        if isinstance(item, (int, float)) and not isinstance(item, bool):
            if not math.isfinite(float(item)):
                raise ValidationError(
                    f"Plot '{plot_name}': {opt_name}[{i}] must be finite (got {item!r})."
                )
        elif isinstance(item, dict):
            unknown = set(item.keys()) - allowed_keys
            if unknown:
                raise ValidationError(
                    f"Plot '{plot_name}': {opt_name}[{i}] has unknown key(s): "
                    f"{sorted(unknown)}."
                )
            val = item.get("val")
            if (
                isinstance(val, bool)
                or not isinstance(val, (int, float))
                or not math.isfinite(float(val))
            ):
                raise ValidationError(
                    f"Plot '{plot_name}': {opt_name}[{i}].val must be a finite number "
                    f"(got {val!r})."
                )
            if "color" in item and item["color"] is not None:
                try:
                    resolve_color(str(item["color"]), "#555555")
                except ValueError as exc:
                    raise ValidationError(
                        f"Plot '{plot_name}': {opt_name}[{i}].color invalid: {exc}"
                    ) from exc
            if "linestyle" in item and item["linestyle"] is not None:
                if item["linestyle"] not in VALID_LINESTYLES:
                    raise ValidationError(
                        f"Plot '{plot_name}': {opt_name}[{i}].linestyle must be one of "
                        f"{sorted(VALID_LINESTYLES)} (got {item['linestyle']!r})."
                    )
        else:
            raise ValidationError(
                f"Plot '{plot_name}': {opt_name}[{i}] must be a number or {{val, ...}} dict."
            )


def _apply_grid(ax: Any, grid_mode: str) -> None:
    if grid_mode == "none":
        ax.grid(False)
    elif grid_mode == "both":
        ax.grid(True, which="major", alpha=0.35, linestyle="--", linewidth=0.6)
        ax.grid(True, which="minor", alpha=0.16, linestyle=":", linewidth=0.5)
    else:
        ax.grid(True, which="major", alpha=0.35, linestyle="--", linewidth=0.6)


def _apply_legend(
    ax: Any, legend_loc: str, legend_title: str | None, extra_handles: list[Any]
) -> None:
    if legend_loc == "none":
        return
    handles, labels = ax.get_legend_handles_labels()
    for h in extra_handles:
        handles.append(h)
        labels.append(h.get_label())
    if not handles:
        return
    kwargs: dict[str, Any] = {"frameon": True, "framealpha": 0.9}
    if legend_title:
        kwargs["title"] = legend_title
    if legend_loc == "outside":
        ax.legend(
            handles,
            labels,
            loc="center left",
            bbox_to_anchor=(1.02, 0.5),
            borderaxespad=0.0,
            **kwargs,
        )
    else:
        ax.legend(handles, labels, loc=legend_loc, **kwargs)


def _format_slope_label(slope: float, var: str) -> str:
    frac = Fraction(slope).limit_denominator(12)
    if abs(float(frac) - slope) <= 0.015:
        if frac.denominator == 1:
            exp_str = str(frac.numerator)
        else:
            exp_str = f"{frac.numerator}/{frac.denominator}"
    else:
        exp_str = f"{slope:g}"
    if exp_str == "1":
        return rf"$\mathcal{{O}}({var})$"
    return rf"$\mathcal{{O}}({var}^{{{exp_str}}})$"


def _draw_reference_slopes(
    ax: Any,
    slopes: list[float],
    slope_var: str,
    xscale: str,
    yscale: str,
) -> None:
    if xscale != "log" or yscale != "log" or not slopes:
        return

    xlim = ax.get_xlim()
    ylim = ax.get_ylim()
    x_lo, x_hi = min(xlim), max(xlim)
    y_lo, y_hi = min(ylim), max(ylim)
    if x_lo <= 0.0 or x_hi <= 0.0 or y_lo <= 0.0 or y_hi <= 0.0:
        return

    lx_lo, lx_hi = math.log10(x_lo), math.log10(x_hi)
    ly_lo, ly_hi = math.log10(y_lo), math.log10(y_hi)
    if lx_hi <= lx_lo or ly_hi <= ly_lo:
        return

    x1 = 10.0 ** (lx_lo + 0.12 * (lx_hi - lx_lo))
    x2 = 10.0 ** (lx_lo + 0.96 * (lx_hi - lx_lo))
    styles = (":", "--", "-.")

    for i, raw_s in enumerate(slopes):
        s = float(raw_s)
        anchor_frac = min(0.82, 0.22 + 0.14 * i)
        y_anchor = 10.0 ** (ly_lo + anchor_frac * (ly_hi - ly_lo))
        xs = np.array([x1, x2], dtype=float)
        if s >= 0.0:
            ys = y_anchor * (xs / x1) ** s
            if ys[1] > y_hi * 0.92:
                ys = ys * (y_hi * 0.90 / ys[1])
        else:
            ys = y_anchor * (xs / x2) ** s
            if ys[0] > y_hi * 0.92:
                ys = ys * (y_hi * 0.90 / ys[0])
        ax.plot(
            xs,
            ys,
            color="#666666",
            linestyle=styles[i % len(styles)],
            linewidth=1.1,
            alpha=0.85,
            label=_format_slope_label(s, slope_var),
            zorder=1,
        )

    ax.set_xlim(xlim)
    ax.set_ylim(ylim)


def _draw_hv_lines(ax: Any, lines: Any, orientation: str) -> None:
    if not lines:
        return
    if not isinstance(lines, list):
        lines = [lines]
    for item in lines:
        if isinstance(item, (int, float)) and not isinstance(item, bool):
            val = float(item)
            label = None
            color = "#555555"
            ls = "--"
        elif isinstance(item, dict) and "val" in item:
            val = float(item["val"])
            label = item.get("label")
            color = resolve_color(item.get("color"), "#555555")
            ls = str(item.get("linestyle", "--"))
        else:
            continue
        if orientation == "h":
            ax.axhline(
                val,
                color=color,
                linestyle=ls,
                linewidth=1.1,
                alpha=0.85,
                label=label,
                zorder=1,
            )
        else:
            ax.axvline(
                val,
                color=color,
                linestyle=ls,
                linewidth=1.1,
                alpha=0.85,
                label=label,
                zorder=1,
            )


class LineHandler(PlotHandler):
    kind = "line"
    required_columns = frozenset({"x", "y"})
    optional_columns = frozenset({"series", "facet", "converged", "yerr"})
    allowed_options = frozenset(
        {
            "title",
            "xlabel",
            "ylabel",
            "legend_title",
            "xscale",
            "yscale",
            "invert_x",
            "invert_y",
            "xlim",
            "ylim",
            "xticks",
            "x_order",
            "series_order",
            "facet_order",
            "facet_cols",
            "facet_title_template",
            "share_x",
            "share_y",
            "figsize",
            "reference_slopes",
            "slope_var",
            "hlines",
            "vlines",
            "identity_line",
            "hollow_non_converged",
            "markevery",
            "allow_duplicates",
            "min_points",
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

        xscale = str(spec.options.get("xscale", "linear"))
        yscale = str(spec.options.get("yscale", "linear"))
        if xscale not in {"linear", "log", "categorical"}:
            raise ValidationError(
                f"Plot '{spec.name}': xscale must be 'linear', 'log', or 'categorical' "
                f"(got {xscale!r})."
            )
        if yscale not in {"linear", "log"}:
            raise ValidationError(
                f"Plot '{spec.name}': yscale must be 'linear' or 'log' (got {yscale!r})."
            )

        xlim_pair = _parse_limit_pair(spec.options.get("xlim"), "xlim", spec.name)
        ylim_pair = _parse_limit_pair(spec.options.get("ylim"), "ylim", spec.name)
        if xscale == "log" and xlim_pair is not None:
            if any(b is not None and b <= 0.0 for b in xlim_pair):
                raise ValidationError(
                    f"Plot '{spec.name}': xlim bounds must be > 0 when xscale='log' "
                    f"(got {xlim_pair})."
                )
        if yscale == "log" and ylim_pair is not None:
            if any(b is not None and b <= 0.0 for b in ylim_pair):
                raise ValidationError(
                    f"Plot '{spec.name}': ylim bounds must be > 0 when yscale='log' "
                    f"(got {ylim_pair})."
                )

        ref_slopes = spec.options.get("reference_slopes")
        if ref_slopes is not None:
            if not isinstance(ref_slopes, list) or not all(
                isinstance(s, (int, float))
                and not isinstance(s, bool)
                and math.isfinite(float(s))
                for s in ref_slopes
            ):
                raise ValidationError(
                    f"Plot '{spec.name}': reference_slopes must be a list of finite numbers."
                )

        xticks_opt = spec.options.get("xticks")
        if xticks_opt is not None:
            if isinstance(xticks_opt, str):
                if xticks_opt not in {"from_data", "integer"}:
                    raise ValidationError(
                        f"Plot '{spec.name}': xticks must be 'from_data', 'integer', or a list "
                        f"(got {xticks_opt!r})."
                    )
            elif not isinstance(xticks_opt, list) or not xticks_opt:
                raise ValidationError(
                    f"Plot '{spec.name}': xticks list must be non-empty (got {xticks_opt!r})."
                )

        markevery_opt = spec.options.get("markevery")
        if markevery_opt is not None:
            valid_me = (markevery_opt == "auto") or (
                isinstance(markevery_opt, int)
                and not isinstance(markevery_opt, bool)
                and markevery_opt >= 1
            )
            if not valid_me:
                raise ValidationError(
                    f"Plot '{spec.name}': markevery must be 'auto' or int >= 1 "
                    f"(got {markevery_opt!r})."
                )

        min_pts_raw = spec.options.get("min_points", 2)
        if (
            isinstance(min_pts_raw, bool)
            or not isinstance(min_pts_raw, int)
            or min_pts_raw < 1
        ):
            raise ValidationError(
                f"Plot '{spec.name}': min_points must be an integer >= 1 "
                f"(got {min_pts_raw!r})."
            )

        _validate_figsize(spec.options.get("figsize"), spec.name)
        _validate_hv_lines(spec.options.get("hlines"), "hlines", spec.name)
        _validate_hv_lines(spec.options.get("vlines"), "vlines", spec.name)

        clean = df.copy()

        y_num = pd.to_numeric(clean["y"], errors="coerce")
        bad_y = ~np.isfinite(y_num)
        if bool(bad_y.any()):
            raise ValidationError(
                f"Plot '{spec.name}': Column 'y' has {int(bad_y.sum())} NULL or non-finite value(s)."
            )
        clean["y"] = y_num.astype(float)

        if "yerr" in clean.columns:
            ye_num = pd.to_numeric(clean["yerr"], errors="coerce")
            bad_ye = ~np.isfinite(ye_num) | (ye_num < 0.0)
            if bool(bad_ye.any()):
                raise ValidationError(
                    f"Plot '{spec.name}': Column 'yerr' has {int(bad_ye.sum())} "
                    f"negative, NULL, or non-finite value(s)."
                )
            clean["yerr"] = ye_num.astype(float)

        if xscale != "categorical":
            x_num = pd.to_numeric(clean["x"], errors="coerce")
            bad_x = ~np.isfinite(x_num)
            if bool(bad_x.any()):
                raise ValidationError(
                    f"Plot '{spec.name}': Column 'x' has {int(bad_x.sum())} NULL or non-finite value(s)."
                )
            clean["x"] = x_num.astype(float)

        if xscale == "log":
            validate_positive_log(clean, "x", spec.name)
        if yscale == "log":
            validate_positive_log(clean, "y", spec.name)

        max_series = int(spec.options.get("max_series", 12))
        max_facets = int(spec.options.get("max_facets", 12))
        validate_cardinality(clean, "series", max_series, spec.name)
        validate_cardinality(clean, "facet", max_facets, spec.name)

        if not bool(spec.options.get("allow_duplicates", False)):
            validate_no_duplicates(clean, ["facet", "series", "x"], "y", spec.name)

        if min_pts_raw > 1:
            group_cols = [c for c in ("facet", "series") if c in clean.columns]
            if group_cols:
                for key, grp in clean.groupby(group_cols, dropna=False, sort=False):
                    if len(grp) < min_pts_raw:
                        raise ValidationError(
                            f"Plot '{spec.name}': Group {key!r} has only {len(grp)} point(s) "
                            f"(min_points={min_pts_raw})."
                        )
            elif len(clean) < min_pts_raw:
                raise ValidationError(
                    f"Plot '{spec.name}': Dataset has only {len(clean)} point(s) "
                    f"(min_points={min_pts_raw})."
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
        xscale = str(opts.get("xscale", "linear"))
        yscale = str(opts.get("yscale", "linear"))
        palette = resolve_palette(opts.get("palette", defaults.palette))
        grid_mode = str(opts.get("grid", defaults.grid))
        legend_loc = str(opts.get("legend_loc", defaults.legend_loc))
        legend_title = opts.get("legend_title")
        dpi = int(opts.get("dpi", defaults.dpi))
        hollow_nc = bool(opts.get("hollow_non_converged", False))
        markevery_opt = opts.get("markevery")

        work = df.copy()
        has_series = "series" in work.columns
        if not has_series:
            work["series"] = spec.name

        global_series = _ordered_unique(
            work["series"].tolist(), opts.get("series_order")
        )
        style_map: dict[str, SeriesStyle] = {}
        for idx, sval in enumerate(global_series):
            skey = fmt_clean_scalar(sval)
            style_map[skey] = resolve_series_style(
                skey, idx, spec, palette, labels
            )

        has_facet = "facet" in work.columns
        facet_vals = (
            _ordered_unique(work["facet"].tolist(), opts.get("facet_order"))
            if has_facet
            else [None]
        )
        multi_facet = has_facet and len(facet_vals) >= 2
        share_x_active = multi_facet and bool(opts.get("share_x", False))
        share_y_active = multi_facet and bool(opts.get("share_y", False))

        if multi_facet:
            ncols = min(len(facet_vals), max(1, int(opts.get("facet_cols", 3))))
            nrows = math.ceil(len(facet_vals) / ncols)
            default_size = (5.0 * ncols, 4.1 * nrows + 0.55)
            figsize = tuple(opts.get("figsize", default_size))
            fig, axes_grid = plt.subplots(
                nrows,
                ncols,
                figsize=figsize,
                sharex=share_x_active,
                sharey=share_y_active,
                squeeze=False,
            )
            axes = list(axes_grid.ravel())
        else:
            figsize = tuple(opts.get("figsize", (7.0, 4.8)))
            fig, ax_single = plt.subplots(1, 1, figsize=figsize)
            axes = [ax_single]

        xlim_pair = _parse_limit_pair(opts.get("xlim"), "xlim", spec.name)
        ylim_pair = _parse_limit_pair(opts.get("ylim"), "ylim", spec.name)

        # Pass 1: Draw data, scales, ticks, and hlines/vlines across all panels
        # BEFORE calling set_xlim/set_ylim so shared axes autoscale over all panels.
        panel_meta: list[tuple[Any, bool]] = []
        for panel_idx, fval in enumerate(facet_vals):
            ax = axes[panel_idx]
            if has_facet:
                fkey = fmt_clean_scalar(fval)
                panel_df = work[work["facet"].map(fmt_clean_scalar) == fkey]
            else:
                panel_df = work

            cat_positions: dict[str, int] = {}
            cat_order: list[Any] = []
            if xscale == "categorical":
                cat_src = work if share_x_active else panel_df
                cat_order = _ordered_unique(cat_src["x"].tolist(), opts.get("x_order"))
                cat_positions = {fmt_clean_scalar(v): i for i, v in enumerate(cat_order)}

            panel_has_nc = False
            for sval in global_series:
                skey = fmt_clean_scalar(sval)
                sdf = panel_df[panel_df["series"].map(fmt_clean_scalar) == skey]
                if sdf.empty:
                    continue

                if xscale == "categorical":
                    sdf = sdf.copy()
                    sdf["_xpos"] = sdf["x"].map(
                        lambda v: cat_positions[fmt_clean_scalar(v)]
                    )
                    sdf = sdf.sort_values("_xpos", kind="mergesort")
                    xs = sdf["_xpos"].to_numpy(dtype=float)
                else:
                    sdf = sdf.sort_values("x", kind="mergesort")
                    xs = sdf["x"].to_numpy(dtype=float)
                ys = sdf["y"].to_numpy(dtype=float)

                st = style_map[skey]
                ls = (
                    "None"
                    if (st.linestyle in {"none", "None"})
                    else (st.linestyle or "-")
                )
                mk = "None" if (st.marker in {"none", "None"}) else st.marker

                me: int | None = None
                if markevery_opt == "auto":
                    me = max(1, len(xs) // 12) if len(xs) > 25 else 1
                elif isinstance(markevery_opt, int) and markevery_opt >= 1:
                    me = markevery_opt

                plot_label = st.label if has_series else None
                if "yerr" in sdf.columns:
                    yerr = sdf["yerr"].to_numpy(dtype=float)
                    ax.errorbar(
                        xs,
                        ys,
                        yerr=yerr,
                        color=st.color,
                        linestyle=ls,
                        marker=mk,
                        linewidth=st.linewidth,
                        markersize=st.markersize,
                        alpha=st.alpha,
                        zorder=st.zorder,
                        capsize=3.0,
                        markevery=me,
                        label=plot_label,
                    )
                else:
                    ax.plot(
                        xs,
                        ys,
                        color=st.color,
                        linestyle=ls,
                        marker=mk,
                        linewidth=st.linewidth,
                        markersize=st.markersize,
                        alpha=st.alpha,
                        zorder=st.zorder,
                        markevery=me,
                        label=plot_label,
                    )

                if hollow_nc and "converged" in sdf.columns:
                    nc_mask = sdf["converged"].map(_is_falsy_converged).to_numpy(
                        dtype=bool
                    )
                    if bool(nc_mask.any()):
                        panel_has_nc = True
                        unfilled = {
                            "None",
                            "none",
                            "+",
                            "x",
                            "|",
                            "_",
                            "1",
                            "2",
                            "3",
                            "4",
                        }
                        nc_marker = mk if (mk and mk not in unfilled) else "o"
                        ax.scatter(
                            xs[nc_mask],
                            ys[nc_mask],
                            marker=nc_marker,
                            s=(st.markersize + 1.5) ** 2,
                            facecolors="white",
                            edgecolors=st.color,
                            linewidths=1.5,
                            zorder=st.zorder + 2,
                        )

            if xscale == "log":
                ax.set_xscale("log")
            elif xscale == "categorical":
                ax.set_xticks(range(len(cat_order)))
                ax.set_xticklabels([labels.x_label(v) for v in cat_order])
            if yscale == "log":
                ax.set_yscale("log")

            xticks_opt = opts.get("xticks")
            if xscale != "categorical" and xticks_opt is not None:
                if xticks_opt == "from_data":
                    src_df = work if share_x_active else panel_df
                    uniq_x = sorted(src_df["x"].unique().tolist())
                    ax.set_xticks(uniq_x)
                    ax.set_xticklabels([labels.x_label(v) for v in uniq_x])
                elif xticks_opt == "integer":
                    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
                elif isinstance(xticks_opt, list):
                    ax.set_xticks(xticks_opt)
                    ax.set_xticklabels([labels.x_label(v) for v in xticks_opt])

            _draw_hv_lines(ax, opts.get("hlines"), "h")
            _draw_hv_lines(ax, opts.get("vlines"), "v")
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

            panel_meta.append((ax, panel_has_nc))

        # Pass 2: Finalize limits (once for shared axes, per-panel otherwise),
        # draw limit-dependent overlays, legends, and invert axes.
        visible_axes = [ax for ax, _ in panel_meta]

        if xlim_pair is not None:
            for ax in (visible_axes[:1] if share_x_active else visible_axes):
                cur_lo, cur_hi = ax.get_xlim()
                ax.set_xlim(
                    xlim_pair[0] if xlim_pair[0] is not None else cur_lo,
                    xlim_pair[1] if xlim_pair[1] is not None else cur_hi,
                )
        if ylim_pair is not None:
            for ax in (visible_axes[:1] if share_y_active else visible_axes):
                cur_lo, cur_hi = ax.get_ylim()
                ax.set_ylim(
                    ylim_pair[0] if ylim_pair[0] is not None else cur_lo,
                    ylim_pair[1] if ylim_pair[1] is not None else cur_hi,
                )

        for ax, panel_has_nc in panel_meta:
            if opts.get("reference_slopes"):
                _draw_reference_slopes(
                    ax,
                    list(opts["reference_slopes"]),
                    str(opts.get("slope_var", "N")),
                    xscale,
                    yscale,
                )
            if bool(opts.get("identity_line", False)):
                orig_xlim = ax.get_xlim()
                orig_ylim = ax.get_ylim()
                xlo, xhi = min(orig_xlim), max(orig_xlim)
                ylo, yhi = min(orig_ylim), max(orig_ylim)
                lo = max(xlo, ylo)
                hi = min(xhi, yhi)
                if hi > lo:
                    ax.plot(
                        [lo, hi],
                        [lo, hi],
                        color="#666666",
                        linestyle="--",
                        linewidth=1.1,
                        alpha=0.85,
                        label=r"$y = x$",
                        zorder=1,
                    )
                    ax.set_xlim(orig_xlim)
                    ax.set_ylim(orig_ylim)

            extra_handles: list[Any] = []
            if panel_has_nc:
                extra_handles.append(
                    Line2D(
                        [0],
                        [0],
                        marker="o",
                        color="#444444",
                        markerfacecolor="white",
                        markeredgewidth=1.5,
                        linestyle="None",
                        markersize=6.0,
                        label="Non-converged (hollow)",
                    )
                )
            _apply_legend(ax, legend_loc, legend_title, extra_handles)

        if bool(opts.get("invert_x", False)):
            for ax in (visible_axes[:1] if share_x_active else visible_axes):
                if not ax.xaxis_inverted():
                    ax.invert_xaxis()
        if bool(opts.get("invert_y", False)):
            for ax in (visible_axes[:1] if share_y_active else visible_axes):
                if not ax.yaxis_inverted():
                    ax.invert_yaxis()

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
