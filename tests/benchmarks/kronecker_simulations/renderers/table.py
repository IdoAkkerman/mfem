"""Publication Booktabs PNG and aligned Markdown table plugin."""

from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Any, Literal

import matplotlib.pyplot as plt
import numpy as np

from ..config_parser import opt
from ..data_query import ChartData, InputContract
from ..schemas.plots_schema import ChartOptions
from ..style_resolver import StyleResolver, format_scalar_key
from .registry import (
    ChartPlugin,
    atomic_save_figure,
    atomic_write_text,
    format_numeric_value,
    is_converged_flag,
    is_ok_status,
    ordered_unique,
    register_chart,
)


@dataclasses.dataclass(frozen=True)
class TableOptions(ChartOptions):
    """Typed options for ``kind = "table"`` Booktabs summary tables."""

    row_group_header: str = opt(
        "",
        help="Column header for optional SQL 'row_group' column.",
    )
    row_header: str = opt(
        "Method",
        help="Column header for SQL 'row_key' column.",
    )
    value_fmt: Literal[
        "auto",
        "int",
        "float",
        "time",
        "sci",
        "iters_and_time",
        "time_and_speedup",
    ] = opt(
        "auto",
        help="Cell formatter (compound formats pair 'val' with optional 'secondary_val').",
    )
    highlight_best: Literal["none", "min", "max"] = opt(
        "none",
        help="Bold the best numeric value within each (row_group, col_key) group.",
    )
    write_markdown: bool = opt(
        True,
        help="Also write a clean GitHub-flavored Markdown (.md) table alongside the PNG.",
    )
    row_group_order: list[str] = opt(
        default_factory=list,
        help="Explicit ordering of 'row_group' blocks.",
    )
    row_order: list[str] = opt(
        default_factory=list,
        help="Explicit ordering of 'row_key' rows inside each group.",
    )
    col_order: list[str] = opt(
        default_factory=list,
        help="Explicit left-to-right ordering of 'col_key' columns.",
    )
    allow_duplicates: bool = opt(
        False,
        help="Permit duplicate (row_group, row_key, col_key) rows.",
    )


@dataclasses.dataclass(frozen=True)
class _Cell:
    text: str
    numeric: float | None
    kind: str  # "ok" | "nc" | "fail" | "missing"
    is_best: bool = False


def _format_cell(
    val: Any,
    sec_val: Any,
    status: Any,
    converged: Any,
    fmt: str,
) -> _Cell:
    if not is_ok_status(status):
        return _Cell(text=str(status).strip().upper(), numeric=None, kind="fail")
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return _Cell(text="--", numeric=None, kind="missing")

    fval = float(val)
    has_sec = sec_val is not None and not (
        isinstance(sec_val, float) and np.isnan(sec_val)
    )
    conv = is_converged_flag(converged)

    if fmt == "iters_and_time":
        main = format_numeric_value(fval, "int")
        if has_sec:
            txt = f"{main} ({format_numeric_value(float(sec_val), 'time')})"
        else:
            txt = main
    elif fmt == "time_and_speedup":
        main = format_numeric_value(fval, "time")
        if has_sec:
            txt = f"{main} ({float(sec_val):.2f}x)"
        else:
            txt = main
    else:
        txt = format_numeric_value(fval, fmt)

    if not conv:
        return _Cell(text=f"{txt} (NC)", numeric=fval, kind="nc")
    return _Cell(text=txt, numeric=fval, kind="ok")


@register_chart("table")
class TableChartPlugin(ChartPlugin[TableOptions]):
    """Renderer plugin for ``kind = "table"`` Booktabs PNG + Markdown tables."""

    description = "Publication Booktabs PNG table with optional Markdown (.md) export."
    options_cls = TableOptions
    contract = InputContract(
        required=("row_key", "col_key", "val"),
        optional=("row_group", "secondary_val", "status", "converged"),
        unique_keys=("row_group", "row_key", "col_key"),
        numeric_cols=("val", "secondary_val"),
        allow_non_ok_null_y=True,
        description="Tidy cell table pivoted into (row_group, row_key) x col_key.",
    )
    is_table = True
    output_formats = ("png", "md")

    def render(
        self,
        data: ChartData,
        opts: TableOptions,
        style: StyleResolver,
        out_path: Path,
    ) -> list[Path]:
        df = data.df
        has_group = "row_group" in df.columns
        has_sec = "secondary_val" in df.columns
        has_status = "status" in df.columns
        has_conv = "converged" in df.columns

        groups = (
            ordered_unique(df["row_group"].tolist(), opts.row_group_order)
            if has_group
            else [None]
        )
        rows_all = ordered_unique(df["row_key"].tolist(), opts.row_order)
        cols_all = ordered_unique(df["col_key"].tolist(), opts.col_order)

        raw_cells: dict[tuple[str, str, str], _Cell] = {}
        for _, r in df.iterrows():
            gk = format_scalar_key(r["row_group"]) if has_group else ""
            rk = format_scalar_key(r["row_key"])
            ck = format_scalar_key(r["col_key"])
            raw_cells[(gk, rk, ck)] = _format_cell(
                r["val"],
                r["secondary_val"] if has_sec else None,
                r["status"] if has_status else "ok",
                r["converged"] if has_conv else True,
                opts.value_fmt,
            )

        best_map: dict[tuple[str, str], float] = {}
        if opts.highlight_best in ("min", "max"):
            for g in groups:
                gk = format_scalar_key(g) if has_group else ""
                for c in cols_all:
                    ck = format_scalar_key(c)
                    nums = [
                        raw_cells[(gk, format_scalar_key(rk), ck)].numeric
                        for rk in rows_all
                        if (gk, format_scalar_key(rk), ck) in raw_cells
                        and raw_cells[(gk, format_scalar_key(rk), ck)].kind == "ok"
                        and raw_cells[(gk, format_scalar_key(rk), ck)].numeric is not None
                    ]
                    if nums:
                        best_map[(gk, ck)] = (
                            min(nums) if opts.highlight_best == "min" else max(nums)
                        )

        headers: list[str] = []
        if has_group:
            headers.append(opts.row_group_header or "Group")
        headers.append(opts.row_header)
        headers.extend(style.resolve_label("x", c) for c in cols_all)

        grid_rows: list[tuple[bool, list[_Cell]]] = []
        for g_idx, g in enumerate(groups):
            gk = format_scalar_key(g) if has_group else ""
            g_label = style.resolve_label("facet", g) if has_group else ""
            group_sub_rows = [
                rk
                for rk in rows_all
                if any(
                    (gk, format_scalar_key(rk), format_scalar_key(c)) in raw_cells
                    for c in cols_all
                )
            ]
            for r_idx, rk in enumerate(group_sub_rows):
                rk_key = format_scalar_key(rk)
                line_cells: list[_Cell] = []
                if has_group:
                    line_cells.append(
                        _Cell(text=(g_label if r_idx == 0 else ""), numeric=None, kind="ok")
                    )
                line_cells.append(
                    _Cell(text=style.resolve_label("series", rk), numeric=None, kind="ok")
                )
                for c in cols_all:
                    ck = format_scalar_key(c)
                    cell = raw_cells.get(
                        (gk, rk_key, ck), _Cell(text="--", numeric=None, kind="missing")
                    )
                    is_best = False
                    if (
                        cell.kind == "ok"
                        and cell.numeric is not None
                        and (gk, ck) in best_map
                    ):
                        target = best_map[(gk, ck)]
                        is_best = abs(cell.numeric - target) <= 1e-12 * max(1.0, abs(target))
                    line_cells.append(dataclasses.replace(cell, is_best=is_best))
                grid_rows.append((g_idx > 0 and r_idx == 0, line_cells))

        written: list[Path] = []
        png_path = self._render_booktabs_png(
            headers, grid_rows, has_group, opts, style, out_path
        )
        written.append(png_path)

        if opts.write_markdown:
            md_text = self._build_markdown(headers, grid_rows, opts.title)
            written.append(atomic_write_text(md_text, out_path.with_suffix(".md")))

        return written

    def _render_booktabs_png(
        self,
        headers: list[str],
        grid_rows: list[tuple[bool, list[_Cell]]],
        has_group: bool,
        opts: TableOptions,
        style: StyleResolver,
        out_path: Path,
    ) -> Path:
        n_cols = len(headers)
        n_rows = len(grid_rows)

        col_chars = [max(len(h), 4) for h in headers]
        for _, cells in grid_rows:
            for j, cell in enumerate(cells):
                col_chars[j] = max(col_chars[j], len(cell.text))

        total_chars = sum(col_chars) + 2 * n_cols
        fig_w = (
            opts.figsize[0]
            if opts.figsize is not None
            else max(5.5, min(16.0, total_chars * 0.115))
        )
        fig_h = (
            opts.figsize[1]
            if opts.figsize is not None
            else max(1.6, 0.42 * (n_rows + 2.2) + (0.45 if opts.title else 0.0))
        )

        # Always render booktabs tables on crisp white background regardless of dark plot theme.
        table_rc = {
            "font.family": style.theme.font_family,
            "font.size": style.theme.font_size,
            "figure.facecolor": "#FFFFFF",
            "axes.facecolor": "#FFFFFF",
            "savefig.facecolor": "#FFFFFF",
            "text.color": "#111111",
        }

        with plt.rc_context(table_rc):
            fig, ax = plt.subplots(figsize=(fig_w, fig_h))
            ax.axis("off")

            col_widths = [(c + 2) / total_chars for c in col_chars]
            x_edges = [0.0]
            for w in col_widths:
                x_edges.append(x_edges[-1] + w)

            n_left_cols = 2 if has_group else 1

            y_top = n_rows + 1.25
            ax.set_xlim(0.0, 1.0)
            ax.set_ylim(0.0, y_top + (0.85 if opts.title else 0.25))

            if opts.title:
                ax.text(
                    0.5,
                    y_top + 0.45,
                    opts.title,
                    ha="center",
                    va="center",
                    fontsize=style.theme.font_size * 1.12,
                    fontweight="bold",
                )

            ax.plot([0.0, 1.0], [y_top, y_top], color="#111111", linewidth=1.4)
            y_mid = n_rows + 0.35
            ax.plot([0.0, 1.0], [y_mid, y_mid], color="#111111", linewidth=0.8)

            y_hdr = 0.5 * (y_top + y_mid)
            for j, hdr in enumerate(headers):
                is_left = j < n_left_cols
                x_pos = x_edges[j] + 0.01 if is_left else x_edges[j + 1] - 0.01
                ax.text(
                    x_pos,
                    y_hdr,
                    hdr,
                    ha="left" if is_left else "right",
                    va="center",
                    fontweight="bold",
                    fontsize=style.theme.font_size * 0.96,
                )

            for r_idx, (is_group_sep, cells) in enumerate(grid_rows):
                y_row = n_rows - r_idx - 0.15
                if is_group_sep:
                    y_sep = y_row + 0.5
                    ax.plot([0.0, 1.0], [y_sep, y_sep], color="#BBBBBB", linewidth=0.55)
                for j, cell in enumerate(cells):
                    is_left = j < n_left_cols
                    x_pos = x_edges[j] + 0.01 if is_left else x_edges[j + 1] - 0.01
                    color = (
                        "#B00020"
                        if cell.kind == "fail"
                        else ("#777777" if cell.kind == "missing" else "#111111")
                    )
                    ax.text(
                        x_pos,
                        y_row,
                        cell.text,
                        ha="left" if is_left else "right",
                        va="center",
                        fontweight="bold" if cell.is_best else "normal",
                        color=color,
                        fontsize=style.theme.font_size * 0.92,
                    )

            ax.plot([0.0, 1.0], [0.25, 0.25], color="#111111", linewidth=1.4)
            fig.tight_layout()
            return atomic_save_figure(fig, out_path, style.theme.dpi)

    def _build_markdown(
        self,
        headers: list[str],
        grid_rows: list[tuple[bool, list[_Cell]]],
        title: str,
    ) -> str:
        str_rows: list[list[str]] = []
        for _, cells in grid_rows:
            str_rows.append(
                [f"**{c.text}**" if c.is_best else c.text for c in cells]
            )
        widths = [len(h) for h in headers]
        for r in str_rows:
            for j, val in enumerate(r):
                widths[j] = max(widths[j], len(val))

        lines: list[str] = []
        if title:
            lines.append(f"### {title}")
            lines.append("")
        lines.append(
            "| " + " | ".join(h.ljust(widths[j]) for j, h in enumerate(headers)) + " |"
        )
        lines.append(
            "| " + " | ".join("-" * widths[j] for j in range(len(headers))) + " |"
        )
        for r in str_rows:
            lines.append(
                "| "
                + " | ".join(r[j].ljust(widths[j]) for j in range(len(headers)))
                + " |"
            )
        lines.append("")
        return "\n".join(lines)
