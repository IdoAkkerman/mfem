
"""Publication booktabs TableHandler emitting PNG and optional companion Markdown."""

from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path
import sys
import textwrap
from typing import Any

import matplotlib

matplotlib.use("Agg")

from matplotlib.patches import Rectangle  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from .core import (
    LabelResolver,
    PlotDefaults,
    PlotHandler,
    PlotSpec,
    ValidationError,
    fmt_clean_scalar,
    resolve_output_path,
    save_png,
    validate_columns,
    validate_no_duplicates,
)
from .line_handler import _is_falsy_converged, _ordered_unique


VALID_VALUE_FMTS = frozenset(
    {
        "auto",
        "int",
        "time",
        "speedup",
        "float",
        "iters_and_time",
        "time_and_speedup",
    }
)
VALID_HIGHLIGHT_BEST = frozenset({"min", "max", "none", None})


@dataclass
class _TableCell:
    kind: str  # "ok" | "missing" | "fail" | "nc"
    text: str
    num_val: float | None = None
    is_best: bool = False


def _fmt_int(val: float) -> str:
    iv = int(round(val))
    return f"{iv:,}" if abs(iv) >= 10000 else str(iv)


def _fmt_time(val: float) -> str:
    if abs(val) < 0.01 and val != 0.0:
        return f"{val:.4f}s"
    if abs(val) < 10.0:
        return f"{val:.3f}s"
    return f"{val:.1f}s"


def _fmt_speedup(val: float) -> str:
    return f"{val:.2f}x"


def _fmt_float(val: float) -> str:
    return f"{val:.3g}"


def _format_cell_value(
    val: float, sec_val: float | None, value_fmt: str, auto_is_int: bool
) -> str:
    if value_fmt == "int":
        return _fmt_int(val)
    if value_fmt == "time":
        return _fmt_time(val)
    if value_fmt == "speedup":
        return _fmt_speedup(val)
    if value_fmt == "float":
        return _fmt_float(val)
    if value_fmt == "iters_and_time":
        base = _fmt_int(val)
        return f"{base} ({_fmt_time(sec_val)})" if sec_val is not None else base
    if value_fmt == "time_and_speedup":
        base = _fmt_time(val)
        return f"{base} ({_fmt_speedup(sec_val)})" if sec_val is not None else base
    return _fmt_int(val) if auto_is_int else _fmt_float(val)


def _escape_md(text: str) -> str:
    return text.replace("|", "\\|").replace("\n", " ")


class TableHandler(PlotHandler):
    kind = "table"
    required_columns = frozenset({"row_key", "col_key", "val"})
    optional_columns = frozenset({"row_group", "secondary_val", "status", "converged"})
    allowed_options = frozenset(
        {
            "title",
            "row_header",
            "row_group_header",
            "col_header_prefix",
            "value_fmt",
            "highlight_best",
            "missing",
            "row_order",
            "row_group_order",
            "col_order",
            "write_markdown",
            "allow_duplicates",
            "dpi",
        }
    )

    def validate(self, df: pd.DataFrame, spec: PlotSpec) -> pd.DataFrame:
        warnings = validate_columns(
            df, self.required_columns, self.optional_columns, spec.name
        )
        for w in warnings:
            print(w, file=sys.stderr)

        value_fmt = spec.options.get("value_fmt", "auto")
        if value_fmt not in VALID_VALUE_FMTS:
            raise ValidationError(
                f"Plot '{spec.name}': value_fmt must be one of {sorted(VALID_VALUE_FMTS)} "
                f"(got {value_fmt!r})."
            )

        highlight_best = spec.options.get("highlight_best", None)
        if highlight_best not in VALID_HIGHLIGHT_BEST:
            raise ValidationError(
                f"Plot '{spec.name}': highlight_best must be 'min', 'max', 'none', or omitted "
                f"(got {highlight_best!r})."
            )

        if not bool(spec.options.get("allow_duplicates", False)):
            validate_no_duplicates(
                df, ["row_group", "row_key", "col_key"], "val", spec.name
            )

        return df.copy()

    def _build_grid(
        self, df: pd.DataFrame, spec: PlotSpec, labels: LabelResolver
    ) -> tuple[
        bool,
        list[str],
        list[tuple[str, str, list[_TableCell]]],
    ]:
        opts = spec.options
        value_fmt = str(opts.get("value_fmt", "auto"))
        highlight_best = opts.get("highlight_best", None)
        if highlight_best == "none":
            highlight_best = None
        missing_text = str(opts.get("missing", "—"))
        col_prefix = str(opts.get("col_header_prefix", ""))

        has_group = "row_group" in df.columns
        groups = (
            _ordered_unique(
                [None if pd.isna(v) else v for v in df["row_group"].tolist()],
                opts.get("row_group_order"),
            )
            if has_group
            else [None]
        )
        cols = _ordered_unique(df["col_key"].tolist(), opts.get("col_order"))
        col_keys = [fmt_clean_scalar(c) for c in cols]
        col_headers = [f"{col_prefix}{labels.x_label(c)}" for c in cols]

        # Determine whether "auto" values are all integer-like
        ok_nums: list[float] = []
        for _, row in df.iterrows():
            st = row["status"] if "status" in row.index else "ok"
            if st is not None and pd.notna(st) and str(st).strip().lower() != "ok":
                continue
            v = row["val"]
            if v is not None and pd.notna(v):
                try:
                    fv = float(v)
                    if math.isfinite(fv):
                        ok_nums.append(fv)
                except (TypeError, ValueError):
                    pass
        auto_is_int = bool(ok_nums) and all(float(v).is_integer() for v in ok_nums)

        # Index rows by (gkey, rkey, ckey)
        row_lookup: dict[tuple[str, str, str], pd.Series] = {}
        rows_by_group: dict[str, list[Any]] = {}
        for _, row in df.iterrows():
            if not has_group:
                gk = "__none__"
            elif pd.isna(row["row_group"]):
                gk = "__null__"
            else:
                gk = fmt_clean_scalar(row["row_group"])
            rk = fmt_clean_scalar(row["row_key"])
            ck = fmt_clean_scalar(row["col_key"])
            row_lookup[(gk, rk, ck)] = row
            rows_by_group.setdefault(gk, []).append(row["row_key"])

        built_rows: list[tuple[str, str, list[_TableCell]]] = []

        for gval in groups:
            if not has_group:
                gk = "__none__"
                g_disp = ""
            elif gval is None or pd.isna(gval):
                gk = "__null__"
                g_disp = ""
            else:
                gk = fmt_clean_scalar(gval)
                g_disp = labels.facet_label(gval)

            raw_rkeys = _ordered_unique(
                rows_by_group.get(gk, []), opts.get("row_order")
            )

            group_row_cells: list[tuple[str, list[_TableCell]]] = []
            for rval in raw_rkeys:
                rk = fmt_clean_scalar(rval)
                r_disp = labels.series_label(rval)
                cells: list[_TableCell] = []
                for ck in col_keys:
                    rec = row_lookup.get((gk, rk, ck))
                    if rec is None:
                        cells.append(_TableCell(kind="missing", text=missing_text))
                        continue

                    status_val = rec["status"] if "status" in rec.index else "ok"
                    is_failed = (
                        status_val is not None
                        and pd.notna(status_val)
                        and str(status_val).strip().lower() != "ok"
                    )
                    if is_failed:
                        st_txt = str(status_val).strip().upper()
                        cells.append(_TableCell(kind="fail", text=st_txt))
                        continue

                    conv_val = rec["converged"] if "converged" in rec.index else None
                    is_nc = (
                        conv_val is not None
                        and pd.notna(conv_val)
                        and _is_falsy_converged(conv_val)
                    )

                    raw_v = rec["val"]
                    num_v: float | None = None
                    if raw_v is not None and pd.notna(raw_v):
                        try:
                            fv = float(raw_v)
                            if math.isfinite(fv):
                                num_v = fv
                        except (TypeError, ValueError):
                            num_v = None

                    sec_v: float | None = None
                    if "secondary_val" in rec.index and pd.notna(rec["secondary_val"]):
                        try:
                            sv = float(rec["secondary_val"])
                            if math.isfinite(sv):
                                sec_v = sv
                        except (TypeError, ValueError):
                            sec_v = None

                    if is_nc:
                        if (
                            num_v is None
                            or value_fmt in {"int", "iters_and_time"}
                            or (value_fmt == "auto" and auto_is_int)
                        ):
                            cells.append(_TableCell(kind="nc", text="NC"))
                        else:
                            base = _format_cell_value(
                                num_v, sec_v, value_fmt, auto_is_int
                            )
                            cells.append(_TableCell(kind="nc", text=f"{base} (NC)"))
                        continue

                    if num_v is None:
                        txt = (
                            missing_text
                            if (raw_v is None or pd.isna(raw_v))
                            else str(raw_v)
                        )
                        cells.append(_TableCell(kind="missing", text=txt))
                        continue

                    txt = _format_cell_value(num_v, sec_v, value_fmt, auto_is_int)
                    cells.append(_TableCell(kind="ok", text=txt, num_val=num_v))

                group_row_cells.append((r_disp, cells))

            # Highlight best per (row_group, col_key) block
            if highlight_best in {"min", "max"}:
                for c_idx in range(len(col_keys)):
                    valid_vals = [
                        c_list[c_idx].num_val
                        for _, c_list in group_row_cells
                        if c_list[c_idx].kind == "ok"
                        and c_list[c_idx].num_val is not None
                    ]
                    if len(valid_vals) >= 2:
                        best = (
                            min(valid_vals)
                            if highlight_best == "min"
                            else max(valid_vals)
                        )
                        for _, c_list in group_row_cells:
                            cell = c_list[c_idx]
                            if (
                                cell.kind == "ok"
                                and cell.num_val is not None
                                and math.isclose(
                                    cell.num_val, best, rel_tol=1e-9, abs_tol=1e-12
                                )
                            ):
                                cell.is_best = True

            for r_disp, cells in group_row_cells:
                built_rows.append((g_disp, r_disp, cells))

        return has_group, col_headers, built_rows

    def _render_png(
        self,
        has_group: bool,
        col_headers: list[str],
        rows: list[tuple[str, str, list[_TableCell]]],
        spec: PlotSpec,
        out_path: Path,
        dpi: int,
    ) -> Path:
        opts = spec.options
        title = str(opts.get("title", "")).strip()
        row_header = str(opts.get("row_header", "Method"))
        group_header = str(opts.get("row_group_header", "Group"))

        headers = (
            [group_header, row_header] if has_group else [row_header]
        ) + col_headers
        n_lead = 2 if has_group else 1

        char_lens = [max(4, len(h)) for h in headers]
        for g_disp, r_disp, cells in rows:
            lead = [g_disp, r_disp] if has_group else [r_disp]
            for i, txt in enumerate(lead):
                char_lens[i] = max(char_lens[i], len(txt))
            for j, cell in enumerate(cells):
                char_lens[n_lead + j] = max(char_lens[n_lead + j], len(cell.text))

        col_widths_in = [max(0.72, cl * 0.088 + 0.28) for cl in char_lens]
        total_w = max(5.2, sum(col_widths_in) + 0.4)

        wrapped_title_lines = (
            textwrap.wrap(title, width=max(40, int(total_w * 11))) if title else []
        )
        row_h = 0.31
        header_h = 0.38
        title_h = 0.26 * len(wrapped_title_lines) + (
            0.14 if wrapped_title_lines else 0.0
        )
        pad_top = 0.16
        pad_bot = 0.18
        total_h = pad_top + title_h + header_h + len(rows) * row_h + pad_bot

        # Reset rcParams so a prior dark-theme graph cannot bleed into booktabs tables
        plt.rcdefaults()
        fig, ax = plt.subplots(figsize=(total_w, total_h))
        fig.patch.set_facecolor("white")
        ax.set_facecolor("white")
        ax.set_xlim(0.0, total_w)
        ax.set_ylim(0.0, total_h)
        ax.axis("off")

        x_left = 0.2
        col_edges = [x_left]
        scale = (total_w - 0.4) / sum(col_widths_in)
        for w in col_widths_in:
            col_edges.append(col_edges[-1] + w * scale)
        x_right = col_edges[-1]

        y_cursor = total_h - pad_top
        if wrapped_title_lines:
            ax.text(
                x_left,
                y_cursor - 0.02,
                "\n".join(wrapped_title_lines),
                ha="left",
                va="top",
                fontsize=10.5,
                fontfamily="sans-serif",
                fontweight="bold",
                color="#111111",
            )
            y_cursor -= title_h

        # Header band + thick top rule + medium mid rule
        y_hdr_top = y_cursor
        y_hdr_bot = y_hdr_top - header_h
        ax.add_patch(
            Rectangle(
                (x_left, y_hdr_bot),
                x_right - x_left,
                header_h,
                facecolor="#F4F6F9",
                edgecolor="none",
                zorder=1,
            )
        )
        ax.plot(
            [x_left, x_right],
            [y_hdr_top, y_hdr_top],
            color="#1A1A1A",
            linewidth=1.4,
            zorder=4,
        )
        ax.plot(
            [x_left, x_right],
            [y_hdr_bot, y_hdr_bot],
            color="#333333",
            linewidth=0.9,
            zorder=4,
        )

        y_hdr_mid = 0.5 * (y_hdr_top + y_hdr_bot)
        for c_i, hdr in enumerate(headers):
            is_lead = c_i < n_lead
            xpos = col_edges[c_i] + 0.08 if is_lead else col_edges[c_i + 1] - 0.08
            ax.text(
                xpos,
                y_hdr_mid,
                hdr,
                ha="left" if is_lead else "right",
                va="center",
                fontsize=8.8,
                fontfamily="sans-serif",
                fontweight="bold",
                color="#1A1A1A",
                zorder=5,
            )

        distinct_groups: list[str] = []
        for g_disp, _, _ in rows:
            if not distinct_groups or distinct_groups[-1] != g_disp:
                distinct_groups.append(g_disp)
        multi_group = has_group and len(distinct_groups) > 1

        group_idx = -1
        prev_group: str | None = None
        y_row_top = y_hdr_bot

        for r_i, (g_disp, r_disp, cells) in enumerate(rows):
            is_new_group = (r_i == 0) or (g_disp != prev_group)
            if is_new_group:
                group_idx += 1
                if r_i > 0 and has_group:
                    ax.plot(
                        [x_left, x_right],
                        [y_row_top, y_row_top],
                        color="#D0D5DD",
                        linewidth=0.5,
                        zorder=4,
                    )

            y_row_bot = y_row_top - row_h
            y_row_mid = 0.5 * (y_row_top + y_row_bot)

            tint = False
            if multi_group:
                tint = (group_idx % 2) == 1
            elif len(rows) >= 4:
                tint = (r_i % 2) == 1
            if tint:
                ax.add_patch(
                    Rectangle(
                        (x_left, y_row_bot),
                        x_right - x_left,
                        row_h,
                        facecolor="#F9FAFB",
                        edgecolor="none",
                        zorder=1,
                    )
                )

            if has_group:
                if is_new_group:
                    ax.text(
                        col_edges[0] + 0.08,
                        y_row_mid,
                        g_disp,
                        ha="left",
                        va="center",
                        fontsize=8.5,
                        fontfamily="sans-serif",
                        fontweight="bold",
                        color="#222222",
                        zorder=5,
                    )
                ax.text(
                    col_edges[1] + 0.08,
                    y_row_mid,
                    r_disp,
                    ha="left",
                    va="center",
                    fontsize=8.5,
                    fontfamily="sans-serif",
                    color="#222222",
                    zorder=5,
                )
            else:
                ax.text(
                    col_edges[0] + 0.08,
                    y_row_mid,
                    r_disp,
                    ha="left",
                    va="center",
                    fontsize=8.5,
                    fontfamily="sans-serif",
                    color="#222222",
                    zorder=5,
                )

            for j, cell in enumerate(cells):
                xpos = col_edges[n_lead + j + 1] - 0.08
                if cell.kind == "missing":
                    color = "#999999"
                    ff = "sans-serif"
                    fw = "normal"
                    fs = 8.4
                elif cell.kind in {"fail", "nc"}:
                    color = "#B03030"
                    ff = "monospace"
                    fw = "bold"
                    fs = 8.0
                elif cell.is_best:
                    color = "#111111"
                    ff = "sans-serif"
                    fw = "bold"
                    fs = 8.5
                else:
                    color = "#222222"
                    ff = "sans-serif"
                    fw = "normal"
                    fs = 8.5

                ax.text(
                    xpos,
                    y_row_mid,
                    cell.text,
                    ha="right",
                    va="center",
                    fontsize=fs,
                    fontfamily=ff,
                    fontweight=fw,
                    color=color,
                    zorder=5,
                )

            prev_group = g_disp
            y_row_top = y_row_bot

        ax.plot(
            [x_left, x_right],
            [y_row_top, y_row_top],
            color="#1A1A1A",
            linewidth=1.4,
            zorder=4,
        )

        return save_png(fig, out_path, dpi=dpi)

    def _write_markdown(
        self,
        has_group: bool,
        col_headers: list[str],
        rows: list[tuple[str, str, list[_TableCell]]],
        spec: PlotSpec,
        md_path: Path,
    ) -> Path:
        opts = spec.options
        title = str(opts.get("title", "")).strip()
        row_header = str(opts.get("row_header", "Method"))
        group_header = str(opts.get("row_group_header", "Group"))

        headers = (
            [group_header, row_header] if has_group else [row_header]
        ) + col_headers
        n_lead = 2 if has_group else 1

        md_rows: list[list[str]] = []
        for g_disp, r_disp, cells in rows:
            lead = (
                [_escape_md(g_disp), _escape_md(r_disp)]
                if has_group
                else [_escape_md(r_disp)]
            )
            data_cells: list[str] = []
            for cell in cells:
                escaped = _escape_md(cell.text)
                if cell.is_best:
                    escaped = f"**{escaped}**"
                data_cells.append(escaped)
            md_rows.append(lead + data_cells)

        widths = [len(_escape_md(h)) for h in headers]
        for r in md_rows:
            for i, c in enumerate(r):
                if len(c) > widths[i]:
                    widths[i] = len(c)

        lines: list[str] = []
        if title:
            lines.append(f"### {title}")
            lines.append("")

        hdr_line = (
            "| "
            + " | ".join(_escape_md(h).ljust(widths[i]) for i, h in enumerate(headers))
            + " |"
        )
        sep_parts = [
            (":" + "-" * max(2, widths[i] - 1))
            if i < n_lead
            else ("-" * max(2, widths[i] - 1) + ":")
            for i in range(len(headers))
        ]
        sep_line = "| " + " | ".join(sep_parts) + " |"
        lines.extend([hdr_line, sep_line])

        for r in md_rows:
            row_parts = [
                r[i].ljust(widths[i]) if i < n_lead else r[i].rjust(widths[i])
                for i in range(len(headers))
            ]
            lines.append("| " + " | ".join(row_parts) + " |")

        md_path.parent.mkdir(parents=True, exist_ok=True)
        md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return md_path

    def render(
        self,
        df: pd.DataFrame,
        spec: PlotSpec,
        defaults: PlotDefaults,
        labels: LabelResolver,
        out_base_dir: Path,
    ) -> list[Path]:
        has_group, col_headers, rows = self._build_grid(df, spec, labels)
        dpi = int(spec.options.get("dpi", defaults.dpi))
        png_path = resolve_output_path(out_base_dir, spec.subdir, spec.name, ".png")
        written: list[Path] = [
            self._render_png(has_group, col_headers, rows, spec, png_path, dpi)
        ]
        if bool(spec.options.get("write_markdown", True)):
            md_path = resolve_output_path(out_base_dir, spec.subdir, spec.name, ".md")
            written.append(
                self._write_markdown(has_group, col_headers, rows, spec, md_path)
            )
        return written
