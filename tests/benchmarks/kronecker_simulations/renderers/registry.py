"""ChartPlugin base protocol, global plugin registry, and shared Matplotlib helpers.

Adding a new chart type requires creating one small module that:
  1. Subclasses ``ChartOptions`` using ``opt(...)`` fields.
  2. Subclasses ``ChartPlugin`` and decorates it with ``@register_chart("my_kind")``.
  3. Imports the module inside ``register_builtin_charts()``.

ConfigParser, DataQuery, and DocGenerator pick up the new chart type automatically.
"""

from __future__ import annotations

import abc
import dataclasses
import math
import os
from pathlib import Path
from typing import Any, Callable, Generic, Iterable, TypeVar

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.axes import Axes  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

from ..config_parser import opt
from ..data_query import ChartData, InputContract
from ..schemas.plots_schema import AxisLimit, ChartOptions
from ..schemas.style_schema import validate_color, validate_linestyle
from ..style_resolver import StyleResolver, format_scalar_key, resolve_color

OptsT = TypeVar("OptsT", bound=ChartOptions)


@dataclasses.dataclass(frozen=True)
class LineRule:
    """Reference horizontal or vertical guide line (``hlines`` / ``vlines``)."""

    val: float = opt(help="Coordinate value where the reference line is drawn.")
    label: str = opt("", help="Optional legend label for the reference line.")
    color: str = opt(
        "gray",
        validator=validate_color,
        help="Named color or hex code for the reference line.",
    )
    linestyle: str = opt(
        "--",
        aliases=("ls",),
        validator=validate_linestyle,
        help="Line style: '-', '--', '-.', or ':'.",
    )
    linewidth: float = opt(
        1.1,
        aliases=("lw",),
        min_val=0.2,
        max_val=6.0,
        help="Line width in points.",
    )


class ChartPlugin(abc.ABC, Generic[OptsT]):
    """Abstract interface every chart renderer plugin implements."""

    kind: str = ""
    description: str = ""
    options_cls: type[OptsT]
    contract: InputContract
    is_table: bool = False
    output_formats: tuple[str, ...] = ("png",)

    def positive_cols(self, opts: OptsT) -> tuple[str, ...]:
        """Return columns that must be strictly > 0 for the active options."""
        return ()

    def query_limits(self, opts: OptsT) -> dict[str, Any]:
        """Return optional DataQuery guard kwargs derived from ``opts``."""
        out: dict[str, Any] = {}
        for attr in ("allow_duplicates", "min_points", "max_series", "max_facets"):
            if hasattr(opts, attr):
                out[attr] = getattr(opts, attr)
        return out

    @abc.abstractmethod
    def render(
        self,
        data: ChartData,
        opts: OptsT,
        style: StyleResolver,
        out_path: Path,
    ) -> list[Path]:
        """Render ``data`` and write output artifact(s) atomically to disk."""


_REGISTRY: dict[str, ChartPlugin[Any]] = {}
_BUILTINS_REGISTERED = False


def register_chart(
    kind: str,
) -> Callable[[type[ChartPlugin[Any]]], type[ChartPlugin[Any]]]:
    """Class decorator registering a ``ChartPlugin`` subclass under ``kind``."""

    def _decorator(cls: type[ChartPlugin[Any]]) -> type[ChartPlugin[Any]]:
        if not kind or not isinstance(kind, str):
            raise ValueError("Chart kind must be a non-empty string.")
        instance = cls()
        instance.kind = kind
        _REGISTRY[kind] = instance
        return cls

    return _decorator


def register_builtin_charts() -> None:
    """Idempotently import and register all built-in chart plugins."""
    global _BUILTINS_REGISTERED
    if _BUILTINS_REGISTERED:
        return
    from . import bar, line, stacked, table  # noqa: F401

    _BUILTINS_REGISTERED = True


def get_chart_plugin(kind: str) -> ChartPlugin[Any]:
    """Look up a registered chart plugin by ``kind``."""
    register_builtin_charts()
    if kind not in _REGISTRY:
        known = ", ".join(sorted(_REGISTRY))
        raise KeyError(f"Unknown chart kind {kind!r}. Registered kinds: {known}.")
    return _REGISTRY[kind]


def list_chart_plugins() -> list[ChartPlugin[Any]]:
    """Return all registered chart plugins sorted by ``kind``."""
    register_builtin_charts()
    return [_REGISTRY[k] for k in sorted(_REGISTRY)]


def get_chart_schemas() -> dict[str, type[ChartOptions]]:
    """Return ``{kind: OptionsDataclass}`` for ``load_plots_config``."""
    register_builtin_charts()
    return {k: plugin.options_cls for k, plugin in _REGISTRY.items()}


def get_table_kinds() -> tuple[str, ...]:
    """Return registered kinds that write into ``tables_dir`` instead of ``out_dir``."""
    register_builtin_charts()
    return tuple(k for k, plugin in _REGISTRY.items() if plugin.is_table)


# ---------------------------------------------------------------------------
# Shared Matplotlib Layout & Atomic I/O Helpers
# ---------------------------------------------------------------------------


def atomic_save_figure(fig: Figure, out_path: Path, dpi: int) -> Path:
    """Save ``fig`` as a PNG atomically and always close the figure."""
    out_path = out_path.with_suffix(".png")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.parent / f".{out_path.stem}.{os.getpid()}.tmp.png"
    try:
        fig.savefig(tmp_path, dpi=dpi, bbox_inches="tight", format="png")
        os.replace(tmp_path, out_path)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise
    finally:
        plt.close(fig)
    return out_path


def atomic_write_text(text: str, out_path: Path) -> Path:
    """Write UTF-8 text atomically to ``out_path``."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.parent / f".{out_path.name}.{os.getpid()}.tmp"
    try:
        tmp_path.write_text(text, encoding="utf-8")
        os.replace(tmp_path, out_path)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise
    return out_path


def ordered_unique(
    values: Iterable[Any], explicit_order: Iterable[Any] = ()
) -> list[Any]:
    """Return unique values preserving ``explicit_order`` first, then first-seen order."""
    seen: list[Any] = []
    seen_keys: set[str] = set()
    by_key: dict[str, Any] = {}
    for v in values:
        k = format_scalar_key(v)
        if k not in seen_keys:
            seen_keys.add(k)
            seen.append(v)
            by_key[k] = v

    ordered: list[Any] = []
    used: set[str] = set()
    for item in explicit_order:
        k = format_scalar_key(item)
        if k in by_key and k not in used:
            ordered.append(by_key[k])
            used.add(k)
    for v in seen:
        k = format_scalar_key(v)
        if k not in used:
            ordered.append(v)
            used.add(k)
    return ordered


def compute_facet_grid(n_facets: int, facet_cols: int | None) -> tuple[int, int]:
    """Compute ``(nrows, ncols)`` for a facet panel grid."""
    if n_facets <= 1:
        return (1, 1)
    if facet_cols is not None and facet_cols >= 1:
        ncols = min(facet_cols, n_facets)
    else:
        ncols = min(n_facets, 3) if n_facets <= 6 else min(n_facets, 4)
    nrows = math.ceil(n_facets / ncols)
    return (nrows, ncols)


def compute_figure_size(
    base_figsize: tuple[float, float],
    nrows: int,
    ncols: int,
    explicit_figsize: tuple[float, float] | None,
) -> tuple[float, float]:
    """Scale default figure dimensions smoothly for multi-panel facet grids."""
    if explicit_figsize is not None:
        return explicit_figsize
    if nrows == 1 and ncols == 1:
        return base_figsize
    panel_w = max(3.6, base_figsize[0] * 0.68)
    panel_h = max(3.0, base_figsize[1] * 0.78)
    return (panel_w * ncols, panel_h * nrows)


def apply_grid(ax: Axes, grid_mode: str) -> None:
    """Apply major/both/none grid styling to an Axes."""
    if grid_mode == "none":
        ax.grid(False)
    elif grid_mode == "major":
        ax.grid(True, which="major")
        ax.grid(False, which="minor")
    else:  # "both"
        ax.grid(True, which="major")
        ax.grid(True, which="minor", alpha=0.28, linestyle=":")


def apply_axis_limits(
    ax: Axes,
    axis: str,
    lim: tuple[AxisLimit, AxisLimit] | None,
) -> None:
    """Apply explicit ``(lo, hi)`` limits where either bound may be ``'auto'``."""
    if lim is None:
        return
    lo, hi = lim
    cur_lo, cur_hi = ax.get_xlim() if axis == "x" else ax.get_ylim()
    new_lo = cur_lo if lo == "auto" else float(lo)
    new_hi = cur_hi if hi == "auto" else float(hi)
    if axis == "x":
        ax.set_xlim(new_lo, new_hi)
    else:
        ax.set_ylim(new_lo, new_hi)


def apply_reference_lines(
    ax: Axes,
    hlines: Iterable[LineRule],
    vlines: Iterable[LineRule],
) -> None:
    """Draw horizontal and vertical guide lines on ``ax``."""
    for rule in hlines:
        ax.axhline(
            y=rule.val,
            color=resolve_color(rule.color),
            linestyle=rule.linestyle,
            linewidth=rule.linewidth,
            label=rule.label or None,
            zorder=1,
        )
    for rule in vlines:
        ax.axvline(
            x=rule.val,
            color=resolve_color(rule.color),
            linestyle=rule.linestyle,
            linewidth=rule.linewidth,
            label=rule.label or None,
            zorder=1,
        )


def format_facet_title(template: str, raw_val: Any, style: StyleResolver) -> str:
    """Format a facet subplot header using ``facet_title_template`` and label resolution."""
    resolved = style.resolve_label("facet", raw_val)
    raw_str = format_scalar_key(raw_val)
    try:
        return template.format(value=resolved, raw=raw_str)
    except (KeyError, ValueError):
        return resolved


def collect_unique_legend(axes: Iterable[Axes]) -> tuple[list[Any], list[str]]:
    """Collect deduplicated ``(handles, labels)`` across all panels in order."""
    handles: list[Any] = []
    labels: list[str] = []
    seen: set[str] = set()
    for ax in axes:
        h_list, l_list = ax.get_legend_handles_labels()
        for h, lbl in zip(h_list, l_list):
            if lbl and not lbl.startswith("_") and lbl not in seen:
                seen.add(lbl)
                handles.append(h)
                labels.append(lbl)
    return handles, labels


def apply_legend(
    fig: Figure,
    axes: list[Axes],
    legend_loc: str,
    title: str | None = None,
) -> None:
    """Place either a per-panel legend or a figure-level outside legend."""
    if legend_loc == "none":
        return
    handles, labels = collect_unique_legend(axes)
    if not handles:
        return

    if len(axes) == 1 and legend_loc != "outside":
        axes[0].legend(handles, labels, loc=legend_loc, title=title)
    elif legend_loc == "outside" or len(axes) > 1:
        ncols = min(len(labels), 4)
        fig.legend(
            handles,
            labels,
            loc="lower center",
            bbox_to_anchor=(0.5, -0.02),
            ncol=ncols,
            title=title,
            frameon=True,
        )
    else:
        axes[0].legend(handles, labels, loc=legend_loc, title=title)


def is_ok_status(val: Any) -> bool:
    """Return True when a status cell represents a successful run."""
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return True
    return str(val).strip().lower() == "ok"


def is_converged_flag(val: Any) -> bool:
    """Return True unless an explicit converged flag is 0 / False."""
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return True
    if isinstance(val, bool):
        return val
    if isinstance(val, (int, float)):
        return val != 0
    return str(val).strip().lower() not in ("0", "false", "no")


def format_numeric_value(val: float, fmt: str = "auto") -> str:
    """Format scalar values consistently for bar annotations and table cells."""
    if fmt == "int":
        return f"{int(round(val)):,}"
    if fmt == "sci":
        return f"{val:.2e}"
    if fmt == "time":
        if val == 0.0:
            return "0s"
        if abs(val) < 1e-3:
            return f"{val * 1e6:.0f}us"
        if abs(val) < 1.0:
            return f"{val * 1e3:.1f}ms"
        if abs(val) < 10.0:
            return f"{val:.2f}s"
        return f"{val:.1f}s"
    if fmt == "float":
        return f"{val:.3g}"
    if abs(val - round(val)) < 1e-9 and abs(val) < 1e9:
        return f"{int(round(val)):,}"
    if abs(val) > 0 and (abs(val) < 1e-3 or abs(val) >= 1e5):
        return f"{val:.2e}"
    return f"{val:.3g}"
