"""Backend-agnostic style, palette, label, and global alias resolution.

Merges global ``style.*.toml`` rules with optional per-plot overrides from
``plots.<name>.toml`` and produces pure, immutable style objects consumed by
any ``ChartRenderer`` backend.

Precedence (highest to lowest):
  1. Per-plot explicit override (``PlotDefinition``)
  2. Active style file (``style.<name>.toml`` or implicit ``style.global.toml``)
  3. Built-in palette / marker / theme fallback
"""

from __future__ import annotations

import dataclasses
from typing import Any, Mapping

from .schemas.plots_schema import ChartOptions, PlotDefinition
from .schemas.style_schema import (
    MARKERS,
    NAMED_COLORS,
    PALETTES,
    LabelsConfig,
    SeriesStyleConfig,
    StageStyleConfig,
    StyleConfig,
)

# Cycle of non-empty markers used when no explicit marker is specified.
_DEFAULT_MARKER_CYCLE: tuple[str, ...] = tuple(m for m in MARKERS if m != "none")
_DEFAULT_LINESTYLE_CYCLE: tuple[str, ...] = ("-", "--", "-.", ":")


@dataclasses.dataclass(frozen=True)
class ResolvedTheme:
    """Effective theme settings for a single chart render."""

    preset: str
    font_family: str
    font_size: float
    dpi: int
    palette: str
    grid: str
    legend_loc: str
    figsize: tuple[float, float]
    line_width: float
    marker_size: float
    despine: bool


@dataclasses.dataclass(frozen=True)
class ResolvedSeriesStyle:
    """Fully concrete visual style for one data series."""

    key: str
    label: str
    color: str
    linestyle: str
    marker: str
    linewidth: float
    markersize: float
    alpha: float
    zorder: int


@dataclasses.dataclass(frozen=True)
class ResolvedStageStyle:
    """Fully concrete visual style for one stacked-bar stage."""

    key: str
    label: str
    color: str
    hatch: str | None


def format_scalar_key(value: Any) -> str:
    """Convert raw SQL scalars into canonical lookup keys (e.g. ``4.0`` -> ``'4'``)."""
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if value.is_integer():
            return str(int(value))
        return f"{value:g}"
    # Handle numpy scalars without importing numpy directly.
    if hasattr(value, "item") and callable(value.item):
        return format_scalar_key(value.item())
    return str(value)


def resolve_color(color_token: str) -> str:
    """Translate a named color token into its hex string, or return hex unchanged."""
    cleaned = color_token.strip()
    lower = cleaned.lower()
    if lower in NAMED_COLORS:
        return NAMED_COLORS[lower]
    return cleaned


class StyleResolver:
    """Pure, stateless resolver for themes, colors, labels, and argument aliases."""

    def __init__(
        self,
        style: StyleConfig,
        plot: PlotDefinition | None = None,
    ) -> None:
        self._style = style
        self._plot = plot

        opts: ChartOptions = plot.options if plot is not None else ChartOptions()
        base = style.theme
        self._theme = ResolvedTheme(
            preset=base.preset,
            font_family=base.font_family,
            font_size=base.font_size,
            dpi=opts.dpi if opts.dpi is not None else base.dpi,
            palette=opts.palette if opts.palette is not None else base.palette,
            grid=opts.grid if opts.grid is not None else base.grid,
            legend_loc=opts.legend_loc if opts.legend_loc is not None else base.legend_loc,
            figsize=opts.figsize if opts.figsize is not None else base.figsize,
            line_width=base.line_width,
            marker_size=base.marker_size,
            despine=base.despine,
        )

        self._plot_series: Mapping[str, SeriesStyleConfig] = (
            plot.series if plot is not None else {}
        )
        self._plot_stages: Mapping[str, StageStyleConfig] = (
            plot.stages if plot is not None else {}
        )
        self._plot_labels: LabelsConfig = (
            plot.labels if plot is not None else LabelsConfig()
        )
        self._plot_aliases: Mapping[str, str] = (
            plot.aliases if plot is not None else {}
        )

    @property
    def theme(self) -> ResolvedTheme:
        """Return the effective resolved theme for this plot."""
        return self._theme

    def palette_colors(self) -> tuple[str, ...]:
        """Return the active hex color cycle."""
        return PALETTES[self._theme.palette]

    def all_aliases(self) -> dict[str, str]:
        """Return merged argument/column aliases (per-plot overrides global)."""
        merged = dict(self._style.aliases)
        merged.update(self._plot_aliases)
        return merged

    def resolve_alias(self, name: str) -> str:
        """Resolve an argument/column name through ``[aliases]`` (or return ``name``)."""
        key = name.strip()
        if not key:
            return ""
        if key in self._plot_aliases:
            return self._plot_aliases[key]
        if key in self._style.aliases:
            return self._style.aliases[key]
        return key

    def resolve_axis_label(
        self,
        axis_role: str,
        explicit_label: str,
        column_sources: Mapping[str, str] | None = None,
    ) -> str:
        """Resolve an axis label with fallback to SQL source column ``[aliases]``.

        If ``explicit_label`` is non-empty, it always wins. Otherwise, if SQL
        projected ``<col> AS <axis_role>``, looks up ``<col>`` in ``[aliases]``.
        """
        if explicit_label and explicit_label.strip():
            return explicit_label
        if column_sources and axis_role in column_sources:
            src_col = column_sources[axis_role]
            return self.resolve_alias(src_col)
        return ""

    def resolve_label(self, scope: str, raw_value: Any) -> str:
        """Resolve a display label for a raw value in ``series``, ``x``, ``facet``, or ``stage``."""
        key = format_scalar_key(raw_value)
        if scope == "series":
            p_ser = self._plot_series.get(key)
            if p_ser is not None and p_ser.label:
                return p_ser.label
            if key in self._plot_labels.series:
                return self._plot_labels.series[key]
            g_ser = self._style.series.get(key)
            if g_ser is not None and g_ser.label:
                return g_ser.label
            if key in self._style.labels.series:
                return self._style.labels.series[key]
            return self.resolve_alias(key)

        if scope == "stage":
            p_stg = self._plot_stages.get(key)
            if p_stg is not None and p_stg.label:
                return p_stg.label
            if key in self._plot_labels.stage:
                return self._plot_labels.stage[key]
            g_stg = self._style.stages.get(key)
            if g_stg is not None and g_stg.label:
                return g_stg.label
            if key in self._style.labels.stage:
                return self._style.labels.stage[key]
            return self.resolve_alias(key)

        if scope == "x":
            if key in self._plot_labels.x:
                return self._plot_labels.x[key]
            if key in self._style.labels.x:
                return self._style.labels.x[key]
            return self.resolve_alias(key)

        if scope == "facet":
            if key in self._plot_labels.facet:
                return self._plot_labels.facet[key]
            if key in self._style.labels.facet:
                return self._style.labels.facet[key]
            return self.resolve_alias(key)

        raise ValueError(
            f"Unknown label scope {scope!r}; expected 'series', 'x', 'facet', or 'stage'."
        )

    def resolve_series(
        self,
        raw_key: Any,
        index: int = 0,
        *,
        cycle_linestyles: bool = False,
    ) -> ResolvedSeriesStyle:
        """Resolve complete visual style for series ``raw_key`` at ordinal ``index``."""
        key = format_scalar_key(raw_key)
        p_cfg = self._plot_series.get(key)
        g_cfg = self._style.series.get(key)

        def _pick(attr: str, fallback: Any) -> Any:
            if p_cfg is not None:
                pv = getattr(p_cfg, attr)
                if pv is not None:
                    return pv
            if g_cfg is not None:
                gv = getattr(g_cfg, attr)
                if gv is not None:
                    return gv
            return fallback

        colors = self.palette_colors()
        raw_color = _pick("color", colors[index % len(colors)])
        default_ls = (
            _DEFAULT_LINESTYLE_CYCLE[index % len(_DEFAULT_LINESTYLE_CYCLE)]
            if cycle_linestyles
            else "-"
        )
        default_marker = _DEFAULT_MARKER_CYCLE[index % len(_DEFAULT_MARKER_CYCLE)]

        return ResolvedSeriesStyle(
            key=key,
            label=self.resolve_label("series", key),
            color=resolve_color(raw_color),
            linestyle=_pick("linestyle", default_ls),
            marker=_pick("marker", default_marker),
            linewidth=float(_pick("linewidth", self._theme.line_width)),
            markersize=float(_pick("markersize", self._theme.marker_size)),
            alpha=float(_pick("alpha", 1.0)),
            zorder=int(_pick("zorder", 3)),
        )

    def resolve_stage(self, raw_key: Any, index: int = 0) -> ResolvedStageStyle:
        """Resolve complete visual style for stacked stage ``raw_key`` at ordinal ``index``."""
        key = format_scalar_key(raw_key)
        p_cfg = self._plot_stages.get(key)
        g_cfg = self._style.stages.get(key)

        def _pick(attr: str, fallback: Any) -> Any:
            if p_cfg is not None:
                pv = getattr(p_cfg, attr)
                if pv is not None:
                    return pv
            if g_cfg is not None:
                gv = getattr(g_cfg, attr)
                if gv is not None:
                    return gv
            return fallback

        colors = self.palette_colors()
        raw_color = _pick("color", colors[index % len(colors)])
        return ResolvedStageStyle(
            key=key,
            label=self.resolve_label("stage", key),
            color=resolve_color(raw_color),
            hatch=_pick("hatch", None),
        )

    def matplotlib_rc_params(self) -> dict[str, Any]:
        """Return a scoped Matplotlib ``rcParams`` dict for ``plt.rc_context(...)``."""
        t = self._theme
        is_dark = t.preset == "dark"
        fg = "#EAEAEA" if is_dark else "#1A1A1A"
        bg = "#121212" if is_dark else "#FFFFFF"
        grid_color = "#3A3A3A" if is_dark else "#D8D8D8"
        spine_color = "#666666" if is_dark else "#333333"

        rc: dict[str, Any] = {
            "font.family": t.font_family,
            "font.size": t.font_size,
            "axes.titlesize": t.font_size * 1.15,
            "axes.labelsize": t.font_size * 1.05,
            "xtick.labelsize": t.font_size * 0.92,
            "ytick.labelsize": t.font_size * 0.92,
            "legend.fontsize": t.font_size * 0.9,
            "figure.facecolor": bg,
            "axes.facecolor": bg,
            "savefig.facecolor": bg,
            "text.color": fg,
            "axes.labelcolor": fg,
            "axes.edgecolor": spine_color,
            "xtick.color": fg,
            "ytick.color": fg,
            "grid.color": grid_color,
            "grid.alpha": 0.6 if t.preset != "minimal" else 0.35,
            "grid.linewidth": 0.6,
            "axes.spines.top": not t.despine,
            "axes.spines.right": not t.despine,
            "axes.linewidth": 0.8 if t.preset != "minimal" else 0.6,
            "legend.frameon": t.preset in ("paper", "dark"),
            "legend.framealpha": 0.9,
            "savefig.dpi": t.dpi,
        }
        return rc
