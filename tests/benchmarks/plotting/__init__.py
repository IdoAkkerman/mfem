"""Declarative SQL plotting & booktabs table engine."""

from __future__ import annotations

from .core import (
    HANDLERS,
    MARKERS,
    NAMED_COLORS,
    PALETTES,
    VALID_GRIDS,
    VALID_LEGEND_LOCS,
    VALID_LINESTYLES,
    VALID_THEMES,
    LabelResolver,
    PlotDefaults,
    PlotHandler,
    PlotsConfig,
    PlotSpec,
    SeriesStyle,
    ValidationError,
    configure_matplotlib_theme,
    execute_plot_sql,
    fmt_clean_scalar,
    get_handler,
    load_plots_config,
    register_handler,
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


def register_builtin_handlers() -> None:
    """Register all built-in plot and table handlers (idempotent)."""
    from .bar_handler import BarHandler, StackedHandler
    from .line_handler import LineHandler
    from .table_handler import TableHandler

    for handler in (LineHandler(), BarHandler(), StackedHandler(), TableHandler()):
        if handler.kind not in HANDLERS:
            register_handler(handler)


__all__ = [
    "HANDLERS",
    "MARKERS",
    "NAMED_COLORS",
    "PALETTES",
    "VALID_GRIDS",
    "VALID_LEGEND_LOCS",
    "VALID_LINESTYLES",
    "VALID_THEMES",
    "LabelResolver",
    "PlotDefaults",
    "PlotHandler",
    "PlotsConfig",
    "PlotSpec",
    "SeriesStyle",
    "ValidationError",
    "configure_matplotlib_theme",
    "execute_plot_sql",
    "fmt_clean_scalar",
    "get_handler",
    "load_plots_config",
    "register_builtin_handlers",
    "register_handler",
    "resolve_color",
    "resolve_output_path",
    "resolve_palette",
    "resolve_series_style",
    "save_png",
    "validate_cardinality",
    "validate_columns",
    "validate_no_duplicates",
    "validate_positive_log",
]
