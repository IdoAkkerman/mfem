"""Pluggable chart renderers (Matplotlib backend + atomic disk I/O)."""

from __future__ import annotations

from .registry import (
    ChartPlugin,
    LineRule,
    get_chart_plugin,
    get_chart_schemas,
    get_table_kinds,
    list_chart_plugins,
    register_builtin_charts,
    register_chart,
)

__all__ = [
    "ChartPlugin",
    "LineRule",
    "get_chart_plugin",
    "get_chart_schemas",
    "get_table_kinds",
    "list_chart_plugins",
    "register_builtin_charts",
    "register_chart",
]
