"""Schema for ``configs/style.global.toml`` and ``configs/style.<name>.toml``.

Defines:
  - Theme presets, named colors, palettes, markers, and linestyles (single source
    of truth shared by validation, StyleResolver, and DocGenerator).
  - Global argument/column display aliases (``[aliases]``).
  - Global per-series styling (``[series.<key>]``), stage styling
    (``[stages.<key>]``), and category labels (``[labels.*]``).
"""

from __future__ import annotations

import dataclasses
import re
from pathlib import Path
from typing import Literal

from ..config_parser import ConfigError, load_toml_file, opt, parse_dataclass

_HEX_COLOR_RE = re.compile(r"^#(?:[0-9A-Fa-f]{3}|[0-9A-Fa-f]{6}|[0-9A-Fa-f]{8})$")

NAMED_COLORS: dict[str, str] = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
    "black": "#000000",
    "charcoal": "#333333",
    "gray": "#7F7F7F",
    "lightgray": "#CCCCCC",
    "red": "#D62728",
    "teal": "#17BECF",
    "navy": "#1F3A93",
}

PALETTES: dict[str, tuple[str, ...]] = {
    "okabe_ito": (
        "#0072B2",
        "#D55E00",
        "#009E73",
        "#CC79A7",
        "#E69F00",
        "#56B4E9",
        "#000000",
        "#F0E442",
    ),
    "tableau10": (
        "#4E79A7",
        "#F28E2B",
        "#E15759",
        "#76B7B2",
        "#59A14F",
        "#EDC948",
        "#B07AA1",
        "#FF9DA7",
        "#9C755F",
        "#BAB0AC",
    ),
    "colorblind": (
        "#0173B2",
        "#DE8F05",
        "#029E73",
        "#D55E00",
        "#CC78BC",
        "#CA9161",
        "#FBAFE4",
        "#949494",
    ),
    "grayscale": (
        "#111111",
        "#444444",
        "#777777",
        "#AAAAAA",
        "#D0D0D0",
    ),
}

LINESTYLES: dict[str, str] = {
    "-": "Solid line",
    "--": "Dashed line",
    "-.": "Dash-dot line",
    ":": "Dotted line",
    "none": "No connecting line (markers only)",
}

MARKERS: tuple[str, ...] = (
    "o",
    "s",
    "^",
    "D",
    "v",
    "P",
    "X",
    "*",
    "p",
    "h",
    "+",
    "x",
    "none",
)

THEME_PRESETS = ("paper", "clean", "minimal", "dark")
GRID_MODES = ("major", "both", "none")
LEGEND_LOCATIONS = (
    "best",
    "upper right",
    "upper left",
    "lower left",
    "lower right",
    "right",
    "center left",
    "center right",
    "lower center",
    "upper center",
    "center",
    "outside",
    "none",
)

ThemePreset = Literal["paper", "clean", "minimal", "dark"]
GridMode = Literal["major", "both", "none"]
LegendLoc = Literal[
    "best",
    "upper right",
    "upper left",
    "lower left",
    "lower right",
    "right",
    "center left",
    "center right",
    "lower center",
    "upper center",
    "center",
    "outside",
    "none",
]


def validate_color(value: str) -> str:
    """Accept a named color from NAMED_COLORS or a #RGB/#RRGGBB/#RRGGBBAA hex code."""
    key = value.strip()
    if key.lower() in NAMED_COLORS:
        return key.lower()
    if _HEX_COLOR_RE.match(key):
        return key
    names = ", ".join(sorted(NAMED_COLORS))
    raise ValueError(
        f"Invalid color {value!r}: use a hex string (#RRGGBB) or named color ({names})."
    )


def validate_palette(value: str) -> str:
    """Accept a built-in palette name from PALETTES."""
    key = value.strip()
    if key in PALETTES:
        return key
    allowed = ", ".join(sorted(PALETTES))
    raise ValueError(f"Unknown palette {value!r}; expected one of: {allowed}.")


def validate_linestyle(value: str) -> str:
    """Accept a valid Matplotlib linestyle token."""
    key = value.strip()
    if key in LINESTYLES:
        return key
    allowed = ", ".join(repr(k) for k in LINESTYLES)
    raise ValueError(f"Invalid linestyle {value!r}; expected one of: {allowed}.")


def validate_marker(value: str) -> str:
    """Accept a valid Matplotlib marker token."""
    key = value.strip()
    if key in MARKERS:
        return key
    allowed = ", ".join(repr(m) for m in MARKERS)
    raise ValueError(f"Invalid marker {value!r}; expected one of: {allowed}.")


def _validate_non_empty_str_map(mapping: dict[str, str]) -> dict[str, str]:
    cleaned: dict[str, str] = {}
    for k, v in mapping.items():
        ks = k.strip()
        vs = v.strip()
        if not ks:
            raise ValueError("Alias/label key must not be empty.")
        if not vs:
            raise ValueError(f"Alias/label value for {k!r} must not be empty.")
        cleaned[ks] = vs
    return cleaned


@dataclasses.dataclass(frozen=True)
class ThemeConfig:
    """Global typography, figure, and palette defaults under ``[theme]``."""

    preset: ThemePreset = opt(
        "paper",
        help="Overall visual preset controlling background, spines, and typography.",
    )
    font_family: str = opt(
        "serif",
        required_non_empty=True,
        help="Matplotlib font family (e.g. 'serif', 'sans-serif', 'monospace').",
    )
    font_size: float = opt(
        10.0,
        min_val=5.0,
        max_val=36.0,
        help="Base font size in points.",
    )
    dpi: int = opt(
        300,
        min_val=72,
        max_val=1200,
        help="Output raster resolution in dots per inch.",
    )
    palette: str = opt(
        "okabe_ito",
        validator=validate_palette,
        help="Fallback color cycle for series without an explicit color.",
    )
    grid: GridMode = opt(
        "both",
        help="Default axis grid visibility ('major', 'both', or 'none').",
    )
    legend_loc: LegendLoc = opt(
        "best",
        help="Default legend placement.",
    )
    figsize: tuple[float, float] = opt(
        (6.4, 4.4),
        help="Default single-panel figure size [width, height] in inches.",
    )
    line_width: float = opt(
        1.8,
        min_val=0.2,
        max_val=10.0,
        help="Default curve line width in points.",
    )
    marker_size: float = opt(
        5.5,
        min_val=0.5,
        max_val=24.0,
        help="Default marker size in points.",
    )
    despine: bool = opt(
        True,
        help="Hide top and right plot spines for a cleaner publication look.",
    )


@dataclasses.dataclass(frozen=True)
class SeriesStyleConfig:
    """Per-series visual overrides under ``[series.<name>]``."""

    label: str | None = opt(
        None,
        required_non_empty=True,
        help="Human-readable legend label for this series.",
    )
    color: str | None = opt(
        None,
        validator=validate_color,
        help="Named color (e.g. 'blue') or hex code (e.g. '#0072B2').",
    )
    linestyle: str | None = opt(
        None,
        aliases=("ls",),
        validator=validate_linestyle,
        help="Line style: '-', '--', '-.', ':', or 'none'.",
    )
    marker: str | None = opt(
        None,
        validator=validate_marker,
        help="Point marker symbol (e.g. 'o', 's', '^', 'D', 'none').",
    )
    linewidth: float | None = opt(
        None,
        aliases=("lw",),
        min_val=0.1,
        max_val=12.0,
        help="Line width override in points.",
    )
    markersize: float | None = opt(
        None,
        aliases=("ms",),
        min_val=0.5,
        max_val=24.0,
        help="Marker size override in points.",
    )
    alpha: float | None = opt(
        None,
        min_val=0.05,
        max_val=1.0,
        help="Opacity between 0.05 and 1.0.",
    )
    zorder: int | None = opt(
        None,
        min_val=0,
        max_val=100,
        help="Drawing order (higher draws on top).",
    )


@dataclasses.dataclass(frozen=True)
class StageStyleConfig:
    """Per-stage styling for stacked timing/cost breakdowns under ``[stages.<name>]``."""

    label: str | None = opt(
        None,
        required_non_empty=True,
        help="Human-readable legend label for this timing stage.",
    )
    color: str | None = opt(
        None,
        validator=validate_color,
        help="Named color or hex code for this stage segment.",
    )
    hatch: str | None = opt(
        None,
        help="Optional Matplotlib hatch pattern (e.g. '///', '...', 'xxx').",
    )


@dataclasses.dataclass(frozen=True)
class LabelsConfig:
    """Category value display-name maps under ``[labels.*]``."""

    series: dict[str, str] = opt(
        default_factory=dict,
        validator=_validate_non_empty_str_map,
        help="Display labels for raw SQL 'series' values.",
    )
    x: dict[str, str] = opt(
        default_factory=dict,
        validator=_validate_non_empty_str_map,
        help="Display labels for categorical SQL 'x' values.",
    )
    facet: dict[str, str] = opt(
        default_factory=dict,
        validator=_validate_non_empty_str_map,
        help="Display labels for SQL 'facet' panel values.",
    )
    stage: dict[str, str] = opt(
        default_factory=dict,
        validator=_validate_non_empty_str_map,
        help="Display labels for stacked SQL 'stage' values.",
    )


@dataclasses.dataclass(frozen=True)
class StyleConfig:
    """Top-level schema for ``style.global.toml`` and ``style.<name>.toml``."""

    theme: ThemeConfig = opt(
        default_factory=ThemeConfig,
        help="Global typography, DPI, palette, and layout settings.",
    )
    aliases: dict[str, str] = opt(
        default_factory=dict,
        validator=_validate_non_empty_str_map,
        help=(
            "Global argument/column display aliases (e.g. p = 'Polynomial order ($p$)', "
            "num_free_dofs = 'Free DoFs ($N$)'). Used automatically on graph labels "
            "and listed in generated documentation."
        ),
    )
    series: dict[str, SeriesStyleConfig] = opt(
        default_factory=dict,
        help="Global per-series visual styles keyed by raw SQL 'series' value.",
    )
    stages: dict[str, StageStyleConfig] = opt(
        default_factory=dict,
        help="Global per-stage visual styles keyed by raw SQL 'stage' value.",
    )
    labels: LabelsConfig = opt(
        default_factory=LabelsConfig,
        help="Global category label maps for series, x, facet, and stage values.",
    )


def _validate_figsize_positive(cfg: StyleConfig, source: str) -> None:
    w, h = cfg.theme.figsize
    if w <= 0 or h <= 0:
        raise ConfigError(
            f"figsize width and height must be > 0, got [{w}, {h}].",
            source=source,
            section="theme.figsize",
        )


def load_style_config(path: str | Path) -> StyleConfig:
    """Load and validate a ``style.<name>.toml`` configuration file."""
    cfg_path = Path(path)
    raw = load_toml_file(cfg_path)
    cfg = parse_dataclass(StyleConfig, raw, source=str(cfg_path))
    _validate_figsize_positive(cfg, str(cfg_path))
    return cfg
