"""Core infrastructure for the declarative SQL plotting & table engine."""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
import difflib
import math
from pathlib import Path
import re
import sqlite3
from typing import Any, Sequence

import matplotlib

matplotlib.use("Agg")

from matplotlib import colors as mcolors  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

try:
    import tomllib
except ModuleNotFoundError:  # pragma: no cover - Python 3.10 fallback
    import tomli as tomllib  # type: ignore[no-redef]


class ValidationError(Exception):
    """Raised when SQL results or plot specifications fail validation."""


PALETTES: dict[str, tuple[str, ...]] = {
    "okabe_ito": (
        "#0072B2",
        "#D55E00",
        "#009E73",
        "#CC79A7",
        "#E69F00",
        "#56B4E9",
        "#332288",
        "#882255",
        "#44AA99",
        "#000000",
    ),
    "tol": (
        "#4477AA",
        "#EE6677",
        "#228833",
        "#CCBB44",
        "#66CCEE",
        "#AA3377",
        "#BBBBBB",
        "#000000",
    ),
    "tab10": (
        "#1F77B4",
        "#FF7F0E",
        "#2CA02C",
        "#D62728",
        "#9467BD",
        "#8C564B",
        "#E377C2",
        "#7F7F7F",
        "#BCBD22",
        "#17BECF",
    ),
    "grayscale": ("#111111", "#444444", "#777777", "#999999", "#BBBBBB"),
}

NAMED_COLORS: dict[str, str] = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "vermillion": "#D55E00",
    "green": "#009E73",
    "red": "#CC3311",
    "purple": "#CC79A7",
    "indigo": "#332288",
    "teal": "#44AA99",
    "sky": "#56B4E9",
    "wine": "#882255",
    "black": "#000000",
    "gray": "#666666",
    "grey": "#666666",
}

MARKERS: tuple[str, ...] = ("o", "s", "^", "D", "v", "P", "X", "*", "<", ">", "h", "p")
VALID_LINESTYLES: frozenset[str] = frozenset({"-", "--", "-.", ":", "none", "None"})
VALID_THEMES: frozenset[str] = frozenset({"paper", "clean", "minimal", "dark"})
VALID_GRIDS: frozenset[str] = frozenset({"major", "both", "none"})
VALID_LEGEND_LOCS: frozenset[str] = frozenset(
    {
        "best",
        "upper right",
        "upper left",
        "lower right",
        "lower left",
        "center right",
        "center left",
        "upper center",
        "lower center",
        "outside",
        "none",
    }
)

_ALLOWED_TOP_LEVEL = frozenset({"defaults", "label_maps", "plots"})
_ALLOWED_DEFAULTS = frozenset(
    {
        "out_dir",
        "tables_dir",
        "dpi",
        "theme",
        "font_family",
        "font_size",
        "palette",
        "grid",
        "legend_loc",
    }
)
_ALLOWED_LABEL_SLOTS = frozenset({"series", "x", "facet", "stage"})
_ALLOWED_SERIES_STYLE_KEYS = frozenset(
    {"label", "color", "linestyle", "marker", "linewidth", "markersize", "alpha", "zorder"}
)
_POSITIONAL_SERIES_RE = re.compile(r"^series_([1-9]\d*)$")


@dataclass
class PlotDefaults:
    out_dir: str = "plots"
    tables_dir: str = "tables"
    dpi: int = 300
    theme: str = "paper"
    font_family: str = "serif"
    font_size: float = 10.0
    palette: str | list[str] = "okabe_ito"
    grid: str = "major"
    legend_loc: str = "best"


@dataclass
class SeriesStyle:
    label: str | None = None
    color: str | None = None
    linestyle: str | None = None
    marker: str | None = None
    linewidth: float = 1.8
    markersize: float = 5.5
    alpha: float = 1.0
    zorder: int = 3
    _explicit_fields: frozenset[str] = field(
        default_factory=frozenset, repr=False, compare=False
    )


@dataclass
class PlotSpec:
    name: str
    kind: str
    sql: str
    tags: list[str] = field(default_factory=list)
    subdir: str = ""
    options: dict[str, Any] = field(default_factory=dict)
    series_styles: dict[str, SeriesStyle] = field(default_factory=dict)
    positional_styles: dict[int, SeriesStyle] = field(default_factory=dict)
    x_labels: dict[str, str] = field(default_factory=dict)
    facet_labels: dict[str, str] = field(default_factory=dict)
    stage_labels: dict[str, dict[str, str]] = field(default_factory=dict)


@dataclass
class PlotsConfig:
    defaults: PlotDefaults
    label_maps: dict[str, dict[str, str]]
    plots: list[PlotSpec]


def fmt_clean_scalar(val: Any) -> str:
    """Format scalars cleanly without 6-digit float truncation or 'nan' leaks."""
    if val is None:
        return ""
    if isinstance(val, (bool, np.bool_)):
        return "true" if bool(val) else "false"
    if isinstance(val, (int, np.integer)):
        return str(int(val))
    if isinstance(val, (float, np.floating)):
        fv = float(val)
        if math.isnan(fv):
            return ""
        if not math.isfinite(fv):
            return str(fv)
        if fv.is_integer():
            return str(int(fv))
        return f"{fv:.12g}"
    try:
        if pd.isna(val):
            return ""
    except (TypeError, ValueError):
        pass
    return str(val)


def _lookup_candidates(raw: Any) -> list[str]:
    cands: list[str] = []
    s = str(raw)
    cands.append(s)
    clean = fmt_clean_scalar(raw)
    if clean not in cands:
        cands.append(clean)
    if isinstance(raw, (float, np.floating)) and math.isfinite(float(raw)):
        if float(raw).is_integer():
            iv = str(int(raw))
            if iv not in cands:
                cands.append(iv)
    return cands


class LabelResolver:
    """Hierarchical label & stage-color resolver with strict precedence."""

    def __init__(self, global_maps: dict[str, dict[str, str]], spec: PlotSpec) -> None:
        self.global_maps = global_maps
        self.spec = spec

    def _lookup_dict(self, mapping: dict[str, Any], raw: Any) -> Any | None:
        for key in _lookup_candidates(raw):
            if key in mapping:
                return mapping[key]
        return None

    def series_label(self, raw: Any, idx: int | None = None) -> str:
        style = self._lookup_dict(self.spec.series_styles, raw)
        if isinstance(style, SeriesStyle) and style.label is not None:
            return style.label
        if idx is not None:
            pstyle = self.spec.positional_styles.get(idx + 1)
            if pstyle is not None and pstyle.label is not None:
                return pstyle.label
        gval = self._lookup_dict(self.global_maps.get("series", {}), raw)
        if gval is not None:
            return str(gval)
        return fmt_clean_scalar(raw)

    def x_label(self, raw: Any) -> str:
        lval = self._lookup_dict(self.spec.x_labels, raw)
        if lval is not None:
            return str(lval)
        gval = self._lookup_dict(self.global_maps.get("x", {}), raw)
        if gval is not None:
            return str(gval)
        return fmt_clean_scalar(raw)

    def facet_label(self, raw: Any) -> str:
        lval = self._lookup_dict(self.spec.facet_labels, raw)
        if lval is not None:
            return str(lval)
        gval = self._lookup_dict(self.global_maps.get("facet", {}), raw)
        clean_raw = fmt_clean_scalar(raw)
        tmpl = self.spec.options.get("facet_title_template")
        if isinstance(tmpl, str) and tmpl:
            base_val = str(gval) if gval is not None else clean_raw
            try:
                return tmpl.format(value=base_val)
            except (KeyError, ValueError, IndexError) as exc:
                raise ValidationError(
                    f"Plot '{self.spec.name}': invalid facet_title_template {tmpl!r} "
                    f"(use '{{value}}' placeholder): {exc}"
                ) from exc
        if gval is not None:
            return str(gval)
        return clean_raw

    def stage_label(self, raw: Any) -> str:
        entry = self._lookup_dict(self.spec.stage_labels, raw)
        if isinstance(entry, dict) and entry.get("label"):
            return str(entry["label"])
        gval = self._lookup_dict(self.global_maps.get("stage", {}), raw)
        if gval is not None:
            return str(gval)
        return fmt_clean_scalar(raw).replace("_", " ").strip().capitalize()

    def stage_color(self, raw: Any, fallback: str) -> str:
        entry = self._lookup_dict(self.spec.stage_labels, raw)
        if isinstance(entry, dict) and entry.get("color"):
            return resolve_color(str(entry["color"]), fallback)
        return fallback


class PlotHandler(ABC):
    kind: str
    required_columns: frozenset[str]
    optional_columns: frozenset[str]
    allowed_options: frozenset[str]

    @abstractmethod
    def validate(self, df: pd.DataFrame, spec: PlotSpec) -> pd.DataFrame:
        ...

    @abstractmethod
    def render(
        self,
        df: pd.DataFrame,
        spec: PlotSpec,
        defaults: PlotDefaults,
        labels: LabelResolver,
        out_base_dir: Path,
    ) -> list[Path]:
        ...


HANDLERS: dict[str, PlotHandler] = {}


def register_handler(handler: PlotHandler) -> None:
    if not handler.kind or not isinstance(handler.kind, str):
        raise ValueError("PlotHandler.kind must be a non-empty string.")
    HANDLERS[handler.kind] = handler


def get_handler(kind: str) -> PlotHandler:
    if kind not in HANDLERS:
        avail = ", ".join(sorted(HANDLERS.keys())) or "(none)"
        raise ValueError(
            f"Unknown plot kind '{kind}'. Registered kinds: {avail}."
        )
    return HANDLERS[kind]


def _suggest_unknown_key(
    key: str, allowed: Sequence[str] | frozenset[str], context: str
) -> str:
    close = difflib.get_close_matches(key, sorted(allowed), n=3, cutoff=0.5)
    hint = f" Did you mean: {', '.join(close)}?" if close else ""
    return (
        f"{context}: unknown option '{key}'.{hint} "
        f"Allowed: {', '.join(sorted(allowed))}."
    )


def _parse_series_style(raw: Any, context: str) -> SeriesStyle:
    if not isinstance(raw, dict):
        raise ValueError(f"{context} must be a table.")
    for k in raw:
        if k not in _ALLOWED_SERIES_STYLE_KEYS:
            raise ValueError(
                _suggest_unknown_key(k, _ALLOWED_SERIES_STYLE_KEYS, context)
            )

    label = raw.get("label")
    if label is not None and not isinstance(label, str):
        raise ValueError(f"{context}.label must be a string.")

    color = raw.get("color")
    if color is not None:
        if not isinstance(color, str):
            raise ValueError(f"{context}.color must be a string.")
        resolve_color(color, "#000000")

    linestyle = raw.get("linestyle")
    if linestyle is not None:
        if not isinstance(linestyle, str) or linestyle not in VALID_LINESTYLES:
            raise ValueError(
                f"{context}.linestyle must be one of {sorted(VALID_LINESTYLES)} "
                f"(got {linestyle!r})."
            )

    marker = raw.get("marker")
    if marker is not None and not isinstance(marker, str):
        raise ValueError(f"{context}.marker must be a string.")

    def _parse_pos_float(key: str, default_val: float) -> float:
        if key not in raw:
            return default_val
        v = raw[key]
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            raise ValueError(f"{context}.{key} must be a number > 0 (got {v!r}).")
        fv = float(v)
        if not math.isfinite(fv) or fv <= 0.0:
            raise ValueError(f"{context}.{key} must be > 0 (got {v!r}).")
        return fv

    linewidth = _parse_pos_float("linewidth", 1.8)
    markersize = _parse_pos_float("markersize", 5.5)

    if "alpha" in raw:
        a_raw = raw["alpha"]
        if isinstance(a_raw, bool) or not isinstance(a_raw, (int, float)):
            raise ValueError(
                f"{context}.alpha must be a number within [0, 1] (got {a_raw!r})."
            )
        alpha = float(a_raw)
        if not math.isfinite(alpha) or not (0.0 <= alpha <= 1.0):
            raise ValueError(
                f"{context}.alpha must be within [0, 1] (got {a_raw!r})."
            )
    else:
        alpha = 1.0

    zorder_raw = raw.get("zorder", 3)
    if isinstance(zorder_raw, bool) or not isinstance(zorder_raw, int):
        raise ValueError(f"{context}.zorder must be an integer (got {zorder_raw!r}).")

    return SeriesStyle(
        label=label,
        color=color,
        linestyle=linestyle,
        marker=marker,
        linewidth=linewidth,
        markersize=markersize,
        alpha=alpha,
        zorder=zorder_raw,
        _explicit_fields=frozenset(raw.keys()),
    )


def _parse_defaults(raw_def: Any) -> PlotDefaults:
    if raw_def is None:
        return PlotDefaults()
    if not isinstance(raw_def, dict):
        raise ValueError("[defaults] must be a table.")
    for k in raw_def:
        if k not in _ALLOWED_DEFAULTS:
            raise ValueError(_suggest_unknown_key(k, _ALLOWED_DEFAULTS, "[defaults]"))

    defaults = PlotDefaults()
    if "out_dir" in raw_def:
        if not isinstance(raw_def["out_dir"], str) or not raw_def["out_dir"].strip():
            raise ValueError("[defaults].out_dir must be a non-empty string.")
        defaults.out_dir = raw_def["out_dir"].strip()
    if "tables_dir" in raw_def:
        if not isinstance(raw_def["tables_dir"], str) or not raw_def["tables_dir"].strip():
            raise ValueError("[defaults].tables_dir must be a non-empty string.")
        defaults.tables_dir = raw_def["tables_dir"].strip()
    if "dpi" in raw_def:
        dpi = raw_def["dpi"]
        if isinstance(dpi, bool) or not isinstance(dpi, int) or dpi < 72:
            raise ValueError(f"[defaults].dpi must be an integer >= 72 (got {dpi!r}).")
        defaults.dpi = dpi
    if "theme" in raw_def:
        theme = raw_def["theme"]
        if theme not in VALID_THEMES:
            raise ValueError(
                f"[defaults].theme must be one of {sorted(VALID_THEMES)} (got {theme!r})."
            )
        defaults.theme = theme
    if "font_family" in raw_def:
        ff = raw_def["font_family"]
        if not isinstance(ff, str) or not ff.strip():
            raise ValueError("[defaults].font_family must be a non-empty string.")
        defaults.font_family = ff.strip()
    if "font_size" in raw_def:
        fs = raw_def["font_size"]
        if isinstance(fs, bool) or not isinstance(fs, (int, float)) or float(fs) <= 0.0:
            raise ValueError(f"[defaults].font_size must be > 0 (got {fs!r}).")
        defaults.font_size = float(fs)
    if "palette" in raw_def:
        pal = raw_def["palette"]
        resolve_palette(pal)
        defaults.palette = pal
    if "grid" in raw_def:
        grid = raw_def["grid"]
        if grid not in VALID_GRIDS:
            raise ValueError(
                f"[defaults].grid must be one of {sorted(VALID_GRIDS)} (got {grid!r})."
            )
        defaults.grid = grid
    if "legend_loc" in raw_def:
        ll = raw_def["legend_loc"]
        if ll not in VALID_LEGEND_LOCS:
            raise ValueError(
                f"[defaults].legend_loc must be one of {sorted(VALID_LEGEND_LOCS)} "
                f"(got {ll!r})."
            )
        defaults.legend_loc = ll

    return defaults


def _parse_label_maps(raw_lm: Any) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {slot: {} for slot in _ALLOWED_LABEL_SLOTS}
    if raw_lm is None:
        return out
    if not isinstance(raw_lm, dict):
        raise ValueError("[label_maps] must be a table.")
    for slot, mapping in raw_lm.items():
        if slot not in _ALLOWED_LABEL_SLOTS:
            raise ValueError(
                _suggest_unknown_key(slot, _ALLOWED_LABEL_SLOTS, "[label_maps]")
            )
        if not isinstance(mapping, dict):
            raise ValueError(f"[label_maps.{slot}] must be a table.")
        cleaned: dict[str, str] = {}
        for k, v in mapping.items():
            if not isinstance(v, str):
                raise ValueError(
                    f"[label_maps.{slot}].{k} must be a string (got {type(v).__name__})."
                )
            cleaned[str(k)] = v
        out[slot] = cleaned
    return out


def _parse_str_dict(raw: Any, context: str) -> dict[str, str]:
    if not isinstance(raw, dict):
        raise ValueError(f"{context} must be a table of string -> string.")
    out: dict[str, str] = {}
    for k, v in raw.items():
        if not isinstance(v, str):
            raise ValueError(f"{context}.{k} must be a string (got {type(v).__name__}).")
        out[str(k)] = v
    return out


def _parse_stage_labels(raw: Any, context: str) -> dict[str, dict[str, str]]:
    if not isinstance(raw, dict):
        raise ValueError(f"{context} must be a table.")
    out: dict[str, dict[str, str]] = {}
    for stage, val in raw.items():
        if isinstance(val, str):
            out[str(stage)] = {"label": val}
        elif isinstance(val, dict):
            allowed = frozenset({"label", "color"})
            for k in val:
                if k not in allowed:
                    raise ValueError(
                        _suggest_unknown_key(k, allowed, f"{context}.{stage}")
                    )
            entry: dict[str, str] = {}
            if "label" in val:
                if not isinstance(val["label"], str):
                    raise ValueError(f"{context}.{stage}.label must be a string.")
                entry["label"] = val["label"]
            if "color" in val:
                if not isinstance(val["color"], str):
                    raise ValueError(f"{context}.{stage}.color must be a string.")
                resolve_color(val["color"], "#000000")
                entry["color"] = val["color"]
            out[str(stage)] = entry
        else:
            raise ValueError(
                f"{context}.{stage} must be a string or {{label=..., color=...}} table."
            )
    return out


def load_plots_config(toml_path: str | Path) -> PlotsConfig:
    """Parse and strictly validate plots.toml against registered PlotHandler schemas."""
    path = Path(toml_path).resolve()
    if not path.is_file():
        raise FileNotFoundError(f"plots.toml not found: {path}")

    with path.open("rb") as fh:
        raw = tomllib.load(fh)

    for k in raw:
        if k not in _ALLOWED_TOP_LEVEL:
            raise ValueError(_suggest_unknown_key(k, _ALLOWED_TOP_LEVEL, str(path.name)))

    defaults = _parse_defaults(raw.get("defaults"))
    label_maps = _parse_label_maps(raw.get("label_maps"))

    raw_plots = raw.get("plots")
    if not isinstance(raw_plots, list) or not raw_plots:
        raise ValueError(f"{path}: at least one [[plots]] entry is required.")

    plots: list[PlotSpec] = []
    seen_targets: set[tuple[str, str]] = set()

    for idx, entry in enumerate(raw_plots):
        if not isinstance(entry, dict):
            raise ValueError(f"plots[{idx}] must be a table.")

        name = entry.get("name")
        if not isinstance(name, str) or not name.strip():
            raise ValueError(f"plots[{idx}].name must be a non-empty string.")
        name = name.strip()
        ctx = f"plot '{name}'"

        kind = entry.get("kind")
        if not isinstance(kind, str) or not kind.strip():
            raise ValueError(f"{ctx}: 'kind' must be a non-empty string.")
        kind = kind.strip()
        handler = get_handler(kind)

        sql = entry.get("sql")
        if not isinstance(sql, str) or not sql.strip():
            raise ValueError(f"{ctx}: 'sql' must be a non-empty SQL query string.")

        tags_raw = entry.get("tags", [])
        if not isinstance(tags_raw, list) or not all(isinstance(t, str) for t in tags_raw):
            raise ValueError(f"{ctx}: 'tags' must be a list of strings.")
        tags = [t.strip() for t in tags_raw if t.strip()]

        subdir_raw = entry.get("subdir", "")
        if not isinstance(subdir_raw, str):
            raise ValueError(f"{ctx}: 'subdir' must be a string.")
        subdir = subdir_raw.strip().strip("/\\")

        target_key = (subdir, name)
        if target_key in seen_targets:
            raise ValueError(
                f"Duplicate plot target (subdir={subdir!r}, name={name!r}) in {path.name}."
            )
        seen_targets.add(target_key)

        series_styles: dict[str, SeriesStyle] = {}
        positional_styles: dict[int, SeriesStyle] = {}
        x_labels: dict[str, str] = {}
        facet_labels: dict[str, str] = {}
        stage_labels: dict[str, dict[str, str]] = {}
        options: dict[str, Any] = {}

        structural_keys = {
            "name",
            "kind",
            "sql",
            "tags",
            "subdir",
            "series",
            "x_labels",
            "facet_labels",
            "stage_labels",
        }

        if "series" in entry:
            raw_series = entry["series"]
            if not isinstance(raw_series, dict):
                raise ValueError(f"{ctx}.series must be a table of series_name -> style.")
            for sname, scfg in raw_series.items():
                series_styles[str(sname)] = _parse_series_style(
                    scfg, f"{ctx}.series.{sname}"
                )

        if "x_labels" in entry:
            x_labels = _parse_str_dict(entry["x_labels"], f"{ctx}.x_labels")
        if "facet_labels" in entry:
            facet_labels = _parse_str_dict(entry["facet_labels"], f"{ctx}.facet_labels")
        if "stage_labels" in entry:
            stage_labels = _parse_stage_labels(entry["stage_labels"], f"{ctx}.stage_labels")

        for k, v in entry.items():
            if k in structural_keys:
                continue
            m_pos = _POSITIONAL_SERIES_RE.match(k)
            if m_pos:
                pos_idx = int(m_pos.group(1))
                positional_styles[pos_idx] = _parse_series_style(v, f"{ctx}.{k}")
                continue
            if k not in handler.allowed_options:
                raise ValueError(
                    _suggest_unknown_key(
                        k, handler.allowed_options, f"{ctx} (kind='{kind}')"
                    )
                )
            options[k] = v

        # Validate common option enums when present
        if "grid" in options and options["grid"] not in VALID_GRIDS:
            raise ValueError(
                f"{ctx}.grid must be one of {sorted(VALID_GRIDS)} "
                f"(got {options['grid']!r})."
            )
        if "legend_loc" in options and options["legend_loc"] not in VALID_LEGEND_LOCS:
            raise ValueError(
                f"{ctx}.legend_loc must be one of {sorted(VALID_LEGEND_LOCS)} "
                f"(got {options['legend_loc']!r})."
            )
        if "palette" in options:
            resolve_palette(options["palette"])
        if "dpi" in options:
            dpi = options["dpi"]
            if isinstance(dpi, bool) or not isinstance(dpi, int) or dpi < 72:
                raise ValueError(f"{ctx}.dpi must be an integer >= 72 (got {dpi!r}).")

        plots.append(
            PlotSpec(
                name=name,
                kind=kind,
                sql=sql,
                tags=tags,
                subdir=subdir,
                options=options,
                series_styles=series_styles,
                positional_styles=positional_styles,
                x_labels=x_labels,
                facet_labels=facet_labels,
                stage_labels=stage_labels,
            )
        )

    return PlotsConfig(defaults=defaults, label_maps=label_maps, plots=plots)


def execute_plot_sql(conn: sqlite3.Connection, sql: str) -> pd.DataFrame:
    """Execute a SELECT or WITH...SELECT SQL query and return a DataFrame."""
    try:
        cur = conn.cursor()
        cur.execute(sql)
        cols = [desc[0] for desc in (cur.description or [])]
        rows = cur.fetchall()
        cur.close()
        return pd.DataFrame(rows, columns=cols)
    except sqlite3.Error as exc:
        snippet = " ".join(sql.strip().split())
        if len(snippet) > 220:
            snippet = snippet[:220] + "..."
        raise ValidationError(f"SQL execution error: {exc}\n  Query: {snippet}") from exc


def validate_columns(
    df: pd.DataFrame,
    required: frozenset[str],
    optional: frozenset[str],
    plot_name: str,
) -> list[str]:
    """Validate non-empty result, required columns, and report extra-column warnings."""
    if df.empty:
        raise ValidationError(
            f"Plot '{plot_name}': Query returned 0 rows. Check WHERE filters."
        )
    returned = set(df.columns)
    missing = sorted(required - returned)
    if missing:
        raise ValidationError(
            f"Plot '{plot_name}': Missing required SQL column(s): {missing}. "
            f"Expected required={sorted(required)}, optional={sorted(optional)}; "
            f"returned={list(df.columns)}."
        )
    extras = sorted(returned - (required | optional))
    return [
        f"[WARN] Plot '{plot_name}': Unrecognized extra column '{col}' will be ignored."
        for col in extras
    ]


def validate_no_duplicates(
    df: pd.DataFrame, key_cols: Sequence[str], value_col: str, plot_name: str
) -> None:
    """Fail fast on duplicate key rows (matching renderer scalar normalization)."""
    work = df.reset_index(drop=True)
    present_keys = [c for c in key_cols if c in work.columns]
    if not present_keys:
        if len(work) > 1:
            sample = work[value_col].tolist()[:5] if value_col in work.columns else []
            raise ValidationError(
                f"Plot '{plot_name}': Found {len(work)} rows with no grouping key "
                f"(sample {value_col}={sample}). Tighten WHERE, add AS facet, or "
                f"aggregate with GROUP BY + MEDIAN."
            )
        return

    norm_keys = pd.DataFrame(
        {
            col: work[col].map(lambda v: None if pd.isna(v) else fmt_clean_scalar(v))
            for col in present_keys
        },
        index=work.index,
    )
    grouped = norm_keys.groupby(present_keys, dropna=False, sort=False)
    for _norm_tuple, idx_grp in grouped:
        if len(idx_grp) > 1:
            orig_grp = work.iloc[idx_grp.index]
            first_row = orig_grp.iloc[0]
            key_desc = ", ".join(
                f"{col}={first_row[col]!r}" for col in present_keys
            )
            sample_vals = (
                orig_grp[value_col].tolist()[:5] if value_col in orig_grp.columns else []
            )
            raise ValidationError(
                f"Plot '{plot_name}': Duplicate rows detected for ({key_desc}) "
                f"({len(orig_grp)} rows; sample {value_col}={sample_vals}). "
                f"Fix: tighten WHERE filters, split with AS facet, or aggregate "
                f"with GROUP BY + MEDIAN({value_col})."
            )


def validate_positive_log(df: pd.DataFrame, col: str, plot_name: str) -> None:
    """Fail fast if any non-null value in col is <= 0 or non-finite for a log axis."""
    if col not in df.columns:
        return
    series = pd.to_numeric(df[col], errors="coerce")
    non_null_mask = df[col].notna()
    bad_mask = non_null_mask & (~np.isfinite(series) | (series <= 0.0))
    if bool(bad_mask.any()):
        offending = df.loc[bad_mask, [col]].head(5).to_dict(orient="records")
        raise ValidationError(
            f"Plot '{plot_name}': Log-scale column '{col}' contains {int(bad_mask.sum())} "
            f"non-positive or non-finite value(s). Offending sample: {offending}."
        )


def validate_cardinality(
    df: pd.DataFrame, col: str, max_count: int, plot_name: str
) -> None:
    """Enforce maximum distinct count on series/facet columns."""
    if col in df.columns:
        n_uniq = int(df[col].nunique(dropna=True))
        if n_uniq > max_count:
            opt_name = "max_series" if col == "series" else f"max_{col}s"
            raise ValidationError(
                f"Plot '{plot_name}': Column '{col}' has {n_uniq} distinct values, "
                f"exceeding limit {max_count}. Filter your SQL query or raise {opt_name}."
            )


def resolve_palette(palette: str | Sequence[str]) -> list[str]:
    if isinstance(palette, str):
        if palette not in PALETTES:
            raise ValueError(
                f"Unknown palette '{palette}'. Available: {sorted(PALETTES)}."
            )
        return list(PALETTES[palette])
    if (
        isinstance(palette, (list, tuple))
        and palette
        and all(isinstance(c, str) for c in palette)
    ):
        return [resolve_color(c, c) for c in palette]
    raise ValueError(
        f"palette must be a known palette name ({sorted(PALETTES)}) or non-empty list of color strings."
    )


def resolve_color(color: str | None, fallback: str) -> str:
    if color is None:
        return fallback
    c = color.strip()
    if not c or c.lower() == "auto":
        return fallback
    resolved = NAMED_COLORS.get(c.lower(), c)
    if not mcolors.is_color_like(resolved):
        raise ValueError(
            f"Invalid color {color!r}. Use a hex code, Matplotlib color, or one of: "
            f"{', '.join(sorted(NAMED_COLORS))}."
        )
    return resolved


def resolve_series_style(
    raw_series: str,
    idx: int,
    spec: PlotSpec,
    palette: Sequence[str],
    labels: LabelResolver,
) -> SeriesStyle:
    """Merge default palette/marker with positional series_<idx+1> and named series overrides."""
    default_color = palette[idx % len(palette)]
    default_marker = MARKERS[idx % len(MARKERS)]
    default_ls = "-"

    pos_override = spec.positional_styles.get(idx + 1)
    named_override: SeriesStyle | None = None
    for cand in _lookup_candidates(raw_series):
        if cand in spec.series_styles:
            named_override = spec.series_styles[cand]
            break

    color = default_color
    linestyle = default_ls
    marker = default_marker
    linewidth = 1.8
    markersize = 5.5
    alpha = 1.0
    zorder = 3

    for ov in (pos_override, named_override):
        if ov is None:
            continue
        explicit = ov._explicit_fields
        if ov.color is not None:
            color = resolve_color(ov.color, color)
        if ov.linestyle is not None:
            linestyle = ov.linestyle
        if ov.marker is not None:
            marker = ov.marker
        if "linewidth" in explicit or (not explicit and ov.linewidth != 1.8):
            linewidth = ov.linewidth
        if "markersize" in explicit or (not explicit and ov.markersize != 5.5):
            markersize = ov.markersize
        if "alpha" in explicit or (not explicit and ov.alpha != 1.0):
            alpha = ov.alpha
        if "zorder" in explicit or (not explicit and ov.zorder != 3):
            zorder = ov.zorder

    return SeriesStyle(
        label=labels.series_label(raw_series, idx=idx),
        color=color,
        linestyle=linestyle,
        marker=marker,
        linewidth=linewidth,
        markersize=markersize,
        alpha=alpha,
        zorder=zorder,
    )


def configure_matplotlib_theme(defaults: PlotDefaults) -> None:
    """Configure Matplotlib rcParams according to PlotDefaults."""
    plt.rcdefaults()
    plt.rcParams.update(
        {
            "font.family": defaults.font_family,
            "font.size": defaults.font_size,
            "axes.titlesize": defaults.font_size + 1.0,
            "axes.labelsize": defaults.font_size,
            "xtick.labelsize": max(7.5, defaults.font_size - 1.0),
            "ytick.labelsize": max(7.5, defaults.font_size - 1.0),
            "legend.fontsize": max(7.5, defaults.font_size - 1.2),
            "savefig.dpi": defaults.dpi,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "grid.alpha": 0.35,
            "grid.linestyle": "--",
            "grid.linewidth": 0.6,
        }
    )

    if defaults.theme == "paper":
        plt.rcParams.update(
            {
                "axes.spines.top": False,
                "axes.spines.right": False,
                "axes.linewidth": 0.9,
                "axes.edgecolor": "#222222",
            }
        )
    elif defaults.theme == "clean":
        plt.rcParams.update(
            {
                "axes.spines.top": False,
                "axes.spines.right": False,
                "axes.linewidth": 0.8,
                "grid.alpha": 0.25,
            }
        )
    elif defaults.theme == "minimal":
        plt.rcParams.update(
            {
                "axes.spines.top": False,
                "axes.spines.right": False,
                "axes.spines.left": False,
                "grid.alpha": 0.2,
            }
        )
    elif defaults.theme == "dark":
        plt.rcParams.update(
            {
                "figure.facecolor": "#181A1F",
                "axes.facecolor": "#1F2229",
                "axes.edgecolor": "#CCCCCC",
                "axes.labelcolor": "#EAEAEA",
                "text.color": "#EAEAEA",
                "xtick.color": "#CCCCCC",
                "ytick.color": "#CCCCCC",
                "grid.color": "#555A66",
                "grid.alpha": 0.45,
                "legend.facecolor": "#262A33",
                "legend.edgecolor": "#555A66",
            }
        )


def resolve_output_path(
    base_dir: Path, subdir: str, name: str, suffix: str = ".png"
) -> Path:
    sub = Path(subdir) if subdir else Path()
    return (Path(base_dir) / sub / f"{name}{suffix}").resolve()


def save_png(fig: Figure, out_path: Path, dpi: int = 300) -> Path:
    """Save figure strictly as PNG at specified DPI and always close it."""
    path = Path(out_path)
    if path.suffix.lower() != ".png":
        path = path.with_suffix(".png")
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        fig.savefig(path, format="png", dpi=dpi, bbox_inches="tight")
    finally:
        plt.close(fig)
    return path
