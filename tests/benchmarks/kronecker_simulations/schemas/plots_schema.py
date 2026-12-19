"""Schema for ``configs/plots.<name>.toml``.

Every chart type subclasses ``ChartOptions`` with its own typed fields using
``opt(...)``. ``load_plots_config`` validates every ``[[plots]]`` block directly
against the registered ``ChartOptions`` subclass for ``plot.kind``.
"""

from __future__ import annotations

import dataclasses
import difflib
from pathlib import Path
from typing import Any, Iterable, Literal, Mapping

from ..config_parser import (
    ConfigError,
    get_field_alias_map,
    load_toml_file,
    opt,
    parse_dataclass,
    validate_readonly_sql,
    validate_safe_name,
    validate_safe_subdir,
)
from .style_schema import (
    GridMode,
    LabelsConfig,
    LegendLoc,
    SeriesStyleConfig,
    StageStyleConfig,
    validate_palette,
)

AxisLimit = float | Literal["auto"]


@dataclasses.dataclass(frozen=True)
class ChartOptions:
    """Common options inherited by every registered chart type."""

    title: str = opt(
        "",
        help="Figure title (supports Matplotlib mathtext, e.g. '$p = 4$').",
    )
    xlabel: str = opt(
        "",
        aliases=("x_label",),
        help="X-axis label. If omitted, StyleResolver falls back to [aliases] when available.",
    )
    ylabel: str = opt(
        "",
        aliases=("y_label",),
        help="Y-axis label. If omitted, StyleResolver falls back to [aliases] when available.",
    )
    legend_title: str | None = opt(
        None,
        help="Optional title displayed above the legend.",
    )
    figsize: tuple[float, float] | None = opt(
        None,
        aliases=("fig_size",),
        help="Explicit figure size [width, height] in inches (overrides style theme).",
    )
    grid: GridMode | None = opt(
        None,
        help="Grid override: 'major', 'both', or 'none' (null inherits style theme).",
    )
    legend_loc: LegendLoc | None = opt(
        None,
        help="Legend placement override (null inherits style theme).",
    )
    palette: str | None = opt(
        None,
        validator=validate_palette,
        help="Fallback color palette override (null inherits style theme).",
    )
    dpi: int | None = opt(
        None,
        min_val=72,
        max_val=1200,
        help="Output DPI override (null inherits style theme).",
    )


@dataclasses.dataclass(frozen=True)
class PlotDefinition:
    """Validated specification for a single ``[[plots]]`` entry."""

    name: str
    kind: str
    sql: str
    tags: tuple[str, ...]
    subdir: str
    options: ChartOptions
    series: dict[str, SeriesStyleConfig]
    stages: dict[str, StageStyleConfig]
    labels: LabelsConfig
    aliases: dict[str, str]


@dataclasses.dataclass(frozen=True)
class PlotsConfig:
    """Top-level validated specification for ``configs/plots.<name>.toml``."""

    style: str | None
    out_dir: str
    tables_dir: str
    defaults: dict[str, Any]
    plots: list[PlotDefinition]


def _validate_plot_aliases(
    raw: Any, *, source: str, section: str
) -> dict[str, str]:
    if not isinstance(raw, Mapping):
        raise ConfigError("Expected a table for aliases.", source=source, section=section)
    out: dict[str, str] = {}
    for k, v in raw.items():
        if not isinstance(k, str) or not k.strip():
            raise ConfigError(
                "Alias key must be a non-empty string.", source=source, section=section
            )
        if not isinstance(v, str) or not v.strip():
            raise ConfigError(
                f"Alias value for {k!r} must be a non-empty string.",
                source=source,
                section=f"{section}.{k}",
            )
        out[k.strip()] = v.strip()
    return out


def _canonicalize_keys_for_schema(
    mapping: Mapping[str, Any],
    schema_cls: type[ChartOptions],
) -> dict[str, Any]:
    """Keep only keys recognized by ``schema_cls`` (resolving aliases to canonical names)."""
    canonical = {f.name for f in dataclasses.fields(schema_cls)}
    alias_map = get_field_alias_map(schema_cls)
    filtered: dict[str, Any] = {}
    for k, v in mapping.items():
        if k in canonical:
            filtered[k] = v
        elif k in alias_map:
            filtered[alias_map[k]] = v
    return filtered


def load_plots_config(
    path: str | Path,
    chart_schemas: Mapping[str, type[ChartOptions]],
    *,
    table_kinds: Iterable[str] = ("table",),
) -> PlotsConfig:
    """Load and validate ``plots.<name>.toml`` against registered chart option classes."""
    cfg_path = Path(path)
    raw = load_toml_file(cfg_path)
    source = str(cfg_path)

    if not chart_schemas:
        raise ConfigError(
            "No chart schemas registered; cannot validate plots config.",
            source=source,
        )

    allowed_top = {"style", "out_dir", "tables_dir", "defaults", "plots"}
    for key in raw:
        if key not in allowed_top:
            matches = difflib.get_close_matches(key, sorted(allowed_top), n=2, cutoff=0.5)
            hint = f" Did you mean {matches[0]!r}?" if matches else ""
            raise ConfigError(f"Unknown top-level key {key!r}.{hint}", source=source)

    style_ref = raw.get("style", None)
    if style_ref is not None:
        if not isinstance(style_ref, str) or not style_ref.strip():
            raise ConfigError(
                "'style' must be a non-empty string (or omitted to use style.global.toml).",
                source=source,
                section="style",
            )
        style_ref = style_ref.strip()

    out_dir = raw.get("out_dir", "plots")
    tables_dir = raw.get("tables_dir", "tables")
    for dir_key, dir_val in (("out_dir", out_dir), ("tables_dir", tables_dir)):
        if not isinstance(dir_val, str) or not dir_val.strip():
            raise ConfigError(
                f"{dir_key!r} must be a non-empty relative path string.",
                source=source,
                section=dir_key,
            )
        try:
            validate_safe_subdir(dir_val)
        except ValueError as exc:
            raise ConfigError(str(exc), source=source, section=dir_key) from exc

    all_valid_option_keys: set[str] = set()
    for schema_cls in chart_schemas.values():
        all_valid_option_keys.update(f.name for f in dataclasses.fields(schema_cls))
        all_valid_option_keys.update(get_field_alias_map(schema_cls).keys())

    raw_defaults = raw.get("defaults", {})
    if not isinstance(raw_defaults, Mapping):
        raise ConfigError("[defaults] must be a table.", source=source, section="defaults")
    for dk in raw_defaults:
        if dk not in all_valid_option_keys:
            matches = difflib.get_close_matches(
                dk, sorted(all_valid_option_keys), n=2, cutoff=0.5
            )
            hint = f" Did you mean {matches[0]!r}?" if matches else ""
            raise ConfigError(
                f"Unknown key {dk!r} in [defaults].{hint}",
                source=source,
                section="defaults",
            )

    raw_plots = raw.get("plots", [])
    if not isinstance(raw_plots, list) or not raw_plots:
        raise ConfigError(
            "Plots config must define at least one [[plots]] table.",
            source=source,
        )

    table_kind_set = set(table_kinds)
    structural_keys = {
        "name",
        "kind",
        "sql",
        "tags",
        "subdir",
        "series",
        "stages",
        "labels",
        "aliases",
    }

    parsed_plots: list[PlotDefinition] = []
    seen_targets: dict[tuple[str, str, str], str] = {}

    for idx, entry in enumerate(raw_plots):
        sec = f"plots[{idx}]"
        if not isinstance(entry, Mapping):
            raise ConfigError(
                "Each [[plots]] entry must be a table.", source=source, section=sec
            )

        name_raw = entry.get("name")
        if not isinstance(name_raw, str):
            raise ConfigError(
                "Plot is missing required string 'name'.", source=source, section=sec
            )
        try:
            plot_name = validate_safe_name(name_raw)
        except ValueError as exc:
            raise ConfigError(str(exc), source=source, section=f"{sec}.name") from exc
        sec = f"plots.{plot_name}"

        kind_raw = entry.get("kind")
        if not isinstance(kind_raw, str) or kind_raw not in chart_schemas:
            known = sorted(chart_schemas)
            hint = ""
            if isinstance(kind_raw, str):
                matches = difflib.get_close_matches(kind_raw, known, n=2, cutoff=0.5)
                if matches:
                    hint = f" Did you mean {matches[0]!r}?"
            raise ConfigError(
                f"Unknown chart kind {kind_raw!r}.{hint} Registered kinds: {', '.join(known)}.",
                source=source,
                section=f"{sec}.kind",
            )

        sql_raw = entry.get("sql")
        if not isinstance(sql_raw, str):
            raise ConfigError(
                "Plot is missing required string 'sql'.", source=source, section=f"{sec}.sql"
            )
        try:
            sql_clean = validate_readonly_sql(sql_raw)
        except ValueError as exc:
            raise ConfigError(str(exc), source=source, section=f"{sec}.sql") from exc

        tags_raw = entry.get("tags", [])
        if not isinstance(tags_raw, list) or not all(
            isinstance(t, str) and t.strip() for t in tags_raw
        ):
            raise ConfigError(
                "'tags' must be a list of non-empty strings.",
                source=source,
                section=f"{sec}.tags",
            )
        tags = tuple(t.strip() for t in tags_raw)

        subdir_raw = entry.get("subdir", "")
        if not isinstance(subdir_raw, str):
            raise ConfigError(
                "'subdir' must be a string.", source=source, section=f"{sec}.subdir"
            )
        try:
            subdir = validate_safe_subdir(subdir_raw)
        except ValueError as exc:
            raise ConfigError(str(exc), source=source, section=f"{sec}.subdir") from exc

        target_root = tables_dir if kind_raw in table_kind_set else out_dir
        target_key = (target_root, subdir, plot_name)
        if target_key in seen_targets:
            raise ConfigError(
                f"Duplicate output target '{Path(target_root) / subdir / plot_name}' "
                f"(already claimed by plot {seen_targets[target_key]!r}).",
                source=source,
                section=sec,
            )
        seen_targets[target_key] = plot_name

        series_overrides: dict[str, SeriesStyleConfig] = {}
        if "series" in entry:
            if not isinstance(entry["series"], Mapping):
                raise ConfigError(
                    "'series' must be a table of series style overrides.",
                    source=source,
                    section=f"{sec}.series",
                )
            for sk, sv in entry["series"].items():
                series_overrides[str(sk)] = parse_dataclass(
                    SeriesStyleConfig, sv, source=source, section=f"{sec}.series.{sk}"
                )

        stage_overrides: dict[str, StageStyleConfig] = {}
        if "stages" in entry:
            if not isinstance(entry["stages"], Mapping):
                raise ConfigError(
                    "'stages' must be a table of stage style overrides.",
                    source=source,
                    section=f"{sec}.stages",
                )
            for sk, sv in entry["stages"].items():
                stage_overrides[str(sk)] = parse_dataclass(
                    StageStyleConfig, sv, source=source, section=f"{sec}.stages.{sk}"
                )

        labels_override = (
            parse_dataclass(
                LabelsConfig, entry["labels"], source=source, section=f"{sec}.labels"
            )
            if "labels" in entry
            else LabelsConfig()
        )
        aliases_override = (
            _validate_plot_aliases(
                entry["aliases"], source=source, section=f"{sec}.aliases"
            )
            if "aliases" in entry
            else {}
        )

        schema_cls = chart_schemas[kind_raw]
        merged_opts = _canonicalize_keys_for_schema(raw_defaults, schema_cls)
        alias_map = get_field_alias_map(schema_cls)
        for k, v in entry.items():
            if k in structural_keys:
                continue
            canonical_k = alias_map.get(k, k)
            if canonical_k != k and canonical_k in merged_opts:
                del merged_opts[canonical_k]
            merged_opts[k] = v

        typed_opts = parse_dataclass(schema_cls, merged_opts, source=source, section=sec)
        if typed_opts.figsize is not None:
            w, h = typed_opts.figsize
            if w <= 0 or h <= 0:
                raise ConfigError(
                    f"figsize width and height must be > 0, got [{w}, {h}].",
                    source=source,
                    section=f"{sec}.figsize",
                )

        parsed_plots.append(
            PlotDefinition(
                name=plot_name,
                kind=kind_raw,
                sql=sql_clean,
                tags=tags,
                subdir=subdir,
                options=typed_opts,
                series=series_overrides,
                stages=stage_overrides,
                labels=labels_override,
                aliases=aliases_override,
            )
        )

    return PlotsConfig(
        style=style_ref,
        out_dir=out_dir,
        tables_dir=tables_dir,
        defaults=dict(raw_defaults),
        plots=parsed_plots,
    )
