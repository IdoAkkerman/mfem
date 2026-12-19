"""Live exhaustive Markdown reference generator for all TOML configuration files.

Introspects the live dataclasses from ``ConfigParser``, constants and global
``[aliases]`` from ``StyleConfig``, and every registered ``ChartPlugin`` in
``renderers.registry``. Whenever you add a new option, alias, or chart type,
re-running ``--generate-docs`` updates all reference files automatically.
"""

from __future__ import annotations

from pathlib import Path
from typing import Iterable

from .config_parser import FieldDoc, describe_schema
from .renderers.registry import (
    ChartPlugin,
    LineRule,
    list_chart_plugins,
    register_builtin_charts,
)
from .schemas.program_schema import ProgramCliConfig, ProgramConfig
from .schemas.runs_schema import CaseConfig, ExperimentConfig, RunsConfig, SweepConfig
from .schemas.style_schema import (
    GRID_MODES,
    LEGEND_LOCATIONS,
    LINESTYLES,
    MARKERS,
    NAMED_COLORS,
    PALETTES,
    THEME_PRESETS,
    LabelsConfig,
    SeriesStyleConfig,
    StageStyleConfig,
    StyleConfig,
    ThemeConfig,
)


def _md_escape(text: str) -> str:
    return text.replace("|", "\\|").replace("\n", " ")


def _render_field_table(fields: Iterable[FieldDoc]) -> str:
    lines = [
        "| Key | Aliases | Type | Required / Default | Constraints | Description |",
        "|---|---|---|---|---|---|",
    ]
    for f in fields:
        aliases_str = (
            ", ".join(f"`{a}`" for a in f.aliases) if f.aliases else "--"
        )
        req_def = (
            "**required**"
            if f.required
            else f"`{_md_escape(f.default_repr or 'None')}`"
        )
        constraints_parts: list[str] = []
        if f.choices:
            constraints_parts.append(
                "choices: " + ", ".join(f"`{c!r}`" for c in f.choices)
            )
        if f.bounds:
            constraints_parts.append(f.bounds)
        constraints = "; ".join(constraints_parts) if constraints_parts else "--"
        lines.append(
            f"| `{f.name}` | {aliases_str} | `{_md_escape(f.type_str)}` "
            f"| {req_def} | {_md_escape(constraints)} | {_md_escape(f.help)} |"
        )
    return "\n".join(lines)


def _render_global_aliases_section(style_cfg: StyleConfig | None) -> list[str]:
    lines = [
        "## Active Argument & Column Display Aliases (`[aliases]`)",
        "",
        "Aliases map raw CLI argument names or SQL column names (e.g. `p`, `num_free_dofs`) "
        "to publication-ready labels used automatically on graph axes and titles whenever "
        "`xlabel` / `ylabel` are omitted.",
        "",
    ]
    if style_cfg is not None and style_cfg.aliases:
        lines.append("| Argument / Column | Display Alias |")
        lines.append("|---|---|")
        for arg_name in sorted(style_cfg.aliases):
            lines.append(
                f"| `{_md_escape(arg_name)}` | {_md_escape(style_cfg.aliases[arg_name])} |"
            )
    else:
        lines.append("_No global aliases defined in the active style file._")
    lines.append("")
    return lines


def generate_runs_doc() -> str:
    """Generate exhaustive reference documentation for ``configs/runs.<name>.toml``."""
    sections = [
        "# `runs.<name>.toml` Reference",
        "",
        "> Auto-generated from live `kronecker_simulations` schemas. Do not edit by hand.",
        "",
        "## Top-Level Sections",
        "",
        _render_field_table(describe_schema(RunsConfig)),
        "",
        "## `[experiment]` Settings",
        "",
        _render_field_table(describe_schema(ExperimentConfig)),
        "",
        "## `[[sweeps]]` Schema",
        "",
        "Any extra keys placed inside a `[[sweeps]]` table become sweep axes "
        "(scalars, lists, range shortcuts, or `@preset` references).",
        "",
        _render_field_table(describe_schema(SweepConfig)),
        "",
        "## `[[cases]]` Schema",
        "",
        "Explicit single-run overrides (all extra keys must be scalars).",
        "",
        _render_field_table(describe_schema(CaseConfig)),
        "",
        "## Value Shortcuts",
        "",
        "| Syntax | Example | Expanded Values |",
        "|---|---|---|",
        "| Integer / float range | `\"2..6:2\"` | `[2, 4, 6]` |",
        "| Descending range | `\"6..2:-2\"` | `[6, 4, 2]` |",
        "| Powers of 10 | `\"log10(-4..-10:-2)\"` | `[1e-4, 1e-6, 1e-8, 1e-10]` |",
        "| Powers of 2 | `\"pow2(2..4)\"` | `[4, 8, 16]` |",
        "| Named preset | `\"@orders_even\"` | Expands from `[presets]` or `program.<name>.toml` |",
        "",
    ]
    return "\n".join(sections)


def generate_program_doc() -> str:
    """Generate exhaustive reference documentation for ``configs/program.<name>.toml``."""
    sections = [
        "# `program.<name>.toml` Reference",
        "",
        "> Auto-generated from live `kronecker_simulations` schemas. Do not edit by hand.",
        "",
        "Optional shared config keeping binary-specific CLI conventions, presets, "
        "and derived SQL views out of Python code.",
        "",
        "## Top-Level Sections",
        "",
        _render_field_table(describe_schema(ProgramConfig)),
        "",
        "## `[cli]` Settings",
        "",
        _render_field_table(describe_schema(ProgramCliConfig)),
        "",
    ]
    return "\n".join(sections)


def generate_style_doc(style_cfg: StyleConfig | None = None) -> str:
    """Generate exhaustive reference documentation for ``configs/style.*.toml``."""
    sections = [
        "# `style.global.toml` & `style.<name>.toml` Reference",
        "",
        "> Auto-generated from live `kronecker_simulations` schemas. Do not edit by hand.",
        "",
        "If a `plots.<name>.toml` omits `style = \"...\"`, `configs/style.global.toml` "
        "is loaded automatically. Per-plot overrides always take precedence over the style file.",
        "",
        "## Top-Level Sections",
        "",
        _render_field_table(describe_schema(StyleConfig)),
        "",
        "## `[theme]` Settings",
        "",
        _render_field_table(describe_schema(ThemeConfig)),
        "",
        "## `[series.<name>]` Options",
        "",
        _render_field_table(describe_schema(SeriesStyleConfig)),
        "",
        "## `[stages.<name>]` Options",
        "",
        _render_field_table(describe_schema(StageStyleConfig)),
        "",
        "## `[labels.*]` Maps",
        "",
        _render_field_table(describe_schema(LabelsConfig)),
        "",
        *_render_global_aliases_section(style_cfg),
        "## Supported Style Tokens",
        "",
        f"- **Theme presets:** {', '.join(f'`{p}`' for p in THEME_PRESETS)}",
        f"- **Grid modes:** {', '.join(f'`{g}`' for g in GRID_MODES)}",
        f"- **Legend locations:** {', '.join(f'`{l}`' for l in LEGEND_LOCATIONS)}",
        f"- **Markers:** {', '.join(f'`{m}`' for m in MARKERS)}",
        "",
        "### Linestyles",
        "",
        "| Token | Meaning |",
        "|---|---|",
        *[f"| `{k}` | {v} |" for k, v in LINESTYLES.items()],
        "",
        "### Named Colors",
        "",
        "| Name | Hex |",
        "|---|---|",
        *[f"| `{k}` | `{v}` |" for k, v in sorted(NAMED_COLORS.items())],
        "",
        "### Built-In Palettes",
        "",
        "| Palette | Hex Cycle |",
        "|---|---|",
        *[
            f"| `{k}` | {', '.join(f'`{c}`' for c in vals)} |"
            for k, vals in sorted(PALETTES.items())
        ],
        "",
    ]
    return "\n".join(sections)


def _render_plugin_section(plugin: ChartPlugin) -> str:
    c = plugin.contract
    req = ", ".join(f"`{col}`" for col in c.required)
    opt_cols = ", ".join(f"`{col}`" for col in c.optional) if c.optional else "--"
    uniq = ", ".join(f"`{col}`" for col in c.unique_keys) if c.unique_keys else "--"
    fmts = ", ".join(f"`.{f}`" for f in plugin.output_formats)
    target_dir = "`tables_dir`" if plugin.is_table else "`out_dir`"

    lines = [
        f"## Chart Kind: `\"{plugin.kind}\"`",
        "",
        plugin.description or f"Chart plugin `{plugin.kind}`.",
        "",
        "### SQL Input Contract & Outputs",
        "",
        f"- **Required SQL columns:** {req}",
        f"- **Optional SQL columns:** {opt_cols}",
        f"- **Uniqueness key:** {uniq}",
        f"- **Output target:** {target_dir} ({fmts})",
        "- **Column order:** Strictly order-independent (matched by column name).",
        "",
        "### Supported TOML Options",
        "",
        _render_field_table(describe_schema(plugin.options_cls)),
        "",
    ]
    return "\n".join(lines)


def generate_plots_doc(style_cfg: StyleConfig | None = None) -> str:
    """Generate exhaustive reference documentation for ``configs/plots.<name>.toml``."""
    register_builtin_charts()
    plugins = list_chart_plugins()

    sections = [
        "# `plots.<name>.toml` Reference",
        "",
        "> Auto-generated from live `kronecker_simulations` schemas and registered chart plugins. Do not edit by hand.",
        "",
        "## Top-Level Keys",
        "",
        "| Key | Type | Default | Description |",
        "|---|---|---|---|",
        "| `style` | `str \\| optional` | `style.global.toml` | Style file name (e.g. `'slides'` -> `configs/style.slides.toml`). |",
        "| `out_dir` | `str` | `'plots'` | Relative output folder for figure charts. |",
        "| `tables_dir` | `str` | `'tables'` | Relative output folder for table charts. |",
        "| `[defaults]` | `table` | `{}` | Default chart options inherited by matching `[[plots]]` entries. |",
        "| `[[plots]]` | `list[table]` | **required** | One or more chart definitions (`name`, `kind`, `sql`, options, overrides). |",
        "",
        "## Registered Chart Kinds",
        "",
        "| Kind | Output Formats | Required SQL Columns | Summary |",
        "|---|---|---|---|",
        *[
            f"| `{p.kind}` | {', '.join(f'`.{f}`' for f in p.output_formats)} "
            f"| {', '.join(f'`{c}`' for c in p.contract.required)} "
            f"| {_md_escape(p.description)} |"
            for p in plugins
        ],
        "",
        "## Reference Line Rule (`hlines` / `vlines` item schema)",
        "",
        _render_field_table(describe_schema(LineRule)),
        "",
        *_render_global_aliases_section(style_cfg),
    ]
    for plugin in plugins:
        sections.append(_render_plugin_section(plugin))
    return "\n".join(sections)


def generate_all_docs(style_cfg: StyleConfig | None = None) -> dict[str, str]:
    """Return ``{filename: markdown_text}`` for all 4 TOML configuration types."""
    return {
        "RUNS_TOML.md": generate_runs_doc(),
        "PROGRAM_TOML.md": generate_program_doc(),
        "STYLE_TOML.md": generate_style_doc(style_cfg),
        "PLOTS_TOML.md": generate_plots_doc(style_cfg),
    }


def write_all_docs(
    docs_dir: str | Path, style_cfg: StyleConfig | None = None
) -> list[Path]:
    """Write all auto-generated Markdown reference files to ``docs_dir``."""
    out_dir = Path(docs_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    for fname, content in generate_all_docs(style_cfg).items():
        path = out_dir / fname
        path.write_text(content, encoding="utf-8")
        written.append(path)
    return written
