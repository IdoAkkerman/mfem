"""Schema for optional ``configs/program.<name>.toml``.

This is the single optional place where binary-specific details live—keeping
all Python runner and database code 100% hardcode-free:
  - ``[cli]``: flag names for output JSON, run ID, quiet mode, and optional allowlist.
  - ``[presets]``: reusable parameter lists referenced via ``"@preset_name"``.
  - ``[views]``: named read-only SQL views automatically created in ``results.db``.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path

from ..config_parser import (
    ConfigError,
    load_toml_file,
    opt,
    parse_dataclass,
    validate_readonly_sql,
    validate_safe_name,
)

ScalarValue = int | float | bool | str


@dataclasses.dataclass(frozen=True)
class ProgramCliConfig:
    """CLI conventions for the benchmark executable under ``[cli]``."""

    out_file_flag: str = opt(
        "--out-file",
        required_non_empty=True,
        help="Flag passed to the binary for the JSON output destination path.",
    )
    run_id_flag: str | None = opt(
        "--run-id",
        help="Optional flag for passing the deterministic run_id (set null to omit).",
    )
    quiet_flag: str | None = opt(
        "--quiet",
        help="Optional flag passed to suppress stdout noise (set null to omit).",
    )
    flag_prefix: str = opt(
        "--",
        required_non_empty=True,
        help="Prefix prepended to kebab-case CLI parameter names.",
    )
    bool_negation_prefix: str = opt(
        "--no-",
        required_non_empty=True,
        help="Prefix used when a boolean parameter is false.",
    )
    allowlist: list[str] = opt(
        default_factory=list,
        help=(
            "Optional list of permitted CLI parameter keys. Enforced when "
            "experiment.strict_cli = true."
        ),
    )


@dataclasses.dataclass(frozen=True)
class ProgramConfig:
    """Top-level schema for ``configs/program.<name>.toml``."""

    cli: ProgramCliConfig = opt(
        default_factory=ProgramCliConfig,
        help="Executable CLI flag conventions and optional allowlist.",
    )
    presets: dict[str, list[ScalarValue]] = opt(
        default_factory=dict,
        help="Named reusable parameter lists (referenced as '@preset_name' in runs TOML).",
    )
    views: dict[str, str] = opt(
        default_factory=dict,
        help="Derived SQL SELECT views automatically attached by DatabaseCatalog.",
    )


def load_program_config(path: str | Path) -> ProgramConfig:
    """Load and strictly validate a ``program.<name>.toml`` file."""
    cfg_path = Path(path)
    raw = load_toml_file(cfg_path)
    cfg = parse_dataclass(ProgramConfig, raw, source=str(cfg_path))

    for preset_name, values in cfg.presets.items():
        try:
            validate_safe_name(preset_name)
        except ValueError as exc:
            raise ConfigError(
                str(exc), source=str(cfg_path), section=f"presets.{preset_name}"
            ) from exc
        if not values:
            raise ConfigError(
                "Preset list must not be empty.",
                source=str(cfg_path),
                section=f"presets.{preset_name}",
            )

    for view_name, sql in cfg.views.items():
        try:
            validate_safe_name(view_name)
            validate_readonly_sql(sql)
        except ValueError as exc:
            raise ConfigError(
                str(exc), source=str(cfg_path), section=f"views.{view_name}"
            ) from exc

    return cfg
