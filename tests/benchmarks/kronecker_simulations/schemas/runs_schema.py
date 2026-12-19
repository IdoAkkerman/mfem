"""Schema and sweep-expansion engine for ``configs/runs.<name>.toml``.

Zero domain fields (such as 'mesh', 'order', or 'prec') are hardcoded here.
Any parameter name works out of the box, and any file-path parameter can use
``[path_aliases.<param>]`` and ``[path_metadata.<param>.<alias>]``.
"""

from __future__ import annotations

import dataclasses
import difflib
import hashlib
import itertools
import json
import math
import re
from pathlib import Path
from typing import Any, Mapping

from ..config_parser import (
    ConfigError,
    load_toml_file,
    opt,
    parse_dataclass,
    resolve_config_path,
    validate_safe_name,
)
from .program_schema import ProgramConfig, ScalarValue, load_program_config

_RANGE_RE = re.compile(
    r"^(?P<start>[+-]?\d+(?:\.\d+)?)\.\.(?P<stop>[+-]?\d+(?:\.\d+)?)"
    r"(?::(?P<step>[+-]?\d+(?:\.\d+)?))?$"
)
_FUNC_RANGE_RE = re.compile(
    r"^(?P<func>log10|pow2)\((?P<inner>[^()]+)\)$"
)
_MAX_RANGE_ITEMS = 10_000


@dataclasses.dataclass(frozen=True)
class ExperimentConfig:
    """Execution settings under ``[experiment]``."""

    name: str = opt(
        validator=validate_safe_name,
        help="Short experiment name used in timestamped output folder names.",
    )
    executable: str = opt(
        required_non_empty=True,
        help="Path to the compiled benchmark binary.",
    )
    program: str | None = opt(
        None,
        help="Optional reference to configs/program.<name>.toml for presets, CLI allowlist, and SQL views.",
    )
    working_dir: str = opt(
        ".",
        required_non_empty=True,
        help="Working directory used when launching the executable and resolving relative path aliases.",
    )
    output_root: str = opt(
        "results",
        required_non_empty=True,
        help="Root directory where timestamped benchmark run folders are created.",
    )
    timeout_sec: float = opt(
        300.0,
        exclusive_min=0.0,
        help="Maximum wall-clock seconds allowed per single run before recording status='timeout'.",
    )
    env: dict[str, str] = opt(
        default_factory=dict,
        help="Environment variables injected into each benchmark subprocess (e.g. OMP_NUM_THREADS='1').",
    )
    metadata_keys: list[str] = opt(
        default_factory=list,
        help="Parameter keys stored as run metadata only (never passed as CLI flags).",
    )
    strict_cli: bool = opt(
        False,
        help="If true and program.cli.allowlist is non-empty, reject any CLI key outside the allowlist.",
    )
    required_metrics: list[str] = opt(
        default_factory=list,
        help="Optional list of metric/param/timing keys expected in successful JSON reports.",
    )


@dataclasses.dataclass(frozen=True)
class SweepConfig:
    """Cartesian parameter grid under ``[[sweeps]]``."""

    name: str = opt(
        validator=validate_safe_name,
        help="Unique sweep name recorded in run metadata.",
    )
    params: dict[str, Any] = opt(
        default_factory=dict,
        help="Parameter axes (scalars, lists, '@preset', or range shortcuts like '2..6:2', 'log10(-4..-10:-2)').",
    )
    exclude: list[dict[str, Any]] = opt(
        default_factory=list,
        help="Per-sweep exclusion rules; any combination matching all key/value pairs in a rule is skipped.",
    )


@dataclasses.dataclass(frozen=True)
class CaseConfig:
    """Explicit single-run entry under ``[[cases]]``."""

    name: str = opt(
        validator=validate_safe_name,
        help="Unique case label recorded in run metadata.",
    )
    params: dict[str, Any] = opt(
        default_factory=dict,
        help="Scalar parameters overriding [defaults] for this single run.",
    )


@dataclasses.dataclass(frozen=True)
class RunsConfig:
    """Top-level schema for ``configs/runs.<name>.toml``."""

    experiment: ExperimentConfig = opt(
        help="Experiment metadata, executable path, timeout, and subprocess environment.",
    )
    path_aliases: dict[str, dict[str, str]] = opt(
        default_factory=dict,
        help=(
            "Named file-path aliases grouped by parameter key, e.g. "
            "[path_aliases.mesh] square_affine = 'meshes/square.mesh'."
        ),
    )
    path_metadata: dict[str, dict[str, dict[str, ScalarValue]]] = opt(
        default_factory=dict,
        help=(
            "Optional metadata attached to a path alias (never passed to CLI), e.g. "
            "[path_metadata.mesh.square_affine] separable = true."
        ),
    )
    defaults: dict[str, ScalarValue] = opt(
        default_factory=dict,
        help="Default scalar parameters inherited by all [[sweeps]] and [[cases]].",
    )
    presets: dict[str, list[ScalarValue]] = opt(
        default_factory=dict,
        help="Inline named parameter lists (merged on top of program.presets).",
    )
    exclude: list[dict[str, Any]] = opt(
        default_factory=list,
        help="Global exclusion rules applied to every [[sweeps]] expansion.",
    )
    sweeps: list[SweepConfig] = opt(
        default_factory=list,
        help="Cartesian parameter sweeps.",
    )
    cases: list[CaseConfig] = opt(
        default_factory=list,
        help="Explicit one-off run cases.",
    )


@dataclasses.dataclass(frozen=True)
class RunCase:
    """Fully expanded, concrete single benchmark execution specification."""

    run_id: str
    sweep_name: str
    cli_params: dict[str, ScalarValue]
    metadata: dict[str, ScalarValue]
    resolved_paths: dict[str, str]


def _parse_numeric_range(
    expr: str, *, source: str, section: str
) -> list[int | float]:
    match = _RANGE_RE.match(expr.strip())
    if not match:
        raise ConfigError(f"Invalid range expression {expr!r}.", source=source, section=section)

    s_start, s_stop, s_step = match.group("start"), match.group("stop"), match.group("step")
    is_int = (
        "." not in s_start
        and "." not in s_stop
        and (s_step is None or "." not in s_step)
    )
    start: int | float = int(s_start) if is_int else float(s_start)
    stop: int | float = int(s_stop) if is_int else float(s_stop)

    if s_step is None:
        step: int | float = 1 if stop >= start else -1
    else:
        step = int(s_step) if is_int else float(s_step)

    if step == 0:
        raise ConfigError(
            f"Range step cannot be 0 in {expr!r}.", source=source, section=section
        )
    if (stop > start and step < 0) or (stop < start and step > 0):
        raise ConfigError(
            f"Range step sign {step} moves away from stop={stop} (start={start}) in {expr!r}.",
            source=source,
            section=section,
        )

    values: list[int | float] = []
    if is_int:
        cur = int(start)
        istep = int(step)
        istop = int(stop)
        while (cur <= istop) if istep > 0 else (cur >= istop):
            values.append(cur)
            if len(values) > _MAX_RANGE_ITEMS:
                raise ConfigError(
                    f"Range {expr!r} exceeds maximum {_MAX_RANGE_ITEMS} items.",
                    source=source,
                    section=section,
                )
            cur += istep
    else:
        fstart = float(start)
        fstop = float(stop)
        fstep = float(step)
        tol = abs(fstep) * 1e-9 + 1e-12
        idx = 0
        while True:
            cur_f = fstart + idx * fstep
            if (fstep > 0 and cur_f > fstop + tol) or (fstep < 0 and cur_f < fstop - tol):
                break
            values.append(round(cur_f, 12))
            if len(values) > _MAX_RANGE_ITEMS:
                raise ConfigError(
                    f"Range {expr!r} exceeds maximum {_MAX_RANGE_ITEMS} items.",
                    source=source,
                    section=section,
                )
            idx += 1

    if not values:
        raise ConfigError(f"Range {expr!r} produced 0 values.", source=source, section=section)
    return values


def expand_value_shortcut(
    raw: Any,
    presets: Mapping[str, list[ScalarValue]],
    *,
    source: str = "<runs>",
    section: str = "",
) -> list[ScalarValue]:
    """Expand a scalar, list, ``@preset``, or range shortcut into a concrete list."""
    if isinstance(raw, bool) or isinstance(raw, (int, float)):
        if isinstance(raw, float) and not math.isfinite(raw):
            raise ConfigError(
                f"Non-finite numeric value {raw!r}.", source=source, section=section
            )
        return [raw]

    if isinstance(raw, str):
        s = raw.strip()
        if s.startswith("@"):
            preset_name = s[1:]
            if preset_name not in presets:
                matches = difflib.get_close_matches(
                    preset_name, sorted(presets), n=2, cutoff=0.5
                )
                hint = f" Did you mean '@{matches[0]}'?" if matches else ""
                avail = ", ".join(sorted(presets)) or "(none defined)"
                raise ConfigError(
                    f"Unknown preset '@{preset_name}'.{hint} Available presets: {avail}.",
                    source=source,
                    section=section,
                )
            return list(presets[preset_name])

        func_match = _FUNC_RANGE_RE.match(s)
        if func_match:
            func = func_match.group("func")
            exps = _parse_numeric_range(
                func_match.group("inner"), source=source, section=section
            )
            if func == "log10":
                return [float(10.0 ** float(e)) for e in exps]
            out: list[ScalarValue] = []
            for e in exps:
                if isinstance(e, int) and e >= 0:
                    out.append(int(2 ** e))
                else:
                    out.append(float(2.0 ** float(e)))
            return out

        if _RANGE_RE.match(s):
            return list(_parse_numeric_range(s, source=source, section=section))

        return [raw]

    if isinstance(raw, list):
        if not raw:
            raise ConfigError(
                "Sweep parameter list must not be empty.", source=source, section=section
            )
        expanded: list[ScalarValue] = []
        for idx, item in enumerate(raw):
            if isinstance(item, list):
                raise ConfigError(
                    "Nested lists are not allowed in sweep parameter values.",
                    source=source,
                    section=f"{section}[{idx}]",
                )
            expanded.extend(
                expand_value_shortcut(
                    item, presets, source=source, section=f"{section}[{idx}]"
                )
            )
        return expanded

    raise ConfigError(
        f"Unsupported parameter value type {type(raw).__name__} ({raw!r}).",
        source=source,
        section=section,
    )


def _is_scalar(val: Any) -> bool:
    return isinstance(val, (bool, int, float, str))


def _validate_exclude_rules(
    rules: list[Any], *, source: str, section: str
) -> list[dict[str, Any]]:
    validated: list[dict[str, Any]] = []
    for idx, rule in enumerate(rules):
        rule_sec = f"{section}[{idx}]"
        if not isinstance(rule, Mapping) or not rule:
            raise ConfigError(
                "Exclude rule must be a non-empty table of key/value conditions.",
                source=source,
                section=rule_sec,
            )
        clean_rule: dict[str, Any] = {}
        for k, v in rule.items():
            if isinstance(v, list):
                if not v or not all(_is_scalar(x) for x in v):
                    raise ConfigError(
                        f"Exclude condition for {k!r} must be a non-empty list of scalars.",
                        source=source,
                        section=f"{rule_sec}.{k}",
                    )
                clean_rule[k] = list(v)
            elif _is_scalar(v):
                clean_rule[k] = v
            else:
                raise ConfigError(
                    f"Exclude condition for {k!r} must be a scalar or list of scalars.",
                    source=source,
                    section=f"{rule_sec}.{k}",
                )
        validated.append(clean_rule)
    return validated


def load_runs_config(
    path: str | Path,
    *,
    configs_dir: str | Path | None = None,
) -> tuple[RunsConfig, ProgramConfig | None]:
    """Load and validate ``runs.<name>.toml`` and its optional ``program.<name>.toml``."""
    cfg_path = Path(path)
    raw = load_toml_file(cfg_path)
    source = str(cfg_path)

    allowed_top = {
        "experiment",
        "path_aliases",
        "path_metadata",
        "defaults",
        "presets",
        "exclude",
        "sweeps",
        "cases",
    }
    for key in raw:
        if key not in allowed_top:
            matches = difflib.get_close_matches(key, sorted(allowed_top), n=2, cutoff=0.5)
            hint = f" Did you mean {matches[0]!r}?" if matches else ""
            raise ConfigError(f"Unknown top-level section {key!r}.{hint}", source=source)

    if "experiment" not in raw:
        raise ConfigError("Missing required [experiment] table.", source=source)
    experiment = parse_dataclass(
        ExperimentConfig, raw["experiment"], source=source, section="experiment"
    )

    @dataclasses.dataclass(frozen=True)
    class _AuxTables:
        path_aliases: dict[str, dict[str, str]] = opt(default_factory=dict)
        path_metadata: dict[str, dict[str, dict[str, ScalarValue]]] = opt(default_factory=dict)
        defaults: dict[str, ScalarValue] = opt(default_factory=dict)
        presets: dict[str, list[ScalarValue]] = opt(default_factory=dict)

    aux_raw = {
        k: raw[k]
        for k in ("path_aliases", "path_metadata", "defaults", "presets")
        if k in raw
    }
    aux = parse_dataclass(_AuxTables, aux_raw, source=source)

    for p_key, alias_dict in aux.path_metadata.items():
        known_aliases = aux.path_aliases.get(p_key, {})
        for alias_name in alias_dict:
            if alias_name not in known_aliases:
                raise ConfigError(
                    f"path_metadata references unknown alias {alias_name!r} for "
                    f"parameter {p_key!r} (not defined in [path_aliases.{p_key}]).",
                    source=source,
                    section=f"path_metadata.{p_key}.{alias_name}",
                )

    for preset_name, vals in aux.presets.items():
        if not vals:
            raise ConfigError(
                "Preset list must not be empty.",
                source=source,
                section=f"presets.{preset_name}",
            )

    raw_global_exclude = raw.get("exclude", [])
    if not isinstance(raw_global_exclude, list):
        raise ConfigError(
            "Top-level 'exclude' must be an array of tables ([[exclude]]).",
            source=source,
        )
    global_exclude = _validate_exclude_rules(
        raw_global_exclude, source=source, section="exclude"
    )

    raw_sweeps = raw.get("sweeps", [])
    if not isinstance(raw_sweeps, list):
        raise ConfigError("'sweeps' must be an array of tables ([[sweeps]]).", source=source)
    sweeps: list[SweepConfig] = []
    seen_names: set[str] = set()
    for idx, sw in enumerate(raw_sweeps):
        sec = f"sweeps[{idx}]"
        if not isinstance(sw, Mapping):
            raise ConfigError("Each sweep must be a table.", source=source, section=sec)
        if "name" not in sw or not isinstance(sw["name"], str):
            raise ConfigError("Sweep is missing required string 'name'.", source=source, section=sec)
        try:
            sw_name = validate_safe_name(sw["name"])
        except ValueError as exc:
            raise ConfigError(str(exc), source=source, section=f"{sec}.name") from exc
        if sw_name in seen_names:
            raise ConfigError(f"Duplicate sweep/case name {sw_name!r}.", source=source, section=sec)
        seen_names.add(sw_name)

        sw_excl_raw = sw.get("exclude", [])
        if not isinstance(sw_excl_raw, list):
            raise ConfigError(
                "Sweep 'exclude' must be an array of tables.",
                source=source,
                section=f"{sec}.exclude",
            )
        sw_excl = _validate_exclude_rules(sw_excl_raw, source=source, section=f"{sec}.exclude")

        sw_params = {k: v for k, v in sw.items() if k not in ("name", "exclude")}
        sweeps.append(SweepConfig(name=sw_name, params=sw_params, exclude=sw_excl))

    raw_cases = raw.get("cases", [])
    if not isinstance(raw_cases, list):
        raise ConfigError("'cases' must be an array of tables ([[cases]]).", source=source)
    cases: list[CaseConfig] = []
    for idx, cs in enumerate(raw_cases):
        sec = f"cases[{idx}]"
        if not isinstance(cs, Mapping):
            raise ConfigError("Each case must be a table.", source=source, section=sec)
        if "name" not in cs or not isinstance(cs["name"], str):
            raise ConfigError("Case is missing required string 'name'.", source=source, section=sec)
        try:
            cs_name = validate_safe_name(cs["name"])
        except ValueError as exc:
            raise ConfigError(str(exc), source=source, section=f"{sec}.name") from exc
        if cs_name in seen_names:
            raise ConfigError(f"Duplicate sweep/case name {cs_name!r}.", source=source, section=sec)
        seen_names.add(cs_name)

        cs_params: dict[str, ScalarValue] = {}
        for k, v in cs.items():
            if k == "name":
                continue
            if not _is_scalar(v):
                raise ConfigError(
                    f"Case parameter {k!r} must be a scalar (got {type(v).__name__}).",
                    source=source,
                    section=f"{sec}.{k}",
                )
            cs_params[k] = v
        cases.append(CaseConfig(name=cs_name, params=cs_params))

    if not sweeps and not cases:
        raise ConfigError(
            "Runs config must define at least one [[sweeps]] or [[cases]] entry.",
            source=source,
        )

    program_cfg: ProgramConfig | None = None
    if experiment.program is not None:
        search_dir = Path(configs_dir) if configs_dir is not None else cfg_path.parent
        prog_path = resolve_config_path(experiment.program, "program", search_dir)
        program_cfg = load_program_config(prog_path)

    runs_cfg = RunsConfig(
        experiment=experiment,
        path_aliases=aux.path_aliases,
        path_metadata=aux.path_metadata,
        defaults=aux.defaults,
        presets=aux.presets,
        exclude=global_exclude,
        sweeps=sweeps,
        cases=cases,
    )
    return runs_cfg, program_cfg


def _matches_rule(combined: Mapping[str, Any], rule: Mapping[str, Any]) -> bool:
    for k, expected in rule.items():
        if k not in combined:
            return False
        actual = combined[k]
        if isinstance(expected, list):
            if not any(
                (isinstance(actual, bool) == isinstance(item, bool)) and actual == item
                for item in expected
            ):
                return False
        else:
            if (isinstance(actual, bool) != isinstance(expected, bool)) or actual != expected:
                return False
    return True


def _make_run_id(sweep_name: str, cli_params: Mapping[str, ScalarValue]) -> str:
    canonical = json.dumps(
        sorted(cli_params.items()), separators=(",", ":"), ensure_ascii=True
    )
    digest = hashlib.sha256(canonical.encode("utf-8")).hexdigest()[:8]
    return f"{sweep_name}__{digest}"


def expand_runs_config(
    runs_cfg: RunsConfig,
    program_cfg: ProgramConfig | None = None,
    *,
    source: str = "<runs>",
) -> list[RunCase]:
    """Expand all sweeps and explicit cases into deduplicated RunCase objects."""
    merged_presets: dict[str, list[ScalarValue]] = {}
    if program_cfg is not None:
        merged_presets.update(program_cfg.presets)
    merged_presets.update(runs_cfg.presets)

    meta_key_set = set(runs_cfg.experiment.metadata_keys)
    allowlist = (
        set(program_cfg.cli.allowlist)
        if (
            program_cfg is not None
            and runs_cfg.experiment.strict_cli
            and program_cfg.cli.allowlist
        )
        else None
    )

    def _build_case(
        sweep_name: str,
        raw_combo: Mapping[str, ScalarValue],
        excl_rules: list[dict[str, Any]],
        section: str,
    ) -> RunCase | None:
        cli_params: dict[str, ScalarValue] = {}
        metadata: dict[str, ScalarValue] = {"sweep_name": sweep_name}
        resolved_paths: dict[str, str] = {}

        for k, v in raw_combo.items():
            if k in meta_key_set:
                metadata[k] = v
                continue
            if k in runs_cfg.path_aliases and isinstance(v, str):
                aliases_for_k = runs_cfg.path_aliases[k]
                if v in aliases_for_k:
                    rel_path = aliases_for_k[v]
                    cli_params[k] = rel_path
                    resolved_paths[k] = rel_path
                    metadata.setdefault(f"{k}_name", v)
                    extra_meta = runs_cfg.path_metadata.get(k, {}).get(v, {})
                    for mk, mv in extra_meta.items():
                        metadata.setdefault(mk, mv)
                    continue
            cli_params[k] = v

        combined: dict[str, Any] = {**cli_params, **metadata}
        for rule in runs_cfg.exclude:
            if _matches_rule(combined, rule):
                return None
        for rule in excl_rules:
            if _matches_rule(combined, rule):
                return None

        if allowlist is not None:
            for k in cli_params:
                if k not in allowlist:
                    matches = difflib.get_close_matches(k, sorted(allowlist), n=2, cutoff=0.5)
                    hint = f" Did you mean {matches[0]!r}?" if matches else ""
                    raise ConfigError(
                        f"CLI parameter {k!r} is not in program.cli.allowlist.{hint}",
                        source=source,
                        section=section,
                    )

        return RunCase(
            run_id=_make_run_id(sweep_name, cli_params),
            sweep_name=sweep_name,
            cli_params=cli_params,
            metadata=metadata,
            resolved_paths=resolved_paths,
        )

    results: list[RunCase] = []
    seen_cli_sig: dict[str, RunCase] = {}

    def _register(case: RunCase | None, section: str) -> None:
        if case is None:
            return
        sig = json.dumps(
            sorted(case.cli_params.items()), separators=(",", ":"), ensure_ascii=True
        )
        prev = seen_cli_sig.get(sig)
        if prev is not None:
            prev_meta = {k: v for k, v in prev.metadata.items() if k != "sweep_name"}
            curr_meta = {k: v for k, v in case.metadata.items() if k != "sweep_name"}
            if prev_meta != curr_meta:
                raise ConfigError(
                    f"Conflicting duplicate CLI parameters between {prev.sweep_name!r} "
                    f"and {case.sweep_name!r}: metadata {prev_meta!r} != {curr_meta!r}.",
                    source=source,
                    section=section,
                )
            return
        seen_cli_sig[sig] = case
        results.append(case)

    for sw in runs_cfg.sweeps:
        sec = f"sweeps.{sw.name}"
        merged: dict[str, Any] = dict(runs_cfg.defaults)
        merged.update(sw.params)
        keys = list(merged.keys())
        expanded_axes = [
            expand_value_shortcut(
                merged[k], merged_presets, source=source, section=f"{sec}.{k}"
            )
            for k in keys
        ]
        for values in itertools.product(*expanded_axes):
            combo = dict(zip(keys, values))
            _register(_build_case(sw.name, combo, sw.exclude, sec), sec)

    for cs in runs_cfg.cases:
        sec = f"cases.{cs.name}"
        merged_case: dict[str, ScalarValue] = dict(runs_cfg.defaults)
        merged_case.update(cs.params)
        _register(_build_case(cs.name, merged_case, [], sec), sec)

    return results
