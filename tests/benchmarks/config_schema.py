"""Stage 1: runs.toml schema parsing, api_spec.toml validation, shortcut expansion, and CLI building."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
from typing import Any

try:
    import tomllib
except ModuleNotFoundError:  # pragma: no cover - Python 3.10 fallback
    import tomli as tomllib  # type: ignore[no-redef]

try:
    from .api_spec import (
        ApiSpec,
        DEFAULT_API_SPEC_PATH,
        expand_numeric_shortcut,
        load_api_spec,
        validate_cli_combination,
        validate_cli_param_value,
    )
except ImportError:  # pragma: no cover - direct script execution
    from api_spec import (  # type: ignore[no-redef]
        ApiSpec,
        DEFAULT_API_SPEC_PATH,
        expand_numeric_shortcut,
        load_api_spec,
        validate_cli_combination,
        validate_cli_param_value,
    )


ALLOWED_TOP_LEVEL_KEYS = frozenset(
    {"experiment", "meshes", "mesh_metadata", "defaults", "sweeps", "cases"}
)
REQUIRED_EXPERIMENT_KEYS = frozenset(
    {
        "name",
        "executable",
        "working_dir",
        "output_root",
        "timeout_sec",
        "openblas_threads",
        "omp_threads",
    }
)
OPTIONAL_EXPERIMENT_KEYS = frozenset(
    {
        "metadata_keys",
        "cli_allowlist",
        "required_json_fields",
        "strict_required_fields",
        "api_spec",
    }
)
RESERVED_PARAM_KEYS = frozenset({"out_file", "run_id", "quiet", "sweep_name"})
ALWAYS_METADATA_KEYS = frozenset({"mesh_name", "sweep_name"})

SWEEP_AXIS_PRIORITY = (
    "mesh",
    "mesh_name",
    "problem",
    "ref_strategy",
    "continuity",
    "distortion",
    "order",
    "ref_levels",
    "assembly",
    "solver",
    "prec",
)
RUN_ID_PREFIX_KEYS = (
    "mesh_name",
    "ref_strategy",
    "continuity",
    "distortion",
    "ref_levels",
    "order",
    "assembly",
    "solver",
    "prec",
)
METADATA_KEY_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")
SANITIZE_TOKEN_RE = re.compile(r"[^A-Za-z0-9._-]+")


@dataclass(frozen=True)
class ExperimentConfig:
    name: str
    executable: str
    working_dir: str
    output_root: str
    timeout_sec: float
    openblas_threads: int
    omp_threads: int
    metadata_keys: tuple[str, ...]
    cli_allowlist: tuple[str, ...] | None
    required_json_fields: tuple[str, ...]
    strict_required_fields: bool
    api_spec: str | None = None


@dataclass(frozen=True)
class RunSpec:
    sweep_name: str
    cli_params: dict[str, Any]
    meta_params: dict[str, Any]
    run_id: str

    @property
    def all_params(self) -> dict[str, Any]:
        return {**self.cli_params, **self.meta_params}


@dataclass(frozen=True)
class BenchmarkPlan:
    experiment: ExperimentConfig
    meshes: dict[str, str]
    mesh_metadata: dict[str, dict[str, Any]]
    runs: list[RunSpec]
    excluded_count: int
    source_path: Path
    varying_keys: list[str]


def _validate_non_empty_str(val: Any, context: str) -> str:
    if not isinstance(val, str) or not val.strip():
        raise ValueError(f"{context} must be a non-empty string (got {val!r}).")
    return val.strip()


def _validate_pos_int(val: Any, context: str) -> int:
    if isinstance(val, bool) or not isinstance(val, int) or val < 1:
        raise ValueError(f"{context} must be an integer >= 1 (got {val!r}).")
    return val


def _validate_pos_float(val: Any, context: str) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise ValueError(f"{context} must be a finite float > 0 (got {val!r}).")
    fval = float(val)
    if not math.isfinite(fval) or fval <= 0.0:
        raise ValueError(f"{context} must be a finite float > 0 (got {val!r}).")
    return fval


def _validate_scalar(val: Any, context: str) -> Any:
    if isinstance(val, bool):
        return val
    if isinstance(val, int):
        return val
    if isinstance(val, float):
        if not math.isfinite(val):
            raise ValueError(f"{context} must be a finite float (got {val!r}).")
        return val
    if isinstance(val, str):
        stripped = val.strip()
        if not stripped:
            raise ValueError(f"{context} must be a non-empty string.")
        return stripped
    raise ValueError(
        f"{context} must be a scalar (bool, int, finite float, or non-empty str); "
        f"got {type(val).__name__}: {val!r}."
    )


def _validate_str_list(val: Any, context: str) -> tuple[str, ...]:
    if not isinstance(val, list):
        raise ValueError(f"{context} must be a list of non-empty strings.")
    out: list[str] = []
    for i, item in enumerate(val):
        out.append(_validate_non_empty_str(item, f"{context}[{i}]"))
    return tuple(out)


def _strict_scalar_eq(a: Any, b: Any) -> bool:
    if isinstance(a, bool) or isinstance(b, bool):
        return type(a) is type(b) and a == b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return math.isclose(float(a), float(b), rel_tol=1e-12, abs_tol=0.0)
    return a == b


def _parse_experiment(raw_exp: Any) -> ExperimentConfig:
    if not isinstance(raw_exp, dict):
        raise ValueError("Missing or invalid [experiment] table.")

    allowed = REQUIRED_EXPERIMENT_KEYS | OPTIONAL_EXPERIMENT_KEYS
    unknown = sorted(set(raw_exp.keys()) - allowed)
    if unknown:
        raise ValueError(
            f"Unknown key(s) in [experiment]: {', '.join(unknown)}. "
            f"Allowed keys: {', '.join(sorted(allowed))}."
        )
    missing = sorted(REQUIRED_EXPERIMENT_KEYS - set(raw_exp.keys()))
    if missing:
        raise ValueError(f"Missing required key(s) in [experiment]: {', '.join(missing)}.")

    raw_meta_keys = raw_exp.get("metadata_keys", ["mesh_name", "sweep_name"])
    meta_list = list(_validate_str_list(raw_meta_keys, "[experiment].metadata_keys"))
    forbidden_meta = sorted(
        set(meta_list) & {"mesh", "out_file", "run_id", "quiet"}
    )
    if forbidden_meta:
        raise ValueError(
            f"[experiment].metadata_keys cannot include CLI-required/reserved key(s): "
            f"{', '.join(forbidden_meta)}."
        )
    for k in ("mesh_name", "sweep_name"):
        if k not in meta_list:
            meta_list.append(k)

    raw_allowlist = raw_exp.get("cli_allowlist")
    cli_allowlist: tuple[str, ...] | None = None
    if raw_allowlist is not None:
        allow_t = _validate_str_list(raw_allowlist, "[experiment].cli_allowlist")
        cli_allowlist = allow_t if len(allow_t) > 0 else None

    raw_req_fields = raw_exp.get("required_json_fields", [])
    req_fields = _validate_str_list(raw_req_fields, "[experiment].required_json_fields")

    strict_req = raw_exp.get("strict_required_fields", False)
    if not isinstance(strict_req, bool):
        raise ValueError("[experiment].strict_required_fields must be a boolean.")

    api_spec_val = raw_exp.get("api_spec")
    api_spec_str: str | None = None
    if api_spec_val is not None:
        api_spec_str = _validate_non_empty_str(api_spec_val, "[experiment].api_spec")

    return ExperimentConfig(
        name=_validate_non_empty_str(raw_exp["name"], "[experiment].name"),
        executable=_validate_non_empty_str(
            raw_exp["executable"], "[experiment].executable"
        ),
        working_dir=_validate_non_empty_str(
            raw_exp["working_dir"], "[experiment].working_dir"
        ),
        output_root=_validate_non_empty_str(
            raw_exp["output_root"], "[experiment].output_root"
        ),
        timeout_sec=_validate_pos_float(
            raw_exp["timeout_sec"], "[experiment].timeout_sec"
        ),
        openblas_threads=_validate_pos_int(
            raw_exp["openblas_threads"], "[experiment].openblas_threads"
        ),
        omp_threads=_validate_pos_int(
            raw_exp["omp_threads"], "[experiment].omp_threads"
        ),
        metadata_keys=tuple(meta_list),
        cli_allowlist=cli_allowlist,
        required_json_fields=req_fields,
        strict_required_fields=strict_req,
        api_spec=api_spec_str,
    )


def _parse_meshes(raw_meshes: Any) -> dict[str, str]:
    if raw_meshes is None:
        return {}
    if not isinstance(raw_meshes, dict):
        raise ValueError("[meshes] must be a table mapping alias -> mesh_path.")
    meshes: dict[str, str] = {}
    for alias, path_val in raw_meshes.items():
        alias_s = _validate_non_empty_str(alias, "[meshes] alias")
        meshes[alias_s] = _validate_non_empty_str(path_val, f"[meshes].{alias_s}")
    return meshes


def _parse_mesh_metadata(
    raw_mm: Any, meshes: dict[str, str]
) -> dict[str, dict[str, Any]]:
    if raw_mm is None:
        return {}
    if not isinstance(raw_mm, dict):
        raise ValueError("[mesh_metadata] must be a table of tables.")
    out: dict[str, dict[str, Any]] = {}
    for alias, entry in raw_mm.items():
        if meshes and alias not in meshes:
            raise ValueError(
                f"[mesh_metadata.{alias}] references unknown mesh alias '{alias}' "
                f"(defined aliases: {sorted(meshes)})."
            )
        if not isinstance(entry, dict):
            raise ValueError(f"[mesh_metadata.{alias}] must be a table.")
        cleaned: dict[str, Any] = {}
        for k, v in entry.items():
            if not METADATA_KEY_RE.match(k):
                raise ValueError(
                    f"[mesh_metadata.{alias}].{k}: invalid metadata key "
                    f"(must match ^[A-Za-z][A-Za-z0-9_]*$)."
                )
            if k in RESERVED_PARAM_KEYS or k == "mesh":
                raise ValueError(
                    f"[mesh_metadata.{alias}].{k}: reserved/CLI-required key cannot be used."
                )
            cleaned[k] = _validate_scalar(v, f"[mesh_metadata.{alias}].{k}")
        out[alias] = cleaned
    return out


def _check_reserved_keys(mapping: dict[str, Any], context: str) -> None:
    bad = sorted(set(mapping.keys()) & RESERVED_PARAM_KEYS)
    if bad:
        raise ValueError(
            f"{context} contains reserved parameter key(s): {', '.join(bad)}."
        )


def _expand_axis_values(
    key: str, raw_val: Any, context: str, api_spec: ApiSpec | None
) -> list[Any]:
    """Expand a sweep axis value (scalar, list, or numeric/@preset shortcut) into scalars."""
    if isinstance(raw_val, list):
        if not raw_val:
            raise ValueError(f"{context}.{key} cannot be an empty list.")
        expanded: list[Any] = []
        for idx, item in enumerate(raw_val):
            sc = _validate_scalar(item, f"{context}.{key}[{idx}]")
            sub = expand_numeric_shortcut(sc, api_spec) if isinstance(sc, str) else None
            if sub is not None:
                expanded.extend(
                    _validate_scalar(x, f"{context}.{key}[{idx}]") for x in sub
                )
            else:
                expanded.append(sc)
        return expanded

    sc = _validate_scalar(raw_val, f"{context}.{key}")
    sub = expand_numeric_shortcut(sc, api_spec) if isinstance(sc, str) else None
    if sub is not None:
        return [_validate_scalar(x, f"{context}.{key}") for x in sub]
    return [sc]


def _axis_sort_key(key: str) -> tuple[int, str]:
    try:
        return (SWEEP_AXIS_PRIORITY.index(key), key)
    except ValueError:
        return (len(SWEEP_AXIS_PRIORITY), key)


def _parse_excludes(raw_excl: Any, context: str) -> list[dict[str, Any]]:
    if raw_excl is None:
        return []
    if not isinstance(raw_excl, list):
        raise ValueError(f"{context}.exclude must be a list of tables.")
    rules: list[dict[str, Any]] = []
    for i, rule in enumerate(raw_excl):
        if not isinstance(rule, dict) or not rule:
            raise ValueError(f"{context}.exclude[{i}] must be a non-empty table.")
        _check_reserved_keys(rule, f"{context}.exclude[{i}]")
        cleaned = {
            k: _validate_scalar(v, f"{context}.exclude[{i}].{k}")
            for k, v in rule.items()
        }
        rules.append(cleaned)
    return rules


def _matches_exclude(
    rule: dict[str, Any],
    merged_raw: dict[str, Any],
    raw_mesh_alias: str | None,
    resolved_mesh_path: str | None,
    mesh_name_val: str | None,
) -> bool:
    for k, expected in rule.items():
        if k in {"mesh", "mesh_name"}:
            candidates = [
                c
                for c in (
                    merged_raw.get("mesh"),
                    raw_mesh_alias,
                    resolved_mesh_path,
                    mesh_name_val,
                )
                if c is not None
            ]
            if not any(_strict_scalar_eq(c, expected) for c in candidates):
                return False
        else:
            if k not in merged_raw or not _strict_scalar_eq(merged_raw[k], expected):
                return False
    return True


def _format_id_token(key: str, val: Any) -> str:
    if isinstance(val, bool):
        raw = f"{key}_{'true' if val else 'false'}"
    elif key == "ref_levels":
        raw = f"r{val}"
    elif key == "order":
        raw = f"p{val}"
    elif key == "distortion":
        raw = f"d{val}"
    else:
        raw = str(val)
    return SANITIZE_TOKEN_RE.sub("_", raw).strip("_")


def compute_run_id(cli_params: dict[str, Any], meta_params: dict[str, Any]) -> str:
    """Compute a deterministic, human-readable run_id with 8-char SHA-256 suffix."""
    payload = {**cli_params, **meta_params}
    payload.pop("sweep_name", None)
    canonical = json.dumps(
        payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    )
    hash8 = hashlib.sha256(canonical.encode("ascii")).hexdigest()[:8]

    tokens: list[str] = []
    for k in RUN_ID_PREFIX_KEYS:
        if k in payload and payload[k] is not None:
            tok = _format_id_token(k, payload[k])
            if tok:
                tokens.append(tok)

    prefix = "_".join(tokens)[:120].strip("_")
    if not prefix:
        prefix = "run"
    return f"{prefix}__{hash8}"


def _resolve_and_route_run(
    sweep_name: str,
    default_params: dict[str, Any],
    override_params: dict[str, Any],
    meshes: dict[str, str],
    mesh_metadata: dict[str, dict[str, Any]],
    meta_key_set: frozenset[str],
    cli_allowlist: frozenset[str] | None,
    api_spec: ApiSpec | None,
    excludes: list[dict[str, Any]],
    context: str,
) -> RunSpec | None:
    # Resolve mesh alias first (explicit override > defaults)
    raw_mesh_val = override_params.get("mesh", default_params.get("mesh"))
    raw_mesh_alias: str | None = None
    resolved_mesh_path: str | None = None
    attached_mesh_meta: dict[str, Any] = {}

    if raw_mesh_val is not None:
        if not isinstance(raw_mesh_val, str):
            raise ValueError(f"{context}: 'mesh' must be a string (got {raw_mesh_val!r}).")
        if meshes:
            if raw_mesh_val not in meshes:
                raise ValueError(
                    f"{context}: unknown mesh alias '{raw_mesh_val}'. "
                    f"Defined [meshes] aliases: {sorted(meshes)}."
                )
            raw_mesh_alias = raw_mesh_val
            resolved_mesh_path = meshes[raw_mesh_val]
            attached_mesh_meta = dict(mesh_metadata.get(raw_mesh_alias, {}))
        else:
            resolved_mesh_path = raw_mesh_val
            if raw_mesh_val in mesh_metadata:
                raw_mesh_alias = raw_mesh_val
                attached_mesh_meta = dict(mesh_metadata[raw_mesh_val])

    # Precedence: [defaults] < [mesh_metadata.<alias>] < explicit sweep/case params
    params: dict[str, Any] = {**default_params, **attached_mesh_meta, **override_params}
    if resolved_mesh_path is not None:
        params["mesh"] = resolved_mesh_path

    # mesh_name precedence: explicit override > [mesh_metadata] > alias > defaults
    mesh_name_val: str | None = None
    if "mesh_name" in override_params:
        mesh_name_val = str(override_params["mesh_name"])
    elif "mesh_name" in attached_mesh_meta:
        mesh_name_val = str(attached_mesh_meta["mesh_name"])
    elif raw_mesh_alias is not None:
        mesh_name_val = raw_mesh_alias
    elif "mesh_name" in default_params:
        mesh_name_val = str(default_params["mesh_name"])

    combined_for_excl: dict[str, Any] = dict(params)
    if mesh_name_val is not None:
        combined_for_excl["mesh_name"] = mesh_name_val

    for rule in excludes:
        if _matches_exclude(
            rule, combined_for_excl, raw_mesh_alias, resolved_mesh_path, mesh_name_val
        ):
            return None

    # Route keys strictly into cli_params vs meta_params
    all_meta_keys = meta_key_set | frozenset(attached_mesh_meta.keys())
    cli_params: dict[str, Any] = {}
    meta_params: dict[str, Any] = {}
    for k, v in params.items():
        if k in all_meta_keys:
            meta_params[k] = v
        else:
            cli_params[k] = v
    if mesh_name_val is not None:
        meta_params["mesh_name"] = mesh_name_val

    # Validate and canonicalize CLI parameters against api_spec.toml and optional cli_allowlist
    for k in list(cli_params.keys()):
        v = cli_params[k]
        if cli_allowlist is not None and k not in cli_allowlist:
            raise ValueError(
                f"{context}: CLI parameter '{k}' is not in [experiment].cli_allowlist "
                f"({sorted(cli_allowlist)}). Add it to cli_allowlist or metadata_keys."
            )
        if api_spec is not None:
            cli_params[k] = validate_cli_param_value(k, v, api_spec)

    if api_spec is not None:
        validate_cli_combination(cli_params, api_spec, context=context)

    run_id = compute_run_id(cli_params, meta_params)
    return RunSpec(
        sweep_name=sweep_name,
        cli_params=cli_params,
        meta_params=meta_params,
        run_id=run_id,
    )


def _compute_varying_keys(runs: list[RunSpec]) -> list[str]:
    if not runs:
        return []
    has_mesh_name = any("mesh_name" in r.all_params for r in runs)
    all_keys: set[str] = set()
    for r in runs:
        all_keys.update(r.all_params.keys())
    all_keys.discard("sweep_name")
    if has_mesh_name:
        all_keys.discard("mesh")

    varying: list[str] = []
    for k in sorted(all_keys, key=_axis_sort_key):
        seen: list[Any] = []
        for r in runs:
            v = r.all_params.get(k)
            if not any(_strict_scalar_eq(v, s) for s in seen):
                seen.append(v)
                if len(seen) > 1:
                    varying.append(k)
                    break
    return varying


def load_and_expand_config(
    config_path: str | Path, *, api_spec_path: str | Path | None = None
) -> BenchmarkPlan:
    """Load runs.toml, validate against api_spec.toml, expand sweeps/cases, and deduplicate."""
    cfg_path = Path(config_path).resolve()
    if not cfg_path.is_file():
        raise FileNotFoundError(f"Benchmark config not found: {cfg_path}")

    with cfg_path.open("rb") as fh:
        try:
            with cfg_path.open("rb") as fh:
                raw = tomllib.load(fh)
        except (UnicodeDecodeError, tomllib.TOMLDecodeError) as exc:
            raise ValueError(
                f"{cfg_path}: not a valid UTF-8 TOML config file "
                f"(did you pass an executable instead of runs.toml?): {exc}"
            ) from exc

    if "plots" in raw:
        raise ValueError(
            f"{cfg_path}: top-level 'plots' section is forbidden in runs.toml. "
            "Plot definitions belong in a separate plots.toml file."
        )

    unknown_top = sorted(set(raw.keys()) - ALLOWED_TOP_LEVEL_KEYS)
    if unknown_top:
        raise ValueError(
            f"{cfg_path}: unknown top-level section(s): {', '.join(unknown_top)}. "
            f"Allowed: {', '.join(sorted(ALLOWED_TOP_LEVEL_KEYS))}."
        )

    exp_cfg = _parse_experiment(raw.get("experiment"))

    # Load api_spec.toml (explicit arg > [experiment].api_spec > default sibling file)
    spec_override = api_spec_path
    if spec_override is None and exp_cfg.api_spec is not None:
        candidate = Path(exp_cfg.api_spec)
        if not candidate.is_absolute():
            candidate = (cfg_path.parent / candidate).resolve()
        spec_override = candidate
    api_spec: ApiSpec | None = load_api_spec(spec_override or DEFAULT_API_SPEC_PATH)

    meshes = _parse_meshes(raw.get("meshes"))
    mesh_metadata = _parse_mesh_metadata(raw.get("mesh_metadata"), meshes)

    # All keys appearing anywhere in [mesh_metadata.*] are globally metadata-only
    all_mesh_meta_keys: set[str] = set()
    for md in mesh_metadata.values():
        all_mesh_meta_keys.update(md.keys())
    meta_key_set = (
        frozenset(exp_cfg.metadata_keys)
        | ALWAYS_METADATA_KEYS
        | frozenset(all_mesh_meta_keys)
    )
    cli_allowlist = (
        frozenset(exp_cfg.cli_allowlist) if exp_cfg.cli_allowlist is not None else None
    )

    raw_defaults = raw.get("defaults", {})
    if not isinstance(raw_defaults, dict):
        raise ValueError("[defaults] must be a table.")
    _check_reserved_keys(raw_defaults, "[defaults]")
    defaults: dict[str, Any] = {
        k: _validate_scalar(v, f"[defaults].{k}") for k, v in raw_defaults.items()
    }

    raw_sweeps = raw.get("sweeps", [])
    raw_cases = raw.get("cases", [])
    if not isinstance(raw_sweeps, list):
        raise ValueError("[[sweeps]] must be a list of tables.")
    if not isinstance(raw_cases, list):
        raise ValueError("[[cases]] must be a list of tables.")
    if not raw_sweeps and not raw_cases:
        raise ValueError(
            f"{cfg_path}: at least one [[sweeps]] or [[cases]] entry is required."
        )

    runs: list[RunSpec] = []
    seen_ids: set[str] = set()
    excluded_count = 0

    for s_idx, sweep in enumerate(raw_sweeps):
        ctx = f"sweeps[{s_idx}]"
        if not isinstance(sweep, dict):
            raise ValueError(f"{ctx} must be a table.")
        sweep_name = _validate_non_empty_str(sweep.get("name"), f"{ctx}.name")
        excludes = _parse_excludes(sweep.get("exclude"), ctx)

        axis_raw = {k: v for k, v in sweep.items() if k not in {"name", "exclude"}}
        _check_reserved_keys(axis_raw, ctx)

        axis_keys = sorted(axis_raw.keys(), key=_axis_sort_key)
        axis_lists = [
            _expand_axis_values(k, axis_raw[k], ctx, api_spec) for k in axis_keys
        ]

        combos = itertools.product(*axis_lists) if axis_keys else [()]
        for combo in combos:
            spec = _resolve_and_route_run(
                sweep_name=sweep_name,
                default_params=defaults,
                override_params=dict(zip(axis_keys, combo)),
                meshes=meshes,
                mesh_metadata=mesh_metadata,
                meta_key_set=meta_key_set,
                cli_allowlist=cli_allowlist,
                api_spec=api_spec,
                excludes=excludes,
                context=f"sweep '{sweep_name}'",
            )
            if spec is None:
                excluded_count += 1
                continue
            if spec.run_id not in seen_ids:
                seen_ids.add(spec.run_id)
                runs.append(spec)

    for c_idx, case in enumerate(raw_cases):
        ctx = f"cases[{c_idx}]"
        if not isinstance(case, dict):
            raise ValueError(f"{ctx} must be a table.")
        case_name = (
            _validate_non_empty_str(case["name"], f"{ctx}.name")
            if "name" in case
            else f"case_{c_idx}"
        )
        case_params_raw = {k: v for k, v in case.items() if k != "name"}
        _check_reserved_keys(case_params_raw, ctx)
        case_overrides = {
            k: _validate_scalar(v, f"{ctx}.{k}") for k, v in case_params_raw.items()
        }
        spec = _resolve_and_route_run(
            sweep_name=case_name,
            default_params=defaults,
            override_params=case_overrides,
            meshes=meshes,
            mesh_metadata=mesh_metadata,
            meta_key_set=meta_key_set,
            cli_allowlist=cli_allowlist,
            api_spec=api_spec,
            excludes=[],
            context=f"case '{case_name}'",
        )
        if spec is not None and spec.run_id not in seen_ids:
            seen_ids.add(spec.run_id)
            runs.append(spec)

    varying_keys = _compute_varying_keys(runs)
    return BenchmarkPlan(
        experiment=exp_cfg,
        meshes=meshes,
        mesh_metadata=mesh_metadata,
        runs=runs,
        excluded_count=excluded_count,
        source_path=cfg_path,
        varying_keys=varying_keys,
    )


def build_cli_args(
    executable: Path, spec: RunSpec, out_file: Path, quiet: bool = True
) -> list[str]:
    """Build C++ CLI argv strictly from spec.cli_params (never spec.meta_params)."""
    cmd: list[str] = [str(executable)]
    for key, val in sorted(spec.cli_params.items()):
        stem = key.replace("_", "-")
        if isinstance(val, bool):
            cmd.append(f"--{stem}" if val else f"--no-{stem}")
        elif isinstance(val, float):
            cmd.extend([f"--{stem}", repr(val)])
        else:
            cmd.extend([f"--{stem}", str(val)])

    cmd.extend(
        [
            "--out-file",
            str(out_file),
            "--run-id",
            spec.run_id,
            "--quiet" if quiet else "--no-quiet",
        ]
    )
    return cmd
