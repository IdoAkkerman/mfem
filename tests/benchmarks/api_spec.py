"""Single-source-of-truth loader, validator, and numeric shortcut expander for api_spec.toml."""

from __future__ import annotations

from dataclasses import dataclass
import difflib
import math
from pathlib import Path
import re
from typing import Any

try:
    import tomllib
except ModuleNotFoundError:  # pragma: no cover - Python 3.10 fallback
    import tomli as tomllib  # type: ignore[no-redef]


DEFAULT_API_SPEC_PATH = Path(__file__).resolve().parent / "api_spec.toml"

_NUM_RE = r"[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?"
_LINEAR_RANGE_RE = re.compile(
    rf"^(?P<start>{_NUM_RE})\.\.(?P<stop>{_NUM_RE})(?::(?P<step>{_NUM_RE}))?$"
)
_FUNC_RANGE_RE = re.compile(
    rf"^(?P<func>log10|pow2)\(\s*(?P<start>{_NUM_RE})\.\.(?P<stop>{_NUM_RE})"
    rf"(?::(?P<step>{_NUM_RE}))?\s*\)$"
)
_INT_LITERAL_RE = re.compile(r"^[+-]?\d+$")

_MAX_EXPANSION_LEN = 10000


@dataclass(frozen=True)
class ParamSpec:
    name: str
    flag_long: str
    flag_short: str
    param_type: str  # "str" | "int" | "float" | "bool"
    default: Any
    role: str  # "experiment" | "metadata_or_cli" | "runner_reserved"
    choices: tuple[Any, ...] | None = None
    min_val: float | None = None
    max_val: float | None = None
    min_exclusive: bool = False
    max_exclusive: bool = False
    special_values: tuple[Any, ...] = ()
    non_empty: bool = False
    domain: str = ""
    flag_neg_long: str | None = None
    flag_neg_short: str | None = None
    notes: str = ""


@dataclass(frozen=True)
class IncompatibilityRule:
    rule_id: str
    when: dict[str, tuple[Any, ...]]
    reason: str


@dataclass(frozen=True)
class ApiSpec:
    schema_version: str
    program: str
    source_path: Path
    cli_params: dict[str, ParamSpec]
    shortcuts: dict[str, tuple[Any, ...]]
    incompatibilities: tuple[IncompatibilityRule, ...]
    always_metadata: tuple[str, ...]
    common_analysis_keys: tuple[str, ...]
    json_sections: dict[str, tuple[str, ...]]
    derived_runs_ok_columns: tuple[str, ...]
    residuals_columns: tuple[str, ...]

    @property
    def reserved_cli_keys(self) -> frozenset[str]:
        return frozenset(
            k for k, p in self.cli_params.items() if p.role == "runner_reserved"
        )

    @property
    def experiment_cli_keys(self) -> frozenset[str]:
        return frozenset(
            k for k, p in self.cli_params.items() if p.role != "runner_reserved"
        )

    @property
    def known_sql_columns(self) -> frozenset[str]:
        cols: set[str] = {
            "run_id",
            "source_dir",
            "schema_version",
            "status",
            "sweep_name",
            "mesh_name",
            "continuity",
            "distortion",
            "h",
            "verification_enabled",
            "solve_repeats_count",
            "solve_std_sec",
            "residual_history_len",
            "error_returncode",
            "error_message",
            "error_stderr_tail",
        }
        for section_fields in self.json_sections.values():
            cols.update(section_fields)
        cols.update(self.derived_runs_ok_columns)
        cols.update(self.residuals_columns)
        return frozenset(cols)


def _strict_equal(a: Any, b: Any) -> bool:
    if isinstance(a, bool) or isinstance(b, bool):
        return type(a) is type(b) and a == b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return math.isclose(float(a), float(b), rel_tol=1e-12, abs_tol=0.0)
    return a == b


def _parse_number(token: str) -> int | float:
    if _INT_LITERAL_RE.match(token):
        return int(token)
    val = float(token)
    if not math.isfinite(val):
        raise ValueError(f"Non-finite number in shortcut: {token!r}")
    return val


def _clean_float(val: float) -> float:
    if val == 0.0:
        return 0.0
    return float(f"{val:.12g}")


def _expand_linear_range(start_s: str, stop_s: str, step_s: str | None) -> list[int | float]:
    start = _parse_number(start_s)
    stop = _parse_number(stop_s)
    all_int = isinstance(start, int) and isinstance(stop, int)

    if step_s is None:
        step: int | float = 1 if start <= stop else -1
    else:
        step = _parse_number(step_s)
        all_int = all_int and isinstance(step, int)

    if step == 0:
        raise ValueError(f"Range shortcut step cannot be 0: {start_s}..{stop_s}:{step_s}")
    if start < stop and step < 0:
        raise ValueError(
            f"Ascending range {start_s}..{stop_s} requires positive step (got {step_s})."
        )
    if start > stop and step > 0:
        raise ValueError(
            f"Descending range {start_s}..{stop_s} requires negative step (got {step_s})."
        )

    out: list[int | float] = []
    if all_int:
        cur = int(start)
        istop = int(stop)
        istep = int(step)
        while (cur <= istop) if istep > 0 else (cur >= istop):
            out.append(cur)
            if len(out) > _MAX_EXPANSION_LEN:
                raise ValueError(f"Range shortcut exceeds {_MAX_EXPANSION_LEN} items.")
            cur += istep
        return out

    fstart = float(start)
    fstop = float(stop)
    fstep = float(step)
    eps = abs(fstep) * 1e-9 + 1e-15
    k = 0
    while True:
        val = fstart + k * fstep
        if (fstep > 0 and val > fstop + eps) or (fstep < 0 and val < fstop - eps):
            break
        if (fstep > 0 and val > fstop) or (fstep < 0 and val < fstop):
            val = fstop
        out.append(_clean_float(val))
        if len(out) > _MAX_EXPANSION_LEN:
            raise ValueError(f"Range shortcut exceeds {_MAX_EXPANSION_LEN} items.")
        k += 1
    return out


def expand_numeric_shortcut(
    token: Any, spec: ApiSpec | None = None
) -> list[Any] | None:
    """Expand a numeric range or @preset shortcut string into a list of values.

    Returns None if ``token`` is not a shortcut string.
    """
    if not isinstance(token, str):
        return None
    s = token.strip()
    if not s:
        return None

    # 1. Named preset shortcut: "@<name>"
    if s.startswith("@"):
        preset_name = s[1:].strip()
        if not preset_name:
            raise ValueError(f"Empty preset shortcut {token!r}.")
        if spec is None:
            raise ValueError(
                f"Preset shortcut {token!r} requires a loaded api_spec.toml."
            )
        if preset_name not in spec.shortcuts:
            close = difflib.get_close_matches(
                preset_name, sorted(spec.shortcuts.keys()), n=3
            )
            hint = f" Did you mean: {', '.join('@' + c for c in close)}?" if close else ""
            raise ValueError(
                f"Unknown api_spec shortcut {token!r}.{hint} "
                f"Available: {', '.join('@' + k for k in sorted(spec.shortcuts))}"
            )
        return list(spec.shortcuts[preset_name])

    # 2. Functional range shortcut: log10(a..b[:s]) or pow2(a..b[:s])
    m_func = _FUNC_RANGE_RE.match(s)
    if m_func:
        func = m_func.group("func")
        exps = _expand_linear_range(
            m_func.group("start"), m_func.group("stop"), m_func.group("step")
        )
        try:
            if func == "log10":
                out_log: list[float] = []
                for e in exps:
                    val = 10.0 ** float(e)
                    if not math.isfinite(val):
                        raise OverflowError("non-finite result")
                    out_log.append(_clean_float(val))
                return out_log
            if func == "pow2":
                vals: list[int | float] = []
                for e in exps:
                    if isinstance(e, int) and e >= 0:
                        if e > 1023:
                            raise OverflowError("exponent too large")
                        vals.append(1 << e)
                    else:
                        val = 2.0 ** float(e)
                        if not math.isfinite(val):
                            raise OverflowError("non-finite result")
                        vals.append(_clean_float(val))
                return vals
        except OverflowError as exc:
            raise ValueError(f"Numeric overflow in shortcut {token!r}: {exc}") from exc

    # 3. Linear inclusive range shortcut: a..b or a..b:s
    m_lin = _LINEAR_RANGE_RE.match(s)
    if m_lin:
        return _expand_linear_range(
            m_lin.group("start"), m_lin.group("stop"), m_lin.group("step")
        )

    return None


def load_api_spec(path: str | Path | None = None) -> ApiSpec:
    spec_path = Path(path).resolve() if path is not None else DEFAULT_API_SPEC_PATH
    if not spec_path.is_file():
        raise FileNotFoundError(f"API spec TOML not found: {spec_path}")

    with spec_path.open("rb") as fh:
        raw = tomllib.load(fh)

    spec_meta = raw.get("spec")
    if not isinstance(spec_meta, dict):
        raise ValueError(f"{spec_path}: missing [spec] table.")
    schema_version = str(spec_meta.get("schema_version", "2.0"))
    program = str(spec_meta.get("program", "benchmark"))

    raw_params = raw.get("cli_params")
    if not isinstance(raw_params, dict) or not raw_params:
        raise ValueError(f"{spec_path}: missing non-empty [cli_params] table.")

    cli_params: dict[str, ParamSpec] = {}
    for pname, pcfg in raw_params.items():
        if not isinstance(pcfg, dict):
            raise ValueError(f"{spec_path}: [cli_params.{pname}] must be a table.")
        ptype = pcfg.get("type")
        if ptype not in {"str", "int", "float", "bool"}:
            raise ValueError(
                f"{spec_path}: [cli_params.{pname}].type must be str/int/float/bool."
            )
        role = pcfg.get("role", "experiment")
        if role not in {"experiment", "metadata_or_cli", "runner_reserved"}:
            raise ValueError(
                f"{spec_path}: [cli_params.{pname}].role invalid: {role!r}"
            )
        choices = pcfg.get("choices")
        choices_t = tuple(choices) if choices is not None else None
        special = tuple(pcfg.get("special_values", ()))
        cli_params[pname] = ParamSpec(
            name=pname,
            flag_long=str(pcfg["flag_long"]),
            flag_short=str(pcfg["flag_short"]),
            param_type=ptype,
            default=pcfg["default"],
            role=role,
            choices=choices_t,
            min_val=float(pcfg["min"]) if "min" in pcfg else None,
            max_val=float(pcfg["max"]) if "max" in pcfg else None,
            min_exclusive=bool(pcfg.get("min_exclusive", False)),
            max_exclusive=bool(pcfg.get("max_exclusive", False)),
            special_values=special,
            non_empty=bool(pcfg.get("non_empty", False)),
            domain=str(pcfg.get("domain", "")),
            flag_neg_long=pcfg.get("flag_neg_long"),
            flag_neg_short=pcfg.get("flag_neg_short"),
            notes=str(pcfg.get("notes", "")),
        )

    shortcuts: dict[str, tuple[Any, ...]] = {}
    raw_shortcuts = raw.get("shortcuts", {})
    if not isinstance(raw_shortcuts, dict):
        raise ValueError(f"{spec_path}: [shortcuts] must be a table.")
    for sname, svals in raw_shortcuts.items():
        if not isinstance(svals, list) or not svals:
            raise ValueError(
                f"{spec_path}: [shortcuts].{sname} must be a non-empty list."
            )
        shortcuts[sname] = tuple(svals)

    incompat_list: list[IncompatibilityRule] = []
    for idx, rule in enumerate(raw.get("incompatibilities", [])):
        if not isinstance(rule, dict):
            raise ValueError(f"{spec_path}: incompatibilities[{idx}] must be a table.")
        when_raw = rule.get("when")
        if not isinstance(when_raw, dict) or not when_raw:
            raise ValueError(
                f"{spec_path}: incompatibilities[{idx}].when must be a non-empty table."
            )
        when_norm: dict[str, tuple[Any, ...]] = {}
        for k, v in when_raw.items():
            when_norm[k] = tuple(v) if isinstance(v, list) else (v,)
        incompat_list.append(
            IncompatibilityRule(
                rule_id=str(rule.get("id", f"rule_{idx}")),
                when=when_norm,
                reason=str(rule.get("reason", "Incompatible parameter combination.")),
            )
        )

    meta_cfg = raw.get("metadata_params", {})
    always_meta = tuple(meta_cfg.get("always_metadata", ("mesh_name", "sweep_name")))
    common_meta = tuple(meta_cfg.get("common_analysis_keys", ("continuity", "distortion")))

    json_sections: dict[str, tuple[str, ...]] = {}
    raw_json = raw.get("json_output", {})
    if isinstance(raw_json, dict):
        for sec_name, sec_val in raw_json.items():
            if isinstance(sec_val, dict) and isinstance(sec_val.get("fields"), list):
                json_sections[sec_name] = tuple(str(f) for f in sec_val["fields"])

    derived_cols = tuple(
        raw.get("derived_views", {}).get("runs_ok", {}).get("columns", ())
    )
    residual_cols = tuple(
        raw.get("tables", {}).get("residuals", {}).get("columns", ())
    )

    return ApiSpec(
        schema_version=schema_version,
        program=program,
        source_path=spec_path,
        cli_params=cli_params,
        shortcuts=shortcuts,
        incompatibilities=tuple(incompat_list),
        always_metadata=always_meta,
        common_analysis_keys=common_meta,
        json_sections=json_sections,
        derived_runs_ok_columns=derived_cols,
        residuals_columns=residual_cols,
    )


def validate_cli_param_value(key: str, value: Any, spec: ApiSpec) -> Any:
    """Validate and canonicalize a single CLI-routed parameter key and value against api_spec.toml."""
    if key not in spec.cli_params:
        close = difflib.get_close_matches(key, sorted(spec.experiment_cli_keys), n=3)
        hint = f" Did you mean: {', '.join(close)}?" if close else ""
        raise ValueError(
            f"Parameter '{key}' is not defined in {spec.source_path.name}.{hint} "
            f"If it is analysis metadata (not a C++ CLI flag), add '{key}' to "
            f"[experiment].metadata_keys or [mesh_metadata.<alias>]."
        )

    pspec = spec.cli_params[key]
    if pspec.role == "runner_reserved":
        raise ValueError(
            f"Parameter '{key}' is runner-reserved in {spec.source_path.name} "
            f"and cannot be configured in runs.toml."
        )

    canonical = value
    if pspec.param_type == "bool":
        if not isinstance(value, bool):
            raise ValueError(
                f"Parameter '{key}' must be bool (got {type(value).__name__}: {value!r})."
            )
    elif pspec.param_type == "int":
        if isinstance(value, bool) or not isinstance(value, int):
            raise ValueError(
                f"Parameter '{key}' must be int (got {type(value).__name__}: {value!r})."
            )
    elif pspec.param_type == "float":
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(
                f"Parameter '{key}' must be float (got {type(value).__name__}: {value!r})."
            )
        fval = float(value)
        if not math.isfinite(fval):
            raise ValueError(f"Parameter '{key}' must be finite (got {value!r}).")
        canonical = 0.0 if fval == 0.0 else fval
    elif pspec.param_type == "str":
        if not isinstance(value, str):
            raise ValueError(
                f"Parameter '{key}' must be str (got {type(value).__name__}: {value!r})."
            )
        if pspec.non_empty and not value.strip():
            raise ValueError(f"Parameter '{key}' must be a non-empty string.")

    if pspec.choices is not None:
        if not any(_strict_equal(canonical, c) for c in pspec.choices):
            raise ValueError(
                f"Unsupported value {value!r} for '{key}' (not in api_spec.toml). "
                f"Allowed values: {list(pspec.choices)}."
            )

    if pspec.param_type in {"int", "float"}:
        if any(_strict_equal(canonical, sv) for sv in pspec.special_values):
            return canonical
        fval = float(canonical)
        if pspec.min_val is not None:
            if (pspec.min_exclusive and fval <= pspec.min_val) or (
                not pspec.min_exclusive and fval < pspec.min_val
            ):
                op = ">" if pspec.min_exclusive else ">="
                extra = (
                    f" (or in {list(pspec.special_values)})"
                    if pspec.special_values
                    else ""
                )
                raise ValueError(
                    f"Parameter '{key}' must be {op} {pspec.min_val}{extra} "
                    f"(got {value!r})."
                )
        if pspec.max_val is not None:
            if (pspec.max_exclusive and fval >= pspec.max_val) or (
                not pspec.max_exclusive and fval > pspec.max_val
            ):
                op = "<" if pspec.max_exclusive else "<="
                raise ValueError(
                    f"Parameter '{key}' must be {op} {pspec.max_val} (got {value!r})."
                )
    return canonical


def validate_cli_combination(
    cli_params: dict[str, Any], spec: ApiSpec, context: str = ""
) -> None:
    """Validate cross-parameter incompatibility rules using defaults for omitted params."""
    effective: dict[str, Any] = {
        k: p.default for k, p in spec.cli_params.items() if p.role != "runner_reserved"
    }
    effective.update(cli_params)

    for rule in spec.incompatibilities:
        matched = True
        for k, disallowed_vals in rule.when.items():
            cur_val = effective.get(k)
            if not any(_strict_equal(cur_val, dv) for dv in disallowed_vals):
                matched = False
                break
        if matched:
            prefix = f"{context}: " if context else ""
            raise ValueError(
                f"{prefix}Incompatible parameter combination [{rule.rule_id}]: "
                f"{rule.reason} (got { {k: effective.get(k) for k in rule.when} })."
            )
