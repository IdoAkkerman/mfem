"""Typed-dataclass TOML parser, strict validator, and schema introspector.

This module is the single source of truth for parsing every TOML file in
``kronecker_simulations`` (runs, plots, style, and program configs).

To add a new configuration option anywhere in the project, add one typed field
with ``opt(...)`` to the corresponding dataclass. Parsing, type/bounds checking,
typo suggestions, alias handling, and live documentation (via ``describe_schema``)
update automatically.
"""

from __future__ import annotations

import dataclasses
import difflib
import math
import re
import tomllib
import types
from pathlib import Path
from typing import (
    Any,
    Callable,
    Literal,
    Mapping,
    TypeVar,
    Union,
    get_args,
    get_origin,
    get_type_hints,
)

T = TypeVar("T")

_META_KEY = "ks_opt"
_SAFE_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
_FORBIDDEN_SQL_RE = re.compile(
    r"\b(INSERT|UPDATE|DELETE|DROP|ALTER|CREATE|ATTACH|DETACH|PRAGMA|REPLACE|VACUUM)\b",
    re.IGNORECASE,
)


class ConfigError(ValueError):
    """Raised when a TOML configuration file is missing, malformed, or invalid."""

    def __init__(self, message: str, *, source: str = "<config>", section: str = "") -> None:
        self.source = source
        self.section = section
        self.detail = message
        prefix = f"{source} -> {section}" if section else source
        super().__init__(f"{prefix}: {message}")


@dataclasses.dataclass(frozen=True)
class OptionMeta:
    """Validation and documentation metadata attached to a dataclass field."""

    help: str = ""
    min_val: float | None = None
    max_val: float | None = None
    exclusive_min: float | None = None
    exclusive_max: float | None = None
    aliases: tuple[str, ...] = ()
    example: str | None = None
    validator: Callable[[Any], Any] | None = None
    required_non_empty: bool = False


@dataclasses.dataclass(frozen=True)
class FieldDoc:
    """Introspected schema description consumed by DocGenerator."""

    name: str
    type_str: str
    required: bool
    default_repr: str | None
    choices: tuple[Any, ...]
    bounds: str | None
    aliases: tuple[str, ...]
    help: str
    example: str | None


def opt(
    default: Any = dataclasses.MISSING,
    *,
    default_factory: Any = dataclasses.MISSING,
    help: str = "",
    min_val: float | None = None,
    max_val: float | None = None,
    exclusive_min: float | None = None,
    exclusive_max: float | None = None,
    aliases: tuple[str, ...] = (),
    example: str | None = None,
    validator: Callable[[Any], Any] | None = None,
    required_non_empty: bool = False,
) -> Any:
    """Declare a typed configuration field with validation and doc metadata."""
    if default is not dataclasses.MISSING and default_factory is not dataclasses.MISSING:
        raise ValueError("opt() cannot specify both 'default' and 'default_factory'.")
    meta = OptionMeta(
        help=help,
        min_val=min_val,
        max_val=max_val,
        exclusive_min=exclusive_min,
        exclusive_max=exclusive_max,
        aliases=tuple(aliases),
        example=example,
        validator=validator,
        required_non_empty=required_non_empty,
    )
    kwargs: dict[str, Any] = {"metadata": {_META_KEY: meta}}
    if default is not dataclasses.MISSING:
        kwargs["default"] = default
    elif default_factory is not dataclasses.MISSING:
        kwargs["default_factory"] = default_factory
    return dataclasses.field(**kwargs)


def get_option_meta(field_obj: dataclasses.Field[Any]) -> OptionMeta:
    """Return the OptionMeta attached to a dataclass field (or defaults)."""
    meta = field_obj.metadata.get(_META_KEY)
    return meta if isinstance(meta, OptionMeta) else OptionMeta()


def get_field_alias_map(cls: type[Any]) -> dict[str, str]:
    """Return mapping ``{alias_name: canonical_field_name}`` for a dataclass."""
    if not dataclasses.is_dataclass(cls):
        raise TypeError(f"{cls!r} is not a dataclass.")
    canonical_names = {f.name for f in dataclasses.fields(cls)}
    alias_map: dict[str, str] = {}
    for f in dataclasses.fields(cls):
        meta = get_option_meta(f)
        for alias in meta.aliases:
            if alias in canonical_names:
                raise ValueError(
                    f"Schema {cls.__name__}: alias {alias!r} collides with field {alias!r}."
                )
            if alias in alias_map:
                raise ValueError(
                    f"Schema {cls.__name__}: duplicate alias {alias!r} on "
                    f"{alias_map[alias]!r} and {f.name!r}."
                )
            alias_map[alias] = f.name
    return alias_map


def _is_union_origin(origin: Any) -> bool:
    return origin is Union or origin is types.UnionType


def _format_type(tp: Any) -> str:
    if tp is Any:
        return "any"
    if tp is type(None):
        return "none"
    origin = get_origin(tp)
    args = get_args(tp)
    if origin is Literal:
        return " | ".join(repr(a) for a in args)
    if _is_union_origin(origin):
        parts = [_format_type(a) for a in args if a is not type(None)]
        if type(None) in args:
            parts.append("optional")
        return " | ".join(parts)
    if origin in (list, tuple):
        if origin is tuple and len(args) == 2 and args[1] is Ellipsis:
            return f"list[{_format_type(args[0])}]"
        if origin is tuple and args:
            return "[" + ", ".join(_format_type(a) for a in args) + "]"
        inner = _format_type(args[0]) if args else "any"
        return f"list[{inner}]"
    if origin is dict:
        k_str = _format_type(args[0]) if len(args) > 0 else "str"
        v_str = _format_type(args[1]) if len(args) > 1 else "any"
        return f"table[{k_str} -> {v_str}]"
    if isinstance(tp, type):
        return tp.__name__
    return str(tp)


def _extract_literal_choices(tp: Any) -> tuple[Any, ...]:
    origin = get_origin(tp)
    args = get_args(tp)
    if origin is Literal:
        return tuple(args)
    if _is_union_origin(origin):
        choices: list[Any] = []
        for branch in args:
            if get_origin(branch) is Literal:
                choices.extend(get_args(branch))
        return tuple(choices)
    return ()


def _format_bounds(meta: OptionMeta) -> str | None:
    parts: list[str] = []
    if meta.min_val is not None:
        parts.append(f">= {meta.min_val:g}")
    if meta.exclusive_min is not None:
        parts.append(f"> {meta.exclusive_min:g}")
    if meta.max_val is not None:
        parts.append(f"<= {meta.max_val:g}")
    if meta.exclusive_max is not None:
        parts.append(f"< {meta.exclusive_max:g}")
    return ", ".join(parts) if parts else None


def describe_schema(cls: type[Any]) -> list[FieldDoc]:
    """Introspect a schema dataclass into structured FieldDoc entries."""
    if not dataclasses.is_dataclass(cls):
        raise TypeError(f"{cls!r} is not a dataclass.")
    hints = get_type_hints(cls)
    docs: list[FieldDoc] = []
    for f in dataclasses.fields(cls):
        tp = hints.get(f.name, Any)
        meta = get_option_meta(f)
        has_default = f.default is not dataclasses.MISSING
        has_factory = f.default_factory is not dataclasses.MISSING
        required = not (has_default or has_factory)
        if has_default:
            default_repr: str | None = repr(f.default)
        elif has_factory:
            default_repr = repr(f.default_factory())
        else:
            default_repr = None
        docs.append(
            FieldDoc(
                name=f.name,
                type_str=_format_type(tp),
                required=required,
                default_repr=default_repr,
                choices=_extract_literal_choices(tp),
                bounds=_format_bounds(meta),
                aliases=meta.aliases,
                help=meta.help,
                example=meta.example,
            )
        )
    return docs


def load_toml_file(path: str | Path) -> dict[str, Any]:
    """Load and parse a UTF-8 TOML file, raising ConfigError on any I/O or syntax issue."""
    cfg_path = Path(path)
    if not cfg_path.exists():
        raise ConfigError("File does not exist.", source=str(cfg_path))
    if not cfg_path.is_file():
        raise ConfigError("Expected a file, but found a directory.", source=str(cfg_path))
    try:
        with cfg_path.open("rb") as fh:
            data = tomllib.load(fh)
    except (UnicodeDecodeError, tomllib.TOMLDecodeError) as exc:
        raise ConfigError(
            "Not a valid UTF-8 TOML file (did you pass a binary or malformed config?): "
            f"{exc}",
            source=str(cfg_path),
        ) from exc
    if not isinstance(data, dict):
        raise ConfigError("TOML root must be a table.", source=str(cfg_path))
    return data


def _join_section(base: str, part: str) -> str:
    return f"{base}.{part}" if base else part


def _suggest_key(bad_key: str, valid_keys: set[str]) -> str:
    matches = difflib.get_close_matches(bad_key, sorted(valid_keys), n=2, cutoff=0.55)
    if matches:
        joined = ", ".join(repr(m) for m in matches)
        return f" Did you mean {joined}?"
    return ""


def _coerce_and_validate(
    value: Any,
    expected_type: Any,
    *,
    source: str,
    section: str,
) -> Any:
    """Validate and coerce ``value`` against a Python type annotation."""
    if expected_type is Any:
        return value

    if expected_type is type(None):
        if value is not None:
            raise ConfigError(
                f"Expected null/None, got {type(value).__name__}.",
                source=source,
                section=section,
            )
        return None

    origin = get_origin(expected_type)
    args = get_args(expected_type)

    if origin is Literal:
        for choice in args:
            # Strict bool/int separation: True must not match Literal[1].
            if isinstance(value, bool) != isinstance(choice, bool):
                continue
            if value == choice:
                return choice
        allowed = ", ".join(repr(a) for a in args)
        raise ConfigError(
            f"Invalid value {value!r}; expected one of: {allowed}.",
            source=source,
            section=section,
        )

    if _is_union_origin(origin):
        if value is None and type(None) in args:
            return None
        non_none = [a for a in args if a is not type(None)]

        def _branch_priority(b: Any) -> int:
            if get_origin(b) is Literal:
                return 0
            if b is bool:
                return 1
            if b is int:
                return 2
            if b is float:
                return 3
            return 4

        last_err: ConfigError | None = None
        for branch in sorted(non_none, key=_branch_priority):
            try:
                return _coerce_and_validate(value, branch, source=source, section=section)
            except ConfigError as exc:
                last_err = exc
        raise ConfigError(
            f"Value {value!r} does not match expected type {_format_type(expected_type)}."
            + (f" ({last_err.detail})" if last_err else ""),
            source=source,
            section=section,
        )

    if expected_type is bool:
        if not isinstance(value, bool):
            raise ConfigError(
                f"Expected bool (true/false), got {type(value).__name__} ({value!r}).",
                source=source,
                section=section,
            )
        return value

    if expected_type is int:
        if isinstance(value, bool) or not isinstance(value, int):
            raise ConfigError(
                f"Expected int, got {type(value).__name__} ({value!r}).",
                source=source,
                section=section,
            )
        return value

    if expected_type is float:
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ConfigError(
                f"Expected float, got {type(value).__name__} ({value!r}).",
                source=source,
                section=section,
            )
        fval = float(value)
        if not math.isfinite(fval):
            raise ConfigError(
                f"Expected finite float, got {value!r}.",
                source=source,
                section=section,
            )
        return fval

    if expected_type is str:
        if not isinstance(value, str):
            raise ConfigError(
                f"Expected string, got {type(value).__name__} ({value!r}).",
                source=source,
                section=section,
            )
        return value

    if origin is list:
        if not isinstance(value, list):
            raise ConfigError(
                f"Expected list, got {type(value).__name__} ({value!r}).",
                source=source,
                section=section,
            )
        elem_type = args[0] if args else Any
        return [
            _coerce_and_validate(
                item, elem_type, source=source, section=f"{section}[{idx}]"
            )
            for idx, item in enumerate(value)
        ]

    if origin is tuple:
        if not isinstance(value, (list, tuple)):
            raise ConfigError(
                f"Expected list/tuple, got {type(value).__name__} ({value!r}).",
                source=source,
                section=section,
            )
        if len(args) == 2 and args[1] is Ellipsis:
            return tuple(
                _coerce_and_validate(
                    item, args[0], source=source, section=f"{section}[{idx}]"
                )
                for idx, item in enumerate(value)
            )
        if len(value) != len(args):
            raise ConfigError(
                f"Expected {len(args)} elements ({_format_type(expected_type)}), "
                f"got {len(value)}.",
                source=source,
                section=section,
            )
        return tuple(
            _coerce_and_validate(
                item, elem_t, source=source, section=f"{section}[{idx}]"
            )
            for idx, (item, elem_t) in enumerate(zip(value, args))
        )

    if origin is dict:
        if not isinstance(value, Mapping):
            raise ConfigError(
                f"Expected table/dict, got {type(value).__name__}.",
                source=source,
                section=section,
            )
        k_type = args[0] if len(args) > 0 else Any
        v_type = args[1] if len(args) > 1 else Any
        out: dict[Any, Any] = {}
        for k, v in value.items():
            ck = _coerce_and_validate(k, k_type, source=source, section=section)
            cv = _coerce_and_validate(
                v, v_type, source=source, section=_join_section(section, str(ck))
            )
            out[ck] = cv
        return out

    if isinstance(expected_type, type) and dataclasses.is_dataclass(expected_type):
        if not isinstance(value, Mapping):
            raise ConfigError(
                f"Expected table for {expected_type.__name__}, got {type(value).__name__}.",
                source=source,
                section=section,
            )
        return parse_dataclass(expected_type, value, source=source, section=section)

    raise ConfigError(
        f"Unsupported schema type annotation: {expected_type!r}.",
        source=source,
        section=section,
    )


def _check_option_constraints(
    value: Any,
    meta: OptionMeta,
    *,
    source: str,
    section: str,
) -> Any:
    """Enforce bounds, non-emptiness, and custom validators from OptionMeta."""
    if value is None:
        return None

    if meta.required_non_empty:
        if isinstance(value, str) and not value.strip():
            raise ConfigError("Must be a non-empty string.", source=source, section=section)
        if isinstance(value, (list, tuple, dict)) and len(value) == 0:
            raise ConfigError("Must not be empty.", source=source, section=section)

    if isinstance(value, (int, float)) and not isinstance(value, bool):
        if meta.min_val is not None and value < meta.min_val:
            raise ConfigError(
                f"Value {value} must be >= {meta.min_val}.",
                source=source,
                section=section,
            )
        if meta.exclusive_min is not None and value <= meta.exclusive_min:
            raise ConfigError(
                f"Value {value} must be > {meta.exclusive_min}.",
                source=source,
                section=section,
            )
        if meta.max_val is not None and value > meta.max_val:
            raise ConfigError(
                f"Value {value} must be <= {meta.max_val}.",
                source=source,
                section=section,
            )
        if meta.exclusive_max is not None and value >= meta.exclusive_max:
            raise ConfigError(
                f"Value {value} must be < {meta.exclusive_max}.",
                source=source,
                section=section,
            )

    if meta.validator is not None:
        try:
            value = meta.validator(value)
        except ConfigError:
            raise
        except ValueError as exc:
            raise ConfigError(str(exc), source=source, section=section) from exc

    return value


def parse_dataclass(
    cls: type[T],
    data: Mapping[str, Any],
    *,
    source: str = "<config>",
    section: str = "",
    allow_extra: bool = False,
) -> T:
    """Parse and strictly validate a mapping into an instance of dataclass ``cls``."""
    if not dataclasses.is_dataclass(cls):
        raise TypeError(f"{cls!r} is not a dataclass.")
    if not isinstance(data, Mapping):
        raise ConfigError(
            f"Expected table for {cls.__name__}, got {type(data).__name__}.",
            source=source,
            section=section,
        )

    fields = dataclasses.fields(cls)
    hints = get_type_hints(cls)
    canonical_names = {f.name for f in fields}
    alias_map = get_field_alias_map(cls)
    all_known_keys = canonical_names | set(alias_map.keys())

    # Resolve aliases into canonical keys and detect unknown or conflicting keys.
    normalized: dict[str, Any] = {}
    origin_key: dict[str, str] = {}
    for raw_key, raw_val in data.items():
        if raw_key in canonical_names:
            target = raw_key
        elif raw_key in alias_map:
            target = alias_map[raw_key]
        else:
            if allow_extra:
                continue
            hint = _suggest_key(raw_key, all_known_keys)
            raise ConfigError(
                f"Unknown key {raw_key!r}.{hint}",
                source=source,
                section=section,
            )

        if target in normalized:
            raise ConfigError(
                f"Duplicate option: specified both {origin_key[target]!r} and "
                f"{raw_key!r} (both map to {target!r}).",
                source=source,
                section=section,
            )
        normalized[target] = raw_val
        origin_key[target] = raw_key

    kwargs: dict[str, Any] = {}
    for f in fields:
        field_section = _join_section(section, f.name)
        meta = get_option_meta(f)
        if f.name not in normalized:
            if (
                f.default is dataclasses.MISSING
                and f.default_factory is dataclasses.MISSING
            ):
                raise ConfigError(
                    f"Missing required key {f.name!r}.",
                    source=source,
                    section=section,
                )
            continue

        expected_type = hints.get(f.name, Any)
        coerced = _coerce_and_validate(
            normalized[f.name],
            expected_type,
            source=source,
            section=field_section,
        )
        kwargs[f.name] = _check_option_constraints(
            coerced, meta, source=source, section=field_section
        )

    return cls(**kwargs)


# ---------------------------------------------------------------------------
# Reusable Field Validators
# ---------------------------------------------------------------------------


def validate_safe_name(value: str) -> str:
    """Ensure an identifier is safe for filenames (no slashes, spaces, or '..')."""
    if not value or not _SAFE_NAME_RE.match(value) or ".." in value:
        raise ValueError(
            f"Invalid identifier {value!r}: must start with alphanumeric and contain "
            "only letters, digits, '_', '-', or '.' (no '..' or path separators)."
        )
    return value


def validate_safe_subdir(value: str) -> str:
    """Validate an optional relative output subdirectory (empty string allowed)."""
    if value == "":
        return ""
    p = Path(value)
    if p.is_absolute() or ".." in p.parts:
        raise ValueError(
            f"Invalid subdir {value!r}: must be a relative path without '..'."
        )
    for part in p.parts:
        validate_safe_name(part)
    return value


def _strip_sql_comments_and_strings(sql: str) -> str:
    """Replace SQL string literals and comments with spaces for keyword inspection."""
    out: list[str] = []
    i = 0
    n = len(sql)
    while i < n:
        ch = sql[i]
        nxt = sql[i + 1] if i + 1 < n else ""
        if ch == "-" and nxt == "-":
            i += 2
            while i < n and sql[i] != "\n":
                i += 1
            out.append(" ")
        elif ch == "/" and nxt == "*":
            i += 2
            while i + 1 < n and not (sql[i] == "*" and sql[i + 1] == "/"):
                i += 1
            i += 2
            out.append(" ")
        elif ch in ("'", '"'):
            quote = ch
            i += 1
            while i < n:
                if sql[i] == quote:
                    if i + 1 < n and sql[i + 1] == quote:
                        i += 2
                        continue
                    i += 1
                    break
                i += 1
            out.append(" ")
        else:
            out.append(ch)
            i += 1
    return "".join(out)


def validate_readonly_sql(sql: str) -> str:
    """Verify SQL is a non-empty read-only SELECT or WITH query."""
    stripped = sql.strip()
    if not stripped:
        raise ValueError("SQL query must not be empty.")
    cleaned = _strip_sql_comments_and_strings(stripped).strip()
    body = cleaned.rstrip(";").strip()
    if ";" in body:
        raise ValueError("SQL query must contain a single SELECT/WITH statement (no ';').")
    first_word = body.split(None, 1)[0].upper() if body else ""
    if first_word not in ("SELECT", "WITH"):
        raise ValueError(
            f"SQL query must start with SELECT or WITH (got {first_word!r})."
        )
    match = _FORBIDDEN_SQL_RE.search(body)
    if match:
        raise ValueError(
            f"SQL query must be read-only; forbidden keyword {match.group(1)!r} detected."
        )
    return stripped


# ---------------------------------------------------------------------------
# Config Naming Convention Resolution (configs/<prefix>.<name>.toml)
# ---------------------------------------------------------------------------


def resolve_config_path(
    spec: str | Path,
    prefix: str,
    configs_dir: str | Path,
) -> Path:
    """Resolve a short config name (e.g. 'local') or explicit file path.

    Resolution order:
    1. If ``spec`` already exists on disk (explicit path), return it.
    2. If ``configs_dir / spec`` exists (e.g. 'runs.local.toml'), return it.
    3. Try ``configs_dir / f"{prefix}.{spec}.toml"`` (e.g. 'local' -> 'runs.local.toml').
    """
    cfg_dir = Path(configs_dir)
    raw = Path(spec)

    candidates: list[Path] = []
    if raw.exists() and raw.is_file():
        return raw
    candidates.append(raw)

    in_dir = cfg_dir / raw
    if in_dir.exists() and in_dir.is_file():
        return in_dir
    if in_dir != raw:
        candidates.append(in_dir)

    spec_str = str(spec)
    if not spec_str.endswith(".toml") and "/" not in spec_str and "\\" not in spec_str:
        named = cfg_dir / f"{prefix}.{spec_str}.toml"
        if named.exists() and named.is_file():
            return named
        candidates.append(named)

    available = (
        sorted(p.name for p in cfg_dir.glob(f"{prefix}.*.toml"))
        if cfg_dir.is_dir()
        else []
    )
    avail_msg = (
        f" Available {prefix} configs in {cfg_dir}: {', '.join(available)}."
        if available
        else f" No {prefix}.*.toml files found in {cfg_dir}."
    )
    tried = ", ".join(str(c) for c in candidates)
    raise ConfigError(
        f"Config {spec!r} not found (tried: {tried}).{avail_msg}",
        source=str(spec),
    )


def resolve_style_path(
    style_ref: str | None,
    configs_dir: str | Path,
) -> Path:
    """Resolve a plot config's style reference, defaulting to ``configs/style.global.toml``."""
    cfg_dir = Path(configs_dir)
    if style_ref is None or style_ref.strip() == "":
        default_path = cfg_dir / "style.global.toml"
        if not default_path.is_file():
            raise ConfigError(
                f"Default global style file not found: {default_path}. "
                "Create configs/style.global.toml or set 'style = \"...\"' in plots TOML.",
                source=str(default_path),
            )
        return default_path
    return resolve_config_path(style_ref.strip(), "style", cfg_dir)
