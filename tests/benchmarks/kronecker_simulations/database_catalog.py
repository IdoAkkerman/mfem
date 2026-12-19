# tests/benchmarks/kronecker_simulations/database_catalog.py
"""Dynamic, hardcode-free JSON-to-SQLite database builder.

Reads 4-bucket JSON run reports emitted by any benchmark executable:
    {
      "schema_version": "1",
      "run_id": "...",
      "status": "ok" | "timeout" | "crash" | "oom",
      "params":  { ... },
      "metrics": { ... },
      "timings": { "<stage>": <seconds>, ... },
      "series":  { "<name>": [<float>, ...], ... },
      "metadata": { ... },
      "error":   { "returncode": <int>, "stderr": "<str>" }
    }

Zero domain columns are hardcoded. Every column in ``runs``, every stage in
``timings`` / ``timings_wide``, and every trace in ``series`` is inferred
strictly from the ingested JSON files, with loud failure on type conflicts.
"""

from __future__ import annotations

import dataclasses
import json
import math
import os
import re
import sqlite3
import statistics
from pathlib import Path
from typing import Any, Iterable, Literal, Mapping

from .config_parser import validate_readonly_sql, validate_safe_name

_CORE_COLUMNS: tuple[tuple[str, str], ...] = (
    ("run_id", "TEXT PRIMARY KEY"),
    ("source_dir", "TEXT NOT NULL"),
    ("status", "TEXT NOT NULL"),
    ("returncode", "INTEGER"),
    ("stderr", "TEXT"),
)
_CORE_COLUMN_NAMES = frozenset(name for name, _ in _CORE_COLUMNS)
_VALID_IDENT_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")


class CatalogError(ValueError):
    """Raised when JSON ingestion or dynamic SQLite DDL encounters an error."""


@dataclasses.dataclass(frozen=True)
class ColumnInfo:
    """Metadata describing one dynamically discovered column in ``runs``."""

    name: str
    bucket: str  # "core" | "metadata" | "params" | "metrics" | "timings"
    sql_type: str  # "INTEGER" | "REAL" | "TEXT" | "BOOLEAN"


@dataclasses.dataclass(frozen=True)
class CatalogManifest:
    """Summary returned after building ``results.db``."""

    db_path: Path
    total_runs: int
    status_counts: dict[str, int]
    columns: list[ColumnInfo]
    timing_stages: list[str]
    series_names: list[str]
    views: list[str]


class _MedianAggregate:
    """SQLite aggregate function computing exact median ignoring NULLs."""

    def __init__(self) -> None:
        self._values: list[float] = []

    def step(self, value: Any) -> None:
        if value is not None:
            fval = float(value)
            if math.isfinite(fval):
                self._values.append(fval)

    def finalize(self) -> float | None:
        if not self._values:
            return None
        return float(statistics.median(self._values))


def _safe_power(base: Any, exp: Any) -> float | None:
    if base is None or exp is None:
        return None
    val = float(base) ** float(exp)
    return val if math.isfinite(val) else None


def _safe_log10(x: Any) -> float | None:
    if x is None:
        return None
    fx = float(x)
    if fx <= 0.0 or not math.isfinite(fx):
        return None
    return math.log10(fx)


def _safe_ln(x: Any) -> float | None:
    if x is None:
        return None
    fx = float(x)
    if fx <= 0.0 or not math.isfinite(fx):
        return None
    return math.log(fx)


def _safe_sqrt(x: Any) -> float | None:
    if x is None:
        return None
    fx = float(x)
    if fx < 0.0 or not math.isfinite(fx):
        return None
    return math.sqrt(fx)


def register_sql_functions(conn: sqlite3.Connection) -> None:
    """Register standard scientific math/aggregation functions on a SQLite connection."""
    conn.create_aggregate("MEDIAN", 1, _MedianAggregate)
    conn.create_function("POWER", 2, _safe_power)
    conn.create_function("LOG10", 1, _safe_log10)
    conn.create_function("LN", 1, _safe_ln)
    conn.create_function("SQRT", 1, _safe_sqrt)


def connect_db(db_path: str | Path, *, read_only: bool = True) -> sqlite3.Connection:
    """Open a SQLite connection with custom math functions registered."""
    path = Path(db_path)
    if read_only:
        if not path.is_file():
            raise CatalogError(f"Database file does not exist: {path}")
        uri = f"file:{path.resolve()}?mode=ro"
        conn = sqlite3.connect(uri, uri=True)
    else:
        conn = sqlite3.connect(str(path))
    conn.row_factory = sqlite3.Row
    register_sql_functions(conn)
    return conn


def _quote_ident(name: str) -> str:
    return '"' + name.replace('"', '""') + '"'


def _validate_col_ident(name: str, *, context: str) -> str:
    if not isinstance(name, str) or not _VALID_IDENT_RE.match(name):
        raise CatalogError(
            f"{context}: invalid SQL column/stage identifier {name!r} "
            "(must start with a letter or '_' and contain only letters, digits, '_')."
        )
    return name


def _classify_scalar(value: Any, *, key: str, source: str) -> tuple[str, Any]:
    """Return ``(type_tag, sqlite_value)`` for a JSON scalar value."""
    if value is None:
        return ("NULL", None)
    if isinstance(value, bool):
        return ("BOOLEAN", 1 if value else 0)
    if isinstance(value, int):
        return ("INTEGER", value)
    if isinstance(value, float):
        if not math.isfinite(value):
            return ("NULL", None)
        return ("REAL", value)
    if isinstance(value, str):
        return ("TEXT", value)
    raise CatalogError(
        f"{source}: scalar bucket key {key!r} has unsupported non-scalar type "
        f"{type(value).__name__} (put arrays under 'series' instead)."
    )


def _merge_types(existing: str | None, incoming: str, *, key: str, source: str) -> str:
    """Merge inferred SQL types across runs, raising loudly on incompatible types."""
    if incoming == "NULL":
        return existing or "NULL"
    if existing is None or existing == "NULL":
        return incoming
    if existing == incoming:
        return existing
    if {existing, incoming} == {"INTEGER", "REAL"}:
        return "REAL"
    raise CatalogError(
        f"{source}: type conflict for column {key!r}: previously inferred "
        f"{existing}, but got {incoming}."
    )


def _sqlite_storage_type(type_tag: str) -> str:
    if type_tag in ("INTEGER", "BOOLEAN"):
        return "INTEGER"
    if type_tag == "REAL":
        return "REAL"
    return "TEXT"


def _parse_run_json(
    json_path: Path, source_dir_name: str
) -> tuple[
    str,
    str,
    int | None,
    str | None,
    dict[str, tuple[str, Any, str]],
    dict[str, float],
    dict[str, list[float]],
]:
    """Parse and validate one 4-bucket JSON run report."""
    src = str(json_path)
    try:
        raw = json.loads(json_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise CatalogError(f"{src}: failed to parse JSON: {exc}") from exc
    if not isinstance(raw, dict):
        raise CatalogError(f"{src}: JSON root must be an object.")

    run_id = raw.get("run_id") or json_path.stem
    if not isinstance(run_id, str) or not run_id.strip():
        raise CatalogError(f"{src}: missing valid string 'run_id'.")

    status = raw.get("status", "ok")
    if not isinstance(status, str) or not status.strip():
        raise CatalogError(f"{src}: missing valid string 'status'.")

    err_obj = raw.get("error") or {}
    if not isinstance(err_obj, dict):
        raise CatalogError(f"{src}: 'error' must be an object when present.")
    returncode = err_obj.get("returncode")
    if returncode is not None and (isinstance(returncode, bool) or not isinstance(returncode, int)):
        raise CatalogError(f"{src}: error.returncode must be an integer.")
    stderr_val = err_obj.get("stderr")
    if stderr_val is not None and not isinstance(stderr_val, str):
        raise CatalogError(f"{src}: error.stderr must be a string.")

    scalars: dict[str, tuple[str, Any, str]] = {}
    for bucket in ("metadata", "params", "metrics"):
        bucket_obj = raw.get(bucket)
        if bucket_obj is None:
            continue
        if not isinstance(bucket_obj, dict):
            raise CatalogError(f"{src}: '{bucket}' must be a JSON object.")
        for k, v in bucket_obj.items():
            if k in _CORE_COLUMN_NAMES:
                continue
            col_name = _validate_col_ident(k, context=f"{src} ({bucket})")
            tag, sql_val = _classify_scalar(v, key=col_name, source=src)
            if col_name in scalars:
                prev_tag, _, _ = scalars[col_name]
                merged_tag = _merge_types(prev_tag, tag, key=col_name, source=src)
                scalars[col_name] = (merged_tag, sql_val, bucket)
            else:
                scalars[col_name] = (tag, sql_val, bucket)

    timings: dict[str, float] = {}
    raw_timings = raw.get("timings")
    if raw_timings is not None:
        if not isinstance(raw_timings, dict):
            raise CatalogError(f"{src}: 'timings' must be a JSON object.")
        for stage, secs in raw_timings.items():
            stage_name = _validate_col_ident(stage, context=f"{src} (timings)")
            if secs is None:
                continue
            if isinstance(secs, bool) or not isinstance(secs, (int, float)):
                raise CatalogError(
                    f"{src}: timing stage {stage_name!r} must be numeric, got {type(secs).__name__}."
                )
            fsecs = float(secs)
            if not math.isfinite(fsecs) or fsecs < 0.0:
                raise CatalogError(
                    f"{src}: timing stage {stage_name!r} must be finite and >= 0 (got {secs!r})."
                )
            timings[stage_name] = fsecs

    series_map: dict[str, list[float]] = {}
    raw_series = raw.get("series")
    if raw_series is not None:
        if not isinstance(raw_series, dict):
            raise CatalogError(f"{src}: 'series' must be a JSON object.")
        for s_name, vals in raw_series.items():
            clean_s = _validate_col_ident(s_name, context=f"{src} (series)")
            if vals is None:
                continue
            if not isinstance(vals, list):
                raise CatalogError(
                    f"{src}: series {clean_s!r} must be a list of numbers."
                )
            parsed_vals: list[float] = []
            for idx, item in enumerate(vals):
                if isinstance(item, bool) or not isinstance(item, (int, float)):
                    raise CatalogError(
                        f"{src}: series {clean_s!r}[{idx}] must be numeric, got {type(item).__name__}."
                    )
                fval = float(item)
                if not math.isfinite(fval):
                    raise CatalogError(
                        f"{src}: series {clean_s!r}[{idx}] must be finite (got {item!r})."
                    )
                parsed_vals.append(fval)
            series_map[clean_s] = parsed_vals

    return run_id, status, returncode, stderr_val, scalars, timings, series_map


def build_catalog(
    run_dirs: Iterable[str | Path],
    *,
    db_path: str | Path | None = None,
    views: Mapping[str, str] | None = None,
    on_duplicate: Literal["error", "last"] = "error",
) -> CatalogManifest:
    """Ingest JSON reports from one or more run folders into an atomic SQLite DB."""
    dir_list = [Path(d) for d in run_dirs]
    if not dir_list:
        raise CatalogError("At least one run directory must be provided.")
    for d in dir_list:
        if not d.is_dir():
            raise CatalogError(f"Run directory does not exist: {d}")

    target_db = Path(db_path) if db_path is not None else (dir_list[0] / "results.db")
    target_db.parent.mkdir(parents=True, exist_ok=True)

    records: dict[str, dict[str, Any]] = {}
    col_types: dict[str, str] = {}
    col_buckets: dict[str, str] = {}
    all_timing_stages: set[str] = set()
    all_series_names: set[str] = set()
    env_rows: list[tuple[str, str, str]] = []

    for rdir in dir_list:
        runs_subdir = rdir / "runs"
        json_files = (
            sorted(p for p in runs_subdir.glob("*.json") if not p.name.startswith("."))
            if runs_subdir.is_dir()
            else sorted(
                p
                for p in rdir.glob("*.json")
                if not p.name.startswith(".") and p.name != "env_metadata.json"
            )
        )
        if not json_files:
            raise CatalogError(f"No JSON run files found in {rdir} (or {runs_subdir}).")

        env_path = rdir / "env_metadata.json"
        if env_path.is_file():
            try:
                env_obj = json.loads(env_path.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError) as exc:
                raise CatalogError(f"{env_path}: invalid JSON: {exc}") from exc
            if isinstance(env_obj, dict):
                for ek, ev in env_obj.items():
                    env_rows.append(
                        (
                            rdir.name,
                            str(ek),
                            ev if isinstance(ev, str) else json.dumps(ev, sort_keys=True),
                        )
                    )

        for jf in json_files:
            run_id, status, rc, stderr_val, scalars, timings, series_map = _parse_run_json(
                jf, rdir.name
            )
            if run_id in records and on_duplicate == "error":
                raise CatalogError(
                    f"Duplicate run_id {run_id!r} encountered in {jf}."
                )
            for col_name, (tag, _, bucket) in scalars.items():
                col_types[col_name] = _merge_types(
                    col_types.get(col_name), tag, key=col_name, source=str(jf)
                )
                rank = {"metadata": 0, "params": 1, "metrics": 2}
                prev_b = col_buckets.get(col_name)
                if prev_b is None or rank[bucket] > rank[prev_b]:
                    col_buckets[col_name] = bucket

            all_timing_stages.update(timings.keys())
            all_series_names.update(series_map.keys())
            records[run_id] = {
                "run_id": run_id,
                "source_dir": rdir.name,
                "status": status,
                "returncode": rc,
                "stderr": stderr_val,
                "scalars": {k: v for k, (_, v, _) in scalars.items()},
                "timings": timings,
                "series": series_map,
            }

    dynamic_cols = sorted(col_types.keys())
    timing_stages = sorted(all_timing_stages)
    series_names = sorted(all_series_names)

    runs_col_set = set(_CORE_COLUMN_NAMES) | set(dynamic_cols)
    for stage in timing_stages:
        if stage in runs_col_set:
            raise CatalogError(
                f"Timing stage {stage!r} collides with a column in 'runs'. "
                "Rename either the timing stage or the param/metric key."
            )
    if "total_timings_sec" in runs_col_set:
        raise CatalogError(
            "Column 'total_timings_sec' is reserved for the dynamic sum of timings."
        )

    clean_views: dict[str, str] = {}
    if views:
        reserved_views = {"timings_wide", "runs_full", "runs_ok"}
        for vname, vsql in views.items():
            validate_safe_name(vname)
            if vname in reserved_views:
                raise CatalogError(
                    f"Custom view name {vname!r} conflicts with a built-in view."
                )
            clean_views[vname] = validate_readonly_sql(vsql)

    tmp_db = target_db.parent / f".{target_db.name}.tmp.{os.getpid()}"
    if tmp_db.exists():
        tmp_db.unlink()

    try:
        conn = connect_db(tmp_db, read_only=False)
        try:
            with conn:
                col_defs = [f"{_quote_ident(n)} {t}" for n, t in _CORE_COLUMNS]
                for cname in dynamic_cols:
                    storage = _sqlite_storage_type(col_types[cname])
                    col_defs.append(f"{_quote_ident(cname)} {storage}")
                conn.execute(f"CREATE TABLE runs ({', '.join(col_defs)})")

                conn.execute(
                    """
                    CREATE TABLE timings (
                        run_id TEXT NOT NULL,
                        stage TEXT NOT NULL,
                        seconds REAL NOT NULL,
                        PRIMARY KEY (run_id, stage),
                        FOREIGN KEY (run_id) REFERENCES runs(run_id)
                    )
                    """
                )
                conn.execute("CREATE INDEX idx_timings_stage ON timings(stage)")
                conn.execute(
                    """
                    CREATE TABLE series (
                        run_id TEXT NOT NULL,
                        name TEXT NOT NULL,
                        idx INTEGER NOT NULL,
                        value REAL NOT NULL,
                        PRIMARY KEY (run_id, name, idx),
                        FOREIGN KEY (run_id) REFERENCES runs(run_id)
                    )
                    """
                )
                conn.execute("CREATE INDEX idx_series_name ON series(name)")
                conn.execute(
                    """
                    CREATE TABLE meta_env (
                        source_dir TEXT NOT NULL,
                        key TEXT NOT NULL,
                        value TEXT NOT NULL,
                        PRIMARY KEY (source_dir, key)
                    )
                    """
                )
                conn.execute(
                    """
                    CREATE TABLE catalog_columns (
                        column_name TEXT PRIMARY KEY,
                        bucket TEXT NOT NULL,
                        sql_type TEXT NOT NULL
                    )
                    """
                )

                col_infos: list[ColumnInfo] = []
                for n, decl in _CORE_COLUMNS:
                    col_infos.append(ColumnInfo(n, "core", decl.split()[0]))
                for cname in dynamic_cols:
                    col_infos.append(ColumnInfo(cname, col_buckets[cname], col_types[cname]))
                for stage in timing_stages:
                    col_infos.append(ColumnInfo(stage, "timings", "REAL"))
                conn.executemany(
                    "INSERT INTO catalog_columns (column_name, bucket, sql_type) VALUES (?, ?, ?)",
                    [(c.name, c.bucket, c.sql_type) for c in col_infos],
                )

                if env_rows:
                    conn.executemany(
                        "INSERT OR REPLACE INTO meta_env (source_dir, key, value) VALUES (?, ?, ?)",
                        env_rows,
                    )

                insert_col_names = [n for n, _ in _CORE_COLUMNS] + dynamic_cols
                placeholders = ", ".join("?" for _ in insert_col_names)
                insert_sql = (
                    f"INSERT INTO runs ({', '.join(_quote_ident(c) for c in insert_col_names)}) "
                    f"VALUES ({placeholders})"
                )

                run_rows: list[tuple[Any, ...]] = []
                timing_rows: list[tuple[str, str, float]] = []
                series_rows: list[tuple[str, str, int, float]] = []
                status_counts: dict[str, int] = {}

                for rec in records.values():
                    st = rec["status"]
                    status_counts[st] = status_counts.get(st, 0) + 1
                    row_vals: list[Any] = [
                        rec["run_id"],
                        rec["source_dir"],
                        st,
                        rec["returncode"],
                        rec["stderr"],
                    ]
                    scalars = rec["scalars"]
                    for cname in dynamic_cols:
                        row_vals.append(scalars.get(cname))
                    run_rows.append(tuple(row_vals))

                    for stage, secs in rec["timings"].items():
                        timing_rows.append((rec["run_id"], stage, secs))
                    for sname, vals in rec["series"].items():
                        for idx, val in enumerate(vals):
                            series_rows.append((rec["run_id"], sname, idx, val))

                conn.executemany(insert_sql, run_rows)
                if timing_rows:
                    conn.executemany(
                        "INSERT INTO timings (run_id, stage, seconds) VALUES (?, ?, ?)",
                        timing_rows,
                    )
                if series_rows:
                    conn.executemany(
                        "INSERT INTO series (run_id, name, idx, value) VALUES (?, ?, ?, ?)",
                        series_rows,
                    )

                if timing_stages:
                    pivots = [
                        f"MAX(CASE WHEN stage = '{st}' THEN seconds END) AS {_quote_ident(st)}"
                        for st in timing_stages
                    ]
                    timings_wide_sql = (
                        "CREATE VIEW timings_wide AS "
                        "SELECT run_id, "
                        + ", ".join(pivots)
                        + ", SUM(seconds) AS total_timings_sec "
                        "FROM timings GROUP BY run_id"
                    )
                else:
                    timings_wide_sql = (
                        "CREATE VIEW timings_wide AS "
                        "SELECT run_id, 0.0 AS total_timings_sec FROM runs WHERE 0"
                    )
                conn.execute(timings_wide_sql)

                timing_select_cols = "".join(
                    f", t.{_quote_ident(st)}" for st in timing_stages
                )
                conn.execute(
                    f"CREATE VIEW runs_full AS "
                    f"SELECT r.*{timing_select_cols}, t.total_timings_sec "
                    f"FROM runs r LEFT JOIN timings_wide t ON t.run_id = r.run_id"
                )
                conn.execute("CREATE VIEW runs_ok AS SELECT * FROM runs_full WHERE status = 'ok'")

                created_views = ["timings_wide", "runs_full", "runs_ok"]
                for vname, vsql in clean_views.items():
                    try:
                        conn.execute(f"CREATE VIEW {_quote_ident(vname)} AS {vsql}")
                        conn.execute(f"SELECT * FROM {_quote_ident(vname)} LIMIT 0").fetchall()
                    except sqlite3.DatabaseError as exc:
                        raise CatalogError(
                            f"Failed to create custom view {vname!r}: {exc}"
                        ) from exc
                    created_views.append(vname)
        finally:
            conn.close()

        os.replace(tmp_db, target_db)
    except Exception:
        if tmp_db.exists():
            tmp_db.unlink()
        raise

    return CatalogManifest(
        db_path=target_db,
        total_runs=len(records),
        status_counts=status_counts,
        columns=col_infos,
        timing_stages=timing_stages,
        series_names=series_names,
        views=created_views,
    )


def format_catalog_summary(manifest: CatalogManifest) -> str:
    """Format a concise, domain-agnostic summary of a built SQLite catalog."""
    status_str = " | ".join(
        f"{k}={v}" for k, v in sorted(manifest.status_counts.items())
    )
    param_cols = [c.name for c in manifest.columns if c.bucket == "params"]
    metric_cols = [c.name for c in manifest.columns if c.bucket == "metrics"]
    lines = [
        f"Catalog built: {manifest.db_path}",
        f"  Runs: {manifest.total_runs} ({status_str})",
        f"  Params ({len(param_cols)}): {', '.join(param_cols) or '(none)'}",
        f"  Metrics ({len(metric_cols)}): {', '.join(metric_cols) or '(none)'}",
        f"  Timings ({len(manifest.timing_stages)}): {', '.join(manifest.timing_stages) or '(none)'}",
        f"  Series ({len(manifest.series_names)}): {', '.join(manifest.series_names) or '(none)'}",
        f"  Views: {', '.join(manifest.views)}",
    ]
    return "\n".join(lines)
