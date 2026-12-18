"""Stage 2: Multi-directory JSON -> SQLite database builder, derived view, CSV export, and console report."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import json
import math
import os
from pathlib import Path
import sqlite3
import statistics
import sys
from typing import Any, Sequence

import numpy as np
import pandas as pd


BASELINE_COLUMNS: tuple[str, ...] = (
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
    "rtol",
    "dim",
    "h",
    "num_elements",
    "num_free_dofs",
    "matrix_nnz",
    "operator_assembly",
    "prec_setup_total",
    "prec_univariate_assembly",
    "prec_eigendecomp",
    "prec_fd_construct",
    "solve",
    "total_sec",
    "converged",
    "iterations",
    "initial_norm",
    "final_norm",
    "avg_reduction_factor",
    "prec_sym_err",
    "prec_stale_y_err",
    "peak_rss_kb",
    "error_returncode",
    "error_stderr_tail",
)

KNOWN_REAL_COLUMNS: frozenset[str] = frozenset(
    {
        "distortion",
        "rtol",
        "atol",
        "h",
        "mesh_load",
        "refinement",
        "fespace_setup",
        "operator_assembly",
        "rhs_assembly",
        "prec_setup_total",
        "prec_univariate_assembly",
        "prec_eigendecomp",
        "prec_fd_construct",
        "solve",
        "solve_per_iter",
        "solve_std_sec",
        "total_sec",
        "wall_runner_sec",
        "initial_norm",
        "final_norm",
        "avg_reduction_factor",
        "prec_sym_err",
        "prec_stale_y_err",
    }
)

KNOWN_INT_COLUMNS: frozenset[str] = frozenset(
    {
        "order",
        "requested_order",
        "base_order",
        "ref_levels",
        "max_iter",
        "gmres_restart",
        "repeats",
        "verify",
        "record_residuals",
        "dim",
        "num_elements",
        "num_tdofs",
        "num_free_dofs",
        "num_ess_dofs",
        "matrix_nnz",
        "solve_repeats_count",
        "converged",
        "iterations",
        "residual_history_len",
        "verification_enabled",
        "peak_rss_kb",
        "error_returncode",
    }
)

DERIVED_RUNS_OK_COLUMNS: tuple[str, ...] = (
    "p",
    "peak_rss_mb",
    "pipeline_time_sec",
    "prec_and_solve_sec",
    "total_time_sec",
    "time_per_free_dof",
    "assembly_time_per_free_dof",
    "setup_to_solve_ratio",
    "prec_other_setup",
    "final_rel_residual",
    "h_eff",
)

CONFIG_CANDIDATE_KEYS: tuple[str, ...] = (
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
    "rtol",
    "atol",
    "max_iter",
    "gmres_restart",
    "repeats",
    "verify",
    "record_residuals",
)


@dataclass(frozen=True)
class BuildSummary:
    db_path: Path
    total_runs: int
    ok_runs: int
    failed_runs: int
    duplicate_runs_skipped: int
    residual_rows: int


class _MedianAggregate:
    def __init__(self) -> None:
        self.vals: list[float] = []

    def step(self, value: Any) -> None:
        if value is None or isinstance(value, bool):
            return
        try:
            fval = float(value)
        except (TypeError, ValueError):
            return
        if math.isfinite(fval):
            self.vals.append(fval)

    def finalize(self) -> float | None:
        if not self.vals:
            return None
        return float(statistics.median(self.vals))


def _sql_power(x: Any, y: Any) -> float | None:
    if x is None or y is None or isinstance(x, bool) or isinstance(y, bool):
        return None
    try:
        res = float(x) ** float(y)
    except (TypeError, ValueError, ZeroDivisionError, OverflowError):
        return None
    return res if math.isfinite(res) else None


def _sql_log10(x: Any) -> float | None:
    if x is None or isinstance(x, bool):
        return None
    try:
        fx = float(x)
        if not math.isfinite(fx) or fx <= 0.0:
            return None
        res = math.log10(fx)
    except (TypeError, ValueError):
        return None
    return res if math.isfinite(res) else None


def _sql_sqrt(x: Any) -> float | None:
    if x is None or isinstance(x, bool):
        return None
    try:
        fx = float(x)
        if not math.isfinite(fx) or fx < 0.0:
            return None
        res = math.sqrt(fx)
    except (TypeError, ValueError):
        return None
    return res if math.isfinite(res) else None


def _quote_ident(name: str) -> str:
    return '"' + name.replace('"', '""') + '"'


def connect_db(db_path: str | Path, *, read_only: bool = False) -> sqlite3.Connection:
    """Open SQLite connection and register MEDIAN, POWER, LOG10, and SQRT SQL functions."""
    path = Path(db_path).resolve()
    if read_only:
        uri = f"{path.as_uri()}?mode=ro"
        conn = sqlite3.connect(uri, uri=True)
    else:
        conn = sqlite3.connect(str(path))

    conn.create_aggregate("MEDIAN", 1, _MedianAggregate)
    conn.create_function("POWER", 2, _sql_power)
    conn.create_function("LOG10", 1, _sql_log10)
    conn.create_function("SQRT", 1, _sql_sqrt)
    return conn


def _is_finite_number(val: Any) -> bool:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return False
    return math.isfinite(float(val))


def _normalize_scalar(val: Any, *, list_sep: str = ",") -> Any:
    if val is None:
        return None
    if isinstance(val, bool):
        return 1 if val else 0
    if isinstance(val, int):
        return val
    if isinstance(val, float):
        return val if math.isfinite(val) else None
    if isinstance(val, str):
        return val
    if isinstance(val, list):
        return list_sep.join(str(x) for x in val)
    return str(val)


def _flatten_dict(
    data: dict[str, Any],
    *,
    prefix: str = "",
    special_list_seps: dict[str, str] | None = None,
    skip_keys: frozenset[str] = frozenset(),
) -> dict[str, Any]:
    out: dict[str, Any] = {}
    seps = special_list_seps or {}
    for raw_k, val in data.items():
        if raw_k in skip_keys:
            continue
        key = f"{prefix}_{raw_k}" if prefix else str(raw_k)
        if isinstance(val, dict):
            out.update(
                _flatten_dict(
                    val,
                    prefix=key,
                    special_list_seps=seps,
                    skip_keys=frozenset(),
                )
            )
        else:
            sep = seps.get(key, seps.get(raw_k, ","))
            out[key] = _normalize_scalar(val, list_sep=sep)
    return out


def _ingest_single_record(
    record: dict[str, Any], json_path: Path, source_dir_label: str
) -> tuple[str, dict[str, Any], list[tuple[str, int, float, float | None]]]:
    run_id = str(record.get("run_id") or json_path.stem)
    status = str(record.get("status", "unknown"))
    schema_version = (
        str(record["schema_version"])
        if record.get("schema_version") is not None
        else None
    )

    row: dict[str, Any] = {
        "run_id": run_id,
        "source_dir": source_dir_label,
        "schema_version": schema_version,
        "status": status,
    }
    residuals: list[tuple[str, int, float, float | None]] = []

    cfg = record.get("config")
    cfg_order: Any = None
    if isinstance(cfg, dict):
        flat_cfg = _flatten_dict(cfg)
        cfg_order = flat_cfg.get("order")
        row.update(flat_cfg)

    meta = record.get("metadata")
    if isinstance(meta, dict):
        flat_meta = _flatten_dict(meta)
        for k, v in flat_meta.items():
            if v is not None or k not in row:
                row[k] = v

    if status == "ok":
        ps = record.get("problem_stats")
        if isinstance(ps, dict):
            flat_ps = _flatten_dict(
                ps,
                special_list_seps={"full_sizes_1d": "x", "free_sizes_1d": "x"},
            )
            for k, v in flat_ps.items():
                if k in {"order", "continuity", "distortion"}:
                    if v is not None:
                        row[k] = v
                else:
                    row[k] = v

        timings = record.get("timings_sec")
        if isinstance(timings, dict):
            reps_raw = timings.get("solve_repeats")
            if isinstance(reps_raw, list):
                reps = [float(x) for x in reps_raw if _is_finite_number(x)]
                row["solve_repeats_count"] = len(reps)
                row["solve_std_sec"] = (
                    float(np.std(reps, ddof=1)) if len(reps) > 1 else 0.0
                )
            flat_t = _flatten_dict(timings, skip_keys=frozenset({"solve_repeats"}))
            # Backwards compatibility with schema v1.0 ("total" -> "total_sec")
            if "total" in flat_t and "total_sec" not in flat_t:
                flat_t["total_sec"] = flat_t.pop("total")
            row.update(flat_t)

        conv = record.get("convergence")
        if isinstance(conv, dict):
            hist_raw = conv.get("residual_history")
            if isinstance(hist_raw, list):
                hist = [float(x) for x in hist_raw if _is_finite_number(x)]
                row["residual_history_len"] = len(hist)
                r0 = next((v for v in hist if v > 0.0), None)
                for k, val in enumerate(hist):
                    rel = (val / r0) if (r0 is not None and val > 0.0) else None
                    residuals.append((run_id, k, float(val), rel))
            flat_c = _flatten_dict(conv, skip_keys=frozenset({"residual_history"}))
            row.update(flat_c)

        verif = record.get("verification")
        if isinstance(verif, dict):
            flat_v = _flatten_dict(verif)
            if "enabled" in flat_v:
                flat_v["verification_enabled"] = flat_v.pop("enabled")
            row.update(flat_v)

        sys_info = record.get("system")
        if isinstance(sys_info, dict):
            row.update(_flatten_dict(sys_info))
    else:
        if row.get("order") is None and cfg_order is not None:
            row["order"] = cfg_order

        timings = record.get("timings_sec")
        if isinstance(timings, dict):
            row.update(_flatten_dict(timings, skip_keys=frozenset({"solve_repeats"})))

        err = record.get("error")
        if isinstance(err, dict):
            flat_err = _flatten_dict(err, special_list_seps={"command": " "})
            for k, v in flat_err.items():
                col = k if k.startswith("error_") else f"error_{k}"
                row[col] = v

    # Protect core record columns from accidental overwrite by nested user keys
    row["run_id"] = run_id
    row["source_dir"] = source_dir_label
    row["schema_version"] = schema_version
    row["status"] = status
    return run_id, row, residuals


def _infer_column_affinity(col: str, values: list[Any]) -> str:
    if col in {"run_id", "source_dir", "schema_version", "status"}:
        return "TEXT"
    if col in KNOWN_REAL_COLUMNS:
        return "REAL"
    if col in KNOWN_INT_COLUMNS:
        return "INTEGER"

    non_null = [v for v in values if v is not None]
    if not non_null:
        return "TEXT"
    if all(isinstance(v, int) and not isinstance(v, bool) for v in non_null):
        return "INTEGER"
    if all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in non_null):
        return "REAL"
    return "TEXT"


def _compute_source_labels(dirs: list[Path]) -> list[str]:
    names = [d.name for d in dirs]
    counts = Counter(names)
    return [str(d.resolve()) if counts[d.name] > 1 else d.name for d in dirs]


def _safe_sort_df(df: pd.DataFrame, sort_cols: list[str]) -> pd.DataFrame:
    if not sort_cols or df.empty:
        return df
    try:
        return df.sort_values(by=sort_cols, kind="mergesort", na_position="last")
    except TypeError:
        return df.sort_values(
            by=sort_cols,
            kind="mergesort",
            na_position="last",
            key=lambda s: s.map(lambda v: "" if pd.isna(v) else str(v)),
        )


def build_database(
    result_dirs: Sequence[str | Path], out_db: str | Path
) -> BuildSummary:
    """Ingest one or more benchmark result directories into an atomic SQLite database."""
    if not result_dirs:
        raise ValueError("At least one result directory is required.")

    resolved_dirs = [Path(d).resolve() for d in result_dirs]
    for d in resolved_dirs:
        if not d.is_dir():
            raise FileNotFoundError(f"Result directory not found: {d}")

    source_labels = _compute_source_labels(resolved_dirs)

    winning_rows: dict[str, dict[str, Any]] = {}
    winning_residuals: dict[str, list[tuple[str, int, float, float | None]]] = {}
    meta_env_records: dict[str, str] = {}
    duplicate_skipped = 0

    for rdir, label in zip(resolved_dirs, source_labels):
        env_path = rdir / "env_metadata.json"
        if env_path.is_file():
            try:
                env_obj = json.loads(env_path.read_text(encoding="utf-8"))
                if isinstance(env_obj, dict):
                    meta_env_records[label] = json.dumps(env_obj, sort_keys=True)
            except Exception as exc:
                print(f"[WARN] Could not read {env_path}: {exc}", file=sys.stderr)

        runs_subdir = rdir / "runs"
        if not runs_subdir.is_dir():
            print(
                f"[WARN] Missing runs/ subdirectory in {rdir}; skipping.",
                file=sys.stderr,
            )
            continue

        for json_path in sorted(runs_subdir.glob("*.json")):
            try:
                with json_path.open("r", encoding="utf-8") as fh:
                    record = json.load(fh)
                if not isinstance(record, dict):
                    raise ValueError("JSON root is not an object")
            except Exception as exc:
                print(
                    f"[WARN] Skipping unreadable JSON {json_path}: {exc}",
                    file=sys.stderr,
                )
                continue

            run_id, row, res_rows = _ingest_single_record(record, json_path, label)

            if run_id in winning_rows:
                duplicate_skipped += 1
                prev = winning_rows[run_id]
                prev_ok = prev.get("status") == "ok"
                cur_ok = row.get("status") == "ok"
                if prev_ok and not cur_ok:
                    print(
                        f"[WARN] Duplicate run_id '{run_id}': keeping earlier 'ok' run "
                        f"over '{row.get('status')}' from {label}.",
                        file=sys.stderr,
                    )
                    continue
                print(
                    f"[WARN] Duplicate run_id '{run_id}': replacing earlier "
                    f"'{prev.get('status')}' run with '{row.get('status')}' from {label}.",
                    file=sys.stderr,
                )
            winning_rows[run_id] = row
            winning_residuals[run_id] = res_rows

    # Collect full ordered column list: fixed core + baseline + discovered extras
    fixed_cols = ["run_id", "source_dir", "schema_version", "status"]
    ordered_cols: list[str] = list(fixed_cols)
    seen_cols: set[str] = set(fixed_cols)
    for col in BASELINE_COLUMNS:
        if col not in seen_cols:
            ordered_cols.append(col)
            seen_cols.add(col)

    extra_cols: set[str] = set()
    for row in winning_rows.values():
        extra_cols.update(row.keys())

    seen_lower: dict[str, str] = {c.lower(): c for c in ordered_cols}
    for col in sorted(extra_cols - seen_cols):
        low = col.lower()
        if low in seen_lower:
            raise ValueError(
                f"Case-insensitive SQLite column collision between "
                f"'{seen_lower[low]}' and '{col}'."
            )
        seen_lower[low] = col
        ordered_cols.append(col)
        seen_cols.add(col)

    col_values: dict[str, list[Any]] = {c: [] for c in ordered_cols}
    for row in winning_rows.values():
        for c in ordered_cols:
            if c in row:
                col_values[c].append(row[c])

    out_path = Path(out_db).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_db = out_path.with_name(f".{out_path.name}.{os.getpid()}.tmp")
    if tmp_db.exists():
        tmp_db.unlink()

    total_residual_rows = 0
    try:
        conn = connect_db(tmp_db, read_only=False)
        try:
            col_defs = ['"run_id" TEXT PRIMARY KEY']
            for c in ordered_cols[1:]:
                aff = _infer_column_affinity(c, col_values[c])
                col_defs.append(f"{_quote_ident(c)} {aff}")

            conn.execute(f"CREATE TABLE runs ({', '.join(col_defs)})")
            conn.execute(
                """
                CREATE TABLE residuals (
                    run_id       TEXT NOT NULL,
                    iter         INTEGER NOT NULL,
                    residual     REAL NOT NULL,
                    rel_residual REAL,
                    PRIMARY KEY (run_id, iter),
                    FOREIGN KEY (run_id) REFERENCES runs(run_id)
                )
                """
            )
            conn.execute(
                "CREATE INDEX idx_residuals_run_iter ON residuals(run_id, iter)"
            )
            conn.execute(
                """
                CREATE TABLE meta_env (
                    source_dir    TEXT PRIMARY KEY,
                    metadata_json TEXT NOT NULL
                )
                """
            )

            # Insert runs
            if winning_rows:
                quoted_cols = ", ".join(_quote_ident(c) for c in ordered_cols)
                placeholders = ", ".join("?" for _ in ordered_cols)
                insert_sql = f"INSERT INTO runs ({quoted_cols}) VALUES ({placeholders})"
                run_tuples = [
                    tuple(row.get(c) for c in ordered_cols)
                    for row in winning_rows.values()
                ]
                conn.executemany(insert_sql, run_tuples)

            # Insert residuals
            all_res: list[tuple[str, int, float, float | None]] = []
            for run_id in winning_rows:
                all_res.extend(winning_residuals.get(run_id, ()))
            if all_res:
                conn.executemany(
                    "INSERT INTO residuals (run_id, iter, residual, rel_residual) "
                    "VALUES (?, ?, ?, ?)",
                    all_res,
                )
            total_residual_rows = len(all_res)

            # Insert meta_env
            if meta_env_records:
                conn.executemany(
                    "INSERT INTO meta_env (source_dir, metadata_json) VALUES (?, ?)",
                    list(meta_env_records.items()),
                )

            # Create derived runs_ok view (explicit base column list prevents collisions
            # if a user's custom metadata contains a derived column name like 'p').
            derived_set = set(DERIVED_RUNS_OK_COLUMNS)
            base_select = ", ".join(
                f"r.{_quote_ident(c)}" for c in ordered_cols if c not in derived_set
            )
            conn.execute(
                f"""
                CREATE VIEW runs_ok AS
                SELECT
                    {base_select},
                    r."order" AS p,
                    CASE
                        WHEN r.peak_rss_kb IS NOT NULL
                        THEN CAST(r.peak_rss_kb AS REAL) / 1024.0
                    END AS peak_rss_mb,
                    CASE
                        WHEN r.operator_assembly IS NOT NULL AND r.solve IS NOT NULL
                        THEN r.operator_assembly + COALESCE(r.prec_setup_total, 0.0) + r.solve
                    END AS pipeline_time_sec,
                    CASE
                        WHEN r.solve IS NOT NULL
                        THEN COALESCE(r.prec_setup_total, 0.0) + r.solve
                    END AS prec_and_solve_sec,
                    COALESCE(
                        r.total_sec,
                        CASE
                            WHEN r.operator_assembly IS NOT NULL AND r.solve IS NOT NULL
                            THEN r.operator_assembly + COALESCE(r.prec_setup_total, 0.0) + r.solve
                        END,
                        CASE
                            WHEN r.solve IS NOT NULL
                            THEN COALESCE(r.prec_setup_total, 0.0) + r.solve
                        END
                    ) AS total_time_sec,
                    CASE
                        WHEN r.num_free_dofs > 0 AND r.solve IS NOT NULL
                        THEN CAST(r.solve AS REAL) / r.num_free_dofs
                    END AS time_per_free_dof,
                    CASE
                        WHEN r.num_free_dofs > 0 AND r.operator_assembly IS NOT NULL
                        THEN CAST(r.operator_assembly AS REAL) / r.num_free_dofs
                    END AS assembly_time_per_free_dof,
                    CASE
                        WHEN r.solve > 0 AND r.prec_setup_total IS NOT NULL
                        THEN CAST(r.prec_setup_total AS REAL) / r.solve
                    END AS setup_to_solve_ratio,
                    CASE
                        WHEN r.prec_setup_total IS NOT NULL THEN
                            CASE
                                WHEN (
                                    r.prec_setup_total
                                    - COALESCE(r.prec_univariate_assembly, 0.0)
                                    - COALESCE(r.prec_eigendecomp, 0.0)
                                    - COALESCE(r.prec_fd_construct, 0.0)
                                ) < 0.0 THEN 0.0
                                ELSE (
                                    r.prec_setup_total
                                    - COALESCE(r.prec_univariate_assembly, 0.0)
                                    - COALESCE(r.prec_eigendecomp, 0.0)
                                    - COALESCE(r.prec_fd_construct, 0.0)
                                )
                            END
                    END AS prec_other_setup,
                    CASE
                        WHEN r.initial_norm > 0 AND r.final_norm IS NOT NULL
                        THEN CAST(r.final_norm AS REAL) / r.initial_norm
                    END AS final_rel_residual,
                    COALESCE(
                        r.h,
                        CASE
                            WHEN r.num_elements > 0 AND r.dim > 0
                            THEN POWER(CAST(r.num_elements AS REAL), -1.0 / r.dim)
                        END,
                        CASE
                            WHEN r.ref_levels IS NOT NULL
                            THEN POWER(2.0, -CAST(r.ref_levels AS REAL))
                        END
                    ) AS h_eff
                FROM runs r
                WHERE r.status = 'ok'
                """
            )
            conn.commit()
        finally:
            conn.close()

        os.replace(tmp_db, out_path)
    except BaseException:
        try:
            if tmp_db.exists():
                tmp_db.unlink()
        except OSError:
            pass
        raise

    ok_runs = sum(1 for r in winning_rows.values() if r.get("status") == "ok")
    failed_runs = len(winning_rows) - ok_runs
    return BuildSummary(
        db_path=out_path,
        total_runs=len(winning_rows),
        ok_runs=ok_runs,
        failed_runs=failed_runs,
        duplicate_runs_skipped=duplicate_skipped,
        residual_rows=total_residual_rows,
    )


def _detect_varying_and_constant(
    df: pd.DataFrame,
) -> tuple[list[str], dict[str, Any]]:
    varying: list[str] = []
    constants: dict[str, Any] = {}
    for col in CONFIG_CANDIDATE_KEYS:
        if col not in df.columns:
            continue
        non_null = df[col].dropna()
        if non_null.empty:
            continue
        uniq = non_null.unique()
        if len(uniq) > 1:
            varying.append(col)
        else:
            constants[col] = uniq[0]
    return varying, constants


def export_summary_csv(conn: sqlite3.Connection, out_csv: str | Path) -> Path:
    """Export full runs table left-joined with derived runs_ok metrics to CSV (no index)."""
    existing_cols = {
        row[1] for row in conn.execute("PRAGMA table_info(runs)").fetchall()
    }
    extra_derived = [c for c in DERIVED_RUNS_OK_COLUMNS if c not in existing_cols]
    if extra_derived:
        derived_select = ", ".join(
            f"ok.{_quote_ident(col)} AS {_quote_ident(col)}" for col in extra_derived
        )
        sql = (
            f"SELECT r.*, {derived_select} "
            f"FROM runs r LEFT JOIN runs_ok ok ON r.run_id = ok.run_id"
        )
    else:
        sql = "SELECT r.* FROM runs r"

    df = pd.read_sql_query(sql, conn)
    varying, _ = _detect_varying_and_constant(df)
    sort_cols = [c for c in varying if c in df.columns] + (
        ["run_id"] if "run_id" in df.columns else []
    )
    df = _safe_sort_df(df, sort_cols)

    out_path = Path(out_csv).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)
    return out_path


def _extract_concise_reason(stderr_tail: Any) -> str:
    if not isinstance(stderr_tail, str) or not stderr_tail.strip():
        return "(no stderr)"
    lines = [ln.strip() for ln in stderr_tail.splitlines() if ln.strip()]
    for marker in ("verification failed:", "mfem abort", "error"):
        for ln in lines:
            if marker in ln.lower():
                return ln[:120]
    return lines[-1][:120]


def _fmt_cell_scalar(val: Any) -> str:
    if val is None or pd.isna(val):
        return "-"
    if isinstance(val, (float, np.floating)):
        fv = float(val)
        if math.isfinite(fv) and fv.is_integer():
            return str(int(fv))
        return f"{fv:g}"
    return str(val)


def _fmt_num(val: Any, *, is_int: bool = False) -> str:
    if val is None or pd.isna(val):
        return "-"
    if is_int:
        try:
            fv = float(val)
            if not math.isfinite(fv):
                return "-"
            return f"{int(round(fv)):,}"
        except (TypeError, ValueError):
            return str(val)
    try:
        fv = float(val)
        if not math.isfinite(fv):
            return "-"
        if abs(fv) < 0.01 and fv != 0.0:
            return f"{fv:.4f}"
        if abs(fv) < 10.0:
            return f"{fv:.3f}"
        return f"{fv:.2f}"
    except (TypeError, ValueError):
        return str(val)


def _format_aligned_table(headers: list[str], rows: list[list[str]]) -> str:
    widths = [len(h) for h in headers]
    for r in rows:
        for i, cell in enumerate(r):
            if len(cell) > widths[i]:
                widths[i] = len(cell)
    sep = "  "
    lines = [
        sep.join(h.ljust(widths[i]) for i, h in enumerate(headers)),
        sep.join("-" * widths[i] for i in range(len(headers))),
    ]
    for r in rows:
        lines.append(sep.join(r[i].ljust(widths[i]) for i in range(len(headers))))
    return "\n".join(lines)


def print_console_report(
    conn: sqlite3.Connection,
    result_dirs: Sequence[Path],
    generated_paths: Sequence[Path] = (),
) -> None:
    """Print 5-section adaptive console benchmark report."""
    df = pd.read_sql_query("SELECT * FROM runs", conn)
    total = len(df)

    # 1. Header
    dir_names = ", ".join(Path(d).name for d in result_dirs) if result_dirs else "(db)"
    status_counts = Counter(df["status"].astype(str).tolist()) if total else Counter()
    ok_df = df[df["status"] == "ok"] if total else df
    nc_count = 0
    if not ok_df.empty and "converged" in ok_df.columns:
        nc_count = int((ok_df["converged"] == 0).sum())

    standard_statuses = ("ok", "timeout", "oom", "crash")
    extra_statuses = [
        f"{k}={v}" for k, v in sorted(status_counts.items()) if k not in standard_statuses
    ]
    status_parts = [
        f"total={total}",
        f"ok={status_counts.get('ok', 0)}",
        f"NC={nc_count}",
        f"timeout={status_counts.get('timeout', 0)}",
        f"oom={status_counts.get('oom', 0)}",
        f"crash={status_counts.get('crash', 0)}",
        *extra_statuses,
    ]

    print("=" * 78)
    print(f"Benchmark Report: {dir_names}")
    print("Status: " + " | ".join(status_parts))

    # Environment metadata from meta_env
    try:
        env_rows = conn.execute(
            "SELECT source_dir, metadata_json FROM meta_env ORDER BY source_dir"
        ).fetchall()
    except sqlite3.Error:
        env_rows = []
    for src, meta_json in env_rows:
        try:
            meta = json.loads(meta_json)
        except Exception:
            continue
        sha = str(meta.get("git_sha", "unknown"))[:8]
        dirty = "*" if meta.get("git_dirty") else ""
        cpu = str(meta.get("cpu_model", "unknown"))
        print(f"Env ({src}): git={sha}{dirty} | cpu={cpu}")

    varying, constants = _detect_varying_and_constant(df)
    if constants:
        const_str = ", ".join(
            f"{k}={_fmt_cell_scalar(v)}" for k, v in constants.items()
        )
        print(f"Fixed config: {const_str}")
    print("=" * 78)

    # 2. Adaptive aligned summary table
    if total == 0:
        print("No runs loaded.")
    else:
        sort_cols = [c for c in varying if c in df.columns] + ["run_id"]
        df_sorted = _safe_sort_df(df, sort_cols)
        headers = [*varying, "DoFs", "status", "iters", "asm_s", "setup_s", "solve_s"]
        table_rows: list[list[str]] = []
        for _, r in df_sorted.iterrows():
            st = str(r.get("status", "unknown"))
            if st == "ok" and pd.notna(r.get("converged")) and int(r["converged"]) == 0:
                st_disp = "ok(NC)"
            else:
                st_disp = st
            vals = [_fmt_cell_scalar(r.get(c)) for c in varying]
            vals.extend(
                [
                    _fmt_num(r.get("num_free_dofs"), is_int=True),
                    st_disp,
                    _fmt_num(r.get("iterations"), is_int=True),
                    _fmt_num(r.get("operator_assembly")),
                    _fmt_num(r.get("prec_setup_total")),
                    _fmt_num(r.get("solve")),
                ]
            )
            table_rows.append(vals)
        print(_format_aligned_table(headers, table_rows))

    # 3. Verification Anomaly Digest
    if not ok_df.empty and (
        "prec_sym_err" in ok_df.columns or "prec_stale_y_err" in ok_df.columns
    ):
        sym_bad = (
            pd.to_numeric(ok_df["prec_sym_err"], errors="coerce").fillna(0.0) > 1e-8
            if "prec_sym_err" in ok_df.columns
            else pd.Series(False, index=ok_df.index)
        )
        stale_bad = (
            pd.to_numeric(ok_df["prec_stale_y_err"], errors="coerce").fillna(0.0) > 1e-8
            if "prec_stale_y_err" in ok_df.columns
            else pd.Series(False, index=ok_df.index)
        )
        anomalies = ok_df[sym_bad | stale_bad]
        if not anomalies.empty:
            print("\nVerification Anomaly Digest (up to 10 runs with err > 1e-8):")
            for _, r in anomalies.head(10).iterrows():
                print(
                    f"  - {r['run_id']}: prec_sym_err={r.get('prec_sym_err')}, "
                    f"prec_stale_y_err={r.get('prec_stale_y_err')}"
                )

    # 4. Failure & Non-Convergence Digest
    failed_df = df[df["status"] != "ok"] if total else df
    if not failed_df.empty or nc_count > 0:
        print("\nFailure & Non-Convergence Digest:")
        if not failed_df.empty:
            grouped: Counter[tuple[str, Any, str]] = Counter()
            for _, r in failed_df.iterrows():
                st = str(r.get("status", "unknown"))
                rc = (
                    int(r["error_returncode"])
                    if pd.notna(r.get("error_returncode"))
                    else None
                )
                reason = _extract_concise_reason(r.get("error_stderr_tail"))
                grouped[(st, rc, reason)] += 1
            for (st, rc, reason), cnt in grouped.most_common():
                print(f"  - [{cnt}x] status={st} rc={rc}: {reason}")
        if nc_count > 0:
            nc_ids = ok_df[ok_df["converged"] == 0]["run_id"].tolist()[:10]
            print(f"  - [{nc_count}x] status=ok(NC): {', '.join(nc_ids)}")

    # 5. Generated Outputs
    if generated_paths:
        print("\nGenerated Outputs:")
        for p in generated_paths:
            print(f"  - {p}")
