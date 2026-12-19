"""Read-only SQL execution and chart InputContract enforcement.

Key guarantees:
  - Executes only validated read-only SELECT / WITH queries against ``results.db``.
  - Validates columns strictly by **name** (never position) and canonicalizes
    ``ChartData.df`` column order to ``required + optional`` so reordering
    columns in SQL ``SELECT`` never affects downstream renderers.
  - Extracts simple SQL projection aliases (e.g. ``SELECT p AS x, solve AS y``)
    into ``ChartData.column_sources`` so ``StyleResolver`` can auto-apply
    global ``[aliases]`` when axis labels are omitted.
"""

from __future__ import annotations

import dataclasses
import difflib
import re
import sqlite3
from pathlib import Path
from typing import Iterable, Mapping

import numpy as np
import pandas as pd

from .config_parser import validate_readonly_sql
from .database_catalog import connect_db

_ALIAS_EXPR_RE = re.compile(
    r'^(?:(?P<tbl>[A-Za-z_][A-Za-z0-9_]*)\.)?'
    r'(?:"(?P<qcol>[^"]+)"|(?P<col>[A-Za-z_][A-Za-z0-9_]*))'
    r'(?:\s+(?:AS\s+)?(?:"(?P<qalias>[^"]+)"|(?P<alias>[A-Za-z_][A-Za-z0-9_]*)))?$',
    re.IGNORECASE,
)


class QueryError(ValueError):
    """Raised when a chart SQL query fails execution or violates its InputContract."""


@dataclasses.dataclass(frozen=True)
class InputContract:
    """Declarative SQL DataFrame contract advertised by every chart plugin."""

    required: tuple[str, ...]
    optional: tuple[str, ...] = ()
    unique_keys: tuple[str, ...] = ()
    numeric_cols: tuple[str, ...] = ()
    allow_non_ok_null_y: bool = False
    description: str = ""

    @property
    def allowed(self) -> frozenset[str]:
        return frozenset(self.required) | frozenset(self.optional)


@dataclasses.dataclass(frozen=True)
class ChartData:
    """Validated, canonicalized, backend-agnostic tabular data for one chart."""

    df: pd.DataFrame
    columns: tuple[str, ...]
    column_sources: dict[str, str]
    row_count: int


def _split_top_level_commas(text: str) -> list[str]:
    parts: list[str] = []
    buf: list[str] = []
    depth = 0
    in_str: str | None = None
    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
        if in_str is not None:
            buf.append(ch)
            if ch == in_str:
                if i + 1 < n and text[i + 1] == in_str:
                    buf.append(text[i + 1])
                    i += 2
                    continue
                in_str = None
            i += 1
            continue
        if ch in ("'", '"'):
            in_str = ch
            buf.append(ch)
        elif ch == "(":
            depth += 1
            buf.append(ch)
        elif ch == ")":
            depth = max(0, depth - 1)
            buf.append(ch)
        elif ch == "," and depth == 0:
            parts.append("".join(buf))
            buf = []
        else:
            buf.append(ch)
        i += 1
    if buf:
        parts.append("".join(buf))
    return parts


def _strip_comments(sql: str) -> str:
    out: list[str] = []
    i, n = 0, len(sql)
    in_str: str | None = None
    while i < n:
        ch = sql[i]
        nxt = sql[i + 1] if i + 1 < n else ""
        if in_str is not None:
            out.append(ch)
            if ch == in_str:
                if nxt == in_str:
                    out.append(nxt)
                    i += 2
                    continue
                in_str = None
            i += 1
            continue
        if ch in ("'", '"'):
            in_str = ch
            out.append(ch)
            i += 1
        elif ch == "-" and nxt == "-":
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
        else:
            out.append(ch)
            i += 1
    return "".join(out)


def _find_top_level_keyword(sql: str, keyword: str, start: int = 0) -> int:
    """Find the first index of ``keyword`` at parenthesis depth 0 outside strings."""
    kw_upper = keyword.upper()
    kw_len = len(kw_upper)
    depth = 0
    in_str: str | None = None
    i = start
    n = len(sql)
    while i < n:
        ch = sql[i]
        if in_str is not None:
            if ch == in_str:
                if i + 1 < n and sql[i + 1] == in_str:
                    i += 2
                    continue
                in_str = None
            i += 1
            continue
        if ch in ("'", '"'):
            in_str = ch
            i += 1
            continue
        if ch == "(":
            depth += 1
            i += 1
            continue
        if ch == ")":
            depth = max(0, depth - 1)
            i += 1
            continue
        if depth == 0 and sql[i : i + kw_len].upper() == kw_upper:
            before_ok = i == 0 or not (sql[i - 1].isalnum() or sql[i - 1] == "_")
            after_idx = i + kw_len
            after_ok = after_idx >= n or not (
                sql[after_idx].isalnum() or sql[after_idx] == "_"
            )
            if before_ok and after_ok:
                return i
        i += 1
    return -1


def extract_column_sources(sql: str) -> dict[str, str]:
    """Extract simple ``source_col AS output_col`` mappings from the top-level SELECT.

    Examples:
      ``SELECT num_free_dofs AS x, r.solve AS y FROM runs_ok r``
      -> ``{"x": "num_free_dofs", "y": "solve"}``
    """
    cleaned = _strip_comments(sql).strip()
    sel_idx = _find_top_level_keyword(cleaned, "SELECT", 0)
    if sel_idx < 0:
        return {}
    proj_start = sel_idx + len("SELECT")
    from_idx = _find_top_level_keyword(cleaned, "FROM", proj_start)
    proj_text = cleaned[proj_start:from_idx] if from_idx > proj_start else cleaned[proj_start:]
    proj_text = re.sub(r"^\s*DISTINCT\b", "", proj_text, flags=re.IGNORECASE).strip()

    sources: dict[str, str] = {}
    for item in _split_top_level_commas(proj_text):
        expr = item.strip()
        if not expr or expr == "*" or expr.endswith(".*"):
            continue
        m = _ALIAS_EXPR_RE.match(expr)
        if not m:
            continue
        src_col = m.group("qcol") or m.group("col")
        out_col = m.group("qalias") or m.group("alias") or src_col
        if src_col and out_col:
            sources[out_col] = src_col
    return sources


def execute_raw_sql(conn: sqlite3.Connection, sql: str) -> pd.DataFrame:
    """Execute a validated read-only SQL query and return a raw DataFrame."""
    try:
        clean_sql = validate_readonly_sql(sql)
    except ValueError as exc:
        raise QueryError(str(exc)) from exc

    try:
        cur = conn.execute(clean_sql)
        rows = cur.fetchall()
        raw_cols = [desc[0] for desc in (cur.description or ())]
    except sqlite3.DatabaseError as exc:
        raise QueryError(f"SQL execution failed: {exc}") from exc

    if len(raw_cols) != len(set(raw_cols)):
        dups = sorted({c for c in raw_cols if raw_cols.count(c) > 1})
        raise QueryError(
            f"SQL query returned duplicate column name(s): {', '.join(dups)}."
        )

    return pd.DataFrame([tuple(r) for r in rows], columns=raw_cols)


def validate_dataframe(
    df: pd.DataFrame,
    contract: InputContract,
    *,
    plot_name: str = "<plot>",
    column_sources: Mapping[str, str] | None = None,
    positive_cols: Iterable[str] = (),
    allow_duplicates: bool = False,
    min_points: int | None = None,
    max_series: int | None = None,
    max_facets: int | None = None,
) -> ChartData:
    """Enforce ``contract`` and return a column-order-canonicalized ``ChartData``."""
    prefix = f"Plot {plot_name!r}"

    if df.empty:
        raise QueryError(f"{prefix}: Query returned 0 rows. Check WHERE filters.")

    # 1. Column name validation (strictly order-independent).
    present = list(df.columns)
    if len(present) != len(set(present)):
        dups = sorted({c for c in present if present.count(c) > 1})
        raise QueryError(f"{prefix}: Duplicate columns in query output: {dups}.")

    present_set = set(present)
    missing = [c for c in contract.required if c not in present_set]
    if missing:
        raise QueryError(
            f"{prefix}: Missing required SQL column(s): {', '.join(missing)}. "
            f"Returned columns: {', '.join(present)}."
        )

    extra = sorted(present_set - set(contract.allowed))
    if extra:
        hints: list[str] = []
        allowed_sorted = sorted(contract.allowed)
        for col in extra:
            matches = difflib.get_close_matches(col, allowed_sorted, n=1, cutoff=0.55)
            hints.append(f"{col!r} (did you mean {matches[0]!r}?)" if matches else repr(col))
        raise QueryError(
            f"{prefix}: Unexpected SQL column(s): {', '.join(hints)}. "
            f"Allowed columns: {', '.join(allowed_sorted)}."
        )

    # 2. Canonicalize column order (required order + optional order).
    # Guarantees downstream renderers are 100% invariant to SQL SELECT ordering.
    canonical_cols = tuple(
        [c for c in contract.required if c in present_set]
        + [c for c in contract.optional if c in present_set]
    )
    work = df.loc[:, list(canonical_cols)].reset_index(drop=True)

    # 3. Duplicate key check.
    if not allow_duplicates and contract.unique_keys:
        key_cols = [c for c in contract.unique_keys if c in work.columns]
        if key_cols:
            dup_mask = work.duplicated(subset=key_cols, keep=False)
            if dup_mask.any():
                sample = (
                    work.loc[dup_mask, key_cols]
                    .drop_duplicates()
                    .head(3)
                    .to_dict(orient="records")
                )
                raise QueryError(
                    f"{prefix}: Duplicate rows on unique key {tuple(key_cols)} "
                    f"(examples: {sample}). Add WHERE filters or GROUP BY / MEDIAN()."
                )

    # 4. Determine ok-row mask when non-ok failure stubs are permitted.
    if contract.allow_non_ok_null_y and "status" in work.columns:
        ok_mask = work["status"].fillna("ok").astype(str) == "ok"
    else:
        ok_mask = pd.Series(True, index=work.index)

    # 5. Numeric coercion & finiteness validation.
    for col in contract.numeric_cols:
        if col not in work.columns:
            continue
        series_num = pd.to_numeric(work[col], errors="coerce")
        check_mask = (
            ok_mask
            if (contract.allow_non_ok_null_y and col in ("y", "val"))
            else pd.Series(True, index=work.index)
        )
        if col in contract.required:
            bad_na = check_mask & series_num.isna()
            if bad_na.any():
                raise QueryError(
                    f"{prefix}: Column {col!r} contains {int(bad_na.sum())} "
                    "non-numeric or NULL value(s)."
                )
        bad_inf = check_mask & series_num.notna() & ~np.isfinite(series_num.to_numpy(dtype=float))
        if bad_inf.any():
            raise QueryError(
                f"{prefix}: Column {col!r} contains non-finite (inf/-inf) values."
            )
        work[col] = series_num

    # 6. Strict positivity check for log-scale columns.
    for col in positive_cols:
        if col not in work.columns:
            continue
        series_num = pd.to_numeric(work[col], errors="coerce")
        check_mask = (
            ok_mask
            if (contract.allow_non_ok_null_y and col in ("y", "val"))
            else pd.Series(True, index=work.index)
        )
        non_pos = check_mask & (series_num.isna() | (series_num <= 0.0))
        if non_pos.any():
            raise QueryError(
                f"{prefix}: Log-scale column {col!r} has {int(non_pos.sum())} value(s) <= 0 or NULL. "
                f"Add 'AND {col} > 0' to your SQL WHERE clause."
            )
        work[col] = series_num

    # 7. Minimum points per group (for line/curve plots).
    if min_points is not None and min_points > 1:
        gcols = [c for c in ("facet", "series") if c in work.columns]
        if gcols:
            for gkey, grp in work.groupby(gcols, dropna=False, sort=False):
                if len(grp) < min_points:
                    raise QueryError(
                        f"{prefix}: Group {gkey!r} has only {len(grp)} point(s) "
                        f"(min_points={min_points})."
                    )
        elif len(work) < min_points:
            raise QueryError(
                f"{prefix}: Query returned only {len(work)} point(s) (min_points={min_points})."
            )

    # 8. Cardinality limits (prevents unreadable plots from accidental unconstrained queries).
    if max_series is not None and "series" in work.columns:
        n_series = int(work["series"].nunique(dropna=True))
        if n_series > max_series:
            raise QueryError(
                f"{prefix}: Query produced {n_series} distinct series (max_series={max_series})."
            )
    if max_facets is not None and "facet" in work.columns:
        n_facets = int(work["facet"].nunique(dropna=True))
        if n_facets > max_facets:
            raise QueryError(
                f"{prefix}: Query produced {n_facets} distinct facets (max_facets={max_facets})."
            )

    clean_sources = {
        k: v for k, v in (column_sources or {}).items() if k in canonical_cols
    }
    return ChartData(
        df=work,
        columns=canonical_cols,
        column_sources=clean_sources,
        row_count=len(work),
    )


def run_chart_query(
    db_or_conn: str | Path | sqlite3.Connection,
    sql: str,
    contract: InputContract,
    *,
    plot_name: str = "<plot>",
    positive_cols: Iterable[str] = (),
    allow_duplicates: bool = False,
    min_points: int | None = None,
    max_series: int | None = None,
    max_facets: int | None = None,
) -> ChartData:
    """Execute ``sql`` against ``db_or_conn`` and return validated ``ChartData``."""
    owns_conn = not isinstance(db_or_conn, sqlite3.Connection)
    conn = connect_db(db_or_conn, read_only=True) if owns_conn else db_or_conn
    try:
        raw_df = execute_raw_sql(conn, sql)
    finally:
        if owns_conn:
            conn.close()

    col_sources = extract_column_sources(sql)
    return validate_dataframe(
        raw_df,
        contract,
        plot_name=plot_name,
        column_sources=col_sources,
        positive_cols=positive_cols,
        allow_duplicates=allow_duplicates,
        min_points=min_points,
        max_series=max_series,
        max_facets=max_facets,
    )
