#!/usr/bin/env python3
"""Stage 2 CLI: Build SQLite results.db from one or more benchmark result directories."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

# Ensure sibling modules under tests/benchmarks/ are importable when invoked directly.
_THIS_DIR = Path(__file__).resolve().parent
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))

from db import (  # noqa: E402
    build_database,
    connect_db,
    export_summary_csv,
    print_console_report,
)


def _parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Stage 2: Ingest benchmark run JSONs into SQLite results.db."
    )
    parser.add_argument(
        "result_dirs",
        nargs="+",
        help="One or more benchmark result directories containing runs/*.json.",
    )
    parser.add_argument(
        "--out",
        dest="out_db",
        default=None,
        help="Output SQLite DB path (default: <result_dir>/results.db if 1 dir; required if >1 dirs).",
    )
    parser.add_argument(
        "--csv",
        dest="out_csv",
        default=None,
        help="Optional output path for summary.csv export.",
    )
    parser.add_argument(
        "--report",
        action="store_true",
        help="Print adaptive console summary report after building.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    dirs = [Path(d).resolve() for d in args.result_dirs]

    for d in dirs:
        if not d.is_dir():
            print(f"[ERROR] Result directory not found: {d}", file=sys.stderr)
            return 1

    if args.out_db is None:
        if len(dirs) > 1:
            print(
                "[ERROR] --out PATH is required when ingesting multiple result directories.",
                file=sys.stderr,
            )
            return 1
        out_db = dirs[0] / "results.db"
    else:
        out_db = Path(args.out_db).resolve()

    try:
        summary = build_database(dirs, out_db)
    except Exception as exc:
        print(f"[ERROR] Failed to build database: {exc}", file=sys.stderr)
        return 1

    generated: list[Path] = [summary.db_path]
    conn = connect_db(summary.db_path, read_only=True)
    try:
        if args.out_csv is not None:
            csv_path = export_summary_csv(conn, args.out_csv)
            generated.append(csv_path)

        if args.report:
            print_console_report(conn, dirs, generated)
        else:
            print(
                f"[OK] Built {summary.db_path} "
                f"(total={summary.total_runs}, ok={summary.ok_runs}, "
                f"failed={summary.failed_runs}, duplicates_skipped={summary.duplicate_runs_skipped}, "
                f"residuals={summary.residual_rows})"
            )
    finally:
        conn.close()

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
