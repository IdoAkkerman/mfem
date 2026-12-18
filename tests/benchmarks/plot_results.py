#!/usr/bin/env python3
"""Stage 3 CLI: Declarative SQL plotting & booktabs table generator."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys
from typing import Any

# Ensure sibling modules under tests/benchmarks/ are importable when invoked directly.
_THIS_DIR = Path(__file__).resolve().parent
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))

from db import build_database, connect_db  # noqa: E402
from plotting import (  # noqa: E402
    LabelResolver,
    ValidationError,
    execute_plot_sql,
    get_handler,
    load_plots_config,
    register_builtin_handlers,
)


def _parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Stage 3: Execute plots.toml queries against results.db and render PNG plots/tables."
    )
    parser.add_argument("results_db", help="Path to SQLite results.db file.")
    parser.add_argument("plots_toml", help="Path to plots.toml configuration file.")
    parser.add_argument(
        "--out-dir",
        default=None,
        help="Override [defaults].out_dir for graph PNG outputs.",
    )
    parser.add_argument(
        "--tables-dir",
        default=None,
        help="Override [defaults].tables_dir for booktabs table outputs.",
    )
    parser.add_argument(
        "--only",
        default=None,
        help="Comma-separated plot names (or subdir/name) to run.",
    )
    parser.add_argument(
        "--tag",
        default=None,
        help="Comma-separated tags; run plots matching at least one tag.",
    )
    parser.add_argument(
        "--validate-only",
        action="store_true",
        help="Execute SQL and handler.validate() for every selected plot without writing files.",
    )
    parser.add_argument(
        "--inspect",
        metavar="NAME",
        default=None,
        help="Execute SQL for a single plot name, print its DataFrame to stdout, validate, and exit.",
    )
    parser.add_argument(
        "--auto-build",
        nargs="+",
        metavar="DIR",
        default=None,
        help="Rebuild <results_db> from one or more result directories before plotting.",
    )
    return parser.parse_args(argv)


def _resolve_dir(override: str | None, default_val: str, db_parent: Path) -> Path:
    if override is not None:
        return Path(override).resolve()
    p = Path(default_val)
    return p if p.is_absolute() else (db_parent / p).resolve()


def _match_plot_key(spec: Any, token: str) -> bool:
    full_key = f"{spec.subdir}/{spec.name}" if spec.subdir else spec.name
    return token == spec.name or token == full_key


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    register_builtin_handlers()

    db_path = Path(args.results_db).resolve()
    if args.auto_build:
        try:
            summary = build_database(args.auto_build, db_path)
            print(
                f"[AUTO-BUILD] {summary.db_path} "
                f"(total={summary.total_runs}, ok={summary.ok_runs}, failed={summary.failed_runs})"
            )
        except Exception as exc:
            print(f"[ERROR] --auto-build failed: {exc}", file=sys.stderr)
            return 1

    if not db_path.is_file():
        print(f"[ERROR] SQLite database not found: {db_path}", file=sys.stderr)
        return 1

    try:
        config = load_plots_config(args.plots_toml)
    except Exception as exc:
        print(f"[ERROR] Failed to load plots config: {exc}", file=sys.stderr)
        return 1

    if args.inspect is not None:
        target_name = args.inspect.strip()
        matches = [p for p in config.plots if _match_plot_key(p, target_name)]
        if not matches:
            avail = [
                f"{p.subdir}/{p.name}" if p.subdir else p.name for p in config.plots
            ]
            print(
                f"[ERROR] --inspect unknown plot '{target_name}'. "
                f"Available: {', '.join(sorted(avail))}",
                file=sys.stderr,
            )
            return 1
        if len(matches) > 1:
            opts_str = ", ".join(f"{p.subdir}/{p.name}" for p in matches)
            print(
                f"[ERROR] --inspect '{target_name}' is ambiguous across subdirectories. "
                f"Specify one of: {opts_str}",
                file=sys.stderr,
            )
            return 1

        spec = matches[0]
        conn = connect_db(db_path, read_only=True)
        try:
            df = execute_plot_sql(conn, spec.sql)
            print(f"Plot: {spec.name} (kind={spec.kind})")
            print(f"Rows: {len(df)} | Columns: {list(df.columns)}")
            if len(df) > 100:
                print(df.head(100).to_string(index=False))
                print(f"... ({len(df) - 100} additional row(s) truncated)")
            else:
                print(df.to_string(index=False))
            handler = get_handler(spec.kind)
            handler.validate(df, spec)
            print(f"[PASS] Validation succeeded for '{spec.name}'.")
            return 0
        except ValidationError as exc:
            print(
                f"[ERROR] Validation failed for '{spec.name}': {exc}", file=sys.stderr
            )
            return 1
        finally:
            conn.close()

    selected = list(config.plots)
    if args.only:
        wanted = [n.strip() for n in args.only.split(",") if n.strip()]
        unknown = [
            n for n in wanted if not any(_match_plot_key(p, n) for p in config.plots)
        ]
        if unknown:
            avail = [
                f"{p.subdir}/{p.name}" if p.subdir else p.name for p in config.plots
            ]
            print(
                f"[ERROR] Unknown plot name(s) in --only: {', '.join(unknown)}. "
                f"Available: {', '.join(sorted(avail))}",
                file=sys.stderr,
            )
            return 1
        selected = [p for p in selected if any(_match_plot_key(p, n) for n in wanted)]

    if args.tag:
        wanted_tags = {t.strip() for t in args.tag.split(",") if t.strip()}
        selected = [p for p in selected if any(t in wanted_tags for t in p.tags)]

    if not selected:
        print("[WARN] No plots matched the selection criteria.", file=sys.stderr)
        return 0

    plots_dir = _resolve_dir(args.out_dir, config.defaults.out_dir, db_path.parent)
    tables_dir = _resolve_dir(
        args.tables_dir, config.defaults.tables_dir, db_path.parent
    )

    conn = connect_db(db_path, read_only=True)
    generated_files: list[Path] = []
    failed_count = 0
    succeeded_plots = 0

    try:
        for spec in selected:
            try:
                df = execute_plot_sql(conn, spec.sql)
                handler = get_handler(spec.kind)
                validated_df = handler.validate(df, spec)

                if args.validate_only:
                    print(f"[OK] {spec.name} ({spec.kind}, {len(validated_df)} rows)")
                    succeeded_plots += 1
                    continue

                base_dir = tables_dir if spec.kind == "table" else plots_dir
                labels = LabelResolver(config.label_maps, spec)
                out_paths = handler.render(
                    validated_df, spec, config.defaults, labels, base_dir
                )
                generated_files.extend(out_paths)
                succeeded_plots += 1
                print(
                    f"[OK] {spec.name} ({spec.kind}) -> "
                    + ", ".join(str(p) for p in out_paths)
                )
            except Exception as exc:
                failed_count += 1
                print(f"[ERROR] Plot '{spec.name}': {exc}", file=sys.stderr)
    finally:
        conn.close()

    print(
        f"Generated {len(generated_files)} file(s) from {succeeded_plots} plot(s); "
        f"failed: {failed_count}"
    )
    return 0 if failed_count == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
