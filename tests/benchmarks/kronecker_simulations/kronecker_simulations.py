#!/usr/bin/env python3
# tests/benchmarks/kronecker_simulations/kronecker_simulations.py
"""Minimal CLI orchestrator for ``kronecker_simulations``.

Usage examples:
  # Run benchmarks and immediately plot from that exact run folder
  python kronecker_simulations.py --run local --plot main -j 4

  # Run only (creates results/<timestamp>_<name>/ and results.db)
  python kronecker_simulations.py --run local --skip-plot -j 4

  # Resume an interrupted run (interactive picker, or explicit folder path/name)
  python kronecker_simulations.py --run local --resume --plot main -j 4
  python kronecker_simulations.py --run local --resume results/<folder> --skip-failed --plot main -j 4

  # Plot only (prompts latest folder [Y/n], or lets you pick from all folders)
  python kronecker_simulations.py --plot main --skip-run

  # Regenerate live exhaustive TOML reference docs under docs/
  python kronecker_simulations.py --generate-docs
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Callable, Sequence

if __package__ in (None, ""):
    _PKG_PARENT = str(Path(__file__).resolve().parent.parent)
    if _PKG_PARENT not in sys.path:
        sys.path.insert(0, _PKG_PARENT)

from kronecker_simulations.benchmark_runner import RunnerError, run_benchmarks  # noqa: E402
from kronecker_simulations.config_parser import (  # noqa: E402
    ConfigError,
    resolve_config_path,
    resolve_style_path,
)
from kronecker_simulations.database_catalog import (  # noqa: E402
    CatalogError,
    build_catalog,
    connect_db,
    format_catalog_summary,
)
from kronecker_simulations.data_query import QueryError, run_chart_query  # noqa: E402
from kronecker_simulations.doc_generator import write_all_docs  # noqa: E402
from kronecker_simulations.renderers import (  # noqa: E402
    get_chart_plugin,
    get_chart_schemas,
    get_table_kinds,
    register_builtin_charts,
)
from kronecker_simulations.schemas.plots_schema import load_plots_config  # noqa: E402
from kronecker_simulations.schemas.runs_schema import load_runs_config  # noqa: E402
from kronecker_simulations.schemas.style_schema import (  # noqa: E402
    StyleConfig,
    load_style_config,
)
from kronecker_simulations.style_resolver import StyleResolver  # noqa: E402

_PACKAGE_DIR = Path(__file__).resolve().parent
_RESUME_INTERACTIVE = "__INTERACTIVE__"


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="kronecker_simulations",
        description=(
            "Hardcode-free benchmarking and plotting orchestrator. "
            "Both --run and --plot are required unless skipped with --skip-run / --skip-plot."
        ),
    )
    parser.add_argument(
        "--run",
        default=None,
        metavar="CONFIG",
        help="Runs config name (e.g. 'local' -> configs/runs.local.toml) or file path.",
    )
    parser.add_argument(
        "--skip-run",
        action="store_true",
        help="Skip benchmark execution and select an existing results folder for plotting.",
    )
    parser.add_argument(
        "--resume",
        nargs="?",
        const=_RESUME_INTERACTIVE,
        default=None,
        metavar="DIR",
        help=(
            "Resume an existing benchmark folder (requires --run). "
            "Pass a folder path/name, or omit DIR to pick interactively."
        ),
    )
    parser.add_argument(
        "--skip-failed",
        action="store_true",
        help=(
            "With --resume, also skip runs already recorded as timeout/crash/oom "
            "instead of retrying them."
        ),
    )
    parser.add_argument(
        "--plot",
        default=None,
        metavar="CONFIG",
        help="Plots config name (e.g. 'main' -> configs/plots.main.toml) or file path.",
    )
    parser.add_argument(
        "--skip-plot",
        action="store_true",
        help="Skip plotting after benchmark execution and database creation.",
    )
    parser.add_argument(
        "-j",
        "--jobs",
        type=int,
        default=1,
        metavar="N",
        help="Parallel worker count for --run (default: 1).",
    )
    parser.add_argument(
        "--generate-docs",
        action="store_true",
        help="Regenerate exhaustive live Markdown reference docs into docs/ and exit.",
    )
    return parser


def list_benchmark_folders(results_root: Path) -> list[Path]:
    """Return valid benchmark folders under ``results_root`` sorted newest-first."""
    if not results_root.is_dir():
        return []
    folders: list[Path] = []
    for entry in results_root.iterdir():
        if not entry.is_dir() or entry.name.startswith("."):
            continue
        runs_sub = entry / "runs"
        has_runs = runs_sub.is_dir() and any(
            not p.name.startswith(".") for p in runs_sub.glob("*.json")
        )
        has_db = (entry / "results.db").is_file()
        if has_runs or has_db:
            folders.append(entry)
    folders.sort(key=lambda p: (p.name, p.stat().st_mtime), reverse=True)
    return folders


def _count_runs_in_folder(folder: Path) -> int:
    runs_sub = folder / "runs"
    if runs_sub.is_dir():
        return sum(1 for p in runs_sub.glob("*.json") if not p.name.startswith("."))
    return 0


def select_benchmark_folder(
    results_root: Path,
    *,
    input_fn: Callable[[str], str] = input,
    output_fn: Callable[[str], None] = print,
    action_label: str = "Use",
) -> Path | None:
    """Prompt user to confirm the latest folder or pick from an enumerated list."""
    folders = list_benchmark_folders(results_root)
    if not folders:
        output_fn(
            f"No benchmark folders found in '{results_root}'. "
            "Run without --skip-run / --resume first."
        )
        return None

    latest = folders[0]
    try:
        answer = input_fn(
            f"{action_label} latest benchmark folder '{latest}'? [Y/n] "
        ).strip().lower()
    except EOFError:
        return latest

    if answer in ("", "y", "yes"):
        return latest

    if len(folders) == 1:
        output_fn("No other benchmark folders available; cancelled.")
        return None

    output_fn("Select a benchmark folder:")
    for idx, folder in enumerate(folders, start=1):
        n_runs = _count_runs_in_folder(folder)
        output_fn(f"  [{idx}] {folder.name}  ({n_runs} runs)")

    while True:
        try:
            choice = input_fn("Enter number (or 'q' to cancel): ").strip().lower()
        except EOFError:
            return None
        if choice in ("q", "quit", ""):
            output_fn("Cancelled.")
            return None
        if choice.isdigit():
            num = int(choice)
            if 1 <= num <= len(folders):
                return folders[num - 1]
        output_fn(f"Invalid selection {choice!r}. Enter 1..{len(folders)} or 'q'.")


def resolve_resume_dir(
    spec: str,
    *,
    project_root: Path,
    output_root: Path,
) -> Path:
    """Resolve an explicit ``--resume <DIR>`` argument and verify it is a run folder."""
    raw = Path(spec)
    candidates: list[Path] = [raw]
    if not raw.is_absolute():
        candidates.append(project_root / raw)
        candidates.append(output_root / raw)

    for cand in candidates:
        if cand.is_dir():
            resolved = cand.resolve()
            if not (resolved / "runs").is_dir():
                raise RunnerError(
                    f"Resume directory does not contain a 'runs/' subdirectory: {resolved}"
                )
            return resolved

    tried = ", ".join(str(c) for c in dict.fromkeys(candidates))
    raise RunnerError(f"Resume directory not found: {spec!r} (tried: {tried}).")


def _load_saved_views(run_dir: Path) -> dict[str, str]:
    env_path = run_dir / "env_metadata.json"
    if not env_path.is_file():
        return {}
    try:
        data = json.loads(env_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    views = data.get("program_views")
    if isinstance(views, dict):
        return {str(k): str(v) for k, v in views.items()}
    return {}


def _needs_db_rebuild(run_dir: Path) -> bool:
    db_path = run_dir / "results.db"
    if not db_path.is_file():
        return True
    runs_sub = run_dir / "runs"
    if not runs_sub.is_dir():
        return False
    db_mtime = db_path.stat().st_mtime
    return any(
        jf.stat().st_mtime > db_mtime
        for jf in runs_sub.glob("*.json")
        if not jf.name.startswith(".")
    )


def execute_plot_phase(
    run_dir: Path,
    plot_spec: str,
    *,
    configs_dir: Path,
    views: dict[str, str] | None = None,
    log_fn: Callable[[str], None] = print,
) -> int:
    """Validate plots/style configs, ensure results.db exists, and render every plot."""
    register_builtin_charts()
    plot_path = resolve_config_path(plot_spec, "plots", configs_dir)
    plots_cfg = load_plots_config(
        plot_path,
        get_chart_schemas(),
        table_kinds=get_table_kinds(),
    )

    style_path = resolve_style_path(plots_cfg.style, configs_dir)
    style_cfg = load_style_config(style_path)
    log_fn(f"Using style: {style_path}")

    db_path = run_dir / "results.db"
    if _needs_db_rebuild(run_dir):
        active_views = views if views is not None else _load_saved_views(run_dir)
        manifest = build_catalog([run_dir], db_path=db_path, views=active_views)
        log_fn(format_catalog_summary(manifest))

    conn = connect_db(db_path, read_only=True)
    ok_count = 0
    err_count = 0
    try:
        for plot_def in plots_cfg.plots:
            try:
                plugin = get_chart_plugin(plot_def.kind)
                chart_data = run_chart_query(
                    conn,
                    plot_def.sql,
                    plugin.contract,
                    plot_name=plot_def.name,
                    positive_cols=plugin.positive_cols(plot_def.options),
                    **plugin.query_limits(plot_def.options),
                )
                resolver = StyleResolver(style_cfg, plot_def)
                base_root = plots_cfg.tables_dir if plugin.is_table else plots_cfg.out_dir
                target_base = run_dir / base_root / plot_def.subdir / plot_def.name
                written = plugin.render(chart_data, plot_def.options, resolver, target_base)
                joined = ", ".join(str(p) for p in written)
                log_fn(f"[OK] {plot_def.name} ({plot_def.kind}) -> {joined}")
                ok_count += 1
            except (QueryError, ConfigError, ValueError, OSError) as exc:
                log_fn(f"[ERROR] Plot {plot_def.name!r}: {exc}")
                err_count += 1
    finally:
        conn.close()

    log_fn(f"[PLOTS DONE] ok={ok_count} errors={err_count} total={ok_count + err_count}")
    return 0 if err_count == 0 else 1


def main(
    argv: Sequence[str] | None = None,
    *,
    project_root: Path | None = None,
    configs_dir: Path | None = None,
    docs_dir: Path | None = None,
    results_root: Path | None = None,
    input_fn: Callable[[str], str] = input,
    output_fn: Callable[[str], None] = print,
) -> int:
    """CLI entry point (injectable paths and I/O for clean isolated testing)."""
    parser = _build_arg_parser()
    args = parser.parse_args(argv)

    root = project_root.resolve() if project_root is not None else Path.cwd().resolve()
    cfg_dir = configs_dir.resolve() if configs_dir is not None else (_PACKAGE_DIR / "configs")
    doc_dir = docs_dir.resolve() if docs_dir is not None else (_PACKAGE_DIR / "docs")
    res_root = results_root.resolve() if results_root is not None else (root / "results")

    if args.generate_docs:
        global_style_path = cfg_dir / "style.global.toml"
        style_cfg: StyleConfig | None = None
        if global_style_path.is_file():
            try:
                style_cfg = load_style_config(global_style_path)
            except ConfigError as exc:
                output_fn(f"[ERROR] Failed to load {global_style_path}: {exc}")
                return 2
        written = write_all_docs(doc_dir, style_cfg)
        for p in written:
            output_fn(f"[DOC] {p}")
        return 0

    if args.jobs < 1:
        output_fn("[ERROR] -j/--jobs must be >= 1.")
        return 2
    if args.run and args.skip_run:
        output_fn("[ERROR] Cannot specify both --run and --skip-run.")
        return 2
    if args.resume is not None and args.skip_run:
        output_fn("[ERROR] Cannot combine --resume with --skip-run.")
        return 2
    if args.skip_failed and args.resume is None:
        output_fn("[ERROR] --skip-failed requires --resume.")
        return 2
    if args.plot and args.skip_plot:
        output_fn("[ERROR] Cannot specify both --plot and --skip-plot.")
        return 2
    if not args.run and not args.skip_run:
        output_fn("[ERROR] Must specify --run <config> or --skip-run.")
        return 2
    if not args.plot and not args.skip_plot:
        output_fn("[ERROR] Must specify --plot <config> or --skip-plot.")
        return 2
    if args.skip_run and args.skip_plot:
        output_fn("[ERROR] Nothing to do: both --skip-run and --skip-plot were specified.")
        return 2

    active_run_dir: Path | None = None
    active_views: dict[str, str] | None = None
    exit_code = 0

    try:
        if args.run:
            runs_path = resolve_config_path(args.run, "runs", cfg_dir)
            runs_cfg, prog_cfg = load_runs_config(runs_path, configs_dir=cfg_dir)

            resolved_resume_dir: Path | None = None
            if args.resume is not None:
                exp_out = Path(runs_cfg.experiment.output_root)
                out_root = exp_out if exp_out.is_absolute() else (root / exp_out)
                if args.resume == _RESUME_INTERACTIVE:
                    resolved_resume_dir = select_benchmark_folder(
                        out_root,
                        input_fn=input_fn,
                        output_fn=output_fn,
                        action_label="Resume",
                    )
                    if resolved_resume_dir is None:
                        return 1
                else:
                    resolved_resume_dir = resolve_resume_dir(
                        args.resume, project_root=root, output_root=out_root
                    )
                output_fn(
                    f"Resuming benchmark folder: {resolved_resume_dir} "
                    f"(retry_failed={not args.skip_failed})"
                )

            summary = run_benchmarks(
                runs_cfg,
                prog_cfg,
                jobs=args.jobs,
                project_root=root,
                runs_config_path=runs_path,
                resume_dir=resolved_resume_dir,
                retry_failed=(not args.skip_failed),
                log_fn=output_fn,
            )
            active_run_dir = summary.run_dir
            active_views = dict(prog_cfg.views) if prog_cfg is not None else {}
            manifest = build_catalog(
                [active_run_dir],
                db_path=active_run_dir / "results.db",
                views=active_views,
            )
            output_fn(format_catalog_summary(manifest))
            if summary.failed > 0:
                exit_code = 1

        if args.plot:
            if active_run_dir is None:
                active_run_dir = select_benchmark_folder(
                    res_root, input_fn=input_fn, output_fn=output_fn
                )
                if active_run_dir is None:
                    return 1
            plot_rc = execute_plot_phase(
                active_run_dir,
                args.plot,
                configs_dir=cfg_dir,
                views=active_views,
                log_fn=output_fn,
            )
            if plot_rc != 0:
                exit_code = 1
    except (ConfigError, RunnerError, CatalogError) as exc:
        output_fn(f"[ERROR] {exc}")
        return 2

    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
