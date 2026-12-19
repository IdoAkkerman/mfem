# tests/benchmarks/kronecker_simulations/benchmark_runner.py
"""Generic, hardcode-free parallel benchmark runner.

Executes any binary that writes the universal 4-bucket JSON format to its
``--out-file`` flag, captures timeouts/crashes/OOMs as atomic JSON stubs,
injects run metadata, records environment provenance, and supports ``-j``
parallel execution and safe resume.
"""

from __future__ import annotations

import dataclasses
import datetime as _dt
import json
import os
import platform
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Callable, Mapping

from .schemas.program_schema import ProgramCliConfig, ProgramConfig
from .schemas.runs_schema import RunCase, RunsConfig, expand_runs_config

_MAX_STDERR_CHARS = 4000
_TERMINAL_STATUSES = frozenset({"ok", "timeout", "crash", "oom"})
_OOM_STDERR_MARKERS = (
    "bad_alloc",
    "out of memory",
    "cannot allocate memory",
    "memory exhausted",
    "failed to allocate",
)


def _classify_nonzero_status(returncode: int, stderr: str) -> str:
    if returncode in (-9, 137):
        return "oom"
    low = stderr.lower()
    if any(marker in low for marker in _OOM_STDERR_MARKERS):
        return "oom"
    return "crash"

class RunnerError(RuntimeError):
    """Raised when pre-flight checks fail before launching benchmark processes."""


@dataclasses.dataclass(frozen=True)
class CaseResult:
    """Outcome of a single executed or resumed RunCase."""

    run_id: str
    status: str  # "ok" | "timeout" | "crash" | "oom" | "skipped"
    elapsed_sec: float
    returncode: int | None
    json_path: Path
    message: str = ""


@dataclasses.dataclass(frozen=True)
class RunSummary:
    """Aggregate summary returned after a benchmark sweep finishes."""

    run_dir: Path
    total: int
    ok: int
    failed: int
    skipped: int
    status_counts: dict[str, int]
    elapsed_sec: float
    results: list[CaseResult]


def _resolve_relative(path_str: str, base_dir: Path) -> Path:
    p = Path(path_str)
    return p if p.is_absolute() else (base_dir / p)


def _atomic_write_json(payload: Mapping[str, Any], target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.parent / f".{target.name}.{os.getpid()}.tmp"
    try:
        tmp.write_text(
            json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8"
        )
        os.replace(tmp, target)
    except Exception:
        if tmp.exists():
            tmp.unlink()
        raise


def build_command(
    exec_path: Path,
    case: RunCase,
    out_file: Path,
    cli_cfg: ProgramCliConfig,
) -> list[str]:
    """Translate a RunCase into a generic CLI invocation using ``cli_cfg``."""
    cmd: list[str] = [str(exec_path)]
    for key in sorted(case.cli_params):
        val = case.cli_params[key]
        kebab = key.replace("_", "-")
        if isinstance(val, bool):
            flag = (
                f"{cli_cfg.flag_prefix}{kebab}"
                if val
                else f"{cli_cfg.bool_negation_prefix}{kebab}"
            )
            cmd.append(flag)
        else:
            cmd.extend([f"{cli_cfg.flag_prefix}{kebab}", str(val)])

    cmd.extend([cli_cfg.out_file_flag, str(out_file)])
    if cli_cfg.run_id_flag:
        cmd.extend([cli_cfg.run_id_flag, case.run_id])
    if cli_cfg.quiet_flag:
        cmd.append(cli_cfg.quiet_flag)
    return cmd


def preflight_check(
    runs_cfg: RunsConfig,
    cases: list[RunCase],
    *,
    project_root: Path,
) -> tuple[Path, Path, Path]:
    """Validate executable, working directory, and every referenced path alias."""
    exec_path = _resolve_relative(runs_cfg.experiment.executable, project_root)
    if not exec_path.is_file():
        raise RunnerError(
            f"Executable not found: {exec_path} "
            f"(from executable={runs_cfg.experiment.executable!r}, root={project_root})."
        )
    if not os.access(exec_path, os.X_OK):
        raise RunnerError(f"Executable is not marked executable (+x): {exec_path}")

    working_dir = _resolve_relative(runs_cfg.experiment.working_dir, project_root)
    if not working_dir.is_dir():
        raise RunnerError(f"Working directory does not exist: {working_dir}")

    output_root = _resolve_relative(runs_cfg.experiment.output_root, project_root)

    checked_paths: set[str] = set()
    for case in cases:
        for param_key, rel_path in case.resolved_paths.items():
            if rel_path in checked_paths:
                continue
            checked_paths.add(rel_path)
            full_path = _resolve_relative(rel_path, working_dir)
            if not full_path.exists():
                raise RunnerError(
                    f"Path alias for parameter {param_key!r} not found: {full_path} "
                    f"(from {rel_path!r}, working_dir={working_dir})."
                )

    return exec_path.resolve(), working_dir.resolve(), output_root.resolve()


def _collect_env_metadata(
    runs_cfg: RunsConfig,
    program_cfg: ProgramConfig | None,
    project_root: Path,
) -> dict[str, Any]:
    git_rev = "unknown"
    try:
        proc = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=str(project_root),
            capture_output=True,
            text=True,
            timeout=2.0,
            check=False,
        )
        if proc.returncode == 0 and proc.stdout.strip():
            git_rev = proc.stdout.strip()
    except OSError:
        pass

    meta: dict[str, Any] = {
        "experiment_name": runs_cfg.experiment.name,
        "timestamp_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(),
        "hostname": platform.node(),
        "platform": platform.platform(),
        "python_version": platform.python_version(),
        "cpu_count": os.cpu_count() or 1,
        "git_rev": git_rev,
        "executable": runs_cfg.experiment.executable,
        "timeout_sec": runs_cfg.experiment.timeout_sec,
    }
    if program_cfg is not None and program_cfg.views:
        meta["program_views"] = dict(program_cfg.views)
    return meta


def _make_stub_payload(
    case: RunCase,
    *,
    status: str,
    returncode: int | None,
    stderr: str,
) -> dict[str, Any]:
    return {
        "schema_version": "1",
        "run_id": case.run_id,
        "status": status,
        "metadata": dict(case.metadata),
        "params": dict(case.cli_params),
        "metrics": {},
        "timings": {},
        "series": {},
        "error": {
            "returncode": returncode,
            "stderr": stderr[:_MAX_STDERR_CHARS],
        },
    }


def _check_required_metrics(
    payload: Mapping[str, Any], required: list[str]
) -> list[str]:
    if not required:
        return []
    available: set[str] = set()
    for bucket in ("metadata", "params", "metrics", "timings"):
        bobj = payload.get(bucket)
        if isinstance(bobj, Mapping):
            available.update(bobj.keys())
    return [k for k in required if k not in available]


def _should_skip_existing(final_json: Path, *, retry_failed: bool) -> str | None:
    """Return existing status if ``final_json`` should be skipped on resume, else None."""
    if not final_json.is_file():
        return None
    try:
        existing = json.loads(final_json.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    if not isinstance(existing, dict):
        return None
    status = existing.get("status")
    if not isinstance(status, str):
        return None
    if status == "ok":
        return "ok"
    if not retry_failed and status in _TERMINAL_STATUSES:
        return status
    return None


def _execute_single_case(
    case: RunCase,
    *,
    exec_path: Path,
    working_dir: Path,
    runs_dir: Path,
    cli_cfg: ProgramCliConfig,
    timeout_sec: float,
    env: dict[str, str],
    required_metrics: list[str],
    resume: bool,
    retry_failed: bool,
) -> CaseResult:
    final_json = runs_dir / f"{case.run_id}.json"
    if resume:
        existing_status = _should_skip_existing(final_json, retry_failed=retry_failed)
        if existing_status is not None:
            return CaseResult(
                run_id=case.run_id,
                status="skipped",
                elapsed_sec=0.0,
                returncode=0 if existing_status == "ok" else None,
                json_path=final_json,
                message=(
                    f"prior={existing_status}" if existing_status != "ok" else ""
                ),
            )

    tmp_json = runs_dir / f".{case.run_id}.{os.getpid()}.raw.json"
    if tmp_json.exists():
        tmp_json.unlink()

    cmd = build_command(exec_path, case, tmp_json, cli_cfg)
    t0 = time.monotonic()
    try:
        proc = subprocess.run(
            cmd,
            cwd=str(working_dir),
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout_sec,
            check=False,
        )
        elapsed = time.monotonic() - t0
    except subprocess.TimeoutExpired as exc:
        elapsed = time.monotonic() - t0
        if tmp_json.exists():
            tmp_json.unlink()
        stderr_txt = ""
        if isinstance(exc.stderr, bytes):
            stderr_txt = exc.stderr.decode("utf-8", errors="replace")
        elif isinstance(exc.stderr, str):
            stderr_txt = exc.stderr
        stub = _make_stub_payload(
            case, status="timeout", returncode=-15, stderr=stderr_txt
        )
        _atomic_write_json(stub, final_json)
        return CaseResult(
            run_id=case.run_id,
            status="timeout",
            elapsed_sec=elapsed,
            returncode=-15,
            json_path=final_json,
            message=f"timeout>{timeout_sec:g}s",
        )

    if proc.returncode != 0:
        if tmp_json.exists():
            tmp_json.unlink()
        err_text = proc.stderr or proc.stdout or ""
        status = _classify_nonzero_status(proc.returncode, err_text)
        stub = _make_stub_payload(
            case,
            status=status,
            returncode=proc.returncode,
            stderr=err_text,
        )
        _atomic_write_json(stub, final_json)
        return CaseResult(
            run_id=case.run_id,
            status=status,
            elapsed_sec=elapsed,
            returncode=proc.returncode,
            json_path=final_json,
            message=f"rc={proc.returncode}",
        )

    try:
        if not tmp_json.is_file():
            raise ValueError(f"Binary exited 0 but did not write {tmp_json}.")
        payload = json.loads(tmp_json.read_text(encoding="utf-8"))
        if not isinstance(payload, dict):
            raise ValueError("Binary JSON root must be an object.")
    except (OSError, json.JSONDecodeError, ValueError) as exc:
        if tmp_json.exists():
            tmp_json.unlink()
        stub = _make_stub_payload(
            case,
            status="crash",
            returncode=0,
            stderr=f"Invalid JSON output: {exc}",
        )
        _atomic_write_json(stub, final_json)
        return CaseResult(
            run_id=case.run_id,
            status="crash",
            elapsed_sec=elapsed,
            returncode=0,
            json_path=final_json,
            message=str(exc),
        )
    finally:
        if tmp_json.exists():
            tmp_json.unlink()

    payload.setdefault("schema_version", "1")
    payload["run_id"] = case.run_id
    payload.setdefault("status", "ok")

    merged_meta = dict(case.metadata)
    if isinstance(payload.get("metadata"), dict):
        merged_meta.update(payload["metadata"])
    payload["metadata"] = merged_meta

    merged_params = dict(case.cli_params)
    if isinstance(payload.get("params"), dict):
        merged_params.update(payload["params"])
    payload["params"] = merged_params

    missing_req = _check_required_metrics(payload, required_metrics)
    if missing_req:
        stub = _make_stub_payload(
            case,
            status="crash",
            returncode=0,
            stderr=f"Missing required_metrics in JSON output: {', '.join(missing_req)}",
        )
        _atomic_write_json(stub, final_json)
        return CaseResult(
            run_id=case.run_id,
            status="crash",
            elapsed_sec=elapsed,
            returncode=0,
            json_path=final_json,
            message=f"missing {', '.join(missing_req)}",
        )

    _atomic_write_json(payload, final_json)
    return CaseResult(
        run_id=case.run_id,
        status=str(payload["status"]),
        elapsed_sec=elapsed,
        returncode=0,
        json_path=final_json,
    )


def run_benchmarks(
    runs_cfg: RunsConfig,
    program_cfg: ProgramConfig | None = None,
    *,
    jobs: int = 1,
    project_root: str | Path | None = None,
    runs_config_path: str | Path | None = None,
    resume_dir: str | Path | None = None,
    retry_failed: bool = True,
    log_fn: Callable[[str], None] = print,
) -> RunSummary:
    """Expand and execute all benchmark cases, returning a ``RunSummary``."""
    if jobs < 1:
        raise ValueError(f"jobs must be >= 1 (got {jobs}).")

    root = Path(project_root).resolve() if project_root is not None else Path.cwd().resolve()
    cases = expand_runs_config(runs_cfg, program_cfg)
    if not cases:
        raise RunnerError("Runs configuration expanded to 0 executable cases.")

    exec_path, working_dir, output_root = preflight_check(
        runs_cfg, cases, project_root=root
    )
    cli_cfg = program_cfg.cli if program_cfg is not None else ProgramCliConfig()

    if resume_dir is not None:
        run_dir = Path(resume_dir).resolve()
        if not run_dir.is_dir():
            raise RunnerError(f"Resume directory does not exist: {run_dir}")
        runs_dir = run_dir / "runs"
        if not runs_dir.is_dir():
            raise RunnerError(
                f"Resume directory does not look like a benchmark folder "
                f"(missing 'runs/' subdirectory): {run_dir}"
            )
        # Clean up any partial hidden temp files left behind by an interrupted run.
        for stale in runs_dir.glob(".*.raw.json"):
            try:
                stale.unlink()
            except OSError:
                pass
    else:
        stamp = _dt.datetime.now().strftime("%Y%m%d_%H%M%S")
        candidate = output_root / f"{stamp}_{runs_cfg.experiment.name}"
        suffix = 1
        while candidate.exists():
            candidate = output_root / f"{stamp}_{runs_cfg.experiment.name}_{suffix}"
            suffix += 1
        run_dir = candidate
        runs_dir = run_dir / "runs"
        runs_dir.mkdir(parents=True, exist_ok=True)

    env_meta = _collect_env_metadata(runs_cfg, program_cfg, root)
    _atomic_write_json(env_meta, run_dir / "env_metadata.json")
    if runs_config_path is not None and Path(runs_config_path).is_file():
        snapshot_path = run_dir / "runs_config_snapshot.toml"
        if Path(runs_config_path).resolve() != snapshot_path.resolve():
            shutil.copy2(runs_config_path, snapshot_path)

    sub_env = dict(os.environ)
    sub_env.update(runs_cfg.experiment.env)

    total = len(cases)
    results: list[CaseResult] = []
    t_start = time.monotonic()

    def _run_one(case: RunCase) -> CaseResult:
        return _execute_single_case(
            case,
            exec_path=exec_path,
            working_dir=working_dir,
            runs_dir=runs_dir,
            cli_cfg=cli_cfg,
            timeout_sec=runs_cfg.experiment.timeout_sec,
            env=sub_env,
            required_metrics=runs_cfg.experiment.required_metrics,
            resume=(resume_dir is not None),
            retry_failed=retry_failed,
        )

    if jobs == 1:
        for idx, case in enumerate(cases, start=1):
            res = _run_one(case)
            results.append(res)
            tag = res.status.upper()
            extra = f" ({res.message})" if res.message else ""
            log_fn(f"[{idx}/{total}] {tag:<8} {res.elapsed_sec:6.2f}s  {res.run_id}{extra}")
    else:
        completed = 0
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            fut_map = {pool.submit(_run_one, c): c for c in cases}
            for fut in as_completed(fut_map):
                res = fut.result()
                completed += 1
                results.append(res)
                tag = res.status.upper()
                extra = f" ({res.message})" if res.message else ""
                log_fn(
                    f"[{completed}/{total}] {tag:<8} {res.elapsed_sec:6.2f}s  "
                    f"{res.run_id}{extra}"
                )

    elapsed_total = time.monotonic() - t_start
    status_counts: dict[str, int] = {}
    ok_n = 0
    failed_n = 0
    skipped_n = 0
    for r in results:
        status_counts[r.status] = status_counts.get(r.status, 0) + 1
        if r.status == "ok":
            ok_n += 1
        elif r.status == "skipped":
            skipped_n += 1
        else:
            failed_n += 1

    log_fn(
        f"[DONE] dir={run_dir} | ok={ok_n} skipped={skipped_n} "
        f"failed={failed_n} total={total} ({elapsed_total:.2f}s)"
    )
    return RunSummary(
        run_dir=run_dir,
        total=total,
        ok=ok_n,
        failed=failed_n,
        skipped=skipped_n,
        status_counts=status_counts,
        elapsed_sec=elapsed_total,
        results=results,
    )
