#!/usr/bin/env python3
"""Stage 1: Benchmark experiment runner with pre-flight checks, atomic JSON v2.0, and --resume."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import signal
import socket
import subprocess
import sys
import threading
import time
from typing import Any

# Ensure sibling modules under tests/benchmarks/ are importable when invoked directly.
_THIS_DIR = Path(__file__).resolve().parent
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))

from api_spec import load_api_spec  # noqa: E402
from config_schema import (  # noqa: E402
    BenchmarkPlan,
    RunSpec,
    build_cli_args,
    load_and_expand_config,
)


_SANITIZE_DIR_RE = re.compile(r"[^A-Za-z0-9._-]+")
_NURBS_FEC_RE = re.compile(r"FiniteElementCollection:\s*NURBS(\d+)")


def _sanitize_name(name: str) -> str:
    cleaned = _SANITIZE_DIR_RE.sub("_", name).strip("_")
    return cleaned or "benchmark"


def _resolve_path(raw: str, base_dir: Path) -> Path:
    p = Path(raw)
    return p if p.is_absolute() else (base_dir / p).resolve()


def _atomic_write_json(target: Path, payload: dict[str, Any]) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = target.with_name(f".{target.name}.{os.getpid()}.{threading.get_ident()}.tmp")
    try:
        with tmp_path.open("w", encoding="utf-8") as fh:
            json.dump(payload, fh, indent=2, sort_keys=False)
            fh.write("\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_path, target)
    except BaseException:
        try:
            if tmp_path.exists():
                tmp_path.unlink()
        except OSError:
            pass
        raise


def _read_existing_ok(json_path: Path) -> bool:
    if not json_path.is_file():
        return False
    try:
        with json_path.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        return isinstance(data, dict) and data.get("status") == "ok"
    except Exception:
        return False


def _detect_cmake_build_type(executable: Path, repo_root: Path) -> str | None:
    cur = executable.resolve().parent
    root_res = repo_root.resolve()
    for _ in range(8):
        cache = cur / "CMakeCache.txt"
        if cache.is_file():
            try:
                for line in cache.read_text(encoding="utf-8", errors="ignore").splitlines():
                    if line.startswith("CMAKE_BUILD_TYPE:"):
                        return line.split("=", 1)[1].strip()
            except OSError:
                return None
        if cur == root_res or cur.parent == cur:
            break
        cur = cur.parent
    return None


def _inspect_nurbs_base_order(mesh_path: Path) -> int | None:
    """Stream an MFEM NURBS mesh file to find its base polynomial order without size limits."""
    try:
        with mesh_path.open("r", encoding="utf-8", errors="ignore") as fh:
            first_non_empty = ""
            for line in fh:
                stripped = line.strip()
                if stripped:
                    first_non_empty = stripped
                    break
            if not first_non_empty.startswith("MFEM NURBS mesh"):
                return None
            for line in fh:
                if "FiniteElementCollection:" in line:
                    m = _NURBS_FEC_RE.search(line)
                    return int(m.group(1)) if m else None
    except OSError:
        return None
    return None


def _collect_env_metadata(
    plan: BenchmarkPlan, repo_root: Path, jobs: int, cmake_build_type: str | None
) -> dict[str, Any]:
    git_sha = "unknown"
    git_dirty = False
    try:
        sha_res = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=str(repo_root),
            capture_output=True,
            text=True,
            timeout=5,
        )
        if sha_res.returncode == 0:
            git_sha = sha_res.stdout.strip()
        st_res = subprocess.run(
            ["git", "status", "--porcelain"],
            cwd=str(repo_root),
            capture_output=True,
            text=True,
            timeout=5,
        )
        if st_res.returncode == 0:
            git_dirty = bool(st_res.stdout.strip())
    except Exception:
        pass

    cpu_model = platform.processor() or platform.machine()
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.is_file():
        try:
            for line in cpuinfo.read_text(encoding="utf-8", errors="ignore").splitlines():
                if line.lower().startswith("model name"):
                    cpu_model = line.split(":", 1)[1].strip()
                    break
        except OSError:
            pass

    return {
        "experiment_name": plan.experiment.name,
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "hostname": socket.gethostname(),
        "platform": platform.platform(),
        "python_version": platform.python_version(),
        "cpu_model": cpu_model,
        "cpu_count": os.cpu_count() or 1,
        "jobs": jobs,
        "openblas_threads": plan.experiment.openblas_threads,
        "omp_threads": plan.experiment.omp_threads,
        "cmake_build_type": cmake_build_type,
        "git_sha": git_sha,
        "git_dirty": git_dirty,
    }


def _preflight_checks(
    plan: BenchmarkPlan, repo_root: Path, jobs: int
) -> tuple[Path, Path, str | None]:
    exp = plan.experiment
    working_dir = _resolve_path(exp.working_dir, repo_root)
    if not working_dir.is_dir():
        raise FileNotFoundError(
            f"working_dir does not exist or is not a directory: {working_dir}"
        )

    executable = _resolve_path(exp.executable, repo_root)
    if not executable.is_file():
        alt = _resolve_path(exp.executable, working_dir)
        if alt.is_file():
            executable = alt
        else:
            raise FileNotFoundError(f"Executable not found: {executable}")
    if not os.access(executable, os.X_OK):
        raise PermissionError(
            f"Executable is not executable (os.X_OK failed): {executable}"
        )

    spec_path = None
    if exp.api_spec is not None:
        cand = Path(exp.api_spec)
        spec_path = (
            cand if cand.is_absolute() else (plan.source_path.parent / cand).resolve()
        )
    default_mesh = str(load_api_spec(spec_path).cli_params["mesh"].default)

    # Verify all referenced mesh files exist and check NURBS base_order constraints
    mesh_base_orders: dict[str, int | None] = {}
    for spec in plan.runs:
        mesh_val = spec.cli_params.get("mesh", default_mesh)
        if isinstance(mesh_val, str):
            if mesh_val not in mesh_base_orders:
                mpath = _resolve_path(mesh_val, working_dir)
                if not mpath.is_file():
                    raise FileNotFoundError(
                        f"Mesh file not found: {mpath} "
                        f"(from '{mesh_val}', working_dir={working_dir})"
                    )
                mesh_base_orders[mesh_val] = _inspect_nurbs_base_order(mpath)

            base_order = mesh_base_orders[mesh_val]
            if base_order is not None:
                req_order = spec.cli_params.get("order", -1)
                ref_strategy = spec.cli_params.get("ref_strategy", "k")
                if isinstance(req_order, int) and req_order != -1:
                    if req_order < base_order:
                        raise ValueError(
                            f"Run '{spec.run_id}': requested --order {req_order} is less than "
                            f"NURBS mesh '{mesh_val}' base_order {base_order}."
                        )
                    if ref_strategy == "h" and req_order != base_order:
                        raise ValueError(
                            f"Run '{spec.run_id}': --ref-strategy h prohibits degree elevation "
                            f"(requested order {req_order}, mesh '{mesh_val}' base_order {base_order}). "
                            f"Set order = -1 or order = {base_order}."
                        )

    build_type = _detect_cmake_build_type(executable, repo_root)
    if build_type is not None and build_type not in {"Release", "RelWithDebInfo"}:
        print(
            f"[WARN] CMakeCache.txt reports CMAKE_BUILD_TYPE={build_type!r} "
            "(expected 'Release' or 'RelWithDebInfo' for accurate timings).",
            file=sys.stderr,
        )

    cpus = os.cpu_count() or 1
    threads_per_job = max(exp.openblas_threads, exp.omp_threads)
    if jobs > 1:
        print(
            f"[WARN] Running with --jobs {jobs}: parallel execution may introduce "
            "cache/memory-bandwidth contention in benchmark timings.",
            file=sys.stderr,
        )
    if jobs * threads_per_job > cpus:
        print(
            f"[WARN] CPU oversubscription: jobs({jobs}) * threads({threads_per_job}) "
            f"= {jobs * threads_per_job} > cpu_count({cpus}).",
            file=sys.stderr,
        )

    return executable, working_dir, build_type


def _make_result_dir(
    plan: BenchmarkPlan, repo_root: Path, resume_dir: str | None
) -> Path:
    if resume_dir is not None:
        rdir = Path(resume_dir).resolve()
        if not rdir.is_dir():
            raise FileNotFoundError(f"--resume directory does not exist: {rdir}")
        (rdir / "runs").mkdir(parents=True, exist_ok=True)
        return rdir

    out_root = _resolve_path(plan.experiment.output_root, repo_root)
    out_root.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    base_name = f"{stamp}_{_sanitize_name(plan.experiment.name)}"
    candidate = out_root / base_name
    suffix = 1
    while candidate.exists():
        candidate = out_root / f"{base_name}_{suffix}"
        suffix += 1
    (candidate / "runs").mkdir(parents=True, exist_ok=True)
    return candidate


def _check_required_json_fields(
    data: dict[str, Any], required_fields: tuple[str, ...]
) -> list[str]:
    if not required_fields:
        return []
    present: set[str] = set(data.keys())
    for sec in (
        "config",
        "metadata",
        "problem_stats",
        "timings_sec",
        "convergence",
        "verification",
        "system",
    ):
        sub = data.get(sec)
        if isinstance(sub, dict):
            present.update(sub.keys())
    return [f for f in required_fields if f not in present]


def _build_failure_stub(
    spec: RunSpec,
    status: str,
    wall_sec: float,
    returncode: int | None,
    message: str,
    stderr_text: str,
    cmd: list[str],
) -> dict[str, Any]:
    return {
        "schema_version": "2.0",
        "run_id": spec.run_id,
        "status": status,
        "config": dict(spec.cli_params),
        "metadata": {**spec.meta_params, "sweep_name": spec.sweep_name},
        "problem_stats": None,
        "timings_sec": {"wall_runner_sec": round(wall_sec, 6)},
        "convergence": None,
        "verification": None,
        "system": None,
        "error": {
            "returncode": returncode,
            "message": message,
            "stderr_tail": stderr_text[-2000:],
            "command": cmd,
        },
    }


def _execute_single_run(
    spec: RunSpec,
    executable: Path,
    working_dir: Path,
    runs_dir: Path,
    timeout_sec: float,
    env: dict[str, str],
    verbose_cpp: bool,
    stop_event: threading.Event,
    active_procs: set[subprocess.Popen[str]],
    proc_lock: threading.Lock,
) -> tuple[RunSpec, str, float, dict[str, Any] | None]:
    if stop_event.is_set():
        return spec, "interrupted", 0.0, None

    final_json = runs_dir / f"{spec.run_id}.json"
    tmp_cpp_out = runs_dir / f".{spec.run_id}.{os.getpid()}.{threading.get_ident()}.cpp.tmp"
    cmd = build_cli_args(executable, spec, tmp_cpp_out, quiet=not verbose_cpp)

    t0 = time.monotonic()
    proc: subprocess.Popen[str] | None = None
    stderr_text = ""
    returncode: int | None = None

    try:
        proc = subprocess.Popen(
            cmd,
            cwd=str(working_dir),
            env=env,
            stdout=None if verbose_cpp else subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        with proc_lock:
            active_procs.add(proc)

        try:
            _stdout, stderr_text = proc.communicate(timeout=timeout_sec)
            returncode = proc.returncode
        except subprocess.TimeoutExpired as exc:
            pre_err = exc.stderr
            if isinstance(pre_err, bytes):
                pre_err_str = pre_err.decode("utf-8", errors="replace")
            elif isinstance(pre_err, str):
                pre_err_str = pre_err
            else:
                pre_err_str = ""
            proc.terminate()
            try:
                _stdout, post_err = proc.communicate(timeout=2.0)
            except subprocess.TimeoutExpired:
                proc.kill()
                _stdout, post_err = proc.communicate()
            stderr_text = pre_err_str + (post_err or "")
            wall = time.monotonic() - t0
            try:
                if tmp_cpp_out.exists():
                    tmp_cpp_out.unlink()
            except OSError:
                pass
            if stop_event.is_set():
                return spec, "interrupted", wall, None
            stub = _build_failure_stub(
                spec,
                "timeout",
                wall,
                proc.returncode,
                f"Exceeded timeout of {timeout_sec}s",
                stderr_text,
                cmd,
            )
            _atomic_write_json(final_json, stub)
            return spec, "timeout", wall, stub
    finally:
        if proc is not None:
            with proc_lock:
                active_procs.discard(proc)
        if stop_event.is_set():
            try:
                if tmp_cpp_out.exists():
                    tmp_cpp_out.unlink()
            except OSError:
                pass

    wall = time.monotonic() - t0
    if stop_event.is_set():
        return spec, "interrupted", wall, None

    if returncode != 0:
        status = "oom" if returncode in (-9, 137) else "crash"
        msg = f"Process exited with code {returncode}"
        stub = _build_failure_stub(
            spec, status, wall, returncode, msg, stderr_text or "", cmd
        )
        try:
            if tmp_cpp_out.exists():
                tmp_cpp_out.unlink()
        except OSError:
            pass
        _atomic_write_json(final_json, stub)
        return spec, status, wall, stub

    # Parse C++ JSON output
    try:
        if not tmp_cpp_out.is_file():
            raise FileNotFoundError(f"Expected JSON output not created: {tmp_cpp_out}")
        with tmp_cpp_out.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        if not isinstance(data, dict):
            raise ValueError("JSON output root must be an object.")
    except Exception as exc:
        stub = _build_failure_stub(
            spec,
            "crash",
            wall,
            returncode,
            f"Missing or invalid JSON output: {exc}",
            stderr_text or "",
            cmd,
        )
        _atomic_write_json(final_json, stub)
        return spec, "crash", wall, stub
    finally:
        try:
            if tmp_cpp_out.exists():
                tmp_cpp_out.unlink()
        except OSError:
            pass

    # Merge into schema_version = "2.0" contract
    cpp_cfg = data.get("config") if isinstance(data.get("config"), dict) else {}
    cpp_meta = data.get("metadata") if isinstance(data.get("metadata"), dict) else {}

    data["schema_version"] = "2.0"
    data["run_id"] = spec.run_id
    data["status"] = data.get("status") or "ok"
    data["config"] = {**spec.cli_params, **cpp_cfg}
    data["metadata"] = {**spec.meta_params, "sweep_name": spec.sweep_name, **cpp_meta}

    _atomic_write_json(final_json, data)
    return spec, str(data["status"]), wall, data


def _terminate_active_procs(
    active_procs: set[subprocess.Popen[str]], proc_lock: threading.Lock
) -> None:
    with proc_lock:
        procs = list(active_procs)
    for p in procs:
        try:
            if p.poll() is None:
                p.terminate()
        except OSError:
            pass
    deadline = time.monotonic() + 2.0
    for p in procs:
        rem = max(0.0, deadline - time.monotonic())
        try:
            p.wait(timeout=rem)
        except subprocess.TimeoutExpired:
            try:
                p.kill()
            except OSError:
                pass


def _parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Stage 1: Expand runs.toml, validate against api_spec.toml, and run benchmarks."
    )
    parser.add_argument("config", help="Path to runs.toml configuration file.")
    parser.add_argument(
        "-j",
        "--jobs",
        type=int,
        default=1,
        help="Number of concurrent worker processes (default: 1).",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate config & pre-flight checks, print planned commands, and exit.",
    )
    parser.add_argument(
        "--resume",
        metavar="DIR",
        default=None,
        help="Resume an existing result directory (skip 'ok' runs, retry failed runs).",
    )
    parser.add_argument(
        "--repo-root",
        metavar="DIR",
        default=None,
        help="Repository root for resolving relative paths (default: current directory).",
    )
    parser.add_argument(
        "--verbose-cpp",
        action="store_true",
        help="Pass --no-quiet and stream C++ stdout to console.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    if args.jobs < 1:
        print("[ERROR] --jobs must be >= 1.", file=sys.stderr)
        return 1

    repo_root = (
        Path(args.repo_root).resolve() if args.repo_root else Path.cwd().resolve()
    )

    try:
        plan = load_and_expand_config(args.config)
        executable, working_dir, build_type = _preflight_checks(
            plan, repo_root, args.jobs
        )
    except Exception as exc:
        print(f"[ERROR] Pre-flight/config failed: {exc}", file=sys.stderr)
        return 1

    if args.dry_run:
        print(
            f"[DRY-RUN] Experiment '{plan.experiment.name}': "
            f"{len(plan.runs)} run(s) planned ({plan.excluded_count} excluded)."
        )
        print(f"[DRY-RUN] Varying keys: {plan.varying_keys}")
        for idx, spec in enumerate(plan.runs, start=1):
            cmd = build_cli_args(
                executable,
                spec,
                Path("<result_dir>/runs") / f"{spec.run_id}.json",
                quiet=not args.verbose_cpp,
            )
            print(f"  [{idx}/{len(plan.runs)}] {spec.run_id}")
            print(f"    cmd:  {shlex.join(cmd)}")
            if spec.meta_params:
                print(f"    meta: {spec.meta_params}")
        return 0

    try:
        result_dir = _make_result_dir(plan, repo_root, args.resume)
    except Exception as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        return 1

    runs_dir = result_dir / "runs"

    snapshot_path = result_dir / "config_snapshot.toml"
    if not snapshot_path.exists():
        shutil.copy2(plan.source_path, snapshot_path)

    env_meta_path = result_dir / "env_metadata.json"
    if not env_meta_path.exists():
        _atomic_write_json(
            env_meta_path,
            _collect_env_metadata(plan, repo_root, args.jobs, build_type),
        )

    pending: list[RunSpec] = []
    skipped_ok = 0
    for spec in plan.runs:
        if args.resume and _read_existing_ok(runs_dir / f"{spec.run_id}.json"):
            skipped_ok += 1
        else:
            pending.append(spec)

    print(
        f"[INFO] Result directory: {result_dir}\n"
        f"[INFO] Planned: {len(plan.runs)} | Resumed/skipped ok: {skipped_ok} | "
        f"To execute: {len(pending)}"
    )

    child_env = os.environ.copy()
    child_env["OPENBLAS_NUM_THREADS"] = str(plan.experiment.openblas_threads)
    child_env["OMP_NUM_THREADS"] = str(plan.experiment.omp_threads)
    child_env["MKL_NUM_THREADS"] = str(plan.experiment.openblas_threads)
    child_env["NUMEXPR_NUM_THREADS"] = str(plan.experiment.openblas_threads)

    stop_event = threading.Event()
    active_procs: set[subprocess.Popen[str]] = set()
    proc_lock = threading.Lock()

    prev_sigint = signal.getsignal(signal.SIGINT)

    def _on_sigint(_signum: int, _frame: Any) -> None:
        if not stop_event.is_set():
            stop_event.set()
            print("\n[WARN] SIGINT received; terminating active runs...", file=sys.stderr)
            _terminate_active_procs(active_procs, proc_lock)

    try:
        signal.signal(signal.SIGINT, _on_sigint)
    except ValueError:
        prev_sigint = None

    ok_count = skipped_ok
    failed_count = 0
    checked_required_fields = False
    strict_abort = False

    try:
        if args.jobs == 1:
            for idx, spec in enumerate(pending, start=1):
                if stop_event.is_set():
                    break
                _spec, status, wall, data = _execute_single_run(
                    spec,
                    executable,
                    working_dir,
                    runs_dir,
                    plan.experiment.timeout_sec,
                    child_env,
                    args.verbose_cpp,
                    stop_event,
                    active_procs,
                    proc_lock,
                )
                if status == "interrupted":
                    break
                if status == "ok":
                    ok_count += 1
                    if not checked_required_fields and data is not None:
                        checked_required_fields = True
                        missing = _check_required_json_fields(
                            data, plan.experiment.required_json_fields
                        )
                        if missing:
                            print(
                                f"[ERROR] First 'ok' run ({spec.run_id}) is missing "
                                f"required_json_fields: {missing}",
                                file=sys.stderr,
                            )
                            if plan.experiment.strict_required_fields:
                                strict_abort = True
                                break
                else:
                    failed_count += 1
                print(
                    f"[{idx}/{len(pending)}] {status.upper():7s} {wall:6.2f}s  {spec.run_id}"
                )
        else:
            with ThreadPoolExecutor(max_workers=args.jobs) as pool:
                futures = [
                    pool.submit(
                        _execute_single_run,
                        spec,
                        executable,
                        working_dir,
                        runs_dir,
                        plan.experiment.timeout_sec,
                        child_env,
                        args.verbose_cpp,
                        stop_event,
                        active_procs,
                        proc_lock,
                    )
                    for spec in pending
                ]
                done_idx = 0
                for fut in as_completed(futures):
                    if stop_event.is_set():
                        break
                    spec, status, wall, data = fut.result()
                    if status == "interrupted":
                        continue
                    done_idx += 1
                    if status == "ok":
                        ok_count += 1
                        if not checked_required_fields and data is not None:
                            checked_required_fields = True
                            missing = _check_required_json_fields(
                                data, plan.experiment.required_json_fields
                            )
                            if missing:
                                print(
                                    f"[ERROR] First 'ok' run ({spec.run_id}) is missing "
                                    f"required_json_fields: {missing}",
                                    file=sys.stderr,
                                )
                                if plan.experiment.strict_required_fields:
                                    strict_abort = True
                                    stop_event.set()
                                    _terminate_active_procs(active_procs, proc_lock)
                                    break
                    else:
                        failed_count += 1
                    print(
                        f"[{done_idx}/{len(pending)}] {status.upper():7s} "
                        f"{wall:6.2f}s  {spec.run_id}"
                    )
    except KeyboardInterrupt:
        stop_event.set()
        _terminate_active_procs(active_procs, proc_lock)
    finally:
        if prev_sigint is not None:
            try:
                signal.signal(signal.SIGINT, prev_sigint)
            except ValueError:
                pass
        for tmp in runs_dir.glob(".*.tmp"):
            try:
                tmp.unlink()
            except OSError:
                pass

    if stop_event.is_set() and not strict_abort:
        print(
            f"[INFO] Interrupted. Resume with:\n"
            f"  python3 tests/benchmarks/run_benchmarks.py {args.config} --resume {result_dir}",
            file=sys.stderr,
        )
        return 130

    if strict_abort:
        return 1

    try:
        rel_dir = result_dir.relative_to(Path.cwd())
    except ValueError:
        rel_dir = result_dir

    print(
        f"[DONE] ok={ok_count} failed={failed_count} total={len(plan.runs)}\n"
        f"Next step:\n  python3 tests/benchmarks/build_db.py {rel_dir} --report"
    )
    return 0 if failed_count == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
