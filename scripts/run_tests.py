#!/usr/bin/env python3
"""Run complete package-test suites in isolated, resource-budgeted processes.

The root project owns Pkg.test; Julia constructs the test dependency environment.
No JULIA_LOAD_PATH override or MPI-driver opt-in is introduced. Resource usage is
wait4 child usage (including reaped descendants), not sampled aggregate tree RSS.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
SHARDS = (
    "interfaces-and-symmetry",
    "wannier-core",
    "scientific-contracts",
    "thread-determinism",
)
TASK_CPU_SLOTS = {
    "fast": 3, "interfaces-and-symmetry": 5, "wannier-core": 2,
    "scientific-contracts": 5, "thread-determinism": 5,
    "mpi-only": 17,
}  # Maximum probe threads/ranks plus the serial parent.
sys.path.insert(0, str(ROOT / "scripts" / "test_support"))
from full_rank_profiles import contract as mpi_contract, mpi_cpu_slots, PROFILE_ENV, PROFILES
NESTED_ENV = "WANNIERNLQG_TEST_SCHEDULER_ACTIVE"
COMPLETE_PREFIX = "WANNIERNLQG_TEST_TASK_COMPLETE:"
SHARDED_FAST_SCHEMA = "wanniernlqg.sharded-fast-summary/1"


@dataclass(frozen=True)
class Task:
    """One complete, non-overlapping package-test selection."""

    name: str
    mode: str
    shard: str | None = None
    mpi_profile: str = "legacy16"


def suite_tasks(suite: str, mpi_profile: str = "legacy16", selected: list[str] | None = None) -> list[Task]:
    """Expand Full into Fast, every Full-only shard, and independent MPI."""
    mpi_contract(mpi_profile)
    if selected is not None and suite != "full":
        raise ValueError("complete task selection is only a development Full operation")
    if suite == "mpi-only":
        return [Task("mpi-only", "mpi-only", mpi_profile=mpi_profile)]
    tasks = [Task("fast", "fast", mpi_profile=mpi_profile)]
    if suite == "full":
        tasks.extend(Task(name, "full-shard", name, mpi_profile) for name in SHARDS)
        tasks.append(Task("mpi-only", "mpi-only", mpi_profile=mpi_profile))
    elif suite != "fast":
        raise ValueError(f"Unknown suite: {suite}")
    if selected is not None:
        if suite != "full" or not selected or len(selected) != len(set(selected)) or not set(selected) <= {task.name for task in tasks}:
            raise ValueError("select distinct complete Full tasks; selections never mean complete Full")
        tasks = [task for task in tasks if task.name in selected]
    return tasks


def fast_shard_specs(jobs: int) -> tuple[str, ...]:
    """Return balanced concurrent Fast shard identifiers for jobs >= 3."""
    if jobs < 3:
        raise ValueError("concurrent Fast sharding requires jobs >= 3")
    scientific_count = jobs - 1
    return ("readiness", *(f"{index}/{scientific_count}" for index in range(1, scientific_count + 1)))


def fast_shard_slug(spec: str) -> str:
    """Map a Fast shard specification to a safe subdirectory name."""
    if spec == "readiness":
        return "readiness"
    index, count = spec.split("/", 1)
    return f"shard_{index}_of_{count}"


def task_cpu_slots(task: Task, jobs: int) -> int:
    """Charge Fast workers (2 serial, 3 dual-readiness, or 2*jobs sharded) and MPI ranks."""
    if task.mode == "mpi-only":
        return mpi_cpu_slots(task.mpi_profile)
    if task.mode == "fast":
        return 2 if jobs == 1 else (3 if jobs == 2 else 2 * jobs)
    return TASK_CPU_SLOTS[task.name]


def julia_command(julia: str, task: Task) -> list[str]:
    """Print a task-specific completion receipt only after Pkg.test returns."""
    marker = COMPLETE_PREFIX + task.name
    expression = f'using Pkg; Pkg.test(); println({json.dumps(marker)})'
    if task.mode == 'mpi-only':
        expression = ('using WannierNLQG; expected=' + json.dumps(str(ROOT)) +
                      '; actual=realpath(Base.pkgdir(WannierNLQG)); actual==expected || error("package loading path mismatch"); ' +
                      'realpath(pathof(WannierNLQG))==joinpath(expected,"src","WannierNLQG.jl") || error("module source path mismatch"); ' +
                      'println("WANNIERNLQG_FINAL_PATH:"*actual); ' + expression)
    return [julia, "--startup-file=no", "--threads=1", f"--project={ROOT}", "-e", expression]


def fast_shard_julia_command(julia: str, shard_spec: str) -> list[str]:
    """Launch one isolated concurrent Fast shard reusing existing precompiled caches."""
    marker = f"{COMPLETE_PREFIX}fast:{shard_spec}"
    expression = f'using Pkg; Pkg.test(); println({json.dumps(marker)})'
    return [
        julia,
        "--startup-file=no",
        "--threads=1",
        "--compiled-modules=existing",
        "--pkgimages=existing",
        f"--project={ROOT}",
        "-e",
        expression,
    ]


def task_environment(task: Task, directory: Path, temporary_directory: Path, readiness_jobs: int = 1) -> dict[str, str]:
    """Keep child temp/output paths private and numerical workers bounded."""
    env = dict(os.environ)
    for key in (
        "WANNIERNLQG_TEST_LEVEL",
        "WANNIERNLQG_SELECTION_TEST_PHASE",
        "WANNIERNLQG_PARAMETER_TEST_PHASE",
        "WANNIERNLQG_JERK_TEST_PHASE",
        "WANNIERNLQG_TEST_MPI",
        "WANNIERNLQG_TEST_SHARD",
        "WANNIERNLQG_FAST_SHARD",
        "WANNIERNLQG_USE_MPI",
    ):
        env.pop(key, None)
    env.update(
        {
            NESTED_ENV: "1",
            PROFILE_ENV: task.mpi_profile,
            "WANNIERNLQG_TEST_MODE": task.mode,
            "WANNIERNLQG_TEST_TASK_ID": task.name,
            "WANNIERNLQG_READINESS_JOBS": str(readiness_jobs if task.mode == "fast" else 1),
            "WANNIERNLQG_TEST_OUTPUT_ROOT": str(directory / "output"),
            "TMPDIR": str(temporary_directory),
            "JULIA_NUM_THREADS": "1",
            # Julia GC1 includes the collecting mutator; no extra mark or sweep worker.
            "JULIA_NUM_GC_THREADS": "1,0",
            "JULIA_NUM_PRECOMPILE_TASKS": "1",
            "OMP_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
            "PYTHONDONTWRITEBYTECODE": "1",
        }
    )
    if task.shard:
        env["WANNIERNLQG_TEST_SHARD"] = task.shard
    return env


def fast_shard_environment_selection(shard_spec: str) -> dict[str, str]:
    """Return the sealed per-shard environment keys verified by qualification adapters."""
    return {
        "WANNIERNLQG_TEST_MODE": "fast",
        "WANNIERNLQG_FAST_SHARD": shard_spec,
        "WANNIERNLQG_TEST_TASK_ID": f"fast:{shard_spec}",
        "WANNIERNLQG_READINESS_JOBS": "1",
        "JULIA_PKG_PRECOMPILE_AUTO": "0",
        "JULIA_NUM_THREADS": "1",
    }


def fast_shard_environment(
    task: Task,
    shard_spec: str,
    directory: Path,
    temporary_directory: Path,
) -> dict[str, str]:
    """Keep each concurrent Fast shard single-threaded, cache-only, and isolated."""
    env = task_environment(task, directory, temporary_directory, readiness_jobs=1)
    env.update(fast_shard_environment_selection(shard_spec))
    return env


def _terminate_and_reap_active(
    active: dict[int, dict[str, Any]],
    owned_group: bool,
    finalize: Any,
) -> None:
    """Terminate and wait4-reap every launched child first, then parse logs per PID independently."""
    if not active:
        return
    interrupted_groups = list(active)
    reaped: list[tuple[dict[str, Any], int, Any]] = []
    try:
        for pid in interrupted_groups:
            try:
                (os.kill if owned_group else os.killpg)(pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
        deadline = time.monotonic() + 3
        while active and time.monotonic() < deadline:
            for pid in list(active):
                try:
                    waited, status, usage = os.wait4(pid, os.WNOHANG)
                except ChildProcessError:
                    entry = active.pop(pid, None)
                    if entry is not None:
                        try:
                            entry["log_handle"].close()
                        except OSError:
                            pass
                    continue
                if waited:
                    entry = active.pop(pid)
                    try:
                        entry["log_handle"].close()
                    except OSError:
                        pass
                    reaped.append((entry, status, usage))
            if active:
                time.sleep(0.05)
        for pid in (list(active) if owned_group else interrupted_groups):
            try:
                (os.kill if owned_group else os.killpg)(pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        for pid in list(active):
            try:
                waited, status, usage = os.wait4(pid, 0)
            except ChildProcessError:
                entry = active.pop(pid, None)
                if entry is not None:
                    try:
                        entry["log_handle"].close()
                    except OSError:
                        pass
                continue
            entry = active.pop(pid)
            try:
                entry["log_handle"].close()
            except OSError:
                pass
            reaped.append((entry, status, usage))
    finally:
        for entry in list(active.values()):
            handle = entry.get("log_handle")
            if handle is not None and not handle.closed:
                try:
                    handle.close()
                except OSError:
                    pass
    for entry, status, usage in reaped:
        try:
            finalize(entry, status, usage)
        except OSError:
            pass


def resource_record(usage: Any) -> dict[str, float | int | str]:
    """Normalize POSIX wait4 accounting without claiming summed tree peak RSS."""
    return {
        "cpu_seconds": usage.ru_utime + usage.ru_stime,
        "peak_rss_bytes": int(usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)),
        "resource_accounting": "wait4 child usage; peak RSS is not aggregate process-tree RSS",
    }


def _run_sharded_fast(
    task: Task,
    julia: str,
    output: Path,
    jobs: int,
    cpu_budget: int,
    suite_started: float,
    interruption: list[bool],
    owned_group: bool,
) -> tuple[dict[str, Any], bool]:
    """Run Fast across jobs concurrent single-threaded shards and aggregate logs/status."""
    specs = fast_shard_specs(jobs)
    directory = output / task.name
    directory.mkdir(parents=True)
    (directory / "output").mkdir()
    shards_root = directory / "shards"
    shards_root.mkdir()
    task_started = time.monotonic()
    active: dict[int, dict[str, Any]] = {}
    shard_results: dict[str, dict[str, Any]] = {}
    shard_tempdirs: list[Path] = []
    interrupted = False
    launch_aborted = False

    def finalize_shard(entry: dict[str, Any], status: int, usage: Any) -> None:
        entry["process"].returncode = os.waitstatus_to_exitcode(status)
        if not entry["log_handle"].closed:
            try:
                entry["log_handle"].close()
            except OSError:
                pass
        spec = entry["spec"]
        exit_code = entry["process"].returncode
        usage_record = resource_record(usage)
        outer_complete = False
        inner_complete = False
        log_sha256: str | None = None
        log_read_error: str | None = None
        try:
            content = entry["log_path"].read_bytes()
            lines = content.splitlines()
            marker = f"{COMPLETE_PREFIX}fast:{spec}".encode()
            internal = f"[test-suite:complete] mode=fast shard={spec} elapsed_s=".encode()
            outer_complete = marker in lines
            inner_complete = any(line.startswith(internal) for line in lines)
            log_sha256 = hashlib.sha256(content).hexdigest()
        except OSError as error:
            log_read_error = str(error)
        complete = log_read_error is None and outer_complete and inner_complete
        record: dict[str, Any] = {
            "shard": spec,
            "pid": entry["process"].pid,
            "status": (
                "INTERRUPTED"
                if (interrupted or interruption[0] or launch_aborted)
                else ("PASS" if exit_code == 0 and complete else "FAIL")
            ),
            "exit_code": exit_code,
            "completion_marker": complete,
            "outer_completion_marker": outer_complete,
            "inner_completion_marker": inner_complete,
            "started_offset_seconds": entry["started"] - suite_started,
            "finished_offset_seconds": time.monotonic() - suite_started,
            "wall_seconds": time.monotonic() - entry["started"],
            "log": str(entry["log_path"]),
            "log_sha256": log_sha256,
            "command": entry["command"],
            "environment_selection": entry["environment_selection"],
            **usage_record,
        }
        if log_read_error is not None:
            record["log_read_error"] = log_read_error
        shard_results[spec] = record

    def collect_shard(pid: int, status: int, usage: Any) -> None:
        entry = active.pop(pid)
        finalize_shard(entry, status, usage)

    try:
        for spec in specs:
            if interruption[0]:
                raise KeyboardInterrupt
            slug = fast_shard_slug(spec)
            shard_dir = shards_root / slug
            shard_dir.mkdir(parents=True)
            (shard_dir / "output").mkdir()
            temporary_directory = Path(tempfile.mkdtemp(prefix=f"wanniernlqg-fast-{slug}-"))
            shard_tempdirs.append(temporary_directory)
            log_path = shard_dir / "test.log"
            command = fast_shard_julia_command(julia, spec)
            env_selection = fast_shard_environment_selection(spec)
            handle = log_path.open("wb")
            launch_started = time.monotonic()
            try:
                process = subprocess.Popen(
                    command,
                    cwd=ROOT,
                    env=fast_shard_environment(task, spec, shard_dir, temporary_directory),
                    stdout=handle,
                    stderr=subprocess.STDOUT,
                    start_new_session=not owned_group,
                )
            except OSError as error:
                handle.write(str(error).encode())
                handle.close()
                shard_results[spec] = {
                    "shard": spec,
                    "status": "INVALID_ENVIRONMENT",
                    "exit_code": None,
                    "completion_marker": False,
                    "outer_completion_marker": False,
                    "inner_completion_marker": False,
                    "started_offset_seconds": launch_started - suite_started,
                    "finished_offset_seconds": time.monotonic() - suite_started,
                    "wall_seconds": time.monotonic() - launch_started,
                    "cpu_seconds": None,
                    "peak_rss_bytes": None,
                    "log": str(log_path),
                    "log_sha256": hashlib.sha256(log_path.read_bytes()).hexdigest(),
                    "command": command,
                    "environment_selection": env_selection,
                }
                launch_aborted = True
                if active:
                    _terminate_and_reap_active(active, owned_group, finalize_shard)
                break
            except BaseException:
                handle.close()
                raise
            active[process.pid] = {
                "process": process,
                "spec": spec,
                "started": launch_started,
                "log_handle": handle,
                "log_path": log_path,
                "command": command,
                "environment_selection": env_selection,
            }
        while active:
            if interruption[0]:
                raise KeyboardInterrupt
            for pid in list(active):
                waited, status, usage = os.wait4(pid, os.WNOHANG)
                if waited:
                    collect_shard(pid, status, usage)
            if active:
                time.sleep(0.05)
    except KeyboardInterrupt:
        interrupted = True
        _terminate_and_reap_active(active, owned_group, finalize_shard)
    except BaseException:
        _terminate_and_reap_active(active, owned_group, finalize_shard)
        raise
    finally:
        for temp_dir in shard_tempdirs:
            shutil.rmtree(temp_dir, ignore_errors=True)

    if interruption[0]:
        interrupted = True

    for spec in specs:
        if spec not in shard_results:
            shard_results[spec] = {
                "shard": spec,
                "status": "NOT_RUN",
                "exit_code": None,
                "completion_marker": False,
                "outer_completion_marker": False,
                "inner_completion_marker": False,
                "reason": "aborted after shard launch error" if launch_aborted else "scheduler interrupted",
            }

    finished = time.monotonic()
    wall_seconds = finished - task_started
    ordered_shards = [shard_results[spec] for spec in specs]
    any_invalid = any(row["status"] == "INVALID_ENVIRONMENT" for row in ordered_shards)
    agg_log_path = directory / "test.log"

    def write_aggregate_log(status_label: str) -> bytes:
        with agg_log_path.open("wb") as combined:
            for row in ordered_shards:
                header = (
                    f"=== [fast-shard] shard={row['shard']} status={row['status']} "
                    f"exit_code={row.get('exit_code')} wall_s={row.get('wall_seconds', 0.0):.3f} ===\n"
                )
                combined.write(header.encode())
                shard_log = row.get("log")
                if shard_log and Path(shard_log).is_file():
                    try:
                        body = Path(shard_log).read_bytes()
                    except OSError as error:
                        combined.write(f"=== [fast-shard-log-unreadable] shard={row['shard']} error={error} ===\n".encode())
                    else:
                        combined.write(body)
                        if body and not body.endswith(b"\n"):
                            combined.write(b"\n")
            footer = (
                f"=== [fast-sharded-summary] schema={SHARDED_FAST_SCHEMA} "
                f"status={status_label} shards={len(specs)} wall_s={wall_seconds:.3f} ===\n"
            )
            combined.write(footer.encode())
        return agg_log_path.read_bytes()

    if interruption[0]:
        interrupted = True
    all_pass = (
        not interrupted
        and not launch_aborted
        and len(ordered_shards) == len(specs)
        and all(row["status"] == "PASS" for row in ordered_shards)
    )
    trailer_status = (
        "INTERRUPTED" if interrupted else ("PASS" if all_pass else ("INVALID_ENVIRONMENT" if any_invalid else "FAIL"))
    )
    agg_bytes = write_aggregate_log(trailer_status)
    if interruption[0] and not interrupted:
        interrupted = True
        all_pass = False
        agg_bytes = write_aggregate_log("INTERRUPTED")
    if interrupted:
        agg_status = "INTERRUPTED"
        agg_exit: int | None = 130
    elif all_pass:
        agg_status = "PASS"
        agg_exit = 0
    elif any_invalid:
        agg_status = "INVALID_ENVIRONMENT"
        agg_exit = None
    else:
        agg_status = "FAIL"
        nonzero = [row["exit_code"] for row in ordered_shards if isinstance(row.get("exit_code"), int) and row["exit_code"] != 0]
        agg_exit = nonzero[0] if nonzero else 1

    cpu_values = [row["cpu_seconds"] for row in ordered_shards if isinstance(row.get("cpu_seconds"), (int, float))]
    rss_values = [row["peak_rss_bytes"] for row in ordered_shards if isinstance(row.get("peak_rss_bytes"), int)]
    record = {
        "task": task.name,
        "cpu_slots": task_cpu_slots(task, jobs),
        "budget_overcommit": task_cpu_slots(task, jobs) > cpu_budget,
        "status": agg_status,
        "exit_code": agg_exit,
        "completion_marker": all_pass,
        "started_offset_seconds": task_started - suite_started,
        "finished_offset_seconds": finished - suite_started,
        "wall_seconds": wall_seconds,
        "log": str(agg_log_path),
        "log_sha256": hashlib.sha256(agg_bytes).hexdigest(),
        "command": None,
        "command_mode": "sharded",
        "cpu_seconds": sum(cpu_values) if cpu_values else None,
        "peak_rss_bytes": max(rss_values) if rss_values else None,
        "resource_accounting": "wait4 CPU sum and maximum child high-water RSS across Fast shards; not aggregate tree peak RSS",
        "fast_sharding": {
            "schema": SHARDED_FAST_SCHEMA,
            "enabled": True,
            "worker_count": jobs,
            "scientific_shards": jobs - 1,
            "readiness_shard": "readiness",
            "shard_specs": list(specs),
        },
        "shards": ordered_shards,
    }
    return record, interrupted


def run_suite(
    tasks: list[Task],
    julia: str,
    output: Path,
    jobs: int,
    cpu_budget: int,
    owned_group: bool = False,
    selected_tasks: list[str] | None = None,
) -> dict[str, Any]:
    """Defer signals to safe points and protect cleanup from repeated signals."""
    interruption = [False]

    def request_interrupt(*_: Any) -> None:
        interruption[0] = True

    previous = {number: signal.signal(number, request_interrupt) for number in (signal.SIGINT, signal.SIGTERM)}
    try:
        return _run_suite(tasks, julia, output, jobs, cpu_budget, interruption, owned_group, selected_tasks)
    finally:
        for number, handler in previous.items():
            signal.signal(number, handler)


def _run_suite(
    tasks: list[Task],
    julia: str,
    output: Path,
    jobs: int,
    cpu_budget: int,
    interruption: list[bool],
    owned_group: bool = False,
    selected_tasks: list[str] | None = None,
) -> dict[str, Any]:
    """Schedule bounded independent jobs, draining all outcomes even after failure."""
    if jobs < 1 or cpu_budget < 2:
        raise ValueError("jobs must be positive; cpu-budget must be at least 2")
    if any(task_cpu_slots(task, jobs) > cpu_budget for task in tasks):
        raise ValueError("CPU budget cannot accommodate the largest task including MPI ranks plus driver")
    if len({task.mpi_profile for task in tasks}) != 1:
        raise ValueError("mixed MPI profiles in one test suite")
    if len({task.name for task in tasks}) != len(tasks):
        raise ValueError("Duplicate test task")
    output = output.expanduser().resolve()
    if output == ROOT or ROOT in output.parents:
        raise ValueError("Test output must be outside the source tree")
    output.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    pending = list(tasks)
    active: dict[int, dict[str, Any]] = {}
    results: dict[str, dict[str, Any]] = {}
    interrupted = False
    limit = jobs

    def finalize_task(entry: dict[str, Any], status: int, usage: Any) -> None:
        entry["process"].returncode = os.waitstatus_to_exitcode(status)
        if not entry["log_handle"].closed:
            try:
                entry["log_handle"].close()
            except OSError:
                pass
        exit_code = entry["process"].returncode
        usage_record = resource_record(usage)
        complete = False
        log_sha256: str | None = None
        log_read_error: str | None = None
        try:
            content = entry["log_path"].read_bytes()
            marker = (COMPLETE_PREFIX + entry["task"].name).encode()
            internal = f"[test-suite:complete] mode={entry['task'].mode} shard={entry['task'].shard or 'none'} elapsed_s=".encode()
            lines = content.splitlines()
            complete = marker in lines and any(line.startswith(internal) for line in lines)
            log_sha256 = hashlib.sha256(content).hexdigest()
        except OSError as error:
            log_read_error = str(error)
        record: dict[str, Any] = {
            "task": entry["task"].name,
            "pid": entry["process"].pid,
            "cpu_slots": task_cpu_slots(entry["task"], jobs),
            "budget_overcommit": task_cpu_slots(entry["task"], jobs) > cpu_budget,
            "status": "INTERRUPTED" if (interrupted or interruption[0]) else ("PASS" if exit_code == 0 and complete else "FAIL"),
            "exit_code": exit_code,
            "completion_marker": complete,
            "started_offset_seconds": entry["started"] - started,
            "finished_offset_seconds": time.monotonic() - started,
            "wall_seconds": time.monotonic() - entry["started"],
            "log": str(entry["log_path"]),
            "log_sha256": log_sha256,
            "command": entry["command"],
            **usage_record,
        }
        if log_read_error is not None:
            record["log_read_error"] = log_read_error
        results[entry["task"].name] = record

    def collect(pid: int, status: int, usage: Any) -> None:
        entry = active.pop(pid)
        finalize_task(entry, status, usage)

    try:
        while pending or active:
            if interruption[0]:
                raise KeyboardInterrupt
            while pending and len(active) < limit:
                used_slots = sum(task_cpu_slots(item["task"], jobs) for item in active.values())
                eligible = next((index for index, item in enumerate(pending)
                                 if item.mode != "mpi-only" and used_slots + task_cpu_slots(item, jobs) <= cpu_budget), None)
                if eligible is None:
                    if not active and pending[0].mode == "mpi-only":
                        eligible = 0
                    else:
                        break
                task = pending[eligible]
                if task.mode == "fast" and jobs >= 3:
                    if active:
                        break
                    pending.pop(eligible)
                    fast_record, fast_interrupted = _run_sharded_fast(
                        task, julia, output, jobs, cpu_budget, started, interruption, owned_group,
                    )
                    results[task.name] = fast_record
                    if fast_interrupted:
                        interrupted = True
                        raise KeyboardInterrupt
                    continue
                if active and (task.mode == "mpi-only" or any(item["task"].mode == "mpi-only" for item in active.values())):
                    break
                pending.pop(eligible)
                directory = output / task.name
                directory.mkdir(parents=True)
                (directory / "output").mkdir()
                # Julia's artifact downloader treats an unescaped TMPDIR as a
                # file URL in some child MPI initializations.  The requested
                # evidence directory may legitimately contain spaces, so keep
                # ephemeral child paths in the system temporary root instead.
                temporary_directory = Path(tempfile.mkdtemp(prefix=f"wanniernlqg-{task.name}-"))
                log_path = directory / "test.log"
                handle = log_path.open("wb")
                command = julia_command(julia, task)
                launch_started = time.monotonic()
                try:
                    process = subprocess.Popen(
                        command, cwd=ROOT,
                        env=task_environment(task, directory, temporary_directory, 1 if jobs == 1 else 2),
                        stdout=handle, stderr=subprocess.STDOUT, start_new_session=not owned_group,
                    )
                except OSError as error:
                    handle.write(str(error).encode())
                    handle.close()
                    results[task.name] = {
                        "task": task.name, "status": "INVALID_ENVIRONMENT", "exit_code": None,
                        "completion_marker": False, "wall_seconds": time.monotonic() - launch_started,
                        "started_offset_seconds": launch_started - started,
                        "finished_offset_seconds": time.monotonic() - started,
                        "cpu_seconds": None, "peak_rss_bytes": None, "command": command,
                        "log": str(log_path), "log_sha256": hashlib.sha256(log_path.read_bytes()).hexdigest(),
                    }
                    continue
                active[process.pid] = {
                    "process": process, "task": task, "started": launch_started,
                    "log_handle": handle, "log_path": log_path, "command": command,
                }
                if task.mode == "mpi-only":
                    break
            if interruption[0]:
                raise KeyboardInterrupt
            for pid in list(active):
                waited, status, usage = os.wait4(pid, os.WNOHANG)
                if waited:
                    collect(pid, status, usage)
            if active:
                time.sleep(0.05)
    except KeyboardInterrupt:
        interrupted = True
        _terminate_and_reap_active(active, owned_group, finalize_task)
    except BaseException:
        _terminate_and_reap_active(active, owned_group, finalize_task)
        raise
    if interruption[0]:
        interrupted = True
    for task in pending:
        results[task.name] = {"task": task.name, "status": "NOT_RUN", "reason": "scheduler interrupted"}
    if interrupted:
        suite_status = "INTERRUPTED"
    elif len(results) == len(tasks) and all(row["status"] == "PASS" for row in results.values()):
        suite_status = "PASS"
    else:
        suite_status = "FAIL"
    summary = {
        "schema": "wanniernlqg.test-scheduler/1.0", "root": str(ROOT),
        **mpi_contract(tasks[0].mpi_profile),
        "status": suite_status,
        "jobs_requested": jobs, "jobs_effective": limit, "cpu_budget": cpu_budget,
        "cpu_slots_per_task": {task.name: task_cpu_slots(task, jobs) for task in tasks}, "mpi_exclusive": True, "owned_group": owned_group,
        "wall_seconds": time.monotonic() - started,
        "cpu_seconds": sum(row.get("cpu_seconds") or 0 for row in results.values()),
        "peak_rss_bytes": max((row.get("peak_rss_bytes") or 0 for row in results.values()), default=0),
        "resource_accounting": "wait4 CPU sum and maximum child high-water RSS; not aggregate tree peak RSS",
        "tasks": [results[task.name] for task in tasks],
    }
    if selected_tasks:
        summary["selected_tasks"] = [task.name for task in tasks]
        summary["coverage_scope"] = "PARTIAL_ENGINEERING_COVERAGE"
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    if interruption[0] and summary["status"] != "INTERRUPTED":
        interrupted = True
        summary["status"] = "INTERRUPTED"
        for row in summary["tasks"]:
            if row.get("status") == "PASS":
                row["status"] = "INTERRUPTED"
                row["exit_code"] = 130
                row["completion_marker"] = False
        (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main(argv: list[str] | None = None) -> int:
    """Validate local scheduling options and preserve a complete run receipt."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=("fast", "full", "mpi-only"))
    parser.add_argument("--task", action="append", help="development selection of a complete task; repeat explicitly")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--cpu-budget", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--julia", default="julia")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--mpi-profile", choices=PROFILES, default="legacy16")
    parser.add_argument("--owned-group", action="store_true", help="inherit the caller process group instead of creating a new session")
    args = parser.parse_args(argv)
    for key in (
        "WANNIERNLQG_SELECTION_TEST_PHASE",
        "WANNIERNLQG_PARAMETER_TEST_PHASE",
        "WANNIERNLQG_JERK_TEST_PHASE",
    ):
        if os.environ.get(key, "all") not in ("", "all"):
            parser.error(f"{key} selects targeted unit phases; use the registered targeted adapter instead of a complete suite")
    if os.environ.get(NESTED_ENV):
        parser.error("Nested test scheduling is prohibited")
    try:
        tasks = suite_tasks(args.suite, args.mpi_profile, args.task)
    except ValueError as exc:
        parser.error(str(exc))
    minimum = max(task_cpu_slots(task, args.jobs) for task in tasks)
    if args.jobs < 1 or args.cpu_budget < minimum:
        parser.error(f"--jobs must be positive and --cpu-budget at least {minimum} for {args.suite}")
    if args.cpu_budget > (os.cpu_count() or 1):
        parser.error("--cpu-budget exceeds available logical CPUs")
    if args.dry_run:
        dry_tasks = []
        for task in tasks:
            if task.mode == "fast" and args.jobs >= 3:
                entry: dict[str, Any] = {
                    "task": task.name,
                    "command": None,
                    "command_mode": "sharded",
                    "fast_sharding_schema": SHARDED_FAST_SCHEMA,
                    "shards": [
                        {
                            "shard": spec,
                            "command": fast_shard_julia_command(args.julia, spec),
                            "environment_selection": fast_shard_environment_selection(spec),
                        }
                        for spec in fast_shard_specs(args.jobs)
                    ],
                }
            else:
                entry = {"task": task.name, "command": julia_command(args.julia, task)}
            dry_tasks.append(entry)
        print(json.dumps({"suite": args.suite, **mpi_contract(args.mpi_profile), "jobs_effective": args.jobs, "cpu_slots_per_task": {task.name: task_cpu_slots(task, args.jobs) for task in tasks}, "mpi_exclusive": True, "tasks": dry_tasks}, indent=2))
        return 0
    output = args.output_dir
    if output is None:
        output = Path(tempfile.mkdtemp(prefix="wanniernlqg-test-run-")) / "results"
    output = output.expanduser().resolve()
    if output.exists():
        parser.error("--output-dir must be a new directory to preserve earlier evidence")
    summary = run_suite(tasks, args.julia, output, args.jobs, args.cpu_budget, args.owned_group, args.task)
    print(f"{summary['status']}: {output / 'summary.json'}")
    return 0 if summary["status"] == "PASS" else (130 if summary["status"] == "INTERRUPTED" else 1)


if __name__ == "__main__":
    raise SystemExit(main())
