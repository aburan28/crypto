#!/usr/bin/env python3
"""Plan, validate, run, and summarize the frozen A4 six-cell ladder.

This is a protocol-amendment candidate for the external PR-123 builder.  It
imports the lead-sweep watchdog implementation but deliberately does not claim
to be a ``lead-testing.lead/v1`` plug-in.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import importlib.util
import json
import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
SPEC_PATH = HERE / "spec.json"


def load_json(path: Path):
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def effective_memory_gib() -> float:
    values = []
    try:
        total_kib = next(
            int(line.split()[1])
            for line in Path("/proc/meminfo").read_text().splitlines()
            if line.startswith("MemTotal:")
        )
        values.append(total_kib / (1 << 20))
    except (OSError, StopIteration, ValueError):
        pass
    for path in (Path("/sys/fs/cgroup/memory.max"),
                 Path("/sys/fs/cgroup/memory/memory.limit_in_bytes")):
        try:
            raw = path.read_text().strip()
            if raw != "max":
                limit = int(raw) / (1 << 30)
                # Some cgroup-v1 hosts expose an effectively unlimited sentinel.
                if limit < (1 << 40):
                    values.append(limit)
        except (OSError, ValueError):
            continue
    return min(values) if values else 0.0


def parse_deadline(raw: str) -> dt.datetime:
    value = raw.replace("Z", "+00:00")
    parsed = dt.datetime.fromisoformat(value)
    if parsed.tzinfo is None:
        raise ValueError("deadline must include a timezone (use Z for UTC)")
    parsed = parsed.astimezone(dt.timezone.utc)
    if parsed <= dt.datetime.now(dt.timezone.utc):
        raise ValueError("deadline is not in the future")
    return parsed


def validate_source(source_root: Path, spec: dict) -> list[dict]:
    records = []
    for relative, expected in spec["source_files"].items():
        path = source_root / relative
        if not path.is_file():
            raise SystemExit(f"missing frozen source: {path}")
        observed = sha256(path)
        if observed != expected:
            raise SystemExit(
                f"source hash mismatch for {relative}: {observed} != {expected}"
            )
        records.append({"path": relative, "sha256": observed})
    return records


def resolve_tool(name: str) -> dict:
    path = shutil.which(name)
    if path is None:
        raise SystemExit(f"required tool is unavailable: {name}")
    record = {"name": name, "path": path, "sha256": sha256(Path(path))}
    probes = ([name, "--version"], [name, "-v"], [name, "-h"])
    for probe in probes:
        try:
            run = subprocess.run(probe, capture_output=True, text=True, timeout=10)
        except (OSError, subprocess.TimeoutExpired):
            continue
        text = (run.stdout + "\n" + run.stderr).strip()
        if text:
            record["version_probe"] = probe[1:]
            record["version_output_first_line"] = text.splitlines()[0][:500]
            break
    return record


def python_versions() -> dict:
    code = (
        "import json,sys,sympy,flint; "
        "print(json.dumps({'python':sys.version,'sympy':sympy.__version__,"
        "'flint':getattr(flint,'__version__','unknown')}))"
    )
    run = subprocess.run([sys.executable, "-c", code], check=True,
                         capture_output=True, text=True)
    return json.loads(run.stdout)


def load_watchdog(workspace_root: Path, spec: dict):
    path = workspace_root / "tools" / "lead_sweep.py"
    if not path.is_file():
        raise SystemExit(f"lead-sweep runner not found: {path}")
    registry = workspace_root / "docs" / "lead-testing" / "registry.json"
    if not registry.is_file():
        raise SystemExit(f"lead-sweep registry not found: {registry}")
    registry_hash = sha256(registry)
    expected = spec["lead_sweep_registry_sha256"]
    if registry_hash != expected:
        raise SystemExit(
            f"lead-sweep registry hash mismatch: {registry_hash} != {expected}"
        )
    module_spec = importlib.util.spec_from_file_location("a4_lead_sweep", path)
    module = importlib.util.module_from_spec(module_spec)
    assert module_spec.loader is not None
    module_spec.loader.exec_module(module)
    return module, sha256(path), registry_hash


def cell_command(source_root: Path, cell: dict, cell_dir: Path, spec: dict) -> list[str]:
    fixed = spec["fixed_inputs"]
    solver = spec["solver"]
    return [
        sys.executable,
        str(source_root / "harness" / "sph.py"),
        "run",
        "--plugin", str(source_root / "symblock" / "builders_symblock.py"),
        "--builder", cell["builder"],
        "--m", str(cell["m"]),
        "--t", str(cell["t"]),
        "--bits", str(fixed["bits"]),
        "--seed", str(fixed["seed"]),
        "--random",
        "--encoding", cell["encoding"],
        "--timeout", str(solver["inner_timeout_seconds"]),
        "--mem-gb", str(solver["inner_address_space_gib"]),
        "--keep-input", str(cell_dir / "input.ms"),
    ]


def extract_record(log_path: Path) -> dict:
    candidates = []
    for line in log_path.read_text(errors="replace").splitlines():
        try:
            value = json.loads(line)
        except json.JSONDecodeError:
            continue
        if isinstance(value, dict) and "builder" in value and "status" in value:
            candidates.append(value)
    if len(candidates) != 1:
        raise ValueError(f"expected one solver JSON record, found {len(candidates)}")
    record = candidates[0]
    required = ("m", "t", "builder", "status", "solving_degree", "deg_profile",
                "max_rows", "max_cols", "peak_rss_kb")
    missing = [field for field in required if field not in record]
    if missing:
        raise ValueError(f"solver record misses {missing}")
    return record


def classify(watch: dict, solver: dict | None, parse_error: str | None) -> str:
    if watch["status"] != "ok":
        return watch["status"]
    if parse_error is not None or solver is None:
        return "invalid"
    status = solver.get("status")
    if status == "ok":
        degree = solver.get("solving_degree")
        profile = solver.get("deg_profile")
        if not isinstance(degree, int) or degree <= 0 or not isinstance(profile, list):
            return "invalid"
        return "ok"
    if status == "timeout":
        return "timeout"
    if status == "oom":
        return "oom_alloc"
    # A bare segfault can be an msolve defect or its response to RLIMIT_AS;
    # without an allocation marker it is not relabelled as OOM.
    return "crashed"


def run_cell(watchdog, source_root: Path, out_root: Path, cell: dict, spec: dict) -> dict:
    cell_dir = out_root / "cells" / cell["id"]
    cell_dir.mkdir(parents=True, exist_ok=False)
    command = cell_command(source_root, cell, cell_dir, spec)
    log_path = cell_dir / "solver.log"
    resources = spec["resources"]
    watch = watchdog.watched_run(
        command,
        log_path,
        resources["process_tree_rss_ceiling_gib"],
        resources["cell_wall_seconds"],
        poll=0.25,
        host_floor_gib=resources["host_available_floor_gib"],
        cwd=str(source_root),
    )
    (cell_dir / "watchdog.json").write_text(json.dumps(watch, indent=2) + "\n")
    solver = None
    parse_error = None
    if watch["status"] == "ok":
        try:
            solver = extract_record(log_path)
        except (OSError, ValueError) as exc:
            parse_error = str(exc)
    input_hash = sha256(cell_dir / "input.ms") if (cell_dir / "input.ms").is_file() else None
    result = {
        "cell": cell,
        "command": command,
        "watchdog": watch,
        "solver": solver,
        "parse_error": parse_error,
        "input_sha256": input_hash,
        "classification": classify(watch, solver, parse_error),
    }
    (cell_dir / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


def summarize(results: list[dict], spec: dict) -> dict:
    control_id = spec["parse_control"]["id"]
    control = next((item for item in results if item["cell"]["id"] == control_id), None)
    control_pass = bool(
        control
        and control["classification"] == spec["parse_control"]["expected_status"]
        and control["solver"]["solving_degree"]
        == spec["parse_control"]["expected_solving_degree"]
    )
    decisions = {}
    requested_ids = {item["id"] for item in spec["cells"]}
    for m in (4, 5):
        rows = sorted(
            (item for item in results
             if item["cell"]["id"] in requested_ids and item["cell"]["m"] == m),
            key=lambda item: item["cell"]["t"],
        )
        complete = len(rows) == 3 and all(item["classification"] == "ok" for item in rows)
        degrees = [item["solver"]["solving_degree"] for item in rows] if complete else []
        rising = complete and all(b >= a + 1 for a, b in zip(degrees, degrees[1:]))
        decisions[str(m)] = {
            "complete": complete,
            "degrees": degrees,
            "decision": "KILL_BOUNDED_DEGREE" if rising else (
                "KEEP_OPEN_FINISHED_PREFIX" if complete else "INCOMPLETE"
            ),
        }
    return {"parse_control_pass": control_pass, "by_m": decisions}


def command_plan(args, spec: dict) -> int:
    source = Path(args.source_root).resolve()
    for cell in [spec["parse_control"], *spec["cells"]]:
        placeholder = Path("OUT") / "cells" / cell["id"]
        print(json.dumps({"id": cell["id"], "command": cell_command(source, cell, placeholder, spec)}))
    return 0


def command_check(args, spec: dict) -> int:
    sources = validate_source(Path(args.source_root).resolve(), spec)
    watchdog, runner_hash, registry_hash = load_watchdog(
        Path(args.workspace_root).resolve(), spec
    )
    del watchdog
    report = {
        "sources": sources,
        "lead_sweep_sha256": runner_hash,
        "lead_sweep_registry_sha256": registry_hash,
        "effective_memory_gib": effective_memory_gib(),
        "tools": [resolve_tool("msolve"), resolve_tool("Singular")],
        "python": python_versions(),
    }
    print(json.dumps(report, indent=2))
    return 0


def command_run(args, spec: dict) -> int:
    source_root = Path(args.source_root).resolve()
    workspace_root = Path(args.workspace_root).resolve()
    out_root = Path(args.out).resolve()
    if out_root.exists():
        raise SystemExit(f"refusing duplicate/overwrite output directory: {out_root}")
    deadline = parse_deadline(args.deadline)
    if args.cost_ceiling_usd <= 0:
        raise SystemExit("cost ceiling must be positive")
    memory = effective_memory_gib()
    minimum = spec["resources"]["minimum_effective_memory_gib"]
    if memory < minimum:
        raise SystemExit(f"effective memory {memory:.2f} GiB is below required {minimum} GiB")
    sources = validate_source(source_root, spec)
    tools = [resolve_tool("msolve"), resolve_tool("Singular")]
    watchdog, runner_hash, registry_hash = load_watchdog(workspace_root, spec)
    out_root.mkdir(parents=True)
    manifest = {
        "schema": "a4.divisor-ladder.run/v1",
        "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "absolute_deadline_utc": deadline.isoformat(),
        "cost_ceiling_usd": args.cost_ceiling_usd,
        "spec": spec,
        "sources": sources,
        "lead_sweep_sha256": runner_hash,
        "lead_sweep_registry_sha256": registry_hash,
        "effective_memory_gib": memory,
        "host": {"platform": platform.platform(), "uname": list(platform.uname())},
        "tools": tools,
        "python": python_versions(),
    }
    (out_root / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    results = []
    control = run_cell(watchdog, source_root, out_root, spec["parse_control"], spec)
    results.append(control)
    expected = spec["parse_control"]["expected_solving_degree"]
    if control["classification"] != "ok" or control["solver"]["solving_degree"] != expected:
        summary = summarize(results, spec)
        (out_root / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        raise SystemExit("parse control failed; requested cells were not started")
    for cell in spec["cells"]:
        if dt.datetime.now(dt.timezone.utc) >= deadline:
            results.append({"cell": cell, "classification": "not_started_deadline"})
            break
        results.append(run_cell(watchdog, source_root, out_root, cell, spec))
    summary = summarize(results, spec)
    (out_root / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return 0 if summary["parse_control_pass"] else 1


def main() -> int:
    spec = load_json(SPEC_PATH)
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("plan", "check"):
        part = sub.add_parser(name)
        part.add_argument("--source-root", required=True)
        if name == "check":
            part.add_argument("--workspace-root", required=True)
    run = sub.add_parser("run")
    run.add_argument("--source-root", required=True)
    run.add_argument("--workspace-root", required=True)
    run.add_argument("--out", required=True)
    run.add_argument("--deadline", required=True)
    run.add_argument("--cost-ceiling-usd", type=float, required=True)
    args = parser.parse_args()
    if args.command == "plan":
        return command_plan(args, spec)
    if args.command == "check":
        return command_check(args, spec)
    return command_run(args, spec)


if __name__ == "__main__":
    raise SystemExit(main())
