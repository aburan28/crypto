#!/usr/bin/env python3
"""Run the frozen coordinate-input Dickson y-chart panel.

This file schedules native programs and records receipts; it does no curve or
solver arithmetic. An incomplete process or search is retained as a censor.
The source tree must be committed and the output directory new and empty.
"""

import argparse
import hashlib
import json
import os
import platform
import resource
import signal
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path


MANIFEST = {
    "p367_b4_pos": (367, 4, 26, 350, 120),
    "p367_b4_miss": (367, 4, 4, 183, 120),
    "p8191_b4_miss": (8191, 4, 0, 2791, 120),
    "p8191_b8_pos": (8191, 8, 6414, 4782, 120),
    "p8191_b8_miss": (8191, 8, 0, 2791, 120),
    "p8191_b8_legacy": (8191, 8, 5653, 7768, 120),
    "p8191_b16_pos": (8191, 16, 8109, 7732, 180),
    "p8191_b16_miss": (8191, 16, 1, 1857, 180),
    "p131071_b4_miss": (131071, 4, 0, 49533, 120),
    "p131071_b8_pos": (131071, 8, 108224, 47405, 120),
    "p131071_b8_miss": (131071, 8, 0, 49533, 120),
    "p131071_b16_pos": (131071, 16, 127649, 31352, 180),
    "p131071_b16_miss": (131071, 16, 0, 49533, 180),
}
ORDER = (
    "p367_b4_pos", "p367_b4_miss",
    "p8191_b4_miss", "p131071_b4_miss",
    "p8191_b8_pos", "p8191_b8_miss", "p8191_b8_legacy",
    "p131071_b8_pos", "p131071_b8_miss",
    "p8191_b16_pos", "p8191_b16_miss",
    "p131071_b16_pos", "p131071_b16_miss",
)
CONTROLS = (
    "planted", "duplicate_column", "nonrational_fibre",
    "noninvertible", "prime_class", "zero_y_valid", "zero_y_duplicate",
    "guard_miss",
)
AS_LIMIT = 2 * 1024**3
VERIFIER_PARTIAL_LIMIT = 300
VERIFIER_FULL_LIMIT = 600


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def producer_source_digest(here: Path) -> str:
    producer = here / "producer"
    sources = sorted(path.relative_to(producer).as_posix()
                     for path in producer.rglob("*.rs"))
    if sources != ["src/main.rs"] or (producer / "build.rs").exists():
        raise ValueError(f"producer source manifest changed: {sources}")
    hasher = hashlib.sha256()
    hasher.update((producer / "src" / "main.rs").read_bytes())
    hasher.update(b"\0")
    hasher.update((producer / "Cargo.toml").read_bytes())
    hasher.update(b"\0")
    hasher.update((producer / "Cargo.lock").read_bytes())
    return hasher.hexdigest()


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def atomic_json(path: Path, value: dict) -> None:
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def read_json(path: Path) -> dict | None:
    try:
        value = json.loads(path.read_text())
    except (OSError, UnicodeError, json.JSONDecodeError):
        return None
    return value if isinstance(value, dict) else None


def frozen_source(here: Path) -> str:
    repo = here.parents[1]
    paths = [
        here / "PROTOCOL.md", here / "run_panel.py", here / "analyze_receipts.py",
        here / "producer", here / "verifier",
    ]
    relative = [str(path.relative_to(repo)) for path in paths]
    status = subprocess.run(
        ["git", "status", "--porcelain", "--", *relative],
        cwd=repo, text=True, capture_output=True, check=True,
    )
    if status.stdout.strip():
        raise ValueError(f"scientific source is not committed: {status.stdout.strip()}")
    head = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=repo, text=True,
        capture_output=True, check=True,
    ).stdout.strip()
    for path in paths[:3]:
        listed = subprocess.run(
            ["git", "ls-files", "--error-unmatch", "--", str(path.relative_to(repo))],
            cwd=repo, text=True, capture_output=True,
        )
        if listed.returncode != 0:
            raise ValueError(f"scientific source is untracked: {path}")
    for directory in paths[3:]:
        listed = subprocess.run(
            ["git", "ls-files", "--", str(directory.relative_to(repo))],
            cwd=repo, text=True, capture_output=True, check=True,
        )
        if not listed.stdout.strip():
            raise ValueError(f"scientific source directory is untracked: {directory}")
    return head


def host_info() -> dict:
    cpu_model = None
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                cpu_model = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    try:
        rustc = subprocess.run(
            ["rustc", "--version"], text=True, capture_output=True,
            check=False, timeout=10,
        ).stdout.strip()
    except (OSError, subprocess.TimeoutExpired):
        rustc = None
    return {
        "platform": platform.platform(),
        "cpu_model": cpu_model,
        "logical_cpus": os.cpu_count(),
        "rustc": rustc,
        "python": sys.version.split()[0],
        "producer_threads": 1,
        "thread_env": {"RAYON_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
    }


def _cap_address_space() -> None:
    resource.setrlimit(resource.RLIMIT_AS, (AS_LIMIT, AS_LIMIT))


def external_call(
    command: list[str], prefix: Path, deadline: int,
    cap_address_space: bool,
) -> dict:
    """Get process-specific wait4 usage, preserve stdout/stderr, kill group at cap."""
    stdout_path = Path(str(prefix) + ".stdout")
    stderr_path = Path(str(prefix) + ".stderr")
    receipt_path = Path(str(prefix) + ".call.json")
    start = time.monotonic_ns()
    timed_out = False
    error = None
    returncode = None
    usage = None
    child_env = os.environ.copy()
    child_env.update(RAYON_NUM_THREADS="1", OMP_NUM_THREADS="1")
    with stdout_path.open("wb") as stdout, stderr_path.open("wb") as stderr:
        try:
            process = subprocess.Popen(
                command, stdout=stdout, stderr=stderr, start_new_session=True,
                preexec_fn=_cap_address_space if cap_address_space else None,
                env=child_env,
            )
            while True:
                pid, status, usage = os.wait4(process.pid, os.WNOHANG)
                if pid:
                    returncode = os.waitstatus_to_exitcode(status)
                    process.returncode = returncode
                    break
                if time.monotonic_ns() - start >= deadline * 1_000_000_000:
                    timed_out = True
                    try:
                        os.killpg(process.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    _, status, usage = os.wait4(process.pid, 0)
                    returncode = os.waitstatus_to_exitcode(status)
                    process.returncode = returncode
                    break
                time.sleep(0.02)
        except (OSError, subprocess.SubprocessError) as exc:
            error = f"{type(exc).__name__}: {exc}"
            stderr.write(error.encode())
    receipt = {
        "schema": "m61-dickson-y-external-call/v1",
        "command": command,
        "deadline_seconds": deadline,
        "rlimit_as_bytes": AS_LIMIT if cap_address_space else None,
        "thread_env": {"RAYON_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
        "wall_ns": time.monotonic_ns() - start,
        "timed_out": timed_out,
        "returncode": returncode,
        "error": error,
        "user_cpu_ns": round(usage.ru_utime * 1e9) if usage else None,
        "system_cpu_ns": round(usage.ru_stime * 1e9) if usage else None,
        "peak_rss_kib": usage.ru_maxrss if usage else None,
        "stdout_sha256": digest(stdout_path),
        "stderr_sha256": digest(stderr_path),
    }
    atomic_json(receipt_path, receipt)
    return receipt


def parse_case(path: Path, fixture_id: str) -> dict | None:
    try:
        lines = path.read_text().splitlines()
    except (OSError, UnicodeError):
        return None
    if not lines:
        return None
    fields = lines[0].split("\t")
    p, b, x, y, _ = MANIFEST[fixture_id]
    if len(fields) != 9 or fields[:6] != [
        "case", fixture_id, str(p), str(b), str(x), str(y),
    ]:
        return None
    verdict, count, complete = fields[6:]
    if verdict not in {
        "solutions", "miss", "geometric_refusal", "undetermined",
        "construction_only",
    } or not count.isdecimal() or complete not in {"0", "1"}:
        return None
    if int(count) != len(lines) - 1:
        return None
    if any(len(line.split("\t")) != 22 or line.split("\t")[:2]
           != ["candidate", fixture_id] for line in lines[1:]):
        return None
    if complete == "1" and verdict not in {"solutions", "miss", "geometric_refusal"}:
        return None
    if complete == "0" and verdict in {"solutions", "miss", "geometric_refusal"}:
        return None
    if verdict == "solutions" and int(count) == 0:
        return None
    if verdict in {"geometric_refusal", "construction_only"} and int(count):
        return None
    return {
        "verdict": verdict, "candidate_count": int(count),
        "complete": complete == "1",
    }


def synthetic_censor(output: Path, fixture_id: str, reason: str) -> tuple[Path, dict]:
    p, b, x, y, _ = MANIFEST[fixture_id]
    directory = output / "external_censors"
    directory.mkdir(exist_ok=True)
    path = directory / f"{fixture_id}.tsv"
    path.write_text(f"case\t{fixture_id}\t{p}\t{b}\t{x}\t{y}"
                    "\tundetermined\t0\t0\n")
    return path, {"reason": reason, "kind": "external_censor"}


def run_control(producer: Path, name: str, output: Path) -> dict:
    prefix = output / "controls" / name
    command = [str(producer), "--control", name, str(prefix)]
    call = external_call(command, prefix, 120, True)
    record = read_json(prefix.with_suffix(".json"))
    tsv = prefix.with_suffix(".tsv")
    passed = (call["returncode"] == 0 and not call["timed_out"]
              and record is not None and record.get("control_id") == name
              and record.get("passed") is True
              and record.get("source_sha256") ==
              producer_source_digest(Path(__file__).resolve().parent)
              and tsv.is_file())
    return {
        "name": name, "passed": passed, "call": call,
        "producer_json_sha256": digest(prefix.with_suffix(".json")) if record else None,
        "producer_tsv_sha256": digest(tsv) if tsv.is_file() else None,
    }


def run_case(producer: Path, fixture_id: str, output: Path, construction_only: bool) -> dict:
    p, b, x, y, deadline = MANIFEST[fixture_id]
    prefix = output / fixture_id
    command = [str(producer), "--fixture", fixture_id, str(p), str(b),
               str(x), str(y), str(deadline), "32", str(prefix)]
    if construction_only:
        command.append("--construction-only")
    call = external_call(command, prefix, deadline, True)
    tsv = prefix.with_suffix(".tsv")
    cost = prefix.with_suffix(".json")
    row = parse_case(tsv, fixture_id)
    record = read_json(cost)
    reason = None
    if call["timed_out"]:
        reason = "external_wall_timeout"
    elif call["returncode"] != 0:
        reason = "producer_process_failure"
    elif row is None:
        reason = "producer_tsv_missing_or_malformed"
    elif record is None:
        reason = "producer_json_missing_or_malformed"
    elif (record.get("fixture_id") != fixture_id or record.get("p") != p
          or record.get("b") != b or record.get("target") != {"x": x, "y": y}
          or record.get("verdict") != row["verdict"]
          or record.get("complete") is not row["complete"]
          or record.get("candidate_count") != row["candidate_count"]
          or record.get("source_sha256") !=
          producer_source_digest(Path(__file__).resolve().parent)):
        reason = "producer_json_identity_or_status_mismatch"
    elif construction_only and row["verdict"] != "construction_only":
        reason = "unverified_b16_search_attempt"
    elif not construction_only and row["verdict"] == "construction_only":
        reason = "unexpected_construction_only"
    if reason:
        selected, censor = synthetic_censor(output, fixture_id, reason)
        external_status = "external_censor"
    else:
        selected, censor = tsv, None
        external_status = "completed_process"
    return {
        "fixture_id": fixture_id,
        "mode": "construction_only" if construction_only else "search_or_geometry",
        "external_status": external_status,
        "call": call,
        "producer_tsv_path": str(tsv) if tsv.exists() else None,
        "producer_tsv_sha256": digest(tsv) if tsv.exists() else None,
        "producer_json_path": str(cost) if cost.exists() else None,
        "producer_json_sha256": digest(cost) if cost.exists() else None,
        "selected_tsv_path": str(selected),
        "selected_tsv_sha256": digest(selected),
        "selected_case": parse_case(selected, fixture_id),
        "censor": censor,
    }


def run_verifier(
    verifier: Path, label: str, output: Path, files: list[Path],
    partial: bool = False, controls: bool = False, control_files: bool = False,
) -> dict:
    command = [str(verifier)]
    if controls:
        command.append("--controls")
    elif control_files:
        command.append("--control-file")
    elif partial:
        command.append("--partial")
    command.extend(str(path) for path in files)
    prefix = output / "checks" / label
    call = external_call(
        command, prefix,
        VERIFIER_FULL_LIMIT if not partial and not controls and not control_files
        else VERIFIER_PARTIAL_LIMIT,
        False,
    )
    passed = call["returncode"] == 0 and not call["timed_out"]
    return {"name": label, "passed": passed, "call": call,
            "case_paths": [str(path) for path in files]}


def gate_for_prime(prime: int, by_id: dict, verification: dict) -> dict:
    pos = by_id[f"p{prime}_b8_pos"]
    miss = by_id[f"p{prime}_b8_miss"]
    pos_case = pos["selected_case"]
    miss_case = miss["selected_case"]
    complete = (
        pos["external_status"] == "completed_process"
        and miss["external_status"] == "completed_process"
        and pos_case is not None and miss_case is not None
        and pos_case["verdict"] == "solutions" and pos_case["complete"]
        and miss_case["verdict"] == "miss" and miss_case["complete"]
    )
    allow = complete and verification["passed"]
    return {
        "prime": prime, "b8_pair_complete": complete,
        "partial_verifier_passed": verification["passed"],
        "allow_b16_search": allow,
        "reason": "complete_verified_b8_pair" if allow else "b8_pair_not_complete_verified",
    }


def mutation_probe(verifier: Path, by_id: dict, output: Path) -> list[dict]:
    """One-field changes to a saved case; a nonzero verifier exit is required."""
    case_source = Path(by_id["p367_b4_pos"]["selected_tsv_path"])
    control_source = output / "controls" / "planted.tsv"
    mutations: list[dict] = []
    directory = output / "mutations"
    directory.mkdir(exist_ok=True)

    def attempt(label: str, source: Path, line_index: int, field_index: int,
                value: str, control_file: bool = False) -> None:
        lines = source.read_text().splitlines()
        changed = [line.split("\t") for line in lines]
        old = changed[line_index][field_index]
        if value == old:
            raise ValueError(f"{label}: no actual mutation")
        changed[line_index][field_index] = value
        path = directory / f"{label}.tsv"
        path.write_text("\n".join("\t".join(line) for line in changed) + "\n")
        result = run_verifier(
            verifier, f"mutation_{label}", output, [path],
            partial=not control_file, control_files=control_file,
        )
        call = result["call"]
        rejected = (call["returncode"] is not None and call["returncode"] != 0
                    and not call["timed_out"] and call["error"] is None)
        mutations.append({
            "name": label, "source": str(source), "mutated_path": str(path),
            "old": old, "new": value, "line": line_index,
            "field": field_index, "rejected": rejected,
            "verification": result,
        })

    fields = case_source.read_text().splitlines()[0].split("\t")
    p = MANIFEST["p367_b4_pos"][0]
    attempt("target_x", case_source, 0, 4, str((int(fields[4]) + 1) % p))
    flipped = "miss" if fields[6] != "miss" else "solutions"
    attempt("verdict", case_source, 0, 6, flipped)
    control_rows = control_source.read_text().splitlines()
    if len(control_rows) < 2:
        raise ValueError("fixed planted control lacks candidate for mutation")
    candidate = control_rows[1].split("\t")
    for name, index in (("guard_discriminant", 12), ("witness_x", 14)):
        if not candidate[index].isdecimal():
            raise ValueError(f"fixed planted control lacks numeric {name}")
        attempt(name, control_source, 1, index,
                str((int(candidate[index]) + 1) % 8191), control_file=True)
    return mutations


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("producer_binary", type=Path)
    parser.add_argument("verifier_binary", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    source_head = frozen_source(here)
    producer = args.producer_binary.resolve(strict=True)
    verifier = args.verifier_binary.resolve(strict=True)
    for binary in (producer, verifier):
        if not binary.is_file() or not os.access(binary, os.X_OK):
            parser.error(f"not executable: {binary}")
    output = args.output_dir.resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        parser.error("output directory must be new or empty")
    output.mkdir(parents=True, exist_ok=True)
    (output / "controls").mkdir()
    (output / "checks").mkdir()
    summary_path = output / "panel_summary.json"
    summary = {
        "schema": "m61-dickson-y-panel/v1", "started_utc": utc_now(),
        "complete": False, "source_head": source_head,
        "protocol_sha256": digest(here / "PROTOCOL.md"),
        "runner_sha256": digest(here / "run_panel.py"),
        "analyzer_sha256": digest(here / "analyze_receipts.py"),
        "producer_source_sha256": producer_source_digest(here),
        "producer_source_hash_format":
        "SHA256(src/main.rs || NUL || Cargo.toml || NUL || Cargo.lock); only src/main.rs allowed",
        "verifier_source_sha256": digest(here / "verifier" / "verify.rs"),
        "producer_binary": str(producer), "producer_binary_sha256": digest(producer),
        "verifier_binary": str(verifier), "verifier_binary_sha256": digest(verifier),
        "host": host_info(), "manifest_order": list(ORDER),
        "control_order": list(CONTROLS), "controls": [], "cases": [],
        "verifications": [], "gates": {}, "mutations": [],
    }
    atomic_json(summary_path, summary)

    independent_controls = run_verifier(verifier, "fixed_controls", output, [], controls=True)
    summary["verifications"].append(independent_controls)
    atomic_json(summary_path, summary)
    for name in CONTROLS:
        result = run_control(producer, name, output)
        summary["controls"].append(result)
        atomic_json(summary_path, summary)
    control_files = run_verifier(
        verifier, "producer_control_files", output,
        [output / "controls" / f"{name}.tsv" for name in CONTROLS],
        control_files=True,
    )
    summary["verifications"].append(control_files)
    atomic_json(summary_path, summary)
    if not independent_controls["passed"] or not control_files["passed"] or not all(
        control["passed"] for control in summary["controls"]
    ):
        summary.update(status="control_failure", finished_utc=utc_now())
        atomic_json(summary_path, summary)
        return 1

    by_id: dict[str, dict] = {}
    for fixture_id in ORDER:
        if fixture_id in {"p8191_b16_pos", "p131071_b16_pos"}:
            prime = MANIFEST[fixture_id][0]
            pair = [Path(by_id[f"p{prime}_b8_{label}"]["selected_tsv_path"])
                    for label in ("pos", "miss")]
            check = run_verifier(verifier, f"p{prime}_b8_pair", output, pair, partial=True)
            summary["verifications"].append(check)
            summary["gates"][str(prime)] = gate_for_prime(prime, by_id, check)
            atomic_json(summary_path, summary)
        p, b, _, _, _ = MANIFEST[fixture_id]
        construction_only = b == 16 and not summary["gates"][str(p)]["allow_b16_search"]
        result = run_case(producer, fixture_id, output, construction_only)
        by_id[fixture_id] = result
        summary["cases"].append(result)
        atomic_json(summary_path, summary)

    paths = [Path(by_id[fixture_id]["selected_tsv_path"]) for fixture_id in ORDER]
    full = run_verifier(verifier, "full_panel", output, paths)
    summary["verifications"].append(full)
    if full["passed"]:
        summary["mutations"] = mutation_probe(verifier, by_id, output)
    censors = sum(not by_id[fixture_id]["selected_case"]["complete"]
                  for fixture_id in ORDER)
    external_censors = sum(by_id[fixture_id]["external_status"] == "external_censor"
                           for fixture_id in ORDER)
    mutation_passed = bool(summary["mutations"]) and all(
        item["rejected"] for item in summary["mutations"]
    )
    summary.update(
        complete=True, finished_utc=utc_now(), censored_cases=censors,
        external_censors=external_censors,
        status=("verifier_failure" if not full["passed"] else
                "mutation_failure" if not mutation_passed else
                "verified_with_censors" if censors else "verified_complete"),
    )
    atomic_json(summary_path, summary)
    print(json.dumps({
        "summary_path": str(summary_path), "status": summary["status"],
        "censored_cases": censors, "external_censors": external_censors,
        "b16_gates": summary["gates"],
    }, sort_keys=True))
    return 0 if full["passed"] and mutation_passed else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, UnicodeError, json.JSONDecodeError, ValueError,
            subprocess.SubprocessError) as error:
        print(f"PANEL_ERROR {error}", file=sys.stderr)
        sys.exit(1)
