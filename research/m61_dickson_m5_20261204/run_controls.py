#!/usr/bin/env python3
"""Source-frozen native m5 supplied-section panel, not a coordinate search."""
import hashlib
import json
import os
import platform
import resource
import signal
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
AS_LIMIT = 2 * 1024**3
CASES = (
    "p8191_b8_pos", "p8191_b8_miss", "p8191_b16_pos", "p8191_b16_miss",
    "p131071_b16_pos", "p131071_b16_miss", "p131071_b32_pos",
    "p131071_b32_miss",
)
HEADER = ("schema\tid\tp\tB\tr\ts\tverdict\tL\ttruth_count\t"
          "tuples_checked\torder\tseed_a\tseed_trials\troot_add\troot_mul\t"
          "root_inv\ttruth_add\ttruth_mul\ttruth_inv\ttruth_group_calls\t"
          "section_add\tsection_mul\tsection_inv\tquotient_add\tquotient_mul\t"
          "quotient_inv\tb\tc\td\tu\tv\tq0\tq1\tq2\tq3\tq4\tq5\tleaves")


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, sort_keys=True, indent=2) + "\n")


def committed_source():
    rel = ["research/m61_dickson_m5_20261204/PROTOCOL.md",
           "research/m61_dickson_m5_20261204/run_controls.py",
           "research/m61_dickson_m5_20261204/control/producer.rs",
           "research/m61_dickson_m5_20261204/control/verifier.rs"]
    dirty = subprocess.run(["git", "status", "--porcelain", "--", *rel],
                           cwd=REPO, capture_output=True, text=True, check=True)
    if dirty.stdout.strip():
        raise ValueError(f"control source dirty: {dirty.stdout.strip()}")
    subprocess.run(["git", "ls-files", "--error-unmatch", "--", *rel],
                   cwd=REPO, capture_output=True, text=True, check=True)
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO,
                          capture_output=True, text=True, check=True).stdout.strip()
    return head, {path: digest(REPO / path) for path in rel}


def external_call(cmd, prefix, deadline, cap=True):
    stdout = Path(str(prefix) + ".stdout")
    stderr = Path(str(prefix) + ".stderr")
    start = time.monotonic_ns()
    usage = None
    timed_out = False
    error = None
    returncode = None
    child_env = os.environ.copy()
    child_env.update(RAYON_NUM_THREADS="1", OMP_NUM_THREADS="1")
    def limit():
        resource.setrlimit(resource.RLIMIT_AS, (AS_LIMIT, AS_LIMIT))
    with stdout.open("wb") as out, stderr.open("wb") as err:
        try:
            proc = subprocess.Popen(cmd, stdout=out, stderr=err,
                                    start_new_session=True, env=child_env,
                                    preexec_fn=limit if cap else None)
            while True:
                pid, status, usage = os.wait4(proc.pid, os.WNOHANG)
                if pid:
                    returncode = os.waitstatus_to_exitcode(status)
                    break
                if time.monotonic_ns() - start >= deadline * 1_000_000_000:
                    timed_out = True
                    try:
                        os.killpg(proc.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    _, status, usage = os.wait4(proc.pid, 0)
                    returncode = os.waitstatus_to_exitcode(status)
                    break
                time.sleep(0.02)
        except (OSError, subprocess.SubprocessError) as exc:
            error = f"{type(exc).__name__}: {exc}"
            err.write(error.encode())
    record = {
        "schema": "m5-section-external-call/v1", "command": cmd,
        "deadline_seconds": deadline, "rlimit_as_bytes": AS_LIMIT if cap else None,
        "thread_env": {"RAYON_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
        "wall_ns": time.monotonic_ns() - start, "timed_out": timed_out,
        "returncode": returncode, "error": error,
        "user_cpu_ns": round(usage.ru_utime * 1e9) if usage else None,
        "system_cpu_ns": round(usage.ru_stime * 1e9) if usage else None,
        "peak_rss_kib": usage.ru_maxrss if usage else None,
        "stdout_sha256": digest(stdout), "stderr_sha256": digest(stderr),
    }
    write_json(Path(str(prefix) + ".call.json"), record)
    return record


def valid_tsv(path, case):
    try:
        lines = path.read_text().splitlines()
    except (OSError, UnicodeError):
        return False
    if len(lines) != 2 or lines[0] != HEADER:
        return False
    fields = lines[1].split("\t")
    return len(fields) == 38 and fields[0] == "m5-section/v1" and fields[1] == case


def mutate(path, out, field, value):
    lines = path.read_text().splitlines()
    row = lines[1].split("\t")
    row[field] = str(value(row[field], row))
    out.write_text(lines[0] + "\n" + "\t".join(row) + "\n")


def main():
    if len(sys.argv) != 4:
        raise SystemExit("usage: run_controls.py PRODUCER VERIFIER NEW_OUTPUT_DIR")
    producer, verifier, output = map(Path, sys.argv[1:])
    producer = producer.resolve(); verifier = verifier.resolve(); output = output.resolve()
    if output.exists():
        raise ValueError("output directory must not exist")
    if not producer.is_file() or not verifier.is_file():
        raise ValueError("native binaries missing")
    head, source_hashes = committed_source()
    output.mkdir(parents=True)
    checks = output / "checks"; checks.mkdir()
    rows = []
    for program, mode in ((producer, "producer_controls"),
                          (verifier, "verifier_controls")):
        call = external_call([str(program), "--controls"], checks / mode, 600)
        rows.append({"id": mode, "complete": call["returncode"] == 0 and not call["timed_out"],
                     "call": call})
    for case in CASES:
        deadline = 180 if "b32" in case else 120
        call = external_call([str(producer), "--case", case], output / case, deadline)
        tsv = output / f"{case}.tsv"
        tsv.write_bytes((output / f"{case}.stdout").read_bytes())
        parsed = call["returncode"] == 0 and valid_tsv(tsv, case)
        verified = False
        if parsed:
            vcall = external_call([str(verifier), "--file", str(tsv)],
                                  checks / f"verify_{case}", 600)
            verified = vcall["returncode"] == 0 and not vcall["timed_out"]
        rows.append({"id": case, "complete": bool(parsed and verified),
                     "producer_call": call, "tsv_sha256": digest(tsv),
                     "verifier_complete": verified})
    source = output / "p8191_b8_pos.tsv"
    mutations = []
    if valid_tsv(source, "p8191_b8_pos"):
        edits = (
            ("target_x", 4, lambda old, row: (int(old) + 1) % int(row[2])),
            ("verdict", 6, lambda old, row: "absent"),
            ("section_b", 26, lambda old, row: (int(old) + 1) % int(row[2])),
            ("quintic_q0", 31, lambda old, row: (int(old) + 1) % int(row[2])),
            ("witness_x", 37, lambda old, row: str((int(old.split(",")[0].split(":")[0]) + 1) % int(row[2])) + ":" + old.split(",")[0].split(":")[1] + "," + ",".join(old.split(",")[1:])),
        )
        for name, field, value in edits:
            bad = output / f"mutation_{name}.tsv"
            mutate(source, bad, field, value)
            call = external_call([str(verifier), "--file", str(bad)],
                                 checks / f"mutation_{name}", 600)
            mutations.append({"name": name, "rejected": call["returncode"] not in (None, 0)
                              and not call["timed_out"], "call": call,
                              "tsv_sha256": digest(bad)})
    result = {
        "schema": "m5-section-control-panel/v1", "source_head": head,
        "source_sha256": source_hashes, "producer_sha256": digest(producer),
        "verifier_sha256": digest(verifier), "platform": platform.platform(),
        "python": sys.version.split()[0], "logical_cpus": os.cpu_count(),
        "cases": rows, "mutations": mutations,
        "status": "verified" if len(rows) == 10 and all(r["complete"] for r in rows)
                  and len(mutations) == 5 and all(m["rejected"] for m in mutations)
                  else "incomplete",
        "note": "Supplied-section and exact toy-truth controls only; no coordinate-input search verdict or O(B) claim.",
    }
    write_json(output / "panel_summary.json", result)
    print(result["status"], len(rows), "calls", len(mutations), "mutations")
    return 0 if result["status"] == "verified" else 1


if __name__ == "__main__":
    raise SystemExit(main())
