#!/usr/bin/env python3
"""Capture paired pkm_tower_pilot runs, including process-high-water RSS."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess


SWITCHES = {
    "borrow": "F4_TOWER_BORROW_COEFFICIENTS",
    "support": "F4_TOWER_SYMBOLIC_SUPPORT_ONLY",
    "stream": "F4_TOWER_STREAM_S_ROWS",
    "compact": "F4_TOWER_COMPACT_RESIDUES",
}
STUDIES = {
    "storage": ("borrow", "support"),
    "residual": ("stream", "compact"),
    "executable": (),
}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--measure", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--matrix-only", action="store_true")
    parser.add_argument("--study", choices=tuple(STUDIES), default="storage")
    parser.add_argument("--rounds", type=int, default=1, help="ABBA rounds per pair")
    parser.add_argument("--split", choices=("historical", "development", "held-out"), required=True)
    parser.add_argument("--cases", nargs="+", help="restrict the selected split to these cases")
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error("--rounds must be positive")
    manifest = Path(__file__).with_name("panel.json").read_bytes()
    panel = json.loads(manifest)
    cases = [case for case in panel["cases"] if case["split"] == args.split]
    if args.cases:
        available = {case["name"] for case in cases}
        if not set(args.cases) <= available:
            parser.error("--cases must belong to the selected split")
        cases = [case for case in cases if case["name"] in args.cases]
    args.out.mkdir(parents=True, exist_ok=False)
    binary = {"baseline": args.baseline.resolve(), "candidate": args.candidate.resolve()}
    measure = args.measure.resolve()
    identity = {
        "study": args.study,
        "rounds": args.rounds,
        "cases": [case["name"] for case in cases],
        "cpu_affinity": sorted(os.sched_getaffinity(0)),
        "measure_sha256": hashlib.sha256(measure.read_bytes()).hexdigest(),
        "manifest_sha256": hashlib.sha256(manifest).hexdigest(),
        "binary_sha256": {name: hashlib.file_digest(path.open("rb"), "sha256").hexdigest()
                          for name, path in binary.items()},
        "host": platform.uname()._asdict(),
        "cpu": [line for line in Path("/proc/cpuinfo").read_text().splitlines()
                if line.startswith("model name")][0],
    }
    (args.out / "identity.json").write_text(json.dumps(identity, indent=2) + "\n")

    for case in cases:
        for mode, count in (("cold", 1), ("repeated", 16)):
            for pair in (*STUDIES[args.study], "combined"):
                arms = ("baseline", pair, pair, "baseline") * args.rounds
                for index, arm in enumerate(arms):
                    prefix = args.out / f'{case["name"]}-{mode}-{pair}-{index}-{arm}'
                    run(panel, case, count, arm, binary, measure, prefix, args.matrix_only,
                        args.study)


def run(panel, case, count, arm, binary, measure, prefix, matrix_only, study="storage"):
    active = STUDIES[study] if arm == "combined" else (arm,)
    switches = {name: "1" if key in active else "0" for key, name in SWITCHES.items()}
    env = dict(os.environ, RAYON_NUM_THREADS=str(panel["workers"]),
               PKM_TOWER_RECOVER_M2="0" if matrix_only else "1", **switches)
    argv = [
        str(binary["baseline" if arm == "baseline" else "candidate"]),
        "--p", case["p"], "--engine", "generic", "--builder", "wide",
        "--kinds", case["kind"], "--m", str(case["m"]), "--controls", "tower",
        "--t-min", str(case["depth"]), "--max-t", str(case["depth"]),
        "--planted", str(count), "--random", str(count),
        "--budget", str(panel["solver_budget_seconds_per_target"]),
        "--max-nnz", str(panel["max_nnz"]), "--verify",
        "--ladder-t", "none", "--ladder-g", "none", "--seed", str(case["seed"]),
        "--trace", "--out", str(prefix.with_suffix(".jsonl").resolve()),
    ]
    if case["curve"] != "random":
        argv.extend(("--curve", case["curve"]))
    usage_path = prefix.with_suffix(".usage")
    with prefix.with_suffix(".stdout").open("wb") as stdout, prefix.with_suffix(".stderr").open("wb") as stderr:
        invocation = subprocess.run(
            [measure, usage_path, *argv], env=env, stdout=stdout, stderr=stderr)
    record = {
        "argv": argv, "arm": arm, "case": case["name"], "targets": count * 2,
        "workers": panel["workers"], "measurement_returncode": invocation.returncode,
        "switches": switches,
    }
    if not usage_path.is_file():
        prefix.with_suffix(".meta.json").write_text(json.dumps(record, indent=2) + "\n")
        return
    elapsed, rss, exit_code = map(int, usage_path.read_text().split())
    record.update(returncode=exit_code, elapsed_ns=elapsed, peak_process_rss_kib=rss)
    output = prefix.with_suffix(".jsonl")
    rows = []
    if output.is_file():
        for line in output.read_text().splitlines():
            try:
                row = json.loads(line)
            except json.JSONDecodeError:
                # The child may have been killed while writing the last row.
                continue
            if "target" in row:
                rows.append(row)
    record["reported_targets"] = len(rows)
    record["solver_timeouts"] = sum(row.get("timed_out", False) and not row.get("oversize", False)
                                    for row in rows)
    record["oversize"] = sum(row.get("oversize", False) for row in rows)
    if not matrix_only:
        recovered = [row.get("relation_recovery") or {} for row in rows]
        if rows and not all("relation_recovery" in row for row in rows):
            record["recovery_available"] = False
        else:
            distinct = set()
            successes = invalid = 0
            for row, result in zip(rows, recovered):
                valid = [tuple(map(tuple, relation)) for relation in result.get("relations", [])
                         if verify_group_equation(row, relation)]
                invalid += len(result.get("relations", [])) - len(valid)
                successes += bool(valid)
                distinct.update(valid)
            record["independent_group_check_failures"] = invalid
            record["distinct_verified_relations"] = len(distinct)
            record["attempts_with_verified_relations"] = successes
            record["verified_relations_per_second"] = len(distinct) * 1e9 / elapsed
    prefix.with_suffix(".meta.json").write_text(json.dumps(record, indent=2) + "\n")


def verify_group_equation(row, relation):
    """Recheck an emitted relation with Python integer arithmetic."""
    p, a, b = int(row["p"]), int(row["curve"]["a"]), int(row["curve"]["b"])
    left, right, target = [tuple(map(int, point)) for point in relation]
    if target[0] != int(row["x_r"]):
        return False
    if any((y * y - x ** 3 - a * x - b) % p for x, y in (left, right, target)):
        return False
    x1, y1 = left
    x2, y2 = right
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return False
        slope = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x = (slope * slope - x1 - x2) % p
    return (x, (slope * (x1 - x) - y1) % p) == target


if __name__ == "__main__":
    main()
