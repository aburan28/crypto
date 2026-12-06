#!/usr/bin/env python3
"""Launch the frozen paired development controls and save process receipts."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import time

ROOT = Path(__file__).resolve().parent


def run_process(args, output, timeout):
    started = time.monotonic()
    receipt = {"args": [str(part) for part in args]}
    with output.open("x") as stdout, output.with_suffix(".stderr").open("x") as stderr:
        try:
            result = subprocess.run(args, stdout=stdout, stderr=stderr, timeout=timeout)
            receipt["exit"] = result.returncode
        except subprocess.TimeoutExpired:
            receipt["timeout_s"] = timeout
    receipt["wall_s"] = time.monotonic() - started
    output.with_suffix(".command.json").write_text(json.dumps(receipt, indent=2) + "\n")
    if receipt.get("exit") != 0:
        raise SystemExit(f"Process did not complete successfully: {output}")


def load_manifest():
    data = (ROOT / "paired-seeds.json").read_bytes()
    expected = (ROOT / "paired-seeds.sha256").read_text().split()[0]
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError("Frozen seed manifest hash mismatch")
    return json.loads(data)


def verify_retune(path):
    with path.open() as handle:
        rows = list(csv.DictReader(handle))
    timing = {"setup_ns", "probe_ns", "rank_ns", "elapsed_ns", "repeat"}
    baseline = next(row for row in rows if row["B"] == "677" and row["replicate"] == "0")
    repeat = next(row for row in rows if row["repeat"] == "true")
    assert all(baseline[k] == repeat[k] for k in baseline.keys() - timing)
    targets = {}
    cells = set()
    for row in rows:
        if row["repeat"] == "true":
            continue
        replicate = int(row["replicate"])
        target = (row["target_x"], row["target_y"])
        assert targets.setdefault(replicate, target) == target
        cell = (replicate, int(row["B"]))
        assert cell not in cells
        cells.add(cell)
    assert cells == {(i, b) for i in range(10) for b in load_manifest()["base_ladder"]}
    return targets


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--x34", type=Path)
    parser.add_argument("--rho", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    manifest = load_manifest()
    if args.x34:
        for mode, phase in [("query", "query"), ("retune", "target")]:
            run_process([args.x34, "paired", mode, *manifest["streams"][phase]],
                        args.output / f"{mode}.csv", 240)
    targets = verify_retune(args.output / "retune.csv")
    if args.rho:
        for replicate, seed in enumerate(manifest["streams"]["rho"]):
            run_process([args.rho, seed, *targets[replicate]],
                        args.output / f"rho-{replicate:02}.jsonl", 60)
        run_process([args.rho, manifest["streams"]["rho"][0], *targets[0]],
                    args.output / "rho-00-repeat.jsonl", 60)


if __name__ == "__main__":
    main()
