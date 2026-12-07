#!/usr/bin/env python3
"""Create one frozen negative-control mutation for Protocol 003."""

import json
import sys
from pathlib import Path


def read_rows(path):
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def write_rows(path, rows):
    path.write_text("".join(json.dumps(row, separators=(",", ":")) + "\n" for row in rows))


def main():
    if len(sys.argv) != 7:
        raise SystemExit("usage: mutate.py MODE RAW_A RAW_B SUMMARY OUT_A OUT_B")
    mode = sys.argv[1]
    raw_a, raw_b, summary_path, out_a, out_b = map(Path, sys.argv[2:])
    rows_a, rows_b = read_rows(raw_a), read_rows(raw_b)
    summary = json.loads(summary_path.read_text())
    if mode == "decision":
        summary["decision"] = "INCONCLUSIVE"
    elif mode == "row_count":
        rows_a.pop()
        rows_b.pop()
    else:
        mutations = {
            "field": ("field", "FX"),
            "size": ("n", 12),
            "curve": ("a", 2),
            "seed": ("seed", rows_a[0]["seed"] + 1),
        }
        if mode not in mutations:
            raise SystemExit(f"unknown raw mutation: {mode}")
        key, value = mutations[mode]
        rows_a[0][key] = value
        rows_b[0][key] = value
    write_rows(out_a, rows_a)
    write_rows(out_b, rows_b)
    Path(str(out_a) + ".summary").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
