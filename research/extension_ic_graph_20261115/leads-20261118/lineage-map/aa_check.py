#!/usr/bin/env python3
"""aa_check.py — A/A determinism check between two composition runs.

Usage: python3 aa_check.py <results_a.tsv> <results_b.tsv>

Compares the COUNT columns of two runs' results.tsv (columns 1-4, 7-10,
13-16, 20, 21 — the counted bitops and the deltas; wall/cpu columns 5, 6,
11, 12, 17, 18 are indicative and excluded) plus the public_sha256 column
(19) and the row count/order. Exit 0 and "AA: IDENTICAL COUNTS" when every
count matches; exit 1 with the first mismatching row/column otherwise.

The frozen run and the 2026-12-07 mechanism-verification run share inputs,
seeds, arm order and deterministic counted arithmetic, so their count
columns must match exactly (binary hashes differ by build-path embedding,
the lacscale precedent — hashes are NOT compared).
"""
import sys

COUNT_COLS = [0, 1, 2, 3, 4, 7, 8, 9, 10, 13, 14, 15, 16, 19, 20, 21]


def load(path):
    rows = []
    for line in open(path):
        if line.strip():
            rows.append(line.rstrip("\n").split("\t"))
    return rows


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(2)
    a = load(sys.argv[1])
    b = load(sys.argv[2])
    if len(a) != len(b):
        print(f"AA: ROW COUNT differs: {len(a)} vs {len(b)}")
        sys.exit(1)
    for i, (ra, rb) in enumerate(zip(a, b)):
        if len(ra) != 22 or len(rb) != 22:
            print(f"AA: row {i}: column count {len(ra)}/{len(rb)}, expected 22")
            sys.exit(1)
        for c in COUNT_COLS:
            if ra[c] != rb[c]:
                print(f"AA: row {i} (target {ra[0]}), column {c}: {ra[c]} vs {rb[c]}")
                sys.exit(1)
    print(f"AA: IDENTICAL COUNTS on {len(a)} rows, {len(COUNT_COLS)} columns each")


if __name__ == "__main__":
    main()
