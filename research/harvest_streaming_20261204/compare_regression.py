#!/usr/bin/env python3
"""Kill criterion (b): the streaming join must not change any recovered /
identity-failure outcome vs the in-memory join at b ≤ 31. Compares, field by
field, the legacy calibration rows (original binary, commit 34e12b9abe8)
with the new binary's in-memory and streaming rows for the same seeds.

Exit status 1 on any mismatch.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CALIB = os.path.join(os.path.dirname(HERE), "harvest_calibration_20261204", "harvest_rows.json")
# Every legacy field except wall time, plus the three addition counters.
FIELDS = ["bits", "m", "p", "r", "n", "J", "J_multiplier", "list_a", "list_b", "matches",
          "expected_matches", "relations", "identity_failures", "adds", "harvest_adds",
          "enum_adds", "target_adds", "verify_adds", "recovered", "secret", "failure"]


def key(r):
    return (r["bits"], r["m"], r["secret"])


def main():
    legacy = {key(r): r for r in json.load(open(CALIB))}
    bad = 0
    for name in ("regression_inmem", "regression_stream"):
        rows = json.load(open(os.path.join(HERE, name + ".json")))
        for r in rows:
            l = legacy[key(r)]
            for f in FIELDS:
                if l[f] != r[f]:
                    bad += 1
                    print(f"MISMATCH {name} {key(r)} {f}: legacy={l[f]} new={r[f]}")
        rec = sum(1 for r in rows if r["recovered"])
        idf = sum(r["identity_failures"] for r in rows)
        print(f"{name}: {len(rows)} rows, recovered {rec}/{len(rows)}, identity failures {idf}, "
              f"matches {sum(r['matches'] for r in rows)}, patterns {sum(r['relations'] for r in rows)}")
    print("VERDICT (b):", "PASS — streaming == in-memory == legacy on every field" if bad == 0
          else f"FAIL — {bad} field mismatches")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
