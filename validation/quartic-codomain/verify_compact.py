#!/usr/bin/env python3
"""Check that the committed compact per-kernel rows are bound to the (gitignored) raw rows.
Usage: python3 -I verify_compact.py RAW_DIR COMPACT_DIR
For each prime: the i-th compact row's line_sha256 equals sha256 of the i-th raw line, the key columns equal the raw
row's fields, and the sha256 of each raw file equals the entry in raw_files.sha256. Every key read with [] ."""
import hashlib, json, os, sys
raw, comp = sys.argv[1], sys.argv[2]
ok = bad = 0
want = dict(l.split()[::-1] for l in open(os.path.join(comp, "raw_files.sha256")).read().splitlines())
for p in [53, 59, 61, 67, 71, 73, 79, 83, 89, 97]:
    data = open(os.path.join(raw, f"run_p{p}.jsonl"), "rb").read()
    if hashlib.sha256(data).hexdigest() == want[f"run_p{p}.jsonl"]:
        ok += 1
    else:
        bad += 1
        print("raw file hash differs", p)
    lines = data.decode().splitlines()
    rows = [l.split("\t") for l in open(os.path.join(comp, f"compact_p{p}.tsv")).read().splitlines()]
    hdr, rows = rows[0], rows[1:]
    assert hdr[-1] == "line_sha256" and len(rows) == len(lines), (p, len(rows), len(lines))
    for line, row in zip(lines, rows):
        r = json.loads(line)
        good = (hashlib.sha256(line.encode()).hexdigest() == row[-1] and int(row[0]) == r["p"] and int(row[1]) == r["curve"] and int(row[2]) == r["L"]
                and row[3] == r["label"] and int(row[4]) == r["val"] and row[5] == r["status"] and int(row[7]) == int(r["pass"]) and [int(x) for x in row[9:12]] == r["NX"])
        ok += good
        bad += (not good)
print(f"compact rows and raw files bound: {ok} checks passed, {bad} failed")
sys.exit(1 if bad else 0)
