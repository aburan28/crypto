#!/usr/bin/env python3
"""Equivalence gate v2 (AMENDMENT_LOCAL.md section 2), tightened after the 2026-12-03 PR #6705
admission review. Orchestration only: compares rows the Rust tool wrote; measures nothing.

v1 (kept verbatim at runs/diag/gate_v1.py; its original output stays in runs/queue.log) compared a
36-field allow-list with dict.get, so missing fields and omitted fields (p, base_size, ...) passed and
duplicate keys silently overwrote. v2 requires:
  - unique (draw, m, t, arm, planted) keys in both files, and the exact expected roster;
  - identical field sets, except exactly the three fields the follow-up variant adds to every row
    (VARIANT_ONLY: arm_s, limits, variant), which must be present in the replay and absent from the
    reference; any other missing or extra field fails;
  - exact equality, value and JSON type, of every field except wall-clock timings
    (names ending in `_s`), which are the only nondeterministic fields;
  - p == 2013265921 (the frozen P1 prime) on every row;
  - SHA-256 of each input file printed, so a later reader can bind the verdict to the bytes.
"""
import hashlib, json, os, sys
H = os.path.dirname(os.path.abspath(__file__))
P1 = 2013265921
KEY = ("draw", "m", "t", "arm", "planted")
VARIANT_ONLY = {"arm_s", "limits", "variant"}

def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()

def rows(path, keep=lambda r: True):
    out, dup = {}, []
    for line in open(path):
        if not line.strip():
            continue
        r = json.loads(line)
        if not keep(r):
            continue
        k = tuple(r.get(f) for f in KEY)
        if k in out:
            dup.append(k)
        out[k] = r
    return out, dup

def timing(f):
    return f.endswith("_s")

pairs = [
    ("../runs_f1/F2_d0.jsonl", "runs/REPLAY_F2_d0.jsonl", lambda r: True, 7),
    ("../runs/P.jsonl", "runs/REPLAY_P_d0.jsonl",
     lambda r: r["draw"] == 0 and r["m"] == 2 and r["t"] in (2, 3), 10),
]
bad = 0; n = 0
for ref, new, keep, expect in pairs:
    ref, new = os.path.join(H, ref), os.path.join(H, new)
    print(f"GATE input {os.path.relpath(ref, H)} sha256={sha(ref)}")
    print(f"GATE input {os.path.relpath(new, H)} sha256={sha(new)}")
    (a, da), (b, db) = rows(ref, keep), rows(new)
    if da or db:
        print("GATE duplicate keys", da, db); bad += 1
    if set(a) != set(b):
        print("GATE key mismatch", sorted(set(a) ^ set(b), key=str)); bad += 1; continue
    if len(a) != expect:
        print(f"GATE roster: expected {expect} rows, got {len(a)}"); bad += 1
    for k in sorted(a, key=str):
        n += 1
        ra, rb = a[k], b[k]
        if set(rb) - set(ra) != VARIANT_ONLY or set(ra) - set(rb):
            print("GATE field-set mismatch", k, sorted(set(ra) ^ set(rb))); bad += 1; continue
        diff = [f for f in ra if not timing(f)
                and (type(ra[f]) is not type(rb[f]) or ra[f] != rb[f])]
        if ra.get("p", P1) != P1 or rb.get("p", P1) != P1:
            diff.append("p!=P1")
        if diff:
            bad += 1; print("GATE mismatch", k, diff)
print(f"GATE v2 compared {n} rows, {bad} mismatches")
sys.exit(1 if bad or n == 0 else 0)
