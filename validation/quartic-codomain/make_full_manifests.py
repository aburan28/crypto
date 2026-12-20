#!/usr/bin/env python3
"""Frozen full-census manifests for the quartic codomain check (DESIGN_FULL.md section 2).

Usage: python3 -I make_full_manifests.py CENSUS_JSONL OUTDIR

Writes, in the format the crate's `run` command reads (`kernels`: p, label, census_row, curve, L):
  OUTDIR/manifest_p{p}.json   every kernel with census label jac or twist at prime p, in census file order
                              (census row ascending, then L ascending); one file per prime so that each stays
                              under 64 KiB;
  OUTDIR/degenerate.json      the kernels with census label degenerate (val = 0), same order.
Prints the per-(prime, label) counts and the sha256 of every file written. No randomness: the full
population is taken, so no seed enters the selection. Every key is read with [] (lesson L-99ee952350b2).
"""
import hashlib
import json
import os
import sys

census_path, outdir = sys.argv[1], sys.argv[2]
os.makedirs(outdir, exist_ok=True)
rows = [json.loads(l) for l in open(census_path)]
seen = set()
for r in rows:
    k = (r["p"], r["curve"])
    assert k not in seen, f"duplicate census key {k}"
    seen.add(k)
primes = sorted({r["p"] for r in rows})
assert primes == [53, 59, 61, 67, 71, 73, 79, 83, 89, 97], primes
SEED = 20261272


def entry(ri, r, k):
    return '{"p":%d,"label":"%s","census_row":%d,"curve":%d,"L":%d}' % (r["p"], k["label"], ri, r["curve"], k["L"])


def write(path, kernels, note):
    body = '{"seed":%d,"prng":"none (full population; per-kernel streams are fixed by the binary)","note":"%s","n":%d,"kernels":[\n%s\n]}\n' % (
        SEED, note, len(kernels), ",\n".join(kernels))
    open(path, "w").write(body)
    h = hashlib.sha256(body.encode()).hexdigest()
    print(f"{h}  {os.path.basename(path)}  n={len(kernels)}  bytes={len(body)}")
    assert len(body) < 64 * 1024, "file over 64 KiB"
    return h


tot = {"jac": 0, "twist": 0, "degenerate": 0}
deg = []
for p in primes:
    ks = []
    cnt = {"jac": 0, "twist": 0, "degenerate": 0}
    for ri, r in enumerate(rows):
        if r["p"] != p:
            continue
        for k in sorted(r["kernels"], key=lambda k: k["L"]):
            lab = k["label"]
            cnt[lab] += 1
            if lab == "degenerate":
                assert k["val"] == 0
                deg.append(entry(ri, r, k))
            else:
                assert lab in ("jac", "twist") and k["val"] != 0
                ks.append(entry(ri, r, k))
    for lab in cnt:
        tot[lab] += cnt[lab]
    print(f"p={p} jac={cnt['jac']} twist={cnt['twist']} degenerate={cnt['degenerate']}")
    write(os.path.join(outdir, f"manifest_p{p}.json"), ks, f"all non-degenerate census kernels at p={p}, census file order")
write(os.path.join(outdir, "degenerate.json"), deg, "census kernels with label degenerate (val = 0), all primes, census file order")
print("TOTAL", tot, "non-degenerate", tot["jac"] + tot["twist"])
assert tot == {"jac": 977, "twist": 996, "degenerate": 27}, tot
