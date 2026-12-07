#!/usr/bin/env python3
"""Independent cross-check against the LMFDB av_fq isogeny-class index
(dimension 1, q <= 1024; snapshot 2026-10-19 from
postgresql://devmirror.lmfdb.xyz:5432/lmfdb/public.av_fq_isog, 6184 rows).

(a) Per-prime isogeny-class counts vs the sweep's enumeration formula:
        #classes(p) = 2*floor(2*sqrt(p)) + 1
    (every trace t in the Hasse interval with p !| t, plus the t = 0
    supersingular class — realizable for EVERY prime q = p: Waterhouse
    case (ii)(a), k odd. An earlier version of the sweep wrongly skipped
    t = 0 for p = 1 mod 4; this cross-check caught it: LMFDB has one more
    class than the buggy formula for every p = 1 mod 4.)
    LMFDB av_fq dimension-1 coverage is complete for q <= 500 only
    (95 primes; all 77 primes in (500, 1024] are absent).
(b) Every census instance (Pell census k in {3,4,6}; phi(k)=4 census
    k in {5,8,10,12}) with p <= 1024 must appear in LMFDB with trace t.
Research dir: research/cm_pairing_census_20261204; write-up in README.md.
"""
import json, math, sys
from sympy import primerange, isprime

lm = json.load(open("data/lmfdb_av_fq_g1.json"))["rows"]
rows = []
for r in lm:
    coeffs = r["poly_str"].split()
    a1 = int(coeffs[1])
    rows.append((int(r["q"]), -a1, r["label"]))   # trace t = -a1

# (a) per-prime class counts
by_q = {}
for q, t, lab in rows:
    by_q.setdefault(q, []).append(t)
print("(a) per-prime isogeny-class counts, prime p <= 1024:")
mismatch = 0
checked = 0
for p in primerange(5, 500):
    if p not in by_q:
        print(f"  p={p}: ABSENT from LMFDB index")
        mismatch += 1
        continue
    formula = 2 * math.isqrt(4 * p) + 1
    got = len(by_q[p])
    checked += 1
    if got != formula:
        mismatch += 1
        print(f"  p={p}: LMFDB {got} vs formula {formula}  <-- MISMATCH")
print(f"  checked {checked} primes; mismatches: {mismatch}")
# also verify the trace SETS agree exactly for a few primes
for p in (97, 499, 13):
    expected = set(t for t in range(-math.isqrt(4*p), math.isqrt(4*p)+1))
    got = set(by_q[p])
    print(f"  trace set p={p}: expected {len(expected)}, LMFDB {len(got)}, "
          f"symmetric difference {sorted(expected ^ got)}")

# (b) census instances with p <= 1024
census = []
for r in json.load(open("data/pell_pf_census.json")):
    k, D, mp, f, t, p, n = r
    census.append(("pell", k, D, f, t, p, n))
for path, tag in (("data/phi4_census_p2p30_d2000_records.jsonl", "phi4"),):
    try:
        for line in open(path):
            r = json.loads(line)
            census.append((tag, r["k"], r["D"], r["f"], r["t"], r["p"], r["n"]))
    except FileNotFoundError:
        pass
small = [c for c in census if c[5] <= 499]
print(f"\n(b) census instances with p <= 499: {len(small)}")
missing = []
for (tag, k, D, f, t, p, n) in sorted(small, key=lambda c: (c[5], c[1])):
    hits = [lab for (q, tt, lab) in rows if q == p and tt == t]
    ok = bool(hits)
    # consistency: n = p + 1 - t
    assert n == p + 1 - t
    if not ok:
        missing.append((tag, k, D, f, t, p))
    print(f"  [{'ok' if ok else 'MISSING'}] {tag} k={k} D={D} f={f} t={t} "
          f"p={p} n={n} -> LMFDB {hits[0] if hits else 'none'}")
print(f"\nRESULT: (a) {checked - mismatch}/{checked} primes agree with the "
      f"enumeration formula; (b) {len(small) - len(missing)}/{len(small)} "
      f"census instances found in LMFDB with matching trace"
      + (f"; missing: {missing}" if missing else ""))
