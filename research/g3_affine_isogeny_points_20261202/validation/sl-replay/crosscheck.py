#!/usr/bin/env python3
"""Independent re-comparison of the Rust replay outputs with the recorded data, in Python, sharing no code with the
Rust crate. Every key is read with [] so a missing key raises (lesson L-99ee952350b2).
Usage: python3 -I crosscheck.py <study_dir> <out_dir>      (study_dir = research/g3_affine_isogeny_points_20261202)
The label is recomputed here from the replay `val` as kappa*chi(f(t))*chi(val), kappa = chi(-1), "jac" if +1."""
import json
import os
import sys

study, out = sys.argv[1], sys.argv[2]
old = os.path.join(study, "..", "g3_affine_twist_20261121")


def chi(x, p):
    x %= p
    if x == 0:
        return 0
    return 1 if pow(x, (p - 1) // 2, p) == 1 else -1


def load(path):
    return [json.loads(l) for l in open(path)]


def compare_census(recs, outlines, tamper=None):
    """returns (n, val_mismatch, label_mismatch, c_mismatch, notfp)"""
    n = vm = lm = cm = nf = 0
    it = iter(outlines)
    for ri, r in enumerate(recs):
        p, f, t = r["p"], r["f"], r["t"]
        c = sum(cf * pow(t, i, p) for i, cf in enumerate(f)) % p
        for k in r["kernels"]:
            o = next(it)
            assert o["row"] == ri and o["L"] == k["L"] and o["p"] == p and o["t"] == t
            val = o["val"]
            if tamper is not None and n == tamper:
                val = (0 if val is None else (val + 1) % p)
            n += 1
            if val is None:
                nf += 1
                vm += 1
                lm += 1
                continue
            vm += (val != k["val"])
            cm += (c != r["c"])
            if val == 0:
                lab = "degenerate"
            else:
                lab = "jac" if chi(-1, p) * chi(c, p) * chi(val, p) == 1 else "twist"
            lm += (lab != k["label"])
    assert next(it, None) is None, "extra output lines"
    return n, vm, lm, cm, nf


def compare_old(recs, outlines):
    n = vm = cm = nf = 0
    it = iter(outlines)
    for ri, r in enumerate(recs):
        p, f = r["p"], r["f"]
        for e in r["evals"]:
            o = next(it)
            assert o["row"] == ri and o["L"] == r["L"] and o["p"] == p and o["t"] == e["t"]
            n += 1
            if o["val"] is None:
                nf += 1
                vm += 1
                continue
            vm += (o["val"] != e["val"])
            c = sum(cf * pow(e["t"], i, p) for i, cf in enumerate(f)) % p
            cm += (c != e["c"])
    assert next(it, None) is None
    return n, vm, cm, nf


main = load(os.path.join(study, "data", "census_main.jsonl"))
aa = load(os.path.join(study, "data", "census_aa.jsonl"))
oldr = load(os.path.join(old, "data", "main.jsonl"))
bad = 0
for run in ["R1", "R1b", "AA1", "AA2", "AA3"]:
    for name, recs in (("P_MAIN", main), ("P_AA", aa)):
        o = load(os.path.join(out, "%s_%s.jsonl" % (run, name)))
        n, vm, lm, cm, nf = compare_census(recs, o)
        print("%-4s %-6s kernels %4d  val mismatches %d  label mismatches %d  c mismatches %d  not in F_p %d" % (run, name, n, vm, lm, cm, nf))
        bad += vm + lm + cm
    o = load(os.path.join(out, "%s_P_OLD.jsonl" % run))
    n, vm, cm, nf = compare_old(oldr, o)
    print("%-4s %-6s evaluations %4d  val mismatches %d  c mismatches %d  not in F_p %d" % (run, "P_OLD", n, vm, cm, nf))
    bad += vm + cm
print("TOTAL mismatches over all runs and panels:", bad)
# self-tests of this checker
o = load(os.path.join(out, "R1_P_MAIN.jsonl"))
n, vm, lm, cm, nf = compare_census(main, o, tamper=1234)
print("self-test: one replay value changed (+1 mod p) at kernel 1234 -> val mismatches %d (must be 1)" % vm)
o = load(os.path.join(out, "NC-S1_CENSUS.jsonl"))
n1, vm1, _, _, _ = compare_census(main, [x for x in o if x["panel"] == "P_MAIN"])
n2, vm2, _, _, _ = compare_census(aa, [x for x in o if x["panel"] == "P_AA"])
print("self-test: NC-S1 output (other stable kernel) against the records -> val mismatches %d of %d (must be large)" % (vm1 + vm2, n1 + n2))
ok = bad == 0
print("crosscheck:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
