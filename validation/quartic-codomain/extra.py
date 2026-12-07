#!/usr/bin/env python3
"""Extra tallies over results/run_p*.jsonl (written after the run, from the raw rows; Python only).
Usage: python3 -I extra.py RESULTS_DIR
Every key is read with [] (a missing key raises KeyError)."""
import glob, json, os, sys
from collections import Counter

res = sys.argv[1]
rows = []
for fp in sorted(glob.glob(os.path.join(res, "run_p*.jsonl")), key=lambda f: int(os.path.basename(f)[5:-6])):
    rows += [json.loads(l) for l in open(fp)]

def cp_upper(k, n, alpha=0.05):
    """one-sided exact (Clopper-Pearson) upper bound at confidence 1 - alpha/2 for k = 0 events in n trials"""
    assert k == 0
    return 1 - (alpha / 2) ** (1.0 / n)

def twist(P):
    return [c * (-1) ** i for i, c in enumerate(P)]

PRIMARY = (53, 59, 61)
print("rows", len(rows))
print("status:", dict(Counter(r["status"] for r in rows)))
print("row-sign patterns satisfying all Riemann relations (nsign):", dict(Counter(r["nsign"] for r in rows)))
print("Frobenius-stable Aronhold sets (nstab):", dict(Counter(r["nstab"] for r in rows)))
for name in ("NC_equals_census", "nJ_equals_census", "nJ_prime", "J_integral", "J_weil", "c_ok", "aa", "X_integral", "X_weil", "informative", "pass"):
    print(f"gate {name}: true on", sum(1 for r in rows if r[name] is True), "of", len(rows))
print("label_recomputed == label:", sum(1 for r in rows if r["label_recomputed"] == r["label"]), "of", len(rows))
print("match:", dict(Counter((r["label"], r["match"]) for r in rows)))
rp = [r["replay"] for r in rows]
print("replay status:", dict(Counter(x["status"] for x in rp)), "same N1,N2,N3 as primary:", sum(1 for x in rp if x["same_N"] is True), "of", len(rp))
pt = [r["perturb"] for r in rows]
print("perturb: hits P_J", sum(1 for x in pt if x["hits_PJ"]), "hits P_J(-T)", sum(1 for x in pt if x["hits_twist"]),
      "label test passes", sum(1 for x in pt if x["label_test_passes"]), "of", len(pt),
      "| perturbed quartic integral:", sum(1 for x in pt if x["integral"]), "weil-ok:", sum(1 for x in pt if x["weil"]))
# swapped labels (recomputed from the rows)
swap = 0
inf = 0
for r in rows:
    PJ = r["PJ"]; tw = twist(PJ); PX = r["PX"]
    if PJ != tw:
        inf += 1
        swapped = tw if r["label"] == "jac" else PJ
        swap += (PX == swapped)
print("swapped-label control: informative", inf, "kernels pass under the opposite label:", swap)
def block(title, sel):
    sub = [r for r in rows if sel(r)]
    out = [title]
    for lab in ("jac", "twist"):
        s = [r for r in sub if r["label"] == lab]
        i = [r for r in s if r["informative"] is True]
        ok = [r for r in i if r["pass"] is True]
        out.append(f"{lab}: kernels {len(s)} informative {len(i)} pass {len(ok)} mismatch {len(i) - len(ok)}")
    return "\n".join(out)
print(block("primary primes 53, 59, 61", lambda r: r["p"] in PRIMARY))
print(block("extension primes 67..97", lambda r: r["p"] not in PRIMARY))
print(block("all ten primes", lambda r: True))
print(block("p = 1 mod 4 (53, 61, 73, 89, 97): factor chi_p(-1) = +1", lambda r: r["p"] % 4 == 1))
print(block("p = 3 mod 4 (59, 67, 71, 79, 83): factor chi_p(-1) = -1", lambda r: r["p"] % 4 == 3))
mism = [r for r in rows if r["informative"] is True and r["pass"] is not True]
print("mismatching informative kernels:", [(r["p"], r["curve"], r["L"], r["label"], r["match"]) for r in mism])
n_all = sum(1 for r in rows if r["informative"] is True)
n_pri = sum(1 for r in rows if r["informative"] is True and r["p"] in PRIMARY)
if not mism:
    print(f"0 mismatches in {n_all} informative kernels: 95% two-sided exact upper bound on a per-kernel label error rate {cp_upper(0, n_all):.4f} (kernels of one curve are not independent)")
    if n_pri:
        print(f"0 mismatches in {n_pri} informative kernels at the primary primes: upper bound {cp_upper(0, n_pri):.4f}")
def isprime(n):
    if n < 2: return False
    d = 2
    while d * d <= n:
        if n % d == 0: return False
        d += 1
    return True
nj_ok = 0
nj_prime_jac = 0
tw_order_prime = 0
n_jac = n_tw = 0
for r in rows:
    expect = sum(r["PJ"]) if r["label"] == "jac" else sum(twist(r["PJ"]))
    nj_ok += (r["nJX"] == expect)
    if r["label"] == "jac":
        n_jac += 1
        nj_prime_jac += isprime(r["nJX"])
    else:
        n_tw += 1
        tw_order_prime += isprime(r["nJX"])
print("#Jac(X)(F_p) = P_X(1) equals the label's prediction (#J for jac, P_J(-1) for twist) on", nj_ok, "of", len(rows),
      "| jac: prime on", nj_prime_jac, "of", n_jac, "| twist: P_J(-1) prime on", tw_order_prime, "of", n_tw)
print("distinct curves in the sample:", len({(r['p'], r['curve']) for r in rows}))
print("file sizes (bytes):", {os.path.basename(f): os.path.getsize(f) for f in sorted(glob.glob(os.path.join(res, '*')))})
