#!/usr/bin/env python3
"""Independent recheck of the run files (code independent of the Rust crate: Python + numpy only).

Usage: python3 -I check.py RESULTS_DIR CENSUS_JSONL [--n2-every K]

For every kernel row it recomputes, from raw fields only:
  1. P_J from the census-recorded N1,N2,N3 of C (Newton identities), and compares with the row's PJ;
  2. N1(X) by brute force over F_p and N2(X) by brute force over F_{p^2} (numpy), from the quartic G
     stored in the row, and compares with the row's NX[0], NX[1];
  3. P_X from the row's NX, the classification against the label, and the tallies.
Every key read is indexed with [] (a missing key raises KeyError; lesson L-99ee952350b2).
"""
import glob
import json
import os
import sys

import numpy as np

MONO4 = [(a, b, 4 - a - b) for a in range(5) for b in range(5 - a)]  # ascending lexicographic, as the crate


def charpoly(p, N):
    s1, s2, s3 = p + 1 - N[0], p * p + 1 - N[1], p ** 3 + 1 - N[2]
    e1 = s1
    e2n = s1 * s1 - s2
    e3n = s1 ** 3 - 3 * s1 * s2 + 2 * s3
    assert e2n % 2 == 0 and e3n % 6 == 0, "non-integral charpoly"
    e2, e3 = e2n // 2, e3n // 6
    return [p ** 3, -p * p * e1, p * e2, -e3, e2, -e1, 1]


def twist(P):
    return [c * (-1) ** i for i, c in enumerate(P)]


def n1_quartic(G, p):
    n = 0
    for x in range(p):
        for y in range(p):
            v = 0
            for g, (a, b, c) in zip(G, MONO4):
                if g:
                    v += g * pow(x, a, p) * pow(y, b, p)
            n += (v % p == 0)
    for x in range(p):
        v = sum(g * pow(x, a, p) * pow(1, b, p) for g, (a, b, c) in zip(G, MONO4) if g and c == 0)
        n += (v % p == 0)
    n += (G[MONO4.index((4, 0, 0))] % p == 0)
    return n


def nonresidue(p):
    for n in range(2, p):
        if pow(n, (p - 1) // 2, p) == p - 1:
            return n


def n2_quartic(G, p):
    """Points over F_{p^2} = F_p[w]/(w^2 - nr): affine (x,y) by vectorised evaluation, plus z = 0."""
    nr = nonresidue(p)
    ar = np.arange(p, dtype=np.int64)
    YA = np.repeat(ar, p)  # all y = a + b w
    YB = np.tile(ar, p)

    def mul(a1, b1, a2, b2):
        return (a1 * a2 + nr * b1 * b2) % p, (a1 * b2 + a2 * b1) % p

    # coefficient c_j(x) of y^j in G(x, y, 1), for scalar x = (xa, xb)
    cy = {}
    for g, (a, b, c) in zip(G, MONO4):
        if g:
            cy.setdefault(b, {})[a] = g
    total = 0
    for xa in range(p):
        for xb in range(p):
            xp = [(1, 0)]
            for _ in range(4):
                a, b = xp[-1]
                xp.append(((a * xa + nr * b * xb) % p, (a * xb + b * xa) % p))
            coef = []
            for j in range(5):
                ca = cb = 0
                for i, g in cy.get(j, {}).items():
                    ca += g * xp[i][0]
                    cb += g * xp[i][1]
                coef.append((ca % p, cb % p))
            if all(c == (0, 0) for c in coef):
                total += p * p
                continue
            accA = np.full(p * p, coef[4][0], dtype=np.int64)
            accB = np.full(p * p, coef[4][1], dtype=np.int64)
            for j in (3, 2, 1, 0):
                accA, accB = mul(accA, accB, YA, YB)
                accA = (accA + coef[j][0]) % p
                accB = (accB + coef[j][1]) % p
            total += int(np.count_nonzero((accA == 0) & (accB == 0)))
    # z = 0: G(x, 1, 0) = sum_a G[(a, 4-a, 0)] x^a over x in F_{p^2}; and the point [1:0:0]
    c0 = [G[MONO4.index((a, 4 - a, 0))] for a in range(5)]
    if all(c % p == 0 for c in c0):
        total += p * p
    else:
        XA = np.repeat(ar, p)
        XB = np.tile(ar, p)
        accA = np.full(p * p, c0[4], dtype=np.int64)
        accB = np.zeros(p * p, dtype=np.int64)
        for a in (3, 2, 1, 0):
            accA, accB = mul(accA, accB, XA, XB)
            accA = (accA + c0[a]) % p
        total += int(np.count_nonzero((accA == 0) & (accB == 0)))
    total += (G[MONO4.index((4, 0, 0))] % p == 0)
    return total


def main():
    res, cenp = sys.argv[1], sys.argv[2]
    every = int(sys.argv[sys.argv.index("--n2-every") + 1]) if "--n2-every" in sys.argv else 1
    census = [json.loads(l) for l in open(cenp)]
    key = {(r["p"], r["curve"]): r for r in census}
    files = sorted(glob.glob(os.path.join(res, "run_p*.jsonl")), key=lambda f: int(os.path.basename(f)[5:-6]))
    tally = {}
    bad = []
    n_rows = n_n1 = n_n2 = n_pj = n_n2_checked = 0
    for fp in files:
        for line in open(fp):
            r = json.loads(line)
            p, curve, L, label = r["p"], r["curve"], r["L"], r["label"]
            ident = f"p={p} curve={curve} L={L} label={label}"
            n_rows += 1
            c = key[(p, curve)]
            # 1. P_J from the census record
            PJ = charpoly(p, c["N"])
            if PJ == r["PJ"] and sum(PJ) == c["nJ"] == r["nJ"]:
                n_pj += 1
            else:
                bad.append(ident + ": PJ disagrees with census-derived charpoly")
            cl = [k for k in c["kernels"] if k["L"] == L][0]
            if cl["label"] != label:
                bad.append(ident + ": label differs from census")
            if r["status"] != "ok":
                bad.append(ident + ": status " + r["status"])
                continue
            G = r["G"]
            NX = r["NX"]
            # 2. recount N1, N2
            a = n1_quartic(G, p)
            if a == NX[0]:
                n_n1 += 1
            else:
                bad.append(ident + f": N1 recount {a} != {NX[0]}")
            if n_rows % every == 0:
                b = n2_quartic(G, p)
                n_n2_checked += 1
                if b == NX[1]:
                    n_n2 += 1
                else:
                    bad.append(ident + f": N2 recount {b} != {NX[1]}")
            # 3. classification
            PX = charpoly(p, NX)
            assert PX == r["PX"], ident + ": PX recomputation differs"
            tw = twist(PJ)
            informative = PJ != tw
            expect = PJ if label == "jac" else tw
            swapped = tw if label == "jac" else PJ
            t = tally.setdefault((p, label), dict(n=0, informative=0, pass_=0, swap_pass=0, uninformative=0))
            t["n"] += 1
            if informative:
                t["informative"] += 1
                t["pass_"] += (PX == expect)
                t["swap_pass"] += (PX == swapped)
                if PX != expect:
                    bad.append(ident + f": label test FAILED P_X={PX} P_J={PJ} P_J(-T)={tw}")
            else:
                t["uninformative"] += 1
    print(f"rows {n_rows}; P_J equals census-derived charpoly and nJ on {n_pj}; N1 recount equal on {n_n1}; N2 recount equal on {n_n2}/{n_n2_checked} checked (every {every})")
    print("p label n informative pass swap_pass uninformative")
    tot = {}
    for (p, label), t in sorted(tally.items()):
        print(p, label, t["n"], t["informative"], t["pass_"], t["swap_pass"], t["uninformative"])
        a = tot.setdefault(label, dict(n=0, informative=0, pass_=0, swap_pass=0, uninformative=0))
        for k in a:
            a[k] += t[k]
    for label, t in tot.items():
        print("TOTAL", label, t)
    print("findings:", len(bad))
    for b in bad:
        print("  ", b)
    sys.exit(1 if bad else 0)


main()
