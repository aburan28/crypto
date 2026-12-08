import json, numpy as np
d = json.load(open("f1_raw.json")); S = d["summary"]
L = []
w = L.append
w("# F1: additive-hash z-test on the mu_6 orbit labels X = x^3, Y = y^2 (j = 0)\n")
w("Follow-up F1 of the goal-engine search (Q1 section 6, falsifier 1), mirroring `leads/d_engine/P2-approx-homomorphism-test.py`. Every number below is `[pcc:unverified]`. Development check on a shared host, not an admitted run. Script `f1_hash_test.py` (raw `f1_raw.json`, log `f1_output.txt`), tables by `make_results.py`.\n")
w("## Setup\n")
w("| p | b | N = #E(F_p) (prime) | distinct X = distinct Y | direct-addition mismatches vs index arithmetic | CPU s (whole script) |\n|--|--|--|--|--|--|")
for bits, i in S.items():
    w(f"| {i['p']} (2^{bits}+) | {i['b']} | {i['N']} | {i['distinct_X']} (= N/6 = {i['N']/6:.1f}) | {i['addcheck_mismatch']}/3000 | {d['cpu_seconds']:.1f} |")
w("\nCurves y^2 = x^3 + b, p = 1 mod 3. p = 131101 (first candidate above 2^17) has no prime-order twist (b < 200 all composite), so p = 131113 was used. Order by baby-step giant-step on random points in the Hasse interval (unique candidate), then confirmed by full enumeration of the group (N additions return the identity). Pairs (P, Q) = (sG, tG) with s, t uniform in [1, N-1], s + t != 0 mod N, 300,000 drawn per seed (about 300,000 kept). P + Q is read as the point with index (s + t) mod N of the enumerated table; this was checked against the affine addition formula on 3000 random pairs per prime (0 mismatches). The enumeration is the only place the dlog is used (and by the positive control).\n")
w("Seeds: first 64 bits of SHA-256(`fp_ic_p25:F1:<k>:<cell>`), k in {0, 1}, cell `p17` / `p20` for the pair draw, `p<bits>:negctlM:<j>` (j = 0..19) and `p<bits>:negctl` for controls, `p<bits>:curve` for the curve search. The same pairs are used for the true labels and every control within one (p, k) (paired design). Exact values are in `f1_raw.json` under `summary`.\n")
w("## Statistic\n")
w("Same as the earlier test: for a hash h into Z_M, the difference h(P+Q) - h(P) - h(Q) mod M is histogrammed; chi2 against uniform over M cells; z = (chi2 - (M-1)) / sqrt(2(M-1)). Two hash families: `mod` (X mod M, Y mod M) and `top` (floor(M*X/p), floor(M*Y/p), the earlier test's form). Label kinds: `X`, `Y`, and the pair `XY` (difference vector in Z_M^2, M^2 cells). Extra column `cont`: chi2 of independence of h(P+Q) from the pair (h(P), h(Q)) (a general contingency test, any predictor, not only additive; M <= 16), z standardized with dof (M^2-1)(M-1).\n")
w("**XY artifact and its calibration.** Y = X + b (mod p), so the pair (X mod M, Y mod M) is a function of X mod M plus a rare wrap term. The XY difference vector therefore concentrates on a line and the plain chi2-vs-uniform z is huge for any labelling with that relation (true and controls alike). The XY cell is therefore judged by `XYemp`: z of the cell's chi2 against the mean and sd of the same chi2 over 20 matched controls (leave-one-out for the controls themselves).\n")
w("**Controls.** Negative (matched, 20 per (p, k)): the multiset of true X labels is randomly permuted over the N/6 orbit classes (so label marginals and orbit-constancy are exact), Y = X + b. Negative (independent): X and Y labels permuted over orbits independently. Positive: (a) additive hash of the dlog, h = floor(M*idx/N) and h = idx mod M, same statistic; (b) labels linear in the dlog with Y = X + b through the full XY and contingency pipeline. Per-point iid random labels were tried first and rejected: the true labels are constant on orbits, so their quenched variance is larger and the iid control miscalibrates XYemp (a first pass gave a spurious XYemp of 9.3 at p = 1048609).\n")

def fmt(z): return f"{z:.2f}"
rows_by_p = {p: rows for bits, p, rows in d["rows"]}
w("## z-table of the true labels (columns: seed k = 0 | k = 1)\n")
for p, rows in rows_by_p.items():
    w(f"### p = {p}\n")
    w("| label | hash | M | additive z (k0 \\| k1) | contingency z (k0 \\| k1) | XYemp z (k0 \\| k1) |\n|--|--|--|--|--|--|")
    for lab in ("X", "Y", "XY"):
        for fam in ("mod", "top"):
            for M in (2, 4, 16, 64):
                def g(st, k):
                    for r in rows:
                        if r[0] == f"true/k{k}" and r[1] == lab and r[2] == fam and r[3] == M and r[4] == st: return fmt(r[6])
                    return "-"
                if lab == "XY":
                    add = "artifact (see above)"; cont = "-"; emp = f"{g('XYemp',0)} \\| {g('XYemp',1)}"
                else:
                    add = f"{g('add',0)} \\| {g('add',1)}"; cont = f"{g('cont',0)} \\| {g('cont',1)}" if M <= 16 else "-"; emp = "-"
                w(f"| {lab} | {fam} | {M} | {add} | {cont} | {emp} |")
    w("")
w("## Controls\n")
w("Positive control, dlog-based additive hash (z, seed k = 0; k = 1 within 1 of it):\n")
w("| p | h | M = 2 | M = 4 | M = 16 | M = 64 |\n|--|--|--|--|--|--|")
for p, rows in rows_by_p.items():
    for lab, fam, nm in (("dlog", "floor", "floor(M*dlog/N)"), ("dlog", "mod", "dlog mod M"), ("dlog2", "floor", "XY-form, X=Y=floor(M*dlog/N)")):
        zs = [next(r[6] for r in rows if r[0] == "poscontrol/k0" and r[1] == lab and r[2] == fam and r[3] == M) for M in (2, 4, 16, 64)]
        w(f"| {p} | {nm} | " + " | ".join(f"{z:.4g}" for z in zs) + " |")
w("\nM = 2 is blind for the dlog hash by construction (the carry bit is uniform; the earlier test shows the same 0.03). N is prime, so no M divides it and the wrap-around keeps the mod hash from being exactly additive; z is huge for M >= 4 in every row, so the detector sees an additive structure when one exists.\n")
w("Positive control through the full label pipeline (labels linear in dlog, Y = X + b), min over the 2 seeds of the largest-cell z per statistic:\n")
w("| p | additive z (X,Y cells, min over cells of \\|z\\|, M >= 4) | contingency z (min over M >= 4... all M <= 16 cells) | XYemp (min over cells, M >= 4) |\n|--|--|--|--|")
for p, rows in rows_by_p.items():
    a = [abs(r[6]) for r in rows if r[0].startswith("poscontrolXY") and r[4] == "add" and r[1] in "XY" and r[1] != "XY" and r[3] >= 4]
    c = [abs(r[6]) for r in rows if r[0].startswith("poscontrolXY") and r[4] == "cont"]
    e = [abs(r[6]) for r in rows if r[0].startswith("poscontrolXY") and r[4] == "XYemp" and r[3] >= 4]
    w(f"| {p} | {min(a):.4g} | {min(c):.4g} (min over M = 2 too) | {min(e):.4g} |")
w("\nNegative controls (max |z| over the cells of that kind; 2 seeds x 20 matched or 1 independent):\n")
w("| p | control | statistic | cells | max abs z | cells with abs z > 4 |\n|--|--|--|--|--|--|")
for p, rows in rows_by_p.items():
    for tg, nm in (("negctlM", "matched permuted (Y = X + b)"), ("negctlIndep", "independent permuted X, Y")):
        for st in ("add", "cont", "XYemp"):
            t = [r for r in rows if r[0].split("/")[0].rstrip("0123456789") == tg and r[4] == st and not (st == "add" and r[1] == "XY")]
            if t: w(f"| {p} | {nm} | {st} | {len(t)} | {max(abs(r[6]) for r in t):.2f} | {sum(abs(r[6])>4 for r in t)} |")
w("\nThe permuted controls reach |z| about 4 to 5 in a few of the 1,000+ M = 2 and M = 4 cells (quenched label noise on a finite group; the pair draws reuse the same N points), so the |z| <= 4 cut has a small false-positive rate on null labels; the true labels sit well inside it.\n")
t = [r for rows in rows_by_p.values() for r in rows if r[0].startswith("true/") and r[4] in ("add", "cont", "XYemp") and not (r[4] == "add" and r[1] == "XY")]
mx = max(t, key=lambda r: abs(r[6]))
n = len(t)
w("## Decision\n")
over = [r for r in t if abs(r[6]) > 4]
w(f"Cells judged: {n} (X and Y additive, X and Y contingency, XY via XYemp; both primes, both seeds, both hash families, M in {{2, 4, 16, 64}}); largest |z| = {abs(mx[6]):.2f} ({mx[4]}, label {mx[1]}, {mx[2]}, M = {mx[3]}, {mx[0]}). The pair label (X mod M, Y mod M) is determined by X (Y = X + b), so it adds no information beyond the X cells.\n")
if not over:
    w("**no additive structure beyond chance (|z| <= 4 in every cell)**\n")
else:
    w("Cells exceeding 4: " + "; ".join(f"{r[0]} {r[1]} {r[2]} M={r[3]} {r[4]} z={r[6]:.2f}" for r in over) + "\n")
w("## Limits\n")
w("- Labels tested: x^3 and y^2 only, with the two hash families; a non-additive or higher-order dependence (for example on the degree-3 map f_alpha of Q1 section 1) is outside this statistic, though the contingency column covers any dependence of h(P+Q) on (h(P), h(Q)) for M <= 16.\n- Two primes (about 2^17 and 2^20) and two seeds; the test cannot see structure with effect below the sampling noise of 300,000 pairs (cell frequencies about 1/M^2).\n- Multiplier variants c*X mod p of the earlier test were not run.\n- Quenched noise: pair draws reuse N points, so repeated seeds are not fully independent replicates of the label function; controls calibrate this.\n- Everything `[pcc:unverified]`; no replay certificate, no validator report, no gate evidence, no isolab execution (development check on a shared host, about 40 s wall, under the 5 CPU-minute budget).\n")
open("RESULTS.md", "w").write("\n".join(L))
print("\n".join(L[-14:]))
