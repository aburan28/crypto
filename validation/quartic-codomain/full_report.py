#!/usr/bin/env python3
"""Independent analysis of the full-census run of the quartic codomain check (Python only, no Rust code).

Usage: python3 -I full_report.py RESULTS_DIR CENSUS_JSONL COMMITTED600_DIR OUT_DIR

RESULTS_DIR     directory with run_p{p}.jsonl for the ten primes (the primary run) and summary.txt (Rust `analyze`)
CENSUS_JSONL    research/g3_affine_isogeny_points_20261202/data/census_main.jsonl
COMMITTED600    validation/quartic-codomain/results (the 600-kernel run committed on 2026-12-05)
OUT_DIR         receives compact_p{p}.tsv (one compact row per kernel, bound to the raw row by its sha256),
                raw_files.sha256, and full_tables.txt (every number of REPORT_FULL.md section 2 to 4)

What it does, from the raw rows and the census only:
  1. coverage: the rows are exactly the 1973 non-degenerate census kernels, each once, with equal label, val, c, t;
  2. P_J from the census-recorded N1, N2, N3 (Newton identities, own code), P_X from the row's NX, classification;
  3. per prime, per label, per p mod 4 tallies; the gate counts; swap-label and perturbation controls;
  4. exact Clopper-Pearson and Wilson 95% bounds on the label error rate;
  5. replication arm: the 600 kernels of the committed run, compared line by line with this run;
  6. agreement of its tallies with the Rust `analyze` summary.txt (parsed);
  7. localisation of every mismatch, build failure and gate failure by prime and kernel.
Every key read is indexed with [] (a missing key raises KeyError; lesson L-99ee952350b2).
"""
import glob
import hashlib
import json
import math
import os
import sys
from collections import Counter, OrderedDict

res, cenp, comm, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
PRIMES = [53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
LINES = []


def say(s=""):
    LINES.append(s)
    print(s)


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


def binom_cdf(k, n, q):
    if q <= 0:
        return 1.0
    if q >= 1:
        return 1.0 if k >= n else 0.0
    s = 0.0
    for i in range(k + 1):
        s += math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * math.log(q) + (n - i) * math.log1p(-q))
    return min(s, 1.0)


def clopper_pearson(k, n, alpha=0.05):
    """two-sided exact interval, confidence 1 - alpha, by bisection on the binomial cdf"""
    def bis(f, target):  # f decreasing in q on [0, 1]: find q with f(q) = target
        lo, hi = 0.0, 1.0
        for _ in range(200):
            mid = (lo + hi) / 2
            if f(mid) > target:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2
    # lower bound: smallest q with P(X >= k | q) >= alpha/2 ; P(X >= k | q) is increasing in q
    if k == 0:
        lower = 0.0
    else:
        lo, hi = 0.0, 1.0
        for _ in range(200):
            mid = (lo + hi) / 2
            if 1.0 - binom_cdf(k - 1, n, mid) < alpha / 2:
                lo = mid
            else:
                hi = mid
        lower = (lo + hi) / 2
    if k == n:
        upper = 1.0
    else:
        upper = bis(lambda q: binom_cdf(k, n, q), alpha / 2)  # P(X <= k | q) decreasing in q
    return lower, upper


def wilson(k, n, z=1.959963984540054):
    ph = k / n
    d = 1 + z * z / n
    c = (ph + z * z / (2 * n)) / d
    h = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def bound_line(k, n):
    if n == 0:
        return f"{k}/{n} mismatches; no informative kernels, no bound"
    cl, cu = clopper_pearson(k, n)
    wl, wu = wilson(k, n)
    s = f"{k}/{n} mismatches; Clopper-Pearson 95% [{cl:.5f}, {cu:.5f}]; Wilson 95% [{wl:.5f}, {wu:.5f}]"
    if k == 0:
        s += f"; closed form 1-(0.025)^(1/n) = {1 - 0.025 ** (1.0 / n):.5f}; rule of three {3.0 / n:.5f}"
    return s


# ------------------------------------------------------------------ inputs
census = [json.loads(l) for l in open(cenp)]
ckey = {}
for r in census:
    k = (r["p"], r["curve"])
    assert k not in ckey
    ckey[k] = r
cker = {}
for r in census:
    for k in r["kernels"]:
        cker[(r["p"], r["curve"], k["L"])] = dict(label=k["label"], val=k["val"], c=r["c"], t=r["t"])
nondeg = {k for k, v in cker.items() if v["label"] in ("jac", "twist")}
say(f"census: {len(census)} curves, {len(cker)} kernels, {len(nondeg)} non-degenerate, {len(cker) - len(nondeg)} degenerate")

rows = OrderedDict()
raw_lines = {}
shas = []
for p in PRIMES:
    fp = os.path.join(res, f"run_p{p}.jsonl")
    data = open(fp, "rb").read()
    shas.append((hashlib.sha256(data).hexdigest(), f"run_p{p}.jsonl", len(data)))
    for line in data.decode().splitlines():
        r = json.loads(line)
        k = (r["p"], r["curve"], r["L"])
        assert r["p"] == p
        assert k not in rows, f"duplicate row {k}"
        rows[k] = r
        raw_lines[k] = line
open(os.path.join(out, "raw_files.sha256"), "w").write("".join(f"{h}  {n}\n" for h, n, _ in shas))
say("raw files (sha256, bytes): " + "; ".join(f"{n} {h[:12]}.. {b}" for h, n, b in shas))

# ------------------------------------------------------------------ 1. coverage
cov_missing = sorted(nondeg - set(rows))
cov_extra = sorted(set(rows) - nondeg)
bad_ident = []
for k, r in rows.items():
    c = cker[k]
    if not (r["label"] == c["label"] and r["val"] == c["val"] and r["c"] == c["c"] and r["t"] == c["t"]):
        bad_ident.append(k)
say(f"coverage: rows {len(rows)}; census non-degenerate kernels missing from the run {len(cov_missing)}; rows that are not non-degenerate census kernels {len(cov_extra)}; rows whose label, val, c or t differ from the census {len(bad_ident)}")

# ------------------------------------------------------------------ 2-3. recomputation and tallies
GATES = ["NC_equals_census", "nJ_equals_census", "nJ_prime", "J_integral", "J_weil", "c_ok", "aa", "X_integral", "X_weil"]
tal = {}  # (p, label) -> Counter
fails = []  # (kind, key, text)
for k, r in rows.items():
    p, curve, L = k
    label = r["label"]
    c = ckey[(p, curve)]
    PJ = charpoly(p, c["N"])
    t = tal.setdefault((p, label), Counter())
    t["n"] += 1
    if PJ != r["PJ"] or sum(PJ) != c["nJ"]:
        fails.append(("PJ", k, "P_J differs from the census-derived characteristic polynomial"))
    gates_ok = all(r[g] is True for g in GATES) and r["label_recomputed"] == label and r["status"] == "ok"
    t["gates_ok"] += gates_ok
    if not gates_ok:
        bad = [g for g in GATES if r[g] is not True]
        if r["label_recomputed"] != label:
            bad.append("label_recomputed")
        if r["status"] != "ok":
            bad.append("status=" + r["status"])
        fails.append(("gate", k, "gate(s) not satisfied: " + ",".join(bad)))
    if r["status"] != "ok":
        t["build_fail"] += 1
        fails.append(("build", k, "status " + r["status"]))
        continue
    t["build_ok"] += 1
    NX = r["NX"]
    PX = charpoly(p, NX)
    assert PX == r["PX"], f"P_X recomputation differs at {k}"
    assert sum(PX) == r["nJX"]
    tw = twist(PJ)
    inf = PJ != tw
    assert inf == r["informative"], f"informative flag differs at {k}"
    expect = PJ if label == "jac" else tw
    swapped = tw if label == "jac" else PJ
    pas = PX == expect
    assert pas == r["pass"], f"pass flag differs at {k}"
    # identity: label jac predicts #Jac(X)(F_p) = #J ; label twist predicts P_J(-1)
    t["nJX_equals_prediction"] += (sum(PX) == sum(expect))
    if inf:
        t["informative"] += 1
        t["pass"] += pas
        t["swap_pass"] += (PX == swapped)
        if not pas:
            t["mismatch"] += 1
            cls = "both" if (PX == PJ and PX == tw) else "P_J" if PX == PJ else "P_J(-T)" if PX == tw else "neither"
            other = rows.get((p, curve, 1 - L))
            fails.append(("mismatch", k, f"label {label}: P_X = {PX} ; P_J = {PJ} ; P_J(-T) = {tw} ; P_X equals {cls}; replay same N: {r['replay']['same_N']}; "
                          f"other kernel of the curve: {('absent' if other is None else other['label'] + ' pass=' + str(other['pass']))}"))
    else:
        t["uninformative"] += 1
    t["replay_same"] += (r["replay"]["same_N"] is True)
    t["replay_ok"] += (r["replay"]["status"] == "ok")
    pt = r["perturb"]
    t["perturb_hit"] += (pt["hits_PJ"] is True or pt["hits_twist"] is True)
    t["perturb_pass"] += (pt["label_test_passes"] is True)
    if r["replay"]["same_N"] is not True:
        fails.append(("replay", k, f"replay N {r['replay']['NX']} differs from primary {NX}"))

L1 = ["n", "build_ok", "informative", "pass", "mismatch", "uninformative", "gates_ok", "replay_same", "perturb_hit", "swap_pass"]


def agg(sel):
    a = Counter()
    for (p, lab), t in tal.items():
        if sel(p, lab):
            a.update(t)
    return a


say("")
say("## per prime and label stratum (recomputed from the raw rows; informative = P_J != P_J(-T))")
say("| p | p mod 4 | label | n | build ok | informative | pass | mismatch | uninformative | gates ok | replay same N | perturb hits | swap-label passes |")
say("|--:|--:|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|")
for p in PRIMES:
    for lab in ("jac", "twist"):
        t = tal[(p, lab)]
        say(f"| {p} | {p % 4} | {lab} | " + " | ".join(str(t[x]) for x in L1) + " |")
for lab in ("jac", "twist"):
    a = agg(lambda p, l, lab=lab: l == lab)
    say(f"| all | | {lab} | " + " | ".join(str(a[x]) for x in L1) + " |")
a = agg(lambda p, l: True)
say("| all | | both | " + " | ".join(str(a[x]) for x in L1) + " |")
say("")
say("## by prime (both labels)")
say("| p | n | informative | pass | mismatch | uninformative |")
say("|--:|--:|--:|--:|--:|--:|")
for p in PRIMES:
    a = agg(lambda q, l, p=p: q == p)
    say(f"| {p} | {a['n']} | {a['informative']} | {a['pass']} | {a['mismatch']} | {a['uninformative']} |")
say("")
say("## strata")
for title, sel in [
    ("primary primes 53, 59, 61", lambda p, l: p in (53, 59, 61)),
    ("extension primes 67..97", lambda p, l: p not in (53, 59, 61)),
    ("p = 1 mod 4 (53, 61, 73, 89, 97): factor chi_p(-1) = +1, not exercised", lambda p, l: p % 4 == 1),
    ("p = 3 mod 4 (59, 67, 71, 79, 83): factor chi_p(-1) = -1, exercised", lambda p, l: p % 4 == 3),
    ("all ten primes", lambda p, l: True),
]:
    for lab in ("jac", "twist", None):
        a = agg(lambda p, l, lab=lab, sel=sel: sel(p, l) and (lab is None or l == lab))
        say(f"- {title}, label {lab or 'both'}: kernels {a['n']}, informative {a['informative']}, pass {a['pass']}, mismatch {a['mismatch']}, uninformative {a['uninformative']}")
tot = agg(lambda p, l: True)
say("")
say("## bounds on the per-kernel label error rate (mismatches among informative kernels)")
say(f"- all ten primes, both labels: {bound_line(tot['mismatch'], tot['informative'])}")
for lab in ("jac", "twist"):
    a = agg(lambda p, l, lab=lab: l == lab)
    say(f"- label {lab}: {bound_line(a['mismatch'], a['informative'])}")
for title, sel in [("p = 1 mod 4", lambda p, l: p % 4 == 1), ("p = 3 mod 4", lambda p, l: p % 4 == 3), ("primary primes 53, 59, 61", lambda p, l: p in (53, 59, 61))]:
    a = agg(sel)
    say(f"- {title}: {bound_line(a['mismatch'], a['informative'])}")
for p in PRIMES:
    a = agg(lambda q, l, p=p: q == p)
    say(f"- p = {p}: {bound_line(a['mismatch'], a['informative'])}")
say("")
say("## controls recomputed from the raw rows")
say(f"- swapped-label control: informative kernels that pass under the opposite label: {tot['swap_pass']} of {tot['informative']}")
say(f"- perturbed-quartic control: perturbed quartics reproducing P_J or P_J(-T): {tot['perturb_hit']} of {tot['build_ok']}; label test passing on the perturbed quartic: {sum(t['perturb_pass'] for t in tal.values())} of {tot['build_ok']}")
say(f"- replay arm (fresh streams, second sigma, t' = t + 1 or t + 2): same N1, N2, N3 as the primary build on {tot['replay_same']} of {tot['build_ok']}; replay build status ok on {tot['replay_ok']}")
say(f"- gates (status ok, C recount = census N, nJ = census and prime, c = f(t), label recomputed from val, aa, X integral and inside Weil): all satisfied on {tot['gates_ok']} of {tot['n']}")
say(f"- #Jac(X)(F_p) = P_X(1) equals the label's prediction (#J for jac, P_J(-1) for twist) on {tot['nJX_equals_prediction']} of {tot['build_ok']}")
say(f"- distinct curves in the run: {len({(k[0], k[1]) for k in rows})}; distinct (curve) with both kernels non-degenerate: {sum(1 for (p, c) in {(k[0], k[1]) for k in rows} if (p, c, 0) in rows and (p, c, 1) in rows)}")
for key in ("nsign", "nstab"):
    say(f"- {key} over all rows: {dict(Counter(r[key] for r in rows.values()))}")
say(f"- status over all rows: {dict(Counter(r['status'] for r in rows.values()))}")
say(f"- X integral / inside Weil bound: {sum(1 for r in rows.values() if r['X_integral'] is True)} / {sum(1 for r in rows.values() if r['X_weil'] is True)} of {len(rows)}")

# ------------------------------------------------------------------ 5. replication arm
say("")
say("## replication arm: the 600 kernels of the committed run against this run, line by line")
n_comp = n_ident = 0
diffs = []
comm_keys = set()
for fp in sorted(glob.glob(os.path.join(comm, "run_p*.jsonl")), key=lambda f: int(os.path.basename(f)[5:-6])):
    for line in open(fp).read().splitlines():
        r0 = json.loads(line)
        k = (r0["p"], r0["curve"], r0["L"])
        comm_keys.add(k)
        n_comp += 1
        if k not in rows:
            diffs.append((k, "absent from this run"))
            continue
        if raw_lines[k] == line:
            n_ident += 1
        else:
            r1 = rows[k]
            diffs.append((k, "differing keys: " + ",".join(sorted(x for x in set(r0) | set(r1) if r0.get(x, "<absent>") != r1.get(x, "<absent>")))))
say(f"- committed rows compared: {n_comp}; byte-identical lines in this run: {n_ident}; different or absent: {len(diffs)}")
for k, d in diffs[:50]:
    say(f"  - p={k[0]} curve={k[1]} L={k[2]}: {d}")
new_keys = [k for k in rows if k not in comm_keys]
nt = Counter()
for k in new_keys:
    r = rows[k]
    nt["n"] += 1
    if r["status"] == "ok" and r["informative"] is True:
        nt["inf"] += 1
        nt["pass"] += (r["pass"] is True)
say(f"- kernels not in the committed run (new data): {len(new_keys)}; informative {nt['inf']}; pass {nt['pass']}; mismatch {nt['inf'] - nt['pass']}")
say(f"  - bounds on the new kernels alone: {bound_line(nt['inf'] - nt['pass'], nt['inf'])}")

# ------------------------------------------------------------------ 6. agreement with the Rust analyze summary
say("")
say("## agreement with the Rust `analyze` summary.txt")
sp = os.path.join(res, "summary.txt")
if os.path.exists(sp):
    sm = open(sp).read().splitlines()
    ok = bad = 0
    names = ["n", "build_ok", "informative", "pass", "mismatch", "uninformative", "gates_ok", "replay_same", "perturb_hit", "swap_pass"]
    for ln in sm:
        f = ln.split()
        if len(f) == 12 and f[0].isdigit() and f[1] in ("jac", "twist"):
            p, lab = int(f[0]), f[1]
            vals = [int(x) for x in f[2:]]
            mine = [tal[(p, lab)][x] for x in names]
            if vals == mine:
                ok += 1
            else:
                bad += 1
                say(f"  - differs at p={p} {lab}: rust {vals} python {mine}")
    say(f"- per-stratum lines identical: {ok}; different: {bad} (of 20 expected)")
else:
    say("- summary.txt not found")

# ------------------------------------------------------------------ 7. localisation
say("")
say("## failures, mismatches and build failures (verbatim)")
if not fails:
    say("- none")
for kind, k, txt in fails:
    census_v = cker[k]
    say(f"- [{kind}] p={k[0]} curve={k[1]} L={k[2]} (census label {census_v['label']}, val {census_v['val']}, c {census_v['c']}, t {census_v['t']}): {txt}")

# ------------------------------------------------------------------ compact rows
for p in PRIMES:
    body = ["p\tcurve\tL\tlabel\tval\tstatus\tinformative\tpass\tmatch\tN1X\tN2X\tN3X\tnJ\tnJX\treplay_same_N\tperturb_hits\tline_sha256"]
    for k, r in rows.items():
        if k[0] != p:
            continue
        pt = r["perturb"]
        body.append("\t".join(str(x) for x in [k[0], k[1], k[2], r["label"], r["val"], r["status"], int(r["informative"]), int(r["pass"]), r["match"],
                                                r["NX"][0], r["NX"][1], r["NX"][2], r["nJ"], r["nJX"], int(r["replay"]["same_N"]),
                                                int(pt["hits_PJ"] or pt["hits_twist"]), hashlib.sha256(raw_lines[k].encode()).hexdigest()]))
    txt = "\n".join(body) + "\n"
    assert len(txt) < 64 * 1024, f"compact file for p={p} is {len(txt)} bytes"
    open(os.path.join(out, f"compact_p{p}.tsv"), "w").write(txt)
open(os.path.join(out, "full_tables.txt"), "w").write("\n".join(LINES) + "\n")
sys.exit(1 if (fails or cov_missing or cov_extra or bad_ident or diffs) else 0)
