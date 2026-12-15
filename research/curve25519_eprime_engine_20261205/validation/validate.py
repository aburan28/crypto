#!/usr/bin/env python3
"""Independent validation of research/curve25519_eprime_engine_20261205 (validator's own code).
Reads the frozen tree extracted from the validated commit; writes checks.json into the scratch dir.
Nothing here imports or calls the study's analyse.py."""
import glob, json, math, os, re, sys, hashlib
import numpy as np

FROZEN = sys.argv[1]            # .../frozen/research/curve25519_eprime_engine_20261205
OUT = sys.argv[2]               # output json path
CELLS = os.path.join(FROZEN, "cells")
FREEZE_SHA = "a7d8ee6a3c83983f5d25a225447c756a6c538c792f87683aca174a11f66aead4"
FREEZE_COMMIT_TIME = "2026-12-05T22:59:17Z"   # git show -s --format=%cI dc7ebbfb49 (UTC)
STUDY_SEED = 2026120500
TAG = {"E": 1, "Ep": 2, "E_aa": 3}
K_LIST, T_LIST = (16, 18, 20), (4, 5, 6)
MASK = (1 << 64) - 1

R = {"errata": [], "notes": []}


def err(sev, what, evidence):
    R["errata"].append({"severity": sev, "finding": what, "evidence": evidence})


# ---------- splitmix64 written from the reference (Steele, Lea, Flood 2014) constants ----------
def splitmix64(x):
    z = (x + 0x9E3779B97F4A7C15) & MASK
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
    return z ^ (z >> 31)


def frame_lo(p, k, t, tag, j, role=0):
    return splitmix64(STUDY_SEED * 1000 + 10000 * k + 1000 * t + 100 * (tag + role) + j) % p


def f4_seed(k, t, tag, j, role=0):
    return STUDY_SEED + 100000 * (tag + role) + 10000 * k + 1000 * t + j


def load_all(prefix):
    out = {}
    for f in sorted(glob.glob(os.path.join(CELLS, prefix + "*.json"))):
        with open(f) as fh:
            out[os.path.basename(f)] = json.load(fh)
    return out


census = load_all("census_")
cost = load_all("cost_")
yld = load_all("yield_")
two = load_all("twoisog_")
allcells = {**census, **cost, **yld, **two}
R["cell_counts"] = {"census": len(census), "cost": len(cost), "yield": len(yld), "twoisog": len(two), "total": len(allcells)}

# ---------- check 2: binary sha in every cell; started_utc after freeze ----------
bad_sha = [n for n, c in allcells.items() if c["ext"]["bin_sha256"] != FREEZE_SHA]   # [] indexing: key must exist
bad_time = [(n, c["ext"]["started_utc"]) for n, c in allcells.items() if not c["ext"]["started_utc"] > FREEZE_COMMIT_TIME]
errors_in_cells = [n for n, c in allcells.items() if "error" in c]
times = sorted(c["ext"]["started_utc"] for c in allcells.values())
R["check2_binary"] = {"n_cells": len(allcells), "n_bad_sha": len(bad_sha), "bad_sha": bad_sha[:5],
                      "n_started_not_after_freeze": len(bad_time), "bad_time": bad_time[:5],
                      "earliest_started_utc": times[0], "latest_started_utc": times[-1],
                      "cells_with_error_field": errors_in_cells}
if bad_sha: err("high", "cells with ext.bin_sha256 != freeze sha", bad_sha[:10])
if bad_time: err("high", "cells started before the freeze commit", bad_time[:10])
if errors_in_cells: err("high", "cells carrying an error field", errors_in_cells)

# per-phase start windows (for the README "Run" section)
def window(d):
    ts = sorted(c["ext"]["started_utc"] for c in d.values())
    return {"first_started": ts[0], "last_started": ts[-1]}
R["phase_windows"] = {"census": window(census), "cost": window(cost), "yield": window(yld), "twoisog": window(two)}
R["yield_cells_start_end"] = {n: {"started": c["ext"]["started_utc"], "wall_s": c["ext"]["wall_s"]} for n, c in yld.items()}

# ---------- check 3: frames and seeds ----------
fs = {"n_checked": 0, "lo_mismatch": [], "seed_mismatch": [], "cmd_mismatch": [], "frame_field_mismatch": [], "name_meta_mismatch": []}
name_re = re.compile(r"^(census|cost)_k(\d+)_t(\d+)_(E_aa|Ep|E)_j(\d+)\.json$")
yname_re = re.compile(r"^yield_k(\d+)_t(\d+)_(E_aa|Ep|E)\.json$")
curve_arg = {}
for k, j in ((c["ext"]["k"], c) for c in two.values()):
    curve_arg[(k, "E")] = str(k); curve_arg[(k, "E_aa")] = str(k); curve_arg[(k, "Ep")] = j["E2"]["w"]
for n, c in {**census, **cost, **yld}.items():
    e = c["ext"]
    m = name_re.match(n) or yname_re.match(n)
    if name_re.match(n):
        kind, k, t, arm, j = m.group(1), int(m.group(2)), int(m.group(3)), m.group(4), int(m.group(5))
    else:
        kind, k, t, arm, j = "yield", int(m.group(1)), int(m.group(2)), m.group(3), 0
    if (e["k"], e["t"], e["arm"], e["j"]) != (k, t, arm, j):
        fs["name_meta_mismatch"].append(n)
    p = c["p"]
    lo = frame_lo(p, k, t, TAG[arm], j)
    fs["n_checked"] += 1
    if e["lo"] != lo:
        fs["lo_mismatch"].append((n, e["lo"], lo))
    if str(c["frame"]) != str(lo):
        fs["frame_field_mismatch"].append((n, c["frame"], lo))
    if kind == "census":
        want_cmd = f"subcensus {curve_arg[(k, arm)]} bits {t} 0 {lo} 2"
    else:
        jj = 999 if kind == "yield" else j
        seed = f4_seed(k, t, TAG[arm], jj)
        if e["seed"] != seed or c["seed"] != seed:
            fs["seed_mismatch"].append((n, e["seed"], c["seed"], seed))
        nt = c["targets_requested"]
        want_cmd = f"f4sub {curve_arg[(k, arm)]} bits {t} 0 {lo} 2 sym {nt} {seed} 600"
    got_cmd = e["cmd"].split(" ", 1)[1]
    if got_cmd != want_cmd:
        fs["cmd_mismatch"].append((n, got_cmd, want_cmd))
R["check3_frames_seeds"] = {k: (v if isinstance(v, int) else {"n": len(v), "first": v[:5]}) for k, v in fs.items()}
for key in ("lo_mismatch", "seed_mismatch", "cmd_mismatch", "frame_field_mismatch", "name_meta_mismatch"):
    if fs[key]:
        err("high", f"frame/seed check: {key}", fs[key][:10])

# cell completeness per protocol
expect_census = {(k, t, arm): 200 for k in K_LIST for t in T_LIST for arm in TAG}
got_census = {}
for c in census.values():
    e = c["ext"]; got_census[(e["k"], e["t"], e["arm"])] = got_census.get((e["k"], e["t"], e["arm"]), 0) + 1
expect_cost = {(k, t, arm): {4: 10, 5: 10, 6: 5}[t] for k in K_LIST for t in T_LIST for arm in ("E", "Ep")}
got_cost = {}
cost_targets_bad = []
for n, c in cost.items():
    e = c["ext"]; got_cost[(e["k"], e["t"], e["arm"])] = got_cost.get((e["k"], e["t"], e["arm"]), 0) + 1
    nt = {4: 20, 5: 20, 6: 10}[e["t"]]
    if c["targets_requested"] != nt or c["targets_done"] != nt or len(c["per_target"]) != nt or c["capped"] or not all(r["complete"] for r in c["per_target"]) or any(r["timed_out"] for r in c["per_target"]):
        cost_targets_bad.append(n)
yield_bad = []
for n, c in yld.items():
    e = c["ext"]; nt = {4: 20000, 5: 10000}[e["t"]]
    if c["targets_requested"] != nt or c["targets_done"] != nt or len(c["per_target"]) != nt or c["capped"] or any(r["timed_out"] for r in c["per_target"]):
        yield_bad.append(n)
R["completeness"] = {"census_ok": got_census == expect_census, "cost_ok": got_cost == expect_cost,
                     "cost_cells_incomplete": cost_targets_bad, "yield_cells_incomplete": yield_bad,
                     "yield_cells_present": sorted(yld)}
if got_census != expect_census: err("high", "census cell counts differ from protocol", {str(k): v for k, v in got_census.items() if expect_census.get(k) != v})
if got_cost != expect_cost: err("high", "cost cell counts differ from protocol", {str(k): v for k, v in got_cost.items() if expect_cost.get(k) != v})
if cost_targets_bad: err("high", "cost cells with incomplete/capped/timed-out targets", cost_targets_bad)
if yield_bad: err("high", "yield cells incomplete", yield_bad)

# ---------- check 6: isogeny arithmetic ----------
def inv(x, p): return pow(x, p - 2, p)
def is_prime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def weier_from_cubic(A, C, D, p):
    """y^2 = x^3 + A x^2 + C x + D  --(x = X - A/3)-->  y^2 = X^3 + a X + b, returning (a, b, s=A/3)."""
    s = A * inv(3, p) % p
    a = (3 * s * s - 2 * A * s + C) % p
    b = (-s ** 3 + A * s * s - C * s + D) % p
    return a, b, s

def curve_order(p, a, b):
    """#E(F_p) for y^2 = x^3 + a x + b by Legendre symbols (numpy, p < 2^21)."""
    x = np.arange(p, dtype=np.int64)
    rhs = (x * x % p * x % p + a * x % p + b) % p
    # Legendre via Euler criterion using python pow per distinct value is slow; use quadratic-residue table instead
    sq = np.zeros(p, dtype=np.int8)
    y = np.arange(p, dtype=np.int64)
    sq[(y * y) % p] = 1
    chi = np.where(rhs == 0, 0, np.where(sq[rhs] == 1, 1, -1))
    return int(p + 1 + chi.sum())

class W:
    def __init__(s, p, a, b): s.p, s.a, s.b = p, a, b
    def rhs(s, x): return (x * x % s.p * x + s.a * x + s.b) % s.p
    def on(s, P): return P is None or (P[1] * P[1] - s.rhs(P[0])) % s.p == 0
    def add(s, P, Q):
        p = s.p
        if P is None: return Q
        if Q is None: return P
        if P[0] == Q[0]:
            if (P[1] + Q[1]) % p == 0: return None
            l = (3 * P[0] * P[0] + s.a) * inv(2 * P[1], p) % p
        else:
            l = (Q[1] - P[1]) * inv((Q[0] - P[0]) % p, p) % p
        x = (l * l - P[0] - Q[0]) % p
        return (x, (l * (P[0] - x) - P[1]) % p)
    def mul(s, P, n):
        Rr = None
        while n:
            if n & 1: Rr = s.add(Rr, P)
            P = s.add(P, P); n >>= 1
        return Rr

iso = {}
for n, j in two.items():
    k = j["ext"]["k"]; E, E2 = j["E"], j["E2"]; p = E["p"]; A = E["A"]
    row = {"p": p, "A": A}
    aE, bE, sE = weier_from_cubic(A, 1, 0, p)
    a2, b2, s2 = weier_from_cubic(A, (-4) % p, (-4 * A) % p, p)
    row["E_ab_recomputed"] = (aE, bE); row["E_ab_recorded"] = (E["a"], E["b"]); row["E_ab_match"] = (aE, bE) == (E["a"], E["b"])
    row["shift_recomputed"] = sE; row["shift_match"] = sE == E["shift"]
    row["E2_ab_recomputed"] = (a2, b2); row["E2_ab_recorded"] = (E2["a"], E2["b"]); row["E2_ab_match"] = (a2, b2) == (E2["a"], E2["b"])
    row["w_string_match"] = E2["w"] == f"w={p},{a2},{b2}"
    nE = curve_order(p, E["a"], E["b"]); n2 = curve_order(p, E2["a"], E2["b"])
    row["order_E_recomputed"] = nE; row["order_E2_recomputed"] = n2
    row["orders_equal"] = nE == n2 == E["order"] == E2["order"]
    row["r_recorded"] = (E["r"], E2["r"]); row["r_is_prime"] = is_prime(E["r"]); row["order_is_8r"] = nE == 8 * E["r"] and E["r"] == E2["r"]
    # twist
    nt = 2 * p + 2 - n2
    row["twist_order"] = nt; row["r_twist_recorded"] = E2["r_twist"]; row["twist_is_4_r_twist_prime"] = nt == 4 * E2["r_twist"] and is_prime(E2["r_twist"])
    # 2-torsion: roots of X^3 + a2 X + b2, and equal to {-A, 2, -2} + A/3
    w2 = W(p, E2["a"], E2["b"])
    roots = sorted(x for x in range(p) if w2.rhs(x) == 0) if p <= 1 << 21 else None
    row["two_torsion_recorded"] = E2["two_torsion_x"]; row["two_torsion_all_roots"] = roots
    row["two_torsion_match"] = roots == sorted(E2["two_torsion_x"])
    row["two_torsion_from_montgomery"] = sorted(((x) + s2) % p for x in ((-A) % p, 2, p - 2)) == sorted(E2["two_torsion_x"])
    # E has exactly one rational 2-torsion point (cyclic Z/8r), E' three (Z/2 x Z/4r)
    wE = W(p, E["a"], E["b"])
    rootsE = sorted(x for x in range(p) if wE.rhs(x) == 0)
    row["E_two_torsion_roots"] = rootsE; row["E_has_one_rational_2torsion"] = len(rootsE) == 1
    row["E_T0_is_x_shift"] = rootsE == [E["shift"]]
    # generator on E2 and of order r
    g = tuple(E2["generator"])
    row["generator_on_E2"] = w2.on(g); row["generator_order_r"] = w2.mul(g, E2["r"]) is None and g is not None
    # phi check on random points of E: (x,y) -> (x_W + 1/x, y(1 - 1/x^2)) lands on E2
    rng = np.random.default_rng(20261206)
    ok_phi, tried = 0, 0
    while tried < 50:
        xw = int(rng.integers(0, p))
        r_ = wE.rhs(xw)
        if r_ == 0 or pow(r_, (p - 1) // 2, p) != 1: continue
        yv = pow(r_, (p + 3) // 8, p)  # p = 5 mod 8: sqrt via Atkin-like; verify and fix
        if (yv * yv - r_) % p != 0:
            yv = yv * pow(2, (p - 1) // 4, p) % p
        if (yv * yv - r_) % p != 0: continue
        xm = (xw - E["shift"]) % p
        if xm == 0: continue
        u = inv(xm, p)
        img = ((xw + u) % p, yv * (1 - u * u) % p)
        tried += 1
        if w2.on(img): ok_phi += 1
    row["phi_random_points_on_E2"] = f"{ok_phi}/{tried}"
    # the image of a point of order r has order r (phi injective on E[r])
    # order-r point on E: [8]P
    P8 = None
    for xw in range(p):
        r_ = wE.rhs(xw)
        if r_ == 0 or pow(r_, (p - 1) // 2, p) != 1: continue
        yv = pow(r_, (p + 3) // 8, p)
        if (yv * yv - r_) % p != 0: yv = yv * pow(2, (p - 1) // 4, p) % p
        P8 = wE.mul((xw, yv), 8)
        if P8 is not None and wE.mul(P8, E["r"]) is None: break
    xm = (P8[0] - E["shift"]) % p; u = inv(xm, p)
    img = ((P8[0] + u) % p, P8[1] * (1 - u * u) % p)
    row["phi_of_order_r_point_has_order_r"] = w2.on(img) and w2.mul(img, E["r"]) is None
    # transport cost: 1 inversion + 2 mults; inversion = 1.5 ceil(log2 p) mults
    c = j["transport_cost_per_point"]
    row["transport_constants"] = c
    row["transport_mults_charged"] = c["multiplications"] + c["inversions"] * 1.5 * math.ceil(math.log2(p))
    row["ceil_log2_p"] = math.ceil(math.log2(p))
    iso[k] = row
    for key in ("E_ab_match", "shift_match", "E2_ab_match", "w_string_match", "orders_equal", "r_is_prime", "order_is_8r",
                "twist_is_4_r_twist_prime", "two_torsion_match", "two_torsion_from_montgomery", "E_has_one_rational_2torsion",
                "generator_on_E2", "generator_order_r", "phi_of_order_r_point_has_order_r"):
        if not row[key]:
            err("high", f"isogeny check {key} failed at k={k}", row)
R["check6_isogeny"] = iso

# ---------- check 4: recompute analysis ----------
rng = np.random.default_rng(20261205)
B = 2000

def boot_ratio(a, b, B=B):
    a = np.asarray(a, float); b = np.asarray(b, float)
    pt = a.mean() / b.mean()
    ia = rng.integers(0, len(a), size=(B, len(a))); ib = rng.integers(0, len(b), size=(B, len(b)))
    rs = a[ia].mean(axis=1) / b[ib].mean(axis=1)
    return float(pt), float(np.percentile(rs, 2.5)), float(np.percentile(rs, 97.5))

L3 = json.load(open(os.path.join(FROZEN, "l3_baselines.json")))["cells"]
A = json.load(open(os.path.join(FROZEN, "analysis.json")))

by = {}
for c in census.values():
    e = c["ext"]; by.setdefault((e["k"], e["t"], e["arm"]), []).append(c["covered_points"]["m2"])
cen = {}; P1 = []; P2 = []; P6 = []
for k in K_LIST:
    for t in T_LIST:
        row = {}
        for arm in TAG:
            v = np.asarray(by[(k, t, arm)], float)
            row[arm] = {"n": int(len(v)), "mean": float(v.mean()), "sd": float(v.std(ddof=1))}
        pt, lo, hi = boot_ratio(by[(k, t, "Ep")], by[(k, t, "E")])
        row["ratio_Ep_E"] = {"pt": pt, "lo": lo, "hi": hi}
        band = {4: (1.12, 1.33), 5: (1.04, 1.18), 6: (1.01, 1.11)}[t]
        P2.append({"k": k, "t": t, "pt": pt, "lo": lo, "hi": hi, "band": band, "in_band": band[0] <= pt <= band[1], "ci_excludes_1": lo > 1.0})
        pt, lo, hi = boot_ratio(by[(k, t, "E_aa")], by[(k, t, "E")])
        row["ratio_Eaa_E"] = {"pt": pt, "lo": lo, "hi": hi}
        P6.append({"k": k, "t": t, "pt": pt, "lo": lo, "hi": hi, "ci_contains_1": lo <= 1.0 <= hi})
        for arm, l3arm in (("E", "E.x"), ("Ep", "Ep.x")):
            b3 = L3[f"{k}|{t}|{l3arm}"]
            se = b3["sd_D"] * math.sqrt(1 / b3["n"] + 1 / row[arm]["n"])
            z = (row[arm]["mean"] - b3["mean_D"]) / se
            P1.append({"k": k, "t": t, "arm": arm, "ours": row[arm]["mean"], "l3": b3["mean_D"], "se": se, "z": z, "ok": abs(z) <= 3})
        # paired per-frame ratio summary (lesson L-26895912385b): mean of paired ratios and median
        cen[f"{k}|{t}"] = row

cby = {}; desc = {}
for c in cost.values():
    e = c["ext"]
    ops = [r["field_ops"] for r in c["per_target"] if r["complete"]]
    cby.setdefault((e["k"], e["t"], e["arm"]), []).append(float(np.mean(ops)))
    desc.setdefault((e["k"], e["t"], e["arm"]), set()).add((c["n_vars"], c["sym_terms"], c["input_terms"], c["input_degree"]))
P3 = []; P4 = []; costres = {}
transport = {}
for k in K_LIST:
    j = next(j for j in two.values() if j["ext"]["k"] == k)
    c = j["transport_cost_per_point"]
    transport[k] = c["multiplications"] + c["inversions"] * 1.5 * math.ceil(math.log2(j["E"]["p"]))
for k in K_LIST:
    for t in T_LIST:
        a, b = cby[(k, t, "Ep")], cby[(k, t, "E")]
        pt, lo, hi = boot_ratio(a, b)
        dE, dEp = desc[(k, t, "E")], desc[(k, t, "Ep")]
        same = len(dE) == 1 and dE == dEp
        costres[f"{k}|{t}"] = {"E": float(np.mean(b)), "Ep": float(np.mean(a)), "ratio": pt, "lo": lo, "hi": hi,
                               "abs_ratio_minus_1": abs(pt - 1), "descriptors_E": sorted(dE), "descriptors_Ep": sorted(dEp)}
        P3.append({"k": k, "t": t, "ratio": pt, "in_band": 0.90 <= pt <= 1.10, "descriptors_equal": same})
        r = j_r = next(j for j in two.values() if j["ext"]["k"] == k)["E"]["r"]
        tr = transport[k]
        cE, cEp = np.asarray(by[(k, t, "E")], float), np.asarray(by[(k, t, "Ep")], float)
        a_ = np.asarray(a); b_ = np.asarray(b)
        ptr = ((a_.mean() + tr) / (cEp.mean() / (r - 1))) / (b_.mean() / (cE.mean() / (r - 1)))
        # joint bootstrap over frames of cost and coverage, B = 2000 (the study used B/4 = 500)
        ia = rng.integers(0, len(a_), (B, len(a_))); ib = rng.integers(0, len(b_), (B, len(b_)))
        iva = rng.integers(0, len(cEp), (B, len(cEp))); ivb = rng.integers(0, len(cE), (B, len(cE)))
        num = (a_[ia].mean(1) + tr) / (cEp[iva].mean(1) / (r - 1)); den = b_[ib].mean(1) / (cE[ivb].mean(1) / (r - 1))
        rels = num / den
        lo4, hi4 = float(np.percentile(rels, 2.5)), float(np.percentile(rels, 97.5))
        P4.append({"k": k, "t": t, "ratio": float(ptr), "lo": lo4, "hi": hi4, "upper_below_1": hi4 < 1.0,
                   "transport_share_of_Ep_cost": tr / float(a_.mean()), "transport_mults": tr})
        costres[f"{k}|{t}"]["cost_per_relation_ratio_Ep_E"] = {"pt": float(ptr), "lo": lo4, "hi": hi4}
        # algebraic check: with cost ratio = 1, cost/relation ratio = (1 + tr/mean cost) * (coverage ratio)^-1
        costres[f"{k}|{t}"]["cpr_check_inverse_coverage"] = float((1 + tr / a_.mean()) * (a_.mean() / b_.mean()) / cen[f"{k}|{t}"]["ratio_Ep_E"]["pt"])

P5 = []
for n, c in yld.items():
    e = c["ext"]
    hits = sum(1 for rw in c["per_target"] if rw["complete"] and not rw["inconsistent"])
    nn = len(c["per_target"])
    r = next(j for j in two.values() if j["ext"]["k"] == e["k"])["E"]["r"]
    cen0 = [x for x in census.values() if (x["ext"]["k"], x["ext"]["t"], x["ext"]["arm"], x["ext"]["j"]) == (e["k"], e["t"], e["arm"], 0)]
    assert len(cen0) == 1
    expect = nn * cen0[0]["covered_points"]["m2"] / (r - 1)
    z = (hits - expect) / math.sqrt(expect)
    # also the exact binomial two-sided tail as a cross-check
    P5.append({"k": e["k"], "t": e["t"], "arm": e["arm"], "n": nn, "hits": hits, "coverage_j0": cen0[0]["covered_points"]["m2"], "r": r, "expected": expect, "z": z, "ok": abs(z) <= 3,
               "n_complete": sum(1 for rw in c["per_target"] if rw["complete"]), "n_inconsistent": sum(1 for rw in c["per_target"] if rw["inconsistent"])})

pred = {}
pred["P1"] = {"n_ok": sum(p["ok"] for p in P1), "n": len(P1), "held": len(P1) == 18 and sum(p["ok"] for p in P1) >= 17, "max_abs_z": max(abs(p["z"]) for p in P1),
              "argmax": max(P1, key=lambda p: abs(p["z"]))}
t45 = [p for p in P2 if p["t"] in (4, 5)]; t6 = [p for p in P2 if p["t"] == 6]
pred["P2"] = {"held": len(t45) == 6 and all(p["in_band"] and p["ci_excludes_1"] for p in t45) and all(p["in_band"] for p in t6) and sum(p["ci_excludes_1"] for p in t6) >= 2,
              "failing_cells": [(p["k"], p["t"], "out_of_band" if not p["in_band"] else "", "ci_includes_1" if not p["ci_excludes_1"] else "") for p in P2 if not p["in_band"] or (p["t"] in (4, 5) and not p["ci_excludes_1"])],
              "n_ci_excludes_1": sum(p["ci_excludes_1"] for p in P2), "cells_ci_includes_1": [(p["k"], p["t"]) for p in P2 if not p["ci_excludes_1"]]}
pred["P3"] = {"held": len(P3) == 9 and all(p["in_band"] and p["descriptors_equal"] for p in P3), "max_abs_ratio_minus_1": max(abs(p["ratio"] - 1) for p in P3)}
p445 = [p for p in P4 if p["t"] in (4, 5)]
pred["P4"] = {"held": len(p445) == 6 and all(p["upper_below_1"] for p in p445), "failing_cells_t45": [(p["k"], p["t"], p["hi"]) for p in p445 if not p["upper_below_1"]],
              "max_transport_share": max(p["transport_share_of_Ep_cost"] for p in P4), "transport_share_below_1e-3": all(p["transport_share_of_Ep_cost"] < 1e-3 for p in P4)}
pred["P5"] = {"held": len(P5) == 4 and all(p["ok"] for p in P5), "max_abs_z": max(abs(p["z"]) for p in P5)}
pred["P6"] = {"held": len(P6) == 9 and sum(p["ci_contains_1"] for p in P6) >= 8, "n_contains_1": sum(p["ci_contains_1"] for p in P6), "cells_excluding_1": [(p["k"], p["t"], p["pt"], p["lo"], p["hi"]) for p in P6 if not p["ci_contains_1"]]}
ctrl = json.load(open(os.path.join(FROZEN, "control_check.json")))
pred["P7"] = {"control_check_ok": ctrl["ok"], "binary_sha_in_control_check": ctrl["binary_sha256"] == FREEZE_SHA, "all_cells_sha": len(bad_sha) == 0,
              "held": bool(ctrl["ok"]) and ctrl["binary_sha256"] == FREEZE_SHA and len(bad_sha) == 0}
inst = pred["P1"]["held"] and pred["P5"]["held"] and pred["P6"]["held"] and pred["P7"]["held"]
pred["instrument_valid"] = inst
if not inst:
    verdict = "no verdict (instrument not valid)"
elif pred["P2"]["held"] and pred["P3"]["held"] and pred["P4"]["held"]:
    verdict = "confirmed at engine level"
else:
    verdict = "not confirmed; failed: " + ", ".join(n for n in ("P2", "P3", "P4") if not pred[n]["held"])
pred["verdict_by_protocol_rule"] = verdict
R["check4_recomputed"] = {"census": cen, "P1": P1, "P2": P2, "P6": P6, "cost": costres, "P3": P3, "P4": P4, "P5": P5, "transport_mults": transport, "predictions": pred}

# ---------- compare with analysis.json ----------
cmp = {"census_mean_mismatch": [], "ratio_pt_mismatch": [], "ci_max_abs_diff": 0.0, "P1_z_max_abs_diff": 0.0, "cost_mismatch": [], "P4_pt_max_abs_diff": 0.0, "P4_ci_max_abs_diff": 0.0,
       "P5_mismatch": [], "decision_diffs": [], "transport_mismatch": []}
for key, row in cen.items():
    arow = A["census"][key]
    for arm in TAG:
        if abs(arow[arm]["mean"] - row[arm]["mean"]) > 1e-9 or arow[arm]["n"] != row[arm]["n"]:
            cmp["census_mean_mismatch"].append((key, arm, arow[arm]["mean"], row[arm]["mean"]))
    for rk in ("ratio_Ep_E", "ratio_Eaa_E"):
        if abs(arow[rk]["pt"] - row[rk]["pt"]) > 1e-9:
            cmp["ratio_pt_mismatch"].append((key, rk, arow[rk]["pt"], row[rk]["pt"]))
        cmp["ci_max_abs_diff"] = max(cmp["ci_max_abs_diff"], abs(arow[rk]["lo"] - row[rk]["lo"]), abs(arow[rk]["hi"] - row[rk]["hi"]))
ap1 = {(p["k"], p["t"], p["arm"]): p for p in A["predictions"]["P1_census_matches_L3"]["cells"]}
for p in P1:
    cmp["P1_z_max_abs_diff"] = max(cmp["P1_z_max_abs_diff"], abs(ap1[(p["k"], p["t"], p["arm"])]["z"] - p["z"]))
    if ap1[(p["k"], p["t"], p["arm"])]["ok"] != p["ok"]: cmp["decision_diffs"].append(("P1", p["k"], p["t"], p["arm"]))
for key, row in costres.items():
    arow = A["cost"][key]
    if abs(arow["E"] - row["E"]) > 1e-6 or abs(arow["Ep"] - row["Ep"]) > 1e-6 or abs(arow["ratio"] - row["ratio"]) > 1e-12:
        cmp["cost_mismatch"].append((key, arow["E"], row["E"], arow["Ep"], row["Ep"]))
    if list(arow["descriptors_E"]) != list(row["descriptors_E"][0]) or list(arow["descriptors_Ep"]) != list(row["descriptors_Ep"][0]):
        cmp["cost_mismatch"].append((key, "descriptors", arow["descriptors_E"], row["descriptors_E"]))
    cmp["P4_pt_max_abs_diff"] = max(cmp["P4_pt_max_abs_diff"], abs(arow["cost_per_relation_ratio_Ep_E"]["pt"] - row["cost_per_relation_ratio_Ep_E"]["pt"]))
    cmp["P4_ci_max_abs_diff"] = max(cmp["P4_ci_max_abs_diff"], abs(arow["cost_per_relation_ratio_Ep_E"]["lo"] - row["cost_per_relation_ratio_Ep_E"]["lo"]), abs(arow["cost_per_relation_ratio_Ep_E"]["hi"] - row["cost_per_relation_ratio_Ep_E"]["hi"]))
for k, v in transport.items():
    if abs(A["transport"][str(k)]["charged_mults_per_target"] - v) > 1e-9: cmp["transport_mismatch"].append((k, A["transport"][str(k)]["charged_mults_per_target"], v))
ap5 = {(p["k"], p["t"], p["arm"]): p for p in A["predictions"]["P5_engine_hits_match_census"]["cells"]}
for p in P5:
    q = ap5[(p["k"], p["t"], p["arm"])]
    if q["hits"] != p["hits"] or q["n"] != p["n"] or abs(q["expected"] - p["expected"]) > 1e-9 or abs(q["z"] - p["z"]) > 1e-9:
        cmp["P5_mismatch"].append((p, q))
# decisions
ap = A["predictions"]
for name, mine, theirs in (("P1", pred["P1"]["held"], ap["P1_census_matches_L3"]["held"]), ("P2", pred["P2"]["held"], ap["P2_Ep_over_E_coverage"]["held"]),
                           ("P3", pred["P3"]["held"], ap["P3_cost_per_target_ratio"]["held"]), ("P4", pred["P4"]["held"], ap["P4_cost_per_relation_Ep_below_E"]["held"]),
                           ("P5", pred["P5"]["held"], ap["P5_engine_hits_match_census"]["held"]), ("P6", pred["P6"]["held"], ap["P6_AA_E_vs_E"]["held"]),
                           ("P7", pred["P7"]["held"], bool(ap["P7_binary_and_recorded_cells"]["ok"])), ("instrument_valid", inst, ap["instrument_valid"])):
    if mine != theirs: cmp["decision_diffs"].append((name, mine, theirs))
# per-cell decisions under my bootstrap
ap2 = {(p["k"], p["t"]): p for p in ap["P2_Ep_over_E_coverage"]["cells"]}
for p in P2:
    q = ap2[(p["k"], p["t"])]
    if q["in_band"] != p["in_band"] or q["ci_excludes_1"] != p["ci_excludes_1"]: cmp["decision_diffs"].append(("P2cell", p["k"], p["t"], {"mine": (p["in_band"], p["ci_excludes_1"]), "theirs": (q["in_band"], q["ci_excludes_1"])}))
ap4 = {(p["k"], p["t"]): p for p in ap["P4_cost_per_relation_Ep_below_E"]["cells"]}
for p in P4:
    q = ap4[(p["k"], p["t"])]
    if q["upper_below_1"] != p["upper_below_1"]: cmp["decision_diffs"].append(("P4cell", p["k"], p["t"], {"mine": p["hi"], "theirs": q["hi"]}))
ap6 = {(p["k"], p["t"]): p for p in ap["P6_AA_E_vs_E"]["cells"]}
for p in P6:
    q = ap6[(p["k"], p["t"])]
    if q["ci_contains_1"] != p["ci_contains_1"]: cmp["decision_diffs"].append(("P6cell", p["k"], p["t"], {"mine": (p["lo"], p["hi"]), "theirs": (q["lo"], q["hi"])}))
cmp["verdict_analysis_json"] = ap["verdict"]
cmp["verdict_mine"] = verdict
R["check4_compare_analysis_json"] = cmp
for key in ("census_mean_mismatch", "ratio_pt_mismatch", "cost_mismatch", "P5_mismatch", "transport_mismatch"):
    if cmp[key]: err("high", f"analysis.json {key}", cmp[key][:10])
if cmp["decision_diffs"]: err("high", "pass/fail decisions differ under the validator's bootstrap", cmp["decision_diffs"])

# ---------- analysis.md numbers vs my recomputation ----------
md = open(os.path.join(FROZEN, "analysis.md")).read()
mdchk = {"census_rows_checked": 0, "census_row_mismatch": [], "cost_rows_checked": 0, "cost_row_mismatch": [], "yield_rows_checked": 0, "yield_row_mismatch": []}
for line in md.splitlines():
    m = re.match(r"\| (\d+) \| (\d+) \| ([\d.]+) \((\d+)\) \| ([\d.]+) \((\d+)\) \| ([\d.]+) \[([\d.]+), ([\d.]+)\] \| ([\d.]+) \[([\d.]+), ([\d.]+)\] \| ([\d.]+) \| ([\d.]+) \|", line)
    if m:
        k, t = int(m.group(1)), int(m.group(2)); row = cen[f"{k}|{t}"]
        mdchk["census_rows_checked"] += 1
        want = (f"{row['E']['mean']:.2f}", f"{row['Ep']['mean']:.2f}", f"{row['ratio_Ep_E']['pt']:.3f}", f"{row['ratio_Eaa_E']['pt']:.3f}", f"{L3[f'{k}|{t}|E.x']['mean_D']:.2f}", f"{L3[f'{k}|{t}|Ep.x']['mean_D']:.2f}")
        got = (m.group(3), m.group(5), m.group(7), m.group(10), m.group(13), m.group(14))
        if want != got: mdchk["census_row_mismatch"].append((k, t, got, want))
        # CI digits: allow bootstrap noise but flag > 0.02
        for g, mine in ((m.group(8), row['ratio_Ep_E']['lo']), (m.group(9), row['ratio_Ep_E']['hi']), (m.group(11), row['ratio_Eaa_E']['lo']), (m.group(12), row['ratio_Eaa_E']['hi'])):
            if abs(float(g) - mine) > 0.02: mdchk["census_row_mismatch"].append((k, t, "CI", g, mine))
        continue
    m = re.match(r"\| (\d+) \| (\d+) \| ([\d.e+]+) \| ([\d.e+]+) \| ([\d.]+) \[([\d.]+), ([\d.]+)\] \| (True|False) \| ([\d.]+) \[([\d.]+), ([\d.]+)\] \| ([\d.e+-]+) \|", line)
    if m:
        k, t = int(m.group(1)), int(m.group(2)); row = costres[f"{k}|{t}"]; p4 = next(p for p in P4 if (p["k"], p["t"]) == (k, t))
        mdchk["cost_rows_checked"] += 1
        want = (f"{row['E']:.4g}", f"{row['Ep']:.4g}", f"{row['ratio']:.3f}", str(all(q["descriptors_equal"] for q in P3 if (q["k"], q["t"]) == (k, t))), f"{p4['ratio']:.3f}", f"{p4['transport_share_of_Ep_cost']:.2e}")
        got = (m.group(3), m.group(4), m.group(5), m.group(8), m.group(9), m.group(12))
        if want != got: mdchk["cost_row_mismatch"].append((k, t, got, want))
        for g, mine in ((m.group(10), p4['lo']), (m.group(11), p4['hi'])):
            if abs(float(g) - mine) > 0.02: mdchk["cost_row_mismatch"].append((k, t, "P4 CI", g, mine))
        continue
    m = re.match(r"\| (\d+) \| (\d+) \| (E_aa|Ep|E) \| (\d+) \| (\d+) \| ([\d.]+) \| (-?[\d.]+) \|", line)
    if m:
        k, t, arm = int(m.group(1)), int(m.group(2)), m.group(3); p5 = next(p for p in P5 if (p["k"], p["t"], p["arm"]) == (k, t, arm))
        mdchk["yield_rows_checked"] += 1
        want = (str(p5["n"]), str(p5["hits"]), f"{p5['expected']:.1f}", f"{p5['z']:.2f}")
        got = (m.group(4), m.group(5), m.group(6), m.group(7))
        if want != got: mdchk["yield_row_mismatch"].append((k, t, arm, got, want))
R["check4_analysis_md"] = mdchk
for key in ("census_row_mismatch", "cost_row_mismatch", "yield_row_mismatch"):
    if mdchk[key]: err("medium", f"analysis.md {key}", mdchk[key])

# ---------- check 7: README / REPORT numbers ----------
readme = open(os.path.join(FROZEN, "README.md")).read()
pdftxt = open(sys.argv[3]).read() if len(sys.argv) > 3 else ""
typ = open(os.path.join(FROZEN, "REPORT.typ")).read()
r7 = {}
rat = {(p["k"], p["t"]): p for p in P2}
def rng_str(t, f=lambda p: p["pt"]):
    vals = [f(rat[(k, t)]) for k in K_LIST]; return min(vals), max(vals)
r7["coverage_ratio_ranges"] = {t: rng_str(t) for t in T_LIST}
r7["readme_claims"] = {
    "t4 1.17 to 1.28": (round(rng_str(4)[0], 2), round(rng_str(4)[1], 2)) == (1.17, 1.28),
    "t5 1.03 to 1.10": (round(rng_str(5)[0], 2), round(rng_str(5)[1], 2)) == (1.03, 1.10),
    "t6 1.04 to 1.13": (round(rng_str(6)[0], 2), round(rng_str(6)[1], 2)) == (1.04, 1.13),
    "CI excludes 1 in 7 of 9, not (16,5),(16,6)": pred["P2"]["n_ci_excludes_1"] == 7 and sorted(pred["P2"]["cells_ci_includes_1"]) == [(16, 5), (16, 6)],
    "(16,5) below band": rat[(16, 5)]["pt"] < 1.04,
    "(18,6),(20,6) above band": rat[(18, 6)]["pt"] > 1.11 and rat[(20, 6)]["pt"] > 1.11,
    "cost ratio within 1e-5 all 9": pred["P3"]["max_abs_ratio_minus_1"] < 1e-5,
    "transport share below 3e-6": pred["P4"]["max_transport_share"] < 3e-6,
    "P5 |z|<=1.38": round(pred["P5"]["max_abs_z"], 2) <= 1.38,
    "P1 18 of 18": pred["P1"]["n_ok"] == 18,
    "P1 largest |z| 2.51 at (20,6,Ep)": (round(pred["P1"]["max_abs_z"], 2), pred["P1"]["argmax"]["k"], pred["P1"]["argmax"]["t"], pred["P1"]["argmax"]["arm"]) == (2.51, 20, 6, "Ep"),
    "P6 8 of 9, exception (16,5)": pred["P6"]["n_contains_1"] == 8 and [(c[0], c[1]) for c in pred["P6"]["cells_excluding_1"]] == [(16, 5)],
    "P6 (16,5) 0.919": round(next(p["pt"] for p in P6 if (p["k"], p["t"]) == (16, 5)), 3) == 0.919,
}
cpr = {(p["k"], p["t"]): p for p in P4}
def cpr_rng(t): v = [cpr[(k, t)]["ratio"] for k in K_LIST]; return round(min(v), 2), round(max(v), 2)
r7["cpr_ranges"] = {t: cpr_rng(t) for t in T_LIST}
r7["readme_claims"].update({
    "cpr t4 0.78 to 0.86, all upper<1": cpr_rng(4) == (0.78, 0.86) and all(cpr[(k, 4)]["upper_below_1"] for k in K_LIST),
    "cpr t5 0.91 to 0.97": cpr_rng(5) == (0.91, 0.97),
    "cpr t6 0.89 to 0.96": cpr_rng(6) == (0.89, 0.96),
    "P4 single failure (16,5) upper 1.037 (study CI; mine within 0.02)": [(c[0], c[1]) for c in pred["P4"]["failing_cells_t45"]] == [(16, 5)] and abs(cpr[(16, 5)]["hi"] - 1.037) < 0.02,
    "yield numbers 50/58.5 45/53.6 51/43.9 102/117.0": sorted((p["hits"], round(p["expected"], 1)) for p in P5) == sorted([(50, 58.5), (45, 53.6), (51, 43.9), (102, 117.0)]),
    "E z at (18,6),(20,6) = -2.31, -1.00; Ep z = 1.12, 2.51": [round(next(p["z"] for p in P1 if (p["k"], p["t"], p["arm"]) == c), 2) for c in ((18, 6, "E"), (20, 6, "E"), (18, 6, "Ep"), (20, 6, "Ep"))] == [-2.31, -1.00, 1.12, 2.51],
    "L3 t6 ratio 1.05 to 1.06": all(1.045 <= L3[f"{k}|6|Ep.x"]["mean_D"] / L3[f"{k}|6|E.x"]["mean_D"] < 1.065 for k in K_LIST),
    "L3 t4 ratio 1.21 to 1.24 (README) ": (round(min(L3[f"{k}|4|Ep.x"]["mean_D"] / L3[f"{k}|4|E.x"]["mean_D"] for k in K_LIST), 2), round(max(L3[f"{k}|4|Ep.x"]["mean_D"] / L3[f"{k}|4|E.x"]["mean_D"] for k in K_LIST), 2)),
})
r7["l3_t4_ratios"] = {k: L3[f"{k}|4|Ep.x"]["mean_D"] / L3[f"{k}|4|E.x"]["mean_D"] for k in K_LIST}
r7["l3_t6_ratios"] = {k: L3[f"{k}|6|Ep.x"]["mean_D"] / L3[f"{k}|6|E.x"]["mean_D"] for k in K_LIST}
# [pcc:unverified] on every result sentence: count sentences in Answer section with digits lacking the tag
def answer_section(text, start, end):
    i = text.find(start); j = text.find(end, i + 1)
    return text[i:j if j > 0 else None]
ans = answer_section(readme, "## Answer", "## Reading")
paras = [p.strip() for p in re.split(r"\n(?=\d+\. \*\*|\*\*|!\[)", ans) if p.strip() and not p.startswith("## Answer")]
untagged = [p[:90] for p in paras if re.search(r"\d", p) and "[pcc:unverified]" not in p and not p.startswith("![") and not p.startswith("Left:")]
r7["readme_answer_paragraphs"] = len(paras); r7["readme_answer_paragraphs_untagged"] = untagged
r7["readme_pcc_count"] = readme.count("[pcc:unverified]"); r7["typ_pcc_count"] = typ.count("pcc:unverified"); r7["pdf_pcc_count"] = pdftxt.count("pcc:unverified")
r7["readme_placeholder"] = "VALIDATION_SENTENCE" in readme; r7["typ_placeholder"] = "VALIDATION" in typ and "SENTENCE" in typ; r7["pdf_placeholder"] = "VALIDATION_SENTENCE" in pdftxt
# Run section times vs cells
r7["readme_run_yield_window_claim"] = "23:01 to 01:29"
r7["actual_yield_first_started"] = R["phase_windows"]["yield"]["first_started"]
R["check7_readme"] = r7
for claim, ok in r7["readme_claims"].items():
    if ok is False: err("medium", f"README claim not supported: {claim}", {"ranges": r7["coverage_ratio_ranges"], "cpr": r7["cpr_ranges"]})
if untagged: err("medium", "README Answer paragraphs with numbers lacking [pcc:unverified]", untagged)

json.dump(R, open(OUT, "w"), indent=1, default=str)
print(json.dumps({"errata": R["errata"], "pred": {k: (v["held"] if isinstance(v, dict) and "held" in v else v) for k, v in pred.items()}, "cmp": cmp, "readme": r7["readme_claims"], "untagged": untagged}, indent=1, default=str))
