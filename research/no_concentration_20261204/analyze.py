#!/usr/bin/env python3
"""Aggregate the nocon JSON outputs (out/*.json) into the README tables
(out/tables.md) and the verdict numbers (out/summary.json).

Excess of a fibre:  e   = log2(N · 2^ℓ / 2^d)                       (raw, task definition)
                    e★  = e − log2(2^b · #{t < p : t_Z = c} / p)   (range-corrected)
e★ normalises by the marginal probability of the pattern when z is uniform in
[0, p): the raw e carries an O(1) artefact from z < p (the top bits of z are
biased towards 0 by up to a factor 2^b/p < 2, and patterns lying entirely above
p are unreachable). e★ = e for Mersenne p.

Noise baseline: under the uniform null a pattern count is Binomial(2^d, 2^-ℓ)
(mean μ = 2^(d-ℓ), sd σ); the maximum over m ≈ K·2^ℓ counts is ≈ μ + σ·E[max of
m iid N(0,1)].  A maximum that stays above this line as d grows is structure.
"""
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
_z = np.linspace(-8.5, 8.5, 40001)
_phi = np.exp(-_z * _z / 2) / math.sqrt(2 * math.pi)
_Phi = np.cumsum(_phi) * (_z[1] - _z[0])


def emax_normal(m):
    m = max(int(m), 1)
    return float(m * np.trapezoid(_z * _phi * _Phi ** (m - 1), _z))


def baseline(d, ell, K=1):
    mu = 2.0 ** (d - ell)
    sd = math.sqrt(mu * (1 - 2.0 ** (-ell)))
    return math.log2(mu + sd * emax_normal(K * 2 ** ell)) - (d - ell)


def load(name):
    p = os.path.join(OUT, name)
    return json.load(open(p)) if os.path.exists(p) else None


def f(x, nd=2):
    if x is None:
        return "—"
    return ("%.*f" % (nd, x)) if (isinstance(x, (int, float)) and math.isfinite(x)) else (str(x) if not isinstance(x, float) else "−∞")


FILL = {0: "rand", 1: "zeros", 2: "ones"}
FLAG = {1: "x≡0", 2: "y≡0", 4: "xy<p", 8: "q fixed", 16: "x≡0 mod p", 32: "y≡0 mod p", 64: "x∈{0,2^j}",
        128: "y∈{0,2^j}", 256: "x fixed", 512: "y fixed", 1024: "x·y even"}
FAM_ROT = True
FAM = {
    1: "F1 rotation (balanced): x=2^⌊b/4⌋ fixed, top ⌊b/4⌋ bits of y frozen, Z=[0,⌊b/4⌋) → d=b−⌊b/4⌋",
    2: "F2 rotation (extreme): x=2^(b−1), top b−2 bits of y frozen, Z=[0,b−2) → d=2",
    4: "F4 complement rotation: x=p−2^(b−1) (≡ −2^(b−1) mod p), same y-cube and Z as F2",
    5: "F5 near-fixed-quotient cube: x=X0+2^a x', y=X0+2^a y', X0>√p, free bits [a,a+m), Z=[0,a), a=2m−⌊b/2⌋ (as built: X0 has bits inside the window, so q is only nearly fixed)",
    6: "F6 polynomial cube: x=y=2^(b−1)+2^a x', Z=[0,a), a=2m−⌊b/2⌋ (Mersenne: z=2^(b−2)+x'+y'+x'y')",
    7: "F7 zero divisor (Mersenne): x=2^b−1 (bit string ≡ 0 mod p), d=b−⌊b/4⌋, Z=[0,⌊b/4⌋)",
    8: "F8 integer product on the free bits (Mersenne): x=2^⌊b/2⌋u, y=2^⌊b/2⌋v (z=uv), Z=[0,⌊b/4⌋)",
    9: "F9 control: low ⌊b/4⌋ bits of x and y free, high parts random, Z=[0,⌊b/4⌋)",
    10: "F10 control: x=y=2^(b−1)+x' (x' ∈ {0,1}^⌊b/4⌋), Z=[0,⌊b/4⌋)",
    11: "F11 lead-D1: x≡0, d=b−⌊b/4⌋, Z=[0,⌊b/4⌋) (e=ℓ)",
    12: "F12 lead-D2: x,y<2^⌊b/2⌋ (x·y<p on C), low ⌊b/4⌋ bits of each frozen, Z=[0,⌊b/4⌋) (e=ℓ)",
    13: "F13 lead-D2 balanced: x,y<2^⌊b/2⌋ free (d=b), Z=[0,⌊b/4⌋) (e=O(log b) at c=0)",
}
md, S = [], {}


def flist(fl):
    return ",".join(v for k, v in FLAG.items() if fl & k) or "—"


def d4_signed_small(t):
    """Post-hoc D4 test: every x-residue (mod p, symmetric representative) is ≤ nx and
    every y-residue ≤ ny with nx·ny < p, so z = ±(x'y') is an integer product up to
    sign/complement (covers D2 and the 'ones' fill at Mersenne p)."""
    b, p = t["b"], t["p"]
    allm = (1 << b) - 1

    def rng(fz, v):
        free = (~fz) & allm
        return v, v | free

    def nmax(lo, hi):
        half = p // 2
        if lo <= half <= hi:
            return half

        def n(u):
            if u >= p:
                return u - p
            r = u % p
            return min(r, p - r)
        return max(n(lo), n(hi))
    xlo, xhi = rng(int(t["fx"], 16), int(t["vx"], 16))
    ylo, yhi = rng(int(t["fy"], 16), int(t["vy"], 16))
    nx, ny = nmax(xlo, xhi), nmax(ylo, yhi)
    return nx * ny < p, nx, ny


def row_offsets(t):
    b = t["b"]
    free_x = (~int(t["fx"], 16)) & ((1 << b) - 1)
    free_y = (~int(t["fy"], 16)) & ((1 << b) - 1)
    i0 = (free_x & -free_x).bit_length() - 1 if free_x else -1
    j0 = (free_y & -free_y).bit_length() - 1 if free_y else -1
    zm = int(t["zm"], 16)
    k0 = zm.bit_length() - bin(zm).count("1")
    return i0, j0, k0, bin(free_x).count("1")


# ------------------------------------------------------------------ T1 grid
md.append("## T1 — prescribed grid (Task 2): random cubes, random Z, exact enumeration\n")
md.append("Cell = `max e★ / noise baseline` over all patterns c and 256 random cubes per (b,p,d,ℓ). "
          "Every sampled cube is lead-non-degenerate (n_deg = 0 everywhere: D1/D2 have measure ≈ 0 under uniform "
          "sampling; the degenerate side is constructed in T3). Baseline = expected max of K·2^ℓ Binomial(2^d,2^−ℓ) "
          "counts, K = 256.\n")
md.append("| b | p | " + " | ".join(f"d={d},ℓ={ell}" for d in (10, 14, 18, 22) for ell in (1, 2, 4, 6, 8)) + " |")
md.append("|---|---|" + "---|" * 20)
agg = {}
primes = {}
pdata = load("primes.json")
if pdata:
    for x in pdata:
        primes[(x["b"], x["kind"])] = x
S["grid_lead_degenerate_groups"] = 0
for fname in ("grid.json", "grid_b61.json"):
    data = load(fname)
    if not data:
        continue
    S["grid_lead_degenerate_groups"] += sum(1 for g in data["groups"] if g["class"] == "deg")
    for g in data["groups"]:
        if g["class"] != "nondeg":
            continue
        agg.setdefault((g["b"], g["pkind"]), {})[(g["d"], g["ell"])] = (
            g["max_e"], baseline(g["d"], g["ell"], g["n"]), g["max_e_raw"], g["max_row"])
for (b, pk) in sorted(agg):
    cells = []
    for d in (10, 14, 18, 22):
        for ell in (1, 2, 4, 6, 8):
            v = agg[(b, pk)].get((d, ell))
            cells.append(f"{f(v[0])} / {f(v[1])}" if v else "—")
    md.append(f"| {b} | {pk} {primes.get((b, pk), {}).get('p', '')} | " + " | ".join(cells) + " |")
md.append("\nRaw-e counterpart of the same table (the O(1) z<p range artefact is visible for random p: e.g. b=31 "
          "random p gives e = log2(2·2^30/p) = 0.98 flat in d, removed by e★):\n")
md.append("| b | p | " + " | ".join(f"d={d},ℓ={ell}" for d in (10, 14, 18, 22) for ell in (1, 2, 4, 6, 8)) + " |")
md.append("|---|---|" + "---|" * 20)
for (b, pk) in sorted(agg):
    cells = []
    for d in (10, 14, 18, 22):
        for ell in (1, 2, 4, 6, 8):
            v = agg[(b, pk)].get((d, ell))
            cells.append(f(v[2]) if v else "—")
    md.append(f"| {b} | {pk} | " + " | ".join(cells) + " |")
cls1 = {}
for (b, pk), m in agg.items():
    for (d, ell), v in m.items():
        t = v[3]
        d4, nx, ny = d4_signed_small(t)
        k = "D4" if d4 else flist(t["flags"]) or "none"
        cls1.setdefault((b, pk, d), {}).setdefault(k, 0)
        cls1[(b, pk, d)][k] += 1
S["grid_maxrow_posthoc_classes"] = {f"{b}/{pk}/d{d}": v for (b, pk, d), v in sorted(cls1.items())}
allv = [(v[0] - v[1], (b, pk, d, ell)) for (b, pk), m in agg.items() for (d, ell), v in m.items()]
S["grid_max_estar_minus_baseline"] = max(allv)
S["grid_max_estar"] = max((v[0], (b, pk, d, ell)) for (b, pk), m in agg.items() for (d, ell), v in m.items())
S["grid_max_raw"] = max((v[2], (b, pk, d, ell)) for (b, pk), m in agg.items() for (d, ell), v in m.items())
S["grid_max_estar_d22"] = sorted((v[0], b, pk, ell) for (b, pk), m in agg.items() for (d, ell), v in m.items() if d == 22)[-3:]
for ell in (1, 2, 4, 6, 8):
    pts = sorted((b, m[(22, ell)][0]) for (b, pk), m in agg.items() if pk in ("near", "mersenne") and (22, ell) in m)
    if len(pts) >= 3:
        xs = np.array([p[0] for p in pts], float)
        ys = np.array([p[1] for p in pts])
        S[f"grid_slope_estar_vs_b_near_ell{ell}_d22"] = float(np.polyfit(xs, ys, 1)[0])
        S[f"grid_estar_seq_near_ell{ell}_d22"] = pts

# ------------------------------------------------------------------ T2 stress
md.append("\n## T2 — grid-aligned stress (Task 3): Mersenne / near-Mersenne p\n")
md.append("Cubes: x free in a window [i0,i0+w), y free in [j0,j0+w), w=d/2, all other bits frozen to a fill "
          "(rand / zeros / ones); 120 random (i0,j0) per (b,p,d,fill). Z: every contiguous window [k0,k0+ℓ) "
          "(aligned) vs 3 random ℓ-subsets (random). Cells: `A` = max e★ over lead-non-degenerate aligned rows, "
          "`R` = same for random Z, `base` = noise baseline for the aligned sample count, `deg` = number of "
          "lead-degenerate aligned rows and the max e★ among them.\n")
S["stress"] = {}
for fname in ("stress_b31.json", "stress_b40.json", "stress_b61.json"):
    data = load(fname)
    if not data:
        continue
    L = {(g["b"], g["pkind"], g["d"], g["ell"], g["fill"], g["tag"], g["class"]): g for g in data["groups"]}
    for (b, pk) in sorted({(g["b"], g["pkind"]) for g in data["groups"]}):
        pp = [x["p"] for x in data["primes"] if x["b"] == b and x["kind"] == pk][0]
        md.append(f"\n### `{fname}` — b={b}, p={pp} ({pk})\n")
        md.append("| d | ℓ | base | rand: A / R | zeros: A / R / deg | ones: A / R / deg |")
        md.append("|---|---|---|---|---|---|")
        for (d, ell) in sorted({(g["d"], g["ell"]) for g in data["groups"]}):
            def cell(fill, cls="nondeg"):
                al = L.get((b, pk, d, ell, fill, 1, cls))
                ra = L.get((b, pk, d, ell, fill, 0, cls))
                return al, ra
            al0, ra0 = cell(0)
            al1, ra1 = cell(1)
            al2, ra2 = cell(2)
            d1 = L.get((b, pk, d, ell, 1, 1, "deg"))
            d2 = L.get((b, pk, d, ell, 2, 1, "deg"))
            nal = al0["n"] if al0 else (al1["n"] if al1 else 0)

            def degtxt(dd):
                return f"{dd['n']} / {f(dd['max_e'])}" if dd else "0"
            md.append(f"| {d} | {ell} | {f(baseline(d, ell, max(nal, 1)))} | {f(al0['max_e']) if al0 else '—'} / {f(ra0['max_e']) if ra0 else '—'} | "
                      f"{f(al1['max_e']) if al1 else '—'} / {f(ra1['max_e']) if ra1 else '—'} / {degtxt(d1)} | "
                      f"{f(al2['max_e']) if al2 else '—'} / {f(ra2['max_e']) if ra2 else '—'} / {degtxt(d2)} |")
            for fill in (0, 1, 2):
                al, ra = cell(fill)
                ale = L.get((b, pk, d, ell, fill, 1, "nondeg_ext"))
                dd = L.get((b, pk, d, ell, fill, 1, "deg"))
                S["stress"][f"{fname[:-5]}/{pk}/d{d}/ell{ell}/{FILL[fill]}"] = {
                    "aligned_max_estar_nondeg": al["max_e"] if al else None, "random_max_estar_nondeg": ra["max_e"] if ra else None,
                    "aligned_max_estar_nondeg_ext": ale["max_e"] if ale else None,
                    "n_deg_aligned": dd["n"] if dd else 0, "max_deg_estar_aligned": dd["max_e"] if dd else None}
        for cls in ("nondeg", "nondeg_ext"):
            top_nd = [t for t in data["top"] if t["pkind"] == pk and t["class"] == cls and t["tag"] == 1][:6]
            md.append(f"\nTop **{cls}** aligned rows ({pk}): e★, raw e, flags, window offsets (i0, j0, w) and Z offset k0.\n")
            md.append("| d | ℓ | fill | e★ | raw e | base | flags | post-hoc D4 (nx·ny<p) | i0 | j0 | w | k0 |")
            md.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
            for t in top_nd:
                i0, j0, k0, w = row_offsets(t)
                d4, nx, ny = d4_signed_small(t)
                md.append(f"| {t['d']} | {t['ell']} | {FILL.get(t['fill'])} | {f(t['e_star'], 3)} | {f(t['e_max'], 3)} | "
                          f"{f(baseline(t['d'], t['ell']))} | {flist(t['flags'])} | {'D4' if d4 else '—'} (nx={nx}, ny={ny}) | {i0} | {j0} | {w} | {k0} |")
        top_deg = [t for t in data["top"] if t["pkind"] == pk and t["class"] == "deg"][:6]
        if top_deg:
            md.append(f"\nTop **deg** rows ({pk}):\n")
            md.append("| d | ℓ | fill | Z | e★ | flags | i0 | j0 | w | k0 |")
            md.append("|---|---|---|---|---|---|---|---|---|---|")
            for t in top_deg:
                i0, j0, k0, w = row_offsets(t)
                md.append(f"| {t['d']} | {t['ell']} | {FILL.get(t['fill'])} | {'aligned' if t['tag'] == 1 else 'random'} | {f(t['e_star'], 3)} | "
                          f"{flist(t['flags'])} | {i0} | {j0} | {w} | {k0} |")
vals = [(v["aligned_max_estar_nondeg"], k) for k, v in S["stress"].items() if v["aligned_max_estar_nondeg"] is not None]
S["stress_max_aligned_nondeg"] = max(vals) if vals else None
vals = [(v["aligned_max_estar_nondeg_ext"], k) for k, v in S["stress"].items() if v["aligned_max_estar_nondeg_ext"] is not None]
S["stress_max_aligned_nondeg_ext"] = max(vals) if vals else None
vals = [(v["random_max_estar_nondeg"], k) for k, v in S["stress"].items() if v["random_max_estar_nondeg"] is not None]
S["stress_max_random_nondeg"] = max(vals) if vals else None
vals = [(v["max_deg_estar_aligned"], k) for k, v in S["stress"].items() if v["max_deg_estar_aligned"] is not None]
S["stress_max_deg"] = max(vals) if vals else None

# ------------------------------------------------------------------ T3 families
md.append("\n## T3 — named families (exact enumeration; `MC` = Monte-Carlo lower bound, 2^22 samples)\n")
md.append("| family | b | p | d | ℓ | d−ℓ | flags | post-hoc D4 | e★ | raw e | e★/b | N·2^ℓ/2^d | mode |")
md.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
fam = load("families.json")
fam_rows = []
if fam:
    fam_rows = [g["max_row"] for g in fam["groups"] if g["class"] == "all"]
    fam_rows.sort(key=lambda t: (t["tag"] // 20, t["tag"], t["b"], t["pkind"]))
    for t in fam_rows:
        d4, nx, ny = d4_signed_small(t)
        md.append(f"| {t['tag']} | {t['b']} | {t['pkind']} | {t['d']} | {t['ell']} | {t['d'] - t['ell']} | {flist(t['flags'])} | {'D4' if d4 else '—'} | "
                  f"{f(t['e_star'], 3)} | {f(t['e_max'], 3)} | {f(t['e_star'] / t['b'], 3)} | {2.0 ** t['e_max']:.4g} | {'MC' if t['mc'] else 'exact'} |")
    json.dump(fam_rows, open(os.path.join(OUT, "families_rows.json"), "w"), indent=1)
md.append("\n" + "\n".join(f"- **{k}**: {v}" for k, v in FAM.items()))
md.append("\nTags ≥ 20 are the rotation sweep: x=2^j, top j′ bits of y frozen, Z=[0,ℓ), ℓ=min(j,⌊b/4⌋), "
          "j ∈ {⌊b/8⌋,⌊b/4⌋,⌊b/2⌋,⌊3b/4⌋,b−1}, j′ ∈ {0,⌊b/8⌋,⌊b/4⌋,⌊b/2⌋} (tag = 20 + 4·idx(j) + idx(j′)). "
          "Prediction for Mersenne p (z = rotl(y, j)): e = min(j, j′, ℓ); for other p: e ≈ 0.\n")
if fam_rows:
    sw = [t for t in fam_rows if t["tag"] >= 20]
    md.append("| b | j | j′ | ℓ | d | Mersenne e★ | near e★ | random e★ | min(j,j′,ℓ) |")
    md.append("|---|---|---|---|---|---|---|---|---|")
    for tag in sorted({t["tag"] for t in sw}):
        pk = {t["pkind"]: t for t in sw if t["tag"] == tag}
        t0 = list(pk.values())[0]
        b = t0["b"]
        j = [b // 8, b // 4, b // 2, 3 * b // 4, b - 1][(tag - 20) // 4]
        jp = [0, b // 8, b // 4, b // 2][(tag - 20) % 4]
        md.append(f"| {b} | {j} | {jp} | {t0['ell']} | {t0['d']} | {f(pk.get('mersenne', {}).get('e_star'), 3)} | "
                  f"{f(pk.get('near', {}).get('e_star'), 3)} | {f(pk.get('random', {}).get('e_star'), 3)} | {min(j, jp, t0['ell'])} |")
    nd = [t for t in fam_rows if t["flags"] & 7 == 0]
    best = max(nd, key=lambda t: t["e_star"])
    S["fam_largest_lead_nondeg"] = {"e": best["e_star"], "e_over_b": best["e_star"] / best["b"], "b": best["b"], "pkind": best["pkind"],
                                    "tag": best["tag"], "d": best["d"], "ell": best["ell"], "flags": flist(best["flags"]), "mc": best["mc"]}
    bal = [t for t in nd if t["d"] - t["ell"] in (t["b"] // 2, (t["b"] + 1) // 2)]
    if bal:
        best = max(bal, key=lambda t: t["e_star"] / t["b"])
        S["fam_largest_lead_nondeg_balanced"] = {"e": best["e_star"], "e_over_b": best["e_star"] / best["b"], "b": best["b"],
                                                 "pkind": best["pkind"], "tag": best["tag"], "d": best["d"], "ell": best["ell"], "flags": flist(best["flags"])}
    S["fam_lead_nondeg_rows_e_ge_2b3"] = [{"b": t["b"], "p": t["pkind"], "tag": t["tag"], "e": t["e_star"], "d": t["d"], "ell": t["ell"]}
                                          for t in nd if t["e_star"] >= 2 * t["b"] / 3]
    S["fam_lead_nondeg_balanced_rows_e_ge_2b3"] = [{"b": t["b"], "p": t["pkind"], "tag": t["tag"], "e": t["e_star"], "d": t["d"], "ell": t["ell"]}
                                                   for t in bal if t["e_star"] >= 2 * t["b"] / 3]
    S["fam_lead_nondeg_balanced_rows_e_ge_b4"] = [{"b": t["b"], "p": t["pkind"], "tag": t["tag"], "e": t["e_star"], "d": t["d"], "ell": t["ell"]}
                                                  for t in bal if t["e_star"] >= t["b"] / 4]
    ext = [t for t in fam_rows if t["flags"] & 0x4FF == 0]
    if ext:
        best = max(ext, key=lambda t: t["e_star"] / t["b"])
        S["fam_largest_ext_nondeg"] = {"e": best["e_star"], "e_over_b": best["e_star"] / best["b"], "b": best["b"], "pkind": best["pkind"],
                                       "tag": best["tag"], "d": best["d"], "ell": best["ell"], "flags": flist(best["flags"]), "mc": best["mc"]}
        S["fam_ext_nondeg_rows_e_ge_2b3"] = [{"b": t["b"], "p": t["pkind"], "tag": t["tag"], "e": t["e_star"], "d": t["d"], "ell": t["ell"]}
                                             for t in ext if t["e_star"] >= 2 * t["b"] / 3]
    S["fam_rotation_max_e_by_pkind"] = {pk: max(t["e_star"] for t in sw if t["pkind"] == pk) for pk in {t["pkind"] for t in sw}}

# ------------------------------------------------------------------ T4 balanced
md.append("\n## T4 — balanced regime d − ℓ = ⌊b/2⌋ (the fibres the rectangle bound needs), random cubes\n")
md.append("| b | p | ℓ | d | class | n | max e★ | max raw e | mode | n(e★≥b/6) | n(e★≥b/4) | n(e★≥2b/3) |")
md.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
bal = []
for fname in ("balanced_exact.json", "balanced_mc.json"):
    data = load(fname)
    if not data:
        continue
    for g in sorted(data["groups"], key=lambda g: (g["b"], g["pkind"], g["d"], g["class"])):
        if g["class"] not in ("nondeg", "deg"):
            continue
        ge = {round(x["thr"], 6): x["n"] for x in g["ge"]}
        mode = "MC" if g["max_row"]["mc"] else "exact"
        md.append(f"| {g['b']} | {g['pkind']} | {g['ell']} | {g['d']} | {g['class']} | {g['n']} | {f(g['max_e'], 3)} | {f(g['max_e_raw'], 3)} | {mode} | "
                  f"{ge.get(round(g['b'] / 6, 6), 0)} | {ge.get(round(g['b'] / 4, 6), 0)} | {ge.get(round(2 * g['b'] / 3, 6), 0)} |")
        bal.append({"file": fname, **{k: g[k] for k in ("b", "pkind", "ell", "d", "class", "n", "max_e", "max_e_raw")}, "mode": mode})
json.dump(bal, open(os.path.join(OUT, "balanced_rows.json"), "w"), indent=1)
if bal:
    nd = [g for g in bal if g["class"] == "nondeg"]
    S["balanced_max_nondeg"] = max(nd, key=lambda g: g["max_e"]) if nd else None
    S["balanced_rows_e_ge_2b3_nondeg"] = [g for g in nd if g["max_e"] >= 2 * g["b"] / 3]
    S["balanced_rows_e_ge_b4_nondeg"] = [g for g in nd if g["max_e"] >= g["b"] / 4]
    S["balanced_n_rows"] = len(bal)

# ------------------------------------------------------------------ T5 small-x
md.append("\n## T5 — targeted small-x cubes (the residual family of the random grid)\n")
md.append("x < 2^(d/2) (all frozen x-bits 0); tag 30: y free in d/2 random positions below the top bit (top bit "
          "frozen to 1); tag 31: y small as well (→ lead-D2 almost everywhere). ℓ = 8; cell = max e★ over 48 cubes × 8 "
          "random Z; base = noise baseline (K = 384). Prediction for tag 30: the cube contains d/2 power-of-two operands, "
          "each a deterministic rotation fibre (D3): e★ ≈ log2(1 + (d/2)·2^(ℓ−d/2)) = log2(1 + 11/8) = 1.25 at d = 22.\n")
sx = load("smallx.json")
if sx:
    L = {(g["b"], g["pkind"], g["d"], g["tag"], g["class"]): g for g in sx["groups"]}
    md.append("| b | p | d=14 (base) | d=18 (base) | d=22 (base) | D3 prediction |")
    md.append("|---|---|---|---|---|---|")
    S["smallx_max_nondeg_d22"] = []
    for (b, pk) in sorted({(g["b"], g["pkind"]) for g in sx["groups"]}):
        cells = []
        for d in (14, 18, 22):
            g = L.get((b, pk, d, 30, "nondeg"))
            cells.append(f"{f(g['max_e'])} ({f(baseline(d, 8, 384))})" if g else "—")
        pred = math.log2(1 + (11 / 8.0))
        md.append(f"| {b} | {pk} | " + " | ".join(cells) + f" | {pred:.2f} |")
        g = L.get((b, pk, 22, 30, "nondeg"))
        if g:
            S["smallx_max_nondeg_d22"].append((b, pk, g["max_e"]))
    S["smallx_lead_nondeg_rows_e_ge_2b3"] = [1 for g in sx["groups"] if g["class"] == "nondeg" and g["max_e"] >= 2 * g["b"] / 3 and g["max_e"] > 0]

json.dump(S, open(os.path.join(OUT, "summary.json"), "w"), indent=1, default=str)
text = "\n".join(md) + "\n"
open(os.path.join(OUT, "tables.md"), "w").write(text)
print(text)
print(json.dumps(S, indent=1, default=str))
