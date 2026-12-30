#!/usr/bin/env python3
"""Steps 2-3: the measured check (PROTOCOL.md §6 phases 2-3, §8).

Counted FPM only.  Hierarchical bootstrap (curves, then runs within a curve,
2000 resamples, percentile 2.5/97.5), as src/bin/genus_ladder_analyze.rs.
"""
import json, math, os, sys, random, glob, hashlib

D = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
BANDS = {"low": (1.0, 1.0), "mid": (10.0, 9.0), "high": (30.0, 9.0)}
BOOT, SEED = 2000, 20261229


def substream(*parts):
    """Stable per-cell bootstrap stream key (ADDENDUM.md 6).

    Replaces `SEED + abs(hash((name, p, band))) % 10**6`, which used Python's
    per-process-salted builtin hash() and so made no interval reproducible.
    The offset is now the first four bytes of SHA-256 over the cell label.
    """
    h = hashlib.sha256("|".join(str(x) for x in parts).encode()).digest()
    return SEED + int.from_bytes(h[:4], "big") % 10**6


def runs(pattern):
    out = []
    for f in sorted(glob.glob(os.path.join(D, pattern))):
        for line in open(f):
            r = json.loads(line)
            if r.get("kind") == "run":
                r["_file"] = os.path.basename(f)
                out.append(r)
            elif r.get("kind") == "skip":
                r["_file"] = os.path.basename(f)
                out.append(r)
    return out


def fpm(r, band, verify_cantor=None):
    """Counted FPM of one run.

    `verify_cantor` is the Cantor (mul, inv) per group operation at this
    prime.  It is supplied for the FAST-law IC runs only: the `certify`
    closure of src/cryptanalysis/genus_ladder.rs calls `curve.mul` directly
    instead of the routed law, so its `verify_ops` group operations never
    reach FastJ and their Cantor field work is dropped from
    `fast_field_work`, while the Cantor arm counts it in `curve.fmul()`.
    Adding it back prices both arms alike (ADDENDUM.md 8).
    """
    i, k = BANDS[band]
    v = (r.get("cantor_mul", 0) + r.get("rel_mul", 0)
         + i * r.get("cantor_inv", 0) + k * r.get("la_mul", 0))
    if verify_cantor is not None:
        m, iv = verify_cantor
        v += r.get("verify_ops", 0) * (m + i * iv)
    return v


def by_curve(rs, band, verify_cantor=None):
    d = {}
    for r in rs:
        d.setdefault(r["curve_seed"], []).append(fpm(r, band, verify_cantor))
    return d


def cantor_per_op(rs):
    """(mul, inv) per group operation measured on this prime's Cantor rho runs."""
    rs = [r for r in rs if r.get("kind") == "run"]
    go = sum(r["group_ops"] for r in rs)
    if not go:
        return None
    return (sum(r["cantor_mul"] for r in rs) / go,
            sum(r["cantor_inv"] for r in rs) / go)


def mean(d):
    n = sum(len(v) for v in d.values())
    return sum(sum(v) for v in d.values()) / n if n else float("nan")


def boot_ratio(num_bc, den_bc, seed):
    rng = random.Random(seed)
    curves = sorted(set(num_bc) & set(den_bc))
    if not curves:
        return (float("nan"), float("nan"))
    out = []
    for _ in range(BOOT):
        pick = [curves[rng.randrange(len(curves))] for _ in curves]
        n, d = 0.0, 0.0
        for c in pick:
            a, b = num_bc[c], den_bc[c]
            n += sum(a[rng.randrange(len(a))] for _ in a) / len(a)
            d += sum(b[rng.randrange(len(b))] for _ in b) / len(b)
        out.append(n / d)
    out.sort()
    return out[int(0.025 * BOOT)], out[int(0.975 * BOOT)]


rho_f = runs("phase2_R_fast_*.jsonl")
rho_c = runs("phase2_R_cantor_*.jsonl")
ic_f = runs("phase3_c_fast_*.jsonl")
ic_c = runs("phase3_c_cantor_*.jsonl")

rep = {"counts": {"rho_fast": len(rho_f), "rho_cantor": len(rho_c),
                  "ic_fast": len(ic_f), "ic_cantor": len(ic_c)},
       "per_prime": {}, "aa": {}, "failures": []}

for s, tag in ((rho_f, "rho_fast"), (rho_c, "rho_cantor"),
               (ic_f, "ic_fast"), (ic_c, "ic_cantor")):
    for r in s:
        if r.get("kind") == "skip" or r.get("ok") is False or r.get("certified") is False \
                or r.get("exhausted"):
            rep["failures"].append({"arm": tag, "p": r.get("p"),
                                    "curve_seed": r.get("curve_seed"),
                                    "seed": r.get("seed"), "kind": r.get("kind"),
                                    "ok": r.get("ok"), "certified": r.get("certified"),
                                    "exhausted": r.get("exhausted"),
                                    "reason": r.get("reason")})

primes = sorted({r["p"] for r in rho_f + rho_c + ic_f + ic_c if r.get("kind") == "run"})
for p in primes:
    cell = {}
    sel = lambda s: [r for r in s if r["p"] == p and r.get("kind") == "run"]
    rf, rc, cf, cc = sel(rho_f), sel(rho_c), sel(ic_f), sel(ic_c)
    vc = cantor_per_op(rc)
    cell["cantor_per_group_op"] = vc
    vcs = {"ic_fast": vc}
    cell["n"] = {"rho_fast": len(rf), "rho_cantor": len(rc),
                 "ic_fast": len(cf), "ic_cantor": len(cc)}
    if rf:
        ideal = [math.sqrt(math.pi * r["r"] / 4.0) for r in rf]
        cell["mean_steps_over_ideal"] = (sum(r["steps"] for r in rf) / len(rf)
                                         / (sum(ideal) / len(ideal)))
        cell["mean_steps"] = sum(r["steps"] for r in rf) / len(rf)
        go = sum(r["group_ops"] for r in rf)
        cell["fallback_rate"] = sum(r.get("fallback_ops", 0) for r in rf) / go if go else None
    cell["bands"] = {}
    for band in BANDS:
        b = {}
        for tag, s in (("rho_fast", rf), ("rho_cantor", rc),
                       ("ic_fast", cf), ("ic_cantor", cc)):
            if s:
                b[tag] = mean(by_curve(s, band, vcs.get(tag)))
        for name, num, den, nvc in (("c_fast_both", cf, rf, vc),
                                    ("a_cantor_cantor", cc, rc, None),
                                    ("b_fastrho_cantoric", cc, rf, None)):
            if num and den:
                nb, db = by_curve(num, band, nvc), by_curve(den, band)
                lo, hi = boot_ratio(nb, db, substream(name, p, band))
                b[name] = {"ratio": mean(nb) / mean(db), "lo": lo, "hi": hi}
        cell["bands"][band] = b
    # A/A: two disjoint halves of the fast-rho seed panel
    a = [r for r in rf if r["seed"] <= 10]
    bb = [r for r in rf if r["seed"] > 10]
    if a and bb:
        nb, db = by_curve(a, "mid"), by_curve(bb, "mid")
        lo, hi = boot_ratio(nb, db, SEED + 7 + p)
        cell["aa_fast_rho_blocks"] = {"n_A": len(a), "n_B": len(bb),
                                      "ratio": mean(nb) / mean(db), "lo": lo, "hi": hi}
    rep["per_prime"][str(p)] = cell

json.dump(rep, open(os.path.join(D, "analysis.json"), "w"), indent=2)

print("== steps 2-3: measured, FPM_mid ==")
print(f"{'p':>7} {'n(rho_f)':>9} {'n(ic_f)':>8} {'s/s*':>7} {'(c) IC_f/rho_f':>26} {'A/A':>22}")
for p, c in sorted(rep["per_prime"].items(), key=lambda x: int(x[0])):
    b = c["bands"]["mid"]
    def f(k, d):
        v = d.get(k)
        return (f"{v['ratio']:6.3f} [{v['lo']:.3f},{v['hi']:.3f}]".rjust(26)
                if v else "n/a".rjust(26))
    aa = c.get("aa_fast_rho_blocks")
    aas = (f"{aa['ratio']:5.3f} [{aa['lo']:.3f},{aa['hi']:.3f}]".rjust(22)
           if aa else "n/a".rjust(22))
    print(f"{p:>7} {c['n']['rho_fast']:>9} {c['n']['ic_fast']:>8} "
          f"{c.get('mean_steps_over_ideal', float('nan')):7.3f} {f('c_fast_both', b)} {aas}")
print(f"failures/skips retained: {len(rep['failures'])}")
