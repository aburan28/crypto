#!/usr/bin/env python3
"""Step 1 of AUDIT.md Plan B: the exact repricing (PROTOCOL.md §6 phase 1).

Prices the genus-3 negation rho at its IDEAL step count s* = sqrt(pi r / 4)
instead of the step count six recorded runs happened to take, under each
group law, and compares it with the recorded 2LP+prefilter index-calculus
arm.  No walk is run here: the rho side becomes deterministic, so the ratio's
interval comes from the IC runs alone, as Plan B specifies.

FPM (src/bin/genus_ladder_analyze.rs L13-16):
    cantor_mul + rel_mul + I*cantor_inv + kappa*la_mul
    low  I=1,  kappa=1 ;  mid I=10, kappa=g^2 ;  high I=30, kappa=g^2
"""
import json, math, os, sys, random, hashlib

D = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(D, "..", ".."))
SCALE = os.path.join(ROOT, "research/genus_ladder_scale_20261115/scale_g3.jsonl")
BANDS = {"low": (1.0, 1.0), "mid": (10.0, 9.0), "high": (30.0, 9.0)}  # g = 3
BOOT = 2000
SEED = 20261229


def substream(*parts):
    """Stable per-cell bootstrap stream key (ADDENDUM.md 6).

    The frozen manifest (`seeds.json`, prng.analysis_bootstrap) declares one
    seed, 20261229.  The per-cell offsets were originally taken from Python's
    builtin `hash()` on a tuple containing strings, which is salted per
    process (PYTHONHASHSEED), so no interval was reproducible.  The offset is
    now the first four bytes of SHA-256 over the cell label, which is fixed
    for all time and documented here.
    """
    h = hashlib.sha256("|".join(str(x) for x in parts).encode()).digest()
    return SEED + int.from_bytes(h[:4], "big") % 10**6


def load_jsonl(p):
    return [json.loads(l) for l in open(p)] if os.path.exists(p) else []


rows = load_jsonl(SCALE)
runs = [r for r in rows if r.get("kind") == "run"]
rho = [r for r in runs if r["arm"] == "R_rho_neg"]
ic = [r for r in runs if r["arm"].startswith("C_double_lp")]
inst_r = {(r["p"], r["curve_seed"]): r["r"]
          for r in rows if r.get("kind") == "instance"}

# ── per-group-operation field work of each law ──────────────────────────
ident = os.path.join(D, "identity_control.json")
fastcost = {}
if os.path.exists(ident):
    fastcost = json.load(open(ident)).get("per_group_op_cost", {})


def insitu_fast_cost(p):
    """(mul, inv) per group op of the fast law measured AT p, from this
    study's own phase-2 `R_fast` runs (ADDENDUM.md 7)."""
    rs = [r for r in load_jsonl(os.path.join(D, "phase2_R_fast_%d.jsonl" % p))
          if r.get("kind") == "run"]
    if not rs:
        return None
    go = sum(r["group_ops"] for r in rs)
    return (sum(r["cantor_mul"] for r in rs) / go,
            sum(r["cantor_inv"] for r in rs) / go)


COST_SOURCE = {}


def law_cost(p, law):
    """(mul, inv) per group operation at prime p under `law`."""
    if law == "cantor":
        v = [r for r in rho if r["p"] == p]
        return (sum(r["cantor_mul"] for r in v) / sum(r["group_ops"] for r in v),
                sum(r["cantor_inv"] for r in v) / sum(r["group_ops"] for r in v))
    k = str(p)
    if k in fastcost:
        COST_SOURCE[p] = "phase0_R_fast at p"
        return (fastcost[k]["mul_per_group_op_fast"], fastcost[k]["inv_per_group_op_fast"])
    # Phase 0 ran only at 8209 and 16411 (PROTOCOL.md 6).  Rather than
    # substitute their mean at the decision prime, use the fast law's cost
    # MEASURED AT p by this study's own phase-2 R_fast runs (ADDENDUM.md 7).
    ins = insitu_fast_cost(p)
    if ins is not None:
        COST_SOURCE[p] = "phase2_R_fast at p (in situ)"
        return ins
    if fastcost:
        n = len(fastcost)
        COST_SOURCE[p] = "mean of phase0 primes (SUBSTITUTED)"
        return (sum(v["mul_per_group_op_fast"] for v in fastcost.values()) / n,
                sum(v["inv_per_group_op_fast"] for v in fastcost.values()) / n)
    COST_SOURCE[p] = "unavailable"
    return (None, None)


def fpm(mul, inv, rel, la, band):
    i, k = BANDS[band]
    return mul + rel + i * inv + k * la


# ── ideal rho group operations per instance ─────────────────────────────
def ideal_group_ops(p):
    v = [r for r in rho if r["p"] == p]
    per_step = sum(r["walk_ops"] for r in v) / sum(r["steps"] for r in v)
    setup = sum(r["group_ops"] - r["walk_ops"] for r in v) / len(v)
    out = {}
    for r in v:
        s = math.sqrt(math.pi * r["r"] / 4.0)
        out[r["curve_seed"]] = s * per_step + setup
    return out, per_step, setup, v


def boot_ratio(ic_by_curve, rho_fpm, rng):
    """Hierarchical bootstrap over the IC runs; rho is deterministic."""
    curves = sorted(ic_by_curve)
    out = []
    for _ in range(BOOT):
        pick = [curves[rng.randrange(len(curves))] for _ in curves]
        num, den, n = 0.0, 0.0, 0
        for c in pick:
            v = ic_by_curve[c]
            for _ in range(len(v)):
                j = rng.randrange(len(v))
                num += v[j]
                den += rho_fpm[c]
                n += 1
        out.append(num / den)
    out.sort()
    return out[int(0.025 * BOOT)], out[int(0.975 * BOOT)]


rng = random.Random(SEED)
report = {"source": "research/genus_ladder_scale_20261115/scale_g3.jsonl",
          "readings": {}, "per_prime": {}, "fast_cost_available": bool(fastcost)}

for p in sorted({r["p"] for r in rho}):
    G, per_step, setup, rv = ideal_group_ops(p)
    mean_steps = sum(r["steps"] for r in rv) / len(rv)
    mean_ideal = sum(math.sqrt(math.pi * inst_r[(p, r["curve_seed"])] / 4.0)
                     for r in rv) / len(rv)
    cell = {"rho_runs": len(rv), "ic_runs": len([r for r in ic if r["p"] == p]),
            "walk_ops_per_step": per_step, "setup_group_ops": setup,
            "mean_recorded_steps": mean_steps, "mean_ideal_steps": mean_ideal,
            "recorded_over_ideal": mean_steps / mean_ideal,
            "ideal_group_ops": G, "bands": {}}
    cc = law_cost(p, "cantor")
    fc = law_cost(p, "fast")
    cell["per_group_op"] = {"cantor": cc, "fast": fc,
                            "fast_source": COST_SOURCE.get(p)}
    ic_by_curve = {}
    for r in ic:
        if r["p"] == p:
            ic_by_curve.setdefault(r["curve_seed"], []).append(r)
    for band in BANDS:
        i, k = BANDS[band]
        b = {}
        rho_f = {c: G[c] * (cc[0] + i * cc[1]) for c in G}
        b["rho_cantor_ideal"] = sum(rho_f.values()) / len(rho_f)
        b["rho_cantor_recorded"] = sum(fpm(r["cantor_mul"], r["cantor_inv"], 0, 0, band)
                                       for r in rv) / len(rv)
        if fc[0] is not None:
            rho_fast = {c: G[c] * (fc[0] + i * fc[1]) for c in G}
            b["rho_fast_ideal"] = sum(rho_fast.values()) / len(rho_fast)
        ic_c = {c: [fpm(r["cantor_mul"], r["cantor_inv"], r["rel_mul"], r["la_mul"], band)
                    for r in v] for c, v in ic_by_curve.items()}
        b["ic_cantor"] = (sum(sum(v) for v in ic_c.values())
                          / sum(len(v) for v in ic_c.values()))
        if fc[0] is not None:
            # The `certify` closure calls curve.mul directly, not the routed
            # law, so its verify_ops never reach FastJ and are priced at
            # Cantor in both arms (ADDENDUM.md 8).
            ic_f = {c: [(r["group_ops"] - r.get("verify_ops", 0)) * (fc[0] + i * fc[1])
                        + r.get("verify_ops", 0) * (cc[0] + i * cc[1])
                        + r["rel_mul"] + k * r["la_mul"]
                        for r in v] for c, v in ic_by_curve.items()}
            b["ic_fast"] = (sum(sum(v) for v in ic_f.values())
                            / sum(len(v) for v in ic_f.values()))
        # readings
        b["a_cantor_cantor"] = {"ratio": b["ic_cantor"] / b["rho_cantor_ideal"]}
        b["a_cantor_cantor"].update(dict(zip(
            ("lo", "hi"), boot_ratio(ic_c, rho_f, random.Random(substream("a", p, band))))))
        b["recorded_ratio"] = b["ic_cantor"] / b["rho_cantor_recorded"]
        if fc[0] is not None:
            b["b_fastrho_cantoric"] = {"ratio": b["ic_cantor"] / b["rho_fast_ideal"]}
            b["b_fastrho_cantoric"].update(dict(zip(
                ("lo", "hi"), boot_ratio(ic_c, rho_fast, random.Random(substream("b", p, band))))))
            b["c_fast_both"] = {"ratio": b["ic_fast"] / b["rho_fast_ideal"]}
            b["c_fast_both"].update(dict(zip(
                ("lo", "hi"), boot_ratio(ic_f, rho_fast, random.Random(substream("c", p, band))))))
        cell["bands"][band] = b
    report["per_prime"][str(p)] = cell

json.dump(report, open(os.path.join(D, "reprice.json"), "w"), indent=2)

print("== step 1: exact repricing of rho at the ideal step count ==")
print("FPM_mid, genus 3.  (a) cantor/cantor  (b) fast rho / cantor IC  (c) both fast")
hdr = f"{'p':>7} {'rec s/s*':>9} {'recorded':>9} {'(a)':>22} {'(b)':>22} {'(c)':>22}"
print(hdr)
for p, c in sorted(report["per_prime"].items(), key=lambda x: int(x[0])):
    b = c["bands"]["mid"]
    def fmt(k):
        if k not in b:
            return f"{'n/a':>22}"
        v = b[k]
        return f"{v['ratio']:7.3f} [{v['lo']:.3f},{v['hi']:.3f}]".rjust(22)
    print(f"{p:>7} {c['recorded_over_ideal']:9.3f} {b['recorded_ratio']:9.3f} "
          f"{fmt('a_cantor_cantor')} {fmt('b_fastrho_cantoric')} {fmt('c_fast_both')}")
