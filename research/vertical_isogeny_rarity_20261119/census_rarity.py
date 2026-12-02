#!/usr/bin/env python3
"""Rarity of a large-prime vertical direction, driven by the lab census engine.

Engine of record: isogeny-labs/crypto
  research/fp31_whole_field_census_20261111/tool  (fp31-class-census)
  pinned at commit ad2a014c0022cf000845014499a9649b6c2cef2d.

That tool does ALL the number theory per field: for each Frobenius trace t it
emits the isogeny class's order, the Frobenius conductor `f` with D = f^2 * D_K,
the volcano strata (`volcano` = factorisation of f), and the exact Hurwitz class
number H(4p - t^2) = class count (as H_num/H_den), and it self-checks
Sum_t H = 2p ("sum_H_equals_2p") and the brute-force identity
N(t) = (p-1)/2 * H ("bruteforce", 0 mismatches).

This driver adds only the study-specific analysis the tool does not: it runs
`census` over a FAMILY of primes per scale and POOLS the Deuring mass, because
single-field conductor densities swing with the splitting of each ell. No number
theory is done here -- every f, volcano and H comes from the Rust tool.

Usage: census_rarity.py --bin PATH_TO_fp31-class-census [--quick]
Writes results_census.json.
"""
import json, math, os, subprocess, sys, tempfile, time
from collections import defaultdict

def census_rows(binpath, p, tmp):
    out = os.path.join(tmp, f"c{p}.jsonl")
    r = subprocess.run([binpath, "census", "--p", str(p), "--out", out],
                       capture_output=True, text=True)
    hdr = json.loads(r.stdout.strip().splitlines()[0])
    rows = [json.loads(l) for l in open(out) if l.strip()]
    os.remove(out)
    return hdr, rows

def study_prime(binpath, p, tmp):
    hdr, rows = census_rows(binpath, p, tmp)
    mass = 0.0; mass_f0_1 = 0.0
    div_by = defaultdict(float); lpf_mass = defaultdict(float)
    max_lpf = 1; f0_max = 1
    # depth (v_l(f) >= 2 = volcano height >= 2 at prime l):
    mass_depth_ge2 = 0.0            # any prime with height >= 2
    deep_lpf_mass = defaultdict(float)  # largest prime l with v_l(f) >= 2 -> mass
    max_deep_prime = 1; max_height = 1
    for x in rows:
        if x["supersingular"]:
            continue
        H = x["H_num"] / x["H_den"]            # exact class count, from the tool
        f = x["f"]
        mass += H
        vol = x.get("volcano", {})             # {prime: exponent} = v_l(f) per prime
        if f == 1 or not vol:
            mass_f0_1 += H
            lpf_mass[1] += H
            continue
        primes = [int(q) for q in vol.keys()]
        lpf = max(primes)
        lpf_mass[lpf] += H
        if lpf > max_lpf: max_lpf = lpf
        if f > f0_max: f0_max = f
        for q in primes:
            div_by[q] += H
        deep_primes = [int(q) for q, e in vol.items() if int(e) >= 2]
        if deep_primes:
            mass_depth_ge2 += H
            dlpf = max(deep_primes)
            deep_lpf_mass[dlpf] += H
            if dlpf > max_deep_prime: max_deep_prime = dlpf
        h = max(int(e) for e in vol.values())
        if h > max_height: max_height = h
    return {
        "p": p, "mass": mass, "mass_f0_1": mass_f0_1,
        "div_by": {str(k): v for k, v in div_by.items()},
        "lpf_mass": {str(k): v for k, v in lpf_mass.items()},
        "max_lpf": max_lpf, "f0_max": f0_max,
        "sqrt_p": math.sqrt(p),
        "sum_H_equals_2p": hdr.get("sum_H_equals_2p"),
        "mass_depth_ge2": mass_depth_ge2,
        "deep_lpf_mass": {str(k): v for k, v in deep_lpf_mass.items()},
        "max_deep_prime": max_deep_prime, "max_height": max_height,
    }

def primes_below(bound, count):
    # simple deterministic: largest `count` primes < bound (trial division ok here)
    def isp(n):
        if n < 2: return False
        if n % 2 == 0: return n == 2
        i = 3
        while i * i <= n:
            if n % i == 0: return False
            i += 2
        return True
    ps = []; x = bound - 1
    while len(ps) < count:
        if isp(x): ps.append(x)
        x -= 1
    return sorted(ps)

def aggregate(per_p):
    tot = sum(r["mass"] for r in per_p)
    div = defaultdict(float); lpf = defaultdict(float)
    for r in per_p:
        for k, v in r["div_by"].items(): div[int(k)] += v
        for k, v in r["lpf_mass"].items(): lpf[int(k)] += v
    Ls = [5, 7, 10, 13, 20, 30, 50, 70, 100, 150, 200, 300, 500, 1000]
    tail = {L: sum(w for k, w in lpf.items() if k >= L) / tot for L in Ls}
    deep = defaultdict(float)
    for r in per_p:
        for k, v in r["deep_lpf_mass"].items():
            deep[int(k)] += v
    depth_tail = {L: sum(w for k, w in deep.items() if k >= L) / tot for L in Ls}
    return {
        "n_primes": len(per_p),
        "pooled_mass": tot,
        "mass_ratio_over_2p": tot / (2 * sum(r["p"] for r in per_p)),
        "all_fields_sum_H_eq_2p": all(r["sum_H_equals_2p"] for r in per_p),
        "P_f0_eq_1": sum(r["mass_f0_1"] for r in per_p) / tot,
        "P_div_by_l": {str(l): div[l] / tot for l in sorted(div)},
        "rarity_tail_P_lpf_ge_L": {str(k): v for k, v in tail.items()},
        "max_lpf_in_scale": max(r["max_lpf"] for r in per_p),
        "f0max_over_sqrtp": max(r["f0_max"] / r["sqrt_p"] for r in per_p),
        "P_depth_ge2_any_prime": sum(r["mass_depth_ge2"] for r in per_p) / tot,
        "depth_ge2_tail_P_deep_prime_ge_L": {str(k): v for k, v in depth_tail.items()},
        "max_deep_prime_in_scale": max(r["max_deep_prime"] for r in per_p),
        "max_height_in_scale": max(r["max_height"] for r in per_p),
        "p_quarter_power": max(r["p"] for r in per_p) ** 0.25,
    }

def main():
    binpath = None
    for i, a in enumerate(sys.argv):
        if a == "--bin": binpath = sys.argv[i + 1]
    if not binpath or not os.path.exists(binpath):
        sys.exit("need --bin PATH to fp31-class-census")
    # The tool's exact h(D_K) step is O(sqrt|D_K|) per trace, so full-field
    # census past ~2^26 is costly; 2^16..2^26 (64-prime backbone) is the
    # engine-of-record ladder. The pari second engine extends one further
    # octave (2^28) in results.json for completeness.
    scales = [(16, 64), (20, 64), (24, 64), (26, 16)]
    if "--quick" in sys.argv:
        scales = [(16, 32), (20, 16), (24, 8)]
    t0 = time.time()
    out = {"engine": "fp31-class-census @ ad2a014c", "scales": {}}
    with tempfile.TemporaryDirectory() as tmp:
        # built-in bruteforce control at a few small primes
        bf = []
        for p in (101, 103, 211):
            r = subprocess.run([binpath, "bruteforce", "--p", str(p)],
                               capture_output=True, text=True)
            bf.append(json.loads(r.stdout.strip().splitlines()[-1]))
        out["bruteforce_control"] = bf
        for c in bf:
            print(f"[bruteforce p={c['p']}] curves={c['curves']} mismatches={c['mismatches']}", flush=True)
        for k, n in scales:
            ps = primes_below(1 << k, n)
            per_p = [study_prime(binpath, p, tmp) for p in ps]
            agg = aggregate(per_p); agg["log2_bound"] = k; agg["primes_min_max"] = [ps[0], ps[-1]]
            out["scales"][str(k)] = agg
            print(f"[2^{k}] n={n} [{ps[0]}..{ps[-1]}] massrat={agg['mass_ratio_over_2p']:.5f} "
                  f"P(f=1)={agg['P_f0_eq_1']:.4f} P(lpf>=100)={agg['rarity_tail_P_lpf_ge_L']['100']:.2e} "
                  f"P(depth>=2 any)={agg['P_depth_ge2_any_prime']:.4f} "
                  f"P(deep l>=20)={agg['depth_ge2_tail_P_deep_prime_ge_L']['20']:.2e} "
                  f"maxdeepP={agg['max_deep_prime_in_scale']} (p^.25={agg['p_quarter_power']:.0f}) "
                  f"maxht={agg['max_height_in_scale']}", flush=True)
    out["wall_seconds"] = round(time.time() - t0, 1)
    json.dump(out, open("results_census.json", "w"), indent=2)
    print("wrote results_census.json in", out["wall_seconds"], "s")

if __name__ == "__main__":
    main()
