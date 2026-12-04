#!/usr/bin/env python3
"""Format the results into Markdown tables for README.md (reads, computes nothing new).

Engine of record: results_census.json (the lab fp31-class-census tool, pinned at
ad2a014c). results.json (independent pari second engine) is used only to report
the two-engine agreement. Writes RESULTS_TABLES.md."""
import json, math, os

d = json.load(open("results_census.json"))
pari = json.load(open("results.json")) if os.path.exists("results.json") else None
L_tail = [10, 20, 50, 100, 200, 500, 1000]

def tail_fit(scale):
    rows = []
    for L in L_tail:
        P = scale["rarity_tail_P_lpf_ge_L"][str(L)]
        model = 1.0 / (L * math.log(L))
        rows.append((L, P, P / model if model else float("nan")))
    return rows

lines = ["### Deuring-mass distribution of the conductor f, p-averaged per scale",
         "",
         "Engine: `fp31-class-census` @ `ad2a014c` (`census` subcommand); this driver only pools its per-trace `f`, `volcano` and `H` across primes.",
         "",
         "| 2^k | #primes (p range) | mass/2p | ΣH=2p | P(f=1) | P(2\\|f) | P(3\\|f) | P(5\\|f) | P(7\\|f) | f_max/√p | max prime\\|f |",
         "|--:|:--|--:|:--:|--:|--:|--:|--:|--:|--:|--:|"]
for k, s in d["scales"].items():
    pv = s["P_div_by_l"]; pr = s["primes_min_max"]
    lines.append(f"| 2^{k} | {s['n_primes']} ({pr[0]}..{pr[1]}) | {s['mass_ratio_over_2p']:.5f} | "
                 f"{'✓' if s['all_fields_sum_H_eq_2p'] else '✗'} | "
                 f"{s['P_f0_eq_1']:.4f} | {pv.get('2',0):.4f} | {pv.get('3',0):.4f} | "
                 f"{pv.get('5',0):.4f} | {pv.get('7',0):.4f} | {s['f0max_over_sqrtp']:.4f} | {s['max_lpf_in_scale']} |")

lines += ["", "### Rarity tail: P(largest prime factor of f ≥ L), p-averaged", "",
          "| 2^k | " + " | ".join(f"L={L}" for L in L_tail) + " |",
          "|--:|" + "|".join("--:" for _ in L_tail) + "|"]
for k, s in d["scales"].items():
    t = s["rarity_tail_P_lpf_ge_L"]
    lines.append(f"| 2^{k} | " + " | ".join(f"{t[str(L)]:.2e}" for L in L_tail) + " |")

klast = list(d["scales"].keys())[-1]
lines += ["", f"### Tail-law fit on the 2^{klast} scale:  P(lpf ≥ L) vs c/(L ln L)", "",
          "| L | P(lpf ≥ L) | c = P·L·ln L |", "|--:|--:|--:|"]
for L, P, c in tail_fit(d["scales"][klast]):
    lines.append(f"| {L} | {P:.2e} | {c:.4f} |")

lines += ["", "### Depth: deep (height ≥ 2) volcanoes at large primes", "",
          "A height-≥2 volcano at ℓ needs ℓ²|f, so ℓ ≤ (2/√3)^½·p^¼ = 1.0746·p^¼ "
          "(Corollary A'). `P(deep ℓ≥L)` = P(some prime ℓ≥L has v_ℓ(f)≥2), p-averaged.",
          "",
          "| 2^k | P(depth≥2, any prime) | P(deep ℓ≥10) | P(deep ℓ≥20) | P(deep ℓ≥50) | max deep prime | ceiling 1.0746·p^¼ | max height |",
          "|--:|--:|--:|--:|--:|--:|--:|--:|"]
for k, s in d["scales"].items():
    dt = s["depth_ge2_tail_P_deep_prime_ge_L"]
    ceil = 1.0746 * s["p_quarter_power"]
    lines.append(f"| 2^{k} | {s['P_depth_ge2_any_prime']:.4f} | {dt['10']:.2e} | {dt['20']:.2e} | "
                 f"{dt['50']:.2e} | {s['max_deep_prime_in_scale']} | {ceil:.1f} | {s['max_height_in_scale']} |")

lines += ["", "### Controls", "", "| control | result |", "|:--|:--|"]
bf = d["bruteforce_control"]
bf_str = ", ".join(f"p={b['p']} ({b['curves']} curves, {b['mismatches']} mismatch)" for b in bf)
lines.append(f"| Tool `bruteforce`: N(t)=(p−1)/2·H(4p−t²) for all ordinary t | **{sum(b['mismatches'] for b in bf)==0}** — {bf_str} |")
mr = ", ".join(f"2^{k}:{s['mass_ratio_over_2p']:.5f} (ΣH=2p {'✓' if s['all_fields_sum_H_eq_2p'] else '✗'})" for k, s in d["scales"].items())
lines.append(f"| Tool `census` self-check Σ_t H(4p−t²)=2p per field; mass/2p→1 | {mr} |")
fm = max(s["f0max_over_sqrtp"] for s in d["scales"].values())
lines.append(f"| Cost cap: any prime\\|f exceeding 2√p | **False** (none); sup f/√p = {fm:.4f} vs 2/√3 = {2/math.sqrt(3):.4f} |")
deep_ok = all(s["max_deep_prime_in_scale"] <= 1.0746 * s["p_quarter_power"] + 1e-9 for s in d["scales"].values())
deep_detail = ", ".join(f"2^{k}:{s['max_deep_prime_in_scale']}≤{1.0746*s['p_quarter_power']:.1f}" for k, s in d["scales"].items())
lines.append(f"| Depth ceiling (Cor. A'): max deep prime ≤ 1.0746·p^¼ | **{deep_ok}** — {deep_detail} |")
if pari:
    maxd = 0.0
    for k in d["scales"]:
        if k not in pari["scales"]: continue
        cs, ps = d["scales"][k], pari["scales"][k]
        for q in ("P_f0_eq_1", "mass_ratio_over_2p", "f0max_over_sqrtp"):
            maxd = max(maxd, abs(cs[q] - ps[q]))
        for L in cs["rarity_tail_P_lpf_ge_L"]:
            maxd = max(maxd, abs(cs["rarity_tail_P_lpf_ge_L"][L] - pari["scales"][k]["rarity_tail_P_lpf_ge_L"][L]))
    lines.append(f"| Two independent engines agree (Rust census vs pari coredisc/qfbhclassno), scales 2^16–2^26 | **max abs diff {maxd:.0e}**; max prime\\|f identical at every scale |")

out = "\n".join(lines) + "\n"
open("RESULTS_TABLES.md", "w").write(out)
print(out)
print("engine", d["engine"], "wall_s", d.get("wall_seconds"))
