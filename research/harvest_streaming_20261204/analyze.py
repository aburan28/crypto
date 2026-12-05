#!/usr/bin/env python3
"""Tables for research/harvest_streaming_20261204/README.md, generated from
the result JSON files (legacy calibration rows + the new runs).

Usage: python3 research/harvest_streaming_20261204/analyze.py
"""
import json
import math
import os
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
CALIB = os.path.join(os.path.dirname(HERE), "harvest_calibration_20261204", "harvest_rows.json")

MAIN = ["m4_b33_34", "m6_b36", "m4_b36", "m6_b40", "m4_b40", "m6_b44", "m6_b44_s23", "m4_b44", "m4_b44_s2", "m4_b44_s3"]
OTHER = ["regression_stream", "regression_inmem", "legacy_u8_b36", "disp_m4", "disp_m6", "legacy_binary_b33"]


def load(name):
    p = os.path.join(HERE, name + ".json")
    if not os.path.exists(p):
        return []
    with open(p) as f:
        rows = json.load(f)
    for i, r in enumerate(rows):
        r["_i"] = i  # seed order within the file
    return rows


def fit(pts):
    """Least-squares slope of y vs x with SE and R^2; pts = [(x, y)]."""
    n = len(pts)
    if n < 2:
        return None
    mx = sum(p[0] for p in pts) / n
    my = sum(p[1] for p in pts) / n
    sxx = sum((p[0] - mx) ** 2 for p in pts)
    sxy = sum((p[0] - mx) * (p[1] - my) for p in pts)
    if sxx == 0:
        return None
    slope = sxy / sxx
    icpt = my - slope * mx
    resid = [p[1] - (icpt + slope * p[0]) for p in pts]
    sse = sum(r * r for r in resid)
    sst = sum((p[1] - my) ** 2 for p in pts)
    se = math.sqrt(sse / (n - 2) / sxx) if n > 2 and sst > 0 else float("nan")
    return slope, se, (1 - sse / sst if sst > 0 else float("nan"))


def slope_table(rows, m, lo_list):
    out = []
    rec = [r for r in rows if r["m"] == m and r["recovered"]]
    pred = 0.5 + 1.0 / (2.0 * m)
    for label, lo in lo_list:
        pts = [(float(r["bits"]), r["log2_harvest_adds"]) for r in rec if r["bits"] >= lo]
        if len({p[0] for p in pts}) < 2:
            continue
        s = fit(pts)
        out.append((label, len(pts), s[0], s[1], s[2], pred, "PASS" if abs(s[0] - pred) <= 0.03 else "FAIL"))
    return out


def per_bit(rows, m):
    d = {}
    for r in rows:
        if r["m"] == m and r["recovered"]:
            d.setdefault(r["bits"], []).append(r)
    out = []
    for b in sorted(d):
        rs = d[b]
        k = len(rs)
        out.append(dict(
            b=b, k=k,
            n=sum(r["n"] for r in rs) / k, nlo=min(r["n"] for r in rs), nhi=max(r["n"] for r in rs),
            jm=sum(r["J_multiplier"] for r in rs) / k, J=sum(r["J"] for r in rs) / k,
            la=sum(r["log2_harvest_adds"] for r in rs) / k,
            mt=sum(r["matches"] for r in rs) / k, ex=sum(r["expected_matches"] for r in rs) / k,
            pa=sum(r["relations"] for r in rs) / k,
            sm=sum(r["split_multiplicity"] for r in rs) / k,
            smf=(lambda v: sum(v) / len(v) if v else float("nan"))([r["split_multiplicity_full"] for r in rs if r["split_multiplicity_full"] is not None]),
            canc=sum(r["matches_class"]["cancelled"] for r in rs) / k,
            canc_p=sum(r["patterns_class"]["cancelled"] for r in rs) / k,
            rep_p=sum(r["patterns_class"]["repeated"] for r in rs) / k,
            full_p=sum(r["patterns_class"]["full"] for r in rs) / k,
            full_m=sum(r["matches_class"]["full"] for r in rs) / k,
            z=sum(r["match_z_iid"] for r in rs) / k, zc=sum(r["match_z_cluster"] for r in rs) / k,
            off=[r["log2_harvest_adds"] - (0.5 + 1.0 / (2.0 * m)) * math.log2(r["r"]) for r in rs],
            lr=sum(math.log2(r["r"]) for r in rs) / k,
        ))
    return out


def main():
    legacy = json.load(open(CALIB))
    data = {n: load(n) for n in MAIN + OTHER}
    new_main = [r for n in MAIN for r in data[n]]
    new_main = [r for r in new_main if "split_multiplicity" in r]
    # The regression_stream rows are field-identical to the legacy rows (see
    # compare_regression.py) and carry the new instrumentation.
    reg = data["regression_stream"]
    both = reg + new_main

    print("## Loaded rows")
    for n in MAIN + OTHER:
        rows = data[n]
        print(f"- {n}: {len(rows)} rows, recovered {sum(1 for r in rows if r['recovered'])}, "
              f"identity failures {sum(r['identity_failures'] for r in rows)}")

    print("\n## Slopes")
    for m in (4, 6):
        print(f"\n### m={m}  (predicted {0.5 + 1.0 / (2 * m):.4f}, kill band ±0.03)\n")
        print("| points | n | slope | SE | R² | Δ vs predicted | band |")
        print("|---|---|---|---|---|---|---|")
        for label, n, s, se, r2, pred, tag in slope_table(both, m, [("all b", 0), ("b>=20", 20), ("b>=24", 24), ("b>=28", 28), ("b>=31", 31), ("b>=33", 33), ("b>=36", 36)]):
            print(f"| {label} | {n} | {s:.4f} | {se:.4f} | {r2:.4f} | {s - pred:+.4f} | {tag} |")
        print("\nfit against log2 r instead of b (removes the octave-placement noise of r; predicted exponent 1/2 + 1/(2m)):\n")
        print("| points | n | slope vs log2 r | SE | R² | mean offset (bits) | band |")
        print("|---|---|---|---|---|---|---|")
        recm = [r for r in both if r["m"] == m and r["recovered"]]
        for label, lo in [("all", 0), ("b>=24", 24), ("b>=31", 31), ("b>=33", 33), ("b>=36", 36)]:
            pts = [(math.log2(r["r"]), r["log2_harvest_adds"]) for r in recm if r["bits"] >= lo]
            if len({r["bits"] for r in recm if r["bits"] >= lo}) < 2:
                continue
            s = fit(pts)
            off = [y - pred * x for x, y in pts]
            print(f"| {label} | {len(pts)} | {s[0]:.4f} | {s[1]:.4f} | {s[2]:.4f} | {sum(off) / len(off):.3f} ± {math.sqrt(sum((o - sum(off) / len(off)) ** 2 for o in off) / max(1, len(off) - 1)):.3f} | {'PASS' if abs(s[0] - pred) <= 0.03 else 'FAIL'} |")
        pb = per_bit(both, m)
        print("\nper-b means:\n")
        print("| b | seeds | n̄ (min..max) | J̄ (×mult) | mean log2 r | log2 harvest adds | offset log2(adds) − (½+1/2m)·log2 r | matches | E[iid] | patterns | mult all / full | z_iid | z_cluster |")
        print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for p in pb:
            smf = p['smf'] if not math.isnan(p['smf']) else float('nan')
            print(f"| {p['b']} | {p['k']} | {p['n']:.1f} ({p['nlo']}..{p['nhi']}) | {p['J']:.1f} (×{p['jm']:.2f}) | {p['lr']:.3f} | {p['la']:.3f} | {sum(p['off']) / p['k']:.3f} | {p['mt']:.0f} | {p['ex']:.0f} | {p['pa']:.0f} | {p['sm']:.3f} / {smf:.3f} | {p['z']:+.2f} | {p['zc']:+.2f} |")
        print("\nconsecutive-b increments of the per-b mean (bits per bit):\n")
        for i in range(1, len(pb)):
            d = (pb[i]["la"] - pb[i - 1]["la"]) / (pb[i]["b"] - pb[i - 1]["b"])
            print(f"- {pb[i - 1]['b']}→{pb[i]['b']}: {d:.4f}")

    print("\n## Closed-form accounting check: enum_adds vs enumeration node count")
    print("| m | runs | max \\|log2(measured) − log2(model)\\| | model | asymptotic form |")
    print("|---|---|---|---|---|")
    for m, name in ((4, "3n(n−1)J + 3n²"), (6, "12·C(n,3)·J + 3n + 6·C(n,2) + 12·C(n,3)")):
        rs = [r for r in both if r["m"] == m and r["recovered"]]
        worst = 0.0
        for r in rs:
            n, J = r["n"], r["J"]
            if m == 4:
                model = 3 * n * (n - 1) * J + 3 * n * n
            else:
                c2, c3 = n * (n - 1) // 2, n * (n - 1) * (n - 2) // 6
                model = 12 * c3 * J + 3 * n + 6 * c2 + 12 * c3
            worst = max(worst, abs(math.log2(r["enum_adds"]) - math.log2(model)))
        asym = "6·r^(5/8)  (J = 2·r^(1/8))" if m == 4 else "8·r^(7/12)  (J = 4·r^(1/12))"
        print(f"| {m} | {len(rs)} | {worst:.5f} bit | {name} | {asym} |")
    print("\nNode count = 3·2^(h−1)·C(n,h)·J leaves + internal nodes, with n = ⌈r^(1/m)⌉ and J = μ·⌈r^(1/(2m))⌉ (μ = the adaptive multiplier). Normalized constant harvest_adds / r^(½+1/(2m)), per b (mean over seeds; → 3μ2^(h−1)/h!):")
    # asymptotic constant: harvest_adds / r^(1/2+1/(2m)) for the m=4, m=6 rows
    for m in (4, 6):
        rs = sorted([r for r in both if r["m"] == m and r["recovered"]], key=lambda r: r["bits"])
        print(f"- m={m}: harvest_adds / r^(½+1/(2m)) per b: " + ", ".join(
            f"b={b}:{sum(2 ** (r['log2_harvest_adds'] - (0.5 + 1.0 / (2 * m)) * math.log2(r['r'])) for r in rs if r['bits'] == b) / sum(1 for r in rs if r['bits'] == b):.3f}" for b in sorted({r['bits'] for r in rs})))

    print("\n## Main run table")
    print("| b | m | n | J (×mult) | \\|A\\|+\\|B\\| | matches | E[iid] | z_iid | z_cluster | patterns | mult all/full | cancelled matches / patterns | cov raw/eff | id-fail | rank | rec | max bucket entries | peak RSS MB | disk MB | wall s |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in sorted(new_main, key=lambda r: (r["m"], r["bits"], r["_i"])):
        smf = r["split_multiplicity_full"] if r["split_multiplicity_full"] is not None else float("nan")
        print(f"| {r['bits']} | {r['m']} | {r['n']} | {r['J']} (×{r['J_multiplier']}) | {r['total_entries']/1e6:.2f}M | {r['matches']} | {r['expected_matches']:.0f} | {r['match_z_iid']:+.2f} | {r['match_z_cluster']:+.2f} | {r['relations']} | {r['split_multiplicity']:.3f}/{smf:.3f} | {r['matches_class']['cancelled']} / {r['patterns_class']['cancelled']} | {r['columns_covered']}/{r['columns_covered_effective']} | {r['identity_failures']} | {r['rank']}/{r['unknowns']} | {'Y' if r['recovered'] else 'N'} | {r['max_bucket_entries']/1e3:.0f}k | {r['peak_rss_bytes']/1e6:.0f} | {r['disk_bytes']/1e6:.0f} | {r['seconds']:.0f} |")

    print("\n## Multiplicity law")
    print("| m | b | n̄ | full patterns | full matches | mult full | theory c_m | all-pattern mult | repeated / cancelled patterns | shared-index fraction theory |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for m in (4, 6):
        new_by_b = {}
        for r in both:
            if r["m"] == m:
                new_by_b.setdefault(r["bits"], []).append(r)
        for p in per_bit(both, m):
            rs = new_by_b.get(p["b"])
            if not rs:
                print(f"| {m} | {p['b']} | {p['n']:.1f} | – | – | – | {0.5 + 0.5 / m:.0f} | – | – | – |")
                continue
            theory = rs[0]["split_multiplicity_theory"]
            sif = rs[0]["shared_index_fraction_theory"]
            k = len(rs)
            print(f"| {m} | {p['b']} | {p['n']:.1f} | {p['full_p']:.0f} | {p['full_m']:.0f} | {p['smf']:.3f} | {theory:.3f} | {p['sm']:.3f} | {p['rep_p']:.1f} / {p['canc_p']:.1f} | {sif:.4f} |" if not math.isnan(p['smf']) else f"| {m} | {p['b']} | {p['n']:.1f} | 0 | 0 | – | {theory:.3f} | {p['sm']:.3f} | {p['rep_p']:.1f} / {p['canc_p']:.1f} | {sif:.4f} |")
    print("\nmultiplicity histogram of full patterns (matches per pattern → share of patterns), new runs; theory = share of reachable sign patterns with that multiplicity:\n")
    for m, los in ((4, [(16, 31), (33, 49)]), (6, [(16, 31), (36, 49)])):
        h = m // 2
        theory = {}
        for e in range(2 ** m):
            mult = sum(1 for S in combinations(range(m), h) if (e >> S[0]) & 1 == 0)
            if mult > 0:
                theory[mult] = theory.get(mult, 0) + 1
        tt = sum(theory.values())
        for lo, hi in los:
            agg, tot = {}, 0
            for r in new_main:
                if r["m"] == m and lo <= r["bits"] <= hi:
                    for mult, cnt in r["mult_histogram_full"]:
                        agg[mult] = agg.get(mult, 0) + cnt
                        tot += cnt
            if tot == 0:
                continue
            print(f"- m={m}, b∈[{lo},{hi}], {tot} full patterns: " + ", ".join(
                f"{k}: {v / tot:.1%} (th. {theory.get(k, 0) / tt:.1%})" for k, v in sorted(agg.items())))
        c = theory and sum(k * v for k, v in theory.items()) / tt
        print(f"- m={m}: theory c_m = {c:.4f}; variance inflation of a full-pattern cluster E[w²]/E[w] = {sum(k * k * v for k, v in theory.items()) / tt / c:.2f}")

    print("\n## Dispersion")
    allrec = [r for r in both if r["recovered"]]
    newrec = [r for r in new_main if r["recovered"]]
    dev = sum(r["matches"] - r["expected_matches"] for r in allrec)
    var = sum(r["expected_matches"] for r in allrec)
    zs = [r["match_z_iid"] for r in allrec]
    zc = [r["match_z_cluster"] for r in newrec]
    print(f"- pooled over {len(allrec)} recovered runs (legacy 30 + new {len(newrec)}): Σ(matches−E) = {dev:+.0f}, z_iid = {dev / math.sqrt(var):+.2f}, ratio {dev / var:+.3%}")
    d30 = sum(r["matches"] - r["expected_matches"] for r in allrec if r["bits"] <= 31)
    v30 = sum(r["expected_matches"] for r in allrec if r["bits"] <= 31)
    print(f"- legacy range b ≤ 31 (30 runs): Σ(matches−E) = {d30:+.0f}, z_iid = {d30 / math.sqrt(v30):+.2f}, ratio {d30 / v30:+.3%}")
    dn = sum(r["matches"] - r["expected_matches"] for r in newrec)
    vn = sum(r["expected_matches"] for r in newrec)
    print(f"- new runs b ≥ 33 ({len(newrec)} runs): Σ(matches−E) = {dn:+.0f}, z_iid = {dn / math.sqrt(vn):+.2f}, z_cluster = {dn / math.sqrt(sum(r['cluster_sq_sum'] for r in newrec)):+.2f}, ratio {dn / vn:+.3%}")
    print(f"- mean z_iid² over all recovered runs: {sum(z * z for z in zs) / len(zs):.2f} (1.0 if iid); |z_iid| > 3 in {sum(1 for z in zs if abs(z) > 3)} of {len(zs)} runs")
    print(f"- mean z_cluster² over new recovered runs: {sum(z * z for z in zc) / len(zc):.2f}")
    reg = [r for r in data["regression_stream"] if r["recovered"]]
    for m in (4, 6):
        rs = [r for r in reg if r["m"] == m]
        print(f"- b ≤ 31, m={m} ({len(rs)} runs): mean z_iid² = {sum(r['match_z_iid'] ** 2 for r in rs) / len(rs):.2f}, mean z_cluster² = {sum(r['match_z_cluster'] ** 2 for r in rs) / len(rs):.2f}")
    top = sorted(allrec, key=lambda r: -(r["matches"] - r["expected_matches"]))[:3]
    rest = [r for r in allrec if r not in top]
    dr = sum(r["matches"] - r["expected_matches"] for r in rest)
    vr = sum(r["expected_matches"] for r in rest)
    print("- top-3 positive contributors: " + "; ".join(f"b={r['bits']} m={r['m']} {r['matches'] - r['expected_matches']:+.0f} (cancelled matches {r['matches_class']['cancelled']})" for r in top))
    print(f"- post-hoc, without those three: z_iid = {dr / math.sqrt(vr):+.2f}, ratio {dr / vr:+.3%} over {len(rest)} runs")
    for n in ("disp_m4", "disp_m6"):
        for r in data[n]:
            bt = r["batches"]
            ms = [x["matches"] for x in bt["rows"]]
            cs = sum(x["cluster_sq_sum"] for x in bt["rows"]) / bt["count"]
            print(f"- batches b={r['bits']} m={r['m']} n={r['n']} J={r['J']}: {bt['count']} batches, mean {bt['mean']:.1f}, sd {bt['sd']:.1f}, var/mean {bt['var_over_mean']:.2f} "
                  f"(iid 1.00), E={r['expected_matches']:.1f}, mean Σw²/E={cs / r['expected_matches']:.2f}, min/max matches {min(ms)}/{max(ms)}, mean patterns {sum(x['patterns'] for x in bt['rows']) / bt['count']:.1f}, id-fail {sum(x['identity_failures'] for x in bt['rows'])}")

    print("\n## Legacy-u8 reproduction")
    for r in data["legacy_binary_b33"]:
        print(f"- unmodified binary, b={r['bits']} m={r['m']} n={r['n']} J={r['J']} (×{r['J_multiplier']}): |A|={r['list_a']} |B|={r['list_b']}, matches {r['matches']} (E {r['expected_matches']:.0f}), identity failures {r['identity_failures']}, patterns {r['relations']}, rank {r['failure']}, recovered {r['recovered']}, {r['seconds']:.0f} s")
    for r in data["legacy_u8_b36"]:
        print(f"- --legacy-u8-index, b={r['bits']} m={r['m']} n={r['n']} J={r['J']} (×{r['J_multiplier']}): |A|={r['list_a']} |B|={r['list_b']}, matches {r['matches']} (E {r['expected_matches']:.0f}), identity failures {r['identity_failures']}, patterns {r['relations']}, raw coverage {r['columns_covered']}/{r['n']}, rank {r['rank']}/{r['unknowns']}, recovered {r['recovered']}, failure='{r['failure']}', max bucket {r['max_bucket_entries']}, peak RSS {r['peak_rss_bytes'] / 1e6:.0f} MB, disk {r['disk_bytes'] / 1e9:.1f} GB, {r['seconds']:.0f} s")
        for a in r["attempts"]:
            print(f"  - ×{a['J_multiplier']} J={a['J']}: matches {a['matches']}, id-fail {a['identity_failures']}, patterns {a['patterns']}, raw coverage {a['columns_covered']}/{r['n']}")

    print("\n## b=36/40/44 attempts (per-J-multiplier detail)")
    for r in sorted(new_main, key=lambda r: (r["m"], r["bits"], r["_i"])):
        if r["bits"] < 36:
            continue
        print(f"- b={r['bits']} m={r['m']} n={r['n']} seed-secret {r['secret']}: " + "; ".join(
            f"×{a['J_multiplier']} J={a['J']}: {a['matches']} matches, {a['patterns']} patterns, mult {a['split_multiplicity']:.3f} (full {a['split_multiplicity_full']:.3f}), cov {a['columns_covered']}/{r['n']}, id-fail {a['identity_failures']}, enum {a['enum_adds']}" for a in r["attempts"]))


if __name__ == "__main__":
    main()
