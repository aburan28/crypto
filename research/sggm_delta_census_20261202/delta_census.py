#!/usr/bin/env python3
"""T23 SGGM delta-census over the committed IC relation records.

For every IC arm on the board (docs/ic/leaderboard.json, tables A-C) and the
records those rows cite, compute

    delta_hat = decomposing trials / sampled trials      (Wilson 95% interval)

and print 1/delta beside sqrt(r) and the matched rho cost, following
Corrigan-Gibbs, Henzinger, Wu (ePrint 2026/384, Thm 3.2):
constant success needs T = Omega(min(sqrt q, 1/delta)).

An arm is flagged "in-model dominated by rho" when 1/delta > sqrt(r): its
structure is then too sparse for the SGGM to permit any sub-sqrt(q) algorithm
that uses it. The robust flag uses the Wilson upper end of delta.

Caveat carried in every output: the lab could not extract 2026/384's EC
statement (research/lit2026_w3_ggm_audit_20261011/README.md, "Gap, stated");
the mapping "decomposition oracle = partial star operation" is the lab's own
derivation, not a theorem of the paper.

Reads only committed JSON; draws no randomness; writes delta_census.json and
delta_census.md next to itself (or to --out).

Usage: python3 delta_census.py [--repo /path/to/crypto] [--out DIR]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from math import comb

Z95 = 1.959963984540054
CAVEAT = (
    "The EC statement of ePrint 2026/384 could not be extracted "
    "(research/lit2026_w3_ggm_audit_20261011/README.md, 'Gap, stated'). "
    "Reading an m-term decomposition oracle as the paper's partial operation "
    "is the lab's derivation; unique factorization fails for EC sums. Every "
    "number here is [pcc:unverified]."
)


def wilson(k: int, n: int, z: float = Z95):
    if n <= 0:
        return None
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, centre - half), min(1.0, centre + half)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def inv(x):
    return math.inf if not x else 1.0 / x


def classify(delta_hat, ci, sqrt_r):
    """Flags: point estimate and robust (Wilson-upper) versions."""
    if delta_hat is None:
        return {"flag_point": None, "flag_robust": None, "verdict": "no records"}
    fp = inv(delta_hat) > sqrt_r
    fr = inv(ci[1]) > sqrt_r if ci else None
    if fr:
        v = "dominated by rho in-model (robust)"
    elif fp:
        v = "dominated by rho in-model (point estimate only)"
    else:
        v = "not bound: 1/delta << sqrt(r); SGGM permits sub-rho"
    return {"flag_point": fp, "flag_robust": fr, "verdict": v}


def row_common(row, recipe):
    log2_r = row["log2_r"]
    sqrt_r = 2 ** (log2_r / 2)
    rho_gae = row["reference_s"] * sqrt_r  # S = GAE / sqrt(r) (per target)
    return {
        "table": {"prime": "B", "char2": "B", "koblitz": "A", "koblitz_batch": "C"}[row["regime"]],
        "regime": row["regime"],
        "slug": row["slug"],
        "variant": recipe["variant"],
        "label": recipe.get("label"),
        "m": recipe.get("m"),
        "columns": recipe.get("columns"),
        "base_points": recipe.get("base_points"),
        "log2_r": log2_r,
        "sqrt_r": sqrt_r,
        "rho_reference": row["reference"],
        "rho_gae_per_target": rho_gae,
        "ic_ratio_rho": recipe.get("ratio_rho"),
        "ic_gae_per_target": (recipe.get("s") or 0) * sqrt_r,
    }


def finish(rec, k, n, delta_count=None, note=""):
    rec["successes"] = k
    rec["trials"] = n
    if n:
        d = k / n
        ci = wilson(k, n)
        rec["delta_hat"] = d
        rec["delta_ci95"] = list(ci)
        rec["inv_delta"] = inv(d)
        rec["inv_delta_ci95"] = [inv(ci[1]), inv(ci[0])]
        rec["log2_inv_delta"] = math.log2(inv(d)) if d else math.inf
        cols = rec.get("columns") or 0
        # Thm 4.2 shape: IC needs about k/gamma queries (k = factor-base size)
        rec["columns_over_delta"] = cols * inv(d) if cols else None
    else:
        d, ci = None, None
        rec["delta_hat"] = None
    rec["log2_sqrt_r"] = rec["log2_r"] / 2
    rec["sggm_floor"] = min(rec["sqrt_r"], rec.get("inv_delta", math.inf))
    rec["delta_counting"] = delta_count
    rec["note"] = note
    rec.update(classify(d, ci, rec["sqrt_r"]))
    return rec


def exact_bound(rec, a, m):
    """Second, record-only delta: the round-5 exact ceiling (fraction of subgroup
    targets that are m-sums of the base, class-cancelling multisets counted by
    ic_boundary::ExactCeiling) plus every j-sum with j < m as an upper bound on the
    star inputs. No sampling; tighter than the c = h capacity bound."""
    if a.get("ceil") is None or not a.get("signed_points") or not m:
        return
    B, r = a["signed_points"], a["r"]
    inputs = sum(comb(B + j - 1, j) for j in range(1, m)) / r
    d = min(1.0, a["ceil"] + inputs)
    A = a.get("A") or 2
    rec["delta_exact_upper"] = d
    rec["inv_delta_exact_upper"] = inv(d)
    rec["flag_exact"] = inv(d) > rec["sqrt_r"]
    rec["flag_exact_aut"] = inv(d) > math.sqrt(r / A)            # min(sqrt(r/A), 1/delta)
    rec["flag_exact_aut_weak"] = inv(A * d) > math.sqrt(r / A)   # min(sqrt(r/A), 1/(A delta))
    rec["A"] = A


def census(repo):
    lb_path = os.path.join(repo, "docs/ic/leaderboard.json")
    lb = json.load(open(lb_path))
    inputs = {"docs/ic/leaderboard.json": sha256(lb_path)}
    rows, lacking = [], []

    # round-5 ledger: exact integer trials/relations per seed, and exact ceiling
    r5_rel = "docs/ic/runs/ic-boundary-ledger-round5-2026-09-22.json"
    r5 = json.load(open(os.path.join(repo, r5_rel)))
    inputs[r5_rel] = sha256(os.path.join(repo, r5_rel))
    r5_by_r = {}
    for inst in r5["ledger"]["instances"]:
        agg = {}
        for v in inst["variants"]:
            nat = v["relations"]["native"]
            a = agg.setdefault(v["name"], {"trials": 0, "rel": 0, "reps": 0,
                                           "ceil": v.get("decomposition_probability_ceiling_exact"),
                                           "signed_points": v.get("signed_points"), "summands": v.get("summands"),
                                           "r": inst["r"], "A": inst.get("automorphisms_generic", 2)})
            a["trials"] += nat["trials"]
            a["rel"] += nat["relations"]
            a["reps"] += 1
        r5_by_r[round(inst["log2_r"], 6), inst["regime"]] = (inst, agg)

    v9_rel = "research/ic_tool_program/rule/v9/analysis.json"
    v9 = json.load(open(os.path.join(repo, v9_rel)))
    inputs[v9_rel] = sha256(os.path.join(repo, v9_rel))
    v9_by = {s["curve"]: s for s in v9["sizes"]}

    for row in lb["board"]:
        reg = row["regime"]
        for rc in row["recipes"]:
            base = row_common(row, rc)
            if reg in ("prime", "char2"):
                key = (round(row["log2_r"], 6), reg)
                hit = r5_by_r.get(key)
                if hit is None:  # fall back to log2 match within tolerance
                    for (lr, rg), val in r5_by_r.items():
                        if rg == reg and abs(lr - row["log2_r"]) < 1e-6:
                            hit = val
                if hit and rc["variant"] in hit[1]:
                    a = hit[1][rc["variant"]]
                    # consistency against the board's per-repetition means
                    ok = (abs(a["trials"] / a["reps"] - rc["trials"]) < 1e-6
                          and abs(a["rel"] / a["reps"] - rc["relations"]) < 1e-6)
                    note = (f"round-5 ledger, {a['reps']} seeds summed; board means "
                            f"{'match' if ok else 'DO NOT MATCH'}; targets={rc.get('targets')}"
                            + ("; walked targets are serially dependent, Wilson is nominal"
                               if rc.get("targets") == "walk" else ""))
                    base["source"] = r5_rel
                    base["board_means_match"] = ok
                    rec = finish(base, a["rel"], a["trials"], a["ceil"], note)
                    exact_bound(rec, a, rc.get("m"))
                    rows.append(rec)
                else:
                    reps = rc.get("repetitions") or 1
                    k = round(rc["relations"] * reps)
                    n = round(rc["trials"] * reps)
                    base["source"] = "docs/ic/leaderboard.json (means x repetitions)"
                    rows.append(finish(base, k, n, None, "ledger instance not found; reconstructed"))
            elif reg == "koblitz_batch":
                # collection density: relations per aimed collection trial
                b1 = dict(base)
                b1["kind"] = "collection (aimed draws; conditional density, not uniform)"
                b1["source"] = row.get("source")
                fb, m = rc["base_points"], rc["m"]
                rows.append(finish(b1, int(rc["relations"]), int(rc["trials"]),
                                   min(1.0, comb(fb + m - 1, m) / 2 ** row["log2_r"]),
                                   "aimed collection; counting = C(|F|+m-1,m)/r, naive"))
                # descent density: targets / descent trials (32 targets)
                b2 = dict(base)
                b2["variant"] = rc["variant"] + "#descent"
                b2["kind"] = "target descent (randomised target, uniform-like)"
                b2["source"] = row.get("source")
                t = row["targets"]
                n = round(rc["descent_trials_per_target"] * t)
                ds = rc["descent_summands"]
                rows.append(finish(b2, t, n, min(1.0, comb(fb + ds - 1, ds) / 2 ** row["log2_r"]),
                                   f"{t} targets, geometric stopping (one success per target); "
                                   f"counting = C(|F|+{ds}-1,{ds})/r, naive"))
            elif reg == "koblitz":
                s = v9_by.get(row["slug"])
                base["source"] = v9_rel
                base["kind"] = "target descent, one target per process"
                if s is None or s["diagnostics"].get("online_trials_mean") is None:
                    lacking.append({"slug": row["slug"], "variant": rc["variant"],
                                    "why": "no online trial count in the cited analysis"})
                    rows.append(finish(base, 0, 0, None, "no records"))
                    continue
                t = s["rows"]["R1"]
                n = round(s["diagnostics"]["online_trials_mean"] * t)
                fb, ds = rc["base_points"], rc["descent_summands"]
                rows.append(finish(base, t, n, min(1.0, comb(fb + ds - 1, ds) / s["r"]),
                                   f"R1 = {t} targets, online_trials_mean; geometric stopping; "
                                   f"counting = C(|F|+{ds}-1,{ds})/r, naive"))

    # board-adjacent: algebraic m=2 linear ladder (cited by the leaderboard)
    al = lb.get("algebraic_ladder")
    ladder = []
    if al:
        for rg in al["rungs"]:
            n_, d_ = rg["n"], rg["d"]
            dm = 2.0 ** (2 * d_ - n_ - 2)
            ladder.append({"n": n_, "a": rg["a"], "d": d_, "log2_r": rg["log2_r"],
                           "mean_ic_trials_per_solve": rg["mean_ic_trials"],
                           "delta_model": dm, "log2_inv_delta_model": -math.log2(dm),
                           "log2_sqrt_r": rg["log2_r"] / 2,
                           "log2_trials_per_solve": math.log2(rg["mean_ic_trials"]),
                           "flag_model": (1 / dm) > 2 ** (rg["log2_r"] / 2)})
        lacking.append({"slug": "algebraic_ladder (" + al["source"] + ")",
                        "variant": "linear m=2 IC",
                        "why": "records give trials per solve but no relation count; delta shown is the "
                               "report's model 2^(2d-n-2), not a measurement"})

    # sections with relation fields but no trial denominators
    for sec in ["f4_fp_ic_component", "jv_cover_linear_stage_component", "postgb_linear_stage_component",
                "quartic_polynomial_component", "quartic_thin_component", "quartic_dense_component",
                "ghs_weak_n4_component", "ghs_weak_relstage_component", "conductor_gap_count_diagnostic",
                "f6_small_cold_diagnostic", "native_tournament_pilot"]:
        if sec in lb:
            lacking.append({"slug": sec, "variant": "(component/diagnostic section)",
                            "why": "relation counts without a sampled-target denominator in leaderboard.json; "
                                   "no table A-C row; not censused"})
    if "n83_image_closed_degree2_diagnostic" in lb:
        lacking.append({"slug": "n83_image_closed_degree2_diagnostic", "variant": "image-closed fiber",
                        "why": "useful_relation_probability = 0 recorded (structural rejection): delta = 0, "
                               "1/delta = inf > sqrt(r); trivially flagged, no sampled denominator"})
    return {"schema": "sggm-delta-census/v1", "caveat": CAVEAT, "inputs_sha256": inputs,
            "bound": "T = Omega(min(sqrt q, 1/delta)) (ePrint 2026/384 Thm 3.2 as transcribed in the W3 audit)",
            "flag_rule": "flag if 1/delta > sqrt(r); robust flag uses the Wilson-upper delta",
            "rows": rows, "algebraic_ladder": ladder, "lacking_records": lacking}


def fmt(x, d=3):
    if x is None:
        return "-"
    if isinstance(x, float) and math.isinf(x):
        return "inf"
    if isinstance(x, float):
        if x == 0:
            return "0"
        if abs(x) >= 1e4 or abs(x) < 1e-3:
            return f"{x:.{d-1}e}"
        return f"{x:.{d}g}"
    return str(x)


def markdown(c):
    L = ["# SGGM delta-census (T23)", "", "[pcc:unverified] for every number below.", "",
         "Caveat: " + c["caveat"], "",
         "| tbl | curve | arm | m | cols | succ/trials | delta (95% Wilson) | 1/delta | log2 1/delta | log2 sqrt r | "
         "cols/delta | matched rho GAE/target | IC/rho | delta_count | flag |",
         "|:--|:--|:--|--:|--:|--:|:--|--:|--:|--:|--:|--:|--:|--:|:--|"]
    for r in c["rows"]:
        ci = r.get("delta_ci95")
        L.append("| {} | {} | {} | {} | {} | {}/{} | {} [{}, {}] | {} | {} | {:.2f} | {} | {} | {} | {} | {} |".format(
            r["table"], r["slug"], r["variant"], r.get("m") or "-", r.get("columns") or "-",
            r["successes"], r["trials"], fmt(r.get("delta_hat")), fmt(ci[0]) if ci else "-",
            fmt(ci[1]) if ci else "-", fmt(r.get("inv_delta")),
            fmt(r.get("log2_inv_delta")), r["log2_sqrt_r"], fmt(r.get("columns_over_delta")),
            fmt(r["rho_gae_per_target"]), fmt(r.get("ic_ratio_rho")), fmt(r.get("delta_counting")),
            "ROBUST" if r.get("flag_robust") else ("point" if r.get("flag_point") else "no")))
    if c["algebraic_ladder"]:
        L += ["", "## Algebraic m = 2 linear ladder (model delta; no relation counts in the records)", "",
              "| n | a | d | log2 r | log2 trials/solve | delta_model = 2^(2d-n-2) | log2 1/delta | log2 sqrt r | flag |",
              "|--:|--:|--:|--:|--:|--:|--:|--:|:--|"]
        for g in c["algebraic_ladder"]:
            L.append(f"| {g['n']} | {g['a']} | {g['d']} | {g['log2_r']:.2f} | {g['log2_trials_per_solve']:.2f} | "
                     f"{fmt(g['delta_model'])} | {g['log2_inv_delta_model']:.1f} | {g['log2_sqrt_r']:.2f} | "
                     f"{'yes' if g['flag_model'] else 'no'} |")
    L += ["", "## Rows and sections lacking the records needed", ""]
    for x in c["lacking_records"]:
        L.append(f"- `{x['slug']}` ({x['variant']}): {x['why']}")
    n = len(c["rows"])
    fl = sum(1 for r in c["rows"] if r.get("flag_point"))
    flr = sum(1 for r in c["rows"] if r.get("flag_robust"))
    ex = [r for r in c["rows"] if r.get("flag_exact")]
    L += ["", "## Flags from the exact ceiling (no sampling)", "",
          "delta_exact_upper = round-5 `decomposition_probability_ceiling_exact` + sum_{j<m} C(B+j-1,j)/r "
          "(B = signed base points). A = generic automorphisms.", "",
          "| curve | arm | delta_exact_upper | 1/delta | sqrt r | sqrt(r/A) | flag | flag, sqrt(r/A) | flag, 1/(A delta) |",
          "|:--|:--|--:|--:|--:|--:|:--|:--|:--|"]
    for r in ex:
        L.append(f"| {r['slug']} | {r['variant']} | {fmt(r['delta_exact_upper'])} | {fmt(r['inv_delta_exact_upper'])} | "
                 f"{fmt(r['sqrt_r'])} | {fmt(math.sqrt(2 ** r['log2_r'] / r['A']))} | {r['flag_exact']} | "
                 f"{r['flag_exact_aut']} | {r['flag_exact_aut_weak']} |")
    L += ["", f"Summary: {n} arm-rows censused; flagged (point) {fl}; flagged (robust Wilson) {flr}; "
          f"flagged (exact ceiling, no sampling) {len(ex)}."]
    return "\n".join(L) + "\n"


def main():
    ap = argparse.ArgumentParser()
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--repo", default=os.path.abspath(os.path.join(here, "..", "..")))
    ap.add_argument("--out", default=here)
    a = ap.parse_args()
    c = census(a.repo)
    with open(os.path.join(a.out, "delta_census.json"), "w") as f:
        json.dump(c, f, indent=1, default=lambda x: None)
    md = markdown(c)
    with open(os.path.join(a.out, "delta_census.md"), "w") as f:
        f.write(md)
    print(md)


if __name__ == "__main__":
    main()
