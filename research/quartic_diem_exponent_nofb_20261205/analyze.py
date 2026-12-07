#!/usr/bin/env python3
"""Frozen analysis of PROTOCOL.md (research/quartic_diem_exponent_nofb_20261205), R14.

  python3 analyze.py stage1 raw/panelA_main.jsonl raw/panelA_131101.jsonl
      -> c0.json; if C0 holds also stage1.json, prediction.json, PREDICTION.md
  python3 analyze.py full raw/panelA_*.jsonl raw/panelB.jsonl
      -> analysis.json, tables.md   (needs prediction.json from stage 1)

Runs may be .jsonl or .jsonl.gz. Every number is [pcc:unverified].
Primary arm Q_diem_2lp_sfb_sge_nofb; paired reference Q_diem_2lp_sfb_sge.
Reference: ideal negation rho sqrt(pi r / 4) group additions, nothing charged.
"""
import gzip
import json
import math
import sys
from collections import defaultdict

import numpy as np

SGE = "Q_diem_2lp_sfb_sge"
NOFB = "Q_diem_2lp_sfb_sge_nofb"
ARMS = [SGE, NOFB]
WS = [1.0, 0.1, 0.0]
B = 4000
BOOT_SEED = 20261205
T975_DF2 = 4.302652729911275  # Student t, 0.975, 2 df (4 grid points, 2 fit parameters)
PARENT = ["../quartic_diem_nofb_20261126/raw/run.jsonl",
          "../quartic_diem_nofb_20261126/raw/run131101.jsonl"]
PIC_FIELDS = ["cantor_mul", "cantor_inv"]  # AMENDMENT1: Picard arithmetic cost, reported separately
C0_FIELDS = ["certified", "ok", "recovered", "group_ops",
             "rel_mul", "rel_add", "la_mul", "la_add", "relations", "rels_by_lp",
             "decomp_trials", "attempts", "core_rows", "core_cols", "core_nnz",
             "idx_lookups", "idx_inserts", "idx_points", "fb_samples",
             "la_fallbacks", "sq_dim", "sq_nnz", "la_fallback_rescues",
             "la_fallbacks_skipped", "t_secret", "r", "order"]
PANEL_A_Q = [4099, 16411, 65537, 131101]
Q_NEW = 262147
RHO_BAND = (0.67, 1.15)  # R13-A measured/model band (tables.md T6)
FIT_QUANTITIES = ["total_1.0", "total_0.1", "total_0.0", "la", "la_all", "rel", "pic",
                  "attempts", "wall", "fpm"]
QUANTITY_DOC = {
    "total_1.0": "GAE_1 = group_ops + 1.0 * native_all", "total_0.1": "GAE_0.1",
    "total_0.0": "GAE_0 = group_ops", "la": "la_mul (the frozen 'la')",
    "la_all": "la_add + la_mul", "rel": "relation phase rel_mul + rel_add",
    "pic": "Pic steps = group_ops (counted group operations)",
    "fpm": "SECONDARY, instrument-dependent: cantor_mul + 10 cantor_inv + rel_mul + la_mul (R13-A style FPM)",
    "attempts": "attempts per run", "wall": "wall_ns / 1e9 (shared host)"}


def native_all(r):
    return (r["rel_mul"] + r["rel_add"] + r["la_mul"] + r["la_add"]
            + r["idx_lookups"] + r["idx_inserts"])


def qty(r, name):
    if name.startswith("total_"):
        return r["group_ops"] + float(name[6:]) * native_all(r)
    return {"fpm": lambda: r["cantor_mul"] + 10 * r["cantor_inv"] + r["rel_mul"] + r["la_mul"],
            "la": lambda: r["la_mul"], "la_all": lambda: r["la_add"] + r["la_mul"],
            "rel": lambda: r["rel_mul"] + r["rel_add"], "pic": lambda: r["group_ops"],
            "attempts": lambda: r["attempts"], "wall": lambda: r["wall_ns"] / 1e9,
            "rho": lambda: math.sqrt(math.pi * r["r"] / 4)}[name]()


def opn(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def load(paths):
    runs = {}
    for path in paths:
        with opn(path) as fh:
            for line in fh:
                if not line.strip():
                    continue
                r = json.loads(line)
                if r.get("kind") == "run" and r["arm"] in ARMS:
                    key = (r["arm"], r["p"], r["curve_seed"], r["seed"])
                    if key in runs:
                        raise SystemExit(f"duplicate run {key}")
                    runs[key] = r
    return runs


def mean(v):
    return sum(v) / len(v)


def ols(x, y):
    xb, yb = mean(x), mean(y)
    sxx = sum((a - xb) ** 2 for a in x)
    s = sum((a - xb) * (b - yb) for a, b in zip(x, y)) / sxx
    return s, yb - s * xb


def pct(a):
    return [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))]


# ---------- C0 -------------------------------------------------------------

def c0_check(runs):
    parent = load(PARENT)
    out = {"parent_rows": len(parent), "this_rows": len(runs), "compared": 0, "identical": 0,
           "mismatches": [], "missing_in_this": [], "extra_in_this": [],
           "fields": C0_FIELDS}
    for k, ref in parent.items():
        a = runs.get(k)
        if a is None:
            out["missing_in_this"].append(list(k))
            continue
        out["compared"] += 1
        pdiff = [f for f in PIC_FIELDS if ref.get(f) != a.get(f)]
        if pdiff:
            out.setdefault("picard_differs", []).append(list(k))
        diff = [f for f in C0_FIELDS if ref.get(f) != a.get(f)]
        if diff:
            out["mismatches"].append({"key": list(k), "fields": diff,
                                      "parent": {f: ref.get(f) for f in diff},
                                      "this": {f: a.get(f) for f in diff}})
        else:
            out["identical"] += 1
    out["extra_in_this"] = [list(k) for k in runs if k not in parent]
    out["original_C0_holds"] = out["holds_amended_placeholder"] = None
    out["picard_rows_differing"] = len(out.get("picard_differs", []))
    out["picard_cantor_mul_ratio_new_over_parent"] = (
        sum(runs[k]["cantor_mul"] for k in parent if k in runs) / sum(parent[k]["cantor_mul"] for k in parent))
    out["holds"] = (out["compared"] == len(parent) == out["identical"]
                    and not out["missing_in_this"] and not out["extra_in_this"])
    out["original_C0_holds"] = bool(out["holds"] and out["picard_rows_differing"] == 0)
    del out["holds_amended_placeholder"]
    return out


# ---------- tables over (arm, q) ------------------------------------------------

def cell_values(runs, arm, q, name):
    return [qty(r, name) for k, r in runs.items() if k[0] == arm and k[1] == q]


def cell_means(runs, arm, qs, name):
    return {q: mean(cell_values(runs, arm, q, name)) for q in qs}


def fit_line(means, qs):
    x = [math.log(q) for q in qs]
    y = [math.log(means[q]) for q in qs]
    s, a = ols(x, y)
    n = len(x)
    ssr = sum((yy - (a + s * xx)) ** 2 for xx, yy in zip(x, y))
    xb = mean(x)
    sxx = sum((xx - xb) ** 2 for xx in x)
    sd = math.sqrt(ssr / (n - 2)) if n > 2 else float("nan")
    return {"slope": s, "intercept": a, "n": n, "resid_sd": sd, "xbar": xb, "sxx": sxx,
            "qs": list(qs)}


def predict(fit, q):
    """point and 95% prediction interval (t, n-2 df) for the log of the per-prime mean"""
    x0 = math.log(q)
    yhat = fit["intercept"] + fit["slope"] * x0
    t = T975_DF2 if fit["n"] == 4 else float("nan")
    half = t * fit["resid_sd"] * math.sqrt(1 + 1 / fit["n"] + (x0 - fit["xbar"]) ** 2 / fit["sxx"])
    return {"point": math.exp(yhat), "lo": math.exp(yhat - half), "hi": math.exp(yhat + half),
            "ln_point": yhat, "ln_half_width": half}


def boot_cells(runs, arm, qs, rng, level):
    """resample runs (level='run') or curves ('curve') within each q; return B x len(qs) arrays
    of index draws per quantity name computed lazily by caller"""
    draws = {}
    for q in qs:
        rows = [(k, r) for k, r in runs.items() if k[0] == arm and k[1] == q]
        if level == "run":
            units = [[(k, r)] for k, r in rows]
        else:
            cs = defaultdict(list)
            for k, r in rows:
                cs[k[2]].append((k, r))
            units = [cs[c] for c in sorted(cs)]
        draws[q] = (units, rng.integers(0, len(units), size=(B, len(units))))
    return draws


def boot_means(draws, q, name):
    units, idx = draws[q]
    uv = [(sum(qty(r, name) for _, r in u), len(u)) for u in units]
    s = np.array([x[0] for x in uv])
    n = np.array([x[1] for x in uv])
    return s[idx].sum(axis=1) / n[idx].sum(axis=1)


def boot_slope(draws, qs, name, rho=False):
    ys = np.log(np.vstack([boot_means(draws, q, name) for q in qs]))
    x = np.log(np.array(qs, float))
    xb = x.mean()
    return ((x - xb)[:, None] * (ys - ys.mean(axis=0))).sum(axis=0) / ((x - xb) ** 2).sum()


def boot_local(draws, q0, q1, name):
    return (np.log(boot_means(draws, q1, name)) - np.log(boot_means(draws, q0, name))) / math.log(q1 / q0)


def exponent_block(runs, arm, qs, name, rng_seed_off=0):
    """slope of ln(mean per q) on ln q with run-level and curve-level cluster bootstrap 95%"""
    means = cell_means(runs, arm, qs, name)
    s, _ = ols([math.log(q) for q in qs], [math.log(means[q]) for q in qs])
    out = {"qs": list(qs), "slope": s}
    for level in ("run", "curve"):
        rng = np.random.default_rng(BOOT_SEED + rng_seed_off)
        d = boot_cells(runs, arm, qs, rng, level)
        out[f"ci95_{level}"] = pct(boot_slope(d, qs, name))
    return out


# ---------- stage 1 --------------------------------------------------------------

def stage1(runs):
    nof = {k: r for k, r in runs.items() if k[0] == NOFB}
    out = {"label": "[pcc:unverified]", "boot_seed": BOOT_SEED, "fit_qs": PANEL_A_Q,
           "quantity_definitions": QUANTITY_DOC, "arms": {}}
    for arm in ARMS:
        fits, means = {}, {}
        for name in FIT_QUANTITIES:
            m = cell_means(runs, arm, PANEL_A_Q, name)
            means[name] = {str(q): v for q, v in m.items()}
            f = fit_line(m, PANEL_A_Q)
            f["prediction_262147"] = predict(f, Q_NEW)
            fits[name] = f
        out["arms"][arm] = {"means": means, "fits": fits}
    rho = cell_means(runs, NOFB, PANEL_A_Q, "rho")
    out["rho_means"] = {str(q): v for q, v in rho.items()}
    f = fit_line(rho, PANEL_A_Q)
    out["rho_fit"] = f
    return out


def write_prediction(s1):
    L = ["# PREDICTION (frozen before any q = 262147 run) [pcc:unverified]", "",
         "Generated by `analyze.py stage1` from Panel A (q = 4099, 16411, 65537, 131101; 5 curves x 4 solver seeds",
         "each; both arms) after C0 held. Fit: OLS of ln(mean per prime) on ln q over the four primes (2 degrees of",
         "freedom); 95% prediction interval with Student t (2 df) = 4.3027:",
         "`yhat +- t * s * sqrt(1 + 1/4 + (x0 - xbar)^2 / Sxx)`, x = ln q, x0 = ln 262147. The interval is for the per-prime",
         "MEAN over a panel the size of Panel A; Panel B has fewer curves (see PROTOCOL.md section 6, Q3 caveat).", "",
         "Primary arm `2lp-sfb-sge-nofb`:", "",
         "| quantity | definition | slope (4099..131101) | point at 262147 | 95% prediction interval |",
         "|---|---|--:|--:|---|"]
    for name in FIT_QUANTITIES:
        f = s1["arms"][NOFB]["fits"][name]
        p = f["prediction_262147"]
        L.append(f"| {name} | {QUANTITY_DOC[name]} | {f['slope']:.3f} | {p['point']:.4g} | [{p['lo']:.4g}, {p['hi']:.4g}] |")
    L += ["", "Paired reference arm `2lp-sfb-sge` (same fit, not scored):", "",
          "| quantity | slope | point at 262147 | 95% PI |", "|---|--:|--:|---|"]
    for name in FIT_QUANTITIES:
        f = s1["arms"][SGE]["fits"][name]
        p = f["prediction_262147"]
        L.append(f"| {name} | {f['slope']:.3f} | {p['point']:.4g} | [{p['lo']:.4g}, {p['hi']:.4g}] |")
    rf = s1["rho_fit"]
    L += ["", f"Ideal negation rho (analytic, mean of sqrt(pi r / 4) over Panel A instances): slope {rf['slope']:.3f} over the same four primes.",
          "", "Scored with this file: Q3 (means of total_1.0, la, attempts at 262147 inside their intervals; falsified if",
          "total_1.0 is above its interval) and Q4 (mean attempts at 262147 at most the attempts upper bound).", ""]
    return "\n".join(L)


# ---------- full ----------------------------------------------------------------

def verdict_in(v, lo, hi):
    return "inside" if lo <= v <= hi else ("above" if v > hi else "below")


def full(runs):
    out = {"protocol": "research/quartic_diem_exponent_nofb_20261205/PROTOCOL.md",
           "label": "[pcc:unverified]", "boot_seed": BOOT_SEED, "boot_replicates": B}
    pred = json.load(open("prediction.json"))
    c0 = json.load(open("c0.json"))
    qs_all = sorted({k[1] for k in runs})
    qs_131 = [q for q in qs_all if q <= 131101]
    has_new = Q_NEW in qs_all
    out["qs_present"] = qs_all
    # integrity
    bad = [list(k) for k, r in runs.items()
           if not (r["certified"] and r["ok"] and r["recovered"] == r["t_secret"])]
    keys = sorted({k[1:] for k in runs})
    unpaired = [list(k) for k in keys if any((a,) + k not in runs for a in ARMS)]
    out["integrity"] = {"n_runs": {a: sum(1 for k in runs if k[0] == a) for a in ARMS},
                        "uncertified_or_wrong_log": bad, "unpaired": unpaired,
                        "C0_amended_holds": c0["holds"], "C0_original_holds": c0["original_C0_holds"],
                        "decomp_fallbacks_total": sum(r.get("decomp_fallbacks", 0) for r in runs.values())}
    resc = {"baseline_fallbacks": sum(r["la_fallbacks"] for k, r in runs.items() if k[0] == SGE),
            "baseline_rescues": sum(r["la_fallback_rescues"] for k, r in runs.items() if k[0] == SGE),
            "nofb_skipped": sum(r["la_fallbacks_skipped"] for k, r in runs.items() if k[0] == NOFB),
            "attempts_differ_pairs": [list(k) for k in keys if (SGE,) + k in runs and (NOFB,) + k in runs
                                      and runs[(SGE,) + k]["attempts"] != runs[(NOFB,) + k]["attempts"]]}
    out["rescues_and_pairing"] = resc
    # per-q tables
    per_q = {}
    for arm in ARMS:
        per_q[arm] = {}
        for q in qs_all:
            ks = [k for k in runs if k[0] == arm and k[1] == q]
            if not ks:
                continue
            row = {"runs": len(ks), "curves": len({k[2] for k in ks})}
            for name in FIT_QUANTITIES + ["rho"]:
                v = [qty(runs[k], name) for k in ks]
                row[name] = {"mean": mean(v), "min": min(v), "max": max(v)}
            per_q[arm][str(q)] = row
    out["per_q"] = per_q
    out["run_totals"] = {str(q): cell_values(runs, NOFB, q, "total_1.0") for q in qs_all}
    # exponents
    exps = {}
    for arm in ARMS:
        exps[arm] = {}
        for name in FIT_QUANTITIES + ["rho"]:
            exps[arm][name] = {"all": exponent_block(runs, arm, qs_all, name),
                               "w131101": exponent_block(runs, arm, qs_131, name)}
            if has_new:
                exps[arm][name]["top_131101_262147"] = None
                rng = np.random.default_rng(BOOT_SEED)
                loc = {"qs": [131101, Q_NEW]}
                m0 = mean(cell_values(runs, arm, 131101, name))
                m1 = mean(cell_values(runs, arm, Q_NEW, name))
                loc["local_exponent"] = math.log(m1 / m0) / math.log(Q_NEW / 131101)
                for level in ("run", "curve"):
                    rng = np.random.default_rng(BOOT_SEED)
                    d = boot_cells(runs, arm, [131101, Q_NEW], rng, level)
                    loc[f"ci95_{level}"] = pct(boot_local(d, 131101, Q_NEW, name))
                exps[arm][name]["top_131101_262147"] = loc
    out["exponents"] = exps
    # rho: arm/rho slope = arm slope - analytic rho slope, interval from the arm alone
    ratio = {}
    for w in ("1.0", "0.1", "0.0"):
        nm = f"total_{w}"
        ratio[nm] = {}
        for win, qs in (("all", qs_all), ("w131101", qs_131)):
            a = exps[NOFB][nm][win]
            r = exps[NOFB]["rho"][win]
            span = math.log(qs[-1] / qs[0])
            delta = math.log(RHO_BAND[1] / RHO_BAND[0]) / span
            ratio[nm][win] = {
                "arm_slope": a["slope"], "rho_slope_analytic": r["slope"],
                "arm_over_rho_slope": a["slope"] - r["slope"],
                "ci95_run_arm_only": [a["ci95_run"][0] - r["slope"], a["ci95_run"][1] - r["slope"]],
                "ci95_curve_arm_only": [a["ci95_curve"][0] - r["slope"], a["ci95_curve"][1] - r["slope"]],
                "band_sensitivity_slope_shift": delta,
                "note": "rho slope from the instances' r, no resampling; band shift = ln(1.15/0.67)/ln(q_top/q_bottom) if the measured/model factor fell from 1.15 to 0.67 across the window"}
    out["arm_over_rho"] = ratio
    ic = {}
    for w in ("1.0", "0.1", "0.0"):
        ic[w] = {}
        for q in qs_all:
            a = per_q[NOFB][str(q)][f"total_{w}"]["mean"]
            rr = per_q[NOFB][str(q)]["rho"]["mean"]
            ic[w][str(q)] = {"ratio_model": a / rr, "ratio_band_lo": a / (rr * RHO_BAND[1]),
                             "ratio_band_hi": a / (rr * RHO_BAND[0])}
    out["ic_over_rho"] = ic
    # scorecard inputs
    sc = {"Q1_C0_amended_holds": c0["holds"], "Q1_C0_original_holds": c0["original_C0_holds"]}
    nm = "total_1.0"
    a = exps[NOFB][nm]["all"]
    sc["Q2"] = {"slope": a["slope"], "ci95_run": a["ci95_run"], "ci95_curve": a["ci95_curve"],
                "upper_below_1.30": bool(a["ci95_run"][1] < 1.30 and a["ci95_curve"][1] < 1.30),
                "excludes_rho_1.5": bool(a["ci95_run"][1] < 1.5 and a["ci95_curve"][1] < 1.5),
                "has_262147": has_new}
    if has_new:
        P = pred["arms"][NOFB]["fits"]
        s3 = {}
        for name in ("total_1.0", "la", "attempts"):
            pi = P[name]["prediction_262147"]
            m = per_q[NOFB][str(Q_NEW)][name]["mean"]
            s3[name] = {"mean_262147": m, "pi_lo": pi["lo"], "pi_hi": pi["hi"],
                        "point": pi["point"], "position": verdict_in(m, pi["lo"], pi["hi"])}
        sc["Q3"] = s3
        sc["Q3_total_above_interval"] = s3["total_1.0"]["position"] == "above"
        sc["Q3_all_inside"] = all(v["position"] == "inside" for v in s3.values())
        pa = P["attempts"]["prediction_262147"]
        at = per_q[NOFB][str(Q_NEW)]["attempts"]
        sc["Q4"] = {"mean_attempts": at["mean"], "min": at["min"], "max": at["max"],
                    "pi_hi": pa["hi"], "holds": bool(at["mean"] <= pa["hi"])}
        loc = exps[NOFB]["la"]["top_131101_262147"]
        sc["Q5"] = {"la_local_exponent": loc["local_exponent"], "ci95_run": loc["ci95_run"],
                    "ci95_curve": loc["ci95_curve"], "holds_point": bool(loc["local_exponent"] <= 1.5),
                    "upper_ci95_run_le_1.5": bool(loc["ci95_run"][1] <= 1.5),
                    "la_all_local_exponent": exps[NOFB]["la_all"]["top_131101_262147"]["local_exponent"]}
    out["scorecard_inputs"] = sc
    json.dump(out, open("analysis.json", "w"), indent=1, default=float)
    write_tables(out, pred)


def fmt(v):
    return f"{v:.4g}"


def write_tables(o, pred):
    L = ["# Tables (generated by analyze.py) [pcc:unverified]", ""]
    qs = [str(q) for q in o["qs_present"]]
    L += ["## Per-q table, primary arm `2lp-sfb-sge-nofb` (means over runs)", "",
          "| q | runs | curves | total w=1 | total w=0.1 | total w=0 | la (la_mul) | la_all | relation | Pic | attempts mean [min,max] | wall s | rho model |",
          "|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--|--:|--:|"]
    for q in qs:
        r = o["per_q"][NOFB][q]
        L.append(f"| {q} | {r['runs']} | {r['curves']} | " + " | ".join(fmt(r[n]["mean"]) for n in
                 ["total_1.0", "total_0.1", "total_0.0", "la", "la_all", "rel", "pic"]) +
                 f" | {r['attempts']['mean']:.2f} [{r['attempts']['min']},{r['attempts']['max']}] | {r['wall']['mean']:.2f} | {fmt(r['rho']['mean'])} |")
    L += ["", "## Paired reference arm `2lp-sfb-sge` (means over runs)", "",
          "| q | runs | total w=1 | la (la_mul) | attempts mean [min,max] | wall s |", "|--:|--:|--:|--:|--|--:|"]
    for q in qs:
        r = o["per_q"][SGE][q]
        L.append(f"| {q} | {r['runs']} | {fmt(r['total_1.0']['mean'])} | {fmt(r['la']['mean'])} | "
                 f"{r['attempts']['mean']:.2f} [{r['attempts']['min']},{r['attempts']['max']}] | {r['wall']['mean']:.2f} |")
    for arm, title in ((NOFB, "primary arm nofb"), (SGE, "paired reference sge")):
        L += ["", f"## Exponents, {title} (slope of ln mean on ln q; 95% bootstrap: run-level / curve-level)", "",
              "| quantity | window 4099..262147 | window 4099..131101 | top octave 131101..262147 (local) |", "|---|---|---|---|"]
        for name in FIT_QUANTITIES + ["rho"]:
            e = o["exponents"][arm][name]
            cell = lambda x: f"{x['slope']:.3f} [{x['ci95_run'][0]:.3f}, {x['ci95_run'][1]:.3f}] / [{x['ci95_curve'][0]:.3f}, {x['ci95_curve'][1]:.3f}]"
            top = e.get("top_131101_262147")
            tops = (f"{top['local_exponent']:.3f} [{top['ci95_run'][0]:.3f}, {top['ci95_run'][1]:.3f}] / [{top['ci95_curve'][0]:.3f}, {top['ci95_curve'][1]:.3f}]"
                    if top else "n/a")
            L.append(f"| {name} | {cell(e['all'])} | {cell(e['w131101'])} | {tops} |")
    L += ["", "## Arm / ideal-rho slope (rho analytic: slope from the instances' r; interval from the arm alone)", "",
          "| arm quantity | window | arm slope | rho slope | arm/rho slope | run 95% | curve 95% | band shift (+-) |", "|---|---|--:|--:|--:|---|---|--:|"]
    for nm, d in o["arm_over_rho"].items():
        for win, x in d.items():
            L.append(f"| {nm} | {win} | {x['arm_slope']:.3f} | {x['rho_slope_analytic']:.3f} | {x['arm_over_rho_slope']:.3f} | "
                     f"[{x['ci95_run_arm_only'][0]:.3f}, {x['ci95_run_arm_only'][1]:.3f}] | "
                     f"[{x['ci95_curve_arm_only'][0]:.3f}, {x['ci95_curve_arm_only'][1]:.3f}] | {x['band_sensitivity_slope_shift']:.3f} |")
    L += ["", "## Arm / ideal negation rho (mean arm cost over mean model rho; band = measured/model 0.67..1.15 of R13-A T6)", "",
          "| q | w=1 model | w=1 band | w=0.1 model | w=0.1 band | w=0 model |", "|--:|--:|--|--:|--|--:|"]
    for q in qs:
        i1, i2, i3 = o["ic_over_rho"]["1.0"][q], o["ic_over_rho"]["0.1"][q], o["ic_over_rho"]["0.0"][q]
        L.append(f"| {q} | {fmt(i1['ratio_model'])} | [{fmt(i1['ratio_band_lo'])}, {fmt(i1['ratio_band_hi'])}] | "
                 f"{fmt(i2['ratio_model'])} | [{fmt(i2['ratio_band_lo'])}, {fmt(i2['ratio_band_hi'])}] | {fmt(i3['ratio_model'])} |")
    sc = o["scorecard_inputs"]
    L += ["", "## Scorecard inputs", "", "```", json.dumps(sc, indent=1, default=float), "```", ""]
    open("tables.md", "w").write("\n".join(L))


def main():
    mode, paths = sys.argv[1], sys.argv[2:]
    runs = load(paths)
    if mode == "stage1":
        c0 = c0_check(runs)
        json.dump(c0, open("c0.json", "w"), indent=1)
        print("C0", "HOLDS" if c0["holds"] else "FAILS", c0["identical"], "/", c0["parent_rows"])
        if not c0["holds"]:
            sys.exit(3)
        s1 = stage1(runs)
        json.dump(s1, open("stage1.json", "w"), indent=1, default=float)
        pr = {"arms": {a: {"fits": {n: {"slope": f["slope"], "prediction_262147": f["prediction_262147"]}
                                    for n, f in s1["arms"][a]["fits"].items()}} for a in ARMS}}
        json.dump(pr, open("prediction.json", "w"), indent=1, default=float)
        open("PREDICTION.md", "w").write(write_prediction(s1))
    elif mode == "full":
        full(runs)
    else:
        raise SystemExit("mode stage1|full")


if __name__ == "__main__":
    main()
