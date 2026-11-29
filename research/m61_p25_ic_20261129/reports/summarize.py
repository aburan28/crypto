#!/usr/bin/env python3
"""Lay out the recorded values in ../out/*.json as Markdown tables for REPORT.md §5.

Reads the native binary's JSON records only; the only arithmetic here is summary
statistics of recorded counts (means, Poisson standard errors, z-scores, ratios).
"""
import glob
import json
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "out")


def load(pattern):
    recs = []
    for path in sorted(glob.glob(os.path.join(OUT, pattern))):
        with open(path) as fh:
            rec = json.load(fh)
        rec["_file"] = os.path.basename(path)
        recs.append(rec)
    return recs


def fmt(x, sig=4):
    if x is None:
        return "–"
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, int):
        return f"{x:,}"
    if isinstance(x, float) and (math.isnan(x) or math.isinf(x)):
        return "–"
    if x == 0:
        return "0"
    e = int(math.floor(math.log10(abs(x))))
    if -3 <= e <= 5:
        return f"{x:.{sig}g}"
    return f"{x:.3g}"


def cell_key(fname):
    m = re.match(r"k(\d+)-n(\d+)-(root|random\d+|ap)-(proj|full)\.json", fname)
    if not m:
        return None
    return int(m.group(1)), int(m.group(2)), m.group(3), m.group(4)


def yield_table():
    recs = [r for r in load("k*-n*-*.json") if cell_key(r["_file"])]
    lines = ["| K | n | arm | proj | B | T | model λ | hits | targets with hits | mean | z | var/mean | exact/hits |",
             "|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    summary = []
    for r in sorted(recs, key=lambda r: (cell_key(r["_file"])[0], cell_key(r["_file"])[1], cell_key(r["_file"])[3], cell_key(r["_file"])[2])):
        K, n, arm, proj = cell_key(r["_file"])
        lam = r["lambda_model"] if r["projected"] else r["lambda_full_group"]
        T = r["T"]
        mean = r["hits"] / T
        se = math.sqrt(lam / T) if lam > 0 else float("nan")
        z = (mean - lam) / se if se > 0 else float("nan")
        vm = r["variance"] / mean if mean > 0 else float("nan")
        exact = (r["exact_full_group_hits"] / r["hits"]) if (r["projected"] and r["hits"]) else None
        lines.append(f"| {K} | {n} | {arm} | {'h='+str(r['h']) if r['projected'] else 'no'} | {r['B']} | {T:,} | {fmt(lam)} | {r['hits']:,} | {r['targets_with_hits']:,} | {fmt(mean)} | {z:+.2f} | {fmt(vm,3)} | {fmt(exact,3) if exact is not None else '–'} |")
        summary.append((K, n, proj, arm, r["B"], T, lam, mean, r["hits"], r["variance"]))
    return "\n".join(lines), summary


def root_vs_random(summary):
    lines = ["| K | n | proj | B | root mean | random mean (5 bases) | root − random (σ) | A/A 104 vs 105 (σ) | ap mean |",
             "|---:|---:|---|---:|---:|---:|---:|---:|---:|"]
    cells = {}
    for K, n, proj, arm, B, T, lam, mean, hits, var in summary:
        cells.setdefault((K, n, proj), {})[arm] = (B, T, lam, mean, hits, var)
    for (K, n, proj), arms in sorted(cells.items()):
        if "root" not in arms:
            continue
        B, T, lam, rmean, rhits, rvar = arms["root"]
        rands = [arms[a] for a in sorted(arms) if a.startswith("random")]
        if not rands:
            continue
        rm = sum(a[3] for a in rands) / len(rands)
        # standard error of a difference of two Poisson-ish means: sqrt(var_root/T + var_rand/(T*nr))
        se = math.sqrt(rvar / T + (sum(a[5] for a in rands) / len(rands)) / (T * len(rands)))
        z = (rmean - rm) / se if se > 0 else float("nan")
        aa = ""
        if "random104" in arms and "random105" in arms:
            a4, a5 = arms["random104"], arms["random105"]
            se_aa = math.sqrt(a4[5] / T + a5[5] / T)
            aa = f"{(a4[3]-a5[3])/se_aa:+.2f}" if se_aa > 0 else "–"
        ap = fmt(arms["ap"][3]) if "ap" in arms else "–"
        lines.append(f"| {K} | {n} | {proj} | {B} | {fmt(rmean)} | {fmt(rm)} | {z:+.2f} | {aa} | {ap} |")
    return "\n".join(lines)


def planted_table():
    lines = ["| K | n | proj | B | planted | found | targets with any decomposition | verify failures |",
             "|---:|---:|---|---:|---:|---:|---:|---:|"]
    for r in load("k*-planted-*.json"):
        m = re.match(r"k(\d+)-n(\d+)-planted-(proj|full)\.json", r["_file"])
        lines.append(f"| {m.group(1)} | {m.group(2)} | {m.group(3)} | {r['B']} | {r['count']} | {r['planted_found']} | {r['targets_with_any_decomposition']} | {r['verify_failures']} |")
    return "\n".join(lines)


def solve_table():
    lines = ["| K | n | B | r | rank of first B+16 | empty cols (first B+16) | relations used | targets used | rank mod r | empty cols | (B/4)(ln B+γ) | logs verified | descent trials | k′ = k |",
             "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
    for r in load("k*-solve.json"):
        m = re.match(r"k(\d+)-n(\d+)-solve\.json", r["_file"])
        B = r["B"]
        cc = B / 4 * (math.log(B) + 0.5772)
        ok = r["success"] and r["k_prime"] == r["k"]
        lines.append(f"| {m.group(1)} | {m.group(2)} | {B} | {r['r']:,} | {r['rank_first_B_plus_extra']} | {r['empty_columns_first_B_plus_extra']} | {r['relations_used_for_solve']:,} | {r['relation_targets_used']} | {r['rank_mod_r']} | {r['empty_columns']} | {cc:.0f} | {r['logs_verified']} | {r['descent_trials']} | {'yes' if ok else 'NO'} |")
    return "\n".join(lines)


def solve1_table():
    lines = ["| K | n | mode | B | working order | targets for first B+16 | rank (first B+16) | untouched cols | dependencies | relations to rank B | (B/4)(ln B+γ) | logs verified | descent ok |",
             "|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
    for r in load("k*-solve1-*.json"):
        m = re.match(r"k(\d+)-n(\d+)-solve1-(proj|full)\.json", r["_file"])
        B = r["B"]
        cc = B / 4 * (math.log(B) + 0.5772)
        mode = "projected" if m.group(3) == "proj" else "full group"
        ok = r.get("success")
        lines.append(f"| {m.group(1)} | {m.group(2)} | {mode} | {B} | {r['N_eff']:,} | {r['targets_for_first_B_plus_extra']:,} | {r['rank_first_B_plus_extra']} | {r['empty_columns_first_B_plus_extra']} | {r['dependencies_first_B_plus_extra']} | {fmt(r['relations_until_full_rank'])} | {cc:.0f} | {fmt(r.get('logs_verified'))} | {'–' if ok is None else ('yes' if ok else 'NO')} |")
    return "\n".join(lines)


def confirm_table():
    lines = ["| n | B | T | root mean | mean of 16 random means | SD of random means | z | root/random |",
             "|---:|---:|---:|---:|---:|---:|---:|---:|"]
    out = []
    for n in (231, 462):
        root = load(f"confirm/k31-n{n}-root.json")
        rands = load(f"confirm/k31-n{n}-random2*.json")
        if not root or not rands:
            continue
        r = root[0]
        T = r["T"]
        rm = r["hits"] / T
        means = [x["hits"] / x["T"] for x in rands]
        mu = sum(means) / len(means)
        sd = math.sqrt(sum((m - mu) ** 2 for m in means) / (len(means) - 1))
        se = math.sqrt(r["variance"] / T + sd ** 2 / len(means))
        z = (rm - mu) / se
        lines.append(f"| {n} | {r['B']} | {T:,} | {fmt(rm)} | {fmt(mu)} | {fmt(sd)} | {z:+.2f} | {rm/mu:.4f} |")
        out.append((n, z))
    return "\n".join(lines), out


def gate_table():
    path = os.path.join(OUT, "gate.json")
    if not os.path.exists(path):
        return ""
    with open(path) as fh:
        g = json.load(fh)
    rows = g["rows"]
    keys = list(rows[0].keys())
    lines = ["| " + " | ".join(keys) + " |", "|" + "---:|" * len(keys)]
    for r in rows:
        lines.append("| " + " | ".join(fmt(r[k]) if isinstance(r[k], (int, float)) or r[k] is None else str(r[k]) for k in keys) + " |")
    return "\n".join(lines)


def e40_table():
    recs = load("e40-n*.json")
    if not recs:
        return ""
    lines = ["| run | n | B | T | λ | λ·T | hits | 95 % Poisson interval for λT given hits | exact in full group | GA per target | wall s / target / thread | threads | total GA |",
             "|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|"]
    for r in recs:
        lam = r["lambda_model"]
        T = r["T"]
        hits = r["hits"]
        # exact Poisson CI via chi-square quantiles would need scipy; use Garwood bounds by simple numerics
        lo, hi = poisson_ci(hits)
        lines.append(f"| {r['_file']} | {r['n']} | {r['B']} | {T:,} | {fmt(lam)} | {fmt(lam*T,3)} | {hits} | [{lo:.2f}, {hi:.2f}] | {r['exact_full_group_hits']} | {r['per_target_ga']:,} | {fmt(r.get('seconds_per_target_per_thread'),3)} | {r['threads']} | {r['total_ga']:,} |")
    return "\n".join(lines)


def poisson_ci(k, alpha=0.05):
    """Exact (Garwood) two-sided Poisson interval for the mean given k observed, by bisection on the CDF."""
    def cdf(mu, kk):
        s, term = 0.0, math.exp(-mu)
        for i in range(kk + 1):
            s += term
            term *= mu / (i + 1)
        return s

    def solve(fn, lo, hi):
        for _ in range(200):
            mid = (lo + hi) / 2
            if fn(mid):
                hi = mid
            else:
                lo = mid
        return (lo + hi) / 2

    lower = 0.0 if k == 0 else solve(lambda mu: 1 - cdf(mu, k - 1) > alpha / 2, 0.0, k + 50.0)
    upper = solve(lambda mu: cdf(mu, k) < alpha / 2, 0.0, k + 60.0)
    return lower, upper


def main():
    yt, summary = yield_table()
    print("### Yield per arm\n")
    print(yt)
    print("\n### Root versus random, paired targets\n")
    print(root_vs_random(summary))
    print("\n### Planted controls\n")
    print(planted_table())
    print("\n### Rank and complete solves (all decompositions of successive targets)\n")
    print(solve_table())
    print("\n### One relation per target (AMENDMENT2)\n")
    print(solve1_table())
    ct, _ = confirm_table()
    print("\n### Confirmatory root versus random (AMENDMENT3)\n")
    print(ct)
    print("\n### E40 runs\n")
    print(e40_table())
    print("\n### Gate (E40)\n")
    print(gate_table())


if __name__ == "__main__":
    main()
