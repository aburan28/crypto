#!/usr/bin/env python3
"""L1 analysis: fit theta (per-residual cost exponent in D) and end-to-end slopes.

Reads raw/grid.jsonl, writes raw/summary.json, fig_theta.svg/png.
Every number produced is [pcc:unverified].

Definitions (NOTES.md section 3):
  y_b(size)   = baseline relations per residual, pooled over seeds (measured).
  c_rel(run)  = collection adds / relations found (both arms).
  q_eq(run)   = c_rel(run) * y_b(size): adds per baseline-equivalent residual.
                Baseline: q_eq = D (+ residual scalar mults) -> theta = 1.
  theta       = OLS slope of log q_eq against log D over all seed points of one beta;
                95% interval from 4000 bootstrap resamples of seeds within each size.
  e_rel       = OLS slope of log(setup + collection adds to solve) against log r
                (solved runs only); same bootstrap.
"""
import json, math, os, random, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
rows = [json.loads(l) for l in open(os.path.join(HERE, "raw", "grid.jsonl")) if l.strip().startswith("{") and "arm" in l]
bad = [r for r in rows if r.get("failed_verify", 0) or (r["solved"] and not r["d_ok"])]

def bkey(b):
    return round(b, 3)

yb = {}
agg = defaultdict(lambda: [0, 0])
for r in rows:
    if r["arm"] == "base":
        a = agg[(bkey(r["beta"]), r["bits"])]
        a[0] += r["relations"]; a[1] += r["queries"]
for k, (rel, q) in agg.items():
    yb[k] = rel / q

def ols(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    return b, my - b * mx

def boot(points_by_size, reps=4000, seed=20261130):
    rng = random.Random(seed)
    xs = [x for pts in points_by_size.values() for x, _ in pts]
    ys = [y for pts in points_by_size.values() for _, y in pts]
    b0, a0 = ols(xs, ys)
    bs = []
    for _ in range(reps):
        X, Y = [], []
        for pts in points_by_size.values():
            for _ in range(len(pts)):
                x, y = pts[rng.randrange(len(pts))]
                X.append(x); Y.append(y)
        if len(set(X)) > 1:
            bs.append(ols(X, Y)[0])
    bs.sort()
    return b0, a0, bs[int(0.025 * len(bs))], bs[int(0.975 * len(bs)) - 1]

def theory_theta(beta):
    return 7 / 4 - 1 / (4 * beta)

summary = {"label": "[pcc:unverified]", "n_rows": len(rows), "n_bad": len(bad),
           "relations_verified": sum(r["verified"] for r in rows),
           "relations_failed": sum(r["failed_verify"] for r in rows),
           "solved_runs": sum(1 for r in rows if r["solved"]),
           "solved_d_ok": sum(1 for r in rows if r["solved"] and r["d_ok"]),
           "betas": {}}

per_beta = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
for r in rows:
    k = (bkey(r["beta"]), r["bits"])
    if r["relations"] == 0:
        continue
    c_rel = r["collect_adds"] / r["relations"]
    q_eq = c_rel * yb[k]
    per_beta[bkey(r["beta"])][r["arm"]][r["bits"]].append(dict(D=r["D"], B=r["B"], r=r["r"], q_eq=q_eq, c_rel=c_rel,
        total=r["setup_adds"] + r["collect_adds"], solved=r["solved"], setup=r["setup_adds"], rels=r["relations"]))

for beta, arms in sorted(per_beta.items()):
    out = {"theory_theta_vow": theory_theta(beta), "theory_e_rel_base": 1 - beta, "theory_e_rel_vow": (1 + beta) / 2, "arms": {}}
    for arm, sizes in arms.items():
        pts_theta = {b: [(math.log(p["D"]), math.log(p["q_eq"])) for p in v] for b, v in sizes.items()}
        th, a, lo, hi = boot(pts_theta)
        pts_e = {b: [(math.log(p["r"]), math.log(p["total"])) for p in v if p["solved"]] for b, v in sizes.items()}
        pts_e = {b: v for b, v in pts_e.items() if v}
        e = boot(pts_e) if len(pts_e) >= 3 else None
        table = []
        for b, v in sorted(sizes.items()):
            n = len(v)
            table.append(dict(bits=b, B=v[0]["B"], D=v[0]["D"], r=v[0]["r"], seeds=n, y_base=yb[(beta, b)],
                              q_eq_mean=sum(p["q_eq"] for p in v) / n, c_rel_mean=sum(p["c_rel"] for p in v) / n,
                              total_mean=sum(p["total"] for p in v) / n, setup_mean=sum(p["setup"] for p in v) / n,
                              solved=sum(p["solved"] for p in v)))
        out["arms"][arm] = dict(theta=th, theta_ci95=[lo, hi], intercept=a,
                                e_rel=None if e is None else e[0], e_rel_ci95=None if e is None else [e[2], e[3]],
                                table=table)
    summary["betas"][str(beta)] = out

json.dump(summary, open(os.path.join(HERE, "raw", "summary.json"), "w"), indent=1)
for beta, o in summary["betas"].items():
    for arm, d in o["arms"].items():
        print(f"beta={beta} {arm}: theta={d['theta']:.3f} [{d['theta_ci95'][0]:.3f},{d['theta_ci95'][1]:.3f}] "
              f"(theory vow {o['theory_theta_vow']:.3f}); e_rel={d['e_rel']} {d['e_rel_ci95']}")
print("bad rows:", len(bad), "verified:", summary["relations_verified"], "failed:", summary["relations_failed"],
      "solved:", summary["solved_runs"], "d_ok:", summary["solved_d_ok"])

# ---------------------------------------------------------------- figure
try:
    sys.path.insert(0, "/tmp/L1/pylib")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception as ex:  # pragma: no cover
    print("no matplotlib:", ex); sys.exit(0)

fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
cols = {0.2: "#1f77b4", 0.25: "#2ca02c", 0.333: "#d62728"}
ax = axes[0]
for beta, arms in sorted(per_beta.items()):
    for arm, mk in (("base", "s"), ("vow", "o")):
        sizes = arms.get(arm, {})
        Ds = [p["D"] for v in sizes.values() for p in v]
        Qs = [p["q_eq"] for v in sizes.values() for p in v]
        d = summary["betas"][str(beta)]["arms"][arm]
        ax.scatter(Ds, Qs, marker=mk, s=16, color=cols[beta], alpha=0.75,
                   facecolors="none" if arm == "base" else cols[beta],
                   label=f"{arm} β={beta:g}: θ={d['theta']:.2f} [{d['theta_ci95'][0]:.2f},{d['theta_ci95'][1]:.2f}]")
allD = sorted(p["D"] for arms in per_beta.values() for s in arms.values() for v in s.values() for p in v)
lo, hi = allD[0], allD[-1]
ax.plot([lo, hi], [lo, hi], "k--", lw=1, label="θ = 1 (full probe, D per residual)")
ax.plot([lo, hi], [lo ** 0.5, hi ** 0.5], "k:", lw=1, label="θ = 1/2 (ties rho if β-independent)")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("D = |S2| (signed pair-spectrum entries)")
ax.set_ylabel("counted adds per baseline-equivalent residual")
ax.set_title("Per-residual cost vs D  [pcc:unverified]")
ax.legend(fontsize=6.5, loc="upper left")
ax = axes[1]
for beta, arms in sorted(per_beta.items()):
    for arm, mk in (("base", "s"), ("vow", "o")):
        sizes = arms.get(arm, {})
        pts = [(p["r"], p["total"]) for v in sizes.values() for p in v if p["solved"]]
        if not pts:
            continue
        d = summary["betas"][str(beta)]["arms"][arm]
        lab = f"{arm} β={beta:g}: slope {d['e_rel']:.3f}" if d["e_rel"] is not None else f"{arm} β={beta:g}"
        ax.scatter([x for x, _ in pts], [y for _, y in pts], marker=mk, s=16, color=cols[beta],
                   facecolors="none" if arm == "base" else cols[beta], alpha=0.75, label=lab)
rs = sorted({p["r"] for arms in per_beta.values() for s in arms.values() for v in s.values() for p in v})
ax.plot(rs, [1.25 * math.sqrt(x) for x in rs], "k-", lw=1, label="rho ≈ 1.25·√r (reference)")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("group order r"); ax.set_ylabel("setup + collection adds to solve (LA excluded)")
ax.set_title("End-to-end relation phase vs r  [pcc:unverified]")
ax.legend(fontsize=6.5, loc="upper left")
fig.tight_layout()
for ext in ("svg", "png"):
    fig.savefig(os.path.join(HERE, f"fig_theta.{ext}"), dpi=130)
print("figure written")
