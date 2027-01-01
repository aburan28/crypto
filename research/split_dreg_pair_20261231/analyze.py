#!/usr/bin/env python3
"""Aggregate raw/panel.json into RESULTS tables, summary.json and the figure.

Applies PROTOCOL.md section 4 (verdict) and section 6 (structural attribution)
mechanically; no quantity is recomputed from the systems here.
"""
import json
import os
import statistics
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))


def verdict(d_ff, d_reg):
    if d_reg is None:
        return "CENSORED", None
    if d_ff is None or d_ff == d_reg:
        return "COINCIDE", 0
    if d_ff < d_reg:
        return "SEPARATED", d_reg - d_ff
    return "FAULT", None


def main():
    panel = json.load(open(os.path.join(HERE, "raw", "panel.json")))
    by_plan = {}
    for rec in panel["records"]:
        by_plan.setdefault(rec["plan"], []).append(rec)

    rows = []
    for plan, recs in by_plan.items():
        cells = []
        for r in recs:
            s = r["structured"]
            v, g = verdict(s["d_ff"], s["d_reg"])
            nulls = [verdict(n["profile"]["d_ff"], n["profile"]["d_reg"]) for n in r["nulls"]]
            cells.append(
                dict(
                    seed=r["seed"],
                    d_ff=s["d_ff"],
                    d_reg=s["d_reg"],
                    verdict=v,
                    gap=g,
                    null_pairs=[(n["profile"]["d_ff"], n["profile"]["d_reg"]) for n in r["nulls"]],
                    null_verdicts=[nv for nv, _ in nulls],
                    null_gaps=[ng for _, ng in nulls],
                    f4=r["f4"],
                    cap=r["macaulay_cap"],
                    n_vars=r["n_vars"],
                    degs=r["equation_degrees"],
                    truncated=bool(
                        r["f4"]["pairs_above_bound"] or r["f4"]["timed_out"] or r["f4"]["inconsistent"]
                    ),
                )
            )
        vs = {c["verdict"] for c in cells}
        cell_verdict = vs.pop() if len(vs) == 1 else "UNSTABLE"
        dregs = [c["d_reg"] for c in cells if c["d_reg"] is not None]
        dffs = [c["d_ff"] for c in cells if c["d_ff"] is not None]
        gaps = [c["gap"] for c in cells if c["gap"] is not None]
        null_gaps = [g for c in cells for g in c["null_gaps"] if g is not None]
        null_censored = sum(1 for c in cells for g in c["null_gaps"] if g is None)
        ops = [c["f4"]["field_ops"] for c in cells]
        rows.append(
            dict(
                plan=plan,
                m=recs[0]["m"],
                n_vars=recs[0]["n_vars"],
                cap=recs[0]["macaulay_cap"],
                degs=recs[0]["equation_degrees"],
                seeds=len(cells),
                d_ff=sorted(set(dffs)) or None,
                d_reg=sorted(set(dregs)) or None,
                verdict=cell_verdict,
                gap=sorted(set(gaps)) if gaps else [0] if cell_verdict == "COINCIDE" else None,
                null_gap_mode=(Counter(null_gaps).most_common(1)[0][0] if null_gaps else None),
                null_gaps=sorted(Counter(null_gaps).items()),
                null_censored=null_censored,
                field_ops_median=int(statistics.median(ops)),
                field_ops=ops,
                sd_max=sorted({c["f4"]["solving_degree_max"] for c in cells}),
                truncated=any(c["truncated"] for c in cells),
                verified=[c["f4"]["verified"] for c in cells],
                extraction_capped=any(c["f4"]["extraction_capped"] for c in cells),
                cells=cells,
            )
        )

    order = {"COINCIDE": 0, "SEPARATED": 1, "UNSTABLE": 2, "CENSORED": 3}

    def key(r):
        if r["truncated"]:
            return (9, 0, 0)
        return (order.get(r["verdict"], 8), min(r["d_reg"]) if r["d_reg"] else 99, r["field_ops_median"])

    rows.sort(key=key)
    out = dict(schema="split-dreg-pair.summary/v1", master_seed=panel["master_seed"],
               p=panel["p"], nulls=panel["nulls"], plans=rows)
    json.dump(out, open(os.path.join(HERE, "summary.json"), "w"), indent=2)

    # ---- figure -------------------------------------------------------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.0))
    colors = plt.cm.tab10.colors
    for i, (plan, recs) in enumerate(sorted(by_plan.items())):
        r = recs[0]
        prof = r["structured"]["rows"]
        d = [x["degree"] for x in prof]
        hf = [x["hilbert"] for x in prof]
        pred = [x["predicted"] for x in prof]
        ax1.plot(d, hf, "-o", ms=3.5, color=colors[i % 10], label=f"[{plan}] measured")
        ax1.plot(d, pred, "--", lw=1.0, color=colors[i % 10], alpha=0.55)
        dr = r["structured"]["d_reg"]
        if dr is not None:
            ax1.axvline(dr, color=colors[i % 10], alpha=0.25, lw=1.0)
    ax1.set_yscale("symlog")
    ax1.set_xlabel("degree $D$")
    ax1.set_ylabel("$hf(D)$  (solid)  /  $hf_{pred}(D)$ (dashed)")
    ax1.set_title("Macaulay Hilbert profile of the leading forms\n(vertical lines: measured $d_{reg}$)")
    ax1.legend(fontsize=7, ncol=2)
    ax1.grid(alpha=0.25)

    labels, dregs, opsv, cols = [], [], [], []
    for i, r in enumerate(sorted(rows, key=lambda x: x["plan"])):
        if r["d_reg"] and not r["truncated"]:
            labels.append(f"[{r['plan']}]")
            dregs.append(min(r["d_reg"]))
            opsv.append(max(r["field_ops_median"], 1))
            cols.append("tab:green" if r["verdict"] == "COINCIDE" else "tab:red")
    ax2.scatter(dregs, opsv, c=cols, s=70, zorder=3)
    for l, x, y in zip(labels, dregs, opsv):
        ax2.annotate(l, (x, y), textcoords="offset points", xytext=(7, 4), fontsize=9)
    ax2.set_yscale("log")
    ax2.set_xlabel("measured degree of regularity $d_{reg}$")
    ax2.set_ylabel("$F_p$ multiplications (median over seeds)")
    ax2.set_title("The pair against the work\n(green: pair COINCIDE, red: SEPARATED)")
    ax2.grid(alpha=0.25, which="both")
    fig.suptitle("Prime-field block-split PDP: first fall degree and degree of regularity "
                 "($p=1009$, $E: y^2=x^3+3x+5$)  [pcc:unverified]", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(HERE, "figure.svg"))
    fig.savefig(os.path.join(HERE, "figure.png"), dpi=170)
    print("rows:", len(rows))
    for r in rows:
        print(f"  [{r['plan']}] n={r['n_vars']} cap={r['cap']} d_ff={r['d_ff']} d_reg={r['d_reg']} "
              f"{r['verdict']} gap={r['gap']} nullgap={r['null_gaps']} ops={r['field_ops_median']} "
              f"sd={r['sd_max']} trunc={r['truncated']}")


if __name__ == "__main__":
    sys.exit(main())
