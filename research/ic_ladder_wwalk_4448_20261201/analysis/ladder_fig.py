"""figure.svg: paired S(wwalk-c2)/S(rho-neg) at w = 0 across the ladder, 36/40 from the parent, 44/48 from this study.
Reads only the two evaluate.mjs results.json files; computes no new statistic."""
import json, pathlib
import matplotlib; matplotlib.use("svg"); import matplotlib.pyplot as plt
here = pathlib.Path(__file__).resolve().parent
par = json.load(open(here / "../../ic_ladder_wwalk_ksum_20261115/results/analysis/results.json"))
new = json.load(open(here / "results.json"))
pts = []
for src, d in (("parent", par), ("this study", new)):
    for b, v in d["sizes"].items():
        r = v["ratios"]["0"]["c2_over_rho"]; pts.append((int(b), r["ratio"], r["lower"], r["upper"], src))
pts.sort()
fig, ax = plt.subplots(figsize=(6, 3.6))
for src, c in (("parent", "#7a7a7a"), ("this study", "#2a6fdb")):
    p = [x for x in pts if x[4] == src]
    ax.errorbar([x[0] for x in p], [x[1] for x in p], yerr=[[x[1]-x[2] for x in p], [x[3]-x[1] for x in p]],
                fmt="o", color=c, capsize=4, label=f"{src} (ratio, 95% interval)")
ax.axhspan(1.75, 2.15, color="#f2c14e", alpha=0.25, label="L1 registered band [1.75, 2.15]")
ax.axhline(1.0, color="k", lw=0.8, ls="--", label="matched rho-neg")
ax.axhline(0.9 * 1.66, color="#c0392b", lw=0.8, ls=":", label="N1 floor 0.9 x 1.66")
ax.set_xlabel("group order bits"); ax.set_ylabel("S(wwalk-c2) / S(rho-neg), w = 0")
ax.set_xticks([36, 40, 44, 48]); ax.set_ylim(0.8, 2.4); ax.legend(fontsize=7, loc="upper left")
ax.set_title("w-walk distance to rho across the ladder [pcc:unverified]", fontsize=9)
fig.tight_layout(); fig.savefig(here / "../figure.svg")
