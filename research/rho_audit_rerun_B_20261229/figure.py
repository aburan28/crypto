#!/usr/bin/env python3
"""Figure for the Plan B rerun (PROTOCOL.md §8)."""
import json, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rp = json.load(open("reprice.json")); an = json.load(open("analysis.json"))
P = [8209, 16411, 32771]
fig, ax = plt.subplots(1, 2, figsize=(11.2, 4.4))

# left: FPM_mid, the four readings per prime
series = [
    ("recorded (Cantor rho, lucky steps)", lambda p: (rp["per_prime"][str(p)]["bands"]["mid"]["recorded_ratio"], None, None), "#8c8c8c", "o"),
    ("(a) step 1: Cantor rho at s*",       lambda p: _r(rp, p, "a_cantor_cantor"), "#4c72b0", "s"),
    ("(c) step 1: fast law both arms",     lambda p: _r(rp, p, "c_fast_both"),     "#c44e52", "D"),
    ("(c) steps 2-3: measured",            lambda p: _m(an, p, "c_fast_both"),     "#dd8452", "^"),
]
def _r(d, p, k):
    v = d["per_prime"][str(p)]["bands"]["mid"][k]; return v["ratio"], v["lo"], v["hi"]
def _m(d, p, k):
    v = d["per_prime"][str(p)]["bands"]["mid"][k]; return v["ratio"], v["lo"], v["hi"]

x = range(len(P))
for i, (lab, fn, col, mk) in enumerate(series):
    off = (i - 1.5) * 0.17
    xs = [j + off for j in x]
    ys, los, his = zip(*[fn(p) for p in P])
    err = None
    if los[0] is not None:
        err = [[y - l for y, l in zip(ys, los)], [h - y for y, h in zip(ys, his)]]
    ax[0].errorbar(xs, ys, yerr=err, fmt=mk, color=col, capsize=3, ms=6, lw=1.4, label=lab)
ax[0].axhline(1.0, color="k", lw=1.0, ls="--")
ax[0].text(2.35, 1.03, "rho", fontsize=8)
ax[0].set_xticks(list(x)); ax[0].set_xticklabels([str(p) for p in P])
ax[0].set_xlabel("p"); ax[0].set_ylabel("2LP+pre / rho  (FPM_mid, genus 3)")
ax[0].set_title("Row 5 (g = 3): IC over rho, FPM_mid\nabove 1 = rho is ahead", fontsize=10)
ax[0].legend(fontsize=7.5, loc="upper left"); ax[0].grid(alpha=0.25)

# right: the FPM band at p = 32771, reading (c)
bands = ["low", "mid", "high"]
xs = range(len(bands))
for src, d, col, mk, lab in (("s1", rp, "#c44e52", "D", "(c) step 1 (rho at s*)"),
                             ("m", an, "#dd8452", "^", "(c) steps 2-3 measured")):
    ys, los, his = [], [], []
    for b in bands:
        v = d["per_prime"]["32771"]["bands"][b]["c_fast_both"]
        ys.append(v["ratio"]); los.append(v["lo"]); his.append(v["hi"])
    off = 0.08 if src == "m" else -0.08
    ax[1].errorbar([i + off for i in xs], ys, capsize=3, ms=6, lw=1.4, fmt=mk, color=col, label=lab,
                   yerr=[[y - l for y, l in zip(ys, los)], [h - y for y, h in zip(ys, his)]])
ax[1].axhline(1.0, color="k", lw=1.0, ls="--")
ax[1].set_xticks(list(xs)); ax[1].set_xticklabels(["low (I=1)", "mid (I=10)", "high (I=30)"])
ax[1].set_xlabel("FPM band point"); ax[1].set_ylabel("2LP+pre / rho  (p = 32771)")
ax[1].set_title("p = 32771, fast law in both arms:\nreversed at mid and high, not at low", fontsize=10)
ax[1].legend(fontsize=7.5, loc="upper left"); ax[1].grid(alpha=0.25)

fig.suptitle("Plan B rerun: genus-3 index calculus against a negation rho with the fast group law",
             fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig("figure.svg"); fig.savefig("figure.png", dpi=160)
print("wrote figure.svg figure.png")
