#!/usr/bin/env python3
"""Lay out recorded values from the Hexagon ingest as figures. Computes nothing."""
import json, pathlib, collections
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

HERE = pathlib.Path(__file__).resolve().parent.parent
FIG = HERE / "figures"
INK, MUTED = "#183249", "#5b6b7c"
C = {"none": "#c0564f", "some": "#d9a441", "all": "#2f7d6f", "grid": "#d9dee3"}

prof = json.loads((HERE / "catalog" / "corpus-profile.json").read_text())
screened = json.loads((HERE / "catalog" / "screened.json").read_text())
works = json.loads(__import__("gzip").open(HERE / "catalog" / "catalog-20261218.json.gz", "rt").read())

def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.yaxis.grid(True, color=C["grid"], lw=.7); ax.set_axisbelow(True)

# ---- Figure 1: corpus profile -------------------------------------------------
months = sorted(prof["by_month"])
bym = collections.Counter((w["publishedAt"][:7], w.get("humanUnderstanding") or "none") for w in works)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.2, 4.1), gridspec_kw={"width_ratios": [1.25, 1]})
bottom = [0] * len(months)
for lab in ("all", "some", "none"):
    vals = [bym[(m, lab)] for m in months]
    a1.bar(months, vals, bottom=bottom, color=C[lab], label=f'human understanding: {lab}', width=.62)
    bottom = [b + v for b, v in zip(bottom, vals)]
for m, t in zip(months, bottom):
    a1.text(m, t + 45, f"{t:,}", ha="center", fontsize=9, color=INK)
a1.set_title("Hexagon deposits per month", color=INK, fontsize=11, loc="left")
a1.set_ylabel("works published", color=MUTED, fontsize=9)
a1.set_xlabel("2026-12 is incomplete (to the 18th)", color=MUTED, fontsize=8)
a1.legend(frameon=False, fontsize=8.5, loc="upper left")
style(a1)

subs = list(prof["by_primary_subject"].items())[:9][::-1]
a2.barh([s for s, _ in subs], [n for _, n in subs], color="#3f6d8f", height=.62)
for i, (s, n) in enumerate(subs):
    a2.text(n + 14, i, f"{n:,}", va="center", fontsize=8.5, color=INK)
a2.set_title(f"Primary subject, top 9 of {len(prof['by_primary_subject'])}", color=INK, fontsize=11, loc="left")
a2.set_xlabel("works", color=MUTED, fontsize=9)
style(a2); a2.xaxis.grid(True, color=C["grid"], lw=.7); a2.yaxis.grid(False)
fig.suptitle(f"Hexagon corpus, {prof['works']:,} works, {prof['published_from']} to {prof['published_to']}"
             f"  ·  {prof['authorship_mode'].get('human',0)} claim a human author",
             color=INK, fontsize=12.5, x=.012, ha="left", y=.995)
fig.tight_layout(rect=[0, 0, 1, .93])
fig.savefig(FIG / "corpus-profile.svg"); fig.savefig(FIG / "corpus-profile.png", dpi=200); fig.savefig(FIG / "corpus-profile.pdf")
plt.close(fig)

# ---- Figure 2: reported cost exponents ---------------------------------------
# Every value is REPORTED by the cited source or DERIVED there; none is measured here.
rows = [
 ("Pollard rho (matched reference)",                 128.0,  192.0, "#2f7d6f", "reference"),
 ("Kiltz weight-table preprocessing\n(2612.03686 Layer 2, App. A)", 132.33, 162.01, "#d9a441", "modelled"),
 ("Zhang bound at D*=1\n(lab's own reading, 2026-12-16)", 168.0, None, "#7a5ea8", "derived"),
 ("Kiltz one modelled core call\n(2612.03686 accounting check)", 6997.17, 8695.17, "#c0564f", "modelled"),
]
fig, ax = plt.subplots(figsize=(10.4, 4.3))
y = range(len(rows))
for i, (lab, v256, v384, col, kind) in enumerate(rows):
    ax.barh(i - .17, v256, height=.32, color=col, label="256-bit" if i == 0 else None)
    ax.text(v256 * 1.05, i - .17, f"2^{v256:,.0f}" if v256 > 1000 else f"2^{v256:.2f}".rstrip('0').rstrip('.'),
            va="center", fontsize=8.5, color=INK)
    if v384 is not None:
        ax.barh(i + .17, v384, height=.32, color=col, alpha=.45, label="384-bit" if i == 0 else None)
        ax.text(v384 * 1.05, i + .17, f"2^{v384:,.0f}" if v384 > 1000 else f"2^{v384:.2f}".rstrip('0').rstrip('.'),
                va="center", fontsize=8.5, color=MUTED)
ax.set_yticks(list(y)); ax.set_yticklabels([r[0] for r in rows], fontsize=9, color=INK)
ax.set_xscale("log"); ax.set_xlim(60, 40000)
ax.set_xlabel("base-two exponent of the reported bit-operation count (log scale)", color=MUTED, fontsize=9)
ax.axvline(128, color="#2f7d6f", ls=":", lw=1.2)
ax.text(131, -.62, "rho at 256 bits", color="#2f7d6f", fontsize=8.5)
ax.set_title("Reported cost of the December 2026 L[1/2] ECDLP route against matched rho\n"
             "nothing here is measured in this lab; every value is the exponent its source reports or derives",
             color=INK, fontsize=11, loc="left", pad=14)
ax.set_ylim(-.95, len(rows) - .3)
ax.legend(frameon=False, fontsize=8.5, loc="lower right")
style(ax); ax.xaxis.grid(True, color=C["grid"], lw=.7); ax.yaxis.grid(False)
fig.tight_layout()
fig.savefig(FIG / "reported-cost-exponents.svg"); fig.savefig(FIG / "reported-cost-exponents.png", dpi=200); fig.savefig(FIG / "reported-cost-exponents.pdf")
plt.close(fig)

# ---- Figure 3: labelled attachment diagram -----------------------------------
stages = ["factor base", "decomposition", "solver\n(Groebner/F4)", "linear algebra", "transfer"]
attach = {
 0: [("2612.00647  coverage |mF| ~ p/m!", "Lean 4, unconditional", C["some"]),
     ("2612.02823  zero sums <= 2 ord_p N", "Lean, 64^m -> 4^m", C["some"])],
 1: [("2612.02872  Semaev valuations", "Lean, sharp ineq.", C["some"]),
     ("2612.01188  interval obstructions", "sign-rank bounds", C["some"])],
 2: [("(nothing new on Hexagon)", "screen found none", C["grid"])],
 3: [("(nothing new on Hexagon)", "screen found none", C["grid"])],
 4: [("2612.02490 / 2612.03048  L[1/2]", "no operational break", C["none"]),
     ("2612.01628  lattice Gaussian sums", "smoothness-free", C["none"])],
}
fig, ax = plt.subplots(figsize=(11.4, 4.6))
ax.set_xlim(0, 10.6); ax.set_ylim(0, 5.1); ax.axis("off")
for i, s in enumerate(stages):
    x = .25 + i * 2.06
    ax.add_patch(FancyBboxPatch((x, 3.85), 1.78, .82, boxstyle="round,pad=0.03,rounding_size=.08",
                                fc="#eef2f5", ec=MUTED, lw=.9))
    ax.text(x + .89, 4.26, s, ha="center", va="center", fontsize=9.5, color=INK, weight="bold")
    if i < len(stages) - 1:
        ax.add_patch(FancyArrowPatch((x + 1.82, 4.26), (x + 2.02, 4.26), arrowstyle="-|>",
                                     mutation_scale=11, color=MUTED, lw=1.1))
    for j, (name, note, col) in enumerate(attach.get(i, [])):
        yy = 3.0 - j * 1.22
        ax.add_patch(FancyBboxPatch((x - .02, yy - .52), 1.88, .92,
                                    boxstyle="round,pad=0.03,rounding_size=.07",
                                    fc="white", ec=col, lw=1.6))
        ax.text(x + .92, yy + .14, name, ha="center", fontsize=7.6, color=INK)
        ax.text(x + .92, yy - .22, note, ha="center", fontsize=7.0, color=MUTED, style="italic")
        ax.plot([x + .89, x + .89], [yy + .40, 3.85], color=col, lw=1.0, ls="--", zorder=0)
ax.text(0, .22, "Box colour: amber = checkable against the lab's own measurements;  red = headline claim, "
                "reviewed and not an operational break;  grey = nothing found.\n"
                "No statement in this diagram is verified by this lab. Every entry is a Hexagon record "
                "identifier; see README.md for status and evidence.",
        fontsize=7.4, color=MUTED)
ax.set_title("Where the December 2026 Hexagon findings attach to the lab's index-calculus pipeline",
             color=INK, fontsize=12, loc="left", pad=6)
fig.tight_layout()
fig.savefig(FIG / "pipeline-attachment.svg"); fig.savefig(FIG / "pipeline-attachment.png", dpi=200); fig.savefig(FIG / "pipeline-attachment.pdf")
plt.close(fig)
print("wrote:", sorted(p.name for p in FIG.iterdir()))
