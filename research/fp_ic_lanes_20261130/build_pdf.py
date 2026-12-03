"""Build REPORT.pdf: summary figure + lane figures. Run from this directory."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.image as mpimg

# Summary graph: exponent of total cost per arm (values from lane NOTES/results, [pcc:unverified])
rows = [("Prime31 IC (measured, ledger)", 2/3, None),
        ("L1 collision 4-sum, β=1/5 (relation phase)", 0.563, (0.558, 0.569)),
        ("L3 Joux–Vitse IC on E(F_{q^5}) vs Q", 0.370, (0.338, 0.401)),
        ("L3 matched rho vs Q", 0.520, (0.480, 0.559)),
        ("target r^(2/5)", 0.4, None), ("rho r^(1/2)", 0.5, None)]
figs = ["L1_fourSum/fig_theta.png", "L2_retune/fig_additions_vs_B.png",
        "L3_jv_q5/fig_cost_vs_Q.png", "L4_leads/fig_f4_degree_vs_N.png",
        "L4_leads/fig_flint_vs_baseline.png"]
fig, ax = plt.subplots(figsize=(8.5, 4.2))
for i, (lab, e, ci) in enumerate(rows):
    err = None if ci is None else [[e - ci[0]], [ci[1] - e]]
    ax.errorbar(e, i, xerr=err, fmt="o", color="#1f6feb" if ci else "#57606a", capsize=4)
ax.axvline(0.5, ls="--", color="#cf222e", lw=1); ax.axvline(0.4, ls=":", color="#1a7f37", lw=1)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows], fontsize=8)
ax.set_xlabel("cost exponent (log cost / log group size)"); ax.invert_yaxis()
ax.set_title("Prime-field IC lanes 2026-11-30: exponents [pcc:unverified]", fontsize=10)
fig.tight_layout(); fig.savefig("fig_exponents.svg"); fig.savefig("fig_exponents.png", dpi=150)
with PdfPages("REPORT.pdf") as pdf:
    import textwrap
    lines = []
    for ln in open("REPORT.md").read().splitlines():
        lines += textwrap.wrap(ln, 105) or [""]
    for k in range(0, len(lines), 62):
        t = plt.figure(figsize=(8.5, 11))
        t.text(0.04, 0.97, "\n".join(lines[k:k+62]), va="top", family="monospace", fontsize=7.2)
        pdf.savefig(t); plt.close(t)
    pdf.savefig(fig)
    for f in figs:
        p = plt.figure(figsize=(8.5, 6)); a = p.add_axes([0, 0, 1, 0.95]); a.imshow(mpimg.imread(f))
        a.axis("off"); p.suptitle(f, fontsize=9); pdf.savefig(p); plt.close(p)
print("ok")
