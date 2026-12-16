"""Report graphic for the negation-map step-count audit.

Writes RESULTS/negation_ratio.svg, .png and FINDINGS.pdf.
Data are the measured geometric-mean ratios in FINDINGS.md section 3.

  python3 -I make_visuals.py
"""
import math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

BITS = [16, 20, 24]
RATIO_2CYC = [0.620, 0.692, 0.700]   # standard 2-cycle escape
RATIO_BUMP = [0.687, 0.821, 1.060]   # weak bump escape
PAIRED     = ["21/24", "20/24", "8/20"]
TARGET = 1/math.sqrt(2)

# The document's own rows, from RESULTS/table_recompute.txt (steps / discounted
# sqrt(pi n/8) prediction), converted to the same "fraction of plain rho" axis
# by dividing by sqrt(2): a value of 1.0 means "no gain from the map".
DOC_BITS = [36, 40, 44, 48, 52, 56]
DOC_OVER_UNDISC = [1.980, 1.012, 1.264, 1.681, 1.631, 1.093]

def main():
    os.makedirs("RESULTS", exist_ok=True)
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))

    ax.axhline(TARGET, color="#2a7", ls="--", lw=1.6,
               label=f"full $\\sqrt{{2}}$ gain  ({TARGET:.3f})")
    ax.axhline(1.0, color="#999", ls=":", lw=1.4, label="no gain from the map")
    ax.plot(BITS, RATIO_2CYC, "o-", color="#1b6ca8", lw=2.2, ms=8,
            label="negation + standard 2-cycle escape")
    ax.plot(BITS, RATIO_BUMP, "s-", color="#c0392b", lw=2.2, ms=8,
            label="negation + weak escape")
    for x, y, n in zip(BITS, RATIO_2CYC, PAIRED):
        ax.annotate(f"{y:.3f}\n({n})", (x, y), textcoords="offset points",
                    xytext=(0, -30), ha="center", fontsize=8, color="#1b6ca8")
    for x, y in zip(BITS, RATIO_BUMP):
        ax.annotate(f"{y:.3f}", (x, y), textcoords="offset points",
                    xytext=(0, 10), ha="center", fontsize=8, color="#c0392b")
    ax.set_xlabel("curve size (bits)")
    ax.set_ylabel("steps with map / steps without  (paired, geo. mean)")
    ax.set_title("Does the negation map pay?\nescape quality straddles the whole $\\sqrt{2}$")
    ax.set_xticks(BITS); ax.set_ylim(0.50, 1.18)
    ax.legend(fontsize=8, loc="center left"); ax.grid(alpha=.3)

    ax2.axhline(1.0, color="#999", ls=":", lw=1.4,
                label="plain-rho expectation $\\sqrt{\\pi n/4}$")
    ax2.axhline(1/math.sqrt(2), color="#2a7", ls="--", lw=1.6,
                label="where a working map should sit")
    ax2.plot(DOC_BITS, DOC_OVER_UNDISC, "^-", color="#8e44ad", lw=2.2, ms=8,
             label="measured rows, RESEARCH_PRIME_FAST_ECDLP.md §2")
    ax2.set_xlabel("curve size (bits)")
    ax2.set_ylabel("measured steps / undiscounted prediction")
    ax2.set_title("The document's walk-dominated rows\n"
                  "sit ~1.4x ABOVE plain rho (geo. mean)")
    ax2.set_xticks(DOC_BITS); ax2.set_ylim(0.55, 2.15)
    ax2.legend(fontsize=8, loc="upper right"); ax2.grid(alpha=.3)

    fig.tight_layout()
    fig.savefig("RESULTS/negation_ratio.svg")
    fig.savefig("RESULTS/negation_ratio.png", dpi=160)

    with PdfPages("FINDINGS.pdf") as pdf:
        pdf.savefig(fig)
        f2 = plt.figure(figsize=(8.27, 11.69))
        f2.text(0.07, 0.95, "Prime-field fast-rho: does the negation map pay?",
                fontsize=15, weight="bold", va="top")
        body = (
"research/prime_rho_negation_audit_20261216 - PR #8439 - all [pcc:unverified]\n"
"Toy/synthetic curves. Step counts only; no timing claim, no benchmarks/ row.\n"
"\n"
"THE ITEM SPLITS IN TWO\n"
"  A. Does the negation map pay its sqrt(2)?  -> about STEP COUNTS,\n"
"     host-independent, needs NO idle host.\n"
"  B. Why is the 56-bit rate 1.3e7 steps/s vs ~1e8/s implied?  -> about\n"
"     STEPS PER SECOND, does need an idle host. Not attempted (see blockers).\n"
"\n"
"FINDINGS\n"
"  1. PR #8045, which docs/ACTIVE.md says corrected the claim at\n"
"     RESEARCH_PRIME_FAST_ECDLP.md:97, is OPEN and UNMERGED. main still reads\n"
"     'the negation map is delivering its sqrt(2)'. That file's last touch is\n"
"     1e85fdf181 'Restore main content deleted by sparse branch merges' - the\n"
"     same commit ACTIVE.md item 78 blames for the reproduction.lock mismatches.\n"
"  2. Recomputing all 11 rows reproduces ACTIVE.md exactly: 10/11 above the\n"
"     discounted sqrt(pi n/8), geometric mean 1.5744. Not stated there: on the\n"
"     walk-dominated rows (>=36 bits) the counts are 1.40x the UNdiscounted\n"
"     expectation, and the 32-bit row is a 0.448x outlier the other way.\n"
"  3. Independent three-arm A/B (no shared code with rho_parallel), metric =\n"
"     steps to a collision yielding a log that passes k*G == Q:\n"
"       - tracks theory within 1-3% (plain 1.290 vs 1.2533 at 16 bits)\n"
"       - standard 2-cycle escape: ratio 0.620 / 0.692 / 0.700 at 16/20/24\n"
"         bits against the 0.7071 predicted - the map pays, and agreement\n"
"         tightens with size\n"
"       - weak escape: 0.687 / 0.821 / 1.060 - the gain is gone by 24 bits\n"
"       - no escape: the walk STALLED in 67 of 68 trials\n"
"\n"
"CONCLUSION\n"
"  The sqrt(2) is real and attainable; whether it materializes is decided by\n"
"  fruitless-cycle handling. So the document's ~1.4x excess over plain rho is\n"
"  NOT intrinsic to the negation map - it localizes to the repository's own\n"
"  rho_parallel or to its step accounting, and is diagnosable WITHOUT an idle\n"
"  host, because it is a step-count question.\n"
"\n"
"BLOCKERS (not attempted, with the resource that broke)\n"
"  - Idle-host steps/s measurement: needs isolab-eks + owner-frozen task card\n"
"    (CLAUDE.md 9a). Loading instructions does not authorize an experiment.\n"
"  - Native A/B of rho_parallel: full crypto_lib build needs ~1.5 GB target/;\n"
"    this container had ~0.9 GB free after reclaiming 790 MB of stale artifacts.\n"
"  - Resume checkpoint: S3 upload unavailable (no profile / token), the\n"
"    credential blocker ACTIVE.md item 79 records as standing since 2026-11-25.\n"
        )
        f2.text(0.07, 0.90, body, fontsize=8.3, family="monospace", va="top")
        pdf.savefig(f2)
    print("wrote RESULTS/negation_ratio.svg, .png and FINDINGS.pdf")

main()
