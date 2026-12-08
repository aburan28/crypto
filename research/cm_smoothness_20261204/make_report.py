#!/usr/bin/env sage-python
# Figure and PDF report for cm_smooth_results.json.  Companion to README.md.
# Run: sage --python make_report.py      (matplotlib ships with Sage only)
# Outputs (next to this file):
#   figures/cm_smoothness_laws.png   150 dpi, 256-colour palette (under 64 KiB)
#   figures/cm_smoothness_laws.pdf
#   REPORT.pdf                       text pages + the figure
# PDF metadata is fixed so that repeated runs give byte-identical files.

import json, os, textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

HERE = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.path.join(HERE, "figures")
PDF_META = {"Title": "CM-smoothness on E(F_p): measured coset laws",
            "Author": "OpenCode session, PR #6900", "CreationDate": None}
MONO = {"family": "DejaVu Sans Mono", "size": 8.5}


def load():
    with open(os.path.join(HERE, "cm_smooth_results.json")) as fh:
        return json.load(fh)


# ----------------------------------------------------------------------
# figure

def make_figure(d):
    os.makedirs(FIGDIR, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))

    # (a) per-class representative count: measured vs lattice estimate
    ax = axes[0]
    names = [r["name"] for r in d["e2"]]
    meas = [r["count_total_median"] for r in d["e2"]]
    est = [r["count_pred_at"][str(r["Xmax"])] for r in d["e2"]]
    ax.loglog(est, meas, "o", color="#1f4e9c", ms=9)
    lo, hi = min(est + meas) * 0.6, max(est + meas) * 1.6
    ax.loglog([lo, hi], [lo, hi], "-", color="#999999", lw=1)
    for n, x, y in zip(names, est, meas):
        ax.annotate("%s (%+.2f%%)" % (n, 100.0 * (y - x) / x), (x, y),
                    textcoords="offset points", xytext=(6, 6), fontsize=8)
    ax.set_xlabel("lattice-point estimate 2 pi X / (N sqrt|Delta|)")
    ax.set_ylabel("measured count, median over classes")
    ax.set_title("(a) E2: representatives of norm <= X = 16 p^2")
    ax.grid(True, which="both", alpha=0.25)

    # (b) Dickman-type calibration: measured vs random-integer model
    ax = axes[1]
    colors = {"p13": "#d62728", "p16": "#ff7f0e", "p19": "#2ca02c", "p22": "#1f4e9c"}
    marks = {0.25: "v", 0.30: "<", 0.35: "s", 0.45: "D", 0.55: "o"}
    for blk in d["e3"]:
        for row in blk["rows"]:
            if row["obs"] <= 0 or row["pred"] <= 0:
                continue
            ax.loglog(row["pred"], row["obs"], marks[row["Bexp"]],
                      color=colors[blk["name"]], ms=8,
                      label=blk["name"] if row["Bexp"] == 0.25 else None)
    lo, hi = 5e-3, 2.0
    ax.loglog([lo, hi], [lo, hi], "-", color="#999999", lw=1)
    ax.loglog([lo, hi], [10 * lo, 10 * hi], ":", color="#bbbbbb", lw=1)
    ax.loglog([lo, hi], [0.1 * lo, 0.1 * hi], ":", color="#bbbbbb", lw=1)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("model: 1 - prod(1 - rho(u)), random-integer norms")
    ax.set_ylabel("measured fraction of smooth classes")
    ax.set_title("(b) E3: calibration (dotted: x10 and /10)")
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(True, which="both", alpha=0.25)

    # (c) collisions without per-class access
    ax = axes[2]
    e = d["e5"][0]
    labels = ["hit, known-log\ntargets", "hit, unknown-log\ntargets",
              "equal-quotient\npairs", "genuine\npairs"]
    measured = [e["hits_known"], e["hits_unknown"], e["quotient_pairs"],
                e["genuine_quotient_pairs"]]
    expected = [e["expected_hits"], e["expected_hits"],
                e["expected_quotient_pairs"], float("nan")]
    xs = range(len(labels))
    ax.bar([x - 0.18 for x in xs], measured, width=0.36, color="#1f4e9c",
           label="measured")
    ax.bar([x + 0.18 for x in xs], expected, width=0.36, color="#bbbbbb",
           label="expected  S*T/N, (S*T)^2/(2N)")
    ax.set_yscale("log")
    ax.set_xticks(list(xs))
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("count (log scale)")
    ax.set_title("(c) E5: collisions without per-class access\n"
                 "S=%d smooth elements, T=%d+%d targets, N=%d"
                 % (e["S"], e["T1"], e["T2"], e["N"]), fontsize=10)
    ax.legend(fontsize=8)
    ax.grid(True, axis="y", which="both", alpha=0.25)

    fig.suptitle("CM-smoothness on E(F_p): measured coset laws "
                 "(seed 20261204; toy instances and p31)")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(FIGDIR, "cm_smoothness_laws.png"), dpi=150)
    fig.savefig(os.path.join(FIGDIR, "cm_smoothness_laws.pdf"), metadata=PDF_META)
    plt.close(fig)
    keep_png_in_git(os.path.join(FIGDIR, "cm_smoothness_laws.png"))


def keep_png_in_git(path, limit=64 << 10):
    """The repository's artifact policy (tools/artifacts/artifacts.py,
    data_min_bytes) keeps a .png in Git only up to 64 KiB. A flat-colour line
    plot survives a 256-colour palette without visible loss, so the 150 dpi
    render is quantized in place instead of being moved to the store."""
    from PIL import Image
    img = Image.open(path).convert("RGB")
    q = img.quantize(colors=256, method=Image.Quantize.FASTOCTREE,
                     dither=Image.Dither.NONE)
    tmp = path + ".tmp"
    q.save(tmp, format="PNG", optimize=True)
    size = os.path.getsize(tmp)
    if size > limit or size >= os.path.getsize(path):
        os.remove(tmp)
        raise SystemExit("figure PNG would not fit the in-Git limit (%d bytes)" % size)
    os.replace(tmp, path)


# ----------------------------------------------------------------------
# PDF report: text pages, then the figure page

def table(header, rows):
    out = [" | ".join(header), "-" * (len(" | ".join(header)))]
    for r in rows:
        out.append(" | ".join(str(c) for c in r))
    return out


def build_text(d):
    L = []
    L += ["CM-smoothness on E(F_p): measured coset laws, and why the structure",
          "gives no relations", ""]
    for line in textwrap.wrap(
            "Research record, OpenCode session of 2026-12-04/05, PR #6900. Toy "
            "curves (seeded random prime-order curves at 2^13, 2^16, 2^19, 2^22) "
            "and one public benchmark curve (y^2 = x^3 - 3x + 21 mod 2147483647). "
            "The result is a negative one for one specific structure. There is no "
            "PCC claim, no leaderboard or benchmark row, and no performance claim.", 100):
        L.append(line)
    L += ["", "Question", "--------"]
    for line in textwrap.wrap(
            "The folklore this note replaces: for finite fields, relations come from "
            "integer or polynomial factorization and smoothness testing; for elliptic "
            "curves there is no analogous notion of smoothness, so index calculus does "
            "not transfer (Akshima et al. v1.0, section 1.3). The knowledge base holds "
            "the correction as an undeveloped claim (IDEA-20260815-3dc025): an order "
            "with a norm sits behind E(F_p) and the missing ingredient is an effective "
            "coordinate. This note asks whether that structure has usable smoothness "
            "statistics and whether it yields relations.", 100):
        L.append(line)
    L += ["", "Setup (definitions; the identities are elementary)", "--------"]
    for line in textwrap.wrap(
            "E/F_p with N = #E(F_p) prime, t = p + 1 - N, Delta = t^2 - 4p < 0. "
            "O = Z[pi] = Z[X]/(X^2 - tX + p); an element (a, b) means a + b pi. "
            "Norm a^2 + t a b + p b^2. nu(a + b pi) = (a + b) mod N, with kernel "
            "(pi - 1)O, spanned by (-1, 1) and (-p, t - 1) of determinant N. "
            "Class C_m = nu^-1(m), a translate of the lattice (pi - 1)O. The point "
            "[k]G is CM-smooth for (B, X) when C_k contains an element of norm at "
            "most X whose prime factors are all at most B. nu is constant on each "
            "class, and every beta in O acts on E(F_p) as the integer nu(beta).", 100):
        L.append(line)
    L += ["", "Instances", "--------"]
    L += table(["id", "p", "t", "N", "Delta"],
               [[r["name"], r["p"], r["t"], r["N"], r["Delta"]] for r in d["e1"]])
    L += ["", "E1: reduced basis of (pi - 1)O", "--------"]
    L += table(["id", "sqrt(N)", "|w1|", "w1", "|w2|", "w2", "covolume"],
               [[r["name"], "%.1f" % pow(r["N"], 0.5), "%.1f" % r["w1len"],
                 "(%d, %d)" % tuple(r["w1"]), "%.1f" % r["w2len"],
                 "(%d, %d)" % tuple(r["w2"]), "%.3e" % r["covol"]] for r in d["e1"]])
    L += ["", "E2: representatives of norm <= X = 16 p^2 per class", "--------"]
    L += table(["id", "classes", "min-norm median / p^2", "min / p^2", "max / p^2",
                "count (median)", "estimate"],
               [[r["name"], r["msamples"], "%.3f" % r["min_norm_median_over_p2"],
                 "%.6f" % (r["min_norm_min"] / (r["Xmax"] // 16)),
                 "%.3f" % (r["min_norm_max"] / (r["Xmax"] // 16)),
                 r["count_total_median"],
                 "%.1f" % r["count_pred_at"][str(r["Xmax"])]] for r in d["e2"]])
    L += ["", "E3: measured / model fraction of smooth classes (512 smallest reps)",
          "--------"]
    for blk in d["e3"]:
        cells = ["%s" % blk["name"]]
        for row in blk["rows"]:
            cells.append("%.3f / %.3f" % (row["obs"], row["pred"]))
        L.append("  ".join(cells))
    L.append("  columns: B = p^0.25, p^0.30, p^0.35, p^0.45, p^0.55")
    L += ["", "E4: two queries with a secret calibration (25 trials per instance)",
          "--------"]
    L += table(["id", "two-query recovery", "any-representative read-off",
                "representatives not 2^20-smooth"],
               [[r["name"], "%d / %d" % (r["oneliner_ok"], r["trials"]),
                 "%d / %d" % (r["anyrep_ok"], r["trials"]),
                 "%d / %d" % (r["reps_nonsmooth"], r["trials"])] for r in d["e4"]])
    e = d["e5"][0]
    L += ["", "E5: collisions without per-class access (p16)", "--------"]
    L += table(["quantity", "measured", "expected"],
               [["smooth elements found (of %d sampled)" % e["tried"], e["S"], "n/a"],
                ["class indices hitting a known-log target", e["hits_known"],
                 "%.1f" % e["expected_hits"]],
                ["class indices hitting an unknown-log target", e["hits_unknown"],
                 "%.1f" % e["expected_hits"]],
                ["pairs with equal quotient nu(alpha)/u", e["quotient_pairs"],
                 "%.0f" % e["expected_quotient_pairs"]],
                ["of which pairs of two genuine hits", e["genuine_quotient_pairs"],
                 "n/a"]])
    L += ["", "Reading (the session's interpretation; unverified assertion)",
          "--------"]
    for line in textwrap.wrap(
            "The statistics are those of a smoothness notion: the count law holds to "
            "within 1% and the smoothness rate follows the shape of the Dickman curve, "
            "with a small-prime excess that fades as B grows. Exposure inverts the "
            "method: any routine that returns a point's class index gives the discrete "
            "logarithm in two queries, with a representative that need not be smooth, "
            "so a class oracle is the answer rather than a first step. Without "
            "exposure the structure does not concentrate: hits land at S*T/N on "
            "known-log and unknown-log targets alike, and the quotient pairs meant to "
            "isolate the calibration are 99.997% false. Nothing here is a lower bound; "
            "E5 is one toy instance, and other candidate structures are not addressed.",
            100):
        L.append(line)
    L += ["", "Sources checked (knowledge base)", "--------",
          "IDEA-20260815-3dc025",
          "    sha256:719841eabb00236186f89335d26690b9195eef0d2a044170fcd1c734f86e9ec1",
          "G32-002 batch (research_goals_20261121_ic_tranche2_batch)",
          "    sha256:b5cde9d0473bbdb856c7422bc33abd87ae98ae6ad4854e65cf2739583ab7c18c",
          "IDEA-20260726-004 (oracle simulability battery)",
          "    sha256:7c1b3d7bfe3053738c236d16d3b841a7a66d23f5a06cd4676699302873f1a07a",
          "ecdlp_relation_preprocessing_accounting_20260718",
          "    sha256:04e51d8f31bd01551a1a4a618909db497e773c1372011649762f8cf622d6a3bf",
          "",
          "Reproduction: sage --python cm_smooth.py; sage --python make_report.py;",
          "shasum -c RESULTS_HASHES.txt.  Seeds: seed-manifest.json."]
    return L


def make_report(d):
    lines = build_text(d)
    per_page = 62
    pages = [lines[i:i + per_page] for i in range(0, len(lines), per_page)]
    out = os.path.join(HERE, "REPORT.pdf")
    with PdfPages(out, metadata=PDF_META) as pdf:
        for n, page in enumerate(pages):
            fig = plt.figure(figsize=(8.5, 11))
            fig.text(0.07, 0.95, "\n".join(page), ha="left", va="top", **MONO)
            fig.text(0.92, 0.03, "page %d" % (n + 1), ha="right", **MONO)
            pdf.savefig(fig)
            plt.close(fig)
        fig = plt.figure(figsize=(11, 8.5))
        ax = fig.add_axes([0.03, 0.05, 0.94, 0.88])
        ax.imshow(plt.imread(os.path.join(FIGDIR, "cm_smoothness_laws.png")))
        ax.set_axis_off()
        pdf.savefig(fig)
        plt.close(fig)
    return out


if __name__ == "__main__":
    d = load()
    make_figure(d)
    print("wrote figures/cm_smoothness_laws.png, figures/cm_smoothness_laws.pdf")
    print("wrote %s" % make_report(d))
