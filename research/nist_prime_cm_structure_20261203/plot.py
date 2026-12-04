"""Figures for the NIST prime-curve CM study. Plotting only: every number is read from
outputs/*.json or logs/gp_classgroup_*.jsonl (AGENTS.md "Implementation language: no Python").

    <venv with matplotlib>/bin/python -I plot.py   (from the study directory)
"""
import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "tools", "volcano-diagram"))
from volcano_diagram import render  # noqa: E402

CURVES = ["P-192", "P-224", "P-256", "P-384", "P-521"]
BLUE, ORANGE, AQUA, GRAY = "#257de0", "#f47230", "#00b894", "#b8b8b8"
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT, "xtick.color": TEXT2,
    "ytick.color": TEXT2, "axes.spines.top": False, "axes.spines.right": False,
    "svg.fonttype": "none", "font.family": "DejaVu Sans",
})


def load(path):
    with open(os.path.join(HERE, path)) as f:
        return json.load(f)


def shrink_png(path):
    """128-colour palette PNG at the same resolution: keeps each preview under the artifact
    policy's 64 KiB limit for data-suffixed files (docs/artifacts.md). The SVG is the figure of record."""
    from PIL import Image
    Image.open(path).convert("RGB").quantize(colors=128, method=Image.Quantize.MEDIANCUT,
                                             dither=Image.Dither.NONE).save(path, optimize=True)
    if os.path.getsize(path) >= 64 * 1024:
        raise SystemExit(f"{path}: {os.path.getsize(path)} bytes, over the 64 KiB artifact limit")


def save(fig, name):
    out = os.path.join(HERE, "figures", name)
    fig.savefig(out + ".svg", bbox_inches="tight")
    fig.savefig(out + ".png", dpi=150, bbox_inches="tight")
    shrink_png(out + ".png")
    plt.close(fig)


def bits(x):
    return math.log2(abs(x))


def class_groups():
    """Exact (GRH) class groups: native gp runs, else the superseded PARI 2.19 run (labelled)."""
    res = {}
    for c in CURVES:
        for path, src in ((f"logs/native_classgroup_{c}.jsonl", "native/classgroup.c, PARI 2.19.1"),
                          (f"logs/gp_classgroup_{c}.jsonl", "gp 2.15.4"),
                          (f"superseded_python/logs/classgroup_{c}.jsonl", "cypari2 / PARI 2.19.1")):
            p = os.path.join(HERE, path)
            if os.path.exists(p) and os.path.getsize(p) > 0 and c not in res:
                with open(p) as f:
                    rec = json.loads(f.readline())
                rec["source"] = src
                res[c] = rec
    return res


def fig_dk_factors(cm):
    fig, ax = plt.subplots(figsize=(7.2, 2.9))
    for i, c in enumerate(CURVES):
        d = cm[c]
        left = 0.0
        for q in d["D_K_prime_divisors"]:
            w = bits(q)
            ax.barh(i, w, left=left, height=0.55, color=BLUE, edgecolor="white", linewidth=2)
            if w > 18:
                ax.text(left + w / 2, i, f"{len(str(q))} dig", ha="center", va="center",
                        color="white", fontsize=7)
            left += w
        if d["f_pi"] > 1:
            fw = 2 * bits(d["f_pi"])
            ax.barh(i, fw, left=left, height=0.55, color=ORANGE, edgecolor="white", linewidth=0.5)
            left += fw
        ax.plot([bits(d["p"])] * 2, [i - 0.36, i + 0.36], color=TEXT, linewidth=1.5)
        note = f"ω = {d['omega_D_K']}" + (f";  f_π = {d['f_pi']} (orange)" if d["f_pi"] > 1 else "")
        ax.text(max(left, bits(d["p"])) + 3, i, note, va="center", fontsize=7, color=TEXT2)
    ax.set_yticks(range(len(CURVES)), CURVES)
    ax.invert_yaxis()
    ax.set_xlabel("bits (log₂)")
    ax.set_title("|t² − 4p| = f_π²·|D_K|: prime factors of |D_K| (blue, white gaps), f_π² (orange); "
                 "black tick = log₂ p", fontsize=8.5, loc="left", color=TEXT)
    ax.grid(axis="x", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    save(fig, "fig1_dk_factors")


def fig_class_number(cm, cg):
    fig, ax = plt.subplots(figsize=(7.2, 3.2))
    xs = range(len(CURVES))
    for i, c in enumerate(CURVES):
        g = cm[c]["class_number"]["grh_LLS2015"]
        ax.plot([i, i], [g["L1_lower"], g["L1_upper"]], color=GRAY, linewidth=6, solid_capstyle="round")
        ests = cm[c]["class_number"]["euler_product"]
        shades = ["#a8cbf3", "#6aa6ea", "#257de0", "#0f4f99"]
        for k, e in enumerate(ests):
            ax.plot(i - 0.18 + 0.12 * k, e["L1"], "o", markersize=4, color=shades[k])
        if c in cg:
            rec = cg[c]
            L = int(rec["h"]) * math.pi / math.sqrt(abs(int(rec["D_K"])))
            ax.plot(i + 0.3, L, marker="*", markersize=11, color=ORANGE, markeredgecolor="white")
    ax.set_yscale("log")
    ax.set_xticks(list(xs), CURVES)
    ax.set_ylabel("L(1, χ) = h·π / √|D_K|")
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=GRAY, linewidth=6, label="GRH interval (Lamzouri–Li–Soundararajan 2015)")]
    handles += [Line2D([], [], marker="o", linestyle="", color=s, label=f"Euler product over primes ≤ 10{k}")
                for s, k in zip(["#a8cbf3", "#6aa6ea", "#257de0", "#0f4f99"], ["⁴", "⁵", "⁶", "⁷"])]
    handles += [Line2D([], [], marker="*", linestyle="", markersize=11, color=ORANGE,
                       label="exact h from quadclassunit (GRH)")]
    ax.legend(handles=handles, fontsize=7, frameon=False, loc="upper left", ncol=2)
    ax.set_ylim(0.05, 200)
    ax.set_title("Class number of O_K: L(1,χ) estimates, GRH bounds and exact values where computed",
                 fontsize=8.5, loc="left", color=TEXT)
    save(fig, "fig2_class_number")


def fig_splitting(cm):
    primes = [l for l, _ in cm["P-192"]["kronecker_D_K"] if l < 200]
    fig, ax = plt.subplots(figsize=(7.4, 2.4))
    colors = {1: BLUE, -1: "#e3e3e3", 0: ORANGE}
    for i, c in enumerate(CURVES):
        k = dict((l, s) for l, s in cm[c]["kronecker_D_K"])
        for j, l in enumerate(primes):
            ax.add_patch(plt.Rectangle((j + 0.06, i + 0.06), 0.88, 0.88, color=colors[k[l]], linewidth=0))
    ax.set_xlim(0, len(primes))
    ax.set_ylim(len(CURVES), 0)
    ax.set_yticks([i + 0.5 for i in range(len(CURVES))], CURVES)
    ax.set_xticks([j + 0.5 for j in range(len(primes))], primes, fontsize=5.5, rotation=90)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=BLUE, label="split (χ = +1): 2 rational ℓ-isogenies"),
                       Patch(color="#e3e3e3", label="inert (χ = −1): 0"),
                       Patch(color=ORANGE, label="ramified (χ = 0, ℓ | D_K): 1 (P-224, ℓ = 3: 4)")],
              fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3)
    ax.set_title("Splitting of primes ℓ < 200 in K = Q(√D_K) (Kronecker symbol (D_K/ℓ))",
                 fontsize=8.5, loc="left", color=TEXT)
    save(fig, "fig3_splitting")


def fig_lenstra(cm):
    fig, axes = plt.subplots(1, 5, figsize=(7.6, 2.4), sharey=True)
    for ax, c in zip(axes, CURVES):
        g = cm[c]["lenstra_g"]
        ks = list(range(1, len(g) + 1))
        ax.bar(ks, [math.log10(x) if x > 1 else 0 for x in g], color=BLUE, width=0.8)
        ax.set_title(c, fontsize=8, color=TEXT)
        ax.set_xticks([1, 6, 12, 18, 24])
        ax.tick_params(labelsize=7)
        ax.grid(axis="y", color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("log₁₀ g_k")
    fig.supxlabel("extension degree k", fontsize=8)
    fig.suptitle("E(F_q), q = p^k: E(F_q) ≅ Z/g_k × Z/(N_k/g_k) (Lenstra 1996); g_k = 1 (no bar) means cyclic",
                 fontsize=8.5, x=0.01, ha="left", color=TEXT)
    fig.tight_layout()
    save(fig, "fig4_lenstra")


def fig_volcano(vol):
    verts = []
    for v in vol["vertices"]:
        lab = "P-224" if v["is_P224"] else f"v{v['id']}"
        rec = {"id": v["id"], "label": lab, "level": v["level"], "nbrs": v["nbrs"],
               "values": {"phi": v["phi3_roots_in_Fp"]}}
        if v["is_P224"]:
            rec["highlight"] = "the NIST curve"
        verts.append(rec)
    spec = {
        "schema": "volcano-diagram/v3", "ell": 3, "depth": 1,
        "title": "3-isogeny volcano of NIST P-224 over F_p (f_π = 3, height 1) · all 8 curves",
        "subtitle": "outputs/p224_volcano3.json · gp/volcano3.gp (PARI polmodular, polrootsmod)",
        "footnote": "crater: End = O_K (2 curves, the class of the ramified prime above 3 has order 2); "
                    "floor: End = Z[π] (6 curves). Colour = number of F_p-rational 3-isogenies.",
        "metrics": [{"key": "phi", "title": "roots of Φ₃(j, X) in F_p", "label": "rational 3-isogenies"}],
        "vertices": verts,
    }
    with open(os.path.join(HERE, "figures", "fig5_p224_volcano3.diagram.json"), "w") as f:
        json.dump(spec, f, indent=1)
    render(spec, os.path.join(HERE, "figures", "fig5_p224_volcano3"))
    shrink_png(os.path.join(HERE, "figures", "fig5_p224_volcano3.png"))


def main():
    cm = load("outputs/cm_structure.json")
    cg = class_groups()
    fig_dk_factors(cm)
    fig_class_number(cm, cg)
    fig_splitting(cm)
    fig_lenstra(cm)
    fig_volcano(load("outputs/p224_volcano3.json"))
    print("figures written; class groups used:", {c: r["source"] for c, r in cg.items()})


if __name__ == "__main__":
    main()
