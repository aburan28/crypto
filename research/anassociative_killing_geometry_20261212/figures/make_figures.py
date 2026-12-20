#!/usr/bin/env python3
"""
Generate publication-grade SVG + compact PNG (< 64 KiB) figures and records/SUMMARY.md
from records/SUMMARY.json for Anassociative Killing Geometry.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import subprocess


HERE = Path(__file__).resolve().parent
STUDY_ROOT = HERE.parent
SUMMARY_JSON = STUDY_ROOT / "records" / "SUMMARY.json"
SUMMARY_MD = STUDY_ROOT / "records" / "SUMMARY.md"


def esc(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def build_stickelberger_svg(panel: list[dict]) -> str:
    w, h = 820, 400
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" font-family="Helvetica, Arial, sans-serif">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="410" y="26" text-anchor="middle" font-size="14" font-weight="bold" fill="#111827">'
        'Stickelberger / Chebotarev 1D-Subalgebra Stratification Across Ordinary Curves (j != 0, 1728) [pcc:unverified]</text>',
        '<text x="410" y="44" text-anchor="middle" font-size="11" fill="#4b5563">'
        'Unramified point fractions admitting (1, 0, 3) internal 1D subalgebras vs theoretical Galois densities (1/2, 1/3, 1/6)</text>',
    ]

    # Left panel: Bar chart of fractions (x: 65..500, y: 70..330)
    x0, y0, pw, ph = 68, 72, 430, 255
    ymax = 0.60
    lines.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db" stroke-width="1"/>')

    for tick in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6]:
        yy = y0 + ph - (tick / ymax) * ph
        lines.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0+pw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
        lines.append(f'<text x="{x0-8}" y="{yy+4:.1f}" text-anchor="end" font-size="10" fill="#374151">{tick:.2f}</text>')

    # Theoretical horizontal dashed lines
    theo = [
        (0.5, "#1d4ed8", "1/2 = 0.500 (1 subalg)"),
        (1.0 / 3.0, "#059669", "1/3 = 0.333 (0 subalg, cyclic)"),
        (1.0 / 6.0, "#d97706", "1/6 = 0.167 (3 subalgs, split)"),
    ]
    for val, col, _ in theo:
        yy = y0 + ph - (val / ymax) * ph
        lines.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0+pw}" y2="{yy:.1f}" stroke="{col}" stroke-width="1.4" stroke-dasharray="5,4"/>')

    group_w = pw / len(panel)
    bar_w = 22
    colors = ["#2563eb", "#10b981", "#f59e0b"]
    keys = ["subalg_1_odd", "subalg_0_cyclic", "subalg_3_split"]

    for idx, row in enumerate(panel):
        gx = x0 + idx * group_w + group_w / 2
        for b_i, key in enumerate(keys):
            frac = row["fractions"][key]
            bh = (frac / ymax) * ph
            bx = gx + (b_i - 1.5) * (bar_w + 3) + 1.5
            by = y0 + ph - bh
            lines.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w}" height="{bh:.1f}" fill="{colors[b_i]}" opacity="0.88" rx="2"/>')
        lines.append(f'<text x="{gx:.1f}" y="{y0+ph+16}" text-anchor="middle" font-size="10.5" font-weight="bold" fill="#111827">F_{row["p"]}</text>')
        lines.append(f'<text x="{gx:.1f}" y="{y0+ph+30}" text-anchor="middle" font-size="9.5" fill="#6b7280">N={row["unramified_points"]}</text>')

    lines.append(f'<text x="{x0-44}" y="{y0+ph/2:.1f}" text-anchor="middle" font-size="11" fill="#111827" transform="rotate(-90 {x0-44} {y0+ph/2:.1f})">Unramified Curve-Point Fraction</text>')

    # Right panel: Kummer-orbit z-score plot (x: 555..795, y: 72..327)
    zx0, zy0, zpw, zph = 560, 72, 235, 255
    zmax = 3.5
    lines.append(f'<rect x="{zx0}" y="{zy0}" width="{zpw}" height="{zph}" fill="#f9fafb" stroke="#d1d5db" stroke-width="1"/>')
    # |z| <= 3 band
    y_p3 = zy0 + zph / 2 - (3.0 / zmax) * (zph / 2)
    y_m3 = zy0 + zph / 2 + (3.0 / zmax) * (zph / 2)
    lines.append(f'<rect x="{zx0+1}" y="{y_p3:.1f}" width="{zpw-2}" height="{y_m3-y_p3:.1f}" fill="#e0f2fe" opacity="0.45"/>')
    for zt in [-3, -2, -1, 0, 1, 2, 3]:
        zy = zy0 + zph / 2 - (zt / zmax) * (zph / 2)
        sw = "1.3" if zt in (-3, 0, 3) else "0.8"
        sc = "#64748b" if zt in (-3, 3) else ("#111827" if zt == 0 else "#e5e7eb")
        da = ' stroke-dasharray="4,3"' if zt in (-3, 3) else ""
        lines.append(f'<line x1="{zx0}" y1="{zy:.1f}" x2="{zx0+zpw}" y2="{zy:.1f}" stroke="{sc}" stroke-width="{sw}"{da}/>')
        lines.append(f'<text x="{zx0-6}" y="{zy+3.5:.1f}" text-anchor="end" font-size="9.5" fill="#374151">{zt:+d}</text>')

    zkeys = ["z_1_vs_half", "z_0_vs_third", "z_3_vs_sixth"]
    zstep = zpw / len(panel)
    for idx, row in enumerate(panel):
        cx = zx0 + idx * zstep + zstep / 2
        for b_i, zk in enumerate(zkeys):
            zv = row["z_scores_vs_chebotarev"][zk]
            zy = zy0 + zph / 2 - (zv / zmax) * (zph / 2)
            ox = cx + (b_i - 1) * 11
            lines.append(f'<circle cx="{ox:.1f}" cy="{zy:.1f}" r="4.5" fill="{colors[b_i]}" stroke="#ffffff" stroke-width="1"/>')
        lines.append(f'<text x="{cx:.1f}" y="{zy0+zph+16}" text-anchor="middle" font-size="10" font-weight="bold" fill="#111827">F_{row["p"]}</text>')

    lines.append(f'<text x="{zx0+zpw/2:.1f}" y="{zy0+zph+32}" text-anchor="middle" font-size="10" fill="#374151">Kummer-Orbit Binomial z (band |z| &lt;= 3)</text>')

    # Legend at bottom
    leg_y = 382
    leg_items = [
        ("#2563eb", "1 Subalgebra: (Delta_hor/p) = -1 [theory 1/2]"),
        ("#10b981", "0 Subalgebras: Cyclic Horizon A_3 [theory 1/3]"),
        ("#f59e0b", "3 Subalgebras: Total Split [theory 1/6]"),
    ]
    lx = 68
    for col, label in leg_items:
        lines.append(f'<rect x="{lx}" y="{leg_y-9}" width="12" height="12" fill="{col}" rx="2"/>')
        lines.append(f'<text x="{lx+17}" y="{leg_y+1}" font-size="10" fill="#111827">{esc(label)}</text>')
        lx += 250

    lines.append("</svg>\n")
    return "\n".join(lines)


def build_pure_ic_svg(ic_data: dict) -> str:
    w, h = 840, 410
    prim = ic_data["primary"]
    aa = ic_data["aa_replicate"]

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" font-family="Helvetica, Arial, sans-serif">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="420" y="25" text-anchor="middle" font-size="14" font-weight="bold" fill="#111827">'
        '3-Phase Pure Index Calculus Scaling &amp; Cold Operation Ledger (|B| = floor(n^{1/3})) [pcc:unverified]</text>',
        '<text x="420" y="43" text-anchor="middle" font-size="11" fill="#4b5563">'
        'Solid: Primary seed (0x20261212, 5 reps/rung) · Dashed: A/A replicate seed (0x20261213, 5 reps/rung) · 90/90 exact [x]G = Q solves</text>',
    ]

    arms = [
        ("Arm1_Frozen_Arity2_QuotientGCD", "#475569", "Arm 1: Frozen Arity-2 Quotient-GCD (|B|)"),
        ("Arm2_CyclicHorizon_1LP_PatersonStockmeyer_2Core", "#0284c7", "Arm 2: Cyclic-Horizon B U L + Paterson-Stockmeyer + 2-Core"),
        ("Arm3_Arity3_ChiralCascade_QuotientGCD", "#dc2626", "Arm 3: Arity-3 Chiral Cascade on |B| Alone"),
    ]

    def draw_log_panel(px: int, py: int, pw: int, ph: int, metric: str, title: str, ylab: str, lo_exp: int, hi_exp: int):
        lines.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db" stroke-width="1"/>')
        lines.append(f'<text x="{px+pw/2:.1f}" y="{py-10}" text-anchor="middle" font-size="11.5" font-weight="bold" fill="#111827">{esc(title)}</text>')

        for exp in range(lo_exp, hi_exp + 1):
            yy = py + ph - ((exp - lo_exp) / (hi_exp - lo_exp)) * ph
            lines.append(f'<line x1="{px}" y1="{yy:.1f}" x2="{px+pw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
            lines.append(f'<text x="{px-7}" y="{yy+3.5:.1f}" text-anchor="end" font-size="9.5" fill="#374151">10^{exp}</text>')

        xs = [px + 55 + i * ((pw - 110) / (len(prim) - 1)) for i in range(len(prim))]
        for i, r in enumerate(prim):
            lines.append(f'<line x1="{xs[i]:.1f}" y1="{py}" x2="{xs[i]:.1f}" y2="{py+ph}" stroke="#f3f4f6" stroke-width="1"/>')
            lines.append(f'<text x="{xs[i]:.1f}" y="{py+ph+16}" text-anchor="middle" font-size="10" font-weight="bold" fill="#111827">p={r["p"]} (n={r["n"]})</text>')
            lines.append(f'<text x="{xs[i]:.1f}" y="{py+ph+29}" text-anchor="middle" font-size="9.2" fill="#6b7280">|B|={r["fb_size"]} ({r["fb_over_sqrt_n"]:.2f} sqrt(n))</text>')

        def y_of(val: float) -> float:
            lv = math.log10(max(val, 1.0))
            return py + ph - ((lv - lo_exp) / (hi_exp - lo_exp)) * ph

        for arm_key, col, _ in arms:
            # Primary polyline
            pts_p = [(xs[i], y_of(prim[i]["arms"][arm_key][metric])) for i in range(len(prim))]
            d_p = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts_p))
            lines.append(f'<path d="{d_p}" fill="none" stroke="{col}" stroke-width="2.3"/>')
            for i, (x, y) in enumerate(pts_p):
                val = prim[i]["arms"][arm_key][metric]
                lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.3" fill="{col}" stroke="#ffffff" stroke-width="1"/>')
                lbl = f"{val:.0f}" if val < 10000 else f"{val/1e6:.2f}M"
                dy = -8 if arm_key != "Arm2_CyclicHorizon_1LP_PatersonStockmeyer_2Core" else 13
                lines.append(f'<text x="{x:.1f}" y="{y+dy:.1f}" text-anchor="middle" font-size="8.8" font-weight="bold" fill="{col}">{lbl}</text>')

            # A/A dashed polyline
            pts_a = [(xs[i], y_of(aa[i]["arms"][arm_key][metric])) for i in range(len(aa))]
            d_a = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts_a))
            lines.append(f'<path d="{d_a}" fill="none" stroke="{col}" stroke-width="1.5" stroke-dasharray="4,3" opacity="0.8"/>')
            for x, y in pts_a:
                lines.append(f'<rect x="{x-2.8:.1f}" y="{y-2.8:.1f}" width="5.6" height="5.6" fill="#ffffff" stroke="{col}" stroke-width="1.3"/>')

        lines.append(f'<text x="{px-44}" y="{py+ph/2:.1f}" text-anchor="middle" font-size="10.5" fill="#111827" transform="rotate(-90 {px-44} {py+ph/2:.1f})">{esc(ylab)}</text>')

    draw_log_panel(
        68, 76, 330, 245,
        "mean_total_walks",
        "A. End-to-End Group Walk Candidates (Phases 1 + 3)",
        "Mean Candidate EC Walks (log10)",
        0, 3,
    )
    draw_log_panel(
        476, 76, 330, 245,
        "mean_cold_fp_muls",
        "B. Total Cold F_p Multiplications (EC + Quotient-Ring)",
        "Mean Cold F_p Multiplications (log10)",
        4, 8,
    )

    # Legend
    ly = 388
    lx = 55
    for _, col, label in arms:
        lines.append(f'<line x1="{lx}" y1="{ly-4}" x2="{lx+18}" y2="{ly-4}" stroke="{col}" stroke-width="2.5"/>')
        lines.append(f'<circle cx="{lx+9}" cy="{ly-4}" r="3.8" fill="{col}"/>')
        lines.append(f'<text x="{lx+24}" y="{ly}" font-size="9.8" fill="#111827">{esc(label)}</text>')
        lx += 262

    lines.append("</svg>\n")
    return "\n".join(lines)


def build_summary_md(summary: dict) -> str:
    st = summary["structural_and_stickelberger"]
    out = [
        "# Deterministic Verification & Pure-IC Summary (`anassociative_killing_geometry_20261212`)",
        "",
        "Every empirical measurement below carries `[pcc:unverified]` until independently replayed; no speed or sub-`sqrt(n)` claim is made.",
        "",
        "## 1. Exact Algebraic & Cohomological Checks",
        f"- Rational $\\mathbb{{Q}}$ frame recovery & 2-torsion anti-self-duality (`y^2 = x^3 - 2x + 4`): `{st['rational_Q_verified']}` `[pcc:unverified]`",
        f"- Scrambled $\\mathrm{{GL}}_2(\\mathbb{{F}}_{{1009}})$ Clifford spin-sphere & distance-law checks: `{st['gl2_clifford_checks']}/50` `[pcc:unverified]`",
        f"- Exhaustive $E(\\mathbb{{F}}_{{1009}})\\setminus\\{{\\mathcal{{O}}\\}}`$ global derivation rigidity $\\operatorname{{Der}}_K(\\mathfrak{{A}}_P) = \\{{0\\}}$: `{st['e1009_derivation_rigidity_points']}/1022` `[pcc:unverified]`".replace("}`$", "}$"),
        f"- Exhaustive Kodaira–Spencer injection & $W_7$ gauge anomaly vanishing: `{st['e1009_kodaira_spencer_points']}/1022` `[pcc:unverified]`",
        f"- Grassmannian $\\operatorname{{Gr}}(4, W_7)$ collinear vs non-collinear triple checks: `{st['gr4_w7_triple_collinearity_checks']}/50` `[pcc:unverified]`",
        f"- 4D tensor derivation rigidity & 3D $\\operatorname{{Sym}}^2(\\mathfrak{{A}}_P)$ chiral closure: `{st['tensor_4d_derivation_rigidity']}` / `{st['sym2_3d_chiral_closure']}` `[pcc:unverified]`",
        "",
        "## 2. Four-Curve Stickelberger / Chebotarev 1D-Subalgebra Stratification",
        "",
        "| Curve $\\mathbb{F}_p$ | $j(E)$ | $j(E^{\\mathrm{hor}})$ | Unramified $N$ | 1 Subalg ($1/2$) | 0 Subalg ($1/3$) | 3 Subalgs ($1/6$) | Kummer $z_1, z_0, z_3$ |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in st["stickelberger_panel"]:
        f = r["fractions"]
        z = r["z_scores_vs_chebotarev"]
        c = r["counts"]
        out.append(
            f"| $\\mathbb{{F}}_{{{r['p']}}}$ | `{r['j']}` | `{r['j_hor']}` | `{r['unramified_points']}` "
            f"| `{c['subalg_1_odd']}` (`{f['subalg_1_odd']:.3f}`) "
            f"| `{c['subalg_0_cyclic']}` (`{f['subalg_0_cyclic']:.3f}`) "
            f"| `{c['subalg_3_split']}` (`{f['subalg_3_split']:.3f}`) "
            f"| `{z['z_1_vs_half']:+.2f}, {z['z_0_vs_third']:+.2f}, {z['z_3_vs_sixth']:+.2f}` `[pcc:unverified]` |"
        )

    out.extend([
        "",
        "## 3. Multi-Seed 3-Phase Pure Index Calculus Cold Cost Ledger (`90/90` Solves)",
        "",
        "| Seed Arm | Rung ($p, n, |\\mathcal{B}|$) | `$|\\mathcal{B}|/\\sqrt{n}$` | Arm 1 Walks (`FPM`) | Arm 2 Walks (`FPM`) | Arm 3 Walks (`FPM`) | Walk Reduction (Arm 2 / Arm 3) |",
        "|---|---|---:|---:|---:|---:|---:|",
    ])
    for seed_label in ("primary", "aa_replicate"):
        for r in summary["pure_ic_benchmark"][seed_label]:
            a1 = r["arms"]["Arm1_Frozen_Arity2_QuotientGCD"]
            a2 = r["arms"]["Arm2_CyclicHorizon_1LP_PatersonStockmeyer_2Core"]
            a3 = r["arms"]["Arm3_Arity3_ChiralCascade_QuotientGCD"]
            rat = r["ratios_vs_arm1"]
            out.append(
                f"| `{seed_label}` | `p={r['p']}, n={r['n']}, |B|={r['fb_size']}` | `{r['fb_over_sqrt_n']:.3f}` "
                f"| `{a1['mean_total_walks']:.1f}` (`{a1['mean_cold_fp_muls']:.0f}`) "
                f"| `{a2['mean_total_walks']:.1f}` (`{a2['mean_cold_fp_muls']:.0f}`) "
                f"| `{a3['mean_total_walks']:.1f}` (`{a3['mean_cold_fp_muls']:.0f}`) "
                f"| `{rat['arm2_walk_reduction_x']:.2f}x` / `{rat['arm3_walk_reduction_x']:.2f}x` `[pcc:unverified]` |"
            )
    out.append("")
    return "\n".join(out)


def render_png(svg_path: Path, png_path: Path, width: int = 840) -> None:
    subprocess.run(
        ["rsvg-convert", "-w", str(width), "-o", str(png_path), str(svg_path)],
        check=True,
    )
    # Quantize to 64-color indexed palette PNG via system Python PIL if available for <35 KiB crisp vector-text PNGs
    sys_py = Path("/usr/bin/python3")
    if sys_py.exists():
        subprocess.run(
            [
                str(sys_py),
                "-c",
                "import sys; from PIL import Image; p=sys.argv[1]; "
                "im=Image.open(p).convert('RGB').quantize(colors=64, method=Image.Quantize.MEDIANCUT); "
                "im.save(p, optimize=True)",
                str(png_path),
            ],
            check=False,
        )
    for w_try in (720, 620, 540, 480):
        if png_path.stat().st_size < 60000:
            break
        subprocess.run(
            ["rsvg-convert", "-w", str(w_try), "-o", str(png_path), str(svg_path)],
            check=True,
        )
    sz = png_path.stat().st_size
    assert sz < 65536, f"PNG {png_path} is {sz} bytes (>= 64 KiB gate)!"


def main() -> None:
    summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))
    svg1 = HERE / "stickelberger_stratification.svg"
    png1 = HERE / "stickelberger_stratification.png"
    svg2 = HERE / "pure_ic_tradeoff.svg"
    png2 = HERE / "pure_ic_tradeoff.png"

    svg1.write_text(build_stickelberger_svg(summary["structural_and_stickelberger"]["stickelberger_panel"]), encoding="utf-8")
    svg2.write_text(build_pure_ic_svg(summary["pure_ic_benchmark"]), encoding="utf-8")
    render_png(svg1, png1, width=820)
    render_png(svg2, png2, width=840)

    SUMMARY_MD.write_text(build_summary_md(summary), encoding="utf-8")
    for pth in [svg1, png1, svg2, png2, SUMMARY_MD]:
        print(f"[OK] {pth.name}: {pth.stat().st_size} bytes")


if __name__ == "__main__":
    main()
