#!/usr/bin/env python3
"""
Generate publication-grade SVG + compact PNG (< 64 KiB) figures and records/SUMMARY.md
for Stage-IV Anassociative Killing Geometry (akg_barycentric_isogeny_etale_ic_20261213).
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


def build_etale_crossover_svg(summary: dict) -> str:
    prof = summary["three_way_algebraic_parity"]["per_candidate_poly_fpm_profile"]
    iso = summary["barycentric_isogeny_panel"]
    w, h = 850, 405

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" font-family="Helvetica, Arial, sans-serif">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="425" y="25" text-anchor="middle" font-size="13.8" font-weight="bold" fill="#111827">'
        'Etale-CRT Quotient Decomposition &amp; Barycentric Magma Isogeny Verification [pcc:unverified]</text>',
        '<text x="425" y="43" text-anchor="middle" font-size="10.8" fill="#4b5563">'
        'Left: Per-candidate polynomial F_p-muls (3,000/3,000 3-way parity, 0 failures) · Right: Odd-prime Barycentric Magma Isogenies (j != 0, 1728)</text>',
    ]

    # Left panel: Per-candidate poly FPM log10 vs |B|
    px, py, pw, ph = 68, 76, 415, 250
    lo_e, hi_e = 2, 6
    lines.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db" stroke-width="1"/>')
    lines.append(f'<text x="{px+pw/2:.1f}" y="{py-10}" text-anchor="middle" font-size="11.2" font-weight="bold" fill="#111827">A. Per-Candidate Polynomial F_p-Muls vs |B|</text>')

    for exp in range(lo_e, hi_e + 1):
        yy = py + ph - ((exp - lo_e) / (hi_e - lo_e)) * ph
        lines.append(f'<line x1="{px}" y1="{yy:.1f}" x2="{px+pw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
        lines.append(f'<text x="{px-7}" y="{yy+3.5:.1f}" text-anchor="end" font-size="9.5" fill="#374151">10^{exp}</text>')

    xs = [px + 30 + i * ((pw - 60) / (len(prof) - 1)) for i in range(len(prof))]
    for i, r in enumerate(prof):
        lines.append(f'<line x1="{xs[i]:.1f}" y1="{py}" x2="{xs[i]:.1f}" y2="{py+ph}" stroke="#f3f4f6" stroke-width="1"/>')
        lines.append(f'<text x="{xs[i]:.1f}" y="{py+ph+15}" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#111827">|B|={r["fb_size"]}</text>')
        lines.append(f'<text x="{xs[i]:.1f}" y="{py+ph+27}" text-anchor="middle" font-size="8.6" fill="#6b7280">p={r["p"]}</text>')

    def y_of(val: float) -> float:
        lv = math.log10(max(val, 1.0))
        return py + ph - ((lv - lo_e) / (hi_e - lo_e)) * ph

    series = [
        ("s3_unfactored_poly_fpm_per_cand", "#475569", "Stage-III Unfactored R_B (XGCD+PS+GCD)"),
        ("s4_etale_remtree_poly_fpm_per_cand", "#0284c7", "Stage-IV Etale-CRT + Subproduct RemTree"),
        ("s4_etale_horner_poly_fpm_per_cand", "#059669", "Stage-IV Etale-CRT + Monic Horner"),
    ]
    for key, col, _ in series:
        pts = [(xs[i], y_of(prof[i][key])) for i in range(len(prof))]
        d_str = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.2"/>')
        for i, (x, y) in enumerate(pts):
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.0" fill="{col}" stroke="#ffffff" stroke-width="1"/>')
            if i in (0, 2, 5):
                val = prof[i][key]
                lbl = f"{val:.0f}" if val < 10000 else f"{val/1000:.0f}k"
                dy = -8 if key != "s4_etale_horner_poly_fpm_per_cand" else 13
                lines.append(f'<text x="{x:.1f}" y="{y+dy:.1f}" text-anchor="middle" font-size="8.5" font-weight="bold" fill="{col}">{lbl}</text>')

    lines.append(f'<text x="{px-44}" y="{py+ph/2:.1f}" text-anchor="middle" font-size="10.5" fill="#111827" transform="rotate(-90 {px-44} {py+ph/2:.1f})">Polynomial F_p-Muls / Candidate</text>')

    # Right panel: Barycentric Magma Isogeny verification bars
    rx, ry, rw, rh = 540, 76, 285, 250
    lines.append(f'<rect x="{rx}" y="{ry}" width="{rw}" height="{rh}" fill="#f9fafb" stroke="#d1d5db" stroke-width="1"/>')
    lines.append(f'<text x="{rx+rw/2:.1f}" y="{ry-10}" text-anchor="middle" font-size="11.2" font-weight="bold" fill="#111827">B. Barycentric Magma Isogenies Verified</text>')

    ymax_iso = 8500.0
    for tick in [0, 2000, 4000, 6000, 8000]:
        yy = ry + rh - (tick / ymax_iso) * rh
        lines.append(f'<line x1="{rx}" y1="{yy:.1f}" x2="{rx+rw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
        lines.append(f'<text x="{rx-6}" y="{yy+3.5:.1f}" text-anchor="end" font-size="9.2" fill="#374151">{tick}</text>')

    gw = rw / len(iso)
    bw = 20
    for idx, r in enumerate(iso):
        gx = rx + idx * gw + gw / 2
        h_alg = (r["algebras_verified"] / ymax_iso) * rh
        h_cob = (r["coboundaries_w7_verified"] / ymax_iso) * rh
        lines.append(f'<rect x="{gx-bw-2:.1f}" y="{ry+rh-h_alg:.1f}" width="{bw}" height="{h_alg:.1f}" fill="#7c3aed" rx="2"/>')
        lines.append(f'<rect x="{gx+2:.1f}" y="{ry+rh-h_cob:.1f}" width="{bw}" height="{h_cob:.1f}" fill="#db2777" rx="2"/>')
        lines.append(f'<text x="{gx:.1f}" y="{ry+rh+15}" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#111827">ell={r["ell"]}</text>')
        lines.append(f'<text x="{gx:.1f}" y="{ry+rh+27}" text-anchor="middle" font-size="8.5" fill="#6b7280">F_{r["p"]} ({r["j_source"]}-&gt;{r["j_quotient"]})</text>')

    # Legend
    ly = 385
    leg = [
        ("#475569", "Stage-III Unfactored R_B"),
        ("#0284c7", "Stage-IV Etale-CRT RemTree"),
        ("#059669", "Stage-IV Etale-CRT Horner"),
        ("#7c3aed", "Algebras A_{phi(P)} Verified"),
        ("#db2777", "W_7 Coboundaries Transported"),
    ]
    lx = 35
    for col, lbl in leg:
        lines.append(f'<rect x="{lx}" y="{ly-9}" width="11" height="11" fill="{col}" rx="2"/>')
        lines.append(f'<text x="{lx+15}" y="{ly}" font-size="9.3" fill="#111827">{esc(lbl)}</text>')
        lx += 163

    lines.append("</svg>\n")
    return "\n".join(lines)


def build_six_rung_svg(ic_data: dict) -> str:
    prim = ic_data["primary"]
    aa = ic_data["aa_replicate"]
    w, h = 860, 415

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" font-family="Helvetica, Arial, sans-serif">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="430" y="25" text-anchor="middle" font-size="13.8" font-weight="bold" fill="#111827">'
        '6-Rung 3-Phase Pure Index Calculus Scaling Up to 18-Bit Prime Order (240/240 Instances) [pcc:unverified]</text>',
        '<text x="430" y="43" text-anchor="middle" font-size="10.8" fill="#4b5563">'
        'Solid: Primary (0x20261213) · Dashed: A/A (0x20261214) · |B| = max(8, floor(n^{1/3})) in {8..63} · |B|/sqrt(n) in [0.123, 0.357]</text>',
    ]

    arms = [
        ("S3_Arm1_Unfactored_Arity2_RB", "#475569", "S3-Arm1: Unfactored R_B Arity-2"),
        ("S4_Arm3_EtaleCRT_RemTree_Arity2", "#0284c7", "S4-Arm3: Etale-CRT RemTree Arity-2"),
        ("S4_Arm2_EtaleCRT_Horner_Arity2", "#059669", "S4-Arm2: Etale-CRT Horner Arity-2"),
        ("S4_Arm4_ConeSimplex_EtaleCRT_Arity3", "#dc2626", "S4-Arm4: ConeSimplex Etale-CRT Arity-3"),
    ]

    def draw_panel(px: int, py: int, pw: int, ph: int, metric: str, title: str, ylab: str, lo_e: int, hi_e: int):
        lines.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db" stroke-width="1"/>')
        lines.append(f'<text x="{px+pw/2:.1f}" y="{py-10}" text-anchor="middle" font-size="11.2" font-weight="bold" fill="#111827">{esc(title)}</text>')

        for exp in range(lo_e, hi_e + 1):
            yy = py + ph - ((exp - lo_e) / (hi_e - lo_e)) * ph
            lines.append(f'<line x1="{px}" y1="{yy:.1f}" x2="{px+pw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
            lines.append(f'<text x="{px-7}" y="{yy+3.5:.1f}" text-anchor="end" font-size="9.3" fill="#374151">10^{exp}</text>')

        xs = [px + 28 + i * ((pw - 56) / (len(prim) - 1)) for i in range(len(prim))]
        for i, r in enumerate(prim):
            lines.append(f'<line x1="{xs[i]:.1f}" y1="{py}" x2="{xs[i]:.1f}" y2="{py+ph}" stroke="#f3f4f6" stroke-width="1"/>')
            plbl = f"{r['p']}" if r["p"] < 100000 else "262k"
            lines.append(f'<text x="{xs[i]:.1f}" y="{py+ph+15}" text-anchor="middle" font-size="9.2" font-weight="bold" fill="#111827">p={plbl}</text>')
            lines.append(f'<text x="{xs[i]:.1f}" y="{py+ph+27}" text-anchor="middle" font-size="8.5" fill="#6b7280">|B|={r["fb_size"]}</text>')

        def y_of(val: float) -> float:
            lv = math.log10(max(val, 1.0))
            return py + ph - ((lv - lo_e) / (hi_e - lo_e)) * ph

        for arm_key, col, _ in arms:
            pts_p = [(xs[i], y_of(prim[i]["arms"][arm_key][metric])) for i in range(len(prim))]
            d_p = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts_p))
            lines.append(f'<path d="{d_p}" fill="none" stroke="{col}" stroke-width="2.1"/>')
            for x, y in pts_p:
                lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="{col}" stroke="#ffffff" stroke-width="0.9"/>')

            pts_a = [(xs[i], y_of(aa[i]["arms"][arm_key][metric])) for i in range(len(aa))]
            d_a = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts_a))
            lines.append(f'<path d="{d_a}" fill="none" stroke="{col}" stroke-width="1.3" stroke-dasharray="4,3" opacity="0.78"/>')

        lines.append(f'<text x="{px-44}" y="{py+ph/2:.1f}" text-anchor="middle" font-size="10.3" fill="#111827" transform="rotate(-90 {px-44} {py+ph/2:.1f})">{esc(ylab)}</text>')

    draw_panel(68, 76, 338, 250, "mean_total_walks", "A. Mean Candidate EC Group Walks (Phases 1 + 3)", "Candidate EC Walks (log10)", 0, 5)
    draw_panel(482, 76, 348, 250, "mean_cold_fp_muls", "B. Mean Total Cold F_p-Multiplications (End-to-End)", "Total Cold F_p-Muls (log10)", 3, 10)

    ly = 390
    lx = 34
    for _, col, lbl in arms:
        lines.append(f'<line x1="{lx}" y1="{ly-4}" x2="{lx+16}" y2="{ly-4}" stroke="{col}" stroke-width="2.4"/>')
        lines.append(f'<circle cx="{lx+8}" cy="{ly-4}" r="3.3" fill="{col}"/>')
        lines.append(f'<text x="{lx+21}" y="{ly}" font-size="9.1" fill="#111827">{esc(lbl)}</text>')
        lx += 205

    lines.append("</svg>\n")
    return "\n".join(lines)


def build_summary_md(summary: dict) -> str:
    par = summary["three_way_algebraic_parity"]
    out = [
        "# Stage-IV Verification & Six-Rung Pure-IC Summary (`akg_barycentric_isogeny_etale_ic_20261213`)",
        "",
        "Every empirical count below carries `[pcc:unverified]`; no speed, leaderboard, or sub-`sqrt(n)` claim is made.",
        "",
        "## 1. Functorial Barycentric Magma Isogeny & `Gr(4, W_7)` Transport Panel",
        "",
        "| Field $\\mathbb{F}_p$ | Kernel $\\ell$ | $j(E) \\to j(E/G_\\ell)$ | Quotient $(a', b')$ | Algebras $\\mathfrak{A}_{\\phi(P)}$ | $W_7$ Coboundaries | DLog Homomorphism |",
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in summary["barycentric_isogeny_panel"]:
        out.append(
            f"| $\\mathbb{{F}}_{{{r['p']}}}$ | `{r['ell']}` | `{r['j_source']} -> {r['j_quotient']}` "
            f"| `({r['a_quotient']}, {r['b_quotient']})` | `{r['algebras_verified']}` "
            f"| `{r['coboundaries_w7_verified']}` | `{r['dlog_transport_verified']}` `[pcc:unverified]` |"
        )

    out.extend([
        "",
        f"## 2. Three-Way Algebraic Parity (`{par['candidates_checked']}/{par['candidates_checked']}` Candidates, `{par['parity_failures']}` Failures) `[pcc:unverified]`",
        "",
        "| Rung $p$ | `$|\\mathcal{B}|$` | `S3_Unfactored` FPM/cand | `S4_Etale_Horner` FPM/cand | `S4_Etale_RemTree` FPM/cand | Horner / RemTree Reduction vs S3 |",
        "|---:|---:|---:|---:|---:|---:|",
    ])
    for r in par["per_candidate_poly_fpm_profile"]:
        out.append(
            f"| `{r['p']}` | `{r['fb_size']}` | `{r['s3_unfactored_poly_fpm_per_cand']:.1f}` "
            f"| `{r['s4_etale_horner_poly_fpm_per_cand']:.1f}` | `{r['s4_etale_remtree_poly_fpm_per_cand']:.1f}` "
            f"| `{r['horner_speedup_vs_s3_x']:.2f}x` / `{r['remtree_speedup_vs_s3_x']:.2f}x` `[pcc:unverified]` |"
        )

    out.extend([
        "",
        "## 3. Six-Rung 3-Phase Pure-IC Cold Operation Ledger (`240/240` Instances) `[pcc:unverified]`",
        "",
        "| Seed | Rung ($p, n, |\\mathcal{B}|$) | `$|\\mathcal{B}|/\\sqrt{n}$` | S3-Arm1 Walks (`FPM`) | S4-Arm2 Horner (`FPM`) | S4-Arm3 RemTree (`FPM`) | S4-Arm4 ConeSimplex Walks (`FPM`) | Arm4 Walk / Cold-FPM Cut vs S3 |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ])
    for seed in ("primary", "aa_replicate"):
        for r in summary["pure_ic_six_rung_benchmark"][seed]:
            a1 = r["arms"]["S3_Arm1_Unfactored_Arity2_RB"]
            a2 = r["arms"]["S4_Arm2_EtaleCRT_Horner_Arity2"]
            a3 = r["arms"]["S4_Arm3_EtaleCRT_RemTree_Arity2"]
            a4 = r["arms"]["S4_Arm4_ConeSimplex_EtaleCRT_Arity3"]
            sp = r["speedup_ratios_vs_s3_arm1"]
            out.append(
                f"| `{seed}` | `p={r['p']}, n={r['n']}, |B|={r['fb_size']}` | `{r['fb_over_sqrt_n']:.3f}` "
                f"| `{a1['mean_total_walks']:.1f}` (`{a1['mean_cold_fp_muls']:.0f}`) "
                f"| `{a2['mean_total_walks']:.1f}` (`{a2['mean_cold_fp_muls']:.0f}`) "
                f"| `{a3['mean_total_walks']:.1f}` (`{a3['mean_cold_fp_muls']:.0f}`) "
                f"| `{a4['mean_total_walks']:.1f}` (`{a4['mean_cold_fp_muls']:.0f}`) "
                f"| `{sp['arm4_conesimplex_walk_reduction_x']:.2f}x` / `{sp['arm4_conesimplex_cold_fpm_x']:.2f}x` `[pcc:unverified]` |"
            )
    out.append("")
    return "\n".join(out)


def render_png(svg_path: Path, png_path: Path, width: int = 850) -> None:
    subprocess.run(["rsvg-convert", "-w", str(width), "-o", str(png_path), str(svg_path)], check=True)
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
        subprocess.run(["rsvg-convert", "-w", str(w_try), "-o", str(png_path), str(svg_path)], check=True)
    sz = png_path.stat().st_size
    assert sz < 65536, f"PNG {png_path} is {sz} bytes (>= 64 KiB gate)!"


def main() -> None:
    summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))
    svg1 = HERE / "etale_crt_crossover.svg"
    png1 = HERE / "etale_crt_crossover.png"
    svg2 = HERE / "six_rung_pure_ic.svg"
    png2 = HERE / "six_rung_pure_ic.png"

    svg1.write_text(build_etale_crossover_svg(summary), encoding="utf-8")
    svg2.write_text(build_six_rung_svg(summary["pure_ic_six_rung_benchmark"]), encoding="utf-8")
    render_png(svg1, png1, width=850)
    render_png(svg2, png2, width=860)

    SUMMARY_MD.write_text(build_summary_md(summary), encoding="utf-8")
    for pth in [svg1, png1, svg2, png2, SUMMARY_MD]:
        print(f"[OK] {pth.name}: {pth.stat().st_size} bytes")


if __name__ == "__main__":
    main()
