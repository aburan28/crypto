#!/usr/bin/env python3
"""
Generate publication-grade SVG + compact PNG (< 64 KiB) figures and records/SUMMARY.md
for Stage-V Anassociative Killing Geometry (akg_s5_dual_isogeny_ntt_wiedemann_20261213).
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


def build_ntt_crossover_svg(summary: dict) -> str:
    prof = summary["ntt2_newton_remtree_crossover"]["profile"]
    dual = summary["enveloping_and_dual_isogeny_suite"]
    w, h = 850, 410

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" font-family="Helvetica, Arial, sans-serif">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="425" y="25" text-anchor="middle" font-size="13.6" font-weight="bold" fill="#111827">'
        '2-Prime NTT + Newton-Reciprocal Remainder-Tree Crossover &amp; Dual Magma Isogeny [3] [pcc:unverified]</text>',
        '<text x="425" y="43" text-anchor="middle" font-size="10.6" fill="#4b5563">'
        f'Left: F_p-muls per query leaf (1 mul = 1 fmul, {summary["ntt2_newton_remtree_crossover"]["total_leaves_verified_3way"]}/{summary["ntt2_newton_remtree_crossover"]["total_leaves_verified_3way"]} 3-way parity) · Right: Env(A_P)=gl_2 &amp; Dual Isogeny Composition on E_1009</text>',
    ]

    # Left panel: Log10 FPM/leaf vs |B| in {32..1024}
    px, py, pw, ph = 68, 76, 430, 250
    lo_e, hi_e = 1, 5
    lines.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db" stroke-width="1"/>')
    lines.append(f'<text x="{px+pw/2:.1f}" y="{py-10}" text-anchor="middle" font-size="11.2" font-weight="bold" fill="#111827">A. Multipoint Evaluation Cost (FPM / Leaf, M = 2|B|)</text>')

    for exp in range(lo_e, hi_e + 1):
        yy = py + ph - ((exp - lo_e) / (hi_e - lo_e)) * ph
        lines.append(f'<line x1="{px}" y1="{yy:.1f}" x2="{px+pw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
        lines.append(f'<text x="{px-7}" y="{yy+3.5:.1f}" text-anchor="end" font-size="9.5" fill="#374151">10^{exp}</text>')

    xs = [px + 28 + i * ((pw - 56) / (len(prof) - 1)) for i in range(len(prof))]
    for i, r in enumerate(prof):
        lines.append(f'<line x1="{xs[i]:.1f}" y1="{py}" x2="{xs[i]:.1f}" y2="{py+ph}" stroke="#f3f4f6" stroke-width="1"/>')
        lines.append(f'<text x="{xs[i]:.1f}" y="{py+ph+15}" text-anchor="middle" font-size="9.3" font-weight="bold" fill="#111827">|B|={r["fb_size"]}</text>')
        lines.append(f'<text x="{xs[i]:.1f}" y="{py+ph+27}" text-anchor="middle" font-size="8.5" fill="#6b7280">M={r["batch_m"]}</text>')

    def y_of(val: float) -> float:
        lv = math.log10(max(val, 1.0))
        return py + ph - ((lv - lo_e) / (hi_e - lo_e)) * ph

    series = [
        ("schoolbook_remtree_fpm_per_leaf", "#64748b", "Stage-IV Schoolbook RemTree"),
        ("horner_fpm_per_leaf", "#059669", "Stage-IV Monic Horner"),
        ("ntt2_newton_remtree_fpm_per_leaf", "#dc2626", "Stage-V 2-Prime NTT + Newton-Recip RemTree"),
    ]
    for key, col, _ in series:
        pts = [(xs[i], y_of(prof[i][key])) for i in range(len(prof))]
        d_str = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.2"/>')
        for i, (x, y) in enumerate(pts):
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.9" fill="{col}" stroke="#ffffff" stroke-width="1"/>')
            if i in (0, 3, 5):
                val = prof[i][key]
                lbl = f"{val:.0f}"
                dy = -8 if key != "ntt2_newton_remtree_fpm_per_leaf" else 13
                lines.append(f'<text x="{x:.1f}" y="{y+dy:.1f}" text-anchor="middle" font-size="8.5" font-weight="bold" fill="{col}">{lbl}</text>')

    lines.append(f'<text x="{px-44}" y="{py+ph/2:.1f}" text-anchor="middle" font-size="10.4" fill="#111827" transform="rotate(-90 {px-44} {py+ph/2:.1f})">Charged Muls per Query Leaf (log10)</text>')

    # Right panel: Enveloping Simplicity & Dual Barycentric Isogeny [3] bar summary
    rx, ry, rw, rh = 552, 76, 270, 250
    lines.append(f'<rect x="{rx}" y="{ry}" width="{rw}" height="{rh}" fill="#f9fafb" stroke="#d1d5db" stroke-width="1"/>')
    lines.append(f'<text x="{rx+rw/2:.1f}" y="{ry-10}" text-anchor="middle" font-size="11.2" font-weight="bold" fill="#111827">B. Enveloping &amp; Dual Isogeny [3] Checks</text>')

    ymax = 4500.0
    for tick in [0, 1000, 2000, 3000, 4000]:
        yy = ry + rh - (tick / ymax) * rh
        lines.append(f'<line x1="{rx}" y1="{yy:.1f}" x2="{rx+rw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
        lines.append(f'<text x="{rx-6}" y="{yy+3.5:.1f}" text-anchor="end" font-size="9.2" fill="#374151">{tick}</text>')

    bars = [
        ("Env=gl_2", dual["enveloping_simple_points"], "#2563eb"),
        ("KC-Dbl [2]", dual["intrinsic_doubling_verified"], "#0891b2"),
        ("Dual [3] (4xG_3)", dual["dual_composition_algebras_verified"], "#7c3aed"),
    ]
    gw = rw / len(bars)
    for i, (lbl, val, col) in enumerate(bars):
        gx = rx + i * gw + gw / 2
        bh = (val / ymax) * rh
        lines.append(f'<rect x="{gx-22:.1f}" y="{ry+rh-bh:.1f}" width="44" height="{bh:.1f}" fill="{col}" rx="3"/>')
        lines.append(f'<text x="{gx:.1f}" y="{ry+rh-bh-6:.1f}" text-anchor="middle" font-size="9.3" font-weight="bold" fill="{col}">{val}</text>')
        lines.append(f'<text x="{gx:.1f}" y="{ry+rh+16}" text-anchor="middle" font-size="9.1" font-weight="bold" fill="#111827">{esc(lbl)}</text>')

    # Legend
    ly = 388
    leg = [
        ("#64748b", "Schoolbook RemTree"),
        ("#059669", "Monic Horner"),
        ("#dc2626", "2-Prime NTT + Newton-Recip RemTree"),
        ("#7c3aed", "Dual Magma Isogeny phi_hat(phi(A_P)) = [3]"),
    ]
    lx = 48
    for col, lbl in leg:
        lines.append(f'<rect x="{lx}" y="{ly-9}" width="11" height="11" fill="{col}" rx="2"/>')
        lines.append(f'<text x="{lx+15}" y="{ly}" font-size="9.5" fill="#111827">{esc(lbl)}</text>')
        lx += 196

    lines.append("</svg>\n")
    return "\n".join(lines)


def build_high_field_svg(ic_data: dict) -> str:
    prim = ic_data["primary"]
    aa = ic_data["aa_replicate"]
    w, h = 860, 415

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" font-family="Helvetica, Arial, sans-serif">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="430" y="25" text-anchor="middle" font-size="13.6" font-weight="bold" fill="#111827">'
        'Stage-V 3-Phase Pure Index Calculus Scaling Up to 22-Bit Prime Order (108/108 Instances) [pcc:unverified]</text>',
        '<text x="430" y="43" text-anchor="middle" font-size="10.6" fill="#4b5563">'
        'Solid: Primary (0x20261215) · Dashed: A/A (0x20261216) · p in {5003..4194319} · |B| in {17..161} · |B|/sqrt(n) in [0.079, 0.240]</text>',
    ]

    arms = [
        ("S4_Frozen_EtaleHorner_DenseGauss_Arity2", "#475569", "S4-Frozen: Etale-Horner + Dense Gauss (Arity-2)"),
        ("S5_EtaleAdaptive_SparseWiedemann_Arity2", "#0284c7", "S5-Arm2: Etale-Adaptive + Sparse Wiedemann (Arity-2)"),
        ("S5_TruncCone_NTTWiedemann_Arity3", "#dc2626", "S5-Arm3: Truncated-Cone + NTT/Wiedemann (Arity-3)"),
    ]

    def fmt_p(pv: int) -> str:
        if pv >= 1_000_000:
            return f"{pv/1e6:.2f}M"
        if pv >= 100_000:
            return f"{pv//1000}k"
        return str(pv)

    def draw_panel(px: int, py: int, pw: int, ph: int, metric: str, title: str, ylab: str, lo_e: int, hi_e: int):
        lines.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db" stroke-width="1"/>')
        lines.append(f'<text x="{px+pw/2:.1f}" y="{py-10}" text-anchor="middle" font-size="11.1" font-weight="bold" fill="#111827">{esc(title)}</text>')

        for exp in range(lo_e, hi_e + 1):
            yy = py + ph - ((exp - lo_e) / (hi_e - lo_e)) * ph
            lines.append(f'<line x1="{px}" y1="{yy:.1f}" x2="{px+pw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
            lines.append(f'<text x="{px-7}" y="{yy+3.5:.1f}" text-anchor="end" font-size="9.3" fill="#374151">10^{exp}</text>')

        xs = [px + 28 + i * ((pw - 56) / (len(prim) - 1)) for i in range(len(prim))]
        for i, r in enumerate(prim):
            lines.append(f'<line x1="{xs[i]:.1f}" y1="{py}" x2="{xs[i]:.1f}" y2="{py+ph}" stroke="#f3f4f6" stroke-width="1"/>')
            lines.append(f'<text x="{xs[i]:.1f}" y="{py+ph+15}" text-anchor="middle" font-size="9.0" font-weight="bold" fill="#111827">{fmt_p(r["p"])}</text>')
            lines.append(f'<text x="{xs[i]:.1f}" y="{py+ph+27}" text-anchor="middle" font-size="8.4" fill="#6b7280">|B|={r["fb_size"]}</text>')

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

    draw_panel(68, 76, 338, 250, "mean_total_walks", "A. Mean Candidate EC Group Walks (Phases 1 + 3)", "Candidate EC Walks (log10)", 1, 5)
    draw_panel(482, 76, 348, 250, "mean_la_zn_muls", "B. Phase-2 Linear-Algebra Z/nZ Multiplications", "Phase-2 Z/nZ Multiplications (log10)", 3, 8)

    ly = 390
    lx = 36
    for _, col, lbl in arms:
        lines.append(f'<line x1="{lx}" y1="{ly-4}" x2="{lx+16}" y2="{ly-4}" stroke="{col}" stroke-width="2.4"/>')
        lines.append(f'<circle cx="{lx+8}" cy="{ly-4}" r="3.3" fill="{col}"/>')
        lines.append(f'<text x="{lx+21}" y="{ly}" font-size="9.1" fill="#111827">{esc(lbl)}</text>')
        lx += 272

    lines.append("</svg>\n")
    return "\n".join(lines)


def build_summary_md(summary: dict) -> str:
    dual = summary["enveloping_and_dual_isogeny_suite"]
    ntt = summary["ntt2_newton_remtree_crossover"]
    out = [
        "# Stage-V Verification & 22-Bit Pure-IC Summary (`akg_s5_dual_isogeny_ntt_wiedemann_20261213`)",
        "",
        "Every empirical count below carries `[pcc:unverified]`; no speed, leaderboard, or sub-`sqrt(n)` claim is made.",
        "",
        "## 1. Enveloping Simplicity `Env(A_P) = gl_2(K)` & Dual Barycentric Magma Isogeny `[3]`",
        f"- Curve $E_{{1009}}^{{(1,18)}} : y^2 = x^3 + x + 18/\\mathbb{{F}}_{{1009}}$ (`j = {dual['j_source']}`): `{dual['enveloping_simple_points']}/1043` simple (`{dual['x_zero_quadratic_simple_points']}` on $X=0$ fiber), `{dual['intrinsic_doubling_verified']}` Killing–Clifford doublings, `{dual['dual_composition_algebras_verified']}/4140` dual-composition algebras across `{dual['subgroups_3_verified']}` cyclic order-3 subgroups `[pcc:unverified]`.",
        "",
        f"## 2. 2-Prime NTT + Newton-Reciprocal Remainder-Tree Crossover (`{ntt['total_leaves_verified_3way']}/{ntt['total_leaves_verified_3way']}` 3-Way Parity, `{ntt['parity_failures']}` Failures) `[pcc:unverified]`",
        "",
        "| `$|\\mathcal{B}|$` | Batch $M$ | Monic Horner FPM/leaf | Schoolbook RemTree FPM/leaf | 2-Prime NTT+Newton RemTree FPM/leaf | NTT vs Schoolbook / Horner |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for r in ntt["profile"]:
        out.append(
            f"| `{r['fb_size']}` | `{r['batch_m']}` | `{r['horner_fpm_per_leaf']:.1f}` "
            f"| `{r['schoolbook_remtree_fpm_per_leaf']:.1f}` | `{r['ntt2_newton_remtree_fpm_per_leaf']:.1f}` "
            f"| `{r['ntt2_speedup_vs_schoolbook_x']:.2f}x` / `{r['ntt2_speedup_vs_horner_x']:.2f}x` `[pcc:unverified]` |"
        )

    out.extend([
        "",
        "## 3. Six-Rung High-Field 3-Phase Pure-IC Ledger Up to 22-Bit Prime Order (`108/108` Instances) `[pcc:unverified]`",
        "",
        "| Seed | Rung ($p, n, |\\mathcal{B}|$) | `$|\\mathcal{B}|/\\sqrt{n}$` | S4-Frozen Walks (`Cold FPM` / `LA Muls`) | S5-Wiedemann Walks (`Cold FPM` / `LA Muls`) | S5-TruncCone Walks (`Cold FPM` / `LA Muls`) | LA Cut / Walk Cut |",
        "|---|---|---:|---:|---:|---:|---:|",
    ])
    for seed in ("primary", "aa_replicate"):
        for r in summary["pure_ic_high_field_benchmark"][seed]:
            a1 = r["arms"]["S4_Frozen_EtaleHorner_DenseGauss_Arity2"]
            a2 = r["arms"]["S5_EtaleAdaptive_SparseWiedemann_Arity2"]
            a3 = r["arms"]["S5_TruncCone_NTTWiedemann_Arity3"]
            rt = r["ratios_vs_s4_frozen"]
            out.append(
                f"| `{seed}` | `p={r['p']}, n={r['n']}, |B|={r['fb_size']}` | `{r['fb_over_sqrt_n']:.4f}` "
                f"| `{a1['mean_total_walks']:.1f}` (`{a1['mean_cold_fp_muls']:.0f}` / `{a1['mean_la_zn_muls']:.0f}`) "
                f"| `{a2['mean_total_walks']:.1f}` (`{a2['mean_cold_fp_muls']:.0f}` / `{a2['mean_la_zn_muls']:.0f}`) "
                f"| `{a3['mean_total_walks']:.1f}` (`{a3['mean_cold_fp_muls']:.0f}` / `{a3['mean_la_zn_muls']:.0f}`) "
                f"| `{rt['wiedemann_la_zn_muls_reduction_x']:.2f}x` / `{rt['trunccone_walk_reduction_x']:.2f}x` `[pcc:unverified]` |"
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
    svg1 = HERE / "ntt2_crossover_and_dual_isogeny.svg"
    png1 = HERE / "ntt2_crossover_and_dual_isogeny.png"
    svg2 = HERE / "high_field_22b_wiedemann_ic.svg"
    png2 = HERE / "high_field_22b_wiedemann_ic.png"

    svg1.write_text(build_ntt_crossover_svg(summary), encoding="utf-8")
    svg2.write_text(build_high_field_svg(summary["pure_ic_high_field_benchmark"]), encoding="utf-8")
    render_png(svg1, png1, width=850)
    render_png(svg2, png2, width=860)

    SUMMARY_MD.write_text(build_summary_md(summary), encoding="utf-8")
    for pth in [svg1, png1, svg2, png2, SUMMARY_MD]:
        print(f"[OK] {pth.name}: {pth.stat().st_size} bytes")


if __name__ == "__main__":
    main()
