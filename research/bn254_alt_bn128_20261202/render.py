#!/usr/bin/env python3
"""Lay out the recorded BN254 checks as an SVG diagram and a Typst report.

Layout only: every number and verdict is read from results.json and
cross_check_arkworks.json, which the native tools in native/ write. Nothing
here computes a result (AGENTS.md "Implementation language: no Python").
"""

import html
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
res = json.loads((HERE / "results.json").read_text())
ark = json.loads((HERE / "cross_check_arkworks.json").read_text())
expected = set(res["summary"]["expected_fail"])

GROUPS = [
    ("bn", "BN polynomials at x", ["bn."], ["src.libff_x"]),
    ("prime", "Primality proofs of p, r", ["prime."], []),
    ("g1", "G1 = E(F_p), (1,2), b search", ["g1.", "b."], []),
    ("cm", "Embedding degree 12, CM by Z[ω]", ["embedding_degree", "cm."], []),
    ("tower", "Tower F_p² ⊂ F_p⁶ ⊂ F_p¹²", ["tower."], []),
    ("twist", "D-type sextic twist E′, #E′ = r·c₂", ["twist."], ["src.libff_g2h"]),
    ("g2", "ψ and the G2 check ψ(P) = [6x²]P", ["g2."], ["src.eip197_G2", "src.eip197_unique"]),
    ("pair", "Optimal ate pairing, loop 6x+2", ["pairing."], []),
    ("src", "EIP-196 / EIP-197 / libff constants", ["src.eip196", "src.eip197_q"], []),
]


def rows_for(prefixes, extra):
    return [c for c in res["checks"]
            if any(c["id"].startswith(p) for p in prefixes) or c["id"] in extra]


def status(rows):
    bad = [c["id"] for c in rows if not c["pass"] and c["id"] not in expected]
    exp = [c["id"] for c in rows if not c["pass"] and c["id"] in expected]
    return bad, exp


def box(x, y, w, h, title, rows, fill=None):
    bad, exp = status(rows)
    npass = sum(c["pass"] for c in rows)
    if fill is None:
        fill = "#fde2e1" if bad else ("#fff1cc" if exp else "#e3f4e6")
    stroke = "#b42318" if bad else ("#b7791f" if exp else "#2f855a")
    line2 = f"{npass}/{len(rows)} checks pass"
    line3 = "1 expected fail: page typo V = 6x²+4+1" if exp else ""
    out = [f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="6" fill="{fill}" stroke="{stroke}" stroke-width="1.2"/>',
           f'<text x="{x + 8}" y="{y + 18}" font-size="12.5" font-weight="bold">{html.escape(title)}</text>',
           f'<text x="{x + 8}" y="{y + 35}" font-size="11.5">{line2}</text>']
    if line3:
        out.append(f'<text x="{x + 8}" y="{y + 51}" font-size="10.5" fill="#7b4a00">{html.escape(line3)}</text>')
    return "\n".join(out)


def arrow(x1, y1, x2, y2, dashed=False):
    dash = ' stroke-dasharray="5,4"' if dashed else ""
    return (f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="#555" stroke-width="1.2"'
            f'{dash} marker-end="url(#a)"/>')


def svg():
    W, H, bw, bh = 960, 540, 270, 60
    col = [20, 345, 670]
    pos = {"bn": (col[0], 120), "prime": (col[0], 220), "g1": (col[1], 40), "cm": (col[1], 140),
           "tower": (col[1], 240), "twist": (col[1], 340), "g2": (col[2], 340), "pair": (col[2], 190),
           "src": (col[2], 40)}
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
             'font-family="Helvetica, Arial, sans-serif">',
             '<defs><marker id="a" markerWidth="8" markerHeight="8" refX="7" refY="3" orient="auto">'
             '<path d="M0,0 L7,3 L0,6 z" fill="#555"/></marker></defs>',
             f'<rect width="{W}" height="{H}" fill="white"/>',
             '<text x="20" y="24" font-size="15" font-weight="bold">BN254 (alt_bn128): what was checked, from x = 4965661367192848881</text>']
    for key, title, pre, extra in GROUPS:
        x, y = pos[key]
        parts.append(box(x, y, bw, bh, title, rows_for(pre, extra)))
    a = ark["checks"]
    ax, ay = col[2], 440
    parts.append(box(ax, ay, bw, bh, "arkworks ark-bn254 cross-check", a, fill=None))
    c = lambda k, side: ((pos[k][0] + bw if side == "r" else pos[k][0]), pos[k][1] + bh / 2)  # noqa: E731
    parts += [
        arrow(*c("bn", "r"), pos["g1"][0], pos["g1"][1] + bh / 2),
        arrow(*c("bn", "r"), pos["cm"][0], pos["cm"][1] + bh / 2),
        arrow(*c("bn", "r"), pos["tower"][0], pos["tower"][1] + bh / 2),
        arrow(pos["bn"][0] + bw / 2, pos["bn"][1] + bh, pos["prime"][0] + bw / 2, pos["prime"][1]),
        arrow(pos["tower"][0] + bw / 2, pos["tower"][1] + bh, pos["twist"][0] + bw / 2, pos["twist"][1]),
        arrow(*c("twist", "r"), pos["g2"][0], pos["g2"][1] + bh / 2),
        arrow(pos["g2"][0] + bw / 2, pos["g2"][1], pos["pair"][0] + bw / 2, pos["pair"][1] + bh),
        arrow(*c("g1", "r"), pos["pair"][0], pos["pair"][1] + 15),
        arrow(pos["src"][0] + bw / 2, pos["src"][1] + bh, pos["pair"][0] + bw / 2, pos["pair"][1], dashed=True),
        arrow(ax + bw / 2, ay, pos["g2"][0] + bw / 2, pos["g2"][1] + bh, dashed=True),
    ]
    parts.append(f'<text x="20" y="{H - 14}" font-size="10.5" fill="#444">Green: all checks pass. Amber: only the '
                 'expected failure. Dashed: independent sources. Data: results.json, cross_check_arkworks.json '
                 f'(seeds {res["seed"]}, {ark["seed"]}).</text>')
    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def typ_escape(s):
    out = str(s)
    for ch in "\\#$*_@<>[]`":
        out = out.replace(ch, "\\" + ch)
    return out


def report():
    s = res["summary"]
    cv = res["curve"]
    rows = []
    for ch in res["checks"]:
        verdict = "PASS" if ch["pass"] else ("FAIL (expected)" if ch["id"] in expected else "FAIL")
        rows.append(f'  [`{ch["id"]}`], [{typ_escape(ch["page_claim"])}], [{verdict}],')
    arows = [f'  [`{ch["id"]}`], [{typ_escape(ch["claim"])}], [{"PASS" if ch["pass"] else "FAIL"}],'
             for ch in ark["checks"]]
    pp = next(c for c in res["checks"] if c["id"] == "prime.p.proof")["computed"]
    rp = next(c for c in res["checks"] if c["id"] == "prime.r.proof")["computed"]
    fmt = lambda d: " · ".join(f"{q}^{e}" if e > 1 else q  # noqa: E731
                               for q, e in sorted(d.items(), key=lambda kv: int(kv[0])))
    return f"""#set page(paper: "a4", margin: 17mm)
#set text(size: 9pt)
#set par(justify: true)
= BN254 (alt_bn128): every number in "BN254 For The Rest Of Us", checked
2026-12-02 · source: #link("{res["source"]}") · tools: `native/` (Rust) · [pcc:unverified]

The page describes Ethereum's BN254: the BN curve $y^2 = x^3 + 3$ with $x = {cv["x"]}$, behind the EIP-196/197 precompiles, libff `alt_bn128` and py_ecc `bn128`. The native checker recomputes every numeric claim on the page from $x$ alone and compares it with the page and with the primary sources: *{s["pass"]} of {s["total"]} checks pass*. The one failure is expected and is a typo on the page: it writes $V = 6x^2 + 4 + 1$, while $4p - t^2 = 3V^2$ holds for $V = 6x^2 + 4x + 1$. All of the page's numbers that use $V$ are still correct. An independent implementation, arkworks `ark-bn254`, agrees on every constant and generator (*{ark["summary"]["pass"]} of {ark["summary"]["total"]}*). Its pairing equals this checker's optimal ate pairing raised to $k = 2x(6x^2+3x+1) mod r$, its documented final-exponentiation multiple, which is prime to $r$.

#figure(image("map.svg", width: 100%), caption: [What was checked, grouped by the page's sections, with the dependency on $x$. Counts are read from `results.json` and `cross_check_arkworks.json`.])

== Findings
- *The lab's `bn/bn254` is a different curve.* The registry entry named `bn254` (from the std-curves import) is Nogami et al.'s BN curve (ePrint 2010/429), with $p = $ `0x2523648240000001…13` and $b = 2$, not the Ethereum curve. The page warns about this mix-up (neuromancer.sk `bn/bn254`). The Ethereum curve was not in the catalogue. This PR adds it as `eip-197/alt_bn128` and keeps both entries.
- *Primality is proved, not only tested.* $p$: {typ_escape(pp["method"])}, with $F$ = {typ_escape(fmt(pp["N_minus_1_factors"]))} ({pp["F_bits"]} bits) of $p - 1$. $r$: {typ_escape(rp["method"])}, with $F$ = {typ_escape(fmt(rp["N_minus_1_factors"]))} ({rp["F_bits"]} bits). Every factor of $F$ is proved prime by deterministic Miller-Rabin below $3.3 dot 10^24$. Both values also pass BPSW.
- *Twist order and sign.* Of the six group orders of $E$ and its sextic twists over $F_(p^2)$, exactly two are divisible by $r$: $E$ itself (it contains G1) and $E'$. Three fixed points of $E'$ (with $x = k + u$) are killed by the page's order $r c_2$ and by none of the other five, so the page's "+" sign is the one forced.
- *G2 membership test.* The page's criterion $psi(P) = [6x^2]P$ accepts a cofactor-cleared point and the EIP-197 generator. It rejects three points outside G2 and a G2 point plus a nonzero point of order dividing $c_2$.
- *Pairing.* With the page's loop $6x + 2 = {cv["ate_loop"]["6x+2"]}$ ({cv["ate_loop"]["bits"]} bits) and its two Frobenius lines, the pairing is non-degenerate, lands in $mu_r$ and is bilinear for seeded $a, b$.

== Security statement on the page
The page says BN254 dropped from 128-bit to about 100-bit security after the Kim-Barbulescu exTNFS work (ePrint 2015/1027; zcash issue 714). This checker does not re-derive that estimate. The lab's earlier single-anchor recost, `research/lead_sweep_20261110/LEAD-TRF-pairing-target-field-recost/` [pcc:unverified], puts SexTNFS in $F_(p^12)$ at $2^99$ with memory free and at $2^123.7$ to $2^148.5$ once memory is charged ($w = 0.5, 1$). The lab's `docs/ECDLP_ATTACK_MATRIX.md` says about 110 bits. The spread shows how much these estimates depend on the cost model.

#pagebreak()
== All checks (`results.json`)
#set text(size: 7.2pt)
#table(columns: (1.15fr, 3.6fr, 0.7fr), inset: 3pt, stroke: 0.35pt + rgb("dddddd"),
  [Check], [Claim], [Result],
{chr(10).join(rows)}
)

== arkworks cross-check (`cross_check_arkworks.json`)
#table(columns: (1.15fr, 3.6fr, 0.7fr), inset: 3pt, stroke: 0.35pt + rgb("dddddd"),
  [Check], [Claim], [Result],
{chr(10).join(arows)}
)

#set text(size: 9pt)
== Reproduce
`cd native && cargo run --release --bin verify -- --out ../results.json` (about 20 s) and `cargo run --release --features arkworks --bin cross-check-arkworks -- --out ../cross_check_arkworks.json`. The seeds are fixed ({res["seed"]}, {ark["seed"]}), and scalars are derived from them by SHA-256. Reruns write byte-identical files.
"""


if __name__ == "__main__":
    (HERE / "map.svg").write_text(svg())
    (HERE / "REPORT.typ").write_text(report())
    print("wrote map.svg, REPORT.typ")
