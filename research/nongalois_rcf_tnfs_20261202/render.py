#!/usr/bin/env python3
"""Lay out the recorded G2 admissibility table as an SVG and a Typst report.

Layout only: every residue degree and verdict is parsed from gp/admissible.out and
gp/certify_h39.out, which the native PARI/GP scripts in gp/ write. Nothing here
computes a result (AGENTS.md "Implementation language: no Python").
"""
import html, re
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = []  # (label, deg, hasK, curve, resdeg list, verdict)
pat = re.compile(r"^(.*?)\s+deg\s+(\d+)\s+contains Q\(zeta3\): (\d)\s+(BN254|BLS12-381)\s+residue degrees (\[[^\]]*\])\s+inert (\d)\s+G2 (PASS|FAIL)")
for line in (HERE / "gp/admissible.out").read_text().splitlines():
    m = pat.match(line)
    if m:
        lab, deg, hk, cur, rd, _, v = m.groups()
        rows.append((lab.strip(), int(deg), int(hk), cur, [int(t) for t in re.findall(r"\d+", rd)], v))
fields = []
for r in rows:
    if r[0] not in [f[0] for f in fields]:
        fields.append((r[0], r[1], r[2]))
cell = {(r[0], r[3]): (r[4], r[5]) for r in rows}

W, rowh, top, left, colw = 860, 26, 70, 330, 250
H = top + rowh * len(fields) + 70
out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" font-family="Helvetica,Arial,sans-serif" font-size="12">',
       f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
       '<text x="16" y="24" font-size="15" font-weight="bold">G2 admissibility: is p inert in the candidate base field?</text>',
       '<text x="16" y="44" fill="#444">Cell = residue degrees of p (factor degrees of h mod p). TNFS needs a single factor of degree η = deg h, with η | 12.</text>']
for j, cur in enumerate(["BN254", "BLS12-381"]):
    out.append(f'<text x="{left + j*colw + 8}" y="{top-8}" font-weight="bold">{cur} (p ≡ 7 mod 12)</text>')
for i, (lab, deg, hk) in enumerate(fields):
    y = top + i * rowh
    out.append(f'<text x="16" y="{y+17}">{html.escape(lab)}  <tspan fill="#666">[deg {deg}{", ⊇ Q(ζ₃)" if hk else ""}]</tspan></text>')
    for j, cur in enumerate(["BN254", "BLS12-381"]):
        rd, v = cell[(lab, cur)]
        col = "#cfe8cf" if v == "PASS" else "#f4cccc"
        out.append(f'<rect x="{left + j*colw}" y="{y+2}" width="{colw-10}" height="{rowh-4}" fill="{col}" stroke="#999"/>')
        out.append(f'<text x="{left + j*colw + 8}" y="{y+17}">{v}  {rd}</text>')
y = top + rowh * len(fields) + 24
out.append(f'<text x="16" y="{y}" fill="#444">Source: gp/admissible.gp → gp/admissible.out (PARI/GP 2.15.4), PR #6619. Green = inert (admissible), red = not inert.</text>')
out.append(f'<text x="16" y="{y+18}" fill="#444">Rows 1–2 are the positive (t²+1) and negative (Q(ζ₃)) controls. [pcc:unverified]</text>')
out.append('</svg>')
(HERE / "g2_admissibility.svg").write_text("\n".join(out))

cert = (HERE / "gp/certify_h39.out").read_text().strip()
typ = f'''#set page(paper: "a4", margin: 18mm)
#set text(size: 10pt)
= LEAD-TRF-nongalois-rcf-tnfs-base: non-Galois ray class fields of $QQ(sqrt(-3))$ as TNFS base fields

PR \\#6619 · branch `claude/magical-fermat-9ibbe5` · 2026-12-02 · standing [pcc:unverified] · native PARI/GP 2.15.4, no sieve run.

== Outcome
Lead *closed at gate G2* (TNFS admissibility). The preregistered prediction (PROTOCOL.md, frozen in commit 983aa8ec45 before the computation) held for both primes, and both controls behaved as specified.

== Gate G1: certificate of $H_39$
```
{cert}
```

== Gate G2: admissibility table
#image("g2_admissibility.svg", width: 100%)

== Reading
Every ray class field of $K = QQ(sqrt(-3))$ contains $K$. Both primes satisfy $p equiv 7 space (mod 12)$, so $p$ splits in $K$, and $p$ is not inert in any field containing $K$. The only fields that could help are subfields of the Galois closure that do not contain $K$. All 7 such subfields of degree $2, 3, 4, 6$ fail for both primes as well.

What this does not cover: putting ray-class polynomials on the $f$/$g$ sides of exTNFS rather than on the base side. That would be a different lead, and it has not been examined.
'''
(HERE / "REPORT.typ").write_text(typ)
print("wrote g2_admissibility.svg, REPORT.typ;", len(fields), "fields,", len(rows), "cells")
