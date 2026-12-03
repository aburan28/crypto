#!/usr/bin/env python3
"""REPORT.md -> report.typ -> REPORT.pdf with pandoc (--wrap=none, A4, DejaVu Sans 9pt) and the typst Python binding."""
import os, re, subprocess, typst
HERE = os.path.dirname(os.path.abspath(__file__))
src, typ, pdf = (os.path.join(HERE, f) for f in ("REPORT.md", "report.typ", "REPORT.pdf"))
subprocess.run(["pandoc", src, "-t", "typst", "-s", "--wrap=none", "-V", "mainfont=DejaVu Sans", "-V", "papersize=a4", "-V", "fontsize=9pt", "-o", typ], check=True)
t = open(typ, encoding="utf-8").read()
t = re.sub(r"(#show: doc => conf\((?:.|\n)*?\n\)\n)", lambda m: m.group(1) + "\n#show table: set text(size: 7pt)\n#show table.cell: set par(justify: false)\n#set par(justify: false)\n", t, count=1)
open(typ, "w", encoding="utf-8").write(t)
typst.compile(typ, output=pdf, root=HERE, font_paths=["/usr/share/fonts/truetype"])
print(pdf, os.path.getsize(pdf))
