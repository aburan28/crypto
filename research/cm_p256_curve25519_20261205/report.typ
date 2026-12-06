// report.typ — generated body from REPORT.md (pandoc 3.1.3 -t typst), with this preamble.
// Rebuild: pandoc --wrap=none REPORT.md -t typst -o body.typ; then compile this file with Typst 0.15 (python wheel `typst`): typst.compile("report.typ", output="report.pdf").
#set page(paper: "a4", margin: (x: 1.6cm, y: 1.7cm), numbering: "1 / 1")
#set text(size: 9pt)
#set par(justify: false)
#show heading.where(level: 1): set text(size: 13pt)
#show raw: set text(size: 7.8pt)
#show table: set text(size: 7pt)
#set table(stroke: 0.4pt + luma(170), inset: 3pt)
#show link: set text(fill: rgb("#1d4ed8"))
// Captions in REPORT.md already carry their own "Figure N." label; do not add a second one.
#show figure.caption: it => it.body
// Inside tables, let long unbroken inline code (256-bit integers, hex strings) wrap anywhere:
// join its clusters with zero-width spaces, keeping the monospace face.
#show table: it => {
  show raw.where(block: false): r => text(font: "DejaVu Sans Mono", size: 6.6pt, r.text.clusters().join("\u{200B}"))
  it
}
#align(center)[#text(size: 17pt, weight: "bold")[Complex-multiplication characteristics of NIST P-256 and Curve25519]]
#align(center)[2026-12-06 · isogeny-labs/crypto `research/cm_p256_curve25519_20261205/` · PR \#6970 · PARI/GP 2.15.4]
#v(4pt)
#include "body.typ"
