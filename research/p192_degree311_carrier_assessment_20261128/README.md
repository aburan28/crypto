# P-192 carrier assessment package

This directory packages a source-linked assessment of the P-192 degree-311
lead, the explicit order-five carrier, and the later marked-response lineage.

- [REPORT.md](REPORT.md): human-readable assessment and obligations.
- [assessment.json](assessment.json): machine-readable typed correspondence.
- [correspondence.svg](correspondence.svg): typed construction graph.
- [cost-gate.svg](cost-gate.svg): derived addition-work comparison.
- [REPORT.pdf](REPORT.pdf): rendered report; generated from `REPORT.typ`.
- [DEGREE311-FOLLOWUP.md](DEGREE311-FOLLOWUP.md): additive 2026-11-29
  correction using the older split-degree and class-group records.
- [degree311-followup.json](degree311-followup.json): companion typed-transfer
  assessment; it is not a ledger record or mathematical certificate.
- [degree311-followup.svg](degree311-followup.svg): typed kernel, subgroup,
  recovery, and carrier graph.
- [DEGREE311-FOLLOWUP.pdf](DEGREE311-FOLLOWUP.pdf): inspected two-page render.

All scientific statements are producer assertions pending independent PCC
review. [pcc:unverified] This package performs no unknown-key search and adds no
leaderboard or benchmark row.

Render the PDF with:

```sh
typst compile REPORT.typ REPORT.pdf
pdfinfo REPORT.pdf
pdftotext REPORT.pdf -
```

The follow-up PDF is rendered from Pandoc Markdown after regenerating the graph
PNG from the committed DOT/SVG source; its exact inspection receipt is in
`degree311-followup-pdf-inspection.json`.
