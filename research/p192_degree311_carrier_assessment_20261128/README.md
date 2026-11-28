# P-192 carrier assessment package

This directory packages a source-linked assessment of the P-192 degree-311
lead, the explicit order-five carrier, and the later marked-response lineage.

- [REPORT.md](REPORT.md): human-readable assessment and obligations.
- [assessment.json](assessment.json): machine-readable typed correspondence.
- [correspondence.svg](correspondence.svg): typed construction graph.
- [cost-gate.svg](cost-gate.svg): derived addition-work comparison.
- [REPORT.pdf](REPORT.pdf): rendered report; generated from `REPORT.typ`.

All scientific statements are producer assertions pending independent PCC
review. [pcc:unverified] This package performs no unknown-key search and adds no
leaderboard or benchmark row.

Render the PDF with:

```sh
typst compile REPORT.typ REPORT.pdf
pdfinfo REPORT.pdf
pdftotext REPORT.pdf -
```
