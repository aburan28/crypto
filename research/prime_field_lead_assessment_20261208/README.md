# Prime-field ECDLP lead assessment — 2026-12-08

Read-only cross-repository assessment requested by the owner. No new experiment, mathematical proof, PCC claim, benchmark, leaderboard row, or scoreboard update is supplied.

- [REPORT.md](REPORT.md): findings, exact scope distinctions, ranked live leads, and next discriminating actions.
- [ATLAS.md](ATLAS.md): all 30 canonical `ic-prime` records and directly prime-relevant engine/exotic/transfer records, with source IDs and next triggers; December additions are reconciled separately.
- [LEAD_MAP.svg](LEAD_MAP.svg): conceptual route map; not a measured performance chart.
- [REPORT.pdf](REPORT.pdf): report, route map, and atlas in one 14-page document.
- [render_report.py](render_report.py): document-generation glue only; performs no cryptographic arithmetic or validation.

## Rebuild the PDF

The renderer requires DejaVu fonts at the standard Linux paths, ReportLab, and svglib. Tested with Python 3 and dependencies installed into an external temporary directory:

```sh
python3 -m pip install --target /tmp/opencode/pdfdeps reportlab svglib
PYTHONPATH=/tmp/opencode/pdfdeps python3 render_report.py
```

Optional PDF inspection uses PyMuPDF:

```sh
python3 -m pip install --target /tmp/opencode/pdfdeps pymupdf
PYTHONPATH=/tmp/opencode/pdfdeps python3 -c \
  'import pymupdf; d=pymupdf.open("REPORT.pdf"); print(len(d)); print(sum(p.get_text().count("�") for p in d))'
```

The generated PDF was inspected by rendering the first page, route-map page, and final atlas page to PNG. It has 14 pages and no Unicode replacement characters. That inspection checks presentation only, not the scientific claims.

## Canonical indexes intentionally unchanged

This review adds no measurement, curve identity, factor base, candidate, transfer certificate, or validation-state transition. Therefore it does not change the boundary ledger, IC leaderboard, progress timeline, scoreboard, lab browser, benchmark index, or ecdb source files. Its correction is interpretive: the existing low-memory cube-root note's time-only asymptotic claim does not satisfy its own polylog-space goal.
