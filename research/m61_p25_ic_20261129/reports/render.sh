#!/usr/bin/env bash
# Lay out recorded values into SVG, then render REPORT.md to PDF.
# Python here only plots recorded values; every number comes from native/ (p25).
set -euo pipefail
cd "$(dirname "$0")/.."

python3 -I reports/plot.py
python3 -I reports/summarize.py > reports/tables.md
for f in yield_vs_model gate_budget; do node reports/svg2png.js reports/$f.svg reports/$f.png; done

pandoc REPORT.md -f markdown+tex_math_dollars -t html5 --standalone --embed-resources \
  --metadata pagetitle="m4 IC at the p^(2/5) balance, E40" \
  -c reports/report.css -o reports/REPORT.html

node reports/pdf.js reports/REPORT.html REPORT.pdf
rm -f reports/REPORT.html
echo "rendered REPORT.pdf"
