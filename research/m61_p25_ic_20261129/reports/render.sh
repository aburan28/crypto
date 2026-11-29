#!/usr/bin/env bash
# Lay out recorded values into SVG, then render REPORT.md to PDF.
# Python here only plots recorded values; every number comes from native/ (p25).
set -euo pipefail
cd "$(dirname "$0")/.."

python3 -I reports/plot.py

pandoc REPORT.md -f markdown+tex_math_dollars -t html5 --standalone --embed-resources \
  --metadata title="m = 4 index calculus at the p^(2/5) balance on selected E40 (M61)" \
  -c reports/report.css -o reports/REPORT.html

node reports/pdf.js reports/REPORT.html REPORT.pdf
rm -f reports/REPORT.html
echo "rendered REPORT.pdf"
