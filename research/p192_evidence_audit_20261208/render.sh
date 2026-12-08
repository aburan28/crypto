#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
dot -Tsvg evidence.dot -o evidence.svg
audit_pdf=$(mktemp --suffix=.pdf)
trap 'rm -f "$audit_pdf"' EXIT
"${REPORT_PYTHON:-python3}" -c 'import sys, typst; typst.compile("report.typ", output=sys.argv[1])' "$audit_pdf"
gs -q -dBATCH -dNOPAUSE -sDEVICE=pdfwrite -dCompatibilityLevel=1.7 \
  -sOutputFile=report.pdf "$audit_pdf"
