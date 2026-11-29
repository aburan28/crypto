#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
pandoc REPORT.md --from markdown+tex_math_dollars --pdf-engine=pdflatex \
    -V colorlinks=true -o REPORT.pdf
