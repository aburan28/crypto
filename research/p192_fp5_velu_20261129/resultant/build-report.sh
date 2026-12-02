#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
dot -Tsvg resultant-flow.dot -o resultant-flow.svg
dot -Tpng -Gdpi=150 resultant-flow.dot -o resultant-flow.png
pandoc REPORT.md --resource-path=. --pdf-engine=pdflatex -o REPORT.pdf
