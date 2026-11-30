#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 render.py
dot -Tsvg matrix-flow.dot -o matrix-flow.svg
dot -Tpng -Gdpi=150 matrix-flow.dot -o matrix-flow.png
pandoc REPORT.md --resource-path=. --pdf-engine=pdflatex -o REPORT.pdf
dest=../../../benchmarks/20261130-p192-degree311-external-matrix
mkdir -p "$dest"
cp REPORT.md REPORT.pdf matrix-{cpu,aa,flow}.{svg,png} "$dest/"
