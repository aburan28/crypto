#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 render.py
pandoc RESULTS.md --resource-path=. --pdf-engine=pdflatex -o RESULTS.pdf
dest=../../../benchmarks/20261130-p192-degree311-resultant
mkdir -p "$dest"
cp RESULTS.md RESULTS.pdf resultant-{cpu,aa}.{svg,png} "$dest/"
