#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
export XDG_CACHE_HOME="$work/cache"
trap 'rm -rf -- "$work"' EXIT

# Preserve the vector source and an indexed preview for Markdown.
dot -Tsvg pipeline.dot -o "$work/pipeline.svg"
dot -Tpng -Gdpi=114 pipeline.dot |
  convert - -alpha remove -dither None -colors 64 -strip \
    -define png:exclude-chunk=date,time "PNG8:$work/pipeline.png"

# Graphviz's PostScript output uses Latin-1. Use ASCII equivalents in print.
sed -e 's/DejaVu Sans/Helvetica/g' -e 's/≤/<=/g' -e 's/·/-/g' pipeline.dot |
  dot -Teps | gs -q -dSAFER -dBATCH -dNOPAUSE -dEPSCrop -dEmbedAllFonts=false \
    -sDEVICE=pdfwrite -sOutputFile="$work/graph.pdf" -
sed 's@](pipeline.png)@](graph.pdf){width=5.7in}@' REPORT.md > "$work/source.md"
(
  cd "$work"
  pandoc source.md -f markdown+tex_math_dollars -o REPORT.pdf \
    --pdf-engine=pdflatex -V geometry:margin=0.67in -V fontsize=10pt \
    -V fontfamily=txfonts --no-highlight \
    -V header-includes='\pdfmapfile{pdftex_ndl14.map}\usepackage{courier}\DisableLigatures[f]{encoding=*, family=*}'
)

# Keep both data files eligible for ordinary Git storage.
for file in REPORT.pdf pipeline.png; do
  if (( $(wc -c < "$work/$file") > 65536 )); then
    echo "$file exceeds the repository's 64 KiB limit" >&2
    exit 1
  fi
done
mv "$work"/{REPORT.pdf,pipeline.svg,pipeline.png} .
