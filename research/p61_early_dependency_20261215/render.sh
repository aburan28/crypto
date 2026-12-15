#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
export SOURCE_DATE_EPOCH=1797292800 TZ=UTC
export XDG_CACHE_HOME="$work/cache"
trap 'rm -rf -- "$work"' EXIT

source_dir=$PWD
cd "$work"
inkscape "$source_dir/savings.svg" --export-type=png --export-width=1000 -o "$work/view.png"
convert "$work/view.png" -alpha remove -dither None -colors 16 -strip \
    -define png:exclude-chunk=date,time "PNG8:$work/savings.png"

cd "$source_dir"
sed 's@](savings.png)@](savings.png){width=6.7in}@' REPORT.md |
  awk '/^## Counting tuples|^## The item exponent|^## A stronger finite|^## The full catalog|^## From formal|^## Pricing|^## Reproducing/ { print "\\newpage\n" } { print }' > "$work/source.md"
(
  cd "$work"
  pandoc source.md -f markdown+tex_math_dollars -o REPORT.pdf \
    --pdf-engine=pdflatex -V geometry:margin=0.70in -V fontsize=11pt \
    -V fontfamily=txfonts --no-highlight \
    -V header-includes='\pdftrailerid{}\pdfobjcompresslevel=3\pdfcompresslevel=9\pdfmapfile{pdftex_ndl14.map}\usepackage{courier}\DisableLigatures[f]{encoding=*, family=*}'
)

# Keep both data files eligible for ordinary Git storage.
for file in REPORT.pdf savings.png; do
  if (( $(wc -c < "$work/$file") > 65536 )); then
    echo "$file exceeds the repository's 64 KiB limit" >&2
    exit 1
  fi
done
mv "$work"/{REPORT.pdf,savings.png} .
