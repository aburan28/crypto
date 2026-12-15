#!/bin/sh
# Run in reports/. Supply a fresh output directory for logs and page previews.
set -eu
mkdir "$1"
for source in results.tex run-*/*.tex; do
    name=$(basename "$source" .tex)
    for pass in 1 2; do
        pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$1" "$source" > "$1/$name-$pass.txt"
    done
    if grep -E 'Overfull|Missing character|undefined references' "$1/$name.log"; then exit 1; fi
    cp "$1/$name.pdf" "${source%.tex}.pdf"
    pdftoppm -scale-to 1000 -png "$1/$name.pdf" "$1/$name"
done
