#!/usr/bin/env bash
# Build REPORT.pdf from README.md and SURVEY.md. Document rendering only (research-visuals
# skill); no research result is computed here.
#
# Route: pandoc -> standalone HTML with MathML -> headless Google Chrome print -> Ghostscript
# recompression. The Typst and tectonic engines were tried first and rejected for this
# document: pandoc's Typst writer emitted the long tables as unbreakable blocks (heading-only
# and blank pages), and the LaTeX route gave five-column tables equal widths with code
# overflowing the cells. Requires pandoc 3, Google Chrome, Ghostscript.
#
#   figures/build_report.sh            # writes REPORT.pdf next to README.md
set -euo pipefail
cd "$(dirname "$0")/.."
CSS="$(pwd)/figures/report.css"
CHROME="${CHROME:-/Applications/Google Chrome.app/Contents/MacOS/Google Chrome}"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
cat README.md SURVEY.md > "$TMP/report.md"
pandoc "$TMP/report.md" -s --math-method=mathml --metadata lang=en -c "$CSS" -o "$TMP/report.html"
"$CHROME" --headless=new --disable-gpu --user-data-dir="$TMP/profile" \
  --no-pdf-header-footer --print-to-pdf="$TMP/raw.pdf" "file://$TMP/report.html" 2>/dev/null
gs -q -dNOPAUSE -dBATCH -dSAFER -sDEVICE=pdfwrite -dPDFSETTINGS=/prepress \
  -dCompatibilityLevel=1.5 -dSubsetFonts=true -dEmbedAllFonts=true \
  -sOutputFile=REPORT.pdf "$TMP/raw.pdf"
pdfinfo REPORT.pdf | grep -E 'Pages|Page size'
ls -la REPORT.pdf
