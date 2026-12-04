# Native five-column report analyzer

This Rust program reads the native supplied-section control panel and the
native paired coordinate-search panel. It checks frozen case identities,
receipt hashes, process caps and independent qualification outcomes before
writing `analysis.json` and `costs.svg` into a new output directory.

```sh
cargo build --release --locked --offline --manifest-path \
  research/m61_dickson_m5_20261204/report_native/Cargo.toml
m5-native-report CONTROL_DIR PAIRED_DIR NEW_OUTPUT_DIR
```

The SVG places counted candidate field multiplications and complete 2+3
field multiplications in **separate panels**. Candidate F4 counts cover
row reduction only; the figure does not use their ratio as a cost test.

The final chart was rendered from the native SVG with compiled Inkscape and
compiled ImageMagick. The second ImageMagick step removes variable PNG
time/text chunks while preserving the 150 dpi `pHYs` metadata:

```sh
inkscape costs.svg --export-type=png --export-dpi=150 \
  --export-filename=/tmp/m5-render.png
magick /tmp/m5-render.png -colors 64 -type Palette \
  PNG8:/tmp/m5-indexed.png
magick /tmp/m5-indexed.png \
  -define png:exclude-chunks=tIME,tEXt,zTXt,iTXt \
  PNG8:native-costs.png
```

Two independent renders, once normalized, were byte-identical. Pandoc and
XeLaTeX rendered the source-linked report PDF. Historical Python-scheduled
control plots are diagnostic provenance, not inputs to this analyzer.
