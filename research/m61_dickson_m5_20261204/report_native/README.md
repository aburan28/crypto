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
Use the compiled Inkscape renderer for a 150 dpi PNG, and Pandoc for a
source-linked PDF. Historical Python-scheduled control plots are diagnostic
provenance, not inputs to this analyzer.
