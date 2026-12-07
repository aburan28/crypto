# Reproducible figures

The second panel's [native Rust chart generator](native_chart/README.md)
reads only the independently verified v2 Rust analysis and emits
`native-panel-status.svg`. The checked [150 dpi PNG](native-panel-status.png)
was rendered from that SVG with Inkscape and quantized to a 16-color
palette (59,817 bytes, within the Git artifact limit). The [dated Rust
run report](../reports/run-native-20261204T0338Z/RUN.md) and
`REPORT-native.pdf` embed this native chart. The earlier figures below
were produced by Python scripts for the first panel; they remain
historical diagnostics and are not used to generate the second result.

`plot_pipeline.py` produces the editable explanatory `pipeline.svg` and its
150-dpi PNG. It distinguishes the toy coordinate-search arm from the selected
M61 supplied-section control. The diagram contains no measured costs.

`plot_costs.py` reads the frozen local [panel analyzer](../evidence/native_panel_local_20261204T0222Z/analysis.json),
[panel summary](../evidence/native_panel_local_20261204T0222Z/panel_summary.json),
and the prior study's exact same-cell [2+2 receipts](../../m61_dickson_quartic_solver_20261203/evidence/baseline_panel/).
It emits `search-costs.svg`, `search-costs.png` at 150 dpi, and
`search-costs.data.json` with source hashes and the copied per-cell values.
Both PNG scripts use fixed indexed palettes after rendering, preserving
150 dpi and keeping each image below the repository's 64 KiB Git artifact
limit. The SVGs remain the editable color sources.
From the repository root:

```sh
python3 research/m61_dickson_y_matrix_20261204/figures/plot_costs.py \
  --analysis research/m61_dickson_y_matrix_20261204/evidence/native_panel_local_20261204T0222Z/analysis.json \
  --summary research/m61_dickson_y_matrix_20261204/evidence/native_panel_local_20261204T0222Z/panel_summary.json
```

The three axes have different units. The F4 counter covers row-reduction
multiplication equivalents only; censored cases have no inferred F4 value.
The 2+2 hash probes are exact control receipts, not a conversion to full
search cost. Colors and zero-height marks distinguish completed relations,
certified misses, geometric refusals and censors. No speed ratio, uncertainty
interval or complexity exponent is inferred from this figure.

The visual appendix in `RESULT_FIGURE.md` adds both figures to `REPORT.pdf`.
From the study directory:

```sh
pandoc REPORT.md figures/RESULT_FIGURE.md -o REPORT.pdf \
  --pdf-engine=xelatex -V geometry:margin=0.72in -V colorlinks=true \
  -V mainfont='DejaVu Serif' -V monofont='DejaVu Sans Mono' \
  -H figures/pdf-unicode.tex --lua-filter figures/pdf-code-wrap.lua
```

The dated `reports/run-20261204T0222Z/RUN.pdf` is rendered from its
`RUN.md` in that directory with the same fonts, header and Lua filter,
using a 0.60-inch margin. The filter permits line wrapping in 64-digit
SHA-256 code spans solely for PDF presentation.
