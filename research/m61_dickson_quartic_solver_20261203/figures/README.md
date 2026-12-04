# Figure and PDF sources

`plot_costs.py` reads only the frozen `../evidence/analysis.tsv`. It lays out
the recorded per-target symbolic Fp multiplications, F4 charged row
multiplication equivalents, signed-pair probes, and the **derived sum** of
baseline table plus query Fp multiplications. The derived bar is exactly the
two saved phase fields added, with no external calibration. Geometric
refusals have no F4 phase. Repeated deterministic baseline targets on a base
overplot. Each fixture was run once, so no error interval is inferred.

Regenerate the graph pairs from the study directory:

```sh
MPLCONFIGDIR=/tmp/m61-visuals-mpl \
XDG_CACHE_HOME=/tmp/m61-visuals-cache \
python3 figures/plot_costs.py
```

Pass `--svg-only` to regenerate normalized SVGs without touching the PNGs.
The script removes Matplotlib's cosmetic trailing whitespace from every SVG.

The Python script uses matplotlib for presentation only; all curve and
solver computations are in the committed Rust sources. It emits matching SVG
and 150 dpi PNG files. `RESULT_FIGURE.md` is the visual appendix source for
the complete `REPORT.pdf`; `pdf-unicode.tex` sets the one XeLaTeX math-glyph
fallback and fixed figure placement. From this study directory:

```sh
XDG_CACHE_HOME=/tmp/m61-visuals-cache pandoc \
  REPORT.md figures/RESULT_FIGURE.md -o REPORT.pdf \
  --pdf-engine=xelatex -V geometry:margin=0.72in \
  -V colorlinks=true -V mainfont='DejaVu Serif' \
  -V monofont='DejaVu Sans Mono' -H figures/pdf-unicode.tex
```

For each run, render its `RUN.md` from its own directory with Pandoc and
XeLaTeX, `-V geometry:margin=0.60in -V colorlinks=true` and the same two
fonts. The baseline and native reports are in `reports/run-20261204T0015Z/`
and `reports/run-20261204T0038Z/`. The PDFs and all six graph files are
copied byte-for-byte into `../../../benchmarks/20261204-m61-dickson-quartic-solver/`.
