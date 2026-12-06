# Native receipt chart

This Rust program reads the independently analyzed native panel JSON
(`m61-dickson-y-receipt-analysis/v2`) and emits an editable SVG. It validates
the fixed coordinate manifest and verdict/complete combinations before
drawing. It never reruns the solver or interprets a censored row as a miss.

From the repository root, after the Rust panel and analyzer finish:

```sh
CARGO_HOME=/workspace/.cargo CARGO_TARGET_DIR=/workspace/.cargo-target \
  cargo run --offline --release \
  --manifest-path research/m61_dickson_y_matrix_20261204/figures/native_chart/Cargo.toml -- \
  research/m61_dickson_y_matrix_20261204/evidence/NATIVE_PANEL/analysis.json \
  research/m61_dickson_y_matrix_20261204/figures/native-panel-status.svg
```

The output path must be new. The wall bars show each process's recorded wall
time as a fraction of its own frozen cap (120 s for B4/B8, 180 s for B16).
The bars are host diagnostics, not field-operation costs, matched-rho
comparisons, or algorithmic complexity evidence. `undetermined` and gated
`construction_only` remain visible as incomplete decisions.
