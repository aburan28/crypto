
## Native Rust coordinate-panel figure

![The 13 source-frozen Rust coordinate cells. Four B4 decisions are complete; five B8 allocation failures remain undetermined, and four B16 cases were gated to construction only. Wall bars are local process diagnostics.](figures/native-panel-status.png){width=96%}

The editable [SVG](figures/native-panel-status.svg) was rendered from the
independently checked [v2 Rust analysis](evidence/native_panel_rust_20261204T0338Z/analysis.json)
by the [native chart generator](figures/native_chart/src/main.rs). Its wall
bars are fractions of each cell's 120/180 s cap. No complete-query
complexity or matched-rho ratio is inferred from the figure.
