# Visual appendix: what the panel measured

![Exact 13-cell plot of recorded lifted circuit input terms, partial native F4 row-reduction multiplication equivalents, and same-cell exact 2+2 hash probes. Missing bars are missing measurements, not zeros. The five B8 allocation aborts and four B16 gated constructions remain censors.](figures/search-costs.png){width=96%}

The [figure data](figures/search-costs.data.json) give the copied values,
source paths and SHA-256 hashes for the [frozen analysis](evidence/native_panel_local_20261204T0222Z/analysis.json)
and [panel summary](evidence/native_panel_local_20261204T0222Z/panel_summary.json).
The exact 2+2 probes come from the prior same-cell
[baseline receipts](../m61_dickson_quartic_solver_20261203/evidence/baseline_panel/).
The [editable plotting source](figures/plot_costs.py) has no cryptographic
calculation. Axes carry different units; the F4 phase counter is partial.
Each fixed cell ran once, so there is no uncertainty interval or estimated
runtime distribution.

![Pipeline diagram: coordinate input first needs a section search or certified miss. U, V and T check only a supplied section. Toy F4 tested the search; the M61 bridge used a supplied section. Rank and descent remain unmeasured.](figures/pipeline.png){width=98%}

The [editable pipeline source](figures/plot_pipeline.py) encodes the
[protocol](PROTOCOL.md), not performance data. Its M61 branch is a
supplied-section control and provides no M61 coordinate search.
