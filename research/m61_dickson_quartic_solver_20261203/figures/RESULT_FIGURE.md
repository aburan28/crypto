# Visual appendix: same-target phase ledger

![Nine recorded `B=8,16` targets. Each bar is one frozen coordinate query.
The native bar counts symbolic Fp multiplications before F4; the 2+2 bar
sums recorded table-building and query Fp multiplications. The units agree,
but the native bar is only a lower-bound phase of its complete solver. No
matched-rho or full-ECDLP ratio is shown.](figures/phase-multiplications.png)

Source: [frozen analyzer TSV](evidence/analysis.tsv), raw
[native](evidence/native_panel/panel_summary.json) and
[baseline](evidence/baseline_panel/baseline_summary.json) receipts; plotting
source [plot_costs.py](figures/plot_costs.py). Each fixture was run once, so
there is no interval estimate. The absent targets remain in the figure.
