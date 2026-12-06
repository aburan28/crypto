# M61 Dickson quartic solver: bounded component diagnostic

Date: 2026-12-04 UTC. This entry copies the visual record of the frozen
coordinate-input quartic study for browsing. The source of truth is
[`research/m61_dickson_quartic_solver_20261203/`](../../research/m61_dickson_quartic_solver_20261203/):
the [results report](../../research/m61_dickson_quartic_solver_20261203/REPORT.md),
the [baseline 00:15 run](../../research/m61_dickson_quartic_solver_20261203/reports/run-20261204T0015Z/RUN.md),
the [native 00:38 run](../../research/m61_dickson_quartic_solver_20261203/reports/run-20261204T0038Z/RUN.md),
the [frozen analyzer TSV](../../research/m61_dickson_quartic_solver_20261203/evidence/analysis.tsv),
and [plotting source](../../research/m61_dickson_quartic_solver_20261203/figures/plot_costs.py).

| Copied PDF | Source PDF |
| --- | --- |
| [RUN_BASELINE.pdf](RUN_BASELINE.pdf) | [baseline run](../../research/m61_dickson_quartic_solver_20261203/reports/run-20261204T0015Z/RUN.pdf) |
| [RUN_NATIVE.pdf](RUN_NATIVE.pdf) | [native run](../../research/m61_dickson_quartic_solver_20261203/reports/run-20261204T0038Z/RUN.pdf) |
| [RESULTS.pdf](RESULTS.pdf) | [results report](../../research/m61_dickson_quartic_solver_20261203/REPORT.pdf) |

Each graph has [SVG](baseline-probes.svg)/[PNG](baseline-probes.png)
copies for baseline probes, [SVG](native-costs.svg)/[PNG](native-costs.png)
copies for native expansion/F4 diagnostics, and
[SVG](phase-multiplications.svg)/[PNG](phase-multiplications.png) copies for
the same-target phase ledger. PNGs were rendered at 150 dpi from the same
matplotlib source as the SVGs.

All 13 selected targets completed with zero censors. At `B=16`, the native
symbolic phase alone cost 51,825–155,654 recorded Fp multiplications,
while the exact 2+2 table plus one query cost 7,776–7,840 on these targets.
The native F4 diagnostic counter was 2.206–2.208 billion charged row
multiplication equivalents, and its four `B=16` producer wall times were
0.669–0.764 seconds. One coordinate query was run per fixture, on a local
5-vCPU AMD EPYC 9V74 cloud container with a 2 GiB child address-space cap,
without CPU pinning or a calibrated timing environment. These are component
diagnostics, not a full ECDLP or a measured matched-rho speed ratio.

This entry is outside the admitted performance table: relation collection,
linear algebra, target descent, complete F4 field accounting, and a matched
rho reference were not measured. The study's exact output-size bound
concerns only unshared raw expanded-polynomial materialization.
