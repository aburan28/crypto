# Dickson y-chart coordinate panel (Rust local diagnostic)

Date: 2026-12-04. This is a censored research run, outside admitted
performance results. The source of truth is the [study](../../research/m61_dickson_y_matrix_20261204/),
its [frozen protocol](../../research/m61_dickson_y_matrix_20261204/PROTOCOL.md),
[native raw panel](../../research/m61_dickson_y_matrix_20261204/evidence/native_panel_rust_20261204T0338Z/),
and [benchmark record](../records/20261204T0337Z-m61-dickson-y-matrix-rust-local.json).
The files in this directory are byte-identical browsing copies of the
native study PDFs and chart. The separate [first local
attempt](../20261204-m61-dickson-y-matrix/) used Python scheduling and
receipt analysis; it remains historical diagnostic evidence.

The Rust runner scheduled 13 coordinate-input cells. Four B4 cells had
complete decisions: one independently replayed p367 relation, one
certified p367 miss, and two geometric refusals. Five B8 processes
aborted on allocation near the 2 GiB child address-space cap. The
frozen B8 pair gates kept four B16 searches at construction only. All
eight fixed controls, full independent verifier replay, and four
one-field mutation refusals passed. The Rust analyzer verified raw
hashes, source/qualifier custody, caps and gate decisions.

At p367/B4 the planted/absent lifted inputs each had 669 terms and
partial F4 row-reduction equivalents of 2,181,830,911 and
2,179,827,850. These omit F4 preprocessing and other search/witness
work. The shared five-vCPU host timings are local diagnostics with no
EKS admission or matched rho. There is no complete per-query cost,
relation yield, rank, descent, ECDLP solve or `p^(2/5)` claim.

Browsing copies: [run report](RUN.pdf), [results report](RESULTS.pdf),
and [native status chart](native-panel-status.svg)
([150 dpi PNG](native-panel-status.png)).
