# Dickson y-chart coordinate-input panel (local diagnostic)

Date: 2026-12-04. This is a censored research run, outside admitted
performance results. The source of truth is the
[study](../../research/m61_dickson_y_matrix_20261204/), its
[frozen protocol](../../research/m61_dickson_y_matrix_20261204/PROTOCOL.md),
[raw panel](../../research/m61_dickson_y_matrix_20261204/evidence/native_panel_local_20261204T0222Z/),
and [bench record](../records/20261204T0209Z-m61-dickson-y-matrix-local.json).
Files in this directory are byte-for-byte browsing copies of the study PDFs
and figures.

The scheduled 13 coordinate-input cells produced four complete verdicts and
nine censors. At p=367, B=4, the planted and absent cases each had 669 input
terms and 1,693 counted symbolic Fp multiplications in construction. F4
reported 2,181,830,911 and 2,179,827,850 row-reduction multiplication
equivalents, respectively. Their external child wall times were 0.834 and
0.607 seconds. The two other complete B=4 cells were geometric refusals
because they had fewer than four rational base columns. Five B=8 searches
failed externally at the 2 GiB child address-space cap; four B=16 searches
were withheld by the frozen admission gate and ran construction only.

Host: AMD EPYC 9V74, shared 5-vCPU Cloud host, with a 2 GiB `RLIMIT_AS` per
producer child and no CPU pinning. This local execution deviated from the
protocol's EKS backend. Wall times are diagnostic. F4 row equivalents omit
other search and recovery work and are not a full field-operation total.
There is no complete-query cost, relation collection, descent, linear algebra,
or matched rho run; no speed ratio or `p^(2/5)` claim is admitted.

Browsing copies: [run report](RUN.pdf), [results report](RESULTS.pdf),
[search cost chart](search-costs.svg) ([PNG](search-costs.png)), and
[pipeline diagram](pipeline.svg) ([PNG](pipeline.png)).
