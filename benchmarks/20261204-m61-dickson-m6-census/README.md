# E40 six-column toy census

The [frozen protocol](../../research/m61_dickson_m6_20261204/PROTOCOL.md),
[native producer](../../research/m61_dickson_m6_20261204/census.rs)
and [independent verifier](../../research/m61_dickson_m6_20261204/verify.rs)
define a complete exact p131071/B16,B32 toy census. The
[benchmark record](../records/20261204T0415Z-m61-dickson-m6-census-local.json)
was opened before the single native run.

In 128 coordinate queries per degree, B16 yielded two six-column
relations with rank 2 of eight; B32 yielded 29 relations with full
rank 11 of eleven over both group-order prime factors. A held-out B32
coordinate target descended with two fresh table queries (first miss,
second witness). The separate verifier accepted all exact decisions
and rejected a one-field raw TSV mutation. Local AMD EPYC 9V74 shared
five-vCPU wall was 0.0992 s for the combined producer; this includes
validation and is outside EKS timing admission.

The explicit 3+3 table has 448/1,320 signed triple entries, cubic in
the base size, and every query scans it. There is no complete
`Õ(B²)` multi-output extractor, M61 run or matched-rho speed ratio.
See the [source results report](../../research/m61_dickson_m6_20261204/REPORT.md),
[dated run report](../../research/m61_dickson_m6_20261204/reports/run-20261204T0423Z/RUN.md),
[raw receipts](../../research/m61_dickson_m6_20261204/evidence/native_census_20261204T0423Z/),
[results PDF](RESULTS.pdf), [run PDF](RUN.pdf),
[SVG](m6-toy-status.svg) and [150 dpi PNG](m6-toy-status.png).
