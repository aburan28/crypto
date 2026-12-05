# Cold projective chain F4 panel — bounded result

Producer result, 2026-11-29. [pcc:unverified]

The frozen `PROTOCOL.md` was committed before execution. Source revision
`d31f076ac32e828f626258fc8b89f844a235658c`, binary hashes and CPU are in
`evidence/panel-20261129-v1/manifest.tsv`. `SHA256SUMS` verified every raw
case, resource file, flow record and rank report. Rust 1.98 release binaries
were used; one process built each target/arm from scratch. The local host is
diagnostic, without admitted timing calibration.

| Scope | Observed |
|---|---:|
| Planned attempts | 96 (64 comparisons, 32 rank targets) |
| Completed / 30-second timeout | 89 / 7 |
| Completed signed witnesses or misses disagreeing with group-law truth | 0 / 89 |
| Complete projective/affine pairs with differing truth | 0 / 28 |
| F4 calls censored by a solver bound | 89 / 89 completed |
| Oracle calls using grid fallback | 89 / 89 completed |
| Rank panel: hits / independent rows / base columns | 13 / 4 / 5 |

The seven timeouts were all at `t=3,m=7`: three at `p=769` and four at
`p=12289`. One chain cancellation at `p=769` finished in 29.9 seconds;
its projective partner timed out. All 57 completed comparison verdicts were
exact; 41 had a reachable target and 16 did not. Maximum observed completed
F4 elimination work was 5,485,157 multiply-adds, with grid fallback reaching
1,129,230,073 separately counted field multiplications. These maxima are not
completion bounds for timed-out cells.

The frozen F4 degree cap was 5. The projective builder reports maximum input
degree 6 in every completed projective cell; the affine builder reports 4.
Every completed F4 call was therefore censored, including all affine calls.
The exact verdicts came through the oracle's exhaustive grid fallback. This
panel validates cold accounting, chart construction and signed results at its
recorded scope; it does not measure a completed projective F4 decision, show
an affine chart miss, establish sufficient relation rank, or imply a smooth
auxiliary map or subpolynomial PDP cost.

The 32 known-scalar rank targets yielded four independent base-column rows.
One of the five columns remains undetermined in this panel. The replay
reconstructed every accepted row and re-added its signed witness to the
corresponding public target; dependent rows were kept in the raw records.
