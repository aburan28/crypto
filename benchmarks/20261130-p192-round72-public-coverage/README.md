# Native Round72 public-coordinate coverage diagnostic

All 24 original cases, 24 fresh replays/comparisons and both audits passed.
The three historical public points have no useful witness in prefixes through
index 4095. Each case retains exact-zero17 and invalid-label controls; eight
corrupted artifacts reject. Scalar extraction remains open.

[Full results](../../research/p192_round72_public_coverage_20261130/RESULTS.md),
[PDF](RESULTS.pdf), [graph](coverage-counts.svg),
[record](../records/20261130T1939Z-p192-round72-public-coverage.json).

Native named call counts are separate units; group/FLINT internals and other
opaque work are not free. Outer clocks 17.69s and 61.86s cover different original
and fresh workflows. Xeon 8573C, CPU 0, 120 seconds/2 GiB per command. These are
descriptive local resources, with no L2, S3 or timing-ratio admission. The graph
shows exact original public_Q counters; the other targets match their cost
ledgers but retain separate coordinates and transcripts in the raw archive.
This diagnostic is outside admitted performance rows and moves no leaderboard.
