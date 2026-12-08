# BTMS1 late-suffix two-relocation result

Verdict: **RANK_SUFFIX_EXHAUSTED**. All 16,381 frozen exact-distance-two
suffix orders were generated and scored. Of 13,443 structurally eligible
orders, eight meet every non-rank resource ceiling. All eight then fail the
unchanged exact best-balanced-rank ceiling, so no order qualifies and no
champion exists.

## Complete finite census

| Stage | Orders |
|---|---:|
| raw ordered two-move tuples | 44,100 |
| unique suffixes within radius two | 16,578 |
| excluded anchor and radius-one suffixes | 197 |
| new exact-distance-two suffixes | 16,381 |
| structurally eligible orders | 13,443 |
| non-rank resource survivors | 8 |
| uncensored rank audits | 8 |
| qualified orders | 0 |

The immutable prefix, smallest-witness, overlap and permutation controls all
pass. The corpus digest is
`da4a69ab51a71fdc2e0baa98b2695c1cdb88b768a75e8b2b490e282f4db1b8d9`;
the complete structural stream digest is
`852b7b62774a1f22d3e2c6c3ab29707d5de6754771c771a0ea64b27750cf120c`.
The 2,938 ineligible orders all have width 13. Every eligible order has width
12 and between 57,640 and 70,952 exact table operations.

## Resource screen

| Exact non-rank regression set | Orders |
|---|---:|
| none | 8 |
| payload only | 12,783 |
| entries only | 48 |
| entries and payload | 596 |
| multiplications, entries and payload | 8 |

All 13,443 eligible orders pass final count, additions and coefficient bits;
13,435 pass multiplications, 12,791 pass live entries and 56 pass payload.
Fourteen attain the 2,141-bit payload minimum, far below the 4,680-bit
ceiling, but six of those fail another non-rank ceiling. The complete eligible
resource stream digest is
`5e439ceb6b4bcaecde8353caf14ba757bf9c476ef37bdc95ed6804d220a06c76`.

## Exact rank stop

All eight non-rank survivors have width 12, 66,856 operations, 65,900
additions, 106,466 multiplications, nine-bit maximum coefficients and 2,141
peak payload bits. Their exact rank outcomes are:

| Rank outcome | Orders |
|---|---:|
| canonical rank 16, balanced rank 3 | 4 |
| canonical rank 18, balanced rank 3 | 2 |
| canonical rank 21, balanced rank 3 | 1 |
| canonical rank 27, balanced rank 3 | 1 |

Thus six meet the canonical-rank ceiling of 18 and fail only the frozen
best-balanced-rank ceiling: rank 3 versus the required rank at most 2. The
other two fail both rank gates. Every audit is uncensored; the threshold is not
relaxed after seeing the result.

The deterministic closest rank miss uses suffix moves `(7,0)` then `(8,0)`.
It has 6,471 peak entries, canonical rank 16 and balanced rank 3. Its order
SHA-256 is
`46079c854b87bfeaed309655f07b2b77f0b48ec761c18afdc8d14e618143abaf`
and its full audit SHA-256 is
`034c98e90fdc6085de60ad1d5c0701b8b82dde43efa5d45a568193b8ab41a71b`.

## Controls and replay

- Both authorized calls exit zero in 66.043 and 65.775 seconds. These wall
  readings are capture practicality, not performance evidence.
- Baseline, candidate, mutation, report and stdout bytes are identical across
  calls; both stderr files are empty.
- The complete predecessor result reparses and rehashes before the new corpus
  is admitted, including its universal payload failure and thirteen-way
  5,823-bit minimum.
- Frozen W4 circuit, canonical, deep-order and full-resource hashes replay
  exactly; all 256 multiplication assignments and the packed-assignment-20
  mutation pass.
- Tiny full/screen equality, malformed-order refusal and exact-factor mutation
  controls pass. Every candidate final count is 256.

The primary report SHA-256 is
`5d7ebf58097ab892691c54e8ec6e8be0a802d052d5e57b0deb9c8e4e1058a1b8`;
the stdout SHA-256 is
`22c49d68ba7374c4136d3fcea617cc7aea90715b8e01639e87898ee82368dd9a`.
For Git custody, the byte-identical raw report and stdout pairs are stored
losslessly as deterministic `*.zst` files. `zstd -d -c` reconstructs the
8,024,760-byte report and 8,024,761-byte stdout with the hashes above; packed
SHA-256 values and paths are in `SUMMARY.json`. The three small anchor
artifacts and empty stderr captures remain direct files. Runs were local,
evidence is stored in Git, and S3 was not used.

## Claim boundary and next lead

This closes only the exact-distance-two corpus of the frozen 15-edge late
suffix. It does not exhaust all 168-edge orders, authorize a third relocation,
reopen width five, prove a multiplier family or establish a complete
index-calculus advantage. `[pcc:unverified]`

The next bounded lead is the six rank-only misses, not a post-hoc rank-ceiling
change. A separate outcome-free protocol should use SAT-guided exact tensor
rewrite synthesis at their width-attaining separators, require exhaustive
truth-table equivalence and every unchanged resource/rank ceiling, and demand
a width-independent rewrite rule before touching the width-five holdout. If a
complete frozen rewrite corpus cannot turn balanced rank 3 into rank at most
2, this schedule-derived tensor lead is exhausted and the search should return
to the support-selector SAT oracle. `[pcc:unverified]`
