# Zero counts in a size-28 dictionary on K3 fixture 4

[Report and chart](REPORT.pdf) · [Low cutoff](records/11-cases.tsv) · [High cutoff](records/22-cases.tsv) · [Reflection](records/reflection.tsv) · [Replay](replay.sh)

**Every size-28 cover must contain 17 to 21 classes whose ninth coordinate vanishes. With exactly four mixed classes, it needs 18 to 21.** The [previous implication at 22](../smoothness_k3_counts_20261212/) left 96 forced choices open. The interval for the minimum size remains **28–34**. The inequalities leave some counts undecided and supply no examples of size 28. [pcc:unverified]

| Mixed classes | Excluded nonzero count | Excluded zero count | Remaining zero counts |
|---|---:|---:|---:|
| Exactly 4 | ≥11 | ≥22 | 18–21 |
| At least 5 | ≥12 | ≥22 | 17–21 |

## What the reader verifies

Keep all 272 signed factors and 5,504 genuine triple classes through height 14 with no genuine pair additions. Pay once per height-16 triple class up to sign across all fibres. Use at most two letters with repetition at the original minimum lift height. All signs and ties enter the [support reconstruction](../smoothness_k3_top_20261212/check.rs) from 2,728 labels, 2,137 residual orbits of 4,274 signed targets, 386,926 singleton and 356,240 joint supports. The prior readers treat fixed points, infinity, singular fibres and nonimages separately. [pcc:unverified]

Rows 277 and 934 have identical supports. Fix any one of their 176 disjoint pairs F in the dictionary. The [mixed subsystem](../smoothness_k3_joint_20261212/subsets.rs) of twelve rows needs at least four classes in its universe of 796. Exactly four restricts them to 124 active classes by enumeration of all 38,416 such covers. This excludes 46 choices of F under equality. The reader visits the remaining 130 and all 176 under the inequality. [pcc:unverified]

Each projected list includes every singleton and one or both ends of each joint support. A cover must hit it. Summing three demands, dividing by two and rounding up gives demand two, with each class charged half its hit count rounded up. F counts as one block for hits and as two classes for count constraints. Add the weighted count demands with nonnegative multipliers, allowing either sign on the mixed equality. The [threshold change](threshold.patch) applies 11 only under equality. The other case retains the [prior 12 proof](../smoothness_k3_partition_20261212/README.md). [pcc:unverified]

On each signed decision path remove the classes already paid for and subtract their charges from demand. For residual demand R, remaining slots b and greatest available class charge M, a strictly positive R − bM proves impossibility. The [selector](select.rs) shares records across choices of F, requiring a complete tree with both signs at each split. The [independent reader](../smoothness_k3_partition_20261212/disjunction.rs) decodes the projections again and checks the branches directly. Proof IDs start at zero in each ledger. [pcc:unverified]

## A reflection of the supports

For a label v write n for its ninth coordinate. Subtract n times `(2,−1,−1,−1,−1,−1,−1,−1,2,0)` and normalize the first nonzero entry to be positive. Before normalization the ninth coordinate changes sign. Applying the linear map twice gives the identity, and the map respects overall sign. [pcc:unverified]

The [checker](reflection.rs) verifies that this permutes all 16,288 slots. It fixes exactly the 8,640 zero classes and preserves the active mixed set. Mapping both endpoints sends each complete support row to a row with the same multiplicity. Pair equal rows in occurrence order to get an involution fixing 51 rows. Of the forced choices, 96 are fixed and 80 form 40 pairs. Thus there are 136 orbits. The proof checks both members of each pair. This symmetry of the finite coverage data imposes no invariance requirement on the dictionary. [pcc:unverified]

## Costs and replay

The [transcript](records/verify.txt) gives the following totals. Removing the rounding at identical weights produces zero positive surpluses for each cutoff. This control does not bound the best possible unrounded weights. [pcc:unverified]

| Cutoff | Records | Terms | Rounded triples | Support checks | Load additions | Leaves | Least surplus |
|---|---:|---:|---:|---:|---:|---:|---:|
| Nonzero | 14 | 15,964 | 5,742 | 8,545,831 | 7,611,848 | 306 | 1,598 |
| Zero | 658 | 359,009 | 120,095 | 151,498,918 | 133,961,675 | 756 | 378 |

The new nonzero search took 150 numerical solves over 2,912.9 seconds. For the zero cutoff the three new runs took 3,633, 2,757 and 929 solves over 3,549.4, 2,677.1 and 876.4 seconds respectively. These are elapsed times for the contributing prefixes with concurrent jobs. Of [676 inputs](records/selection.txt), 115 are reused from the earlier implication and 543 additional records survive selection. The new certificates take 391,872 and 4,345,444 compressed bytes respectively. Replay from clean committed sources with the regenerated parent took 59.2 seconds including compilation and negative tests. Upstream costs are additional. [pcc:unverified]

Run `bash replay.sh` in this directory with the [parent dependencies](../smoothness_k3_counts_20261212/README.md). The default reconstructs the earlier studies from their inputs. Set `EXPORT_DIR` to a fresh directory to keep the output. To reuse an already regenerated parent export, set `PRIOR_DIR` to its absolute path. The regression doubles the earlier proof lists and recovers their ledgers byte for byte. The selector must reject the 96 gaps in the parent implication. The independent reader must also reject a missing split leaf. [pcc:unverified]

For optional discovery, place the [pinned HiGHS library](../smoothness_k3_eight_min_20261212/README.md) first on `LD_LIBRARY_PATH` and run `bash regenerate.sh "$EXPORT_DIR"`. The [three runs](lanes.patch) build candidate proof records for 22 zeros. They stop at fixed subtree boundaries. Only successful integer replay certifies an exclusion. Each archive stores complete records from one discovery batch. [pcc:unverified]

The resolved sum for separate dictionaries remains 41–47 including [13 on fixture 8](../smoothness_k3_eight_min_20261212/) and zero on fixtures 5 and 7. Fixtures 1, 2, 3 and 6 are unresolved. No general smoothness or speed claim follows. The [journal](../../docs/session-logs/2026-12-12.md) records the ongoing 11-nonzero search with five or more mixed classes. Lean and research-kb MCP were unavailable. [pcc:unverified]
