# Ten nonzero classes on fixture 4

[Report and chart](REPORT.pdf) · [Case ledger](records/10-cases.tsv) · [Integer transcript](records/verify.txt) · [Replay](replay.sh)

**If a dictionary of size 28 contains ten classes with nonzero ninth coordinate, it needs at least five mixed classes and must avoid five specified forced pairs.** The [earlier bounds](../smoothness_k3_folded_20261212/) require 18–21 zeros, so ten nonzeros means exactly 18 zeros. The [mixed rows](../smoothness_k3_joint_20261212/subsets.rs) force at least four mixed classes. The two cases below use different thresholds. [pcc:unverified]

## Five exclusions with at least five mixed classes

For these five forced pairs the earlier root proof already excludes ten nonzeros. Lowering the nonzero threshold from 11 to 10 reduces demand by the corresponding weight γ. Every charge and the number of available classes stay fixed. The surplus after subtracting γ is still positive. Both indices and proof IDs are zero-based. [pcc:unverified]

| Pair | First slot | Second slot | Prior proof | New surplus |
|---:|---:|---:|---:|---:|
| 0 | 16521 | 31319 | 11 | 1,312,560 |
| 9 | 16550 | 31305 | 36 | 2,208,594 |
| 63 | 21842 | 29914 | 42 | 396,102 |
| 136 | 23861 | 28838 | 61 | 400,020 |
| 153 | 25207 | 27799 | 46 | 519,526 |

[Compare the assigned margins](compare.rs) in the [earlier ledger](../smoothness_k3_folded_20261212/records/11-cases.tsv). The original 11-nonzero exclusion still covers all 176 choices. The new arithmetic leaves 171 choices open at ten in this larger mixed case. [pcc:unverified]

## Exactly four mixed classes

The twelve mixed rows have disjoint halves with 196 admissible pairs per half at equality. The 38,416 quartets use 124 of the 796 mixed classes. Since the forced pair on rows 277 and 934 is mandatory, 46 choices containing an inactive mixed class are impossible at equality. For the other 130 choices, subtracting γ from the old assigned proof gives a best surplus of −353,146. New certificates cover all 130. [pcc:unverified]

Of the 130 choices, 96 close directly. The other 34 need splits up to depth nine. The [149 certificates](records/four/) cover 314 leaves with a minimum surplus of 1,528. In the unrounded control at the same weights none of these leaves keeps a positive surplus. The [comparison](compare.rs) also checks every one of the 252 prior leaves in the larger mixed case after translating proof IDs. [pcc:unverified]

Fixture 4 stays **28–34**. With [13 on fixture 8](../smoothness_k3_eight_min_20261212/) and zero on 5 and 7, the resolved sum with separate dictionaries stays **41–47**. Fixtures 1, 2, 3 and 6 remain unresolved. No general speed or smoothness claim. [pcc:unverified]

## How to check the count

Build all rows using the [original traces](../smoothness_k3_top_20261212/check.rs). There are 272 signed factors and 5,504 genuine triple classes through height 14, with no genuine pair additions. Pay once per height-16 triple class up to sign across all fibres. Keep original minimum heights and up to two letters with repetition, both signs and all 2,728 minimizing labels for 2,137 residual orbits of 4,274 targets. Fixed points, infinity, singular fibres and nonimages remain separate. The reader retains 386,926 singleton supports and 356,240 joint supports. [pcc:unverified]

A projected list contains every singleton option and at least one endpoint of every joint option. Any cover hits it. For three projected lists a block meeting h of them has charge ceil(h/2). The total is integral and at least 3/2, hence at least two. Treat the forced pair as one block on lists and count both classes in the mixed and nonzero tests. The [earlier reader](../smoothness_k3_partition_20261212/disjunction.rs) expands the projections from the full table. Its [conditional patch](reader.patch) makes the nonzero demand depend on the mixed case, using ten only at equality. [pcc:unverified]

Give every row inequality a positive integer weight. Use nonnegative weights for the nonzero threshold and the larger mixed inequality, and either sign for the mixed equality. Subtract charges of the forced pair and required classes from weighted demand. The remaining demand must exceed the number of open slots times the greatest eligible free charge. Each split requires both continuations, including when a branch closes early. [pcc:unverified]

## Reproduction

Run `bash replay.sh` here. Set `EXPORT_DIR` to an empty directory to keep the output. For incremental replay set `PRIOR_DIR` to the [folded export](../smoothness_k3_folded_20261212/replay.sh). The script checks hashes, rebuilds the reader, runs 14 tests and compares all ledgers. It rejects a missing leaf and a changed threshold. Use `bash baseline.sh /path/to/folded-export` to reproduce only the prior-margin calculations. [pcc:unverified]

For optional numerical discovery run `bash regenerate.sh "$frontier" "$out"` with a [frontier export](../smoothness_k3_frontier_20261212/), the retained conditional export and the [pinned HiGHS library](../smoothness_k3_eight_min_20261212/README.md) first on `LD_LIBRARY_PATH`. The [prefixes](records/prefixes) give program, starting index, stride and record count. The all program uses forced pairs in order after reflection filtering. The lanes program takes strided subsequences of a reversed fixed list. The target program handles choices 26, 63 and 148. Files are sorted by lane and serial within the two output directories. The [codec](codec.patch) expands reflections before selecting a union of complete signed subtrees. Neither solver status nor the stopping point enters the certificate. [pcc:unverified]

## Costs

The [six discovery prefixes](records/cost.tsv) include 2,267 numerical optimizations through the last retained input in each stream. Their elapsed times sum to 6,458.3 seconds with concurrent work. These costs exclude compilation, setup, any later discarded suffixes and a separate nonreflected pilot stopped after 247.9 seconds. Selection after expansion kept 149 of 168 input records. Their compressed first halves occupy 2,616,632 bytes. The two targeted files covering 26, 63 and 148 were independently regenerated and compared bytewise. [pcc:unverified]

The four-mixed reader processed 165,874 terms including 61,780 rounded triples, 85,564,680 support checks and 75,868,584 load additions. Clean incremental replay took 68.5 seconds including compilation and both corruption tests. The earlier two-threshold regression took 62.4 seconds and the trace replay from the checked pair-free parent took 174.0 seconds. Earlier stages cost extra. [pcc:unverified]
