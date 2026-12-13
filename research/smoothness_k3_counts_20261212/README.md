# When can a cover have 22 zeros?

[Three-page report and chart](REPORT.pdf) · [TeX](REPORT.tex) · [Case ledger](records/boundary-cases.tsv) · [Replay](replay.sh)

**If a dictionary of size 28 has 22 classes with zero ninth coordinate, exactly four classes belong to the mixed subsystem. Every realized pair on row 277 must consist of two zero classes.** This narrows the upper endpoint of the [17–22 count range](../smoothness_k3_partition_20261212/README.md). The size interval for fixture 4 remains **28–34**. [pcc:unverified]

The sum for separate dictionaries on resolved fixtures remains 41–47, including [13 on fixture 8](../smoothness_k3_eight_min_20261212/) and zero on fixtures 5 and 7. Fixtures 1, 2, 3 and 6 remain unresolved. No general smoothness or speed claim follows. [pcc:unverified]

## The boundary proof

The [original rows](../smoothness_k3_top_20261212/check.rs) use all 272 signed factors and 5,504 free genuine triple classes through height 14 with no genuine pair additions. Pay for each height-16 triple class up to sign only once across all fibres. Use the original minimum lift heights, both signs and all minimizing ties, with at most two letters and repetition allowed. The inputs retain all 2,728 labels, 2,137 residual orbits of 4,274 targets, 386,926 singleton and 356,240 joint supports. Fixed points, infinity and nonimages remain separate. [pcc:unverified]

Row 277 forces one of 176 disjoint pairs F. Row 934 has the same supports. The [mixed rows](../smoothness_k3_joint_20261212/subsets.rs) require at least four of their 796 classes. All 38,416 covers with four come from combining one of [196 pairs](records/mixed-pairs.tsv) in each of two disjoint families. The [product check](families.rs) proves exhaustion by matching the independent enumeration including joint edges. [pcc:unverified]

| Mixed count | Impossible by inactivity | Excluded by weights | Retained |
|---|---:|---:|---:|
| Exactly four | 46 | 34 | 96 |
| At least five | 0 | 176 | 0 |

The retained column means the hypothesis already satisfies the implication. It establishes no feasible solution. Because F can be any realized pair, the conclusion applies even to a dictionary realizing multiple pairs. The [integer reader](boundary.rs) tests every required case against the original supports. All assigned splits have both signs represented. A failed search supplies no bound. [pcc:unverified]

Each projected list includes all singleton supports and at least one endpoint of each joint support. Its demand is one. Three projected rows give demand two by summing, halving and rounding up coefficients. F is one block for row incidence. Count weights charge its endpoints separately. The checker subtracts F and the selected side of any class decision, then compares residual demand with the maximum remaining charge times the remaining slots.

In 32 cases both forced endpoints are nonzero and outside the mixed universe. They and the four mixed classes exhaust the six nonzeros. Discovery can omit all other nonmixed nonzero slots. To restore the ordinary format, [add 100,000,000](lift.rs) to both count weights. Demand increases by 26 times this amount. The permitted remaining classes take one increment each and the omitted ones take none. The checker then tests every eligible class without assuming the discovery restriction. Two other nonzero pairs use active mixed endpoints and have ordinary split proofs. [pcc:unverified]

## Two exact results on 38 rows

The 24 pure rows have only singleton classes of absolute ninth coordinate one. Together with the 12 mixed and two forced rows they define the subsystem below. All its claims assume the restrictions established above. The [proof by cases](records/boundary.txt) uses all 2,137 rows as its input. [pcc:unverified]

1. **Minimum zero classes.** The pure rows give twelve distinct lists. After removing unusable edges their joint graph has no cycle with distinct row labels, even with a common extra label on all zero forced edges. Choose one edge per missing label. A forest uses one more vertex per component than its number of edges. The [subset recursion](forest.rs) minimizes components by splitting at F, combining disjoint rooted masks and partitioning the remaining labels. Every tree arises by splitting at an edge. No combination of disjoint labels can meet at an extra vertex because it would give a forbidden cycle. The [288 constructions](records/forest.tsv) attain these conditional minima for all 96 choices with zero, one or two eligible pure singleton classes. They include the forced endpoints. [pcc:unverified]
2. **A strict inequality.** Among rows 21, 44, 64, 156, 227, 1347, 1422, 1465 and 1526, two eligible singleton classes cover at most five. The sum of the smaller endpoint weights over joint supports on those rows must therefore reach four on any integer cover. A [fractional example](records/thirds.tsv) of weight 28 with 22 zeros gives only 11/3. The [checker in thirds](thirds.rs) proves every projected single row and every one of 9,880 rounded triples with repetition passes. It lower-bounds the charge of each designated disjoint edge by grouping its equal-weight ends before rounding. The example tests the 38-row relaxation only. [pcc:unverified]

## Reproduction and costs

Run `bash replay.sh` from this directory with the [parent dependencies](../smoothness_k3_partition_20261212/README.md). Use an empty `EXPORT_DIR` to keep regenerated files. To reuse an existing parent export set `PRIOR_DIR` to its absolute path. The default runs upstream reconstructions. The [regression](regression.sh) compares four old ledgers byte for byte and checks a deliberately split proof before removing either branch or both.

Clean detached replay with the regenerated parent export took 20.2 seconds here including compilation and 11 tests. Upstream costs are additional. The [115 certificate records](records/boundary-cost.tsv) require 69,817 terms, 26,542,463 support inspections and 24,953,671 class and block load additions. Across 213 necessary proof leaves the minimum surplus is 13,108 integer units. Removing rounding at the same weights leaves no positive surplus. [pcc:unverified]

Optional discovery uses `bash regenerate.sh "$EXPORT_DIR"` with GNU patch and the [pinned HiGHS library](../smoothness_k3_eight_min_20261212/README.md) first on `LD_LIBRARY_PATH`. The saturated, active-endpoint and larger mixed groups took 69, 53 and 1,060 numerical solves respectively. Observed construction times were 76.9, 71.3 and 1,508.3 seconds with overlapping jobs. Each compressed group stores up to six complete records. Replay needs no numerical optimizer. [pcc:unverified]

The test of 11 nonzeros and the remaining exact-four cases at 22 zeros are ongoing. See the [session log](../../docs/session-logs/2026-12-12.md) for exploratory comparisons and failed attempts. Research-kb MCP and Lean were unavailable. [pcc:unverified]
