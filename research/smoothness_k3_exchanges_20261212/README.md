# How far is the component from a dictionary of size 33?

[Report and charts](REPORT.pdf) · [Rust checker](exchange.rs) · [Pair table](records/pairs.tsv) · [Replay](replay.sh)

**A cover of size 33 must introduce at least three new classes relative to every dictionary in this component.** Equivalently it can share at most 30 classes with any of the 1,002,144 vertices. The global minimum on fixture 4 remains **28–34**. [pcc:unverified]

This extends the [single-swap exclusion](../smoothness_k3_partition_20261212/README.md). The resolved sum for separate dictionaries remains 41–47, including [13 on fixture 8](../smoothness_k3_eight_min_20261212/), zero on 5 and 7 and the fixture 4 interval. Fixtures 1, 2, 3 and 6 remain open. [pcc:unverified]

## Model

Use the [original minimum lifts](../smoothness_k3_top_20261212/check.rs), all 272 signed factors and all 5,504 genuine triple classes through height 14, with no genuine pair additions. One height-16 dictionary is paid for across all fibres, one class up to sign. Words have at most two letters, with repetition. The input keeps 2,728 minimizing labels for 2,137 residual orbits of 4,274 signed targets. All signs and ties, the 386,926 singleton and 356,240 joint supports, and the free classes are unchanged. Fixed points, infinity and nonimages remain separate. [pcc:unverified]

The [parent replay](../smoothness_k3_partition_20261212/replay.sh) reconstructs the four signed completions, checks every deletion and validates the lower-bound cases. Here every exchange is tested on the complete support table. The traversal imposes no forced-pair or mixed-count restriction, so it permits all 176 pair choices and both count cases. No general smoothness or speed claim follows. [pcc:unverified]

## The exchange argument

Fix a feasible 34-class dictionary D in the component. A class p in D is indispensable if its removal loses some row. The intersection of the realized supports for each row gives exactly the classes whose removal loses it. Every single deletion in the component loses coverage. [pcc:unverified]

Suppose a 33-class cover B introduces exactly two classes x and y relative to D. Then it drops three old classes. For each dropped p the following conditions are necessary. [pcc:unverified]

1. Adding x and y to D without p repairs every row lost by removing p. This enlarged dictionary contains B.
2. Neither x nor y individually repairs those rows. Otherwise a single valid swap takes D to another vertex. Relative to that vertex B introduces only one new class, which the [component result](../smoothness_k3_partition_20261212/records/component.txt) excludes.

Thus the **same unordered pair** must be sufficient and individually necessary at three distinct deletions in the **same vertex**. The test deliberately retains the other two departing classes when considering each deletion. This relaxation can leave false positives. Any such positive would require checking the simultaneous change on the original rows. Here the relaxation leaves none. [pcc:unverified]

## Enumerating the options

For each deletion record the removed class, its lost rows and the surviving classes that occur in joint supports with unused classes on those rows. These data determine all one-class repairs and all irredundant two-class repairs. A single option for a row is either a singleton support or the missing partner of a surviving class. A joint support formed by the two new classes can additionally cover a row that neither covers alone.

The reader builds one mask per class showing the lost rows it can repair alone. Full masks yield the neighbors for the breadth-first traversal. For a pair whose union covers all lost rows, both masks must be nonempty and proper. Group identical masks and expand every complementary pair of groups. For any remaining pair, at least one row must use the two new classes jointly. Scan every joint edge on those rows, including edges with an endpoint having no individual hits.

Starting at the first signed completion, the reader processes each sorted dictionary exactly once and checks that the other three completions are reached. It reproduces the parent component and its 67,773,216 directed swaps. The component uses 300 distinct paid classes and has 34,072,896 deletion tests. [pcc:unverified]

| Count across distinct deletion profiles | Value |
|---|---:|
| Profiles | 84,818 |
| Largest lost-row count | 42 |
| Single-class options | 37,074 |
| Two-class options | 24,171,846 |
| Of those, requiring joint coverage | 932 |
| Distinct unordered pairs | 551,258 |

For each candidate pair collect every old class it can replace in some profile. Join two old classes if they ever occur together in a component vertex. Any triple dropped from one dictionary would form a triangle in this graph. Only 55 new pairs pass the triangle test. The filter allows three edges witnessed in different vertices. [pcc:unverified]

The final scan uses the exact vertices. It marks a candidate once or twice as it visits the deletions at a vertex and fails if the candidate occurs a third time. Across 9,226,416 matching incidences the maximum is two. The [table](records/pairs.tsv) reports how many vertices gave each count per pair. [pcc:unverified]

## Reproduction

Run `bash replay.sh` with the [prior dependencies](../smoothness_k3_partition_20261212/README.md). To reuse an existing partition export set `PRIOR_DIR` to its absolute path. Set `EXPORT_DIR` to a fresh directory to retain the new files. Reuse checks the original support digest and the signed witness digests.

The checker tests co-occurrence across machine words, a joint-only example and 700 deterministic small instances against direct enumeration. A second endpoint scan compares every surviving pair on every profile to the grouped calculation. [pcc:unverified]

[Session log](../../docs/session-logs/2026-12-12.md). Lean and the research-kb MCP were unavailable.
