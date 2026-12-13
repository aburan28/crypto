# Which fixture 4 repairs can still improve the bound?

[Report and chart](REPORT.pdf) · [TeX](REPORT.tex)

**A dictionary of 33 or fewer classes must omit at least two of the [17 shared classes](records/shared).** Keeping any 16 forces a minimum of exactly 34. The unrestricted interval remains 28–34. The resolved sum for separate dictionaries is still 41–47, including [13 on fixture 8](../smoothness_k3_eight_min_20261212/) and zero on fixtures 5 and 7. Fixtures 1, 2, 3 and 6 remain open. [pcc:unverified]

## A smaller set of fixed classes

The [earlier study](../smoothness_k3_overlap_20261212/) proved that each of six fixed 25-class subsets needed nine additions. Intersect the first 25 columns of its [six examples](../smoothness_k3_overlap_20261212/records/cores). The intersection contains 19 classes, including the endpoints 16590 and 31295 of forced pair index 15. Delete those endpoints to obtain S. The [reader](verify.rs) recomputes S. All six [signed completions](../smoothness_k3_overlap_20261212/records/signed.txt) contain S. They supply an upper bound of 34 for every choice of 16 retained classes. [pcc:unverified]

The conditional lower bound allows the compulsory pair to change. Each omission test requires every other member of S to stay. The omitted member is optional. All other slots are available subject to the original model. [pcc:unverified]

## Complete coverage

Keep all 272 signed factors and 5,504 genuine triples through height 14. Each paid height-16 triple class gives both signs on every fibre. There are no genuine pair additions. A word may repeat a letter, uses at most two letters, and attains the original minimum lift height. The [trace-based inputs](../smoothness_k3_top_20261212/check.rs) retain every tie among 2,728 labels covering 4,274 signed targets on 39 finite fibres. The 2,137 residual orbits have no fixed points. The [inherited reader](../smoothness_k3_pairfree_20261212/) handles fixed points and infinity separately and excludes 49,350 nonimages and four singular parameters. No general smoothness or speed claim follows. [pcc:unverified]

The [checker](disjunction.rs) uses [rounded projected lists](../smoothness_k3_overlap_20261212/README.md). A list retains every singleton and an endpoint of every joint support. Every feasible word meets each list. For a group of three lists a selected block meeting h lists contributes ceil(h/2). Since the sum of h is at least three, the rounded sum is at least two. Count the forced pair as a single block costing two classes. The same rule on one list gives a right side of one. [pcc:unverified]

The [mixed enumeration](../smoothness_k3_joint_20261212/subsets.rs) still forces exactly four or at least five classes in the mixed universe. Only active classes can occur there in the equality case. For each possible forced pair F and optional member j, require the positive path prefix containing all of S except j and the endpoints of F. A class already paid for in F is never charged as a separate fixed slot. In particular, some choices of F overlap S. [pcc:unverified]

For each proof weight all terms positively and add the mixed count with its signed equality coefficient or nonnegative inequality coefficient. Subtract the charges of the pair and s other fixed classes from the right side to obtain R. Bound the remaining adjusted load per class by M. A 33-class solution would require R at most (31 − s) M. The [proof catalog](records/packing.tsv) and [verification transcript](records/verify.txt) give the costs and the least strict excess. [pcc:unverified]

| Mixed count | Eligible forced pairs | Optional choices | Checked leaves |
|---|---:|---:|---:|
| Exactly four | 130 | 17 | 2,210 |
| At least five | 176 | 17 | 2,992 |

The other 46 forced choices are impossible under equality. The 153 [certificates](records/packed/) occupy 442,556 bytes. Of 29,845 terms, 11,638 are rounded triples. The checker tests 16,564,348 support incidences and makes 14,888,476 load additions. The minimum integer surplus is 525. Replacing the rounded terms with unrounded half sums while retaining all weights leaves only one positive surplus in 5,202 cases. This control concerns these weights alone. [pcc:unverified]

## Replay

Run `bash replay.sh` with the [prior dependencies](../smoothness_k3_overlap_20261212/README.md) to start from traces. A fresh `EXPORT_DIR` retains the outputs including the full case table. Set `PRIOR_DIR` to an already regenerated overlap-study export to reuse the earlier checks. The script checks inherited hashes, including every signed repair digest, and compares the complete table to [its digest](EXPORTS.sha256). The compact certificates use the [previous encoding](../smoothness_k3_overlap_20261212/README.md).

For optional construction put the [pinned HiGHS library](../smoothness_k3_eight_min_20261212/README.md) first on `LD_LIBRARY_PATH`, then run `bash regenerate.sh "$EXPORT_DIR"`. The [generator](generate.rs) groups forced pairs by the retained classes outside each pair, splitting a group only when necessary. The reference run used 1,028 numerical solves. A second run reproduced all 153 certificates byte for byte in 77.4 seconds. Solver output guides discovery only. The independent integer checker rejects incomplete coverage. [pcc:unverified]

[Session log](../../docs/session-logs/2026-12-12.md). Lean and the research-kb MCP were unavailable.
