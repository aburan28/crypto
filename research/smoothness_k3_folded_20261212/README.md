# Four possible counts for a size-28 K3 dictionary

[Report and chart](REPORT.pdf) · [New branch ledger](records/11-cases.tsv) · [Integer transcript](records/verify.txt) · [Replay](replay.sh)

**If 28 classes suffice on fixture 4, then 18, 19, 20 or 21 of them have ninth coordinate zero.** The [previous result](../smoothness_k3_frontier_20261212/) still allowed 17 when at least five classes belong to the mixed subsystem. The new exclusion applies to that entire case. None of the four remaining counts is known to occur at size 28. [pcc:unverified]

The unrestricted minimum stays **28–34**. With [13 on fixture 8](../smoothness_k3_eight_min_20261212/) and zero on 5 and 7, the sum for resolved fixtures with separate dictionaries stays 41–47. Fixtures 1, 2, 3 and 6 are unresolved. The [exchange exclusions](../smoothness_k3_tripleswap_20261212/) concern proximity to specified size-34 witnesses. There is no general smoothness or speed claim. [pcc:unverified]

## Finite problem

Use all 272 signed factors and all 5,504 genuine triple classes through height 14, with no genuine pair additions. Pay once per height-16 triple class up to sign across all fibres. Keep the original minimum lift heights and words of at most two letters with repetition. The [trace-based reader](../smoothness_k3_top_20261212/check.rs) retains both signs and all 2,728 minimizing labels for 2,137 residual orbits of 4,274 targets. It supplies 386,926 singleton and 356,240 joint supports. Fixed points, infinity, singular fibres and nonimages remain separate. [pcc:unverified]

Rows 277 and 934 require the same 176 disjoint pairs. Condition on one chosen pair F, allowing others. The [twelve mixed rows](../smoothness_k3_joint_20261212/subsets.rs) need at least four of their 796 classes. Exactly four means all four lie among the 124 active classes in the 38,416 possible quartets. This rules out 46 pairs F in that case. The new reader retains the earlier eleven proofs for the other 130 pairs at equality. The larger mixed case checks all 176. [pcc:unverified]

## Two count exclusions

Write Z for the number of classes with zero ninth coordinate. A cover of size 28 with Z at most 17 has at least 11 nonzeros. That is the new conditional contradiction. The upper cutoff uses the unchanged [22-zero certificates](../smoothness_k3_frontier_20261212/records/22-cases.tsv). [pcc:unverified]

Take all singleton options and at least one endpoint of every joint option on a row. Every cover must meet the resulting list. For three such lists, count F as one block for incidence. A block hitting h lists receives charge ceil(h/2). Total charge is an integer at least 3/2, hence at least two. For a single list the demand is one. Sum the demands with positive integer weights. Include the mixed and nonzero count inequalities with nonnegative weights, allowing either sign for the mixed equality. F contributes its two classes separately for counts. [pcc:unverified]

On a branch subtract the charges of F and present classes from demand, leaving R. If b slots remain and M is the largest eligible remaining charge, R greater than bM excludes that branch. Every split must have complete continuations with the selected class both absent and present. The [original reader](../smoothness_k3_partition_20261212/disjunction.rs) checks these decisions and all charges from scratch. Proof IDs and F indices start at zero. In the tightest rows, F indices 4 and 94 use proof 66 with R = 260,000,758 and bM = 260,000,312. [pcc:unverified]

## Reflection during discovery

For a label v with ninth coordinate n, subtract n times `(2,−1,−1,−1,−1,−1,−1,2,0)` and normalize up to sign. The [permutation checker](../smoothness_k3_frontier_20261212/reflection.rs) verifies all row multiplicities, both ends of every support and the forced pairs. It fixes 8,640 zero classes and groups F into 136 orbits. [pcc:unverified]

The [numerical search](reflected.patch) adds a projected inequality and its reflection. Both members of a class orbit then carry the same summed coefficient. Their variables can be replaced by their sum. Fixed classes have twice the original coefficient. Demands double, and count charges are adjusted in the same units. All branch decisions in this search are on fixed classes. The search never requires the dictionary to contain both members of a reflected pair. [pcc:unverified]

Store one term from each pair. The [expander](fold.rs) follows its chosen endpoint through the permutation, reversing the bit where endpoint order changes. Both endpoints can be present in the original list, so a different valid encoding can result from choosing the first available endpoint again. The [selector](../smoothness_k3_frontier_20261212/select.rs) runs **after expansion**. The [integer verifier](../smoothness_k3_counts_20261212/verify.rs) reads ordinary terms for both members, with no folded variables. [pcc:unverified]

## Verification and costs

| Excluded count | Proofs | Terms | Rounded triples | Support checks | Load additions | Leaves | Least surplus |
|---|---:|---:|---:|---:|---:|---:|---:|
| ≥11 nonzeros | 127 | 148,055 | 58,499 | 75,447,629 | 66,450,155 | 382 | 446 |
| ≥22 zeros | 658 | 359,009 | 120,095 | 151,498,918 | 133,961,675 | 756 | 378 |

Among the 176 choices in the larger mixed case, 136 close without a split and 40 require both sides of one or more decisions. The deepest path uses five decisions. Removing rounding at the same weights leaves zero positive surpluses in either test. This control says nothing about optimal unrounded weights. [pcc:unverified]

From this directory run `bash replay.sh`. Set `EXPORT_DIR` to an empty directory to retain results. For incremental replay set `PRIOR_DIR` to an intact, regenerated export of [the frontier study](../smoothness_k3_frontier_20261212/replay.sh). The script checks export hashes, runs 14 tests, compares both ledgers and rejects a missing split leaf. Clean incremental replay took 50.4 seconds on the shared worker, including compilation and the negative test. The preceding frontier replay from its checked parent took 144.7 seconds. Upstream costs are additional. [pcc:unverified]

Optional discovery uses `bash regenerate.sh "$frontier" "$folded"` with the [pinned HiGHS library](../smoothness_k3_eight_min_20261212/README.md) first on `LD_LIBRARY_PATH`. Three runs used 483, 338 and 609 solves over 1,877.6, 1,336.5 and 2,413.1 seconds respectively, with concurrent work. Of 118 new records, 116 survived selection alongside the eleven reused records. The new records occupy 2,090,656 bytes with xz compression. Each file contains one complete proof in compact form. Numerical solver status carries no weight in replay. [pcc:unverified]
