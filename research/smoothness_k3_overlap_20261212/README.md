# Rounding projected cover inequalities on K3 fixture 4

[Report and chart](REPORT.pdf) · [Source](REPORT.tex) · [Integer checker](verify.rs) · [Branch table](records/cases.tsv) · [Signed checks](records/signed.txt)

**The minimum is between 28 and 34 paid classes.** The previous [mixed-count bound](../smoothness_k3_joint_20261212/) was 27. The sum for separate dictionaries on the resolved fixtures is now 41 to 47, including [13 on fixture 8](../smoothness_k3_eight_min_20261212/) and zero on fixtures 5 and 7. Fixtures 1, 2, 3 and 6 remain open. For each of six fixed subsets of 25 classes from the upper-bound search, the exact minimum subject to retaining that subset is 34. [pcc:unverified]

## The finite question

The original 272 signed factors and all 5,504 genuine triples through height 14 remain free. No genuine pair additions are allowed. Choose a single dictionary of height-16 triple classes, each counted once up to sign across every fibre. Each word uses at most two letters, including repeated letters, at the target's original minimum lift height. This is a finite dictionary optimization. No general smoothness or speed claim follows. [pcc:unverified]

The [trace-based enumeration](../smoothness_k3_top_20261212/check.rs) retains all 2,728 minimizing labels, including ties for 2,137 residual negation orbits, or 4,274 signed targets on 39 finite fibres. None is fixed by negation. The [inherited reader](../smoothness_k3_pairfree_20261212/) treats fixed points and infinity separately. The 49,350 nonimages are outside the domain. Fibre parameters 748, 1299, 3645 and 7888 are singular. [pcc:unverified]

A support is the set of paid classes required by an actual word. If one support strictly contains another on the same row, the smaller one suffices for coverage. The retained family contains 386,926 singleton and 356,240 joint supports. Of 16,288 paid classes, 128 occur in none. Rows 277 and 934 require the same 176 joint choices. Every feasible dictionary has at least one such pair F. The argument conditions on each pair in turn and permits others to be present. [pcc:unverified]

## Why rounding helps

A projected list takes every singleton and one endpoint of every joint support in a row and removes duplicates. Any word for the row forces the dictionary to meet the list. This holds simultaneously for every projection, including multiple projections on a single row. The converse need not hold.

Count F as one block for incidences, costing two classes. All remaining classes are individual blocks. In a term with three projected lists let h(b) count the lists hit by block b, counting each list once even if both members of F hit it. If z(b) records block selection then [pcc:unverified]

```
sum h(b) z(b) >= 3
sum ceil(h(b)/2) z(b) >= 2
```

Indeed, the second sum is an integer at least half the first. A block meeting all three lists gets coefficient two, which is necessary when a single class meets all three. For a one-list term the same rounding rule returns the usual covering inequality. [pcc:unverified]

The [mixed subsystem](../smoothness_k3_joint_20261212/subsets.rs) consists of the 12 rows where singleton labels have both absolute ninth coordinates one and two, and none zero. Let B be the union of all 796 classes on these rows, including joint endpoints. Repeated exhaustive checking gives a maximum of 11 rows covered by any three classes and exactly 38,416 successful quartets on 124 active classes. Thus either the dictionary contains exactly four classes in B, all active, or it contains at least five. This removes 46 forced pairs from the equality case. [pcc:unverified]

For each branch, give every list or rounded triple a positive integer weight. Add the B-count with coefficient c, signed for equality and nonnegative for the lower inequality. Let R be the weighted right side less the charges of F and of the s other classes fixed present. M is the maximum adjusted load on an eligible unassigned class. The cap can harmlessly include the individual endpoints of F. An absent class contributes nothing. Every dictionary of size at most 27 on the branch would satisfy [pcc:unverified]

```
R <= (25 - s) M.
```

The [checker](disjunction.rs) verifies strict failure on every selected leaf. It searches for a complete tree of opposite presence and absence decisions for each pair, rejecting partial trees. A positive path entry means present, a negative entry absent, and a star denotes a leaf without further decisions. [pcc:unverified]

| Mixed count | Eligible pairs | Checked leaves | Positive without rounding |
|---|---:|---:|---:|
| Exactly four | 130 | 196 | 0 |
| At least five | 176 | 212 | 0 |

The [control](records/cases.tsv) retains each multiplier and replaces each rounded triple by half the sum of its original inequalities. It recomputes the right side and the largest load in doubled integer units. The last column is twice this control surplus. Every selected leaf lost its strict surplus in this control. The comparison concerns the selected weights only. [pcc:unverified]

## Which near-covers can be repaired?

Each line in [cores](records/cores) contains a fixed subset of 25 classes followed by eight trial additions from coordinated exchanges. The fixed subset includes pair index 15 and avoids B. These are selected examples. The search that suggested them is unnecessary for the following exhaustive exclusions. [pcc:unverified]

* [Completion check](completion.rs) verifies exactly two missed rows per trial, adds the first class completing both, and checks that deleting any class uncovers at least one row. Five examples add class 15530 for rows 1578 and 2135. One adds 16141 for rows 620 and 1262. [pcc:unverified]
* [Signed replay](signed.sh) runs the unchanged [polynomial evaluator](../smoothness_k3_four_20261212/upper.rs) on every completed dictionary. Each run inspects 765,428 words, checks both orientations on 4,274 targets and verifies all 34 deletion witnesses. The [digests](records/signed.sha256) cover the dictionaries, selected words, impact tables and logs. [pcc:unverified]
* [Conditional exclusion](records/repair-cases.tsv) holds the 23 other fixed classes alongside F and allows every possible choice of eight additional classes. Both mixed cases satisfy R greater than 8 M. The 12 certificates use single lists, checking 453,347 support incidences with minimum surplus 2,187,476. Any dictionary of size 33 or less must omit at least one member of each fixed subset. [pcc:unverified]

## Evidence and replay

The [generator](generate.rs) used [3,030 numerical solves](records/construction.tsv) for the global bound. It prices omitted classes, refreshes projections using current slot weights, and searches nearby inequalities for rounded triples. The cost of a rounded triple equals its union mass plus its triple-intersection mass. Each forced pair contributes as one block. Splitting the initial parity groups by alternating index and then fixing individual classes yields candidate weights. Only the checked integer inequalities establish the bound. [pcc:unverified]

The [global certificates](records/packed/) occupy 1,872,716 compressed bytes. The [replay](records/verify.txt) checks 292 records, 143,096 weighted terms including 61,860 rounded triples, 70,464,981 support incidences and 61,729,495 load additions. The least strict surplus is 1,698 over 408 leaves, with depth at most eight. The reference runs used four simultaneous processes, each with one solver thread. The longest took 863,748 ms. The standalone integer check of both proof families took 10.9 seconds on this run, excluding compilation, decompression and signed replay. These timings describe the run only. The [catalog](records/packing.tsv) gives per-record costs. [pcc:unverified]

Each compressed file holds complete certificates separated by a blank line. Headers give mode (2 for equality or 4 for at least five), c and signed path entries. A term line gives a weight then one or three fields of the form `row:bits`. Rows are one-based. Read hexadecimal digits low bit first, skipping singleton supports. Zero takes the first endpoint, one the second. The forced index in each case table is zero-based in support order. [pcc:unverified]

From this directory run `bash replay.sh` with Bash, Rust, xz and the [prior replay dependencies](../smoothness_k3_joint_20261212/README.md). It starts from the original traces by default. A fresh `EXPORT_DIR` retains the outputs. For a repeat using an already regenerated prior export, set `PRIOR_DIR` to the joint study's output. The script checks inherited digests, repeats the exact mixed enumeration and compares the full integer and signed outputs.

Optional construction uses the [pinned native HiGHS library](../smoothness_k3_eight_min_20261212/README.md) first on `LD_LIBRARY_PATH`. After replay, run `bash regenerate.sh "$EXPORT_DIR"` to compare the generated records byte for byte. The search can change across solver builds. The verifier uses no solver.

See the [session journal](../../docs/session-logs/2026-12-12.md) for search attempts and controls. Lean and the research-kb MCP were unavailable.
