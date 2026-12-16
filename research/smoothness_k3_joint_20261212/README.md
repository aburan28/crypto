# A conditional packing bound for K3 fixture 4

[Report and chart](REPORT.pdf) · [TeX](REPORT.tex) · [Case table](records/cases.tsv) · [Verification](records/verify.txt) · [Replay](replay.sh)

The [earlier interval](../smoothness_k3_four_20261212/) was 25 to 34 classes. **Every feasible dictionary needs at least 27.** With the [earlier witness](../smoothness_k3_four_20261212/records/witness) the current interval is 27 to 34. The corresponding sum for separate dictionaries on resolved fixtures is 40 to 47, including [13 on fixture 8](../smoothness_k3_eight_min_20261212/) and zero on fixtures 5 and 7. Fixtures 1, 2, 3 and 6 stay open. [pcc:unverified]

## What is being minimized

We keep the 272 signed original factors, all 5,504 genuine triple classes through height 14 and no genuine pair additions. Each new height-16 class costs one and supplies both signs on every fibre. A word may use at most two letters including repetitions and must lift to the point's original minimum height. No general smoothness or runtime improvement follows. [pcc:unverified]

The [trace-based enumeration](../smoothness_k3_top_20261212/check.rs) retains all 2,728 minimizing labels of 2,137 residual negation orbits, or 4,274 signed targets on 39 finite fibres. None is fixed by negation. The [prior reader](../smoothness_k3_pairfree_20261212/) handles fixed points and infinity separately. The 49,350 nonimages are outside the problem. Parameters 748, 1299, 3645 and 7888 are singular. [pcc:unverified]

## Why repeated inequalities are valid

For each orbit, record the set of paid classes in each signed word. A strict superset is redundant for coverage because another actual word realizes the smaller support. There are 386,926 singleton supports and 356,240 two-class supports after reduction. Of 16,288 available classes, 128 occur in none of them. Rows 277 and 934 have the same 176 two-class choices and no singleton. Every dictionary therefore contains at least one of these pairs. [pcc:unverified]

Make a list for an ordinary row by retaining every singleton and one endpoint of each two-class support, then removing duplicates. Every feasible dictionary meets this list, regardless of which word is used. Another endpoint choice gives another necessary inequality, even for the same row. Adding the inequalities with positive integer weights is valid because a class is charged for **every** list containing it. Hitting the lists alone need not produce a word.

Fix a forced pair F. Let W be the total list weight, G the weight of lists intersecting F, counted once per list, and M the largest weight incident on one class across all lists. A dictionary D containing F satisfies

```
W - G <= sum of loads on D outside F <= (|D| - 2) M.
```

The [checker](verify.rs) splits the forced choices by parity of their zero-based index in support order. It verifies each selected endpoint against the original row, reconstructs every load and tests **W − G > 23 M** for [all 176 choices](records/branches.tsv). Even a dictionary containing several forced pairs is covered by the argument. [pcc:unverified]

| Group | Lists | Distinct rows | W | M | Least excess over 23 M |
|---|---:|---:|---:|---:|---:|
| [Even](records/proof-0) | 488 | 348 | 242653190 | 10000005 | 18937 |
| [Odd](records/proof-1) | 451 | 336 | 242969870 | 10000004 | 1060811 |

Each record gives the one-based row, weight and hexadecimal endpoint choices. Read bits low first in each digit, skipping singletons. Zero selects the first endpoint. The [verification log](records/verify.txt) counts 262,277 support checks and 261,570 load additions for the weighted lists. The two certificate files occupy 45,204 bytes together. [pcc:unverified]

## Two disjoint requirements

The [subsystem check](subsets.rs) uses the absolute value of the ninth coordinate of a class label. Call it the type. These are consequences of the original word family. The weighted bound above does not need them.

* For 24 rows all singleton supports have type one. Their universe A contains 2,190 classes including joint endpoints. A singleton class covers at most 10 of the rows and a specific two-class edge at most two. No edge uses a type-one class. With four slots and at most two of type one, the maximum is therefore 22. Three type-one slots give at most 20 by complete enumeration, leaving room for at most one other endpoint. Exactly 3,200 sets of four work, on 64 distinct classes. Each set contains 22835 or 28132. [pcc:unverified]
* For 12 rows the singleton types are exactly one and two. Their universe B contains 796 classes. The checker evaluates all 83,743,180 triples including their internal edges. The best covers 11 rows. Of the four-class sets, 38,416 cover all rows, on 124 distinct classes. Each successful set already works via singleton supports. [pcc:unverified]
* Free all 46 classes in the intersection. This promotes edges touching a free endpoint to singleton choices and gives credit for any fully free word. Even then three classes cover at most 11 of the 12 rows. Hence every dictionary needs four classes in A and four more in B outside A. The resulting eight-class requirement is local to these 36 rows and cannot simply be added to the weighted bound. [pcc:unverified]

The quadruple check orders the classes by incidence count including every joint opportunity. Once three larger classes have been chosen, every remaining uncovered row must contain the last class. If the largest remaining incidence count is too small, the entire branch can be skipped. Otherwise a fourth candidate must occur on every missing row before its actual words are tested. All six possible internal edges are then accounted for. [pcc:unverified]

## Excluding 26 classes

Let B denote the entire mixed universe. Every feasible dictionary spends either exactly four classes in B or at least five. In the first case each of the four must occur in the exhaustive list of successful quartets. This rules out 46 forced choices outright and excludes all inactive classes of B from the other exact-four branches. In the second case all classes remain eligible. [pcc:unverified]

The [new checker](disjunction.rs) crosses both alternatives with all forced pairs. Some branches make further binary decisions on individual classes. For each leaf, let P be the forced pair plus classes required present and omit the classes declared absent. Let k be four or five according to the case. Give the mixed-universe count a coefficient c, nonnegative for the inequality and possibly signed for the equality. For all other lists let W be their total weight and G the weight of lists meeting P. For each eligible undecided class add c to its load if it belongs to B. Let M be the maximum adjusted load, or any larger cap. Then

```
W - G + c (k - |P intersect B|) <= (|D| - |P|) M.
```

Each list left after removing those met by P must still be paid for, and the extra term is bounded by the contribution of the mixed classes outside P. The cap may include the original forced pair as a harmless overestimate. Every recorded left side strictly exceeds (26 − |P|) M. The [case table](records/cases.tsv) gives the forced pair, signed path, proof index, left side and surplus. A star marks an unsplit pair. A negative slot is absent and a positive slot is present. The checker rejects incomplete trees. [pcc:unverified]

The 120 [certificates](records/packed/) occupy 656,840 compressed bytes. The verifier reconstructs 55,434 inequalities, checks 15,737,541 supports, and makes 15,690,893 load additions. The [proof table](records/packing.tsv) reports each cap. The smallest integer surplus among 334 checked leaves is 9,047. All arithmetic is checked. Numerical solver status plays no role in the conclusion. [pcc:unverified]

Inside each compressed file a blank line separates certificates. Each header starts with a mode (2 for exactly four, 4 for at least five), the coefficient and optionally a zero-based pair index followed by a signed path. The remaining lines use the same endpoint encoding as before. [pcc:unverified]

## Replay

Run `bash replay.sh` in this directory with Rust, Bash, xz and the [prior replay dependencies](../smoothness_k3_four_20261212/README.md). By default this starts from traces and runs the inherited controls. A fresh `EXPORT_DIR` retains the outputs. For a shorter repeat, set `PRIOR_DIR` to the prior replay's export directory. The script checks the inherited digests and compares the integer output and full branch table byte for byte.

For optional discovery use the [pinned native HiGHS build](../smoothness_k3_eight_min_20261212/README.md), with the library directory first on `LD_LIBRARY_PATH`. Run `bash regenerate.sh "$EXPORT_DIR"` after replay. It reads the prior projection and the checked set of active mixed classes. It compares the regenerated certificates against the decompressed proof. [pcc:unverified]

The [generator](generate27.rs) uses a continuous covering problem for each group of forced choices, with a convex combination of the choices and one additional count constraint on B. It adds endpoint lists by choosing the less expensive endpoint under current class and forced-pair weights, using the inherited list for ties. The initial groups split by pair-index parity. Groups that do not yield a usable dual are split by alternating index. A separate binary search on class presence handles the remaining six individual pairs. The second generation matched all 120 certificates and all 20 compressed bundles byte for byte. The intermediate result of 26 can be regenerated separately with [generate.rs](generate.rs) from the earlier study's `projection.tsv` and `top/` directory. [pcc:unverified]

The [session journal](../../docs/session-logs/2026-12-12.md) records search attempts and failed controls. Neither Lean nor research-kb MCP was available here.
