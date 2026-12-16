# Two compulsory sets in the K3 mixed rows

[Report and chart](REPORT.pdf) · [Class membership](records/membership.tsv) · [Construction](configurations.rs) · [Independent audit](audit.rs) · [Replay](replay.sh)

**At four mixed classes a dictionary must hit each of two disjoint sets of 12 classes. At five it must hit at least one of them.** These are necessary conditions on the full fixture. For larger counts the inequalities below remain valid, but they no longer imply a hit in either set. [pcc:unverified]

The new inequalities cut off fractional assignments that pass every projected single row and rounded triple on a 52-row subsystem. Integral controls also cover that subsystem at every count tested. In particular, the subsystem cannot by itself exclude the ten-nonzero case. No new global size bound follows. [pcc:unverified]

## Which sets?

| Half | Required set of paid class IDs |
|---|---|
| First | 19104, 23163, 23207, 23307, 23333, 23379, 26088, 26752, 28444, 28486, 29609, 29653 |
| Second | 16191, 16195, 16263, 17869, 17925, 18811, 19765, 22080, 22152, 22243, 22299, 26515 |

The [earlier four-class factorization](../smoothness_k3_counts_20261212/families.rs) groups twelve rows by their singleton masks. Here we check both ends of every joint support as well. The first six rows in increasing index order and the last six have disjoint sets of 398 classes each. The [membership ledger](records/membership.tsv) uses one bit per row in a half, low bit first, for singleton coverage. Neither half admits a one-class cover. [pcc:unverified]

In one half let m count selected classes, a count selected endpoints of successful two-class covers, and c count selected members of any vertex cover of the graph of successful pairs. Then [pcc:unverified]

```
m >= 2          m + c >= 3          m + a >= 4
```

At m = 2 a successful pair contributes both endpoints to a and at least one to c. At m = 3 the [enumeration](records/verify.txt) shows that at least one endpoint class is necessary. At m ≥ 4 all three inequalities are immediate. The conditions hold independently in each half, so the thresholds for hits in the two displayed sets follow by adding the two inequalities involving c. [pcc:unverified]

Each half gives 196 successful pairs on 62 endpoints. Each such pair covers by singletons. Endpoints with the same singleton mask are nonadjacent and have the same neighbours. A minimal vertex cover must take either all or none of a mask class, since an omitted twin forces all neighbours into the cover. Enumerating the complements of maximal independent sets on 17 masks therefore gives every minimal vertex cover. Their sizes are 12, 16, 19, 21, 25, 28, 28, 29 and 40. This is why the sets displayed above are minimum vertex covers. [pcc:unverified]

| Active endpoints in a successful triple | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| Triples per half | 0 | 3,052 | 78,131 | 11,634 |

The constructor examines all 10,428,396 triples in each half. Of the 92,817 successful triples, 406 require at least one joint support. [pcc:unverified]

## What the earlier projection tests miss

Use all rows without a zero-coordinate singleton. These are the two forced rows 277 and 934, the twelve mixed rows and the families of 24 and 14 rows whose singleton coordinates have absolute value one and two respectively. The two forced rows offer the same 176 disjoint choices F. Selecting exactly four mixed classes rules out 46 choices immediately. [pcc:unverified]

Each assignment has total mass 28 and an integral F. Let Z be its mass on classes whose ninth coordinate vanishes. For each Z from 18 through 21 use the following tests. The five-class examples lie on the boundary of the larger mixed branch. We make no assertion about separation at every larger count. [pcc:unverified]

| Inequality on one half | Left side | Demand | Cases at four mixed | Cases at five mixed |
|---|---:|---:|---:|---:|
| Minimum vertex cover | 13/5 | 3 | 130 | 176 |
| Size-16 vertex cover | 5/2 | 3 | 130 | 176 |
| Active endpoints | 11/3 | 4 | — | 128 |

For the first two tests the fractional half avoids F. The last test uses only F disjoint from the mixed sets. All values in the ledgers are integer thirtieths. The constructor records the fractional weights and an integral control with the same totals and F. Each control meets all 52 rows by actual supports. The separate reader checks every expected index and all 2,960 controls. [pcc:unverified]

An earlier projected list includes every singleton and at least one endpoint of each joint support. In a triple of lists, a block meeting h lists has coefficient ceil(h/2). F is one block for incidence. On a row with an integral hit every projection must charge at least one integral block. Replace those hits by one common unit token, retaining only fractional singletons on other rows. Combining integral blocks can only lower the rounded charge by subadditivity. Dropping additional projected endpoints also cannot increase the charge. For each triple the reduced cost is the mass of the union plus the mass of the three-way intersection. The [audit](records/audit.txt) checks all 24,804 triples with repetition per assignment, 73,419,840 in total. Each costs at least two, and every individual row costs at least one. This argument covers every endpoint choice in the subsystem. [pcc:unverified]

## Scope and costs

The [full trace model](../smoothness_k3_top_20261212/check.rs) keeps 272 signed factors, 5,504 free genuine triple classes through height 14 and no genuine pair additions. Pay once per height-16 class up to sign across all fibres. Use up to two letters with repetition at the original minimum lift height, retaining every sign and tie. The 2,728 labels for 2,137 residual orbits of 4,274 targets give 386,926 singleton and 356,240 joint supports. Fixed points, infinity, singular fibres and nonimages stay separate. [pcc:unverified]

The [size-28 count window](../smoothness_k3_folded_20261212/) stays 18–21. Fixture 4 remains **28–34**. With [13 on fixture 8](../smoothness_k3_eight_min_20261212/) and zero on fixtures 5 and 7 the resolved sum with separate dictionaries stays **41–47**. Fixtures 1, 2, 3 and 6 are unresolved. No general smoothness or speed claim. [pcc:unverified]

Run `bash replay.sh` here with Bash, stable Rust, xz and coreutils. Set `EXPORT_DIR` to an empty directory to keep the outputs. To reuse the [parent replay](../smoothness_k3_folded_20261212/replay.sh), set `PRIOR_DIR` to its intact export. On the shared worker the overflow-checked constructor took 0.668 seconds and the independent audit 0.406 seconds. The four compressed assignment ledgers take 29,344 bytes. Clean incremental replay took 3.501 seconds with compilation, comparison and rejection of a missing assignment and an altered charge. Upstream costs are additional. [pcc:unverified]
