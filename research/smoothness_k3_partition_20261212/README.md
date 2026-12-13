# Which height-16 dictionaries are still possible on fixture 4?

[Report and charts](REPORT.pdf) · [TeX](REPORT.tex) · [Replay](replay.sh) · [Integer results](records/verify.txt)

**If 28 paid classes suffice, between 17 and 22 must have zero ninth coordinate.** The other 6 to 11 have nonzero ninth coordinate. There are four new [signed completions](records/signed.txt) of size 34. Any dictionary containing [these 13 classes](records/retained) has minimum size 34. The unrestricted interval stays **28–34**. [pcc:unverified]

For separate dictionaries the sum on resolved fixtures remains 41–47, including [13 on fixture 8](../smoothness_k3_eight_min_20261212/) and zero on 5 and 7. Fixtures 1, 2, 3 and 6 remain unresolved. This finite calculation makes no general smoothness or speed claim. [pcc:unverified]

## Model

Keep all 272 signed factors and all 5,504 genuine triple classes through height 14 free. No genuine pair additions. Each height-16 triple class costs one up to sign in a single dictionary across all fibres. Keep the original minimum lift heights, both signs, all minimizing ties and at most two letters with repetition. The [trace reconstruction](../smoothness_k3_top_20261212/check.rs) gives 2,728 labels for 2,137 residual negation orbits of 4,274 targets. Fixed points, infinity and nonimages stay separate. The [reader](verify.rs) checks all 386,926 singleton and 356,240 joint supports. The ninth coordinate is taken from the pool label, so its vanishing is sign invariant. Of 16,288 paid classes, 8,640 have zero there. [pcc:unverified]

## Two count exclusions and a conditional optimum

Each dictionary contains a pair from orbit 277. Orbit 934 has the same 176 choices. Choose one such pair F as a block. The [mixed subsystem](../smoothness_k3_joint_20261212/subsets.rs) needs at least four of its 796 classes. Equality restricts those classes to 124 active ones and rules out 46 choices for F. The other case permits all 176. Each row below has its own complete table of 352 cases, including the 46 impossible ones. [pcc:unverified]

| Hypothesis excluded | Certificates | Terms | Rounded triples | Support checks | Load additions | Minimum surplus |
|---|---:|---:|---:|---:|---:|---:|
| [At least 12 nonzeros at budget 28](records/12-packing.tsv) | 4 | 4,145 | 1,407 | 2,068,275 | 1,851,608 | 63,041 |
| [At least 23 zeros at budget 28](records/23-packing.tsv) | 42 | 24,439 | 6,270 | 8,962,625 | 8,068,040 | 1,080 |
| [Keep the specified 13 at budget 33](records/0-packing.tsv) | 22 | 7,167 | 3,189 | 3,116,787 | 2,816,829 | 9,698 |

The [prior lower bound](../smoothness_k3_overlap_20261212/) already excludes size below 28. For each of the two count tests, add a nonnegative weighted count inequality to the prior projected covers and mixed-count inequality. A projected list contains every singleton and at least one endpoint of every joint support. Its selected load is at least one. Summing three such lists and rounding each block coefficient up after division by two gives a valid demand of two. A block meeting a list twice contributes only once to that list. Count constraints charge each applicable endpoint separately. [pcc:unverified]

For the second test the generator limits nonzeros to five and prices an artificial slack variable for numerical stability. At total size 28, subtracting a weight times the nonzero count is equivalent to adding that weight times the zero count and subtracting 28 times the weight. The [integer checker](disjunction.rs) uses the zero count directly. For the last test it removes the endpoints of F from the mandatory list before charging the remaining fixed classes. [pcc:unverified]

After deducting mandatory loads, remaining demand must exceed the remaining budget times the greatest eligible individual load. The surplus is this difference in each certificate's integer units. The reader rejects incomplete branches. Replacing rounded triples by their unrounded half sums at unchanged weights leaves **zero positive surpluses in 918 eligible leaves**. This compares these particular weights only. [pcc:unverified]

## Four dictionaries outside the previous family

The [exchange search](exchange.rs) uses a frozen [bank](records/moves) of 340 individual classes, 96 compulsory pairs and two lists of 65 four-class choices from earlier searches. This is a restricted search for examples. It scores single changes and coordinated changes of two choices using singleton coverage, then checks promising candidates on complete supports. Seed 15398 and mode 10 took 1,300,000 iterations over 232 starts. Step 11,328 found the [candidate](records/candidate) missing orbits 326, 1560 and 2005. Bank selection was heuristic and its prior training cost is unpriced. [pcc:unverified]

The [repair checker](repairs.rs) intersects all single-addition options on those three rows. Exactly four additions work. Each new dictionary keeps nine of [the earlier 17 classes](../smoothness_k3_nested_20261212/records/shared). The retained set tested above is a specific subset of this candidate. It need not be the smallest such set. Each completion supplies the matching upper bound. The [signed polynomial reader](../smoothness_k3_four_20261212/upper.rs) inspects 765,428 words per dictionary. All 136 single deletions lose coverage. [pcc:unverified]

## Can a sequence of swaps lead to a deletion?

**No, starting from any of these four completions.** Join two feasible 34-class dictionaries if they differ by removing one class and inserting one other class. The [complete component](records/component.txt) of the first completion contains all four, with 1,002,144 vertices and 33,886,608 undirected edges. All 34,072,896 single deletions fail. Of these vertices, 900,240 omit at least one of the specified 13 classes. The component calculation thus excludes paths that the fixed-set result alone leaves open. Other components and larger changes remain possible. [pcc:unverified]

The [enumerator](component.rs) stores sorted full dictionaries and uses exact equality. For each target row intersect the sets of paid classes in all currently realized minimal supports. An empty intersection means no deletion loses that row. For each class to be removed, collect the rows whose intersection contains it. The program would stop on a class with no such rows. To repair the first lost row with one new class, only its singleton options and partners of **surviving** classes can work. Intersect these options with the choices for every other lost row. All remaining rows stay covered. This generates every legal neighbor, with no restriction to the move bank. [pcc:unverified]

The breadth-first traversal starts at the first signed completion and runs until every discovered dictionary has been processed. Its largest distance from that start is 12 swaps. Degrees range from 12 to 213. The component shares 15 classes, including both ends of its compulsory pair. A 33-class cover must introduce at least two new classes relative to every vertex. Otherwise it would be a direct deletion or a deletion from a one-swap neighbor. The separate signed reader is used on the four seed witnesses. Traversal uses the full support table, with no polynomial replay per vertex. [pcc:unverified]

## Reproduction

Run `EXPORT_DIR=/absolute/new/path bash replay.sh` in this directory with the [prior dependencies](../smoothness_k3_nested_20261212/README.md). Omit `EXPORT_DIR` for temporary outputs. To reuse an earlier export, point `PRIOR_DIR` to a regenerated **nested** study. The run checks the inherited hashes, reconstructs each case table, checks the [export digests](EXPORTS.sha256) repeats the signed replay and checks the entire component. Use `bash component.sh "$EXPORT_DIR"` to repeat the traversal alone.

Optional discovery uses the [pinned HiGHS library](../smoothness_k3_eight_min_20261212/README.md) first on `LD_LIBRARY_PATH`. Run `bash regenerate.sh "$EXPORT_DIR"`. The generator used 67, 448 and 175 numerical solves in table order. All six generator runs reproduced the 68 certificates byte for byte. The longest job took 565.9 seconds on this run. Solver status is never an input to verification. Each [compressed group](records/packed/) contains complete certificates from one hypothesis and mixed case. The count header extends the [prior encoding](../smoothness_k3_overlap_20261212/README.md) with the threshold and multiplier before any path. The retained-set records use the original header. [pcc:unverified]

To repeat the candidate search, run the following with a retained export.

```bash
rustc --edition=2021 -O -C overflow-checks=yes exchange.rs -o "$EXPORT_DIR/exchange"
mkdir "$EXPORT_DIR/search"
cp records/moves "$EXPORT_DIR/search/"
(cd "$EXPORT_DIR/search" && ln -s ../top top && ../exchange)
cmp records/candidate "$EXPORT_DIR/search/candidate"
```

[Session log](../../docs/session-logs/2026-12-12.md). Lean and the research-kb MCP were unavailable.
