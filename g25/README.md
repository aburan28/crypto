# G25 · Public shifts of unknown compressed anchors

**A prescribed compressed-word construction gives one projected dimension below the previous r^(2/m) list scale.** Fix m≥3, let r be the prime group order, b=ceil(log₂ r), and D a digit radix. With high probability the construction gives full column rank and exactly one independent useful projection on two signed tags or three all-positive tags. This holds before and after merging coincident points. These are local mathematical arguments pending independent review.

**The output cost remains above the square-root target.** A certificate can be far shorter than the available row stream. This work does not prove that the short certificate can be found with comparable work. It establishes a list-size result, with no new end-to-end time claim.

[Parent and falsifiers](TESTS.md) · [Exact statement](THEOREM.md) · [Shift equations and lifting](LIFT.md) · [Graph and variance proof](FLOW.md) · [Counts and interval obstruction](COUNTS.md) · [Cold costs](COSTS.md) · [Replay](replay.sh)

## What changed

[G24](../g24/README.md) put the full group index in each word. Here an anchor is a point accepted by an affine permutation test on an ordinary compressed coordinate. Its group index remains unknown. Each retained anchor A has words A+sG with shifts

    s=aD^k+e,       0≤k<m,       |a|≤D,       |e|≤1.

The integer choices cost Θ_m(D) words per anchor after removing duplicates. Different digits placed in different positions give at least 2D^m−1 possible sums. Shifted rows on the same anchors force the label to be affine in s. The e terms allow a one-unit exchange between slots, so all local slopes agree along a connected graph of rows. The signed sum of the chosen residuals is zero on that graph. Consequently the slope cancels even though opposite ends of an edge can use different shifts of their shared anchor.

The sampler uses polynomially many independent affine tests on the whole code domain. A row uses distinct pool addresses. This is a change to the low-bit partition used in [G23](../g23/README.md). Every extra pool is included in the total. The precise bounds at fixed m are

    anchor occurrences U = Θ_m(b⁹ r^(2/m)/D²),
    total words L        = Θ_m(b⁹ r^(2/m)/D),
    witness rows x       = Θ_m(b^(9m) r/D^m),
    sufficient support   = O_m(U log(2D)).

| Radix choice, for sufficiently large r | Sufficient total list size | Boolean bit edges |
|---|---|---|
| D=2^floor(b^(9/10)) | o(r^(2/m)) | O_m(mb) |
| D=floor(r^((m−2)/(2m(m−1)))) | Θ_m(b⁹ r^(1/m+1/(2(m−1)))) | O_m(b^(20/19)) |

The first improvement is smaller than any fixed power saving. For example the second choice at m=5 lowers the sufficient power from 2/5 to 13/40. Its total list size still exceeds the G22 uniform scale with exponent 1/4. The available short-address verifier and the longer-address tradeoff are [priced explicitly](COSTS.md). Neither grants an inverse lookup of a group index.

## Audit of the strongest inference

* **Agreement inside a graph.** A separated unshifted row through an anchor allows every zero-sum shift comparison. Three slots suffice for additivity. For a residual row, the ±1 perturbations allow comparison at every digit endpoint used in the proof. The signed cancellation uses one slope per connected filling. It needs no blanket assumption of a common slope across unrelated rows.
* **Address independence.** Each internal edge has its own affine pool and both endpoints use the same anchor occurrence. Two compared fillings use at most two inputs at any internal address, including when the same physical point appears at different addresses. Boundary points are selected only in other pools. The argument conditions on those pools alone. It never conditions on the global coverage event during the variance calculation.
* **The overlap gain.** On deleting j fixed edges, each of c remaining components fixes one signed sum of residuals modulo r. At most one residual value can complete that component after the others are chosen. The total integer balance costs one global equation. This replaces the old r^(c−1) penalty by at most V(r/(2D^m−1))^(c−1). The proof uses the [cut estimates](../g23/CUTS.md) including the small cuts near the boundary. At a two-edge exception the sum is fixed but the difference is uniform in odd characteristic.
* **After adaptive choices.** A block tests an ambient equation by a point-only linear identity, valid for every labeling on the sampled list. The approximate functional equation yields exact evaluations. The extra slices and two available blocks per point enforce the label of every word outside its own block. This controls invisible directions and permits merging any physical duplicates.
* **Rank versus cost.** An anchor incidence alone discards shift slopes. The two-column system is exact only once the reference comparisons have been established. Lifting adds actual rows of zero net tag image. The support upper bound permits selection after inspecting the stream. Looking at every witness still costs order x even after physical deduplication. At the largest allowed D, the exponent of x is m/(2(m−1))>1/2.
* **Scope.** The argument concerns these two weight families and fixed m. It gives no bound for arbitrary increasing weights, growing m, or the unshifted single low-bit partition at the new density. The [original APS question](../G1.md) uses known labels. The present model still has to eliminate genuinely unknown anchor labels.

The graph construction draws on [the previous signed proof](../g23/GRAPH.md). The [Freiman extension literature](https://arxiv.org/abs/1603.01734) concerns a different random-set model. The local comparisons on this explicit shift set and the probability estimates are derived here. The external [arithmetic encoding](https://opencryptology.org/2026/3187.pdf) and [tensor contraction theorem](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L21-L43) enter only the cost comparison. No independent validation of their running times is claimed.

## Reproducible checks

Run `exp compute -- bash g25/replay.sh` at the repository root with Python and NumPy. The five checks regenerate the evidence and compare it byte for byte. They concern public groups and formal incidence. Finite counts test individual steps of the proof.

* [Rank and identification](algebra25.py) · [results](algebra25.txt). Direct tuple enumeration and independent scalar elimination on 5,880 order-seven tables check four matrices. The anchor-only projection dimension exceeded the anchor-and-slope dimension in 5,080 cases. The latter exceeded the unmerged word result in 1,516 cases without a reference guarantee. Identifying coincident points increased the projection in 108. The explicit equality equations agree with physical merging in every case. Two separated positive-reference examples over order 101 have the expected three degrees of freedom on the zero-shift sum slice.
* [Counts](counts25.py) · [results](counts25.txt). The first two moments of anchor controls and shifted witnesses agree between the full 74,088 affine seed arrays and the paired-tuple calculation. A three-term progression has acceptance relative to independent trials of 49/81 at order seven and 289/216 at order seventeen. All 27,000 direction triples at order 31 check the lost-sum bound. Radix and common-interval sumsets are enumerated in five further layouts.
* [Flows](flow25.py) · [results](flow25.txt). A four-cycle with adjustable demands has 19 balanced residual vectors and 133 flows. All edge restrictions meet the component bound. Exact integration over 3,111,696 affine seed arrays matches the pair moment. The separate small signed graph checks all 32,767 nonempty deletion sets and its 19,611,175 balanced residual choices by convolution. Bit-size proxies show the finite overhead, without asserting a usable threshold at those parameters.
* [Lifting](lift25.py) · [results](lift25.txt). Six layouts check every shift's integer residual identity and every balanced digit sum in range. On separated order-101 triples, three reduced rows lift to 17 actual rows in the signed case and 10 in the positive case. Exact column cancellation and the same nonzero tag projection are verified. The public point routine checks 30,221 shifted sums and rejects all 987 single-bit changes of the selected shift code.
* [Public panel](panel25.py) · [shared rank routine](incidence25.py) · [all builds](panel25.txt). The 144 measurement cells include every miss. Each admitted sum is checked by actual curve additions. No private input is used.

## Held-out public measurements

The ecdb metadata read returned HTTP 503. The [predeclared rule](TESTS.md) yielded (p,a,c,r)=(631,9,5,643) and (857,9,12,853). The [local fixture](../cycle2/network.py) verifies primality, nonsingularity, full point sets and generator cycles. Their traces are −11 and 5. The compressed affine hash primes are 1277 and 1721, with cutoffs 2 and 3. Use four pools, m=3 and twelve builds with seeds 2500000+p. Within a build all layouts share anchors and tags. Each anchor has 33 shifts, either a common centered interval, radix D=3, or an interval with a separately oriented step per pool. The toy control samples distinct nonzero multipliers without replacement. The orientation expectation in [the counts proof](COUNTS.md) is for independent directions.

Each entry gives **successful merged builds / anchor controls / raw word rows**, with the last two quantities summed over twelve builds. Here raw word rows are eligible rows before physical deduplication.

| p | tags | common interval | radix | oriented intervals |
|---|---:|---:|---:|---:|
| 631 | 2 | 0 / 28 / 9710 | 4 / 54 / 10315 | 11 / 240 / 13299 |
| 631 | 3 | 1 / 24 / 9441 | 2 / 38 / 9082 | 11 / 180 / 9938 |
| 857 | 2 | 2 / 81 / 29457 | 5 / 136 / 29555 | 11 / 677 / 28606 |
| 857 | 3 | 1 / 51 / 19246 | 3 / 96 / 19350 | 11 / 508 / 21634 |

In the first curve's build 6, three positive tags and the radix layout give zero projection before merging and one afterwards. In build 1, two signed tags with the common interval give 808 word rows from just one anchor control and zero projection. The oriented control performs better at these tiny parameters. It lacks the proved one-unit transfers and has no general rank guarantee here. The small pool count and cutoffs are far outside the asymptotic proof.

## Ranked successors

1. **G26 will target the cost of obtaining a spanning set of informative rows.** The reduced system admits a short certificate, while exhaustive output is already too large. Investigate finding rows outside a known span or retaining a sparse structured subfamily. Charge the cost of testing dependence against a changing basis inside any predicate. Seek a rigorous sub-square-root output and acquisition regime or an obstruction covering adaptive selection. A small support alone cannot address the cost of discovering it.
2. **Test whether independent directions can replace the longer digit addresses.** The panel suggests investigating constraints that propagate from larger simultaneous exchanges even where two-slot transfers are absent. Seek shifts on cheap compressed points with large sumsets, linear edges and a fixed exponent improvement. This direction challenges the existing rigidity proof, while the first attacks the cost that remains even if a better list is available.
