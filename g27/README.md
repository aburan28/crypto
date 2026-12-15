# G27 · A growing-arity projection from two or three fixed targets

**Result pending independent review.** A uniform construction gives projected dimension one with probability 1−O(b^−3) over the list seeds, for any prescribed distinct nonzero targets, in the following two cases.

* Two targets permit both the all-positive and the all-negative row signs.
* Three targets need only all-positive rows.

Here b=ceil(log₂ r) for a cyclic group of prime order r. For any prime t≥3 with m=t+1≤b/8, let α=(2t−1)/t². The proof works with ordinary compressed point codes, independent affine filters and either no shifts or the binary shifts of G26. The expected anchor count is U=t m² b¹⁶ (r/W)^α up to rounding the filter, with W=1 or W=2^(m+1)−1 respectively. Acquisition uses O(U poly(b)) nonempty questions and emitted rows. An actual certificate uses O((U+1)m²) rows on a successful capped trial.

[Parent, hypothesis and falsifiers](TESTS.md) · [Graph and density](PLANE.md) · [Uniform probability proof](PROOF.md) · [Acquisition and verification](ACQUIRE.md) · [Costs and comparison](COSTS.md) · [Replay](replay.sh)

Taking the external [arithmetic encodings](https://opencryptology.org/2026/3187.pdf#page=12) and [Boolean tensor contraction theorem](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L21-L43) as stated, the expected cold bit work per verified success on the specified ordinary prime-field family is bounded by

    poly(b) (U 2^O(mb/√log(mb)) + U³).

Choosing t of order (log b)^(1/4) gives 2^O(b/(log b)^(1/4))=r^o(1). This matches the order of [Akshima et al., Corollary 2](https://opencryptology.org/2026/3187.pdf#page=27) on a narrower input class. The structural result here concerns how few targets suffice. A trial asks many different questions about those same targets. [Amadori, Pintore and Sala](https://opencryptology.org/2017/609/text) can evaluate one useful relation because their points carry known coefficients. The anchors here have unknown labels, which the certificate cancels. This result neither prices their single-relation search nor improves the published time exponent.

## What changed

The [parent](../g26/README.md) had a random graph chosen for each fixed arity. The new graph has the points and lines of an affine plane as vertices. Affine symmetry puts each edge into a random image of a spanning tree with the same probability α. Consequently any j deleted edges leave at most 1+αj components. This includes every large deletion. A separate elementary cut bound works when all line ports are joined to one vertex for the second moment with a pinned local tuple.

There is a cost for the smaller graph. Since α=2/m+(m−2)/(m(m−1)²), using the old density b^C(r/W)^(2/m) at the chosen growing arity would usually give **no completion at a fixed compatible boundary**. The all-edge deletion is tight. Raising the density to the displayed scale preserves the time exponent. The algorithm restricts itself to the graph's O(m²) vertex patterns, removing the need for a choice among all m-subsets of the pools.

## Audit of the strongest inferences

1. **Parent stress test.** Replayed all four G26 checks. Recomputed the component ranks for the open and closed graphs. Forgetting the lost residual at an isolated added vertex would undercount paired completions. The additional cut B=m(m−1) covers exactly this case. The G26 fixed-m proof survived these checks. Its graph-existence estimates and the loose representation thresholds were insufficient as a uniform argument.
2. **Conditioning.** Each open completion estimate conditions only on independent boundary pools. The closed squared marginal is an unconditional count over two fillings, using at most two inputs per address. Intersecting the events afterwards avoids asserting the affine pair law after global conditioning. Requiring at least (1−1/m)μ representations keeps the product loss bounded. A table shared across all signed slices can be selected by averaging after the labels are fixed. The final error bound is o(1/m), which is needed before applying the functional equation on all m slots.
3. **Adaptive sampling.** The squared marginal bound controls any spoiled set after observing the seeds. Each trial experiment picks its vertex and tag first. Isolation uses an injective visible image and residual, so hidden circuit multiplicity cannot bias the singleton lower bound. A bad evaluation need only exist for the conditional rank argument. Its vector is never supplied to a tensor entry.
4. **Certificates.** The binary variant needs two coordinates for each occurrence. Four-row shift comparisons build an actual dependency on the same separated tuples. The deterministic filler recursion avoids a table exponential in m. Physical coincidences between rows are handled by summing canceled coefficients. The stopping condition certifies one projected dimension. It makes no full-column-rank claim. The denominator guarantee depends on selecting a direction without observing the second coefficients of the target labels.
5. **Time model.** The affine image words have total width O(b+m log b). Checking and summing the actual points still costs O(mb) bit edges in this construction. The contractor sees only polynomial descriptions and uniform entries. The graph, seeds, tables, shifts, arithmetic, empty decisions and retries are included. No external contractor was run or independently validated. The upper estimate has very large polynomial factors, and its density can exceed the entire group at 256 bits.

## Reproducible evidence

Use `exp compute -- bash g27/replay.sh` from the repository root with Python and NumPy. The three checks require byte-for-byte agreement with the saved output.

* [Graph check](graph27.py) · [output](graph27.txt). Directly examined all 2,097,151 nonempty vertex subsets at t=3. Summing the induced-edge inequalities gives the deletion bound for every partition at that size. At the excluded t=2, enumerated all open and closed deletion masks and found six two-edge exceptions. At t=3,5,7 the orbits of one spanning tree over every invertible affine map gave the edge fractions 5/9, 9/25 and 13/49.
* [Rank and parameter audit](audit27.py) · [output](audit27.txt). Tested 809 prefixes over 81 ordered subsets, with repeated rows, against independent elimination. The first version of the toy recorder expanded pivot witnesses in the wrong order. The unmerged cancellation check caught it. The corrected descending order is verified at all 54 first stops. Exhaustive public label pairs over F₇ gave a 1/7 zero denominator rate. As a negative control, allowing an arbitrary target-orthogonal direction after seeing the second coefficients can force a zero denominator in dimension three. That enlarged set drops the positive-family constant constraint. The numerical envelopes are estimates of expressions in the proof.
* [Curve panel](panel27.py) · [output](panel27.txt). The ecdb endpoint returned HTTP 503. Fresh public synthetic fixtures were counted locally and the group operations were checked directly. The four builds per field and arity were evaluated under both target families with seeds 2700000+p. The generator coordinates of the enumerated small group are absent from the row search. The finite oracle uses only public point sums and affine images. All successful lifts pass actual shifted point sums and unmerged and physical cancellations.

| Field p | Group r | Arity | Trials | Verified lifts | Entire separated populations with g=0 |
|---:|---:|---:|---:|---:|---:|
| 4099 | 4177 | 4 | 8 | 8 | 0 |
| 4099 | 4177 | 6 | 8 | 8 | 0 |
| 8209 | 8167 | 4 | 8 | 2 | 6 |
| 8209 | 8167 | 6 | 8 | 8 | 0 |

The toy panels use binary shifts and expected pool populations near 7 or 5. They enumerate raw controls to implement a small oracle, take the observed maximum population as isolation threshold and cap sampling at 32n attempts. They use the actual graph patterns. Across the panels there were 443,980 raw controls, 230,500 attempts, 199,122 empty buckets, 6,829 separation rejects and 12,432 repetitions. The 26 verified lifts used 96,746 actual rows in total. In each of the six misses the sampler saw every separated control, and a second dense rank routine confirmed zero useful dimension for the whole separated population. This rules out more sampling on those same bundles as a remedy. It says nothing about extra placements or merging on those failed lists. The small experiments test semantics and adverse cases. They do not validate asymptotic success or runtime.

## Ranked successors

1. **G28, the width of a sum check on short addresses.** Seek a uniform verifier with fewer than order mb bit edges. Try a grouped verification of the m compressed-address inputs, with the actual degree limit and no expansion to large advice. As an alternative, prove a quantitative lower bound for a specified class of verifiers that can combine slots and expose a concrete escape. A bound O(b m^θ) at θ<1 would change the exponent as quantified in [the cost analysis](COSTS.md).
2. **Amortized evaluation of multiple samples.** Explore retaining partial contractions for many different isolation seeds or prefix decisions with one fixed target. Prove a multi-output cost bound including the retained state and adaptive dependence. Merely saving a polynomial number of decisions per sample leaves the order of the current exponent intact.
3. **Independent algebraic direction.** Seek a directly evaluable projection identity on compressed ordinary point coordinates that does not need the m-term sum predicate. Require a nonzero tag image, explicit degree and construction cost and a falsifier using generic group-law identities before extensive experiments.
