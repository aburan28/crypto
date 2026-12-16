# G26 · Sampling a useful projection without enumerating the witnesses

**Local result pending independent review.** At fixed m≥3, the [G25 lists](../g25/THEOREM.md) admit sparse acquisition of the required tag projection. The chance tends to one over the actual affine pool seeds and the fresh sampling coins. A trial uses O_m(U poly_m(b)) decisions and emitted rows, and the final dependency uses O_m(U log(2D)) genuine point rows. For binary shifts the contributing tuples supply their own comparisons. Here b=ceil(log₂ r), D is the radix, and U=Θ_m(b⁹ r^(2/m)/D²) counts expected anchor occurrences.

[Parent and falsifiers](TESTS.md) · [Robust projection proof](ROBUST.md) · [Acquisition, lift and retries](ACQUIRE.md) · [Binary refinement](BINARY.md) · [Costs and family](COSTS.md) · [Replay](replay.sh)

## What changes the cost

The [G25 witness count](../g25/COUNTS.md) is about b^(9m)r/D^m up to arity constants. A small basis could in principle be hidden among those witnesses. This proof shows that **every** assignment with the wrong tag evaluations violates many separated anchor tuples. Each tuple offers m shift comparisons. Fresh hash isolation can hit the offending tuples using only raw membership and point-sum questions. The basis is used outside the search in ordinary linear algebra. When rank appears to have stopped growing the procedure requires an actual certificate or aborts at its cap.

For a nonemptiness cost Q_dec, the resulting cold expected work per verified success is bounded by

    poly_m(b) (U Q_dec + U³).

For log₂ D=O(b^(9/10)), the cited [arithmetic encodings](https://opencryptology.org/2026/3187.pdf) and [Boolean tensor contraction theorem](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L21-L43) give a subpower decision bound if used as stated. At D=2 and m=13 this yields r^(6/13+o(1)) for the supplied full prime-order ordinary family in [the cost analysis](COSTS.md). The fixed exponent comes from the anchor count and cubic elimination. The ability to search the much larger witness set at subpower cost per query is external. No contractor was timed here. The existing [prime-field result, Corollary 2](https://opencryptology.org/2026/3187.pdf#page=27) already gives the stronger 2^O(b/(log b)^(1/4)) guarantee. The contribution investigated here is acquisition with just two signed or three positive tags.

[Amadori, Pintore and Sala](https://opencryptology.org/2017/609/text) use known coefficient pairs. One useful relation suffices there because its coefficients are available. Here the individual anchor labels remain unknown. The small number of tags must be distinguished from the number of decompositions. The method combines many rows to cancel the unknowns.

## Audit of the strongest inference

1. **Concentrated witnesses.** Existence of a completion for most ambient inputs would allow concentration on a tiny set of privileged tuples. The new estimate pins all m incident edges at one vertex and counts pairs of completions. Every edge, including each boundary entry, has its own pool. Deletion into c components fixes a residual sum per component containing a real vertex. Isolating the added vertex loses one such constraint. Its original cut has size m(m−1), paying for the lost factor. This yields the squared marginal bound (3) in [the proof](ROBUST.md).
2. **Choice after observation.** The squared-count event is simultaneous over every set of bad tuples by Cauchy–Schwarz. To infer a functional equation, use one representation per role and input across all slices, selected by averaging after fixing the labels. The independent roles can have different intercepts. Their sum is fixed, which is enough for the projection. The proof only needs the ordinary ambient slices. It gives no assertion of full column rank on this sparse sample.
3. **Sampling bias.** The isolation experiment hashes visible strings. Nonempty decisions need no control of hidden multiplicities. Tie-breaking, empty buckets and repeated tuples are charged. A surviving incorrect assignment witnesses a lower bound on the next conditional probability of an augmented rank increase. No evolving null vector is passed to a predicate. The setting differs from the [G19 seed selector](../g19/COSTS.md) and from choosing the first available tuple repeatedly.
4. **False projections.** Both coordinates (1,s) per occurrence and a verified lift are needed. The auxiliary rows have zero combined tag coefficient. All word cancellations are checked before and after merging physical points. Independent target coefficients give the denominator bound only because selection sees just the public targets. Missing unshifted references can cost entire trials at small sizes. For D=2 the [same-tuple construction](BINARY.md) removes that failure. A counting obstruction there explains why it cannot be copied directly at growing D.
5. **Uniformity.** The decision network descriptions contain polynomial seed tables. Exponentially many accepted anchors and the difference dictionary are paid for outside it. The proof of graph existence, the constants in its cuts, the degree estimates and the sampling overhead have been used only at fixed m. Choosing larger m separately in this theorem cannot establish a uniform subpower procedure.

## Evidence

Run `exp compute -- bash g26/replay.sh` from the repository root using Python and NumPy. All four checks compare regenerated text with the saved results. They exercise small public point laws and formal incidence only.

* [Pinned fibers](pins26.py) · [output](pins26.txt). Counted 59,375 full flows in a small multigraph. Tested every pinned fiber bound and integrated the exact two-input affine probabilities by inverting the subset counts. Separately checked all 262,144 deletion patterns on a ten-real-vertex graph with distinct ports, including 8,192 pinned cases with the auxiliary vertex isolated. These finite graphs test the local inequality.
* [Isolation, roles and rank](local26.py) · [output](local26.txt). Exhausted 5,741,431 set and coefficient cases including empty buckets and ties. All 19,683 triples of maps over F₃ gave exactly 81 triples passing the entire slice, all with common affine slope. On one separated tuple over F₁₀₁ every subset of controls was checked against a separate enumeration of the reduced label equations. A single digit placement missed useful rank in both tag families. Dropping slopes gave spurious projections.
* [Binary exchanges](exchange26.py) · [output](exchange26.txt). Verified 14,749 integer identities for all residuals and relevant shifts for m=3 through 7, including the filler gaps in the triple case. The proof for larger m is by interval induction.
* [Curve panel](panel26.py) · [output](panel26.txt). The ecdb metadata request returned HTTP 503. The fixtures were counted directly and their full small group laws cross-checked. The first two fields were specified before measuring. The lift failures prompted the binary refinement. The third field, first prime ≥2003 with the same fixture rule, was added for a fresh check after that refinement. Each field had twelve affine builds, each with the two tag families. The binary lift was applied to the identical sampled dependency as the reference attempt, with no additional random draws.

| p | r | Trials | Reduced projections | Separate reference lifts | Same-tuple lifts |
|---:|---:|---:|---:|---:|---:|
| 983 | 1019 | 24 | 24 | 12 | 24 |
| 1571 | 1523 | 24 | 24 | 0 | 24 |
| 2003 | 1993 | 24 | 24 | 0 | 24 |

The toy oracle explicitly enumerates the raw populations to check semantics. It uses six pools of expected size near 22, m=3, D=2, a mixed-radix visible code from the pool and its affine image, H equal to the observed population size or one, and an arbitrary first hit in a nonempty bucket. Reference attempts use all available other pool pairs in one population, capped at 80 per needed occurrence. The proof uses known upper thresholds and disjoint representation groups. Across 72 cases there were 608,685 raw controls, 25,191 attempts, 15,295 empty buckets, 782 separation rejects and 27,198 reduced rows submitted. The same-tuple lifts used 81,998 actual rows in total. Finite measurements validate neither the asymptotic trial probability nor the decision runtime.

## Ranked successors

1. **G27, uniform few-tag acquisition with growing arity.** Challenge the fixed-m assumption. Try an explicit regular bipartite graph with well-separated deleted vertices, or a quantitative random construction, to prove the conditional completion tail uniformly. Track all arity constants and the actual bit budget. Aim to reach the existing prime-field exponent with two or three tags and quantify any obstruction to going further.
2. **A distinct direction, local verification from short addresses.** Study the information transmitted by an addition predicate across separately addressed slots. Either compress the arithmetic interfaces below order mb on a provably rich family, or prove a lower bound for a specified local model and an explicit way around it. Such a result would address a different bottleneck than improving the sampling probability.
3. **A separate algebraic alternative.** Test a direct low-degree span or polynomial identity certificate on ordinary point coordinates. Charge the full cost of constructing and evaluating the functions. Require a prediction distinguishable from the group-law identity alone before expanding that branch.
