# G22 · Few target values with a denser shared list

**Two independent targets suffice with variable coefficient totals, and three suffice with a fixed nonzero total, for a uniform sample of sufficiently large constant times S=(r/F)^(1/(m−1)) points.** This is an order threshold for fixed m≥3 and a bounded coefficient family. The probability of a nonzero projection tends to one above a sufficiently large constant and to zero below a sufficiently small one. The same statements hold for most random assignments of a fixed balanced set of codes, chosen once before the affine bucket trials. They are local mathematical results pending independent review.

**The near-threshold result for the prescribed compressed curve encoding is open.** An arbitrary assignment of group points to code words need not behave like a uniform injection. We prove two bounds for the actual fixed-code model and measure it separately on a held-out toy curve. No new bit-time improvement follows.

[Hypothesis and falsifiers](TESTS.md) · [Projection identity](RANK.md) · [Proof of the upper threshold](VALIDATION.md) · [List laws and lower threshold](LISTS.md) · [Full rank](FULL.md) · [Cold costs](COSTS.md) · [Replay](replay.sh)

## What changes with density

Write x=F L^m/r, with L the expected list size and F the [G20 coefficient count](../g20/FAMILY.md). Each target tag carries the entire block of permitted decompositions. The real matrix always satisfies the point equations. No independent random-row model is used.

| Regime | Result |
|---|---|
| Bounded x, one fresh shared bucketed list | [G21](../g21/README.md) needs order A=(r/F)^(1/m) independent draws. |
| x=o(√L), fixed number of targets, prescribed code | With high probability no two available rows even intersect. |
| x proportional to L, uniform injection or typical fixed permutation | A sufficiently large constant suffices for the projected relation. A sufficiently small constant fails. |
| x proportional to L log L, same sampling hypotheses | A sufficiently large constant suffices for full column rank. A sufficiently small constant leaves untouched columns. |
| Nearly the entire group, balanced prescribed code | A direct difference argument proves the projected relation when at most 1/(100m) of the points are missing. |

Let D be the within-tag row differences and P one representative per active tag. Only the evaluations P ker D affect the projected dimension. In particular a point on no row contributes an extra direction to ker D whose evaluation is zero. At the linear threshold, a positive fraction of the columns can be invisible **at the same time as** the target evaluations are fully constrained. The stronger full-rank statement has a different threshold. With one nonzero target, or two distinct targets and one fixed nonzero coefficient total, a usable projection is algebraically impossible.

The G20 increasing family contains consecutive weights and the same weights with the last entry increased by one. This supplies the two totals. The constants depend on m. Neither the asymptotic threshold nor the held-out result supports extrapolating the fixed-m proof to growing arity.

## How the positive argument works

A subset of points in m−1 anchor buckets represents almost every field input as a completion to the first target. Any compatible column labels therefore prescribe a function on the group except on a small exceptional set. Disjoint validation buckets test its values on actual weighted sum equations. A basis of the observed constraints uses few endpoints. Exposing only a candidate set of endpoints allows a fresh probability bound for the remaining tests even though the labels are chosen after seeing the sample. Approximate agreement on the ambient sum slices forces agreement with an affine function on most points. Its target evaluations are exact. A second argument uses small-support expansion to eliminate the remaining label ambiguity at logarithmically higher density.

This argument concerns selected affine sum slices. [Conlon and Gowers on Freiman homomorphisms](https://arxiv.org/abs/1603.01734) study extension from sparse random sets under preservation of additive relations. That theorem is context for the question. We do not assume the observed decompositions give all Freiman relations. The sampling estimates use [Janson's inequalities](https://ocw.mit.edu/courses/18-226-probabilistic-methods-in-combinatorics-fall-2022/mit18_226_f22_lec16-17.pdf) and [bounded differences](https://ocw.mit.edu/courses/18-226-probabilistic-methods-in-combinatorics-fall-2022/mit18_226_f22_lec_full.pdf). The acquisition and bit costs are compared against [Akshima et al.](https://opencryptology.org/2026/3187.pdf) and [the contraction theorem](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex). No priority claim is made.

## Audit of the strongest inference

* **Conditioning on a sum.** The proof counts actual distinct-coordinate tuples in each field slice. Two independent entries remain after conditioning when m≥3. At the residual two-slot step the exceptional zero sum with opposite coefficients would consist entirely of diagonals. Placing a pair with nonzero total last removes that case.
* **Adaptive labels.** A fixed bad candidate has exponentially small avoidance probability. Directly multiplying it by the number of label vectors would be invalid at the claimed scale. Instead every spanning subset is represented by its sampled endpoints, and the remaining values are still a uniform injection conditional on those endpoints alone. The counted subset entropy is small when the validation-to-anchor ratio is large.
* **Sampling without replacement.** Conditioning the entire log-scale sample to avoid collisions can be costly at m=3. The validation test couples colored Bernoulli subsets to disjoint uniform samples directly. Only the smaller anchors and the small-constant lower comparison use collision conditioning at bounded cost.
* **Fixed code versus fixed permutation.** The probability statement over code permutations follows by averaging and Markov. No algorithm for recognizing a typical fixed permutation is assumed. The original compressed code remains a particular assignment. The prior [three-point correlation counterexample](../g21/AUDIT.md) prevents a blanket independence assumption for affine hashes.
* **One relation and total work.** The [APS single-relation question](../G1.md) uses public labels. Here a projected dependence can use many rows across the two or three tags. The dense list scale S is larger than A, and the priced explicit permutation or uniform subset does not give the cheap membership predicate for free. A constant number of targets has not made a single decomposition sufficient.

## Reproducible checks

Run `exp compute -- bash g22/replay.sh` in the notebook root. Python and NumPy are used for modular rank on small matrices. The ecdb metadata request returned HTTP 503. The [public fixture](../cycle2/network.py) checks the primes, curve point set and generator cycle locally. These tests check incidence and rank only.

* [Algebra](algebra.py) · [counts](algebra.txt). Enumeration of all labels on 200 small tables agrees with the dimensions of the annihilator, its evaluation image and its kernel. Direct coefficient combinations agree with augmented rank on 1,250 three-tag streams. In 1,231 two-target fixed-weight cases both blocks were present and the row count exceeded the column count, yet the projection vanished. A collapsed low-bit code eliminates all rows without a prehash.
* [Validation](validation.py) · [counts](validation.txt). All 15,625 function and target pairs over order five pass the finite difference bounds. A noisy order-101 function exercises nonzero error. On 630 disjoint validation layouts the endpoint certificate reproduces the span, with observed ranks zero, one and two. Zero patterns agree with the span calculation in all 84 sampled sets of forms.
* [Sampling](sampling.py) · [counts](sampling.txt). All 5,040 permutations of a compressed order-seven fixture yield each ordered three-point list exactly 24 times. Independent Bernoulli enumeration checks twelve residual-sum overlap counts. The isolation and swap controls examine 330 and 165 samples. In 46 out of 6,188 small tables no obstruction on up to three points was found although full column rank failed, illustrating the need for the empirical support step.
* [Arithmetic audit](audit.py) · [counts](audit.txt). The balanced-code inequalities are checked through m=1024. Finite dense examples, residual diagonals and rounded list and output scales are included. Large parameters are arithmetic proxies without curve claims.

## Held-out public panel

[Program](panel22.py) · [Per-build results and aggregate counts](panel22.txt). Public p=3329, r=3407, K=256, hash prime 8209, RNG seed 2203329, sixteen fresh affine builds. The three laws use the same list sizes, bucket vectors and targets within each build. The shuffled code is one permutation fixed across all builds. The independent comparison samples without replacement. Rates are nominal x/L before threshold rounding. Each cell below gives **net projections / full column ranks** out of sixteen.

| Family and target count | x/L | Compressed | Fixed shuffle | Uniform injection |
|---|---:|---:|---:|---:|
| Chain, two | 1/4 | 1 / 0 | 1 / 0 | 0 / 0 |
| Chain, two | 1 | 15 / 12 | 15 / 11 | 15 / 15 |
| Chain, two | 4 | 16 / 16 | 16 / 16 | 16 / 16 |
| Consecutive, three | 1/4 | 2 / 1 | 2 / 1 | 2 / 1 |
| Consecutive, three | 1 | 16 / 16 | 16 / 15 | 16 / 16 |
| Consecutive, three | 4 | 16 / 16 | 16 / 16 | 16 / 16 |

The compressed chain at nominal rate one had 1,119 rows on 628 columns summed across builds. Three of its successful builds had untouched columns. The denominator test is separate. These data illustrate the algebra. They cannot estimate universal constants, prove the compressed-code transition or establish runtime savings.

## Ranked successors

1. **G23, replace the random assignment assumption.** The positive proof uses exponentially small avoidance of many violating tuples even after seeing a small set of endpoint values. A bucket's affine seed can be fixed by two input-output pairs. Seek an alternative rank test or a succinct, verifiably priced list law that works on prescribed compressed point codes at sublinear density. Quantify what can be achieved with short seeds and O(mb) predicate edges. Test whether the failure of conditional uniformity actually changes evaluation rigidity.
2. **Eliminate most of the output.** The projection needs only a constant-dimensional image. Can a global algebraic query certify it without emitting order S rows or storing the dense span? Price the internal witness tests and the information needed to return a verified dependence. A rank count by itself does not give a certificate.
3. **Return to known labels.** Design a new structured representation whose point membership and public label can be verified together. Compare to the earlier [compact block investigation](../G6-seeds.md) and require a change in the representation before reopening it.
