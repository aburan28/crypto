# G20 · Coefficient families chosen by a witness

**The independent draw count can fall below R=r^(1/m).** At the same 2m−2 additions as [G19's fixed consecutive weights](../g19/README.md), the new family admits (m−1)! distinct coefficient multisets. A single unknown list of expected size near R/((m−1)!)^(1/m) suffices. For growing m this gives **Θ(R/m) independent draws** at constant success probability, with one witness per draw. The result concerns a mathematical acquisition model. The leading published bit-time bound remains unchanged.

[Hypothesis and falsifiers](TESTS.md) · [Coefficient proof](FAMILY.md) · [Coverage and success](COVERAGE.md) · [Lower bounds](ACQUISITION.md) · [Wiring and cold costs](COSTS.md) · [Replay](replay.sh)

## Result and limits

Let g=m−1+t signed binary group additions per witness, t≤Cm, m≤b for b-bit coordinates and 2^t<r. Count a multiset of nonzero coefficients with multiplicities k_c by 1/∏ k_c!. The sum F of these factors measures actual choices after symmetries. At fixed m and g the maximum F^(1/m) is within constants depending on C of

    (t+1)^(1+t/m) / m.

The upper bound reverses the sum graph to a scalar chain of length t and counts sets of magnitudes. For the lower bound take increasing chains and then iterated prefix sums in witness-selected orders. Successive differences recover the choices. Sliced routing checks the common choices at O_C(mb) Boolean edges and admissible degree including the hash and arithmetic predicates.

For the constructed F let A=R/F^(1/m). The explicit upper constants use 64m²≤A<N for domain size N. With A/m²→∞, independent uniform targets and a single fresh bucketed list, Θ(A) draws suffice and are necessary under the one-witness rule at the stated density. At t=d(m−1) this gives Θ_d(R/m^d) for every **fixed** positive integer d. Even t=floor(m ln ln m/ln m) gives Θ(R/ln ln m). The [small-dictionary bound](ACQUISITION.md) covers variable support and cancellations under an additional growth condition.

The result reduces the unknown columns that must cancel. The [APS known-label question](../G1.md) would make a single decomposition sufficient. Here the relation still needs a dependence across independently labelled targets. The [published architecture](https://opencryptology.org/2026/3187/text) and [contraction theorem](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex) give the same 2^O_C(b/(log b)^(1/4)) upper order at the reference arity. Hidden constants can dominate the draw saving. At fixed additions, increasing the input count to g+1 and using equal weights can beat the new draw scale at the cost of more memberships. The factor theorem holds for fixed m and g. This is local research without outside proof review, a priority claim or a practical runtime estimate.

## Evidence

Run `exp compute -- bash g20/replay.sh` at the notebook root. Six standard-library checks use synthetic groups and pre-existing public toy fixtures. The ecdb metadata request returned HTTP 503. The [fixture constructor](../cycle2/network.py) verifies the point sets, prime orders and cycles locally. The programs check incidence and projected rank without recovering private scalars.

* [Signed programs](programs.py) · [counts](programs.txt). Exhaustive forward signed addition and independent scalar-chain enumeration agree on all labelled vectors through four additions for m=2,3,4 over orders 3,7,37, including reduced supports. At m=3,t=2,r=37 the signed pool contains 368 labelled full-support vectors. The positive family is a constructive lower bound. Control inversion and transposed evaluation on unit vectors cover m through six, including 2,880 schedules at m=5,t=8. At m=3,t=4 the nominal twelve multisets have effective factors 1/2, 5 and 6 at orders 3, 5 and 7.
* [Moments](moments.py) · [counts](moments.txt). On the order-seven curve, grouping identical within-bucket outcomes retains the exact mass of 5,473,632,256 seed arrays. A second enumeration sums joint inclusion over pairs of assignments using cycle indices. The moments agree for both the chain and a mixed family. The latter has 1,002 ordered off-diagonal equal-sum pairs on identical supports before hashing. Deliberately collapsed low bits give zero admissible tuples. An independent prehash raises the mean admissible fraction to 18663/69629 with only four toy buckets.
* [Acquisition](acquisition.py) · [counts](acquisition.txt). Circuit enumeration and direct linear combinations agree on every three-target stream, including 736 of 1,331 successes with arities two and three mixed. The conditional split test has 235 formal outcomes in 55 cells. Direct kernel images agree with augmented rank in 375 configurations.
* [Routing](routing.py) · [counts](routing.txt). Checks include 32,256 single-bit corruptions at m=4,t=6, inconsistent permutations and out-of-range parents. Integer size envelopes run through m=512. Large parameters are arithmetic proxies only.
* [Review](review.py) · [counts](review.txt). In the independent-column reference model the exact joint equation probabilities hold for 505 net circuits, 488 with repeated tags. The variance calculation first collapses 15 formal choices to ten merged rows. Four exact comparisons test the additional-input alternative.

## Held-out public panel

[Program](panel20.py) · [Raw builds and totals](panel20.txt). With p=3329, r=3407, m=3, K=256 and H=8209, sixteen fresh seed tables each served sixteen matched streams capped at 61 draws. RNG seed 2003329. Each table uses nested thresholds chosen from F in advance. These sizes are far below the sufficient asymptotic regime. There are only sixteen independent builds.

| Family | F | Threshold | Mean size | Coverage | First hits / 256 | Failed | Draws | Draws per usable hit | Cold setup additions per usable hit |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Fixed 1,2,3 | 1 | 37 | 14.69 | 0.494 | 245 | 11 | 8,368 | 34.17 | 13,555 |
| Chain | 2 | 29 | 10.94 | 0.431 | 223 | 33 | 8,280 | 37.14 | 11,809 |
| Chain and permutation layer | 12 | 16 | 5.88 | 0.355 | 221 | 35 | 6,831 | 30.92 | 12,326 |

The last two columns divide by hits times 1−1/r. Cold setup multiplies the table additions by sixteen to charge a rebuild on each stream. Failures count in full. The smaller chain **lost** on draws in this sample. The layered construction won on that measure but builds 6 and 15 each admitted only three points and gave one hit in sixteen streams. With all witnesses entered until a net projection, draws per usable hit were 25.48, 30.06 and 27.28 respectively. The layered all-witness control used 231,690 multiply-subtracts compared with 20,237 for first witness. The [ledger](COSTS.md) covers target generation, search and verification omitted by this diagnostic table. No asymptotic or wall-time inference follows from this sample.

## Ranked successors

1. **G21, allow every witness of a tag.** The offline lower bound for a fixed dictionary uses distinct tags. With independent uniform columns augmented rank suffices even with repeated tags. For the succinct bucketed list, test how to bound a minimal net circuit containing many rows of one tag. Address three or more points in a bucket and correlated equalities across tags. Aim for a uniform growing-length result and ultimately Ω(A) draws, or a priced counterexample. This directly tests the observed advantage of retaining more witnesses and differs from the separate-slot setting of [G16](../g16/README.md) through [G18](../g18/README.md).
2. **Replace a directed sum by implicit equations.** Allow fixed-size addition constraints involving auxiliary points and cycles. Require that elimination leaves exactly one publicly verifiable relation with nonzero target coefficient. Bound the number of distinct resulting coefficient multisets after eliminating the auxiliaries. This removes the acyclic transposition premise. Charge singular cases and every auxiliary word.
3. **Revisit the input budget.** Optimize the number of independently testable input points under an explicit edge budget shared by validity, membership, routing and summation. A leading exponent improvement would require more than a polynomial in m at fixed arity.
