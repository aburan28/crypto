# G21 · Every decomposition on one bucketed list

**Allowing all witnesses cannot reduce the draw count below order A at bounded density in this model.** Here A=(r/F)^(1/m), F is the effective coefficient count of [G20](../g20/README.md), and A/m²→∞. With one fresh unscreened list and B=o(A) independent uniform targets, the probability of **any** row dependence tends to zero. The argument covers arbitrary support lengths and growing m. It includes all coefficient choices, repeated tags, equal point sums and neutral dependencies. A single witness per draw already attains constant probability at order A.

[Hypothesis and falsifiers](TESTS.md) · [Model and walk proof](THEOREM.md) · [Growing arity](GROWING.md) · [Audit and separate lists](AUDIT.md) · [Cold costs](COSTS.md) · [Replay](replay.sh)

## What the theorem says

Let R=r^(1/m). One fixed distinct coefficient multiset needs order R draws. G20's increasing chains need order R/m. Its d-layer scale is order R/m^d for fixed d under the same size and nonwrapping conditions. Retaining more rows per target can change constants. The [separate unsigned slot consequence](AUDIT.md) gives a lower bound of order mL at bounded density and per-slot size L with L/m→∞. This extends the all-length conclusion beyond the independent uniform dictionary baseline of [G15](../g15/RANK.md).

The point labels on the shared list are unknown. A single projected relation still suffices if its denominator survives. All the rows on one nonzero target alone project to zero. This result concerns how much information the specified list and independent targets supply. It does not settle the [APS question for known labels](../G1.md), give a new end-to-end time exponent or rule out larger dictionaries and different target laws. These are local proofs pending independent review.

## Why correlations do not force a length cutoff here

Only the mean squared block size and the squared overlaps within **one draw** use joint hash inclusion. Each pair of eligible rows uses at most two distinct points per bucket. Once the list is fixed, the blocks from different target draws are independent. For bounded m, follow shared points in a putative dependence up to the first repeated tag. All interior tags need one row containing a prescribed pair. The closing tag can use two different rows. A geometric series bounds all path lengths.

When m grows, the pair cost carries an m² factor. The second proof uses many points of one representative row per active tag. In small sets of tags too many representatives must hit a small union of points. In large sets, take the tags with the fewest available witnesses. Either these tags intersect heavily or a partial sum on them has many surviving coordinates and lies in the span of the other tags. Sampling coordinate functionals of that span bounds the latter event without guessing any multipliers. With expected list size L within one above A and cap n=ceil((1+1/m)L), the final probability bound is m²/L+O(√(B/n)) for small B/n, with O_m(B/n) replacing the second term at fixed m.

## Reproducible checks

Run `exp compute -- bash g21/replay.sh` in the notebook root. The seven standard-library programs compare against saved outputs. The ecdb metadata request returned HTTP 503. Existing [public fixture arithmetic](../cycle2/network.py) verifies the small point sets, primes and cycles locally. The tests measure incidence and rank without extracting any private scalar.

* [Walk and kernel checks](walk.py) · [counts](walk.txt). Exhaustive small stopping sets include 40 returns through a different row of the initial tag. Direct kernel projection over order five agrees with augmented rank on 1,080 configurations. Counting point strings and tag strings in opposite orders agrees at path lengths two through four.
* [Subspaces](sample.py) · [counts](sample.txt). All 374 subspaces of the five-dimensional binary space and 212 subspaces in dimension four over order three were checked against every sample of coordinate positions. The column closure agrees with the union of supports of the vanishing subcode. There were 8,154 exact probability-tail comparisons.
* [Cuts](cuts.py) · [counts](cuts.txt). Tests cover 10,625 row multisets, 10,124 overlap cuts, sample avoidance for a two-tag event with a vector chosen after the tags, and 88 rounding boundaries.
* [Exact joint law](seeds.py) · [counts](seeds.txt). For each of two weight families the grouped affine population represents 268,207,980,544 ordered seed and two-draw cases on the public order-seven curve. An independent cycle-index calculation agrees on the first two fiber moments and the overlap moment. A deliberately collapsed code has no admissible triple before prehashing. For three specified points in a single bucket, another adverse encoding gives 41.3 times the independent triple prediction.
* [Circuit census](circuits.py) · [counts](circuits.txt). For one four-point list, every minimal circuit on every two-draw stream is classified over order seven through the maximum length five. Among fixed-weight four-row circuits using both tags there are 126 neutral and 52 net occurrences. For the chain there are 510 neutral and 3,718 net. Availability of a net circuit agrees with augmented rank on every stream. [The audit](AUDIT.md) explains the special zero-total residue in this toy.
* [Budget checks](budget.py) · [counts](budget.txt). Integer checks cover the prefactors through m=1024, 94,752 separate-slot inequalities and the trial and output caps at eight arithmetic scales. The large integers are size proxies only.

## Held-out measurement

[Program](panel21.py) · [Raw builds, moments and totals](panel21.txt). Fresh RNG seed 2103329, public p=3329, r=3407, m=3, K=256 and hash prime 8209. Sixteen independent builds, each with sixteen matched streams of at most 61 draws. On each build the three tables use the same seed and thresholds calculated from F. These tiny lists lie below the sufficient asymptotic size conditions.

| Family | First hits / 256 | All hits / 256 | First draws per usable hit | All draws per usable hit | All finished earlier | All neutral reductions | All cold setup additions per usable hit |
|---|---:|---:|---:|---:|---:|---:|---:|
| Fixed 1,2,3 | 231 | 236 | 35.42 | 25.53 | 214 | 16 | 17,030 |
| Chain | 246 | 251 | 27.79 | 20.07 | 217 | 9 | 15,484 |
| Chain plus permutation layer | 227 | 229 | 26.88 | 22.18 | 166 | 4 | 25,331 |

“All” enters every row until a nonzero projection. Costs include failed streams. Usable hits are estimated by multiplying rank hits by 1−1/r. Cold setup charges a table build for every stream. The chain used 112,832 modular multiply-subtracts for first witness and 696,284 with all witnesses. There were five failures with the latter policy. On the first layered build the three points gave just 72 rows and every stream hit its draw cap. These figures compare policies on matched inputs, with only sixteen independent lists. The [cost ledger](COSTS.md) separately charges implicit search, output, rank, verification and retries. The explicit tables do not implement the contractor.

## Ranked successors

1. **G22, a denser list and few targets.** The proof uses bounded x=F L^m/r. Raise L until x is comparable to L or L log L. Study the span of differences of rows *within* a target. Over the actual prime field its annihilator contains the true column values, and for a constant weight total also the constant vector. Test whether these directions exhaust it, or whether evaluation at the observed targets is constrained even with a larger annihilator. Compare two tags with variable totals against three with fixed nonzero total. Charge the larger list, conditioning, output generation, rank and verification. This removes the density hypothesis and tests the algebraic obstruction exposed by the census.
2. **Return to a known-label relation.** Seek an implicit family of publicly labelled short sums whose point predicate uses fewer field-width interfaces than explicit scalar evaluation. A verified label would avoid the unknown-column rank question. Check against the earlier [compact-block work](../G6-seeds.md) and require a new representation or lower bound before reopening that line.
3. **Changing seed and target dependence.** Allow several screened dictionaries on the same targets or a shared source of dependent targets, with full preprocessing charges. The proof uses one unscreened seed and independent blocks conditional on it. A distribution that breaks this independence needs its own projected-rank accounting.
