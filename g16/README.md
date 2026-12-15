# G16 · When several decompositions share a target

**Result.** With independent affine hash seeds per slot and independent uniform target draws, allow every decomposition of each target. For m≥3 slots at the usual size R=r^(1/m), O(mR) draws give vanishing probability of a usable dependence supported on at most **2m+3 rows**, provided m³ log(2m)=o(log r). At fixed m=3 or 4 even o(√r) draws give vanishing probability through six rows. These are local counting results for the prime-order model. The unrestricted draw budget with all witnesses remains open.

[Hypothesis and falsifiers](TESTS.md) · [Proof and finite bounds](PROOF.md) · [Published comparison and costs](COSTS.md) · [Replay](replay.sh)

Why this matters for one relation is easiest to see by separating a short certificate from the work to obtain it. In [APS](../G1.md) known point labels can make a single decomposition sufficient. In the [hashed-base approach](https://opencryptology.org/2026/3187/text), coordinates test membership while unknown base entries have to cancel. Six rows can already use three distinct points per slot, so [G15's pairwise count](../g15/HASH.md) stops working. The same target on two rows forces their difference to vanish. Once all other slots are assigned, one remaining slot must satisfy signed differences or pins. Pricing just one forced point or one pair in that slot suffices for the new bound. This works even for an adversary choosing among all available rows after seeing the point sums. A usable coefficient still has to survive projection to the **original** target tags.

## Evidence and challenges to the argument

Run `exp compute -- bash g16/replay.sh` from the notebook root. The four Python programs use the standard library and existing local toy fixtures. The ecdb metadata request returned HTTP 503. The fixture constructor checks primes, discriminant, group size and a full cycle for the previously recorded curves. All inputs here are synthetic or public toy points. The tests support specific steps of the proof and do not establish an asymptotic law empirically.

**Correlated point codes.** [six.py](six.py) and [its results](six.txt) use the actual compressed code 2x plus the ordinate parity, with 2p for infinity. On the order-five fixture modulo hash prime 17, threshold 3 has a triple of probability 1/136, higher than the product 27/4913. For a prescribed six-cycle in two slots we sum the actual affine seed mass over ordered point assignments and compatible tag partitions. Independently we enumerate actual base subsets with seed multiplicities, unoriented cycles, all length-five streams grouped by multisets, and every compatible assignment of tags. The six orientations corresponding to one cycle are removed from the first count. Expected counts agree at both thresholds for every tag count and projected support. There are 231,200,000 weighted seed and target cases per threshold.

| Threshold | Probability of at least one net six-cycle | Probability of at least one neutral six-cycle |
|---|---:|---:|
| 3 | 177/5,780,000 | 3/231,200 |
| 7 | 274,047/5,780,000 | 112,617/5,780,000 |

The three-slot test uses a connected pairing whose graph is K₃,₃. For each threshold it sums over all 60³ ordered point assignments, weighting 272³ seed triples exactly. All 203 tag partitions are classified, including 187 with nonzero projection over F₅. At threshold 3, 22 patterns with two active tags and two distinct tags have positive mass. The aggregate counts in these specific templates never exceeded the fully independent membership prediction. That observation does not license that stronger prediction in general. The proof uses only one extra factor of ρ.

**Field and rank.** [slot.py](slot.py) checks all 3,375 ordered triples of perfect matchings on six positions. A column with two positive occurrences forces opposite coefficients. A circuit in this paired case requires one connected bipartite graph on the rows. Rank over F₃ and F₅ agrees with the graph classification on all 1,560 circuits and 1,815 other cases. For the alternating tags 0,1,0,1,0,1 the projected coefficients are (3,−3), zero over F₃ and nonzero over F₅. The direct signed tag totals and augmented rank agree, including neutral patterns and their lost difference equation. [Output](slot.txt)

**Pins, free components and conditioning.** The same test covers 85,200 signed systems on one to four variables. It uses up to three distinct nonzero equations after identifying sign reversals, every right-hand side over F₅, and several caps and thresholds. Graph propagation is checked against direct assignments and Gaussian rank. Seed-weighted counts keep the cap indicator inside the expectation. The largest observed ratio to the proposed slot bound is one, attained for a pin. Three simultaneous pins already disprove an unrestricted product-of-marginals shortcut. [The integer audit](audit.py) checks the partition recursion independently through length eight, power inequalities for m through 64 and [finite envelopes](audit.txt). The first uncovered lengths make the displayed envelopes vacuous in all five bit-size and arity settings.

## Held-out full-code experiment

[Program](panel.py) · [Raw counts](panel.txt). On p=3329, r=3407, use m=3, h=8209, w=37, seed 1603329 and 46 targets per stream. This is the R threshold, below the paper's 10m floor on this tiny example. Six triples of seeds each serve 32 fresh streams. Matching the streams controls the comparison, while the shared seeds limit inference on the hash distribution. We counted 3,031 empty targets in 8,832 draws and 9,774 rows. The largest fiber per table ranged from five to nine.

| Policy | Streams reaching positive projected rank / 192 | Draws to hit or cap | Rows entered | Neutral reductions | Modular multiply-subtracts | Draws per usable first hit |
|---|---:|---:|---:|---:|---:|---:|
| First witness | 40 | 8,403 | 5,490 | 0 | 351,856 | 210.14 |
| All witnesses | 161 | 6,949 | 7,326 | 55 | 2,360,760 | 43.17 |

These first hits can have any support length. The final column divides the draw total by the number of hits times 1−1/r. It is an empirical renewal estimate with this cap. The all-witness policy tracks two ranks, the first-witness rule only one. The recorded operation counts describe those choices. The [cold-cost comparison](COSTS.md) includes table setup, enumeration, memory, failed attempts and certificate work.

Separately, search the full streams for unsigned six-circuits using three distinct pairs in **each** slot. Split the rows into two triples whose disjoint-within-triple column sets agree. Connected bipartiteness forces just this split up to exchange, and the rank check rejects spurious matches. The all-witness scan examined 5,429,792 triples. It found 65 net paired circuits in 35 streams, including 16 repeated-tag circuits in 14 streams. Twelve of the latter had four active tags and four had five. Nine neutral circuits occurred in seven streams. The first-witness scan found one net paired circuit. Counts can overlap across categories. These diagnostics omit circuits with fewer than three classes in any slot.

For a deliberate positive control, choose two disjoint rows of the same fiber and a third disjoint row. Permute their entries in the three slots to supply the opposite side, then take the five induced target values. On dictionary zero the resulting 12-row pool has one net paired circuit on five active tags. Brute force over all six-element subsets agrees. Taking just the first witness gives only five rows. Selecting targets in this way violates independent uniform draws, so this control stays outside the held-out results. A genuine repeated-tag hit on a tiny group is consistent with decay in the growing-group regime.

## Ranked follow-ups

1. **G17, simultaneous constraints in several slots.** For q=2m+4 and ℓ=s=m the present exponent is m−3. At m=3, ten rows with all columns paired already reach exponent zero. After eliminating the first slot the remaining relations can involve more than two variables per slot. Classify when a second rank saving survives. Seek a bound that grows with the number of repeated constraints, or identify a surviving family and price its frequency under actual hashes. The full goal is the all-witness draw law. A second constant saving alone would leave it open.
2. **Cross-slot identifications.** Allow a point or known image of a point to share an unknown coefficient across slots. This changes the incidence matrix itself. A smaller rank could be offset by repeated sums, new neutral circuits and reduced coverage. Measure all three and compare at fixed cold cost.
3. **Structured target batches.** Replace the independent draws by a public linear image of a smaller independent pool. Factor out the known kernel before asking whether an early dependence retains any new coefficient. This changes the target-side assumption and may be relevant even for fixed bases.

No end-to-end speedup or practical crossover follows from G16.
