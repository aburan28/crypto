# G15 · A short dependence still has to be acquired

**Main result.** In the prime-order slot model with m slots of n columns and bounded tuple density (number of candidate rows divided by group order), obtaining a usable dependency with constant probability requires Ω(mn) independent target draws if the final combination uses at most one decomposition per draw. This holds even for arbitrary fixed bases and offline selection among all solutions. It also holds when every decomposition is available for each target **if the column points are independently uniform**. We do not have the latter conclusion for unrestricted reuse under the published affine hashes.

[Rank proof and screening](RANK.md) · [Hash transfer, short circuits and cost](HASH.md) · [Test criteria](TESTS.md) · [Replay](replay.sh)

This is a local derivation in a specific model. The lower bound concerns the number of sampled targets. It neither requires observing every base point nor bounds the running time of an arbitrary decomposition algorithm. At m≥3 the draw scale itself can be below √r. No faster end-to-end method follows here.

## Why this changes the one-relation question

[Amadori, Pintore and Sala](https://iris.unitn.it/retrieve/handle/11572/202653/186850/Amadori%2C%20Pintore%2C%20Sala%20-%20On%20DLP%20for%20prime-field%20EC%20%28rev%29.pdf) arrange for one usable relation to suffice. With [known labels](../G1.md), every base point already carries its two public coefficients. That puts pressure on how the base is represented and searched, as in the [quadratic verifier branch](../g14/README.md). In this branch a coordinate test can define membership without furnishing those coefficients. The extra unknowns have to cancel.

For a matrix A of signed point occurrences and a matrix H recording which fresh labelled target each decomposition uses, the number of independent target combinations left after cancellation is

    g = rank[A | H] − rank A    over F_r.

When g=0 every dependence loses the target information. When g>0 and selection uses only the points, the probability of some usable denominator is 1−r^−g. Reusing a target does not create fresh labels. In a control with four identical unsigned slots of size two, the six ways to use the second entry twice all have the same sum. Their rows are dependent but every dependency sums to zero on that single label. [Exhaustive checks](exact.txt) confirm the effect, including denominator counts.

The [published hashed-base approach](https://opencryptology.org/2026/3187/text) collects one witness per independent target. At its usual size L≈r^(1/m), with the full prime-order group and L/m³ tending to infinity, the theorem above matches the order mL of its draw budget for a typical size cap. [The transfer proof](HASH.md) spells out the probability over seeds and what can change with prescreening. A small improvement in the number of rows can still be useful. These results do not assess the published tensor algorithm's practical crossover or independently verify its proof. The [lab implementation](../../crypto/docs/hashed-ecdl.md) uses slot-labelled columns and retry checks. The [prior prime-field study](../../prime-field-ic-resumption-20261213/REPORT.md) addresses different decomposition bottlenecks.

## Does deliberate selection help?

Let h be the probability that a fresh uniform target has any decomposition. For a fixed slot dictionary, the [exact dynamic program](exact.py) enumerates every vector of each reachable span S on tiny groups. For a target x let V_x be its fiber and let C contain the targets with nonempty fibers. For the optimal one-row policy the expected remaining number of draws to a net relation is

    V(S) = 1/h + (1/|C|) Σ_{x∈C} min_{v∈V_x} cost(S,v),

where cost is zero for v in S and V(span(S,v)) otherwise. The initial waiting time includes every miss. Adding a row cannot delay the first dependence relative to ignoring it, since future choices may ignore that row. Thus voluntary rejection cannot improve this draw objective. Uniform and first-witness rules use their own conditional averages instead of a minimum. This program is an exponential audit oracle. It is not included as an efficient rule.

With two signed slots of size two on the order-13 fixture, 10 of 13 targets were covered. The exact expected draws were 4.46368 for first witness, 4.92856 for uniform choice within the fiber and 4.41376 for the optimal adaptive policy. On all 2,197 length-three target sequences, even offline one-row choice yielded a net dependence on 700, while all decompositions together yielded one on 988. This is a real finite advantage. Its size and cost depend on the fiber structure.

### Held-out acquisition and elimination counts

[The toy panel](panel.py) uses three independently seeded affine tests on x, with the even-ordinate representative and both signs. Each slot has its own column labels. The prime hash field here is F_p, since it only encodes abscissas. This differs from hashing full point words. For comparability we use an identical target stream for all policies. The cap per stream is 4(d+1) with d the actual sum of widths. Empty targets count. The **reuse** policy looks for a candidate already in the current span, otherwise chooses the row touching the most frequently used columns. The **all** policy enters each witness with the same target tag until g first increases. The other two rules use only one witness. All selectors are point-only.

Six seeds and 32 streams per seed on p=3329, r=3407 gave these totals. A hit means g first became positive. Each first hit has g=1. The last column divides total draws by hits times (1−1/r), accounting for the denominator and capped failures as an empirical renewal estimate.

| Policy | Hits / 192 | Draws | Candidates inspected | Rows entered | Neutral reductions | Modular multiply-subtracts | Draws per usable hit |
|---|---:|---:|---:|---:|---:|---:|---:|
| First | 182 | 7,279 | 3,371 | 3,371 | 0 | 143,358 | 40.01 |
| Uniform | 183 | 7,362 | 3,442 | 3,442 | 0 | 150,573 | 40.24 |
| Reuse | 182 | 7,055 | 4,660 | 3,235 | 0 | 297,796 | 38.78 |
| All | 188 | 5,827 | 3,635 | 3,635 | 42 | 1,029,008 | 31.00 |

[Held-out output](audit.txt) · [Exploratory panels](panel.txt). Reuse stopped sooner than first on 73 streams and later on 23. All-witness collection used about 20% fewer draws and 7.18 times as many modular multiply-subtracts as first. The implementation tests two ranks in that branch and one in the others. This is an operation count for those choices, with vector scaling counts separately recorded. It is neither elapsed time nor a lower bound on optimized elimination. The six shared seeds do not give 192 independent samples of the hash distribution.

## What was charged

* **Dictionary and decomposition.** The toy [compiler](fibers.py) uses the rechecked fixture's enumerated point catalogue, which costs O(p) field operations and storage for these small curves. For each slot it inverts the affine hash on the w allowed residues and cross-checks membership by scanning the fixture. The inverse lookup costs O(mw) residue visits after indexing, with a further O(mp) check. It then explicitly constructs every signed tuple, grouping by point sum. For N tuples the reference uses mN group additions, O(dN) coefficient visits and O(dN) stored coefficients plus point keys and container overhead. The reference curve caches additions, adding at most one entry per distinct addition, bounded by the number of calls. The held-out setup built 15,616 rows with 46,848 addition calls over the six seeds, peaking at 112,000 table coefficients. At threshold N≈r this constructor alone is too expensive. The lower bound uses no such table assumption.
* **Cold versus shared costs.** The panel shares each table across 32 streams. For fresh construction on every attempt stream, multiply those six-seed setup totals by 32. For example the all-witness empirical renewal estimate then charges 46,848·32/(188·(1−1/3407))≈7,976 setup additions per usable hit before target costs. Point lookups in an already built dictionary have expected constant indexing cost, plus enumeration of the inspected candidates. The published implicit search must instead be budgeted as in [the theorem comparison](HASH.md), including empty searches. A single-witness solver is not an all-witness oracle.
* **Target and solver.** Drawing target indices in the experiments samples the correct uniform point law. For a labelled instance charge O(log r) group operations per fresh target and two random residues, including misses. With a cap t the reference augmented elimination uses vectors of length d+t, so O((d+t)²) field operations per inspected row and O((d+t)²) field elements of workspace suffice. First-witness rank detection only uses width d. Keeping an elimination certificate for recovery adds coefficient storage up to the corresponding quadratic bound or a second pass over retained rows. The recorded counters omit this optional replay. The toy programs stop at the projected rank and check denominator probabilities independently. They do not recover private scalars.
* **Verification and retry.** A certificate can be checked by summing the sparse rows, their target tags and both known coefficients, verifying point sums and testing the denominator, then checking the public equality. With k retained rows this costs O(km+t) scalar or incidence operations beyond the certificate and O(km+log r) group operations if the targets are retained. Charge fresh starts on exhausted caps and unusable denominators. Under point-only selection the exact probability per trial reaching projected rank one is Pr[hit] · (1−1/r). The expected cold bill is the unconditional mean trial cost divided by that probability, plus any actual one-time costs. Group and modular steps on b-bit operands cost b^(1+o(1)) bit work with fast arithmetic. The [APS balanced split](../G1.md) uses Θ(√r) expected group and table operations at its threshold. The [reported hashed-base estimate](HASH.md) uses many draws and still achieves an asymptotically smaller stated bound.

## Independent checks and reproducibility

Run `exp compute -- bash g15/replay.sh` from the notebook root. Six deterministic programs use the Python standard library. The ecdb metadata request returned HTTP 503. The [fixture code](../cycle2/network.py) checks existing public toy parameters by enumeration and generator cycles. The scalar-index oracle independently checked every table entry. The numerical results describe synthetic distributions.

* [Exhaustive target and label checks](exact.py) and [output](exact.txt) cover repeated and opposite targets, a zero row, slot merging, characteristic two versus odd characteristic, unequal fibers, empty targets and adaptive choice. The tiny oracle enumerates subspaces and denominator vectors directly.
* [Augmented-rank audit](augmented.py) and [output](augmented.txt) compare all tagged circuit event masks over independent base and target assignments with elimination on the full pools. They include 1,232 neutral circuits in one panel, row count variance and 12,256 pair-orientation controls.
* [Occupancy, constants and holdout](audit.py) check the no-singleton probability by counting set partitions and directly enumerating short words. The larger pivot bound has an exact integer check at q=6,144. [Output](audit.txt)
* [Hash audit](hash_check.py) and [output](hash_check.txt) compare two-point inclusion with three-point correlations and exhaust two-slot rectangles. [Cofactor audit](minors.py) and [output](minors.txt) independently test the active-label bound.

## Ranked successors

1. **G16, repeated witnesses under actual affine hashing.** The affine family is only pairwise controlled. Start with the first missing six-row circuits, including three distinct points in a slot. Determine whether the tagged group equations compensate for excess triple membership. Seek an extension to a growing range of circuit lengths, a concrete counterexample, or a different succinct hash with priced higher-order guarantees. Test whether any concentration yields usable coefficients at low acquisition cost.
2. **Cross-slot algebraic structure.** Allow coincident or endomorphism-linked points in different slots to share a column. The pivot argument used separate slots. Derive the effect of merging on rank and the actual coverage loss using a specific structured family. A reduction in formal column count alone need not yield cheaper verified relations.
3. **Target generation with correlated labels.** Generate correlated targets in a batch and keep the full map back to independent label pairs. Test whether a dependence projects nontrivially after removing identities that the generator already knows. This changes the independent-draw premise in (3) of the rank proof.
