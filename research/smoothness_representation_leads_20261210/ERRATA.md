# Errata, revision 2 (2026-12-10)

A reviewer pushed back on the note. On re-reading, the central claim is wrong
as stated and one corollary overgeneralizes. This file records exactly what is
wrong, what survives, and what the correct open question is. `README.md` is
marked in place rather than silently rewritten.

Nothing here touches the *measurements*: the doubling table, the
mutual-information table, and the conditional null are reproducible from the
committed scripts and stand as recorded. What changes is the inference drawn
from them.

## E1. Theorem 5 is withdrawn (the k-SUM barrier)

Three independent defects, any one of which is fatal.

**(a) Worst-case is not this instance.** The k-SUM conjecture is a worst-case
statement about sets of size `B`. A reduction from *this* factor base yields at
most "if this instance is worst-case-hard, then `T_D >= B^(ceil(m/2)-o(1))`".
Nothing in the note establishes worst-case hardness of the instance, so the
conclusion `T_total >= N^(1/2-o(1))` was never licensed.

**(b) Sidon does not imply hard.** The note used `kappa ≈ 0.97` to license
"near-worst-case". That inference is false. `{2^i}` is Sidon, and 3SUM on it is
trivial: sums have unique binary representations. Small doubling rules out
*collision-based* shortcuts only. It says nothing about algebraic or
representational shortcuts, which are exactly the ones index calculus uses.

**(c) The argument would rule out Gaudry–Diem.** Over `F_{q^n}`, point
decomposition by Weil descent plus Gröbner bases is subexponential in the
regimes Gaudry and Diem establish
(`RESEARCH_ECDLP_STATE_OF_THE_ART.md`, the Gaudry/Diem and Diem-subexponential
entries). A generic k-SUM barrier applies there just as it does over `F_p`, and
it is false there. The reason it fails is that the descended system is
*algebraically* easier than generic k-SUM — which is precisely the phenomenon
the note was trying to explain. So k-SUM is not merely over-stated; it is the
wrong model.

**What replaces it.** Two things, both already in the record:

- the *generic-oracle* floor is closed in the atlas as
  `LEAD-ICE-generic-oracle-arity-cost-floor` (enumerative, MITM and free
  decomposition oracles cannot reach rho at any arity). Theorem 5 was a weaker
  and less careful restatement of that card;
- the *algebraic* case is governed by the Macaulay-rank model of
  `RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md`, which establishes (given two
  bookkeeping hypotheses) that the direct presentation costs `>= c_m r`, and
  states the tower case as an explicit gap with the bar `c < (m-1)/2` on the
  per-attempt cost exponent.

## E2. Corollary 5.1 is withdrawn

"The only Freiman-structured factor base is the exponent-defined one"
generalizes from a single prime-order instance. Counterexamples:

- **subfield subspace bases** over `F_{q^n}`: constructible without any
  logarithm, and the basis of Gaudry–Diem;
- **Frobenius-orbit bases** on Koblitz curves: constructible, and used
  throughout the binary lane;
- **cosets of a subgroup** when the group order is composite (cofactor > 1).

The `kappa` table stands, but only for the five families measured at
`p = 100003`. The claim that a structured base requires the discrete logarithm
is false in general.

## E3. Theorem 1's scope is exact deciders

The proof is correct, but its hypothesis is that the indicator `1_{S_m}`
*factors exactly* through `lambda`. Relation collection does not need an exact
decider: a *filter* that is usually right is enough, and a lossy homomorphic
filter is not excluded by the argument. So the theorem says "no exact
homomorphic test is lossy", not "homomorphic labels are useless".

## E4. Theorem 2's inference was too strong

The measurement stands. The conclusion "no lattice representation" is
contradicted by this repository's own PR #6900, which exhibits a lattice (the
CM order) carrying a genuine Dickman-shaped smoothness statistic. What the
measurement supports is narrower: the x-interval base has no *additive*
structure, so Freiman-type linearization of the *group* sumset is unavailable.
It says nothing about lattice representations coming from the endomorphism
ring.

## E5. Theorem 3 is a remark, not an obstruction

`Hom(E, G_m) = 0` is correct, but smoothness testing is not a group
homomorphism: in `F_p^*` the test factors the representative integer, which is
not a homomorphism either. So "no multiplicative coordinate" does not capture
why sieving works there and not here. The distinction that matters is the
*presentation* of the decomposition system (E1), not the existence of a
multiplicative coordinate.

## E6. Theorem 4 covers full recovery only

A hint that shrinks the search without naming the witness escapes it. "A
certificate cannot be shorter than the witness" holds only for certificates
that *determine* the witness.

## E7. The screen's power was overstated

- **Unconditional.** The estimator's null `p99` is about `5 x 10^-4` bits, so
  the screen rules out labels carrying more than roughly that, not "no
  information".
- **Conditional.** The null `p99` reaches `0.06` bits for the 16-cell
  homomorphic label, so the test only rules out conditional signals above about
  `0.06` bits. "The double exposure carries nothing" should read "no
  conditional signal above `0.06` bits was detected on one instance". The
  battery is 20 pairs; absence of evidence there is not evidence of absence.

## What survives

- The measurements: the doubling table (five families plus the exponent
  control), the mutual-information table, and the conditional null. All
  reproducible from `screen/`.
- Theorem 1, as a statement about exact deciders.
- The benchmark formula `T_D <= N^((m-2)/(2m))/m!`, as a **target** a decoder
  would have to hit — not as a lower bound on anything.
- The leads, with L1 and L7 re-pointed at the Macaulay-rank model.

## The correct open question

Not "is there a representation", and not "is k-SUM hard". It is:

> does the descended decomposition system over `F_p` admit a presentation whose
> solving-degree slope gives a per-attempt cost exponent `c < (m-1)/2`?

That is `RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md` section 5 and
`LEAD-ICP-pkm-tower-algebraic-oracle`. A positive answer is a real attack; a
negative answer is the real barrier. The doubling and information measurements
in this directory are diagnostics for *candidate presentations*, not evidence
for or against that question.
