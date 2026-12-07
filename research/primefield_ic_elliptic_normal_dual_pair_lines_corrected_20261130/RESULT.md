# Protocol 012 result: exact corrected locator, pair dominated

Status: `[pcc:unverified]`

Frozen decision: `DUAL_PAIR_LINE_EXACT_BUT_PAIR_DOMINATED`.

## Outcome

The corrected `F(-T)=0` row recovered the exact generic witness set in all 22
frozen cells: 2,390/2,390 witnesses, with no duplicate recovery and no
rank-one fallback. Every nonempty true witness had corrected-row rank at most
three. All 11 planted elliptic sources and all 11 planted random-projective
sections replayed.

The full Protocol-011 `F(T)=0` orientation control produced 2,390 qualifying
collision buckets but recovered 0/2,390 exact witnesses. Every nonempty true
witness had control-row rank four. Thus the sign correction changes the
collision parameters from false elliptic candidates into the exact witness
set on this panel; it does not change the locator's work.

## Frozen controls and costs

- Candidate and orientation control each generated 4,508 distinct pair-lines
  and made 606,456 line-point visits.
- The generic pair-sum control charged 4,508 pair additions. In every one of
  the 20 nonempty cells, the candidate therefore paid an additional factor
  `p+1` in line-point visits over the same pair count.
- The candidate produced 544,704 distinct projective parameter buckets and
  2,390 qualifying buckets. Exact replay used 2,390 trials, all hits.
- All ten OOS cells used fewer visits than complete `P^3(F_p)` enumeration.
  Their exact visit/section ratios were `30/841`, `240/841`, `210/16381`,
  `110/29041`, and `225/29041`, each repeated across fresh/planted arms.
- Both 63,748-byte producer outputs are byte-identical at SHA-256
  `cc6eaacb4d46abb0d880133438dca966291652af11c37d5605e53157f00063c8`.

The independent verifier rebuilt all 22 factor bases and targets, enumerated
every four-subset ground truth directly, independently derived both row
orientations, rebuilt every projective line and random control, and recomputed
the decision. It rejected mutations to the target, corrected row, control
row, witness hash, candidate line count, control recovery count, planted
random recovery, and decision. Its receipt SHA-256 is
`17342d207ee0fd858a68e36ec474472e483a96d0bbbdf17b55594bc52977b383`.

## Interpretation boundary

This establishes a finite exactness result for the corrected dual-incidence
representation and cleanly validates the divisor sign on the frozen panel.
It does not establish a faster component: the implementation explicitly
creates the same 4,508 pairs as the generic control and then enumerates every
one of the `p+1` points on each pair-line. It is not a subquadratic,
subexponential, or end-to-end ECDLP algorithm.

Lean checks the two elimination identities, their algebraic difference,
projective scaling, and abstract pair-line parameter soundness. It does not
formalize the Riemann--Roch bridge, the finite locator implementation, the
measured witness sets, or runtime.

## Successor obligation

Preserve this exact corrected row and seek the same rank-three four-circuits
without scanning pair-lines. The next falsifiable mechanism is a Klein-quadric
or exterior-algebra locator: encode each point pair by its Pluecker bivector,
use the bilinear Klein incidence equation to locate complementary pair spans,
and compare a frozen batched polar-query implementation with both this exact
locator and generic pair-sum. Any successor must charge pair construction,
query preprocessing, candidate joins, and exact replay and must retain the
wrong-orientation and random controls.
