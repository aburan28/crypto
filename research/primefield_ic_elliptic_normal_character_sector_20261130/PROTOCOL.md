# Character-neutral quartic sector protocol

Protocol ID: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-CHARACTER-009`

Status: frozen before implementation output. [pcc:unverified]

## Question

On the unchanged Protocol-004 toy cells, can the multiplicative-character
constraint that four root-of-unity abscissae have product one define a broader
exact relation sector than Protocol 008 while avoiding complete quartic
enumeration?

This is a sector/coverage experiment. It is not a complete locator.

## Frozen construction

For each `n` in `{5,10}`, let `zeta` be the least element of exact order `n`
in `F_p`. Represent `mu_n` by exponents `0,...,n-1`.

- Candidate coset: distinct exponents `i<j<k<l` with
  `i+j+k+l = 0 mod n`, equivalently root product one.
- Matched control coset: exponent sum `1 mod 5` when `n=5`, and exponent sum
  `2 mod 10` when `n=10`. These are nonzero cosets with exactly the same
  number of four-subsets as the candidate: 1 at `n=5` and 22 at `n=10`.
- Generate a coset directly by enumerating triples `i<j<k`, computing
  `l = c-i-j-k mod n`, and retaining the tuple only when `k<l<n`. Do not
  enumerate all four-subsets and filter them in the candidate producer.
- Convert each exponent tuple to four roots, form its monic quartic, apply
  Protocol 005's exact normalized triangular inverse, and replay recovered
  point witnesses against the unchanged coordinate-derived target.

The complete `C(n,4)` quartics and the generic 2+2 point-witness set are exact
controls. Protocol 008's reciprocal-sector result is a predecessor comparison,
not a fitted threshold.

## Cells and custody

Use `(p,a,b)=(31,5,10),(61,6,29),(101,8,15)`, `n=5,10`, and the frozen
`fresh` and `planted` targets from Protocol 004: 12 cells. Reuse its target
seed derivation exactly. No new random stream is required.

Record the primitive root, target seed, target, planted IDs, candidate/control
cosets, triple attempts, quartic rows, inverse trials, sections, certificates,
generic set, and exact hashes. A target, coset, fixture, or threshold may not
be replaced after output.

## Metrics and controls

- Candidate and control target-level and witness-level recall.
- Candidate and control false positives and planted-witness recovery.
- Candidate/control overlap and discordant witness membership.
- Quartics evaluated, triple attempts, inverse trials, representation hits,
  and complete-quartic counts.
- Byte-identical A/A replay.
- A separately structured verifier that independently reconstructs primitive
  roots, exponent cosets, quartics, inverse sections, witnesses, aggregates,
  and the decision.
- Mutations of target, primitive root, coset, quartic, section, witness,
  control hash, and decision; all eight must be rejected.

## Lean obligations

Before the result is closed, kernel-check:

1. in `ZMod n`, the computed fourth exponent `c-i-j-k` makes the four-exponent
   sum equal `c`;
2. the direct triple generator is sound and complete for strictly increasing
   four-exponent tuples;
3. finite counts are 1 for each frozen `n=5` coset and 22 for both frozen
   `n=10` even cosets.

These lemmas certify the sector generator only. They do not certify witness
yield or an asymptotic ECDLP bound. [pcc:unverified]

## Frozen interpretation

- `CHARACTER_NEUTRAL_SEPARATION`: valid custody, zero false positives,
  nonzero candidate recall, and strictly greater candidate witness recall than
  the matched nontrivial coset.
- `CHARACTER_NEUTRAL_COVERAGE`: valid custody, zero false positives, nonzero
  candidate recall, but no strict witness-recall separation from the control.
- `CHARACTER_NEUTRAL_EMPTY`: valid custody, zero false positives, and zero
  candidate recall.
- `INVALID`: any custody, replay, verifier, mutation, or correctness failure.

No label promotes this sector to complete target descent, scalar recovery, or
a generic-prime-field asymptotic claim. [pcc:unverified]

## Sources checked

- Protocols 004, 005, and 008 and their exact result artifacts.
- McGuire--Mueller, *A New Index Calculus Algorithm for the Elliptic Curve
  Discrete Logarithm Problem and Summation Polynomial Evaluation*, ePrint
  2017/1262, especially Sections 2--3 on prime-field factor bases and direct
  multiset evaluation.
- Faugere--Huot--Joux--Renault--Vitse, *Symmetrized Summation Polynomials*,
  EUROCRYPT 2014, Sections 2--4 on torsion-translation equivariance.
- Semaev, ePrint 2004/031, through the previously read and pinned predecessor
  review; direct retrieval returned HTTP 403 in this session.

The research KB and wrapper were unavailable. Exact repository and primary
paper searches did not locate this product-coset sector/control experiment;
that evidence gap is not a novelty claim.
