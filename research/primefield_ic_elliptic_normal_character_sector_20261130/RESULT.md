# Character-neutral quartic sector result

Protocol: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-CHARACTER-009`

Decision: `CHARACTER_NEUTRAL_COVERAGE`

Source and Lean freeze: `2b92a95f15`

## Construction

Choose the least element `zeta` of exact order `n` in `F_p`. The candidate
quartics have four distinct roots `zeta^i,zeta^j,zeta^k,zeta^l` whose
exponents sum to zero modulo `n`, so their root product is one. The matched
control uses exponent-sum coset 1 at `n=5` and coset 2 at `n=10`. The frozen
cosets contain equal numbers of four-subsets: 1 and 22 respectively.

The generator does not enumerate all four-subsets. It visits triples
`i<j<k`, computes `l=c-i-j-k mod n`, and retains the tuple only when `k<l<n`.
Each quartic then enters the unchanged Protocol-005 triangular norm inverse
and exact point-witness replay.

## Exact results

Both 45,217-byte outputs have SHA-256
`163e132624ebf8ae40d6043afbe91fabcac2be41ce21268141e752aa28390244`.

| p | n | arm | complete witnesses | product one | control coset |
|---:|---:|:---|---:|---:|---:|
| 31 | 5 | fresh | 3 | 2 | 1 |
| 31 | 5 | planted | 4 | 0 | 0 |
| 31 | 10 | fresh | 41 | 6 | 3 |
| 31 | 10 | planted | 55 | 3 | 7 |
| 61 | 5 | fresh | 0 | 0 | 0 |
| 61 | 5 | planted | 3 | 1 | 0 |
| 61 | 10 | fresh | 45 | 4 | 2 |
| 61 | 10 | planted | 45 | 2 | 3 |
| 101 | 5 | fresh | 0 | 0 | 0 |
| 101 | 5 | planted | 1 | 0 | 1 |
| 101 | 10 | fresh | 26 | 1 | 2 |
| 101 | 10 | planted | 32 | 4 | 6 |
| **total** |  |  | **255** | **23** | **25** |

The product-one candidate recalls 23/255 witnesses across 8/12 targets. The
matched nonzero coset recalls 25/255 across the same 8 targets. Both have zero
false positives. Their recovered sets are disjoint because the underlying root
product cosets are disjoint. Candidate and control each recover one planted
witness in six planted cells, on different `n=5` targets.

Each arm evaluates 138 quartics, makes 780 triple attempts, and performs 8,878
inverse trials. Complete quartic inversion on the same cells uses 1,290
quartics and 82,990 trials, an exact inverse-trial ratio of
9.347826086956522. The broader sector raises candidate recall from Protocol
008's 7 to 23 while evaluating more quartics; the matched control remains the
proper comparison for the character-neutral constraint.

## Independent verification and Lean proof

The separate verifier reconstructs every primitive root, exponent coset,
quartic, inverse section, witness, aggregate, and decision. Its receipt has
SHA-256 `baf11d10eb00695688599a26b6a0527489d9666b8c93749a7c9c5235bc4fafc0`.
It rejects all eight frozen mutations.

Lean 4.34.1 with Mathlib revision `d13f23b...` checks:

- soundness of the fourth-exponent completion;
- completeness and uniqueness of that completion;
- equivalence between valid increasing tuples and emitted tuples;
- exact frozen coset sizes 1, 1, 22, and 22.

The axiom report contains `propext`, `Classical.choice`, and `Quot.sound`, and
does not contain `sorryAx`. These theorems certify the generator boundary, not
the empirical yield. [pcc:unverified]

## Interpretation and scope

The result meets the frozen coverage rule but not strict separation: 23 does
not exceed 25. No alternative coset is fit after seeing outcomes. The direct
generator reduces quartic candidates by one character coordinate, from a
complete `Theta(n^4)` family to a fixed-coset `Theta(n^3)` family, while this
panel leaves the per-coset witness yield empirically comparable to its matched
control. [pcc:unverified]

This remains an incomplete relation sector on small toy curves. It does not
establish complete descent, scalar recovery, or a generic prime-field ECDLP
runtime bound.

## Sources checked

- Frozen Protocols 004, 005, 008, and 009 in this repository.
- McGuire--Mueller, [ePrint 2017/1262](https://eprint.iacr.org/2017/1262),
  Sections 2--3.
- Faugere--Huot--Joux--Renault--Vitse,
  [*Symmetrized Summation Polynomials*](https://www.iacr.org/archive/eurocrypt2014/84410158/84410158.pdf),
  Sections 2--4.
- Semaev, ePrint 2004/031, through the predecessor review; direct retrieval was
  unavailable in this session.

The research KB was unavailable. No exact prior product-coset experiment was
found in the fallback searches; this is not a novelty claim.
