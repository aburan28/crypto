# H117 quadratic trace-fiber relative-holonomy OOS experiment

Protocol: `H117-QUADRATIC-TRACE-FIBER-RELATIVE-HOLONOMY-OOS-001`

Disposition: **calibrated nonexact, with a negation obstruction for the frozen
candidate**. The coefficient-major selector chose a non-rational point on
1,384 of 1,394 targets, but its holonomy x-character matched scalar parity on
exactly 697 targets. [pcc:unverified]

## Requested scope and evidence

| Requirement | Evidence and status |
| --- | --- |
| New non-rational extension-field experiment | Complete on all 1,394 nonzero targets of the four untouched formal-scalar OOS curves |
| Pre-data coordinate-only candidate | Frozen in commit `72f43922c0`; source gate `fe442866f2`; accounting erratum `8c1e2d763d` |
| Rational and non-rational controls | Exactly one rational point in every trace fiber; 1,384 selected non-rational points; complete holonomy spectrum constant per curve |
| Same-population controls and calibration | Rational section, lambda-two rescaling, cyclic placebo, planted scorer and 4,096 within-curve shuffles all executed |
| Independent replay and mutations | Two byte-identical producers; two independent verifier passes; selected-point, bit and spectrum mutations rejected |
| Formal proof | Six H117 Lean theorems audited with zero failing and zero trusted declarations |
| Scalar decoder or complexity result | Not established; the frozen candidate is exactly half correct and its evaluator enumerates a theta-`p` trace fiber per query |

## Observed result

The primary, rescaled and cyclic-placebo arms all score identically:

| Arm | Matches / targets | Best polarity | Shuffle exceedances | Empirical p |
| --- | ---: | ---: | ---: | ---: |
| Coefficient-major section | 697 / 1,394 | 0 | 4,096 / 4,096 | 1 |
| Lambda-two rescaled model | 697 / 1,394 | 0 | 4,096 / 4,096 | 1 |
| Label-blind cyclic placebo | 697 / 1,394 | 0 | 4,096 / 4,096 | 1 |
| Rational section | 697 / 1,394 | 0 or 1 | not reselected | descriptive control |
| Planted scorer | 1,394 / 1,394 | fixed | not calibrated | required positive control |

Every curve is exactly half correct: `98/196`, `128/256`, `198/396` and
`273/546`. The complete holonomy spectrum was reconstructed and matched its
curve digest on all 1,394 targets. Anti-fixed subgroup orders were
`227, 227, 467, 629`, exactly `p+1+trace(E)`.

Coordinate rescaling changes the selected point frequently: the transformed
selector is the image of the primary selector on only 246/1,394 targets. The
final character bit is nevertheless equal on 972/1,394 targets. This confirms
the protocol's representation-dependence warning and does not rescue the
candidate. [pcc:unverified]

## Why exact half occurs

For every measured target pair `Q=[d]G` and `-Q=[r-d]G`, the producer ledger
shows

```text
s(-Q) = -s(Q),
h(-Q) = -h(Q),
x(h(-Q)) = x(h(Q)).
```

The frozen candidate bit is therefore invariant under `Q -> -Q`. Because `r`
is odd, `d` and `r-d` have opposite parity. Each pair contributes exactly one
correct and one incorrect label, forcing 697/1,394 independently of the
observed bit distribution. The same ledger check has zero mismatches for both
the primary and rescaled selectors. [pcc:unverified]

Lean theorem
`negEquivariantHolonomy_binaryDecoder_pair_failure` establishes the general
conditional obstruction: any negation-equivariant holonomy followed by a
negation-invariant character fails on at least one member of every odd-order
scalar pair. The formal theorem leaves the concrete selector hypothesis
explicit; the Rust ledger verifies that hypothesis for all measured targets.
It does not rule out signed holonomy data or a selector that breaks negation
equivariance. [pcc:unverified]

## Exact cost ledger

Setup for the four original and four rescaled models used 1,898,796 enumerated
pairs, 4,304,009 quadratic-field multiplications, 1,425,877 quadratic-field
inversions, 1,432,053 point additions and 4,670 doublings. Input generation
used 5,816 point additions, 9,238 doublings and 10,632 scalar bits.

The coordinate-only query stage across 1,394 targets used:

```text
104,423,438  base-field additions
188,558,772  base-field multiplications
  5,085,830  base-field / quadratic-field inversions
 30,520,582  quadratic-field additions
 19,148,222  quadratic-field multiplications
  5,065,290  point additions
  1,295,052  point doublings
  1,261,940  selector comparisons
```

This is an exhaustive small-field experiment, not a generic efficient
evaluator: enumerating every anti-fixed point costs theta-`p` setup, and the
frozen section scans the full theta-`p` fiber per target. No subexponential or
end-to-end ECDLP runtime follows. [pcc:unverified]

Statistics accounting records 17,139,230 label comparisons, 12,301 polarity
comparisons, 5,693,440 Fisher--Yates swaps and 16,388 seed derivations. Each
independent verifier used exactly 843,902 repeated-addition steps.

## Reproducibility and retained failure

The corrected producer generated two byte-identical result/ledger/seed
triples. Two verifier runs independently rebuilt all curves, trace fibers,
selectors, holonomies, scores and seed streams. The three frozen mutations
were rejected as `selected tuple mismatch`, `candidate bit mismatch` and
`complete-fiber digest mismatch`.

The first post-gate run is retained separately rather than overwritten. Its
scientific fields and arithmetic costs are identical, but it omitted scaled
selected coordinates and a separate statistics-cost bucket; it is therefore
unqualified. The versioned source erratum records the exact repair.

Qualified hashes:

```text
6f29215946e543483339c52a8227b77416f6cf584d58ed1552002fb9c94ddfa6  result.json
9f9c79cad3817fecab631dca32ac876d96f06f44b4ada66cd5c0ee08c0aec6ba  xz -dc ledger.tsv.xz
1f2169f3da7279580cd117d9cdc64ef6f96a4b5d1393b007dfaca196db4c5b9b  xz -dc seed-streams.tsv.xz
5e4640838e3c169a8ab0cdf5b2dc47a64a4cdc10bde3a0eb0503266fe9bf90e7  unqualified-result.json
19ee0c34beef9d08b7db0201556a1ebab9f476719634fa4412b8781f2906d36f  xz -dc unqualified-ledger.tsv.xz
```

The tracked package is under
[`evidence/h117-quadratic-trace-holonomy-local-20261211/`](evidence/h117-quadratic-trace-holonomy-local-20261211/).
Its `SHA256SUMS` covers the compressed ledgers, results, verifier receipt,
mutation rejections and Lean audit. This is local producer evidence on an
unmerged branch, not signed PCC or external execution verification.
[pcc:unverified]

## Interpretation and next experiment

This experiment closes the frozen quadratic x-character of a
negation-equivariant trace-fiber section as a scalar-parity decoder on the
measured population. It does not close relative holonomy itself. The next
distinct test must retain sign information erased by x, for example a
Frobenius-anti-invariant y-coefficient paired with an odd character or an
oriented two-target construction whose selector is not equivariant under
negation. That successor requires a new protocol and controls before reading
labels; none is fitted here.

No `PCC-*` claim, ECDLP recovery, generic algorithm, subexponential runtime or
speed improvement is asserted. [pcc:unverified]
