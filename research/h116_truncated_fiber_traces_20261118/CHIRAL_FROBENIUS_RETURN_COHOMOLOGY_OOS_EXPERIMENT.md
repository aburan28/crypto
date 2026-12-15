# H116 rational-subgroup Frobenius return-cohomology OOS experiment

Protocol: `H116-CHIRAL-FROBENIUS-RETURN-COHOMOLOGY-OOS-007`

Corrected source-freeze commit: `3c549dfba70cff51a4a893931e3e37e301fa7768`

Disposition: **`RATIONAL_SUBGROUP_RETURN_CLASS_TRIVIAL`**

Evidence status: `[pcc:unverified]`

## Qualified result

The canonical return class is zero in all 11,152 frozen candidate cells: four
different-`j`, odd-prime-order OOS curves, every one of their 1,394 nonzero
rational coordinate targets, and all eight levels `2^1..2^8`. Every cell has
exactly one rational division point. The two frozen maps from the singleton
output alphabet to scalar parity each match 5,576/11,152; neither is exact.

The exact corrected result SHA-256 is
`396f9e651c865f815c89989af0a688885b5c84d354c077289f58a39766ece6bb`.
Two producer outputs are byte-identical. Two executions of the separately
structured verifier pass, each using 4,396,352 repeated-addition steps.

## Frozen controls

The exhaustive even-order control scans 328 nonsingular curves over
`p in {5,7,11,13}` and every rational point at levels `2^1..2^4`. Among its
15,840 cells, 9,326 have a rational preimage and zero class; 6,514 have no
rational preimage and nonzero class. Thus the same fixed-point criterion
distinguishes both outcomes when the coprime-division premise is removed.

Both frozen `AGL(2,Z/4)` class-23/27 representatives have zero fixed points.
The verifier rejects all three mutations with exit 1:

```text
inverse u -> u+1:          row inverse mismatch
unique count 1 -> 0:       curve-level counts mismatch
control class flip:        control probe class mismatch
```

## Formal result

`H116ReturnPhase.certifiedDivisionPoint` proves from
`m*u=1+k*r` and `[r]Q=0` that `[m]([u]Q)=Q`.
`H116ReturnPhase.rationalSubgroup_returnCocycle_isCoboundary` then proves
[pcc:unverified] that
if Frobenius fixes `Q`, it fixes this rational division point `R`, and every
other division lift `beta` has return displacement

```text
Frob(beta)-beta = Frob(beta-R)-(beta-R).
```

Therefore the canonical class in the cokernel of `Frob-I` is zero. The
focused pinned-Mathlib build completes 1,290 jobs; the two new declarations
contain only standard kernel axioms and no `sorryAx`, custom axiom or
`native_decide`.

## Exact cost boundary

Across 11,152 cells, known-scalar construction of the frozen coordinate
inputs is separated from the coordinate-only evaluator:

| component | field additions | field multiplications | inversions | point additions | scalar bits |
|---|---:|---:|---:|---:|---:|
| input construction | 655,680 | 1,993,688 | 109,280 | 120,432 | 85,056 |
| coordinate-only evaluator | 1,727,776 | 5,310,390 | 286,104 | 330,712 | 257,706 |
| independent division maps | 301,104 | 962,856 | 50,184 | 61,512 | 61,512 |
| even-order control | 195,696 | 407,648 | 30,980 | 55,440 | 55,440 |

Setup uses 5,966 field additions, 643,639 multiplications, 39 inversions, 47
point additions and 632,932 enumerated pairs. No wall-time comparison was
admitted.

## Corrected-source boundary

The first pushed source produced a byte-identical, independently replayed
scientific result at SHA-256
`34fbd64ceff6eebfc4152bb604e15f5c3e68b216a1f5dabf819723637844c296`,
but it is contract-unqualified: target construction was charged inside the
evaluator bucket and the producer did not parse its serialized coordinates
back. Erratum `H116-RETURN-COHOMOLOGY-SOURCE-ERRATUM-001` changed only that
cost partition and added exact round trips before the qualified rerun. Every
scientific field, all 32 coordinate digests and the total operation ledger
remain identical.

## Interpretation and next lead

The theorem closes the direct canonical return-cohomology family under the
stated rational, finite, odd-order and coprime-division hypotheses, not every
return-phase construction. The distinct next lead is a relative holonomy on a
non-rational Frobenius orbit or simultaneous extension-field orbit invariant,
where the rational point `[2^-s]Q` does not annihilate the relative class.

This result supplies no scalar recovery, generic ECDLP algorithm,
subexponential runtime or speed improvement. The exact evidence is under
`evidence/h116-return-cohomology-oos-20261211/`, and the inspected visual
report is under `reports/run-20261211T0603Z/`. [pcc:unverified]
