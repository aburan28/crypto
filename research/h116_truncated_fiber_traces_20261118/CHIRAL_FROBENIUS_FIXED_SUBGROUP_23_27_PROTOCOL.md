# H116 reciprocal fixed-subgroup class-23/27 protocol

Protocol ID: `H116-CHIRAL-FROBENIUS-FIXED-SUBGROUP-23-27-006`

Filed after the replay-qualified class-`28/32` twist screen returned
`CALIBRATED_NONEXACT` and before any class-`23/27` field scorer or scalar
outcome was read. The compatible collision and its order were fixed by
Protocols 003--005. [pcc:unverified]

## Question

On the unchanged eight ordered marked source/dual fibers, does the reciprocal
pair of Frobenius fixed and anti-fixed subgroup sizes distinguish compatible
affine classes `23/27`, and does that class bit predict canonical scalar parity
beyond both signature membership and a coverage-preserving misalignment
placebo?

This is the next frozen collision, not a fit to the outcomes of Protocol 005.
Its new statistical control preserves the candidate's coverage and class-bit
balance while breaking only the alignment between class bit and target.

## Sources checked and novelty boundary

The shared research-KB wrapper was attempted on 2026-11-30 with exact
mechanism, negative-result, ECDLP-application, and adjacent arboreal queries,
but no `research-kb` executable was available. The fallback review checked:

- Protocol 003's complete rational-two-torsion compatibility census;
- Protocols 004 and 005 and their replay-qualified evidence;
- Jones--Rouse, [Galois theory of iterated
  endomorphisms](https://arxiv.org/abs/0706.2384), for the torsion-translation
  semidirect product and Frobenius fixed-point interpretation;
- Cerchia--Rouse, [Uniform bounds on the image of arboreal Galois
  representations](https://arxiv.org/abs/1909.07468), for the finite-level
  `Z_l^2 semidirect GL_2(Z_l)` representation; and
- Galbraith--Lin--Scott, [Endomorphisms for faster elliptic curve
  cryptography on a large class of curves](https://eprint.iacr.org/2008/194),
  and Costello--Smith, [Montgomery curves and their
  arithmetic](https://eprint.iacr.org/2018/882), for finite-field twists and
  the Frobenius sign change. [pcc:unverified]

These sources establish the ingredients. Four scoped web searches did not
locate the particular experiment below: select the frozen compatible
class-`23/27` collision by reciprocal rational `E[4]` counts, then compare its
scalar-label association with a covered-bit cyclic placebo. This search
receipt is neither a proof of novelty nor a priority claim. [pcc:unverified]

## Frozen predecessors

The implementation must reject unless these tracked bytes match exactly:

```text
29e2fd5596ce3ed8e93933161e05b92229cd3065a892bc8ee59d6265f6fa2d99  COHORT_V2.json
a18f7b60cff7a038263ad0e1c7b68d8fe9e8fc3caf8845361be1c1f269330c6b  CHIRAL_FROBENIUS_AFFINE_TORSOR_RESULT.json
aeccf0e6dde5442811bb4c31d52ca67ca0637fd2807e574b521d9269f0882578  evidence/h116-r2t-46360683864/result.json
57b59c581775b9086b5d04b42a24d46e381acfc48121fd4942a4dbeea9d65a0d  evidence/h116-affine-class-46370817790/result.json
b84339c3e3602aa5030e2f06fc45077aac42b3f2d34b73098b2aa6f709eaca15  evidence/h116-twist-anti-fixed-46385827818/result.json
```

The seed and stream contract is frozen separately in
[`CHIRAL_FROBENIUS_FIXED_SUBGROUP_23_27_SEEDS.json`](CHIRAL_FROBENIUS_FIXED_SUBGROUP_23_27_SEEDS.json).
Its SHA-256 is
`38bdcd785643a5fc247513de30d2c31533489d5910ef83f4865fc756d8392c65`;
the source gate must pin it exactly.

## Label-free finite-group candidate

Reconstruct the complete `AGL(2,Z/4)` census and the Protocol 003
rational-two-torsion compatibility table before opening the field cohort. In
the compatible signature

```text
full=4x4|parents=q2[4x2];q2[4x2]
```

the table leaves classes `23`, `27`, and `30`. Condition on linear trace `2`
and determinant `1` modulo four. This removes class `30` and leaves exactly

```text
class 23: M=[[1,0],[2,1]], c=[0,1]
class 27: M=[[1,2],[2,1]], c=[0,1].
```

Exhaustive enumeration of `(Z/4)^2` must reproduce

```text
             |ker(M-I)|  |ker(M+I)|
class 23          8            4
class 27          4            8.
```

Both affine maps have zero fixed points on the marked sixteen-point torsor, so
the already frozen cycle/parent signature does not distinguish them. No scalar
label may enter this census, class selection, or tie break.

## Locked field population and reciprocal selector

Reuse `COHORT_V2.json`, the target order, and the eight ordered marked
source/dual fibers byte for byte. For every admitted model

```text
E: y^2 = x^3 + A*x^2 + B*x,  T=(0,0),
```

choose the least integer `d >= 2` with `(d/p)=-1` and form the same canonical
twist as Protocol 005:

```text
E^d: y^2 = x^3 + d*A*x^2 + d^2*B*x.
```

A marked fiber enters the candidate only when all gates hold:

1. its lossless signature is the frozen `q2[4x2];q2[4x2]` signature;
2. the complete compatibility table leaves `23/27/30`;
3. its curve trace is `2 mod 4` and `p=1 mod 4`, hence determinant `1`;
4. direct duplication gives four rational points in `E[2]`; and
5. the paired rational four-torsion counts are exactly `(8,4)` or `(4,8)` on
   `(E,E^d)`.

Define the candidate bit

```text
0  for (|E(F_p)[4]|, |E^d(F_p)[4]|) = (8,4)  (class 23),
1  for (|E(F_p)[4]|, |E^d(F_p)[4]|) = (4,8)  (class 27),
-1 otherwise.
```

The twist count is a reciprocal consistency check, not an additional rule.
The producer must fail closed on `(8,8)`, `(4,4)`, any other count, or any
ordinary/twist method disagreement.

## Frozen rules and controls

For each of the eight ordered features, test the candidate bit and its
complement, giving 16 rules in fixed order. Score only nonabstaining targets.
Select by `(2M-C)^2/C`, then coverage, then smaller feature index, then smaller
polarity. Report every feature/polarity cell, total exact rules, and
covered-exact rules.

Two controls are frozen:

1. **Signature control.** On the identical candidate coverage, erase the
   `E[4]` distinction and use a constant bit. This preserves comparability
   with Protocols 004 and 005.
2. **Covered-bit cyclic placebo.** For each curve and ordered feature, keep
   abstentions fixed, collect candidate bits at covered targets in target
   order, and rotate only those bits by the nonzero offset derived in the seed
   manifest. This preserves the exact coverage positions and class-bit
   marginal while breaking target alignment without reading scalar labels.

Test both polarities of all eight ordered control features. Use the same rule
order and tie break in all three arms.

## Frozen randomness and statistics

Run exactly 4,096 deterministic within-curve scalar-parity shuffles. In every
replicate, reselect independently across all 16 candidate rules, all 16
signature-control rules, and all 16 placebo rules using the same shuffled
label vector. Report coverage, matches, binary excess, `(2M-C)^2/C`,
exceedances, and `(1+exceedances)/4097` for each arm.

The seed manifest fixes a 256-bit master seed, SHA-256 child-stream derivation,
SplitMix64, Fisher--Yates order, placebo offsets, and a complete
`seed-streams.tsv` receipt. The producer and verifier must reject duplicate or
missing logical stream identities. A deterministic replay checks transport;
it is not a fresh-seed replication.

## Producer, verifier, and mutation obligations

The native producer and separately written verifier must reject unless:

1. all predecessor hashes, 1,520 targets, and 11,984 admitted marked models
   match the frozen evidence;
2. every marked curve is nonsingular and has rational `T=(0,0)`;
3. direct point enumeration agrees with character-sum point counts on `E` and
   `E^d`, with `#E + #E^d = 2p+2` and opposite traces;
4. repeated group addition and independent fourth-division-polynomial gcds
   agree on both rational `E[4]` counts;
5. a separately constructed `F_(p^2)` twist isomorphism checks the equation
   and Frobenius sign on every classification-relevant twist point;
6. the complete compatibility lookup leaves only `23/27` after signature,
   trace, determinant, and rational-two-torsion gates;
7. exhaustive finite-module counts are `8/4` and reciprocal `4/8` exactly;
8. both affine representatives have zero fixed points on their sixteen-point
   torsors and retain the same frozen quotient-decorated signature;
9. the seed-stream receipt, placebo rotations, all rule cells, family-wise
   reselection, and result serialization are independently recomputed;
10. planted candidate fixtures are exact, the signature control cannot
    distinguish the classes, and the placebo preserves coverage and bit
    marginals; and
11. two producer/result/ledger/seed-receipt tuples plus one verifier are
    byte-identical, followed by a third tuple and second verifier in a separate
    replay job.

At minimum, mutations changing one ordinary `E[4]` count, one twist `E[4]`
count, and one placebo offset must each be rejected by the independent
verifier. Preserve their stderr and exit status.

## Formal obligations

Lean must prove the four concrete finite-module endpoints [pcc:unverified]

```text
|ker([[1,0],[2,1]] - I)| = 8,
|ker([[1,2],[2,1]] - I)| = 4,
|ker([[1,0],[2,1]] + I)| = 4,
|ker([[1,2],[2,1]] + I)| = 8,
```

the absence of affine fixed points for both displayed translation vectors,
and a conditional selector theorem from the supplied compatible table and
paired-count hypotheses. The formal layer does not claim that the Rust model
is elliptic Frobenius.

## Decision rule and evidence boundary

- A total exact rule advances to a separately frozen out-of-sample curve
  cohort and typed scalar-recursion obligation.
- A covered-exact partial rule preserves its coverage locus and requires a
  separately frozen completion rule.
- Otherwise preserve the calibrated result without fitting a replacement to
  these labels and return to the ordered lead queue.

This experiment measures a fixed-level torsion classifier on small public toy
curves. The implementation must report exact point, torsion, sign, seed, and
shuffle operation counts. Generic construction, scalar recovery, an
asymptotic runtime, or a speed comparison are outside this protocol.
[pcc:unverified]
