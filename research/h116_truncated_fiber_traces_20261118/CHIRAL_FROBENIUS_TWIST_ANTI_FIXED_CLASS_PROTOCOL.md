# H116 quadratic-twist anti-fixed affine-class protocol

Protocol ID: `H116-CHIRAL-FROBENIUS-TWIST-ANTI-FIXED-005`

Filed after the replay-qualified class-`16/25` finite-field screen returned
`CALIBRATED_NONEXACT` and before executing a twist classifier or reading its
scalar-parity outcomes. The pair order is the unchanged successor order from
Protocol 004. [pcc:unverified]

## Question

On the same eight ordered marked source/dual fibers, can the Frobenius
anti-fixed subgroup on `E[4]` distinguish exact affine classes `28/32`, and
does that class bit predict canonical scalar parity beyond membership in their
shared quotient-decorated signature?

This is a different observable from Protocol 004. The earlier screen counted
`ker(M-I)=E(F_p)[4]`. This screen counts `ker(M+I)`, realized as rational
four-torsion on a canonical quadratic twist.

## Prior-art and novelty boundary

The ingredients are not new. Quadratic twisting over finite fields, the trace
sign change, and twist-derived endomorphisms are standard; see the explicit
finite-field discussion in [Galbraith--Lin--Scott](https://eprint.iacr.org/2008/194)
and the twist/Frobenius treatment in
[Costello--Smith](https://eprint.iacr.org/2018/882). Affine or arboreal Galois
representations attached to division preimages are also established in
[Jones--Rouse](https://arxiv.org/abs/0706.2384),
[Cerchia--Rouse](https://arxiv.org/abs/1909.07468), and
[Liang--Rouse](https://arxiv.org/abs/1810.10583).

A 2026-11-30 search of arXiv and the IACR ePrint archive for combinations of
quadratic twist, rational torsion, affine/arboreal Frobenius, and elliptic-curve
discrete logarithms did not locate the particular proposal tested here: use a
canonical twist's rational `E[4]` count to resolve the frozen affine classes
`28/32`, then test that class bit against scalar parity. This is a scoped search
result, not a proof of novelty or priority. The experiment must therefore be
described as a candidate assembled from known mathematics. [pcc:unverified]

## Frozen finite-group candidate

Reconstruct the complete `AGL(2,Z/4)` census and the rational-two-torsion
compatibility table before touching the field cohort. Under the signature

```text
full=2x8|parents=q2[2x4];q2[2x4]
```

condition on linear trace `2` and determinant `1` modulo four. This excludes
class 18 and leaves exactly

```text
class 28: M=[[1,2],[2,1]], c=[1,1]
class 32: M=[[3,0],[0,3]], c=[0,1].
```

Both have `|ker(M-I)|=4`. Exhaustive module enumeration must reproduce

```text
|ker(M+I)| = 8   for class 28,
|ker(M+I)| = 16  for class 32.
```

No scalar label may enter this finite-group table or its class selection.

## Locked field population and twist

Reuse [`COHORT_V2.json`](COHORT_V2.json), the target order and the eight
ordered marked source/dual models byte for byte. For each admitted model

```text
E: y^2 = x^3 + A*x^2 + B*x,
```

choose the least integer `d >= 2` with Legendre symbol `(d/p)=-1` and construct
the canonical quadratic twist

```text
E^d: y^2 = x^3 + d*A*x^2 + d^2*B*x.
```

Over `F_(p^2)` the map `(x,y) -> (d*x,d^(3/2)*y)` identifies the two curves;
its Galois sign changes Frobenius from `M` to `-M`. Consequently
`E^d(F_p)[4]=ker(M+I)`. The implementation must check the displayed equation
and the sign action explicitly; a representation change alone is not evidence
of easier scalar recovery.

## Exact candidate and control

A marked fiber enters the candidate only when all of these gates hold:

1. its lossless signature is the frozen `q2[2x4];q2[2x4]` signature;
2. its curve trace is `2 mod 4` and `p=1 mod 4`;
3. direct enumeration gives `|E(F_p)[4]|=4`; and
4. the complete compatible-class table restricts it to classes `28/32`.

Define the candidate bit

```text
0  if |E^d(F_p)[4]|=8   (class 28),
1  if |E^d(F_p)[4]|=16  (class 32),
-1 otherwise.
```

The signature control uses the identical coverage gates but replaces the
twist count by a constant bit. Test the bit and complement for each of the
eight ordered features. Score and tie-break exactly as Protocol 004.

## Statistics and controls

Run 4,096 deterministic within-curve parity shuffles. In each replicate,
reselect across all 16 candidate rules and separately across all 16 control
rules. Report coverage, matches, binary excess, `(2M-C)^2/C`, total exact
rules, covered-exact rules, exceedances and `(1+exceedances)/4097`.

The producer and independently written verifier must reject unless
[pcc:unverified]:

1. all predecessor hashes, 1,520 targets and 11,984 admitted coordinates
   match the qualified Protocol 004 evidence;
2. the least-nonsquare choice is recomputed independently;
3. `#E + #E^d = 2p+2` and the two traces are negatives;
4. repeated group addition and independent fourth-division-polynomial roots
   agree on both ordinary and twist rational `E[4]` counts;
5. a separately constructed `F_(p^2)` isomorphism verifies [pcc:unverified] the twist equation
   and Frobenius sign on every classification-relevant 4-torsion point;
6. exhaustive `AGL(2,Z/4)` lookup leaves only classes `28/32` after the
   signature, trace, determinant and ordinary-fixed gates;
7. the finite-module anti-fixed counts are exactly `8/16`;
8. planted class-bit fixtures are exact while the constant control cannot
   distinguish the two classes; and
9. two producer/ledger pairs plus one verifier match, followed by a third
   byte-identical producer and second verifier in a separate replay job.

## Formal obligations

Lean must prove the concrete finite-module endpoints [pcc:unverified]

```text
|ker([[1,2],[2,1]] + I)| = 8,
|ker(3I + I)| = 16,
```

and the conditional two-class selector from supplied compatible-table and
twist-count hypotheses. The formal layer does not claim that the Rust model
is elliptic Frobenius or that the twist construction is asymptotically free.

These three finite-module endpoints were implemented after the protocol text
was fixed and before any field-level twist scorer ran. `H116ReturnPhase`
kernel-built 1,290 jobs and the scoped proof auditor reported
`PASS 261 thm 0 trusted`. [pcc:unverified]

## Decision rule and evidence boundary

- If a rule is total and exact, freeze an unchanged out-of-sample curve cohort
  and a typed scalar-recursion obligation.
- If it is covered-exact but partial, preserve the coverage locus and freeze an
  independent completion rule.
- Otherwise retain the calibrated outcome and advance to the already ordered
  `23/27` collision without fitting a replacement to these labels.

This protocol tests a small fixed-level torsion observable. It does not
establish a scalar predicate, ECDLP recovery, generic construction cost,
subexponential runtime or a speedup. [pcc:unverified]
