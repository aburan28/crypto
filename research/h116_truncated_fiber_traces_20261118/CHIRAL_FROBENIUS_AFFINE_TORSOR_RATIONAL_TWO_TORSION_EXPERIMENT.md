# H116 rational-two-torsion affine-lift experiment

Protocol: `H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-R2T-003`

Qualified GitHub run: [46360683864](https://github.com/isogeny-labs/crypto/actions/runs/46360683864)

Disposition: **compatibility survivor**. Rational nonzero two-torsion removes
the preregistered classes `3/6/9`, but it does not make the frozen
quotient-decorated cycle signature injective on exact affine conjugacy
classes. [pcc:unverified]

## Exact result

The producer enumerated all `1,536` matrices in `GL(2,Z/8)`, tested all three
nonzero two-torsion vectors, retained the `1,536` fixed `(F,T)` pairs, checked
all sixteen division origins for every retained pair and checked the induced
action on all sixteen fiber points. The exact census is:

```text
distinct induced affine elements     532
compatible AGL(2,Z/4) classes         18 / 33
compatible collided signatures         5
compatible unordered class pairs       11
origin checks                       24,576
restriction point checks           393,216
classes 3/6/9 admitted                   no
```

The lexicographically first surviving signature and its two smallest class
IDs, as required by the frozen decision rule, are

```text
signature  full=1x8,2x4|parents=q1[1x4];q1[1x4];q1[2x2];q1[2x2]
classes    17, 22
```

All five surviving collisions and all class multiplicities are preserved in
[`result.json`](evidence/h116-r2t-46360683864/result.json).

## Replay and custody

The workflow built the two frozen Rust sources with pinned Rust 1.100, ran
their algebra-only self-tests, executed two producers plus one independently
written verifier, then executed a third producer plus a second independent
verification in a separate job. The third producer was byte-identical and
both verifier executions matched the full canonical JSON.

The verified artifact ZIP has GitHub artifact ID `15350530441`, GitHub digest
`sha256:399523a8558de211ede2943b8b2cacc8902706684c68122a3984d6c0f4d7788f`,
and 30-day retention. Its exact text payload and internal manifest are stored
under [`evidence/h116-r2t-46360683864/`](evidence/h116-r2t-46360683864/).
Every tracked byte matches the downloaded artifact. [pcc:unverified]

## Label-free successor screen

The frozen choice `17/22` is a valid geometric survivor but not yet a useful
within-curve discriminator. Their representatives from the parent census are

```text
class 17: M=[[1,0],[0,3]], c=[0,0], tr(M)=0, det(M)=3 mod 4
class 22: M=[[1,0],[2,1]], c=[0,0], tr(M)=2, det(M)=1 mod 4.
```

For elliptic Frobenius on `E[4]`, `det(M)=p mod 4`. Thus one fixed prime can
realize at most one of `17/22`; the class distinction cannot vary under a
within-curve label shuffle. This deduction used no scalar label.

Conditioning the surviving collisions on the same linear characteristic data
selects classes `16/25` as the first nontrivial pair:

```text
shared signature  full=2x8|parents=q1[2x2];q1[2x2];q1[2x2];q1[2x2]
shared invariants tr(M)=2, det(M)=1 mod 4
class 16          M=I,                 c=[0,2], |ker(M-I)|=16
class 25          M=[[1,0],[2,1]],     c=[2,0], |ker(M-I)|=8.
```

The kernel sizes are the counts of Frobenius-fixed `E[4]` points. They give an
explicit finite-field classifier once the shared fiber signature, trace and
determinant gates pass. Protocol
`H116-CHIRAL-FROBENIUS-AFFINE-CLASS-FINITE-FIELD-004` freezes that successor
with `17/22` as a determinant control and without changing the five-curve
cohort.

## Claim boundary

This experiment establishes a complete finite compatibility census and an
exact surviving pair. It does not establish a scalar predicate, ECDLP
recovery, a generic algorithm, an asymptotic bound or a speed comparison.
Independent replay is not a signed PCC verification. [pcc:unverified]
