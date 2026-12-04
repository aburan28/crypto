# Dickson-basis S5 orbit norm

Date: 2026-12-04. Result PR: #6834. Standing: `[pcc:unverified]`.

## Result

The deterministic Prime31 panel returned

```text
DICKSON_BASIS_STATE16_STOP_WITH_COMPONENT_ADVANTAGE
```

The actual target-specialized S5 four-child norm was formed in ordinary
coordinates before Laurent lifting and translated to the next Dickson
coordinates. The strongest ordinary paired construction used 7,449,234 charged
base-field products; the parity/Graeffe construction used 3,815,898, a
1.952157526-fold component reduction. The prior Laurent fused representation
used 183,633,490 products, 48.123270066 times the new charged count.
`[pcc:unverified]`

Candidate-local interleaved medians were 20,550,239 ns paired and 10,411,798 ns
fused, ratio 1.973745457. These non-isolated process readings are retained only
as diagnostics; the exact field-product counts are the primary component unit.

The independent verifier reconstructed S5 with a different determinant method,
recomputed the fused tensor, matched input/output digests, checked three direct
evaluation identities and exact costs, and rejected an externally corrupted
transcript. Public replay is not a zero-knowledge proof.

![Dickson-basis orbit circuit, charged component comparison, and admission stops](nonlinear-orbit-circuit.svg)

## Construction

For the public fixture

```text
p=2^31-1,
E: y^2=x^3-3x+21,
f(x,y,z)=S5(0,x,y,z,1391443431),
```

the sign action is already `x -> -x`, `y -> -y` in the ordinary S5
coordinates. Writing `f=A(x^2,y,z)+xB(x^2,y,z)` gives

```text
f(x,y,z)f(-x,y,z)=A^2-x^2 B^2.
```

Repeating in `y` forms the complete four-child product. The result in
`U=x^2,V=y^2` is translated by `U=X+2,V=Y+2` so that
`X=D_2(x)=x^2-2,Y=D_2(y)=y^2-2` are the actual next-depth coordinates.

## Component comparison

| arm | norm products | translation products | charged products | ratio vs Dickson fused | correctness |
| --- | ---: | ---: | ---: | ---: | --- |
| ordinary paired | 7,296,642 | 152,592 | 7,449,234 | 1.952157526 | exact match |
| ordinary parity/Graeffe | 3,663,306 | 152,592 | 3,815,898 | 1.000000000 | independently replayed |
| Laurent parity/Graeffe predecessor | 183,633,490 | included in representation | 183,633,490 | 48.123270066 | derived predecessor count |

Cost chain:

```text
C(Laurent fused) = 183633490 field products
  -> preserve the same sign norm before Laurent lifting
C(ordinary fused norm) = 3663306
  + exact U,V -> D_2 coordinate translation = 152592
C(Dickson fused) = 3815898 field products.

C(ordinary paired) = 7296642 + 152592 = 7449234
  -> replace paired products by parity squares, same translation and output
C(Dickson fused) = 3815898 field products.
```

The first replacement is a representation change; the second is the
matched same-representation algorithm comparison. Neither changes the public
target, output tensor, success condition or witness boundary.

## Exact replay

The candidate used Gaussian determinant elimination and interpolation to build
the `9 x 9 x 9` S5 tensor. It computed both arms three times in alternating
order and required exact equality of their `17 x 17 x 33` Dickson tensors.

The verifier shares no Rust module with the candidate. It used all determinant
permutations, independently interpolated S5, recomputed only the fused path and
checked at three fixed points that

```text
input(x,y,z)=S5(0,x,y,z,target),
output(x^2-2,y^2-2,z)=product input(+/-x,+/-y,z).
```

The retained digests are

```text
input  = 01172fdbea360e0a69b61fd8e7b6af1b
output = 5f1009a4a9ae49866dff938f8f58ad06.
```

Raw evidence and checksums are in `evidence-dickson/`.

## Custody and proof model

S3 was unavailable. The owner's local-run/no-S3 instruction activated the
merged narrow mode `git_only_owner_override_20261202`. The preflight bound clean
published head `e85b673d2f44b1cef6fa23ff396c9aef2be72c52`, compiler versions,
source hashes and both binary hashes before execution. It records
`registered=false` and `checkpoint_s3_admitted=false`.

There is no random seed, S3 oracle, pair enumeration, root grid or cross-target
cache. All statements remain `[pcc:unverified]`; no signed execution verifier
or zero-knowledge proof is claimed.

## Admission result

The output contains 9,537 scalars, 13.082304527 times the 729-scalar input.
Across depth, materialized widths still recur as

```text
(L_x,L_y,L_z) -> (2L_x-1,2L_y-1,4L_z-3),
```

so the state factor tends to 16. The scalar norm certifies a nonzero four-child
miss but does not identify a zero child. Therefore `algorithm_pass=0` and
`m7_admitted=0`: the component advantage does not establish an all-depth query
or complete ECDLP result.

## Next lead

Retain the ordinary/Dickson parity norm as a factored circuit rather than a
materialized tensor, and attach a subresultant or kernel selector that recovers
the zero child. Admission requires a worst-case state and work recurrence with
one fixed factor strictly below four; a lazy evaluator that still visits four
leaves merely moves the stopped cost.
