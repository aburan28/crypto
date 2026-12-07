# Global target-specialized S5 contraction: linear orbit stops at four

Date: 2026-12-04. Draft PR: #6732. Standing: `[pcc:unverified]`.

## Result

The frozen native experiment returns

```text
GLOBAL_LINEAR_ORBIT_BASE4_STOP
algorithm_pass=0
m7_admitted=0
```

The complete target-specialized S5 polynomial was contracted before any pair
quotient or four-child gatewise algebra was formed.  Nevertheless, its four
whole-polynomial cyclic-coset translates have exact coefficient-span rank
four at every checked Dickson depth for both public targets.  Therefore the
frozen branch-separable **linear** orbit transfer cannot have state or charged
componentwise work doubling factors below four.

This is a precise negative result, not the requested speedup.  Nonlinear
batched-resultant identities remain open. `[pcc:unverified]`

![The complete-S5 linear orbit needs four recursive channels](orbit-boundary.svg)

## Exact measurements

For all 14 target/fixed-root controls:

| property | exact result |
| --- | ---: |
| formal S5 terms before specialization | 16,752 |
| symbolic Laurent terms over `F[a,r]` | 383,665 |
| specialized Laurent support | `17^3 = 4,913` |
| three coefficient flattening ranks | `9,9,9` |
| four-child whole-orbit rank | `4` |

The first lexicographic minor was deliberately not trusted as an all-depth
certificate.  Exact gcd recurrence found zeros in two of its four coefficient
polynomials for target `g` and all four for `g17`, so that attempted theorem
was rejected.  Searching the full support then found adjacent-exponent
rectangles with four coefficient polynomials coprime to every `D_(2^k)` for
`0 <= k <= 30`:

| target | all-depth rectangle | safe columns | safe `(u,v)` pairs |
| --- | --- | ---: | ---: |
| `g` | `(-8,-8,-8);(-7,-8,-7);(-8,-7,-7);(-7,-7,-8)` | 3,180 | 289 |
| `g17` | `(-8,-8,-1);(-7,-8,-5);(-8,-7,-5);(-7,-7,-5)` | 3,115 | 289 |

The exponent deltas are one in both split variables.  The corresponding
four-by-four character determinant is nonzero for every nonidentity coset
multiplier.  [`PROOF.md`](PROOF.md) gives the exact determinant and class
boundary.

## Independent verification

The candidate constructs the 16,752-term formal S5 determinant, symbolically
substitutes `x=z+z^-1`, and specializes afterward.  The verifier shares no
source module: it evaluates numeric 6-by-6 Sylvester determinants on a
`9^3=729` grid, interpolates the degree-eight tensor, performs the Laurent
lift, and independently recomputes ranks, digests, minors, and all 31 Dickson
remainders.

It reports:

```text
cases=14
coefficients_match=1
ranks_match=1
digests_match=1
minors_match=1
corruption_rejected=1
verdict=GLOBAL_LINEAR_ORBIT_BASE4_STOP
```

The candidate transcript SHA-256 is
`7cc4b389a6b08457dd858f0b9d77bb4683c24d63979e1e7cd9e91effd4e8256a`.
Changing the first recorded coefficient product to zero makes the independent
verifier abort with nonzero exit 134.

The accompanying Lean gate proves the no-zero-divisor implication from the
factored character minor and the four-channel rank consequence.  It does not
recompute the determinant expansion or native finite-field gcd certificates.
`[pcc:unverified]`

## Scope and algorithmic consequence

The result closes transfers that linearly encode the four complete S5 child
polynomials, recursively apply the cyclic resultant componentwise, and retain
branch information for witness descent.  Rank four forces four retained
channels.  The work factor follows only for this componentwise recursive
class; it is not a general arithmetic-circuit direct-sum theorem.

The next viable lead is narrower than “another factor base” but broader than
this stopped class: a **nonlinear batched cyclic-resultant invariant** that
computes the combined miss product and a recoverable child selector without
preserving the four-polynomial orbit.  It must derive a fixed all-depth state
and ordinary-field work factor below four, then implement exact empty zero,
leaf recovery, and a complete miss.  Until that exists, `m=7` stays gated.

## PKM, Amadori, and Semaev assessment

PKM leave dedicated generalized root finding inside their solver cost
`T(E,m,L)`.  Amadori--Pintore--Sala's `m=7` comparison assumes comparable
solver costs while its experiments cover `m in {3,4,5}`.  Semaev gives the
exact summation-polynomial criterion and resultant recursion.  None supplies
the nonlinear target-specialized batched transfer left open here.  Fast
special-resultant algorithms remain charged in their represented
quotient/output degree and do not by themselves bypass this four-channel
boundary.

## Reproducibility and proof labels

There is no random seed, S3 query/oracle, pair enumeration, root grid,
cross-target reuse, object-storage checkpoint, or zero-knowledge proof:

```text
seed_manifest=null
s3_oracle=0
pair_enumeration=0
root_grid=0
cross_target_cache=0
zkp=0
proof_model=public_replay
```

All inputs and calculations are public.  The evidence is deterministic replay
from Git commit `fbf790cd20713302ed07e15ce5ed4e992c7b6ccd`, not a signed PCC
or zkVM proof.  Every claim remains `[pcc:unverified]`.

## Evidence index

- Frozen question and outcomes: [`PROTOCOL.md`](PROTOCOL.md)
- Readable theorem and boundary: [`PROOF.md`](PROOF.md)
- Replay commands: [`RUNBOOK.md`](RUNBOOK.md)
- Retained exact summary: [`evidence-local/SUMMARY.txt`](evidence-local/SUMMARY.txt)
- Lean theorem gate: [`lean/GlobalOrbit.lean`](lean/GlobalOrbit.lean)
- Frozen source hashes: [`SOURCE_SHA256SUMS`](SOURCE_SHA256SUMS)

