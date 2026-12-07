# S5 special resultants: full scalar recurrence at base four

**Date:** 2026-12-02<br>
**Result PR:** [#6602](https://github.com/isogeny-labs/crypto/pull/6602)<br>
**Standing:** `PCC-20261202-0a7032` is `unverified`; all measurements below are
`[pcc:unverified]`.<br>
**Scope:** one frozen deterministic diagnostic over the public Prime31 fixture.
This is not a speed claim, a universal lower bound, or an overall ECDLP
verdict.

## Result

The frozen experiment returned `SECOND_GENERATOR_BASE4_STOP`. Separate Rust
candidate and verifier processes agreed coefficient-for-coefficient for both
public targets at `M=2,4,8`. The second-stage scalar Hankel matrices were full
rank at all three depths:

| target | `M` | first dimension/rank | second dimension/rank | second pivot determinant |
| --- | ---: | ---: | ---: | ---: |
| `g` | 2 | 16 / 16 | 32 / 32 | 1,081,931,313 |
| `g` | 4 | 32 / 32 | 128 / 128 | 297,014,217 |
| `g` | 8 | 64 / 64 | 512 / 512 | 1,414,355,920 |
| `g17` | 2 | 16 / 16 | 32 / 32 | 1,372,256,655 |
| `g17` | 4 | 32 / 32 | 128 / 128 | 739,203,567 |
| `g17` | 8 | 64 / 64 | 512 / 512 | 518,657,373 |

Thus the exact second-stage state widths satisfy

```text
w(2)=32, w(4)=128, w(8)=512,
w(2M)/w(M)=4
```

for each target. The preregistered pass required a verified generator-width
sequence with adjacent growth strictly below four. It did not occur;
`algorithm_pass=0` and `witness_miss_complete=0`. [pcc:unverified]

![Exact scalar-Hankel growth and the displacement-rank distinction](figures/rank_growth.svg)

*Figure 1.* Exact ranks from
[`analysis.txt`](evidence-local/analysis.txt). The two target series coincide:
each second-stage matrix saturates its dimension. The shift displacement rank
is two at every row, as it is for a scalar Hankel matrix, but its generator
vectors still have the full `Theta(M^2)` length. A constant boundary rank is
therefore not the missing subquadratic query.

## What the stop means

For the twice-eliminated coefficient sequence

```text
B_(M,r)(z2) = Res_z3(Res_z4(Fhat_r, z4^M + 1), z3^M + 1)|_(z1=2),
```

the protocol constructs the square Hankel matrix of dimension `8M^2`. Its
exact full rank is a lower bound of `8M^2` state scalars for this frozen scalar
linear-recurrence representation. Doubling `M` therefore multiplies the
measured state by four.

The apparently favorable displacement value does not reverse the result. For
a Hankel matrix `H`, the shift difference `Z H - H Z^T` is supported on a
boundary and has rank at most two. Structured linear algebra can exploit that
boundary, but its generators are still vectors of length `8M^2`. This does not
produce a pair-spectrum membership query whose charged state or work is
subquadratic in `M`.

This conclusion is deliberately narrow. The specialization `z1=2` is a valid
falsifier for a symbolic scalar recurrence that must survive every
specialization, but it is not a lower bound for nonlinear circuits, block
recurrences, other operators, or all Dickson-substituted eliminations. Three
finite depths do not prove an asymptotic theorem. No claim is made about the
complete ECDLP relation or linear-algebra phases. [pcc:unverified]

## What was actually computed

The public fixture is

```text
p = 2147483647
E: y^2 = x^3 + 2147483644*x + 21
G     = (1391443431, 177979044)
[17]G = (1960828035, 1167167028).
```

The candidate rebuilt the actual target-specialized fifth Semaev polar, not a
random polynomial or generic rank surrogate. It constructed the cleared
`17^4` coefficient tensor, used ordinary-field Graeffe/binomial norm steps for
the first resultant, and independently interpolated the second resultant. It
did not enumerate a torus-root grid or pair spectrum.

The verifier shares no Rust module with the candidate. It rebuilt S5 from all
720 determinant permutations, used four separate binomial substitutions, and
computed scalar resultants with an independently written Euclidean routine and
divided-difference interpolation. A third binary reparsed the complete records,
rebuilt both Hankel matrices, recomputed the exact ranks and pivot products,
and applied only the frozen decision rule.

All six rows have `coefficient_match=1`, `metric_match=1`, first and second
displacement rank two, and distinct target-dependent digests. The wrapper's
independent replay reproduced both candidate records, both verifier records,
and the analysis byte-for-byte. The complete retained manifest passes
`sha256sum -c`.

## Custody, proof model, and resources

S3 was unavailable, so the owner authorized the narrow mode
`git_only_owner_override_20261202`. The execution used clean published commit
`8d89158ae5c5bae9e7cd701eee0e28afea18cf2a`; its embedded custody receipt has
SHA-256
`973a4005d7a8973204d4d3ff62d79a6e7b3bcb6f1909684eb1da0b81e52a45ad`.
The receipt says `registered=false` and `checkpoint_s3_admitted=false`. No S3
oracle, pair tensor, root grid, or cross-target cache was used.

There is no random seed: `seed_manifest=null`. There is also no zero-knowledge
proof: `zkp=0`, `proof_model=public_replay`. Every input and coefficient is
public, so the retained proof object is a deterministic transcript plus an
independent implementation replay. This is auditable but not independently
signed. PCC measurement claim
[`PCC-20261202-0a7032`](../../pcc/claims/PCC-20261202-0a7032.json) binds the
replay certificate, analysis, replay receipt, hash manifest, and run receipt;
`pcc verify` returns `not_covered` and `pcc standing` returns `unverified`.

| process | wall time | maximum RSS | exit |
| --- | ---: | ---: | ---: |
| candidate `g` | 3.46 s | 8,252 KiB | 0 |
| verifier `g` | 3.25 s | 9,160 KiB | 0 |
| candidate `g17` | 3.10 s | 8,240 KiB | 0 |
| verifier `g17` | 3.11 s | 9,048 KiB | 0 |
| analyzer | 0.53 s | 10,696 KiB | 0 |

These timings document resource compliance only. They do not compare an
algorithm against rho or another relation locator and establish no speedup.
[pcc:unverified]

## Assessment against PKM, Amadori--Pintore--Sala, and Semaev

Petit--Kosters--Messeng isolate the relation search behind a solve term
`T(E,m,L)` and explicitly leave dedicated generalized root finding as an open
algorithmic problem. Amadori--Pintore--Sala's `m=7` comparison assumes
comparable system-solving costs, while the reported experiments cover
`m in {3,4,5}`. Semaev supplies the exact zero criterion and resultant
recursion, not a subquadratic locator for this pair spectrum.

The present measurement fills one small part of that missing cost ledger. The
plain twice-eliminated **scalar** recurrence does not compress the quadratic
state: its exact rank grows at base four for both tested targets. This neither
contradicts those papers nor transfers their asymptotic comparisons into an
implemented `m=7` speedup. [pcc:unverified]

## Best next lead: Dickson block-Krylov elimination before scalarization

Running a larger `M` through the same scalarization is low value: the frozen
stop metric is already saturated at every depth. The narrowest structurally
different lead is to keep the first-resultant operator in the Dickson quotient
before reducing it to one scalar coefficient sequence.

For `M=2n`, work in the quotient defined by `D_n(x)=0`, corresponding to
`z^M+1=0` under `x=z+z^-1`. Represent multiplication by the first resultant as
an operator on its retained coefficient channel. Starting from the actual
rank-15 input decomposition—but **not** assuming that rank 15 survives the
first resultant—form exact block-Krylov moments and compute a matrix minimal
generator. This tests whether a block recurrence or operator minimal
polynomial has total scalar description `o(M^2)` even though every tested
scalar projection has full Hankel rank.

A preregistered experiment should require all of the following:

1. independent candidate and verifier constructions of the Dickson quotient
   operator, with exact equality at every frozen depth;
2. total block-generator storage and arithmetic charged in field operations,
   with adjacent growth strictly below four for one target;
3. an exact empty-inclusive zero query derived from the generator, rather than
   materializing the `Theta(M^2)` pair tensor;
4. exact leaf-witness recovery on planted positives and a complete finite miss;
5. fresh-process target separation, no cross-target amortization, and explicit
   refusal if a block projection hides a larger invariant factor; and
6. a stop if block width times minimal-generator degree, off-diagonal rank, or
   witness state returns to `Theta(M^2)`.

The strongest adjacent diagnostic is an exact quasiseparable/off-diagonal-rank
screen of the Dickson block operator. Full global rank does not logically force
full balanced off-diagonal ranks; bounded or slowly growing off-diagonal rank
could support a subquadratic query. Conversely, full balanced off-diagonal
ranks at `M=2,4,8` would cheaply stop that representation before another
expensive elimination run. No novelty or success claim is made for this lead;
the shared research KB was unavailable during protocol review.

## Evidence index

- Frozen question and decision rule: [`PROTOCOL.md`](PROTOCOL.md)
- Owner-authorized non-S3 boundary:
  [`GIT_CUSTODY_AMENDMENT_20261202.md`](GIT_CUSTODY_AMENDMENT_20261202.md)
- Run identity and proof labels: [`RUN.txt`](evidence-local/RUN.txt)
- Exact measured rows and verdict: [`analysis.txt`](evidence-local/analysis.txt)
- Byte-replay receipt: [`REPLAY.txt`](evidence-local/REPLAY.txt)
- Complete retained hashes: [`SHA256SUMS`](evidence-local/SHA256SUMS)
- PCC replay wrapper:
  [`pcc-replay-certificate.json`](evidence-local/pcc-replay-certificate.json)
- Compressed full candidate and verifier transcripts:
  [`evidence-local/`](evidence-local/)

## Sources

- Semaev, *Summation polynomials and the discrete logarithm problem on elliptic
  curves*, <https://eprint.iacr.org/2004/031.pdf>.
- Petit, Kosters, and Messeng, *Algebraic approaches for the Elliptic Curve
  Discrete Logarithm Problem over prime fields*,
  <https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf>.
- Amadori, Pintore, and Sala, *On the discrete logarithm problem for
  prime-field elliptic curves*,
  <https://iris.unitn.it/retrieve/e3835194-60e8-72ef-e053-3705fe0ad821/Amadori%2C%20Pintore%2C%20Sala%20-%20On%20DLP%20for%20prime-field%20EC%20%28rev%29.pdf>.
- Bostan, Flajolet, Salvy, and Schost, *Fast Computation of Special
  Resultants*, <https://cs.uwaterloo.ca/~eschost/publications/BoFlSaSc05.pdf>.
- Bostan, Jeannerod, and Schost, *Solving structured linear systems with large
  displacement rank*, <https://cs.uwaterloo.ca/~eschost/publications/tcs.pdf>.
