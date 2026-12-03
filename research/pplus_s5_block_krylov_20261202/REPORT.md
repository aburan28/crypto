# Dickson block-Krylov S5 operator: the block state stays quadratic

Date: 2026-12-02. Branch:
`codex/pplus-s5-block-krylov-exp-20261202`. Result PR: #6633.
Standing: `[pcc:unverified]`.

## Result

The frozen analyzer returned

```text
BLOCK_PROJECTION_REFUSAL
algorithm_pass=0
```

for the actual Prime31 S5 first-resultant operator at `M in {2,4,8}`. This is
not the requested big speedup. The complete trace minimal polynomial is
smaller than the full operator, but only by the existing coordinate-swap
symmetry. The width-two block realization, quotient separation rank, balanced
off-diagonal ranks, total live state, and charged work all fail the desired
subquadratic gate. [pcc:unverified]

The two public targets have different coefficients and digests but the same
structural measurements:

| `M` | `n=M/2` | operator `N=n^2` | quotient rank | trace degree | block-Hankel rank | middle off-diagonal rank | candidate state |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 1 | 1 | 1 | 1 | 0 | 8 |
| 4 | 2 | 4 | 2 | 3 | 4 | 2 | 53 |
| 8 | 4 | 16 | 4 | 10 | 16 | 8 | 512 |

The exact width-two block ranks are the full operator dimensions `1,4,16`.
At `M=8`, every strict upper and lower cut has rank

```text
1,2,3,4,5,6,7,8,7,6,5,4,3,2,1.
```

Thus the middle cut is maximally ranked. The factorization of the retained
first resultant also has full possible rank `n` at every depth. These are
three independent ways in which the attempted representation returns to
quadratic pair state.

## Exact object and query

For `M=2n`, the experiment used the Dickson quotient

```text
A_n = Fp[X]/(D_n(X)),
B_n = A_n tensor A_n,
dim_Fp(B_n)=N=n^2.
```

It fixed one genuine Dickson root `a_n`, formed the target-specialized S5
slice

```text
f_(n,r)(X2,X3,X4)=S_5(a_n,X2,X3,X4,r),
```

and retained the first norm

```text
q_(n,r)=Norm_X4(f_(n,r)) in B_n.
```

The tested operator is multiplication by `q_(n,r)` on `B_n`. It was never
materialized densely. Every quotient element was stored as an exact streamed
sum of separable factors `u(X2)v(X3)`, with compression cores, pending terms,
and workspaces explicitly charged.

Because `D_n` is squarefree, the quotient is etale and the multiplication
operator is diagonalizable. The complete trace moments

```text
tau_k = Trace(T^k), 0 <= k <= 2N,
```

therefore expose every distinct eigenvalue with a nonzero multiplicity weight
in `Fp`. Candidate Berlekamp--Massey and verifier Hankel solves independently
produced the same monic polynomial, verified its recurrence, and checked
`mu(q)=0` in the quotient. This avoids a random-projection assumption.

The exact zero decision is `mu(0)=0`. Every actual row was a miss: `mu(0)` was
nonzero, and both implementations constructed and verified an explicit
quotient inverse. The negative unit controls also returned verified misses.
Every planted positive returned zero and recovered a directly checked leaf:

| `M` | planted `(X2,X3,X4)` |
|---:|---|
| 2 | `(0,0,0)` |
| 4 | `(65536,65536,65536)` |
| 8 | `(190298901,190298901,190298901)` |

No pair list, root-pair grid, dense operator, FFT, S3 oracle, randomized seed,
or cross-target cache was used.

## Why `1,3,10` is not an exponent improvement

The trace degrees are

```text
1,3,10 = binomial(n+1,2) for n=1,2,4.
```

This pattern has a direct structural explanation. The retained resultant is
symmetric under `X2 <-> X3`, so its values on `(alpha_i,alpha_j)` and
`(alpha_j,alpha_i)` coincide. There are exactly `binomial(n+1,2)` unordered
root pairs; the measurements saturate that orbit bound at every frozen size.
This explanation is post-run interpretation, not a new preregistered outcome.

The adjacent orbit-count ratio is

```text
binomial(2n+1,2) / binomial(n+1,2)
  = 2(2n+1)/(n+1)
  = 4 - 2/(n+1),
```

which tends to four. The finite ratios `3` and `10/3` are therefore a
constant-factor swap quotient, not a fixed `rho<4` recurrence. In particular,
changing only the block width cannot break the unordered-pair quadratic
count.

## State and work gate

For either target, the candidate charged:

| `M` | peak admitted state | field additions + multiplications + inversions |
|---:|---:|---:|
| 2 | 8 | 907,447 |
| 4 | 53 | 21,669,456 |
| 8 | 512 | 168,871,384 |

The state ratios are `53/8 = 6.625` and `512/53 ~= 9.66`. The work ratios are
about `23.88` and `7.79`. Both fail the strict below-four gate. At `M=8`, the
largest state terms are the 512-scalar streamed norm/block workspace; even the
minimal separable representation has full rank four and therefore quadratic
storage.

The candidate processes used 3.77 and 4.01 seconds with at most 6.8 MiB RSS;
the independent verifier processes used 4.15 and 4.28 seconds with at most
2.7 MiB RSS. These are bounded diagnostic timings, not an ECDLP comparison.

## Frozen-label limitation

The preregistered coverage rule required block-Hankel rank to equal scalar
minimal-polynomial degree. The measurements instead gave `4>3` and `16>10`.
That equality is not generally valid when an eigenvalue has a multidimensional
eigenspace: scalar degree counts distinct eigenvalues, while block realization
degree can count the covered eigenspace dimensions. The analyzer therefore
correctly emitted its frozen label `BLOCK_PROJECTION_REFUSAL`, which is
preserved rather than changed after seeing the result.

This limitation does not rescue the lead. The independently recorded block
realization ranks are already the full `N`, and the state/work and
off-diagonal gates fail. A future protocol could use Smith/invariant-factor
coverage terminology, but no new target run is justified merely to rename the
same saturated block state.

## Independence, replay, and proof status

The candidate and verifier have no shared Rust module and use different
bases, S5 pairings, norm algorithms, recurrence algorithms, and witness/miss
checks. They agree on every coefficient-derived digest, trace moment, minimal
polynomial, power-rank profile, block moment, off-diagonal rank, zero decision,
and control. The verifier additionally matched its subset-dynamic norm against
an independent root-product norm.

The retained replay rebuilt all three binaries, reproduced all four target
transcripts and the analysis byte-for-byte, and rejected a deliberately
corrupted digest. Git custody bound source commit
`870037543f740790fa071e6f3b1c67782c0581d1` to execution commit
`7f8a378c99765f55e83dfa37f07968b5535d384f`.

There is no random seed: `seed_manifest=null`. There is no zero-knowledge
proof: `zkp=0`. All inputs and witnesses are public, and the evidence is a
deterministic replay certificate, not a zkVM or signed PCC proof. Every result
remains `[pcc:unverified]`.

## Scope and next boundary

This experiment closes only the frozen factorized Dickson multiplication
operator with complete trace and width-two block moments. It does not prove a
lower bound for every Semaev/PKM elimination, and it does not make an overall
ECDLP statement.

A genuinely different lead must avoid representing one state per unordered
Dickson-root pair. Another factor-base name, another scalar projection, or a
larger block only changes constants. A future algorithmic proposal should
first give an exact zero/miss mechanism whose ordinary-field state is
`o(n^2)` despite the saturated unordered-pair orbit, then preregister its
witness recovery and full one-target cost before another run.

## Evidence index

- Frozen question and outcome rule: [`PROTOCOL.md`](PROTOCOL.md)
- Source closure: [`SOURCE_MANIFEST.json`](SOURCE_MANIFEST.json) and
  [`SOURCE_SHA256SUMS`](SOURCE_SHA256SUMS)
- Custody receipt: [`GIT_CUSTODY_RECEIPT_20261202.json`](GIT_CUSTODY_RECEIPT_20261202.json)
- Frozen analyzer rows: [`evidence-local/analysis.txt`](evidence-local/analysis.txt)
- Run identity: [`evidence-local/RUN.txt`](evidence-local/RUN.txt)
- Independent byte replay: [`evidence-local/REPLAY.txt`](evidence-local/REPLAY.txt)
- Complete retained hashes:
  [`evidence-local/SHA256SUMS`](evidence-local/SHA256SUMS)

## References

- Bostan, Flajolet, Salvy, and Schost, *Fast Computation of Special
  Resultants*, <https://cs.uwaterloo.ca/~eschost/publications/BoFlSaSc05.pdf>.
- Thome, *Subquadratic Computation of Vector Generating Polynomials and
  Improvement of the Block Wiedemann Algorithm*,
  <https://members.loria.fr/EThome/files/jsc.pdf>.
- van der Hoeven and Lecerf, *Fast computation of generic bivariate
  resultants*, <https://www.texmacs.org/joris/resultant/resultant.pdf>.
- Pernet, Signargout, and Villard, *Exact computations with quasiseparable
  matrices*, <https://arxiv.org/abs/2302.04515>.
- Petit, Kosters, and Messeng, *Algebraic approaches for the Elliptic Curve
  Discrete Logarithm Problem over prime fields*,
  <https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf>.
- Amadori, Pintore, and Sala, *On the discrete logarithm problem for
  prime-field elliptic curves*,
  <https://iris.unitn.it/retrieve/e3835194-60e8-72ef-e053-3705fe0ad821/Amadori%2C%20Pintore%2C%20Sala%20-%20On%20DLP%20for%20prime-field%20EC%20%28rev%29.pdf>.
