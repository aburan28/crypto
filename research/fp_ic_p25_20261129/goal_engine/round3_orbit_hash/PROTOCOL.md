# Orbit-label additive-hash protocol

Frozen before experiment output on 2026-11-30. All measurements are
development evidence `[pcc:unverified]`.

## Question

On the public prime-order j = 0 fixture, does either automorphism-quotient
label

- `X(P) = x(P)^3 mod p`, or
- `u(P) = y(P)^2 mod p = X(P) + b mod p`

have an additive defect with sublinear support? The defect for modulus `M`
and multiplier `c` is

`delta(P,Q) = h(P+Q) - h(P) - h(Q) mod M`,

where `h(P) = floor(M * ((c * label(P)) mod p) / p)`. A support of size
`M^kappa` with `kappa < 1` is the finite signal an additive-hash filter would
need. Uniform defects give `kappa = 1` and require every hash bucket.

This test cannot establish an asymptotic decomposition algorithm. A positive
finite signal would admit a separately frozen table-query experiment.

## Frozen fixture and streams

- Curve `y^2 = x^3 + 689421` over `p = 1048609`.
- Generator `G = (896263, 14955)` of prime order `r = 1047379`.
- The fixture is the existing 20-bit j = 0 cell from Q1 round 2.
- Eight pair streams, 200,000 accepted ordered pairs per stream. Draw
  `s,t` uniformly from `1..r-1` with the source-defined SplitMix64 generator,
  and reject only `(s+t) mod r = 0`.
- Eight independently derived hash multipliers. Reduce each word to
  `1..p-1` for coordinate labels and `1..r-1` for the logarithm control.
- Moduli `M = 4, 16, 64, 256, 1024`.
- Replicates 0--3 are the development panel and 4--7 the confirmation panel.
  No parameter changes or resampling occur between them.

The checked seed manifest fixes every word and its derivation. The solver sees
public point coordinates. Scalar indices are used only to generate public test
points and to compute the explicit positive control.

## Arms and controls

| arm | label | role |
| --- | --- | --- |
| `raw_x` | `x(P)` | prior coordinate-hash baseline |
| `orbit_X` | `x(P)^3` | j = 0 automorphism quotient |
| `orbit_u` | `y(P)^2` | translated quotient label |
| `mult3_X` | `X([3]P)` | endomorphism-free multiplier control |
| `mult12_X` | `X([12]P)` | prior Q1 near-optimal multiplier control |
| `random_X` | fixed SplitMix64 scrambling of `X(P)` | random-label null control |
| `dlog` | scalar index of `P` | positive control unavailable to a solver |

Exact gates precede statistics. Enumerate the complete subgroup and verify
`[r]G = O`, every sampled group-law triple, `X = u-b`, invariance of `X` and
`u` under the six j = 0 automorphisms, and `[a](P+Q) = [a]P+[a]Q` for both
multiplier arms.

## Observables and decision rule

For every arm, replicate, `M`, and hash multiplier, retain all `M` defect
counts, sample count, Pearson chi-square, standardized
`z = (chi2-(M-1))/sqrt(2(M-1))`, largest-bin mass, collision effective
support, and the smallest number `K_999` of bins containing at least 99.9%
of samples.

Fit `log(K_999)` against `log(M)` separately for every arm, replicate, and
hash multiplier. Report all slopes and the median by arm. The finite candidate
gate requires all of the following on the confirmation panel.

1. The `dlog` positive control has median slope at most 0.25 and
   `K_999/M <= 0.25` at `M = 1024`.
2. `orbit_X` or `orbit_u` has median slope at most 0.85, and at least three of
   four confirmation replicates have median `K_999/M <= 0.5` at `M = 1024`.
3. The qualifying quotient arm beats both multiplier controls by at least
   0.10 in median slope and by at least 25% in median `K_999` at `M = 1024`.
4. At least one fixed `(arm,M,c)` coordinate cell has `z >= 6` in three of
   four confirmation replicates and pooled `z >= 10`.

If gate 1 fails, the experiment is invalid. If gates 2--4 do not all hold,
the tested family supplies no additive-hash candidate. Report the measured
support exponent and distance to the ideal `kappa = 0`. This is a bounded
null, not a proof that all coordinate hashes fail.

## Accounting and retention

Charge complete subgroup-table construction as setup. Per pair, charge scalar
selection, point lookup, label evaluation, three hash evaluations, one defect
update, and summary work. Retain operation counts and process wall separately.
No timing comparison is promoted from the shared executor. Preserve the exact
command, source hash, Python and NumPy versions, host information, raw JSONL,
checker output, exit status, and unsuccessful gates.

## Requirements and evidence

| requirement | evidence required |
| --- | --- |
| Quotient-label screen | raw defect histograms for both labels |
| Multiplier comparison | paired `mult3_X` and `mult12_X` rows |
| Correctness | exhaustive fixture gates and sampled group-law replay |
| Miss-inclusive cost | every accepted pair and every hash cell retained |
| Reproducibility | manifest checksum, source hashes, raw checksum, checker |
| Exponent assessment | per-cell slopes and frozen confirmation decision |

## Sources checked

- Chan and Lewenstein, *Clustered Integer 3SUM via Additive Combinatorics*,
  arXiv:1502.05204. Its gains use additive structure and do not supply a map
  from elliptic-curve coordinates.
- Shani, *On the Bit Security of Elliptic Curve Diffie--Hellman*, IACR
  ePrint 2016/1189. Its coordinate-bit reductions provide context for why a
  strong coordinate predictor would need separate cryptographic analysis.
- The repository's Q1 round-2 report and P2 additive-hook experiment. Those
  fix the quotient labels, prior hash family, dlog control, and the need for an
  endomorphism-free multiplier comparison.

