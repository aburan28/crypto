# Protocol 010: all-coset character-Fourier locator census

Frozen: 2026-11-30, before producer or verifier implementation and before any
target-dependent bucket, witness, rank, or Fourier result was computed. All
claims remain `[pcc:unverified]`.

Protocol ID: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-CHARACTER-FOURIER-010`

## Question

Protocol 009 generated one root-product coset in three exponent loops, but the
product-one sector recalled no more witnesses than its matched nonzero coset.
This successor does not choose another coset. It treats **all** product cosets
as a cyclic signal and asks whether the target-conditioned exact witness
incidence has sparse character support.

Let `X` be the exponents of the lifting roots in the factor base, let `m_i` be
the number of curve points above exponent `i`, and let `W_T` be the exact
four-point witnesses summing to target `T`, always with four distinct
abscissas. For any exponent labeling `lambda : X -> Z/nZ`, define

```text
capacity_lambda(c)
  = sum_(i<j<k<l, lambda(i)+...+lambda(l)=c) m_i m_j m_k m_l,

witness_lambda(c)
  = #{w in W_T : sum_(i in roots(w)) lambda(i)=c}.
```

Write `M=sum capacity_lambda`, `W=#W_T`, and use the exactly centered integer
signal

```text
residual_lambda(c) = M*witness_lambda(c) - W*capacity_lambda(c).
```

Its entries sum to zero. The candidate is the native discrete-log labeling of
the roots of unity. A compact candidate would supply a necessary signal for a
Prony/character locator: only a few character moments would determine the
whole bucket vector. This protocol does **not** assume that those moments can
already be computed without enumerating witnesses.

The exact support statistic is the rank over `Q` of the cyclic circulant matrix
whose first row is `residual_lambda`. Equivalently, it is the number of
nonzero complex discrete-Fourier coefficients. The implementation must use
exact arithmetic; floating thresholds are forbidden.

## Closure and literature boundary

The research-KB wrapper was called for character/product-coset, roots-of-unity
Fourier, and elliptic-normal cyclic-convolution queries, but no executable is
available in this workspace. Fallback review covered:

- Semaev, ePrint 2004/031, for exact summation-polynomial semantics;
- Faugere--Gaudry--Huot--Renault, *Using Symmetries in the Index Calculus for
  Elliptic Curves Discrete Logarithm*, for permutation/translation symmetry;
- Faugere--Huot--Joux--Renault--Vitse, EUROCRYPT 2014, for small-torsion
  symmetrized summation polynomials; and
- repository Protocol 003, which measured a two-dimensional Fourier spectrum
  of a Dickson pair-norm residue, not a one-dimensional partition of exact
  elliptic witnesses by root product.

Repository exact-string searches found Protocol 009 and the proposed next
action, but no earlier all-product-coset witness transform. This search gap is
not a novelty or priority claim.

## Frozen panel

The **legacy** panel retains all 12 Protocol-004/009 cells:

| prime | curve `(a,b)` | `n` | target arms |
|---:|:---:|:---:|:---|
| 31 | `(5,10)` | 5, 10 | fresh, planted |
| 61 | `(6,29)` | 5, 10 | fresh, planted |
| 101 | `(8,15)` | 5, 10 | fresh, planted |

The **out-of-sample scaling** panel is frozen independently of target results:

| prime | curve `(a,b)` | `n` | target arms |
|---:|:---:|:---:|:---|
| 41 | `(1,1)` | 20, 40 | fresh, planted |
| 181 | `(1,1)` | 20 | fresh, planted |
| 241 | `(1,1)` | 20, 40 | fresh, planted |

All curves must be nonsingular. In each cell, `zeta` is the least field
element of exact order `n`; exponents are the unique `i in [0,n)` with
`x=zeta^i`. Targets use the unchanged Protocol-004 deterministic derivation.
The producer must replay each planted source and exclude targets at infinity or
inside the root-of-unity factor base exactly as the predecessor does.

## Candidate and frozen controls

The candidate uses `lambda(i)=i`.

For each `n`, generate 32 unique non-affine permutations of `0..n-1` from the
master seed in `SEEDS.json`. A permutation is rejected when it equals
`a*i+b mod n` for some unit `a` and any `b`; such affine maps preserve the
native additive character structure. Every accepted permutation is applied to
the same roots, point multiplicities, targets, and exact witness set. Thus the
controls preserve total capacity and total witness count while destroying the
chosen cyclic labeling.

The positive control is the exact circulant rank-one vector
`((-1)^c)_c` for even `n`, and the all-one vector for odd `n=5`. Its measured
rank must be one.

Cells with `W=0` or `W=M` have zero residual for every labeling and are
reported but excluded from compactness decisions. All others are eligible.

## Measurements

For every cell record:

- curve, target, target seed, factor-base size, lifting exponents and point
  multiplicities;
- exact witness count, canonical witness hash, planted replay, and direct
  target replay for every admitted witness;
- native capacity, witness, and centered-residual vectors;
- exact native circulant rank and normalized rank `rank/(n-1)`;
- all 32 control ranks, their exact order statistics, and the native/control
  ratios; and
- positive-control rank.

Run the complete producer twice and require byte-identical output. Wall time is
diagnostic only. No result may be described as a speed comparison.

## Independent verification and mutations

A separately structured verifier must reconstruct the factor bases and
targets, find witnesses by direct four-point enumeration rather than the
producer's pair table, regenerate every permutation, recompute every vector
and exact circulant rank, and check the frozen decision. It must reject
mutations to:

1. a target;
2. a permutation seed or accepted permutation;
3. a witness hash/count;
4. a capacity vector;
5. a residual vector;
6. a native or control rank;
7. the positive control; and
8. the decision.

## Lean obligations

Before target evaluation, Lean must kernel-check generic finite identities:

1. bucket mass equals the number/weight of the underlying objects;
2. the character transform of bucket counts equals the sum of the character
   over the underlying object labels; and
3. the centered residual has total mass zero.

These theorems certify bookkeeping identities, not empirical sparsity, a
moment oracle, relation yield, or runtime.

## Frozen decision rule

Let an **OOS eligible cell** be an eligible cell with `n=20` or `40`. Let
`q10` be the fourth smallest of 32 frozen-control ranks. All correctness,
replay, A/A, positive-control, and mutation checks are mandatory.

`CHARACTER_FOURIER_COMPACT_ADVANCE` applies only if there are at least five OOS
eligible cells and all of the following hold:

```text
every OOS eligible native rank <= floor(n/2),
median OOS native rank/(n-1) <= 1/2,
native rank < q10 in at least 4/5 of OOS eligible cells.
```

The required next step would be a separately frozen direct character-moment
oracle and exact sparse reconstruction with complete cost accounting.

`CHARACTER_FOURIER_DENSE_STOP` applies if there are at least five OOS eligible
cells and all of the following hold:

```text
every OOS eligible native rank/(n-1) >= 3/4,
median over OOS eligible cells of
  native_rank / median(control_ranks) >= 19/20,
native rank < q10 in at most 1/5 of OOS eligible cells.
```

This stops only the direct native product-bucket Fourier locator on the frozen
panel. It is not a lower bound for other coordinates or nonlinear algorithms.

All other valid outcomes are `CHARACTER_FOURIER_INCONCLUSIVE`; any custody,
exactness, replay, control, or verification failure is `INVALID_EXPERIMENT`.

## Claim boundary

Even `COMPACT_ADVANCE` would be a necessary compression measurement, not an
ECDLP algorithm: it would still need a subenumerative target-query moment
oracle, witness recovery, relation collection, sparse linear algebra, descent,
and scalar verification. No generic-prime-field or subexponential runtime
claim follows from this protocol.
