# Frozen protocol: Kummer-bit tensor-train decoder census

Frozen: 2026-11-30, before tensor implementation or execution.

Status: protocol only.  No tensor result exists in this file.  All future
measurements remain `[pcc:unverified]` unless separately admitted.

## 1. Candidate mechanism

Protocol 001 stopped ordinary cyclic displacement and Fourier sparsity for the
exact matrix

```text
M_R^(sigma,tau)[i,j] = H_X(x(R - sigma P_i - tau P_j)).
```

That does not determine hierarchical rank after exposing the Kummer tower's
`t=log2(d)` binary levels.  Write

```text
i = sum i_k 2^k,
j = sum j_k 2^k,
q_k = 2 i_k + j_k in {0,1,2,3}.
```

The same `d*d` values define an order-`t`, radix-four tensor

```text
T(q_(t-1),...,q_0) = M[i,j].
```

For every cut `1 <= k < t`, let `r_k` be the exact rank over `F_p` of the
unfolding whose rows are the first `k` radix-four digits and whose columns are
the remaining digits.  These are exactly the minimal tensor-train bond ranks
for the fixed digit order.  Bounded `r_k` would expose a hierarchical
representation that ordinary matrix rank and two-dimensional Fourier support
cannot see.

This protocol measures ranks of an explicitly materialized exact zero-test.
Even `TENSOR_ADVANCE` would not be an algorithm: a follow-up would still have
to construct the tensor cores directly from the elliptic/Kummer circuit,
answer empty queries, locate zeros and recover witnesses without first
building `Theta(d^2)` values.

## 2. Novelty and prior-work boundary

Repository search found Boolean tensor-network counting and Kummer-tower F4,
but no finite-field tensor-train or quantized tensor-train census of the exact
prime-field ECDLP pair-support zero test.  Web searches for elliptic index
calculus plus tensor train, matrix-product state, tensor network and Kummer
tower found no direct primary construction.  This is an absence of located
hits, not a priority or novelty proof.

Quantized tensor trains are established numerical/algebraic machinery; their
use here is the candidate difference.  The ECDLP factor base, Kummer tower,
summation-polynomial framework and pair-support problem remain prior work.
Protocol 001 and its `DENSE_STRUCTURE_STOP` are mandatory predecessor
controls, not evidence for this candidate.

## 3. Frozen panel and source binding

Use exactly the 12 `(field,d)` cells, factor-base selection, master seed,
fresh/planted targets, four sign blocks, square-free pair support, invalid-row
mask and infinity semantics from Protocol 001:

| cell | `p` | `a` | `b` | `d` values |
|---|---:|---:|---:|---|
| F0 | 65537 | 5 | 7 | 8, 16, 32, 64 |
| F1 | 786433 | 11 | 19 | 8, 16, 32, 64 |
| F2 | 2013265921 | 2 | 7 | 8, 16, 32, 64 |

The source must include the Protocol 001 implementation at source SHA-256
`1c78d30689b5a2ada7e08a51470ee7b8ed1a806c72c53d92cd7a765e8b8896b8`
or record a changed hash and prove byte-identical Protocol 001 semantic and
matrix metrics before tensor ranks count.  For every geometry cell, zeros,
baseline hits, witnesses, ordinary rank, both displacement ranks and Fourier
support must equal `evidence/raw-a.jsonl` from Protocol 001.

## 4. Arms and controls

For every exact matrix, compute complete rank profiles for:

1. `natural`: most-significant Kummer radix-four digit first;
2. `gray`: replace each exponent by `i xor (i>>1)` and `j xor (j>>1)` before
   interleaving, then use the same most-significant-first order;
3. `shuffled`: the Protocol 001 deterministic global entry shuffle, tensorized
   in natural order;
4. `rank1`: a deterministic nonzero local product
   `T(q_(t-1),...,q_0)=product_k w_k(q_k)` with domain-separated weights.

The `rank1` control must have every internal rank exactly one.  Rectangular
rank is recomputed with forward and reverse pivot orders.  Disagreement is an
instrument failure.

Record the full profile, maximum internal rank, middle-cut rank, capacity

```text
c_k = min(4^k, 4^(t-k)),
```

normalized rank `r_k/c_k`, and exact tensor-train parameter count

```text
sum_(k=1)^t 4 r_(k-1) r_k,  r_0=r_t=1.
```

## 5. Frozen decisions

`TENSOR_ADVANCE` requires:

- byte-identical reconstruction of every Protocol 001 geometry metric;
- zero semantic/replay failures and all rank-repeat checks passing;
- every natural-order internal rank at `d=32,64`, in both target arms, all
  three fields and all four sign blocks, at most 8;
- natural-order parameter count at most `256*t` in every selected cell;
- every rank-one control profile exactly all ones;
- the natural median maximum rank is no worse than 90% of the shuffled median
  at each selected `(target,d)` cell.

`TENSOR_DENSE_STOP` applies when all instrument and predecessor checks pass
and, for each target arm at both `d=32,64`, the cross-field/sign-block median
of

```text
max_k r_k / max_k c_k
```

is at least 0.75 in the natural ordering.  This stops only bounded-bond-rank
contraction in the frozen natural Kummer digit order.  A Gray-order reduction
is reported but cannot override the natural decision; it may motivate a
separately frozen candidate only if its selected-cell ranks are all at most 8.

Any other complete result is `TENSOR_INCONCLUSIVE`.  Any predecessor mismatch,
rank disagreement, malformed rank-one control, missing cell, source-hash or
A/A failure is `TENSOR_INSTRUMENT_FAILURE` and decides no mathematics.

## 6. Custody and proof boundary

Compile with warnings as errors, run twice, require byte-identical raw JSONL,
retain exact sources/compiler/commands/hashes, and use a separately structured
verifier for profile dimensions, rank bounds, parameter counts and the frozen
decision.  The evidence report must include every failed execution attempt.

A tensor advance permits a conditional Lean theorem of the form “supplied
exact cores plus a verified zero locator imply a correct decomposition.”  It
does not permit a subexponential or `r^(2/5)` theorem until direct core
construction, empty-inclusive location, witness recovery, relation rank,
linear algebra and a growing generic prime-field curve family are all proved.
