# Protocol: Dickson-quotient block-Krylov S5 operator

Date frozen: 2026-12-02 UTC. Branch:
`codex/pplus-s5-block-krylov-exp-20261202`. Draft PR: #6626.
Tracking-only PR #6625 was auto-promoted and merged before this protocol or
any experiment source existed. Standing: prospective deterministic local
algebra experiment, `[pcc:unverified]`.

This protocol is frozen before candidate source, a scientific execution, or
an outcome exists. It authorizes one bounded native-Rust experiment on the
public Prime31 fixture. It does not authorize an overall ECDLP claim, an
`m=7` crossover claim, S3, a pair table, a root grid, randomized projection,
cross-target amortization, or a speed claim. No PCC claim is registered
because the coordinate-input-evaluator gate is unavailable.

## 1. Question

The previous experiment scalarized the twice-eliminated S5 polynomial and
found full scalar Hankel width `8M^2` at `M in {2,4,8}`. This experiment asks a
strictly different question: before scalarization, does the actual first
resultant, represented in the Dickson quotient, induce a multiplication
operator whose exact minimal generator, quasiseparable representation, and
zero-query state grow with adjacent ratio strictly below four?

A useful outcome must charge the complete state and work for one target:

```text
target-specialized S5 construction
+ first Dickson norm
+ exact Krylov/minimal-generator construction
+ zero decision
+ positive witness recovery or complete finite miss
+ all compression and reconstruction workspaces.
```

Fast Berlekamp--Massey or a low displacement rank in isolation is not a pass.
The operator-vector dimension, projection coverage, factor compression, and
witness/miss state remain charged.

## 2. Literature and repository boundary

The repository research-KB wrapper was tried for three relevant queries and
returned exit 127 because no KB executable is configured. No exhaustive
novelty claim is made.

Primary sources reviewed before design:

- Bostan--Flajolet--Salvy--Schost, *Fast Computation of Special Resultants*:
  <https://cs.uwaterloo.ca/~eschost/publications/BoFlSaSc05.pdf>.
- Thome, *Subquadratic Computation of Vector Generating Polynomials and
  Improvement of the Block Wiedemann Algorithm*:
  <https://members.loria.fr/EThome/files/jsc.pdf>.
- Eberly--Giesbrecht--Giorgi--Storjohann--Villard, *Faster Inversion and Other
  Black Box Matrix Computations Using Efficient Block Projections*:
  <https://www.cecm.sfu.ca/~pborwein/MITACS/papers/Eberly07.pdf>.
- van der Hoeven--Lecerf, *Fast computation of generic bivariate resultants*,
  especially the multiplication-operator/Wiedemann construction and its
  generic-projection condition:
  <https://www.texmacs.org/joris/resultant/resultant.pdf>.
- Pernet--Signargout--Villard, *Exact computations with quasiseparable
  matrices*, for exact off-diagonal ranks and generator storage:
  <https://arxiv.org/abs/2302.04515>.

The repository records reviewed were
`research/pplus_s5_special_resultant_20261202/{PROTOCOL.md,REPORT.md}` and the
prior torus-support, special-resultant-ladder, and Dickson-displacement
studies. They prevent treating the old rank-15 input split as a surviving
resultant rank, and prevent relabeling the scalar Hankel displacement rank two
as a subquadratic query. [pcc:unverified]

## 3. Frozen algebra

Use

```text
p = 2147483647
E: y^2 = x^3 + 2147483644*x + 21
G     = (1391443431, 177979044)
[17]G = (1960828035, 1167167028).
```

For `M=2n` with `M in {2,4,8}`, let `D_n` be the Dickson polynomial with
parameter one:

```text
D_0(X)=2, D_1(X)=X, D_(j+1)(X)=X*D_j(X)-D_(j-1)(X).
```

If `X=z+z^-1`, then `D_n(X)=z^n+z^-n`; therefore roots of
`z^M+1` map in inversion pairs to the `n` roots of `D_n`. The implementation
must verify `gcd(D_n,D_n')=1` and the recorded roots directly over `Fp`.

Let `a_n` be the least ordinary integer representative among the roots of
`D_n` in `Fp`. The frozen values are independently rechecked, not trusted:

```text
n=1: a_n=0
n=2: a_n=65536
n=4: a_n=190298901.
```

For public target abscissa `r`, construct the actual fifth Semaev polar in
ordinary trace coordinates and freeze its first coordinate:

```text
f_(n,r)(X2,X3,X4) = S_5(a_n,X2,X3,X4,r).
```

No Laurent clearing or scalar coefficient-ring substitution is used here.
Define the finite etale algebras

```text
A_n = Fp[X]/(D_n(X)),
B_n = A_n tensor_Fp A_n,
N   = dim_Fp(B_n)=n^2.
```

Eliminate `X4` while retaining both other coordinates:

```text
q_(n,r) = Norm_(A_n/Fp)(f_(n,r)) in B_n.
```

Equivalently, `q_(n,r)` is the determinant of multiplication by
`f_(n,r)` on the `X4` quotient. Finally define the Dickson operator

```text
T_(n,r): B_n -> B_n,  h |-> q_(n,r) * h.
```

Over an algebraic closure, `T_(n,r)` is diagonal with the `n^2` values of the
first resultant on the two retained Dickson root sets. Thus

```text
q_(n,r) is a zero divisor in B_n
iff T_(n,r) is singular
iff there exist X2,X3,X4 with every D_n(Xi)=0 and S_5(a_n,X2,X3,X4,r)=0.
```

This is an exact one-leaf S5 slice, not the complete relation search.

## 4. No-pair-tensor representation

An element of `B_n` must be held as an exact rank factorization

```text
h = sum_(j=1)^rho u_j(X2) * v_j(X3),  u_j,v_j in A_n.
```

Candidate and verifier may use different deterministic compression
algorithms. They must never retain the dense `n by n` coefficient tensor, an
`n by n` evaluation grid, or a list of root pairs. Rank-one products are
streamed into a factorization and immediately compressed. All live factor
columns, pending terms, pivot rows, and the at-most-`n by n` compression core
are counted. A full-rank factorization is allowed only as a measured stop; it
is not called subquadratic merely because it is factored.

The multiplication operator is also not materialized. An entry or row needed
for an exact rank calculation is generated from the factorization, consumed,
and discarded. Record these forbidden-operation counters:

```text
pair_tensor_materialized=0
root_grid_materialized=0
operator_dense_materialized=0
s3_oracle=0
cross_target_cache=0.
```

## 5. Complete trace-Krylov certificate

Let `tau_k=Trace(T_(n,r)^k)`. Generate exactly `tau_0,...,tau_(2N)` from
factorized powers of `q_(n,r)`. For a separable term, use

```text
Trace(M_(u tensor v)) = Trace(M_u) * Trace(M_v),
```

so no pair tensor or root grid is needed.

Because `D_n` is squarefree, `B_n` is etale and `T_(n,r)` is diagonalizable.
If an eigenvalue occurs with multiplicity `m`, then `1 <= m <= N < p`, so its
weight in the trace sequence is nonzero in `Fp`. Consequently the minimal
recurrence of the complete trace sequence is exactly the operator minimal
polynomial `mu_(n,r)`, not a probabilistic divisor of it.

The candidate computes `mu_(n,r)` with Berlekamp--Massey. The independent
verifier must instead use exact Hankel ranks/linear solves, then verify all of:

1. `mu_(n,r)(q_(n,r))=0` in factorized `B_n`;
2. every frozen trace recurrence equation holds;
3. the trace Hankel rank equals `deg(mu_(n,r))`; and
4. no lower-degree recurrence fits the complete record.

This trace certificate is the invariant-factor coverage oracle. It removes
the usual randomized-projection assumption.

## 6. Block-Krylov and off-diagonal screens

Use block width `b=min(2,N)` and the first `b` monomial coordinate vectors as
both deterministic input and output blocks. Stream

```text
S_k = E^T T_(n,r)^k E,  0 <= k <= 2N.
```

Build the increasing block Hankel matrices from `S_(i+j)` and record their
exact ranks. The stabilized rank is the block realization degree. The block
projection is declared complete only when that degree equals
`deg(mu_(n,r))`. Otherwise record `projection_refusal=1`; no projected
minimal polynomial or speed conclusion follows. A matrix minimal-generator
solve is run only if all preregistered sub-four gates below survive. If the
complete trace degree has already saturated `N`, the run stops before that
solve because no block generator can reduce the operator minimal-polynomial
degree.

Independently stream every strict upper and lower off-diagonal block of
`T_(n,r)` in lexicographic Dickson-monomial order. Record the exact rank at
every cut, the middle-cut ranks, and the quasiseparable order

```text
s_n = max_c(max(rank(T[0:c,c:N]), rank(T[c:N,0:c]))).
```

Row-echelon state for one block is charged and discarded before the next cut.
The diagnostic may prove saturation, but it may not become a hidden dense
operator cache.

## 7. Exact zero, witness, and miss controls

The empty-inclusive decision is

```text
zero = 1 iff mu_(n,r)(0)=0.
```

If `zero=0`, construct the inverse from `mu_(n,r)` and verify
`q_(n,r)*q_(n,r)^-1=1` in factorized `B_n`. This is the complete finite miss
certificate.

If `zero=1`, recover one leaf without a pair grid: visit the `n` `X2` roots
one at a time, compute a univariate gcd with `D_n` to isolate `X3`, then a
second univariate gcd to isolate `X4`. Emit one lexicographically least
`(a_n,X2,X3,X4)` and directly verify the S5 zero. At most one univariate root
list and one gcd result may be live; no root-pair list is permitted.

For every target and depth, also run:

- negative control `f_minus=1`, which must return a verified miss and inverse;
- planted positive `f_plus=f_(n,r)*(X2-a_n)`, whose norm must return zero and
  recover a directly checked witness.

The controls are charged separately and never substituted for the actual
target row.

## 8. Cost ledger and prospective decision rule

For every stage record exact field additions, multiplications, inversions,
polynomial reductions, factor terms admitted, peak factor rank, peak live
field scalars, compression-core scalars, off-diagonal workspace, trace and
block-moment state, witness/miss state, and wall/RSS observations. The
one-target ledger excludes build and independent verification from the
candidate algorithm count but reports them separately. Nothing is amortized
between `g` and `g17`.

All exactness checks, both controls, and candidate/verifier equality are
required. Then apply exactly one scoped outcome:

- `DICKSON_KRYLOV_BASE4_STOP`: the complete degrees are `N=n^2` for both
  targets at all depths, so they have adjacent ratio four, or every surviving
  exact representation has measured adjacent peak-state ratio at least four.
  This closes only the frozen trace-complete/factorized/block representation.
- `DICKSON_BLOCK_GENERATOR_LEAD`: for at least one target, the block projection
  covers the complete trace degree, every exact one-target state and work
  ledger has both adjacent ratios strictly below four, off-diagonal generator
  state also passes, and the actual/positive/negative zero-query controls all
  complete. This is a lead, not `ALGORITHM_PASS`; a new protocol is required
  before a larger run or an ECDLP comparison.
- `BLOCK_PROJECTION_REFUSAL`: the deterministic block moments do not cover the
  complete trace degree. The trace result remains valid, but the block arm has
  no outcome.
- `INDETERMINATE_CAP`: a frozen resource cap is reached after retaining the
  partial transcript. No extrapolation follows.
- `INVALID_STOP`: an exactness, separation, control, replay, or forbidden-
  operation check fails.

No outcome of this bounded experiment is an overall algorithm pass.

## 9. Independence, custody, and proof model

Candidate and verifier must be separate Rust binaries with no shared source
module. The candidate uses a permutation determinant and sequential Krylov
powers. The verifier uses a subset-dynamic determinant and independently
recomputed powers/Hankel solves. A third analyzer reparses both records,
recomputes the frozen ratios, tests transcript corruption, and applies only
the rule above.

Run each target in a fresh one-thread process with at most 1 GiB RSS and 20
minutes per process. Build into memory-backed storage. Before the first target
process, commit and publish all source, record SHA-256 hashes, run the
repository checkpoint gate, and require the exact owner-authorized Git-only
custody literal
`PPLUS_S5_BLOCK_CUSTODY=git_only_owner_override_20261202`. Preserve stdout,
stderr, status, wall/RSS, toolchain, source commit, and artifact hashes. The
run is deterministic: `seed_manifest=null`.

All inputs and witnesses are public. The retained proof is deterministic
replay plus independent algebraic certificates. It is **not** a
zero-knowledge proof: `zkp=0`, no private witness is hidden, and no zkVM,
trusted execution backend, or signed PCC verifier is in scope. Every result
remains `[pcc:unverified]`.
