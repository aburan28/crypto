# Frozen protocol: exact two-selector `Report_T`

Frozen 2026-12-10 before candidate formula generation or solver execution.
Base commit: `8a0ea74de8f7f44fdb3f1a1f3db4c47d78c0feaf`.
Standing: prospective and outcome-free. `[pcc:unverified]`

## 1. Question

Can an exact solver discover every indexed pair in the Dickson incidence
predicate without materializing or testing the complete `A x B` rectangle,
and show work growth below the explicit quadratic scan?

This is the smallest executable form of the missing translation-stable
`Report_T` oracle. A positive component result is not an index-calculus or
ECDLP speed claim. A negative result rejects only the frozen encodings,
solvers and limits.

## 2. Canonical typed IR

One immutable query contains:

- a short-Weierstrass curve `y^2 = x^3 - 3x + b` over an odd prime field;
- a power-of-two Dickson degree `K`;
- two ordered public lists of finite affine points, including public labels;
- two unknown in-range binary indices `i` and `j`; and
- the predicate that `A[i]+B[j]` is finite and
  `D_K(x(A[i]+B[j])) = 0`.

The only semantic unknowns are the two index bit strings. Selector outputs,
projective coordinates and every arithmetic wire are functional. Secret
scalars, planted indices, pair tables, half tables, truth labels and complete
assignment enumeration are forbidden candidate inputs and must have zero
counters.

`PRE_SOURCE_AMENDMENT.md` has precedence over the initially proposed RCB
lowering. For selected affine points `(x1,y1)` and `(x2,y2)`, define

```text
same_x = (x1 == x2)
cancel = same_x && (y1 + y2 == 0)
n = if same_x then 3*x1^2 + a else y2-y1
d = if same_x then 2*y1       else x2-x1
Z = d^2
X = n^2 - (x1+x2)*Z.
```

For noncancelling curve points, `X/Z` is exactly the abscissa of their sum.
Set `N_0=X`, `H_0=Z` and, for `t=0..log2(K)-1`,

```text
N_(t+1) = N_t^2 - 2 H_t^2
H_(t+1) = H_t^2.
```

The accepted predicate is `!cancel && Z != 0 && N_log2(K) == 0`. This is
exactly the homogenized recurrence for `D_K(X/Z)` and handles ordinary,
doubling, inverse-pair and rational-2-torsion inputs without inversion.

## 3. Candidate backends and automatic rewrite search

All candidates are generated from the same IR. The finite-field family emits
native cvc5 `QF_FF`; the Mersenne family emits exact `QF_BV` arithmetic and is
bit-blasted to SAT by cvc5/CaDiCaL.

The preregistered rewrite product is:

1. balanced versus linear coordinate muxes;
2. inlined arithmetic expressions versus SSA equalities;
3. shared versus duplicated Dickson denominator squares;
4. finite-field `gb` versus `split`; and
5. for `p=2^q-1`, native finite-field versus q-bit end-around Mersenne
   arithmetic.

Before solver output exists, score every exact candidate by semantic inputs,
functional variables, assertions, SMT nodes, formula bytes, mux depth,
multiplication depth, maximum algebraic degree, additions, multiplications and
zero tests. Remove candidates dominated in all fields, but retain one arm from
each backend family. Solver feedback cannot alter the retained corpus.

## 4. Controls and fixtures

Correctness precedes performance:

1. Exhaust every pair on deterministic F31 and F127 `a=-3` controls, including
   identity-producing, doubling and ordinary pairs. Compare the homogeneous
   secant/tangent predicate, `QF_FF`, `QF_BV` and independent affine
   arithmetic.
2. Reproduce the committed F8191/E40 seed-0 lists from
   `research/m61_dickson_m8_incidence_20261204`: list lengths 24 and 24,
   `K=512`, with exactly 576 direct truth cells and the frozen expected 50
   retained occurrences.
3. Development prefixes are `n=4,8,12,16`; the untouched full `24 x 24` row is
   the first held-out control. Prefixes preserve list order and are not chosen
   by hit labels.
4. Enumerate solver models incrementally, block only the two decoded indices,
   and require a final `unsat`. Independently replay every reported pair and
   compare the complete ordered pair set with the direct truth oracle.
5. Reject fixed mutations: tangent coefficient `3` changed to `2`, one mux
   branch swap, one omitted in-range assertion, one missing cancellation
   check, one missing Dickson round and one copied blocking pair.

The direct scan and frozen hit set never enter candidate formula generation,
arm selection or solver advice.

## 5. Limits, measurements and stop rules

The pinned solver is official cvc5 1.4.2, git `282d5e0`, binary SHA-256
`754bc9abb49bcd2ae095bf07a9ba2f68759bf0f232e71f601ac642f802a59fc8`,
from archive SHA-256
`bcfc59e9a5ca8bfe2891bd024faa08bc86e48d79b5705f781b6f5738eeda13ad`.
Use one thread. Each development arm has 120 wall seconds and 4 GiB virtual
memory; the held-out `24 x 24` arm has 300 seconds and 4 GiB. No retry or cap
increase is allowed.

Record formula construction, AST metrics, solver wall/user/system/RSS,
decisions, conflicts, finite-field conflicts/GB calls, SAT backend statistics,
models, blocking clauses, final status, verifier work and all forbidden
counters. Unknown, timeout, OOM, malformed model, false SAT, false UNSAT or
missing final UNSAT stops that arm at the current size.

An arm advances only after exact complete output at every smaller rung. The
candidate family advances past the held-out row only if at least one arm:

- passes every equivalence and mutation control;
- enumerates all 50 held-out occurrences and proves the remainder absent;
- uses no pair table or candidate-side assignment scan; and
- has a preregistered Theil-Sen slope below 2.0 for both solver-native work and
  complete charged work over at least four completed sizes.

If no arm passes, close this representation. If one passes, freeze a separate
full `E2 x E2` p8191/B32 census and translated-query protocol before opening
that data. Prime31/M61 and complete ECDLP experiments remain unauthorized.

## 6. Promotion funnel

Promotion is strictly staged:

1. canonical typed IR and exact backend equivalence;
2. automatic rewrite and mux/contraction search;
3. structural invariant and exact-operation scoring;
4. exhaustive tiny, held-out and mutation controls;
5. subquadratic held-out scaling without forbidden enumeration; then
6. an arbitrary-list family proof and insertion into complete relation
   collection, rank, linear algebra, descent and recovery accounting.

Failure at any stage closes later stages. S3 is out of scope; compact source,
receipts and results are stored in Git.

