# Formal contracts for the large-prime and sumset iteration

This document separates exact algebraic statements from heuristic complexity
assumptions and unimplemented adapters. It is a specification for subsequent
proof and implementation work, not a compiled Lean development.

## 1. Common setting

Let `E` be a cyclic elliptic-curve group of prime order `N`, with generator
`G`, target `Q = xG`, and ordered factor base `F = (P_1,...,P_k)`. Write
`ell_i = log_G(P_i)`. All coefficient equations are modulo `N`.

A row `r = (a,b,c_1,...,c_k)` represents

```text
a + b x - sum_i c_i ell_i = 0.
```

A correctness checker must verify this equation against the original group
relation, not merely against a previously computed row matrix.

## 2. One-large-prime collision contracts

A raw witness consists of `(a,b)`, `m-1` factor-base indices, and a large
label `L` such that

```text
aG + bQ = P_(i_1) + ... + P_(i_(m-1)) + L.
```

Given two raw witnesses with the same `L`, define differences `Delta(a)`,
`Delta(b)`, and `Delta(c)`. Exact conclusions are

```text
Delta(a) + Delta(b) x - sum_i Delta(c_i) ell_i = 0,
sum_i Delta(c_i) = 0.
```

The second identity is the source of the logarithm gauge. Zero rows and
duplicate records must be discarded before rank computation.

### Generic target-only row

A collision row is target-only when `Delta(c) = 0`. The two records then have
the same small summands and large label, hence the same `R = aG + bQ`.
Therefore

```text
Delta(a) + Delta(b) x = 0.
```

If `Delta(b) != 0`, the target is `-Delta(a)/Delta(b)`. This is a valid generic
collision certificate, but not evidence for nontrivial factor-base rank.
Reports must provide ranks and recovery counts with and without these rows.

At the conditional optimum `R_1 = B^2`, `p = B^(m+2)`, the duplicate-`R`
birthday term is heuristically `Theta(B^(2-m))`. This probability statement is
not part of the exact row theorem.

## 3. Gauge-aware rank and recovery contracts

For every collision row `r`,

```text
r . (0,0,1,...,1) = 0.
```

The true solution direction is `v = (1,x,ell_1,...,ell_k)`. Consequently, a
`k+2`-column collision-only matrix has rank at most `k`. Requiring rank `k+1`
or nullity one is an incorrect acceptance test.

### Target determinacy test

Compute an exact nullspace basis over `Z/NZ`. If every basis vector with
nonzero first coordinate has the same ratio `v_1/v_0`, and every basis vector
with zero first coordinate also has zero second coordinate, then the target is
determined. The common ratio is the candidate `x`.

This allows target recovery while logarithms retain gauge freedom. It does
not assert unique factor-base logarithms.

### Gauge anchor

Let `r_*` be any valid full relation with `sum_i c_i^* != 0`. Then
`r_* . u != 0`, so it excludes the gauge shift. If the collision matrix has
rank `k`, the anchor is independent of its rows and the anchored matrix has
rank `k+1` and nullity one. An ordinary non-cancelled `m`-small-summand full
relation has coefficient sum `m`, nonzero for fixed `m < N`.

The synthetic control verifies this rank transition explicitly. It also checks
that an anchor does not repair a matrix with no nontrivial factor-base rows.

## 4. Count-guided witness sampler

Assume an exact prefix-counting oracle `C(pi)` for a finite prefix-free binary
encoding of witnesses.

1. Set `W = C(empty)` and sample `r` uniformly from `[0,W)`.
2. At each node, compare `r` with `C(pi || 0)` and descend into the branch
   containing rank `r`, subtracting the left count for the right branch.
3. Return the encoded witness at the selected leaf.

Exact conclusion, assuming uniform rank and exact counts: the returned witness
is uniform over encoded witnesses. Polynomial witness length implies
polynomially many counting calls.

This does not imply uniformity over large labels, large-label occupancy,
nontrivial matrix rank, or subexponential counting unless `C` has that bound.

## 5. Proposed distinct-label adapter

To match the large-label birthday model, require:

- `D(pi)`: exact count of distinct large labels compatible with prefix `pi`;
- `C_L(pi)`: exact count of witnesses with fixed selected label `L` and
  compatible with prefix `pi`.

Sample a label uniformly by rank-guided descent using `D`, then sample a
within-label witness using `C_L`. Under those oracles, labels are uniform and
witnesses are uniform conditional on the selected label.

The current arbitrary-bound network counts encoded witnesses, not distinct
group-element labels. Implementing `D` without exhaustive enumeration remains
open.

## 6. Sumset-lifting relation contract

For fixed `s >= 1`, a represented sumset table contains entries
`L -> (j_1,...,j_s)` such that

```text
L = P_(j_1) + ... + P_(j_s).
```

A lifted witness additionally contains `(a,b)` and `m-1` explicit factor-base
indices satisfying

```text
aG + bQ = P_(i_1) + ... + P_(i_(m-1)) + L.
```

Exact conclusion after substitution:

```text
aG + bQ = P_(i_1) + ... + P_(i_(m-1))
          + P_(j_1) + ... + P_(j_s).
```

The output is an ordinary full relation with `m+s-1` small terms. It needs no
large-prime collision. Its small-coefficient sum is `m+s-1` before modular
reduction and cancellation, so the collision-specific gauge argument does not
apply to a generic non-cancelled lifted row.

Infinity, repeated-point, cancellation, and duplicate-representation policies
must be explicit. The toy implementation excludes pair sums equal to infinity
and verifies every expanded row.

## 7. Materialized-sumset resource contract

Heuristic coverage assumption:

```text
gamma_s = min(1, B^(m+s-1)/p).
```

Assume table-assisted decomposition cost `F_s` per attempt. For `s >= 2`,
explicit construction gives

```text
preprocessing = O~(B^s),
attempts        = O~(p/B^(m+s-2)),
linear algebra  = O~(B^2),
memory          = O~(B^s + B).
```

At `p = B^(m+2s-2)`, all three time terms are at most `B^s`, so

```text
T = B^s = p^(s/(m+2s-2)).
```

For `m,s >= 2`, the exact exponent identity is

```text
s/(m+2s-2) - 2/(m+2)
  = (m-2)(s-2)/((m+2s-2)(m+2)).
```

Thus `s = 2` minimizes this materialized-table exponent for `m > 2`. This is
only optimality within the displayed resource model; it does not rule out
implicit membership, output-sensitive representations, special group
structure, or a different relation algorithm.

For `s = 2` and `p = B^(m+2)`, conditional cost is `T = M = B^2`. This matches
the one-large-prime time exponent but replaces raw collision storage by a
represented two-sum table and produces direct full rows.

## 8. Implicit two-sum engine acceptance gate

A claimed improvement over the materialized balance must report:

1. cold preprocessing time and space;
2. membership query time, including unsuccessful queries;
3. witness extraction time and output size;
4. batching assumptions and the number of queries actually batched;
5. relation coverage and duplicate/cancellation handling;
6. sparse linear algebra and target-recovery costs;
7. memory used by the decomposition engine itself.

At `p = B^(m+2)`, target relation-attempt count is `B^2`. Preserving that time
with subquadratic memory requires amortized `p^o(1)` query/witness cost and
sub-`B^2` cold preprocessing/storage. A per-query `Theta(B)` scan does not meet
this gate.

## 9. Lean and implementation obligations

The existing `ArbitraryBoundChallenge.lean` remains a source-only audit
specification with admitted counting and search rate declarations. This
iteration does not alter or discharge them.

A complete formalization needs definitions and proofs for:

- raw-witness correctness and collision subtraction;
- generic target-row classification and recovery;
- the gauge kernel and anchored rank statement;
- exact-rank sampling from prefix counts;
- represented-sumset correctness;
- a computable sumset-membership/search procedure with explicit runtime;
- preprocessing, memory, and relation-collection accounting.

No Lean compilation, kernel replay, `#print axioms` output, or arbitrary-bound
network implementation is claimed by this document.
