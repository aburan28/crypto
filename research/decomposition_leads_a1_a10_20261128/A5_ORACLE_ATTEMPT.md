# A5 implicit-joint-oracle construction attempt

Standing: **partial; no oracle constructed** `[pcc:unverified]`.

The required object is not merely an implementation that avoids printing a
large polynomial system. It must answer the target-dependent decomposition
query with preprocessing exponent `s'`, query exponent `t`, and
`s' + t < m - 1` for `m >= 5`, while recovering and verifying an actual
decomposition.

## Interface that a construction must satisfy

For a factor base `B` of size `N` and target point `Q`, define the sparse
relation tensor

```text
T_Q(i_1,...,i_m) = 1 iff some signed sum of P_(i_j) equals Q.
```

A qualifying oracle must provide:

1. target-independent preprocessing of size and cost `N^(s'+o(1))`;
2. a target-coordinate-only query using `N^(t+o(1))` work;
3. a witness `(i_1,...,i_m)` or a certified `none` result;
4. direct point-sum verification and complete recovery costs; and
5. a construction, not an assumption that the required tensor contraction or
   root operation is available.

## Candidate constructions checked

### Split-sum hash table

Precompute all signed sums of `a` base points and query all signed sums of the
remaining `m-a` points. The exponents are `s'=a` and `t=m-a`, hence
`s'+t=m`. Negation, x-coordinate projection, and permutation quotienting change
constant factors only. This candidate misses the strict window by more than one
full power of `N`.

### S3-chain dynamic programming

Contract the third-Semaev-polynomial path through intermediate x-coordinates.
The exact state space is the set of attainable partial sums. Before saturation
it has `N^j` states after `j` leaves; after saturation it has order `p`, with
`p ~= N^m` in the balanced decomposition regime. Keeping only a compressed
state would require the very low-rank algebraic representation that the oracle
is supposed to construct. Thus the path representation avoids one dense
polynomial but does not supply the missing exponent reduction.

### Product-tree / resultant representation

Build target-independent products of leaf constraints and specialize the target
only at query time. Explicit multiplication, resultant materialization, or
enumeration of candidate roots reproduces at least the `N^(m-1)` boundary that
the Theorem-20 window excludes. A compact straight-line expression is not an
oracle unless its target specialization and witness extraction also meet the
stated exponents.

## Discriminating missing lemma

One concrete route would be a target-independent decomposition of the family
`T_Q` into algebraic tensors of rank `N^(s'+o(1))`, together with a
target-coordinate selector and contraction/witness-recovery algorithm of cost
`N^(t+o(1))`, for a pair strictly inside the window. The proof must include
rank, construction cost, selector correctness, recovery, and verification.

No such decomposition was found in this desk pass. Under the owner's rule, no
A5 experiment is launched. The row remains open at the construction obligation;
the failure of these three explicit candidates is not a nonexistence proof.
