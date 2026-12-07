# Terminal-separator bound, not a treewidth bound

Date: 2026-12-04 (corrected after review of PR #6727). Status: the compute-model
`tw >= b/2` claim is **withdrawn**; what remains is a terminal-separator bound.
The EC-specific `tw >= b/2` conjecture is open.

## What is actually proved

Let `M` be the point-valued translation matrix over the fixed bipartition

    A = the input bits of P1,    B = the input bits of P2 plus the output P3,
    M[P1, (P2,P3)] = 1  iff  P3 = P1 + P2.

Each column has at most one 1 (`P1 = P3 - P2` is unique), so the rows are
disjointly supported and `rank M = |FB| = 2^{b/2}`; every row is nonzero. This
part is correct.

**Terminal-separator lemma.** If a set `S` of vertices separates the fixed
terminal set `A` from the fixed terminal set `B` in the encoder graph, then
`|S| >= log2 rank M = b/2`.

The rank factorization is valid for this point-valued matrix: each nonempty
rectangle has at most one row, so the existential projection does not create
the union-of-rectangles rank inflation. The reviewer's stronger concern — that
a terminal separator need not be a bag — is the point below.

Lean: `Lopsided.rank_bag_lower` (`R <= 2^t` and `2^k <= R` imply `k <= t`) is
the conditional arithmetic. It does **not** prove that the required bag exists.

## What is not proved: `tw >= b/2`

**Treewidth is not bounded below by terminal separators.** The review's path
counterexample: the path on vertices 1..6 with consecutive two-vertex bags has
treewidth 1, but for `A = {1,3,5}` and `B = {2,4,6}` every A-B vertex
separator must hit the three disjoint edges `(1,2)`, `(3,4)`, `(5,6)`, so it
has size at least 3. No bag has size 3, and no single bag separates A from B.

**The functional version.** `m` independent XOR gates `z_i = x_i XOR y_i` give
a primal graph of `m` disjoint triangles, treewidth 2, while the matrix indexed
by `x` and `(y,z)` has rank `2^m` (each column has at most one row). For
`m >= 3`, the rank is far above `2^2`. The rank argument therefore bounds the
terminal cut between `A` and `B`, not the treewidth of the encoder graph.

The missing statement is a graph lemma for the actual encoder: a bag of size
`< b/2` cannot separate the P1-inputs from the (P2,P3)-inputs, or another
lower bound that does not route through a terminal separator. That lemma is
false for general graphs (the counterexamples above); whether it holds for the
elliptic-curve encoder is open.

## Fixed-target correction

For a fixed target `R`, the matrix `[P1 + P2 = R]` is a partial permutation
matrix. Its rank is `|FB intersect (R - FB)|`, the number of ordered
decompositions, not 1. If `R = O` and the factor base is negation-closed, the
rank is `|FB|`. A rank-one assertion needs a uniqueness/ordering premise, and
none of this yields an asymptotic width bound.

## What this means for the campaign

- The rank checks (`rank-check`) and the terminal-separator lemma remain
  valid; they verify the matrix rank, not a treewidth bound.
- The b=8/12 separator audit (`separator-audit`) is a graph measurement: the
  min-fill bags with `iS=0` and input-unbalanced small bags do not separate
  the fixed terminal sets. It does not prove the bag lemma.
- The earlier `b/4`/`b/3` caps and the measured encodings are unchanged.
- The compute-model `tw >= b/2` headline in PR #6727 and the cross-reference
  in PR #6690 are retracted; the EC-specific conjecture is open.

## Reproduction (Rust)

```
cargo run --release --bin rank-check
cargo run --release --bin separator-audit -- results/seps/rows_b8.json
lake env lean Lopsided.lean
cat Lopsided.lean audit.lean > /tmp/a.lean && lake env lean /tmp/a.lean
```
