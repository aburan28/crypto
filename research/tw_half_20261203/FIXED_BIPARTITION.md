# The fixed-bipartition proof of `tw >= b/2`

Date: 2026-12-03. Result: for networks that **compute** the decomposition
function `(P1, P2) -> P3 = P1 + P2` for all factor-base points, `tw >= b/2`
(for a point factor base of size `2^{b/2}`). The lopsided-separator escape is
impossible because the input bipartition is fixed, not chosen by the
decomposition.

## The theorem

Let `FB` be the small-x point factor base, `|FB| = 2^{b/2}` (both signs of
each lift). Let `N` be a network that computes `P3 = P1 + P2` for every
`P1, P2 in FB`, with the bits of `P1, P2` as inputs and the bits of `P3` as
output. Then every tree decomposition of `N` has width `>= b/2`.

## Proof

1. **Fix the bipartition.** Let `A` be the input bits of `P1` (`b/2` bits) and
   `B` the input bits of `P2` and `P3` (`b/2 + b` bits). These are fixed sets
   of vertices, independent of the decomposition.

2. **The solution matrix.** Let `M` be the `A x B` matrix
   `M[P1, (P2, P3)] = 1` iff `P3 = P1 + P2`. Its row for `P1` is the
   indicator of the graph of the translation `P2 -> P1 + P2` over `FB`.

3. **Rank.** Each column `(P2, P3)` has at most one 1, at the unique
   `P1 = P3 - P2`; hence the rows are disjointly supported and
   `rank M = |FB| = 2^{b/2}` (every row is nonzero). This is unconditional;
   the numerical checks confirm it:

   | b | factor base | rank |
   |---|---:|---:|
   | 8 | 18 points | 18 / 18 |
   | 12 | 64 points | 64 / 64 |
   | 8 (x-only) | 9 x-values | 9 / 9 |
   | 10 (x-only) | 18 x-values | 18 / 18 |
   | 12 (x-only) | 32 x-values | 32 / 32 |

   The x-only check uses columns `(x2, x3)` with `x3` over all of `F_p`; the
   point check uses `(P2, P3)` with `P3` over the whole group. Both are full
   rank.

4. **A bag separates the fixed sets.** In any tree decomposition of `N`,
   there is a bag `S` that separates the vertex set `A` from the vertex set
   `B` (the standard running-intersection/separation property). Its size is
   at most the width `t` of the decomposition.

5. **Rank factors through the bag.** Since `S` separates `A` from `B`, every
   solution extends independently on the two sides given the values of `S`,
   so

       M[P1, (P2,P3)] = sum_{sigma in 2^S} F_A(P1, sigma) F_B((P2,P3), sigma),

   a sum of `2^{|S|}` rank-one matrices. Hence `rank M <= 2^{|S|} <= 2^t`.

6. **Conclusion.** `2^{b/2} = rank M <= 2^t`, so `t >= b/2`. The decomposition
   was arbitrary, so `tw(N) >= b/2`. ∎

Lean arithmetic core: `Lopsided.rank_bag_lower` (`R <= 2^t` and `2^k <= R`
imply `k <= t`), audit `[propext, Classical.choice, Quot.sound]`, no
`sorryAx`.

## Why the lopsided escape fails

The prior rank argument chose the separator's split adaptively: a bag could
put all inputs on one side, the projected matrix became trivial, and the bound
collapsed to the b/4 floor. Here `A` and `B` are **fixed input sets**. The
decomposition must contain a bag separating them; that bag cannot put all
inputs on one side, because `A` and `B` are on opposite sides by construction.
The small input-unbalanced bags found by the audit do not separate `A` from
`B`, so they are irrelevant to this bound. The decomposition must have a
separating bag somewhere, and its size is at least `log2 rank M = b/2`.

This is exactly the "must compute" condition doing its work: the matrix has
one row per factor-base point because the network computes the sum for every
`P1`, not just the one solution of a fixed target. For the fixed-target
predicate the matrix has one row (`rank 1`) and the bound is trivial — the
prior semantically sparse case.

## The rank is unconditional

The row independence is not a numerical premise; it is immediate from the
matrix shape. For a fixed column `(P2, P3)`, the equation `P3 = P1 + P2` has
at most one solution `P1 = P3 - P2`. Hence every column of `M` has at most one
1. A 0/1 matrix with at most one 1 per column has disjointly supported rows,
so its rank equals the number of nonzero rows. Every row is nonzero (for each
`P1`, pick any `P2 in FB` and set `P3 = P1 + P2`). Therefore

    rank M = |FB| = 2^{b/2}

unconditionally. The numerical checks at b = 8, 10, 12 (point 18/18, 64/64;
x-only 9/9, 18/18, 32/32) merely confirm the general fact.

## Constants and scope

- The point factor base has `|FB| ~ 2^{b/2}`; at b = 12 exactly 64 = `2^6`.
  The bound is `t >= log2|FB| = b/2 - O(1)` in general; with the full point
  base at b = 12 it is exactly `b/2`.
- The x-only base has density ~1/2, giving `b/2 - 1`; the point base (both
  signs) gives the full `2^{b/2}`.
- Scope: the compute/function model. The fixed-target predicate (one target,
  rank 1) is outside the theorem and remains the prior uniform circuit
  lower-bound question. The theorem proves the goal's "networks that must
  compute the decomposition relation" reading.

## Reproduction

```
cargo run --release --bin rank-check
# point b=8 18/18, point b=12 64/64, x-only b=8 9/9, b=10 18/18, b=12 32/32
lake env lean Lopsided.lean
cat Lopsided.lean audit.lean > /tmp/a.lean && lake env lean /tmp/a.lean
```

The Rust rank check is `crates/hashed-ecdl-tensor/src/bin/rank-check.rs`; its
output is `rank_check_rust.log`. The earlier Sage scripts were the initial
reproduction and are removed; the Rust binary is the canonical check.
