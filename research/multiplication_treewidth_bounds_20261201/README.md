# Treewidth of the decomposition relation: proved, measured, open

2026-12-01. This note states the sharpest version of what the campaign has
established about the bit-level treewidth of the 2-decomposition relation, and
what remains open. The working measure is the treewidth `t` of the primal graph
of the relation network: exact contraction costs `2^t · poly`, the generic
baseline is `sqrt(r) = 2^{b/2}`, and a sub-`sqrt(r)` oracle requires `t < b/2`.

## The relation

For `R` fixed, the relation is `R = P1 + P2` with `x(P1), x(P2) < 2^{b/2}`.
With `x1, x2` the free small abscissae, Semaev's `S3` is a polynomial of
bidegree (2,2):

    S3(x1, x2, xR) = d^2 xR^2 - 2((x1+x2)(x1 x2 + a) + 2b) xR
                     + (x1 x2 - a)^2 - 4b (x1 + x2),   d = x1 - x2.

The `(x1 x2 - a)^2` term is a square of the b-bit product bus `p = x1 x2`, and
`x1, x2` are only b/2 bits wide. This bidegree-(2,2) structure is forced by the
group law, not by the choice of encoding: "R = P1 + P2" with R fixed is a
bicondition of degree 2 in each abscissa.

## Measured (schoolbook unless noted; lower bound / best heuristic upper)

| network | b=8 | b=12 | b=16 | b=24 |
|---|---|---|---|---|
| b-bit modular product (one) | 16 / 48 | 22 / 118 | 26 / 143 | 36 / 320 |
| (b/2)-bit product | 8 / 13 | 11 / 26 | 14 / 49 | 18 / 130 |
| b-bit squaring (integer) | 12 / 42 | 17 / 76 | 20 / 126 | 28 / 315 |
| S3 relation | 21 / 83 | 29 / 124 | 37 / 152 | – |
| x-only relation | 20 / 82 | 27 / 116 | 35 / 220 | 51 / 419 |
| S3, Karatsuba layout | – | – | 40 / 203 | – |
| S3, carry-save layout | – | 31 / 167 | 37 / 402 | – |
| S3, split product bus | – | 31 / 141 | – | – |

The split-bus row keeps `p = pL + 2^h pH` with free b/2-bit halves so that every
variable×variable product is between b/2-bit buses (`x1x2`, `pH^2`, `pL^2`,
`pH pL`, `d^2`, `s pH`, `s pL`). It is **wider** than the direct encoding
(lower 23/31 at b=8/12 vs 21/29): replacing one large product by three small
ones adds chaining through the shared halves. This refutes the "one bad
gadget" picture; consistently, deleting any single product from the x-only
relation lowers the bound by only 1–4.

## Proved or standard

1. **Clique bound (3-ary AND-gate model).** A schoolbook product of a `u`-bit
   and a `v`-bit bus has `K_{u,v}` in its primal graph, hence `t >= min(u,v)`.
   A squaring of a `u`-bit bus has `K_u`, hence `t >= u - 1`. For the direct
   S3 encoding the product bus `p` is b bits and `p^2` forces `K_b`.
2. **Recursive layouts weaken the clique bound.** Karatsuba/Toom squarings
   only form `K_{b/k}` for the leaf width; their measured widths are governed
   by the fill-in of the shared half-sum/evaluation buses (1.42–1.5 b), not by
   a clique.
3. **Communication bound.** For the 1-bit predicate `z + theta p = x y` the
   1-entry set `{(x,y) | (z,theta) = division of xy by p}` is a fooling set:
   distinct products give distinct columns, and mixed pairs are not solutions.
   Under a partition of the inputs into `(I_A, I_B)` this gives
   `D >= min(|I_A|, |I_B|) - O(1)`. A fan-in-2 circuit of treewidth `t` gives a
   protocol with at most `2t + 1` bits under the separator's partition, so
   `t >= (min(|I_A|,|I_B|) - 1)/2`.
4. **The separator's partition is not controlled**, and a balanced separator
   may put as much as 7/8 of the 4b input bits on one side, which yields only
   `t >= b/4`. This is the rigorous floor.

## Open

**Is there a circuit for `w`-bit modular multiplication with treewidth below
`w`?** Equivalently, for the small-x relation (`w = b/2`), can the whole
network be brought below `w`? Rigorous floor `b/4`; every measured layout is
`>= 1.25 b` (row-ripple array, Karatsuba, unequal-split Karatsuba, Toom
evaluation, carry-save, integer-expanded, split-bus). The sub-`sqrt(r)`
threshold is `b/2`, which sits inside the rigorous gap.

Two independent lines of evidence say the width is a global property of the
operand-sharing graph rather than of any single gadget: removing one product
from the x-only relation changes the bound by 1–4, and replacing a large
product by three small ones raises it. A sub-`sqrt(r)` encoding would
therefore need a globally different multiplication/composition circuit, not a
local gadget substitution.
