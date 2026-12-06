# The mechanism of the fibre excess: bilinear lift, saddle law, and the budget

Date: 2026-12-06 (UTC). Campaign: cuberoot-ECDLP round 2, door 4 / a5 cover-number route.
Subject: the open mathematical input of the chain of `research/no_concentration_20261204/`
(`hNC`, `hScale`, HNC_ROADMAP (★)): **where does the excess of a fibre come from?**

Toy primes only, exact integer arithmetic, one Lean file. No bound on a generic row is
proved here and none is claimed. Every number below is produced by a committed script and
is `[pcc:unverified]`; statements marked *[paper]* are derivations that are not
machine-checked.

## 1. Summary

1. **Reduction (Lean, machine-checked; `../no_concentration_20261204/CoarseFibre.lean`).**
   In the *coarse regime* — every free bit of both operands at a position at least `l`,
   pattern the low `l` bits of `z` — the pattern is a condition on the quotient
   `q = ⌊x y / p⌋` alone, modulo `2^l`, and the fibre of a pattern equals the number of
   cube points whose integer product lies in one of the strips
   `[(r + t 2^l) p, (r + t 2^l + 1) p)`. Seven theorems on the standard three axioms, no
   `sorryAx`, a toy on `p = 7`.
2. **Mechanism (exact computation and a size law).** The excess sits in the strip that
   holds the critical value of the bilinear *lift* `E(u, v) = g u v + a u + b v + c₀`
   that is congruent to `x y` modulo `2^l p`. The fibre of that class is about
   `Σ_X min(2^{d_x}, (p/g) / |X − X₀|)`, with `X₀ = −a/g`. Checked exactly: the largest
   generic-looking row of `exp2` at `b = 16` (`x_f = y_f = 1015`, `p = 2^16 − 15`) has
   fibre 1611 against a uniform prediction of 256; the strip count is 1611 and the
   continuum sum 1637. At `b = 20, 24, 28, 31, 32` the excess of the saddle row is
   `l − log₂ c + log₂(1 + ln c) + 1 − δ`, `c = 2^b − p`, with `δ ∈ [0.11, 0.36]` in the
   nine unsaturated cells, and **does not depend on `b`** (`c = 17`: 2.492 bits at
   `l = 4` for `b = 20, 24, 32` alike; one bit more per bit of `l`). Section 3.
3. **Regime.** The lift's coefficient is reduced, and can be small, only when
   `m_x + m_y ≥ b + l` (`m` = lowest free position). With `d ≤ 2b − m_x − m_y` this forces
   `d ≤ b − l`, hence `l ≤ ⌊(b+1)/4⌋`. In every cell with `l` above that the search
   returns no saddle row. Section 4.
4. **A counterexample to the uniform budget.** The lossless chain needs
   `N(C, Z, c) ≤ 2^{⌊b/2⌋ + ⌊b/4⌋}` on the rows it does not dispatch. That statement is
   false: `p = 2^32 − 1441793`, `x_f = y_f = 4293394463`, free bits `[5, 18)` of both
   operands, `l = 10`, `d = 26`: the cube has `2^26` points, uses 10 of 1024 patterns, and
   pattern 0 has **20,021,923 = 1.193 × 2^24** points (+0.255 bits). The family has at
   most four rows per configuration, and the other side of such a rectangle is never of
   the same kind. Section 5.
5. **Classification at `b = 16`** (all frozen rows of eleven configurations, two primes,
   `exp5`): five families (`D1`, `D2`, the small multiplier, dyadic few wraps, the saddle
   envelope), and what is left over — up to 2.4 bits, on `m`-fold rows that the five
   families miss. The classification is not proved complete. Section 6.
6. **Corrections.** HNC_ROADMAP reads the measured excess as selection noise; it is
   structure, in identifiable families. The `2.97`-bit row of section 6 is the D3
   mechanism with a perturbed power of two, not noise. Section 8 lists the errors of this
   session, including one retracted estimate of mine. [pcc:unverified]

## 2. The reduction, and why it matters

Setting as in README section 1 of `no_concentration_20261204`: `p` an odd `b`-bit prime,
a subcube `x = x_f + u`, `y = y_f + v`, `u ∈ U`, `v ∈ V`, `z = x y % p`, pattern the low
`l` bits of `z`.

*Coarse regime:* `2^l ∣ u` for all `u ∈ U` and `2^l ∣ v` for all `v ∈ V`. Then
`x y ≡ x_f y_f (mod 2^l)` on the cube and, with `q = x y / p`,

    z = x y − q p    gives    (z : ZMod (2^l)) = x_f y_f − q p,

and `p` is a unit of `ZMod (2^l)`. So the pattern is a condition on `q` alone:

    z % 2^l = c   ⇔   (q : ZMod (2^l)) = (x_f y_f − c) p⁻¹ =: r,

that is `q ≡ r (mod 2^l)`, that is

    ∃ t, (r + t 2^l) p ≤ x y < (r + t 2^l + 1) p.

`CoarseFibre.lean` proves `isUnit_of_odd`, `pattern_iff_quotient`,
`pattern_iff_strip`, `fibre_eq_strip_count` (the cardinals on `U ×ˢ V` are equal) and
instantiates the last on `p = 7`, one pattern bit, `x ∈ {2, 4}`, `y ∈ {4, 6}`: products
`8, 12, 16, 24`, quotients `1, 1, 2, 3`, `r = 1`, fibre `{(0,0), (0,2), (2,2)}`, three
points on both sides. Audit `coarse_fibre_audit.log`: `[propext, Classical.choice,
Quot.sound]`, no `sorryAx`. [pcc:unverified]

Why it matters. The fibre is now a lattice count: the number of points of a dyadic box
whose integer product lies in every `2^l`-th strip of width `p`. For a box with one block
of free bits per operand, `x = x_f + 2^{m_x} u`, `y = y_f + 2^{m_y} v`, the product is

    x y = 2^{m_x + m_y} u v + 2^{m_x} y_f u + 2^{m_y} x_f v + x_f y_f,

a bilinear function of `(u, v)` whose coefficients may be reduced modulo `2^l p`. That
reduced bilinear function is the object of the next section.

The reduction is the coarse-regime half of the lemma only. When free bits lie below `l`,
`x y mod 2^l` varies over the cube and the pattern is `(x y mod 2^l) − q p`: the two-adic
structure of the integer product joins the quotient structure. Nothing below uses that
half.

## 3. The bilinear lift and its critical point

With coefficients reduced modulo `N = 2^l p`, define

    E(u, v) = g u v + a u + b v + c₀,   g = 2^{m_x + m_y} mod N,  a = 2^{m_x} y_f mod± N,
                                      b = 2^{m_y} x_f mod± N,  c₀ = x_f y_f mod N.

`E ≡ x y (mod N)` for every lattice point, so the pattern is `c` exactly when
`E mod N` lies in `[r p, (r+1) p)`. As a real function `E` has a critical point at
`(X₀, Y₀) = (−a/g, −b/g)`; near it `E − E₀ = g (u − X₀)(v − Y₀)`, so the strip that holds
`E₀` collects the hyperbolic neighbourhood `{(u − X₀)(v − Y₀) ∈ interval of width p/g}`:

    fibre ≈ Σ_u min(2^{d_y}, (p/g) / |u − X₀|)                (continuum sum)

**The `b = 16` row.** `p = 2^16 − 15`, `x_f = y_f = 1015 = 2^10 − 9`, free bits `[10, 16)`
(`d = 12`, `l = 4`). `N = 16 p`, `g = 2^20 mod N = 240`, `a = b = −8976`,
`E = 240 u v − 8976 (u + v) + 1030225`: critical point `(37.4, 37.4)`, inside the cube
`[0, 64)²`, neighbourhood width `p/g = 273`. Exact fibre of pattern `0111`: **1611**;
exact count in the critical strip: 1611 (the whole fibre is that strip); continuum sum:
1637; uniform prediction 256. The same configuration at `p = 2^16 − 269` (`c = 269`,
`g = 16 · 269`): largest fibre 388. This is the row `exp2` listed as `generic`.

**The law (`saddle.py`, `saddle.out`).** Rows `x = 2^m X − k`, `y = 2^m Y − k` with the
free bits at the top (`m + d/2 = b`) and `k` chosen to put the critical point near the
middle of the cube. Then `g = 2^{b/2 − l} c` with `c = 2^b − p`, `p/g = 2^d / c`, and for
`p/g ≤ 2^d`

    excess ≈ l + 1 + log₂(1 + ln c) − log₂ c          (excess = log₂(fibre / 2^{b/2})).

| b | c = 2^b − p | l | d | g | p/g | exact max | excess | law | law − excess |
|---|---|---|---|---|---|---|---|---|---|
| 20 | 3 | 4 | 14 | 192 | 5461 | 13,505 | 3.721 | 4.484 | 0.76 (near full) |
| 20 | 17 | 4 | 14 | 1088 | 964 | 5,762 | 2.492 | 2.851 | 0.36 |
| 20 | 59 | 4 | 14 | 3776 | 278 | 2,469 | 1.270 | 1.461 | 0.19 |
| 24 | 3 | 4 | 16 | 768 | 21845 | 53,912 | 3.718 | 4.484 | 0.77 (near full) |
| 24 | 3 | 6 | 18 | 192 | 87381 | 215,393 | 5.717 | 6.484 | 0.77 |
| 24 | 17 | 4 | 16 | 4352 | 3855 | 23,048 | 2.492 | 2.851 | 0.36 |
| 24 | 17 | 6 | 18 | 1088 | 15420 | 92,187 | 4.492 | 4.851 | 0.36 |
| 24 | 75 | 4 | 16 | 19200 | 874 | 8,590 | 1.068 | 1.182 | 0.11 |
| 24 | 75 | 6 | 18 | 4800 | 3495 | 32,174 | 2.974 | 3.182 | 0.21 |
| 28 | 143 | 4 | 18 | 146432 | 1833 | 25,814 | 0.656 | 0.416 | −0.24 (a second strip) |
| 31 | 1 | 5 | 20 | 2048 | 1,048,576 | 1,048,576 | 4.500 | 6.000 | full cube |
| 31 | 1 | 7 | 22 | 512 | 4,194,304 | 4,194,304 | 6.500 | 8.000 | full cube |
| 32 | 17 | 4 | 20 | 69632 | 61681 | 368,741 | 2.492 | 2.851 | 0.36 |
| 32 | 17 | 8 | 24 | 4352 | 986895 | 5,899,804 | 6.492 | 6.851 | 0.36 |
| 32 | 65 | 4 | 20 | 266240 | 16132 | 141,776 | 1.113 | 1.349 | 0.24 |
| 32 | 65 | 8 | 24 | 16640 | 258111 | 2,243,492 | 5.097 | 5.349 | 0.25 |
| 32 | 267 | 4 | 20 | 1093632 | 3927 | 85,442 | 0.383 | −0.341 | (a second strip) |
| 32 | 267 | 8 | 24 | 68352 | 62836 | 729,897 | 3.477 | 3.659 | 0.18 |

In every unsaturated cell the saddle class is the largest class and the critical strip
carries the whole fibre (`strip = max` in `saddle.out`). For the Mersenne prime
`p = 2^31 − 1` the whole cube carries one pattern: that is the D4 family of README
section 5 in its exact form.

The one `b = 32` line labelled `random` in `saddle.out` is **not** a random prime: the
search started at `2^b − 2^{b−2}` and found `3·2^30 − 11`, a prime with a small multiple of
a power of two. Its 1.53-bit maximum, with the saddle class *not* the largest
(`arg = 10`, `saddle_pat = 5`), is a different mechanism and is not used as evidence in
either direction.

## 4. Where the carry-free family can exist

*[paper]* `g` is reduced, and can be small, only if `2^{m_x + m_y} ≥ 2^l p`, that is
`m_x + m_y ≥ b + l` (`2^{b−1} < p < 2^b`, `p` not a power of two). The free bits of `x`
lie in `[m_x, b)`, so `d_x ≤ b − m_x`, likewise `d_y`; hence `d ≤ 2b − m_x − m_y ≤ b − l`.
With `d = ⌊b/2⌋ + l`:

    ⌊b/2⌋ + l ≤ b − l   ⇔   2 l ≤ ⌈b/2⌉   ⇔   l ≤ ⌊(b+1)/4⌋.

Below that threshold a full fibre `2^d = 2^{⌊b/2⌋ + l}` is at most
`2^{⌊b/2⌋ + ⌊(b+1)/4⌋}`, which is the chain's budget `2^{⌊b/2⌋ + ⌊b/4⌋}` except for
`b ≡ 3 (mod 4)`, where it is one bit over. If `g` is not reduced (`m_x + m_y < b + l`,
which with `m_x, m_y ≥ l` leaves `p/g ≤ 2^{b − 2l}`), the continuum sum is at most
`2^{b−2l} (1 + 0.69 b/2)`, within the budget once `2l ≥ b/4 + log₂(1 + 0.35 b)`; for
smaller `l` the trivial bound `2^{⌊b/2⌋ + l} ≤ 2^{5b/8 + 2}` is, for `b ≥ 8`.

The experiment agrees: `saddle.py` returns no row in every cell with
`l > ⌊(b+1)/4⌋` (`b = 20`: `l = 8, 10`; `b = 24`: `l = 10, 12`; `b = 28`: `l = 12`;
`b = 31`: `l = 9, 11`), and finds rows exactly at `l = ⌊(b+1)/4⌋`.

**So the family that README section 16 calls "not a few-row family" and that the roadmap
lists as an open dispatch is harmless for the lossless chain**, except for the one-bit
Mersenne case. It does not need a rectangle-level dispatch of its own for the fibre bound;
it needs to be *inside* `Good` at `ε = ⌊b/4⌋`.

## 5. What the chain needs, and a family that misses it by a quarter of a bit

**The budget.** `Door4FromFibres.door1_closed_of_fibres` runs with `heps : 4 * eps ≤ b`
and no loss. At `ε = ⌊b/4⌋` the fibre hypothesis on the rows of a rectangle is

    (U)    N(C, Z, c) ≤ 2^{⌊b/2⌋ + ⌊b/4⌋}    for d − l = ⌊b/2⌋,

a bound that does not depend on `l`. A full fibre `2^{⌊b/2⌋ + l}` satisfies (U) exactly
when `l ≤ ⌊b/4⌋`. So every family that can produce full fibres is harmless precisely where
it is confined to `l ≤ ⌊b/4⌋`.

*[paper]*, three consequences.

* **D3-type rows satisfy (U)** wherever multiplication by the fixed operand is a bit
  permutation (Mersenne `p`, or no reduction). The fibre is `2^{d − r}` with `r` the
  number of pattern positions that land on free bits, and `r ≥ l − (b − d) = 2l − b/2`,
  so the fibre is at most `2^{b − l}`, which is at most the budget for `l ≥ b/4`; for
  `l ≤ b/4` the full fibre is. D3 need not be an exceptional family at `ε = ⌊b/4⌋`.
* **D4 rectangles are small.** On a rectangle of the exact D4 kind all `b` bits of `z`
  are pinned, and `z` is a power of two times an integer product `P₀`; `S × T` lies in
  `{(x″, y″, X, Y) : (x″ + X)(y″ + Y) = P₀}`, so `|S| |T| ≤ 4 d(P₀)²`. This covers the
  one-bit Mersenne case at the rectangle level.
* **The chain's hypothesis should be one-sided.** `RectangleFibre.rectangle_bound` picks
  one row and one column; it only uses `|T| ≤ min_s fibre(s)` and
  `|S| ≤ min_t fibre′(t)`. A rectangle with a few exceptional rows is harmless if its
  columns are good. The hypothesis "every row satisfies the bound" is stronger than the
  proof needs.

**A family that misses (U).** Few-wraps rows with the right two-adic congruence: free
bits of `x` in one block `[k, k + d/2)` and the same for `y`, `2k ≥ l`; a frozen part
`x_f = p − a₀` with `0 ≤ a₀ < 2^{k + d/2}` and `a₀ = 0 (mod 2^{l−k})`; pattern the low
`l` bits. Then `x ≡ 2^k u − a₀ (mod p)`, the integer products `x′ y′`
(`x′ = a₀ − 2^k u`) are `0 (mod 2^l)` wherever `q = 0`, and the whole region
`0 ≤ x′ y′ < p` carries one pattern. Its size is
`Σ_u min(2^{d/2}, p / (2^{2k} |x′|))`: about `2^{b−l} (1 + ln(2^{2k+d}/p))` when `a₀` is
at the end of its range and one quadrant is covered, and about
`2^{3b/4 − δ + 1} (1 + 1.39 (δ − 1))` when `a₀` is centred (`δ = l − b/4`, two
quadrants). The maximum over `δ` is at `δ = 2`: **1.19 × (U)**.

`fewwrap.py` enumerates the family exactly (`fewwrap.out`; `δ = l − b/4`; the last column
is `max / 2^{⌊b/2⌋+⌊b/4⌋}`):

| b | prime kind (`c = 2^b − p`) | l | δ | rows | exact max | max / budget |
|---|---|---|---|---|---|---|
| 20, 24, 28, 32 | near `2^b` (`c = 3, 3, 57, 5`) | `b/4 … b/4 + 3` | 0–3 | 0 | — | family empty, all 16 cells |
| 20 | other (327,689) | 5 / 6 / 7 / 8 | 0 / 1 / 2 / 3 | ≤ 2 × 2 | 23,286 / 31,222 / 14,004 / 16,080 | 0.711 / 0.953 / 0.427 / 0.491 |
| 24 | other (5,242,887) | 6 / 7 / 8 / 9 | 0 / 1 / 2 / 3 | ≤ 2 × 2 | 247,921 / 156,331 / 187,839 / 71,648 | 0.946 / 0.596 / 0.717 / 0.273 |
| 28 | other (83,886,083) | 7 / 8 / 9 / 10 | 0 / 1 / 2 / 3 | ≤ 2 × 2 | 1,491,713 / 1,992,086 / 875,357 / 1,001,325 | 0.711 / 0.950 / 0.417 / 0.477 |
| 32 | other (1,342,177,293) | 8 / 9 / 10 / 11 | 0 / 1 / 2 / 3 | ≤ 2 × 2 | 15,857,449 / 9,965,922 / 11,966,893 / 4,501,053 | 0.945 / 0.594 / 0.713 / 0.268 |
| 20 | centred `a₀` (1,025; 4,097) | 5–8 | 0–3 | 0 | — | family empty |
| 24 | centred `a₀` (38,913) | 6 | 0 | 1 × 1 | 131,584 | 0.502 |
| 28 | centred `a₀` (180,225) | 7 / 8 | 0 / 1 | ≤ 2 × 2 | 1,049,600 / **2,099,199** | 0.500 / **1.001** |
| 28 | centred `a₀` (3,997,697) | 9 / 10 | 2 / 3 | ≤ 2 × 2 | 982,067 / 1,960,291 | 0.468 / 0.935 |
| 32 | centred `a₀` (1,409,025) | 8 | 0 | 1 × 1 | 8,392,704 | 0.500 |
| 32 | centred `a₀` (1,441,793) | 9 / 10 | 1 / 2 | ≤ 2 × 2 | 10,014,034 / **20,021,923** | 0.597 / **1.193** |
| 32 | centred `a₀` (5,767,169) | 11 | 3 | 2 × 2 | 5,419,838 | 0.323 |

"Centred" primes are chosen with `c ≡ 2^{k+d/2−1} + 1 (mod 2^{k+d/2})` so that `a₀` is
near the middle of its range; the other primes start from `c = 5 · 2^{b−4} + 1`. Rows with
odd `d` have operands of different block lengths, so only one operand is centred (the
`0.468` and `0.597` cells). The family is present only when the two-adic congruence
`a₀ = 0 (mod 2^{l−k})` has a solution, which is why several centred cells are empty.

The counterexample row, recomputed with plain Python integers (`counterexample.py`,
`counterexample.out`): `p = 4293525503`, cube `2^26`, **10 of 1024 patterns occur**;
pattern 0: 20,021,923; pattern 1023: 20,005,540; patterns 1 and 1022: `2^23` each.

Three things keep it small for the chain *[paper]*.

* **Few rows.** `x_f = s + J 2^{k+d/2}` with `s < 2^k` and `s ≡ p (mod 2^{l−k})` gives at
  most `2^{2k−l} ≤ 2` values of `s`, and `x_f ∈ (p − 2^{k+d/2}, p]` holds one
  representative of each class: at most two frozen parts per operand, four rows per
  configuration. As exceptional rows they cost nothing:
  `R F ≤ 4 · 2^d ≤ 2^{b+2} ≤ 2^{b + 2ε}`.
* **Never on both sides.** The columns of such a rectangle vary the frozen parts over all
  `J`, so the operands of a column cube are spread over `[0, 2^b)`, not small modulo `p`.
  Under the one-sided hypothesis of this section the rectangle is bounded by its columns.
* **Not for primes near `2^b`.** The family is empty when `2^b − p` is small.

What this does not settle: whether the *dyadic* variants of this family (section 6: both
operands small after a common shift by `2^k`) stay within (U). At `b = 16` they do; that is
no evidence for larger `b`.

## 6. The exhaustive classification at b = 16

`exp5.py`: all frozen rows of the eleven configurations of `exp2.py`, for
`p = 65521 = 2^16 − 15` and `p = 65267 = 2^16 − 269`, every row assigned to:

* `D1` — `x_f = 0` or `y_f = 0 (mod p)`;
* `D2` — integer product on the cube;
* `sm` — small multiplier: the whole cube of `x` (or of `y`) lies in `[0, 2^{b−l}]` or in
  `[p − 2^{b−l}, p)`. `z = s·y mod p` with one small multiplier `s`, whose quotient drifts by
  `s/p` per step; the cube stays in one class (or few). The exact `D3` rows (`x = ±2^j` under a
  bit permutation) are the `s = ±1` end of this family;
* `dfw` — few wraps after a common dyadic shift: for one `k < b`,
  `(|c_x| + R_x)(|c_y| + R_y) < 2^{l+1} p`, where `c = 2^k x_f mod± p` and
  `R_x = 2^{k + k_x}(2^{d_x} − 1)` is the spread of the progression `2^k x` over the cube;
  `k = 0` is the plain few-wraps family;
* `cf` — the saddle envelope (coarse regime only): `P = max(P_u, P_v) ≥ 2^{b/2}` with
  `P_u = Σ_u min(2^{d_y}, (p/g)/|u − u₀|)`, `u₀ = −b/g` the row step's zero (`g = 2^{k_x+k_y}
  mod p`, `b = 2^{k_y} x_f`), and `P_v` the same for columns at `v₀ = −a/g`. The family is an
  *envelope*: almost every row of the `mid free` and `high free` configurations sits in it
  (`J = p/g = 64` and 273 there), and the check is whether `P` bounds the actual maximum;
* `generic` — none of these (so, in the coarse regime, `P < 2^{b/2}`).

The table gives, per configuration: the number of generic rows and their maximum (both
primes' maxima, `e = log₂(max/2^{b/2})`), and the largest flagged class with its maximum.
| configuration | d | ℓ | generic rows | generic max, p = 65521 | e | generic max, p = 65267 | e | largest flagged class, max |
|---|---|---|---|---|---|---|---|---|
| low-low, low z | 12 | 4 | 796,033 / 789,018 | 388 | 0.600 | 389 | 0.604 | `sm+dfw` 769 |
| low-low, high z | 12 | 4 | 796,033 / 789,018 | **1,365** | **2.415** | **1,365** | **2.415** | `D1+D2+sm+dfw` 4,096 |
| x-heavy, low z | 12 | 4 | 797,146 / 793,772 | 558 | 1.124 | 558 | 1.124 | `D1+sm+dfw` 1,281 |
| x-heavy, spread z | 12 | 4 | 797,146 / 793,772 | 650 | 1.344 | 614 | 1.262 | `D1+D2+sm+dfw` 1,706 |
| mid free, low z | 12 | 4 | 0 / 0 | — | — | — | — | `cf` 551 |
| mid free, high z | 12 | 4 | 0 / 0 | — | — | — | — | `cf` 396 |
| d=16 l=8 low | 16 | 8 | 49,158 / 48,855 | 549 | 1.101 | 547 | 1.095 | `D1+D2+sm+dfw` 1,280 |
| d=16 l=8 mid | 16 | 8 | 49,158 / 48,855 | 531 | 1.053 | 380 | 0.570 | `sm+dfw` 752 |
| d=16 l=8 high | 16 | 8 | 49,158 / 48,855 | 1,012 | 1.983 | 769 | 1.587 | `sm+dfw` 2,136 |
| high free, low z | 12 | 4 | 230,400 / 1,046,529 | 552 | 1.109 | 388 | 0.600 | `cf` 1,611 |
| high free, high z | 12 | 4 | 230,400 / 1,046,529 | 338 | 0.401 | 377 | 0.558 | `D1+cf` 399 |

(`mid free` has no generic row at either prime: with `p/g = 64` the envelope is `≥ 2^{b/2}` on
every row. `high free` has none at `p = 65521` (`p/g = 273`) but all its non-`D1` rows are
generic at `p = 65267`, where `p/g = 15`.)

**Five rows deserve their name.**

* `[high free, low z]`, `p = 65521`, `x_f = y_f = 1015`, free bits `[10, 16)`: the saddle row
  (section 3): 1611 on the top four bits, the critical strip; `cf`.
* `[low-low, high z]`, `p = 65521`, `x_f = y_f = 32768 = 2^15`, `u, v ∈ [0, 64)`: fibre
  2006 = 2^{10.97} on the top four bits of `z`, 2.97 bits over `2^8`. Since
  `2 · 2^15 ≡ 15 (mod p)`, `2 z ≡ 49197 + 15 (u + v) + 2 u v (mod p)`, so
  `z ≈ 24598 + 7.5 (u + v) + u v` up to a switch by `p/2` with the parity of `u + v`: the
  cube lands in two pattern classes, about half each. Equivalently `4 z` is, up to a
  multiple of `p`, the integer product `(15 + 2u)(15 + 2v)`: the D3 mechanism (`x = 2^j`)
  with the power of two perturbed by the free bits, which is why the family is `dfw` with a
  shift and not plain `fw`.
* `[mid free, low z]`, `p = 65521`, `x_f = 63505, y_f = 63504` (`x ≡ −2016`,
  `y ≡ −2017 (mod p)`, free bits `[5, 11)`): fibre 551 = 2^{9.1}, 1.106 bits over `2^8`.
  Both operands are small modulo `p`; the products `(2016 − 32u′)(2017 − 32v′)` are below
  `63 p`, and the `q = 0` strip alone holds 398 of the 4096 points (`Σ` over the
  hyperbolic region `{x′y′ < p}`, by hand) where uniformity of `q` over its 63 values
  would give 65. `sm`, `dfw` and `cf` — and it is the row where `actual / P` reaches 1.511.
* `[low-low, high z]`, `p = 65521`, `x_f = y_f = 21824`: `3 · 21824 = p − 49`. For
  `x = 21824 + u` with `u ≡ 11 (mod 16)` the odd multiple `3x ≡ 3u − 49 (mod p)` is at most
  128 and `≡ 0 (mod 16)`: the every-third-point subsequence of the row sits in one class,
  21 of the 64 points, on each of four rows (386 in the class, 2.415 bits over `2^8`).
  `generic`: the `m`-fold form of `sm`.

One more, the largest generic row of the `high free` configurations:

* `[high free, low z]`, `p = 65521`, `x_f = 336, y_f = 331`: the row step `240 u + 16459`
  passes `p/3` at `u = 22.4`; there `3 s_u − p = 720 u − 16144` is small and `≡ 0 (mod 16)`,
  and rows 17–30 have period-3 pattern sequences (21 points of one class per row, 552 in
  the class, 1.109 bits). `generic`: the `m`-fold form of the saddle.

**The generic column is not evidence of smallness.** Rows outside the five families still
reach 2.4 bits at `b = 16`, by the `m`-fold mechanisms above. The `m = 1` saddle envelope
also fails as an upper bound: `actual / P` reaches 1.511 (the `q = 0` strip row above) and
1.973 (`high free`, `(332, 329)`). What the classification establishes is narrower, and
worth stating exactly: the five families contain the rows whose fibres reach the largest
values at `b = 16`, and the mechanism of the largest remaining rows is identified; the list
of mechanisms is not proved to be complete. [pcc:unverified]

## 7. What this does not show

* **No bound on a generic row.** The families above are identified by inequalities on the
  lift's coefficients, and section 6 shows they do not exhaust the mechanisms at `b = 16`.
  *[paper]* The elementary tools fall short: the per-row bound
  `min(2^{d_y}, 2^{d_y − l} + 2^{d_y} s′/N + 2p/s′ + 2)` (an arithmetic progression of
  `z`-values with reduced step `s′`, counted against the strips) sums to
  `2^{d−l} + O(2^{d_x}) + Σ_u 2p/s′_u`, useful only when no step is small and no continued
  fraction of a step is degenerate; a second-moment count over shifts gives
  `N ≤ 2^{d − l/2 + O(1)}`, a loss of `l/2` bits. The `m`-fold subsequence form of the
  per-row bound is the natural next object (section 6), and it is not proved either.
* **The `b = 40` Monte-Carlo value of README section 4** (2.55 bits at `(d, l) = (40, 20)`)
  is not explained by these families at this scale; the rows behind it are not recorded.
* **The classification is at `b = 16` only, two primes**, with thresholds as stated, and it
  is not proved complete.
* **The one-sided chain hypothesis is not formalised.** Section 5's third consequence is
  a reading of the existing proof, and `|S||T| ≤ 4 d(P₀)²` for D4 rectangles is an
  argument, not a Lean theorem.
* **The dyadic variants of the four-row family at `b > 16`**: at `b = 16` they stay within
  the budget; that is no evidence for larger `b`. [pcc:unverified]

## 8. Negative results and errors

* `exp1.py` (void): the `y` free bits were shifted twice, so the "cubes" were degenerate.
  Not committed.
* `exp2.py`: the `round` tag is vacuous whenever the free bits are the low ones (every
  frozen part is then a multiple of a large power of two), and the `small` tag
  (`|x mod± p| < 2^7`) misses the rows `x ≡ −2016`: its `generic_max = 0` lines mean
  nothing, and its `generic` rows `63505, 63504` are not generic. Committed as the data
  the hand analysis started from.
* `exp3.py`: the saddle test used `+a/g` for the critical point of `E = g u v + a u + …`;
  the point is `−a/g`. The saddle row `(1015, 1015)` was therefore listed as `sm+sm`.
  Committed with its outputs for the record.
* `exp4.py` (withdrawn, not committed): its `dsm` tag — some `x` of the cube has
  `|2^k x mod± p| < 2^{b−l}` for some `k` — flagged every row of every configuration
  (723,997 "dsm" rows where `exp3` had `generic`).
* `fewwrap.py`, first run: the frozen low bits were stepped through multiples of
  `2^{l−k}` instead of residues `≡ p`; the rows evaluated were not the constant-pattern
  rows (their `q = 0` region split over `2^{l−k}` patterns: 39097 / 8 = 4887 against 4890
  observed, which confirmed the estimate of the region and nothing about the family).
* `fewwrap.py`, second run: products of two residues near `p` at `b = 32` overflowed
  `int64`; the `b = 32` lines were wrong. Caught by recomputing one row with plain Python
  integers (`counterexample.py`); the committed output is from the corrected script
  (centred residues, `|x y| ≤ 2^62`). The `b ≤ 28` lines were not affected.
* `saddle.py`: the `b = 32` "random" prime is `3·2^30 − 11` (section 3).
* Retracted estimate of this session: 37 to 101 bits of excess for secp256k1's prime. It
  used the lift modulo `p` instead of `2^l p`; with the right modulus the family is
  confined to `l ≤ ⌊(b+1)/4⌋` (section 4), where a full fibre is within the budget.
* Roadmap: HNC_ROADMAP section 1 reads the measured excess as selection noise. Sections 3
  and 6 exhibit rows whose excess is given by a formula.

## 9. Files and reproduction

Python 3 with NumPy; no other dependency. Each `*.py` writes the `*.out` next to it.

    python3 saddle.py > saddle.out              # about 1 minute
    python3 fewwrap.py > fewwrap.out            # about 1 minute
    python3 counterexample.py > counterexample.out   # about 1 minute, plain integers
    python3 exp2.py 65521 > exp2_65521.out      # 12 minutes per prime
    python3 exp3.py 65521 > exp3_65521.out
    python3 exp5.py 65521 > exp5_65521.out
    # (and 65267 for exp5; 65519 for exp2)

Lean (Lean v4.28.0, Mathlib fadcf92bfcfe), from a Mathlib checkout `L`:

    cd L && LEAN_BIN="$(lake env which lean)" && LEANP="$(lake env printenv LEAN_PATH)"
    cd research/no_concentration_20261204
    LEAN_PATH="$LEANP" "$LEAN_BIN" CoarseFibre.lean
    cat CoarseFibre.lean coarse_fibre_audit_checks.lean > CoarseFibre_audit.lean
    LEAN_PATH="$LEANP" "$LEAN_BIN" CoarseFibre_audit.lean

| file | content |
|---|---|
| `saddle.py`, `saddle.out` | the saddle rows, `b = 20 … 32`, exact maxima, strip counts, the law |
| `fewwrap.py`, `fewwrap.out` | the few-wraps family, exact enumeration, `b = 20 … 32`, two prime kinds |
| `counterexample.py`, `counterexample.out` | the row above (U), plain integers |
| `exp2.py`, `exp2_*.out` | exhaustive maxima at `b = 16`, first classifier (the data the analysis started from) |
| `exp3.py`, `exp3_*.out` | exhaustive maxima, lift-based classifier with the saddle sign bug |
| `exp5.py`, `exp5_*.out` | exhaustive maxima, the four families of section 6 |
