# The range bound: a new technique, and where it stops

Date: 2026-12-03. This note records the output-range bound for the
`tw >= b/2` question, the case it closes, and the case it does not. It
supersedes an earlier draft that overclaimed a complete proof; the correction
is in §4.

## 1. The bounds

Let `N` compute a function `f : D -> Y` for all inputs in `D`. Let `S` be a
separator of size `t`, splitting the variables into `A` and `B`, with the
output gate in `B`. Let `iB` be the number of free input bits assigned to
`B`, and `R = log2 |Image(f)|`.

**Range bound.** `B` sees `iB` free input bits and `t` separator bits, so its
output range has size at most `2^{iB+t}`. Hence

    iB + t >= R.                                              (range)

This is unconditional (given the output gate is in `B`).

**Rank bound.** The separator-rank technique (Appendix H) gives, when the
projected solution matrix is non-trivial,

    t >= max(iA, iB)  (or `t + c >= iB` with a preimage constant).   (rank)

**If (rank) is available**, the two bounds give

    R <= iB + t <= 2t + c,    so    t >= (R - c)/2,

independent of `iA` and `iS`. Lean: `Lopsided.range_bound`,
`Lopsided.output_range_half`, `Lopsided.output_range_half_slack` (audit
`[propext, Quot.sound]`).

## 2. What the range bound closes

The lopsided escape has `iS` large, so `max(iA,iB)` can be below `b/2`. If
`iB < R/2`, the range bound gives `t >= R - iB > R/2` **without any rank
bound**: the output side does not have enough input/separator bits to produce
the image. So the escape is closed on the `iB < R/2` side.

With the measured factor-base coverage (24% small-x, 39% QR, 48.6%
polynomial-image, 50% multiplicative subgroup), `R = b - O(1)`. The
`iB < R/2` case therefore gives `t > b/2 - O(1)`.

## 3. Where it stops: the `iB > R/2` case

For `iB >= R/2`, the range bound gives `t >= R - iB <= R/2`, which is weak.
The complementary bound must come from the rank technique: `t >= iB`
(so that `t >= R/2`). But for the **function graph** this rank bound is not
available in the lopsided orientation:

- The graph relation is `{(x1,x2,x3) : x3 = f(x1,x2)}`. If `x1` is on `A`
  and `x2, x3` are on `B`, the matrix over `(x1) x (x2)` is all ones (for
  every pair there is an `x3`), rank 1.
- The matrix over `(x1) x (x2,x3)` has one row per column (`x1 = f^{-1}`),
  so its rank is at most `2^{iA}`, not `2^{iB}`. The output `x3` sits on the
  same side as `x2`, so the bag does not separate the column variable from
  the B-inputs; the rank factorization does not see it.

This is the precise failure: the "must compute" condition determines `x3`, so
the relation is sparser than the universal relation, and the rank argument
that gave `t >= max(iA,iB)` for the universal case collapses. The lopsided
separator survives the range bound in the `iB > R/2` regime.

A concrete lopsided circuit: `A` reads `iA` bits and passes them through the
separator (cost `iA`); `B` holds the other `iB` bits and computes `f` with the
group-law arithmetic. Its separator size is `~iA`, below `b/2` if
`iA < b/2` — but its **treewidth** is not `iA`: the group-law multiplication
inside `B` has width `~2b`, which dominates. The low-width separator does not
make the whole circuit low-width. This is why the theorem can still be true
even though the separator-rank technique caps: the width of the arithmetic
sub-circuit is the real obstruction, not the separator's input bits.

## 4. Correction to the earlier draft

An earlier version of this note claimed the two bounds "close the lopsided
escape" and prove `tw >= b/2 - O(1)`. That claim assumed the rank bound
`t >= iB` for the function graph. §3 shows that bound is not available when
the output and the B-inputs are on the same side; the two-bound argument only
covers `iB < R/2`. The corrected status: the range bound is a genuine new
technique and closes one half of the escape; the other half is the summary
lemma below.

## 5. The remaining summary lemma

For `iB >= R/2`, the A-side is small (`iA <= b - iB <= b/2`). It reads `iA`
input bits and sends a `t`-bit summary to B. B computes the output from the
summary and `iB` input bits. Since the output image has size `2^R`, we need
`t >= R - iB` from counting, but that is weak for `iB` near `R`. The missing
statement is:

> **Summary lemma.** If a sub-circuit reads `iA` input bits and its `t`-bit
> summary lets the rest compute `f` for all inputs, then `t >= b/2 - iA`
> (equivalently, the summary carries at least half the information the
> B-side cannot see), unless the B-side's arithmetic sub-circuit itself has
> width `>= b/2`.

The second clause is the escape hatch: the group-law multiplication inside B
has width `~2b`, so the circuit's treewidth is high even if the separator is
small. Proving the lemma in the first form would establish `tw >= b/2`;
refuting it would require a low-width arithmetic circuit for the group law,
which is the open construction problem.

## 6. Status

- New: the range bound, machine-checked arithmetic, closing the `iB < R/2`
  half of the lopsided escape.
- Open: the `iB >= R/2` half; the function-graph rank bound fails, and the
  summary lemma is not proved.
- No proof or refutation of `tw >= b/2` yet. The measured circuits are `~2b`;
  the lower-bound techniques still cap below `b/2`.

Files: `Lopsided.lean`, `audit.log`, `LOPSIDED.md` (model and graph
counterexamples), this note.
