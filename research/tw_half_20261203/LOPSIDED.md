# The lopsided-separator gap in `tw >= b/2`

Date: 2026-12-03. Goal: prove or refute `tw >= b/2` for networks that must
compute the decomposition relation, where the b/4 floor is known and the only
gap is the lopsided-separator escape.

## 1. The arithmetic, machine-checked

Let the relation network have `b` free input bits. A separator `S` of size `t`
splits the variables into `A`, `B`. The free input bits split as

    iA  (feeding only A),  iB  (feeding only B),  iS  (inside S),

with `iA + iB + iS = b` and `iS <= t`. The separator-rank bound
(Appendix H) gives

    t >= max(iA, iB).

Hence

    2t + iS >= b,          and with iS <= t,          3t >= b.

If `iS = 0` then `t >= max(iA,iB) >= (iA+iB)/2 = b/2`. The gap to `b/2` is
exactly `iS/2`: a separator carrying `iS` input bits weakens the rank bound to
`(b - iS)/2`, and with `iS = b/3` the bound is `b/3` — the observed cap.

Lean: `Lopsided.rank_lower`, `Lopsided.half_of_no_separator_inputs`,
`Lopsided.lopsided_rank_cap` (audit `[propext, Quot.sound]`, no `sorryAx`).

## 2. The escape is real in the general graph model

The **group-separation lemma** — a minimum balanced separator can be chosen
with `|I_S| = 0` — is false for general networks. A path of `n` vertices has
treewidth 1; if the middle vertex is a free input used by gates on both sides,
every balanced separator is that vertex, so `iS = 1 > 0`. A star with a free
input at the centre and gates on the leaves behaves the same way (every
balanced separator contains the centre).

So the lemma needs the *must compute* condition. But the condition alone is
not enough: it must be paired with a gate set. With arbitrary Boolean gates, a
path of `poly(b)` gates with position-dependent 2-bit lookup tables has
treewidth 1 and can compute a large class of functions; with only the standard
`AND/OR/NOT` gates, the path's width-1 carry is too small to compute the
decomposition function, whose communication complexity is `>= b/4`. The
campaign's networks are arithmetic *word-level* circuits: each variable is a
`b`-bit bus, gates are modular multiplication/addition, and a path of such
gates keeps a whole `b`-bit word live, so its treewidth is `~b`, not 1.

**Consequence.** "Must compute the decomposition relation" is not a semantic
condition that by itself forces `iS = 0`; the content is in the word-level
arithmetic gate set and the parsimonious constructor. The precise target is:

> For a poly-time constructible, parsimonious arithmetic network computing
> the decomposition relation, a minimum balanced separator can be chosen with
> no free input bus inside it — or, more generally, `iS = O(1)` — so that
> `tw >=_Omega(b)`.

Without the word-level/gate-set restriction, the statement is false for the
same reason as Appendix G: arbitrary circuits can hide the target in gate
types.

## 3. Why the lopsided separator is exactly a multiplication cut

In the arithmetic model, a free input bus is `b` bits (or a small-x bus of
`b/2` bits). An input bus is "inside" the separator only if both sides read
it. In a parsimonious circuit, a read is an edge; if the bus is read by gates
on both sides, the cut crosses those edges, and the bus itself is in every
separator that separates the readers. The lopsided escape is therefore a cut
through the *readers of one operand*: the separator peels off a large
sub-circuit that reads only `iA < b/2` input bits, and carries the operand
bus across the cut.

The information the separator must carry is the operand's value, `b` bits (or
`b/2` for small-x). If the sub-circuit reads the operand on the A-side and the
main computation reads it on the B-side, the separator carries the bus, so
`t >= b` — the trivial bound. The escape is only interesting when the
sub-circuit *summarizes* the operand in fewer than `b` bits (e.g. a low-bit
projection, a hash, or a partial product), so the separator carries the
summary instead of the full bus. In the measured encodings, every such
summary is at least `~b` bits wide (the accumulator), which is why the
measured widths are `~2b` rather than `b/2`.

## 4. The concrete sub-question

The b/2 theorem is equivalent to the following, in the arithmetic model:

> **Summary lemma.** If a sub-circuit reads `iA` free input bits and outputs
> a summary used by the rest of the network to compute the decomposition
> relation for all inputs, then the summary has at least `b/2 - iA` bits;
> equivalently, the separator size `t >= iA + (b/2 - iA) = b/2`.

This is an information/rank statement about the decomposition relation, not a
graph statement. It is exactly the "no large low-support summary" claim. The
next steps are:

1. Test the summary lemma on the existing encodings at small `b`: for each
   separator found by the min-fill solver, record `(iA, iB, iS, t)` and check
   whether any separator has `iS > 0` and `t < b/2`. (The measured lower
   bounds are `~2b`, so this is a consistency check, not a search for a
   counterexample.)
2. Try to prove the summary lemma for the small-x S3 relation from the degree
   structure: the relation is degree 2 in each operand, so a summary of `k`
   bits determines at most `2^k` values; the relation has `2^{b/2}` distinct
   outputs, forcing `k >= b/2 - iA`.
3. If the lemma is false, construct the summary (a low-bit projection or a
   partial product) and measure the resulting network's treewidth; a
   counterexample with `t < b/2` would refute the theorem.

## 5. Status

The arithmetic core is machine-checked; the graph-model counterexamples show
the lemma is false without the arithmetic/gate-set restriction; the remaining
content is the summary lemma. No proof or counterexample yet.
