# Three lemmas for `tw >= b/2`, and what the audit says about them

Date: 2026-12-03. The lopsided-separator escape is now reduced to a precise
three-lemma structure. The b=8/b=12 audit shows the min-fill heuristic does
not witness the lemmas; a targeted search is the next step.

## The three lemmas

Let `N` be a network computing the decomposition relation for all inputs, with
`b` free factor-base bits. Take a minimum-width tree decomposition, a bag `S`
of size `t`, splitting the variables into `A` and `B`. Let `iA, iB` be the
free input bits on each side and `iS` those in `S`, with
`iA + iB + iS = b` and `iS <= t`.

**Lemma 1 (no zero-input side).** In a minimum-width decomposition, `iA > 0`
and `iB > 0`.

*Proof.* If `iB = 0`, the `B` side has no free inputs, so it computes
constants. Hardcode those constants into the gates of `A` that read them,
delete `B` and the separator edges, and keep the rest of the decomposition.
The width does not increase and the separator shrinks, contradicting
minimality. (The output must be on the `A` side, since it depends on the
inputs; the `B` side is a constant sub-circuit.) The same argument for
`iA = 0`. ∎

**Lemma 2 (group separation, `iS = 0`).** A minimum balanced separator can be
chosen with no free input bit inside it.

This is the prior campaign's open group-separation lemma. The audit evidence
is consistent: every min-fill bag has `iS = 0` (b=8 and b=12, all three
relations).

**Lemma 3 (rank).** With `iS = 0`, the separator-rank technique gives
`t >= max(iA, iB)`.

This is the prior separator-rank argument for the universal relation: the
projected solution matrix has rank `2^{max(iA,iB)}`, and rank `<= 2^t`.

If all three hold, then `t >= max(iA,iB) >= (iA+iB)/2 = b/2`, proving the
theorem. Lemma 1 is new and elementary; Lemma 3 is the prior technique;
Lemma 2 is the remaining open statement.

## What the audit says

The audit's balanced min-fill bags at b=8/12 all have `iB = 0` (all interface
bits in the eliminated prefix); there are **zero** balanced bags with
`iA > 0`, `iB > 0`, `iS = 0`. The min-fill order eliminates the input leaves
together, so it never produces an input-splitting bag. This does not refute
the lemmas: those bags violate Lemma 1 (they have a zero-input side), and a
minimum decomposition would merge the constant side. But the audit also does
not *witness* the three-lemma structure; a targeted search for separators
that split the inputs is needed.

## The targeted search

For a pair of input bits `u, v`, the minimum vertex cut separating them gives
a candidate separator. The three-lemma prediction is:

- if the cut has `iS = 0` and `iA, iB > 0`, then its size is
  `>= max(iA,iB) >= b/2`;
- a cut of size `< b/2` with `iS = 0`, `iA,iB > 0` would refute Lemma 3 (or
  show the cut is not a separator of the required relation-matrix form);
- a cut with `iS > 0` is the Lemma 2 escape.

The local cut around a single input has `iA = 1`, `iB = b-1`, size ~degree;
the rank bound `max(iA,iB) = b-1` clearly fails there, which shows Lemma 3
requires a *balanced* input split (the projected matrix's rank is
`2^{min(iA,iB)}` for a local cut, not `2^{max}`). The exact balance condition
is part of Lemma 3 and needs to be stated carefully.

## Status

- Lemma 1: elementary, new; not yet formalized in Lean.
- Lemma 2: open; audit evidence `iS = 0` on all min-fill bags.
- Lemma 3: the prior rank technique, but its applicability needs a balanced
  input split; the local-cut counterexample shows the naive `max` form is
  false.
- No proof or refutation of `tw >= b/2`; the three-lemma structure isolates
  the remaining work to Lemma 2 and the balance condition in Lemma 3.

Next: run the targeted min-cut search on the b=8 graphs for input pairs, and
check the size/interface content of the cuts; then either prove Lemma 2 for
the arithmetic networks or find a cut that violates the three-lemma
prediction.
