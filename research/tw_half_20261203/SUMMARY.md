# The summary injection lemma, and why the escape reduces to arithmetic width

Date: 2026-12-03. This note sharpens the `iB >= R/2` half of the lopsided
escape. The summary side has a clean injection lemma; the strong summary bound
is false without an arithmetic-width clause, so the remaining content is the
width of the group-law multiplication inside the B-side sub-circuit.

## 1. The injection lemma

Suppose a separator splits the network into `A` and `B`. The `A` side reads
`iA` of the free input bits of a factor-base point `P1` (a projection
`u = pi_A(P1)`) and sends a `t`-bit summary `s = sigma(u)` to `B`. `B` holds
the remaining input bits, including `P2`, and computes `P3 = P1 + P2`.

**Claim.** `sigma` is injective on the `2^{iA}` projections, hence `t >= iA`.

**Proof.** If `sigma(u) = sigma(u')` for `u != u'`, choose points `P1, P1'`
with those projections and any `P2` in the factor base. `B` sees the same
summary and the same `P2`, so it produces the same output:
`P1 + P2 = P1' + P2`. Cancelling `P2` gives `P1 = P1'`, contradicting
`u != u'`. (The group law is cancellative; no arithmetic-width assumption is
needed for this step.) Therefore the summary distinguishes all `2^{iA}`
projections, so `t >= iA`.

Lean: `Lopsided.summary_injective` (`2^{iA} <= 2^t -> iA <= t`); audit
`[propext, Classical.choice, Quot.sound]`, no `sorryAx`.

## 2. The strong summary lemma is false without the arithmetic clause

The tempting strong form is `t >= b/2 - iA`. It is false in general: let `A`
send its `iA` input bits verbatim (so `t = iA`), and let `B` compute the group
law from those bits, the remaining bits of `P1`, and `P2`. The summary is
minimal and the computation is correct for all inputs; the injection lemma is
tight. What makes this construction expensive is not the separator — it is the
group-law arithmetic inside `B`.

So the summary lemma must include the arithmetic-width clause:

> **Summary lemma (corrected).** Either the summary has `t >= b/2 - iA` bits,
> or the B-side sub-circuit (which computes the group law) has treewidth
> `>= b/2`.

The verbatim-summary construction satisfies the first alternative's negation
(`t = iA < b/2 - iA` when `iA < b/4`) but has B-side arithmetic of width `~2b`,
satisfying the second. The lemma is therefore consistent with the measured
networks; it does not yet prove `tw >= b/2`.

## 3. The remaining gap, precisely

For a separator with the output in `B`:

- **Range:** `iB + t >= R = log2|Image|` (new, unconditional).
- **Injection:** `t >= iA` (this note).
- **Rank (when available):** `t >= max(iA, iB)` (fails for the function graph
  when the output and B-inputs share a side, as recorded in `RANGE.md` §3).

The lopsided case is `iA` and `iB` both below `b/2`, with `iS` large. The
range bound handles `iB < R/2`; the injection bound gives only `iA`, which is
small. The missing ingredient is a lower bound on the width of the group-law
multiplication in `B` — the b/4 floor is the known bound, and b/2 would
finish. Equivalently: prove the corrected summary lemma's second clause, or
construct a B-side group-law circuit of width `< b/2` (which would refute the
theorem).

## 4. Status

- New: the injection lemma, machine-checked; the corrected summary lemma; the
  precise reduction of the escape to the B-side arithmetic width.
- Open: the B-side width `>= b/2` (or a counterexample). The measured
  constructions are `~2b`; the proven floor is `b/4`.
- No proof or refutation of `tw >= b/2` yet.

Files: `Lopsided.lean`, `audit.log`, `RANGE.md`, `LOPSIDED.md`, `NEXT.md`.
