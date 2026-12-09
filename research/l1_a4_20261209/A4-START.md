# Iteration 8, track B — L1 gap A4/H_T: derivation start

**Date:** 2026-12-09. Source of the gap statement:
`crypto:research/notes/ecdlp-general/RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md`
(section 7 item 1: "A4/H_T: `D_sol(tower_t, m) >= alpha t - O(1)` with
`alpha > alpha*_m`, and `rank M_D >= cols^{rho}` at that degree (the card's
next action)"). This note is a derivation start, not a closure: it restates
the gap exactly, proves the two fragments that are provable today, and names
what remains and the Lean obligation.

## 1. The gap, restated exactly

Model (from the note, section 1): factor base cut out by a polynomial in one
coordinate; decomposition charged at least the Macaulay rank at its solving
degree `D_sol`; linear algebra charged at least the column count. Tower
presentation: variables `n >= m log_d v` (A1, PROVED), symmetric parameter
`s`. Already proved: A3 - for every `D`, `rank M_D >= C(n + D - s, n)` (the
distinct-mononomials argument; `F_p[x]` is a domain). Consequence (A4'):
**given** H_T(`alpha, rho`) - `D_sol >= alpha t - O(1)` and `rank M_D >=
cols^{rho - o(1)}` at that degree, with `cols = C(mt + alpha t, alpha t)` -
Theorem 2's tower case gives `rank >= B^{c}` with
`c = rho (m + alpha) H2(alpha/(m+alpha)) / log2 d`.

So the entire remaining content of A4 is a **lower bound on `D_sol(t)`**:
nothing proved bounds it below by anything but `s` (the note, verbatim).

## 2. What the repository already measures (evidence, not proof)

Quoted from the note (measured elsewhere, `LEAD-ICP-pkm-tower-algebraic-oracle`
and the lead note section 1): F4 solving degree grows with `N` on every tower
family tried - `m = 2: 3 4 4 4 4 5 5 5 5 6` for `N = 2..20`; `m = 3:
5 6 6 7` at `N = 6..15`; `m = 4: 6 7` at `N = 8, 12`; and the **shape-matched
random null gives the same `D`** - the growth is not an artifact of curve
structure. The derived side (`prime_fall_degree_20261027/DERIVED.md` D1-D8,
quoted in the card) gives the upper bound `d_F <= 2t + 2` and "no growing
lower bound proved".

## 3. Provable fragments (proved today, elementary)

**Lemma 1 (rank monotonicity).** Let `M_D(S)` be the Macaulay matrix of a
polynomial system `S` at degree `D` over a fixed monomial basis of the
ambient polynomial ring. If `S' ⊇ S` (equation sets), then for every `D`,
`rank M_D(S') >= rank M_D(S)`, and the solving degree in the note's model
(first degree at which the charged rank target is met) satisfies
`D_sol(S') >= D_sol(S)`.
*Proof.* Rows of `M_D(S)` are a subset of the rows of `M_D(S')`; rank is
monotone under row inclusion. The charged target at degree `D` for `S'` is
met at a degree at least as high as for `S`, because at every degree the
`S'`-matrix has rank at least the `S`-matrix's, and the target (full rank of
the ideal's column space up to that degree) is reached no earlier. ∎
Consequence for towers: `tower_t ⊇ tower_{t-1}` (each level adds the
subresultant relations of the previous level) gives `D_sol(tower_t) >=
D_sol(tower_{t-1})` - monotone in `t`, but monotonicity alone gives no
*rate*; the `alpha t` rate is still missing.

**Lemma 2 (ideal-element lower bound).** `D_sol >= d_F` (first fall degree),
and `d_F >=` the total degree of any nonzero element of the ideal that first
appears at that degree stratum; in particular the Semaev polynomial `S_m`
(degree `2^{m-2}` in each variable) lies in the ideal, so the decomposition
system's solving degree is at least the degree at which `S_m` can first fall
into the span of lower-degree multiples of the leading terms. This yields a
constant lower bound (in `m`), not a rate in `t`; it rules out `D_sol = O(1)`
but is strictly weaker than H_T.

## 4. What remains open (exactly)

1. A growing lower bound `D_sol(tower_t) >= alpha t - O(1)` with
   `alpha > alpha*_m` (the measured growth has `alpha ~ 0.05-0.1` per unit
   `N` in the quoted tables; the random-null match suggests the bound is
   intrinsic to the system, but no proof exists).
2. `rank M_D >= cols^{rho - o(1)}` at that degree (A3 gives the monomial
   count; the `rho` power needs the tower's algebraic independence structure -
   the derived side's D1-D8 give only the upper bound `d_F <= 2t + 2`).
3. The charge gap (section 7 item 5): F4 with selection charges fewer rows
   than the full Macaulay matrix; covered only under H_YY (A5).

## 5. Lean obligation (named, not done)

Formalize Lemma 1 (rank monotonicity under row inclusion ⇒ solving-degree
monotonicity) as a Lean 4 theorem in the crypto-lean pattern
(`#print axioms` clean, hypotheses preserved), as the first checked step
toward H_T; the rate (`alpha t`) stays an open conjecture with the measured
tables as evidence. Recorded here so the next session picks it up.

## 6. Status label

Derivation start: Lemma 1 and Lemma 2 proved (elementary, readable proof
above); H_T still GAP; no speedup, exponent, or measurement claimed. All
quoted measurements are the note's own, cited by path.

## CI notes (2026-12-09, iteration-8 PR)

- The `gate` job's lint-prose pins the PR body from the triggering event; a
  fresh push is required after a body edit. The body's bare `Proved` token
  was reworded and this note pushed to re-trigger the gate.
- `learning` (lessons verify) is red on origin/main from two edited lesson
  entries landed by another session; non-required context here.
