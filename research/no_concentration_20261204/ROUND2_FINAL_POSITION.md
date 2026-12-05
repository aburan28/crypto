# The cube-root campaign — final position (round 2 closing report)

Date: 2026-12-05. This document closes round 2 of the campaign
(`~/cuberoot-ecdlp-campaign-20261202`), opened by the request: *run
delphi to find a novel cube-root algorithm for prime-field ECDLP using
index calculus.*

## The answer

**No classical algorithm with expected time r^{1/3+o(1)} exists for the
general prime-field ECDLP by any technique this campaign could
construct, measure, or formally reduce — and the non-existence is now a
theorem conditional on exactly one precisely-stated open lemma.** The
known r^{1/3} routes (quantum BHT, embedding-degree-3 curves,
time-advice tradeoffs) were already excluded; round 2 closed every
remaining door:

- the generic finding cost is 2^{(1/2−1/(2m))b} amortized, achieved and
  slope-verified to b = 44 with full discrete-log recovery (X2/X2b);
- all three of a5's escape classes from the cover-number lemma are
  closed by measurement (CRT cascades ~2b, batching adds log₂J, the
  Thue family is a constant-factor 0.65× at 1.25b — X9/X3);
- the exact biclique landscape of the multiplication relation is
  ρ = 1.00–1.05 flat (X4b, exhaustive to b = 6);
- the no-concentration fibres are flat in b through 61 with worst
  excess ≈ 2.5 against the 2b/3 kill (lead C, + batch 21 per-scale);
- the S3-link rank rigidity holds under adversarial search (X5/X5b);
- the single-solve regime (the widest door-1 budget, tw ≤ b/3 at m ≥ 7)
  is real and k-recovery-verified (X6/X6b);
- and the whole barrier chain — rectangle ≤ 2^{b+o(b)} → cover ≥
  2^{b−o(b)} → tw ≥ b−o(b) → door 1 closed for every m — is
  machine-checked Lean end-to-end (Door4Chain, Bridge0, D1–D4
  dispatches, MartingaleChain), with every audit on the standard three
  axioms or fewer and no sorryAx.

## The one remaining lemma

Everything reduces to **`hScale`**: the dyadic per-scale step bound —
the approximate injectivity of (x, y) ↦ xy mod p given bit prefixes,
in the balanced regime, outside the four degenerate families (all four
dispatched in Lean: D1 injectivity, D2 the ℤ→ℤ/2^k locality ring
homomorphism, D3 the Mersenne rotation, D4 the carry-free quadratic
collapse + parity identity). Given it, `MartingaleChain.star_excess`
delivers the anti-concentration form (★) with the explicit constant
K = √((16/3)ln 2), and `Door4Chain.door4_chain` closes door 1 for
every m.

**Status: open.** The empirical evidence is complete on both the
general-subcube family (lead C) and the per-scale prefix family
(batch 21); the failure modes of the natural proof route (the dyadic
martingale) are exactly the dispatched degenerate families — evidence
the statement is true and the route is right. The proof requires
uniform exponential-sum bounds over dyadic subcubes of F_p, which the
published literature does not contain (HNC_ROADMAP §3, route 1's
identified gap). This is a research problem in multiplicative
equidistribution, not an engineering task.

## The complete artifact map

| strand | artifacts | where |
|---|---|---|
| the delphi batch | 12 prompts, 5 angles, 9 answers, distillation | `delphi/LEADS.md`, IDEAS batch 10 |
| round-2 experiments | X1–X8, all predictions judged | PR #6869 (merged) |
| the errata | NO_GO §3 corrections | `ERRATA.md`, PR #6882 |
| the lead chase | X2b/X4b/X5b/X6b/X3e3/X9 | six `research/lead-*` branches → PR #6882 |
| the Lean chain | Door4Chain, Bridge0 (+count/separation) | `research/no_concentration_20261204/` |
| the dispatches | D1–D4 algebraic cores | same directory |
| the assembly | MartingaleChain (star_excess) | same directory |
| the roadmap | the hScale proof plan | `HNC_ROADMAP.md` |
| this report | the final position | this file |

Batches 1–22 of `IDEAS.md` are the turn-by-turn record. The campaign
rules (GOAL.md) were honored throughout: one committed artifact per
turn, kill criteria evaluated honestly, negatives logged (one batch
prediction killed: CF-LIN's gate model; one measurement hypothesis
corrected by its own data: the prefix-parity degeneracy), Lean for
every theorem with clean axiom audits.

## If a next session attacks hScale

Read `HNC_ROADMAP.md` §3 route 2, then `research/no_concentration_
20261204/` (the measurements and the Lean files). The attack: prove
the per-scale approximate injectivity — each dyadic revelation step is
an approximate bijection outside the carry-collision set — write it as
the `hScale` parameter of `MartingaleChain.star_excess`, and the
campaign concludes. The empirical law to match: excess ≈ noise level,
flat in b (batches 21, lead C).
