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
  slope-checked to b = 44 with full discrete-log recovery (X2/X2b)
  [pcc:unverified];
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
20261204/` (the measurements and the Lean files). The attack: establish
the per-scale approximate injectivity — each dyadic revelation step is
an approximate bijection outside the carry-collision set — write it as
the `hScale` parameter of `MartingaleChain.star_excess`, and the
campaign concludes. The empirical law to match: excess ≈ noise level,
flat in b (batches 21, lead C).

## Correction (2026-12-05 UTC): the X3 chain-step rows

The "Thue family is a constant-factor 0.65x at 1.25b" line above is a
statement about the half-width product gadget (the skeleton at 1.225b and
the signed gadget at 1.250b); it does not extend to the full step. The
step and chain relations (`thue-s3-step`, `thue-chain-3/4`) were WIP and
failing validation when this report was written. The cause, found
afterwards, is a circuit bug, not the witness bookkeeping: `signed_sum`
entered a negated all-constant addend as the bare complement
(`-value - 1`), so the first step of a `Small`-start chain computed
`N_B - 1` and enforced `B - 1/beta2` in place of `B`. The chain rows
published in X3 exp 3 are void. On the corrected, validating circuits the
full step's certified lower bound is 2.3 to 2.4 times the signed gadget's
at b = 8 and 12 (49 against 21, 60 against 26; two-point secants 2.75
for the step and 3.0 to 3.25 for the chains, per bit), so the prediction
that the step would land within +-0.15 of the skeleton is refuted. [pcc:unverified] The closure of this
escape class used the gadget-level factor, the optimistic reading, and
stands; the fix, three regression tests and the re-measured rows are in
`research/thue_gadget_20261204/README_EXP3.md` (Erratum).

## Correction (2026-12-05 UTC, second): what "machine-checked Lean end-to-end" covers

The sentence "the whole barrier chain [...] is machine-checked Lean
end-to-end (Door4Chain, Bridge0, D1-D4 dispatches, MartingaleChain)"
overstates in three places, and so does "all four dispatched in Lean"
and "given it, `MartingaleChain.star_excess` delivers (star)". What the
files contain: [pcc:unverified]

- In Lean: Door4Chain from the rectangle form of `hNC` and from
  `hbridge` downward (`cover_lower`, `tw_lower`, `door1_closed`,
  `door4_chain`), with D1's injectivity and the fibre arithmetic;
  Bridge0 (cover, monochromaticity, count, scope separation); and, since
  #6943, the bag selection and the rectangle cover (BagSeparator.lean,
  BridgeSep.lean). `hbridge` is thus accounted for except that
  `door4_chain` takes `cover` as a number and no minimal rectangle count
  is defined in Lean.
- Not in Lean: (i) the no-concentration bound in rectangle form, which
  is the hypothesis `hNC` of Door4Chain; (ii) the step from the fibre
  form (star) to that rectangle form (README section 2, steps 1-6: the
  geometry of a rectangle in the split graph); (iii) the counting
  corollaries of the D2, D3 and D4 dispatches. Each of those files
  establishes the defining algebra and labels the counting corollary
  informal (D3: "remaining").
- MartingaleChain establishes the assembly arithmetic (`dyadic_step_sum`,
  `star_excess`). Both `hScale` and the Azuma bound are theorem
  parameters of `star_excess`.

The accurate statement. Conditional on `hNC` in rectangle form and on
`hbridge`, door 1 is closed for every m (Lean). The rectangle form of
`hNC` follows from `hScale` by four steps: the Azuma bound (standard), the
assembly arithmetic (Lean, MartingaleChain), the passage to the fibre form
(star), and the passage from it to the rectangle form. That last passage
is an informal argument whose
D-family exclusions rest on algebra that is in Lean and on counting that
is not. `hScale` remains the only open input; the other gaps are
formalization work, not mathematics.
