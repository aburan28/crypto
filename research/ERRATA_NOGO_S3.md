# ERRATA — NO_GO.md §3 and the construction table (round 2, 2026-12-04)

Grounded by X1–X6 (commits 30db3703ebe, 34e12b9abe8, 0d35006992e,
4a4c80fcb80, 16bcf5ca1bd, 3506a46acc8, eb88de0e0c3 on
`research/neq-model-split-20261204`). The Lean cores are untouched; the
corrections are to the prose translation steps.

## 1. The rank "floor" (§3, `rank_cap`)

As written, §3 reads "the universal (target-free) relation has the
stronger separator-rank bound 3t ≥ b (rank_cap)". Corrections:

- `rank_cap` (Lean) is the arithmetic wrapper for a **fixed split**. The
  prose step "the rank bound forces t ≥ max iA iB" must specify the split
  and argue it for **every** balanced split. X1's NEQ witness: natural
  split x|y has rank exactly 2^b, while balanced mixed splits measure
  ranks 2, 5, 17, 65 (= 2^s + 1) — rank floors evaluated at a chosen
  split are unsound in general.
- The separator-rank bound is a **counting-model** (contraction) bound.
  NEQ admits a finding network of certified treewidth ⌈log₂ b⌉ + 3
  (harness-verified tree decompositions, X1) against natural-split rank
  2^b. Any use of "tw ≥ b/3" against a *finding* algorithm must go
  through a cover-number argument. The correct instrument is the door-4
  cover lemma (X4's pilot: no biclique family near 2^{1.5b} across 60k
  partitions; the no-concentration sub-lemma remains the open step).
- Contrast: the S3 **link** relation IS split-rigid — X5 measured rank
  ≈ 2^{b−1} under all 12,870 balanced splits at b=8 (and 30 random splits
  at b=10, 12) — so rank arguments survive for the link/multiplication
  class, now as measured evidence rather than assumption.

## 2. The construction table (§2 rows 1–2: "chained ~2.2b", "xonly 1.94b")

The numbers stand as **dense-contraction measurements** of the network
encodings, but they are not the cost of finding relations:

- X2's two-list harvest solves the same small-x relation problem
  end-to-end (30/30 planted dlogs at b = 16..31, m ∈ {4,6}) at
  2^{(1/2+1/(2m))b+O(1)} total, i.e. **2^{0.458b} amortized per relation
  at m = 12** — the honest generic benchmark, sealed there by the
  Nechaev–Shoup-style wall (delphi a3). The "gap of roughly 1.7–2.0 in
  the exponent" should read: gap from the generic optimum (0.458b) to the
  b/4 technique cap is ~1.8×, and every known *non-generic* (algebraic)
  solver measures worse than generic.
- Under the a4 single-solve regime (a = 1/(m−1)), O(1) all-solutions
  solves yield the full relation matrix (X6: rank 61/61 from two targets
  at m = 7, b = 31), so door 1's budget is the **solver width**
  `tw ≤ b/3 @ m ≥ 7` — not |FB|·T at m ≥ 12.
- The measured ~2b cluster now has a mechanism: X5's link-rank rigidity
  (rank ≈ 2^{b−1} under every split) supports `tw ≥ b − o(b)` for the
  chained/reduction class conditional on the cover/protocol step —
  explaining why every chained encoding measures ~2b (two live
  b-residues), and closing that class well above the cube-root budget.

## 3. What does not change

- The b/4 fooling-set technique cap and the fixed-target measurements.
- No classical cube-root algorithm exists or is claimed; the frontier is
  now: a non-generic relation finder at ≤ 2^{b/3} (single-solve regime)
  vs the generic wall at 2^{0.458b} amortized — or the cover-number lemma
  at (1/3+ε)b closing door 1 for every m.
- The p-adic, isogeny, transfer, advice and multi-target closures.

## Public note

This errata should ride the next PR to isogeny-labs/crypto alongside the
X1–X6 research directories (branch `research/neq-model-split-20261204`,
unpushed).
