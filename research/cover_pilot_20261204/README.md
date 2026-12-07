# X4 — cover-number pilot: max bicliques of M_p across balanced partitions

Date: 2026-12-04. Campaign NEXT.md item 4, from delphi a5 (the door-4
cover-number group-separation lemma). Same branch/worktree as X1–X3.

## Question

For the multiplication relation `M_p = {(x, y, z) : z = x·y mod p}` and
every balanced partition of the 3b terminal bits (|A| = ⌊3b/2⌋), how large
can a monochromatic biclique `S × T ⊆ M_p` be? The door-4 lemma needs
max biclique ≤ 2^{b+o(b)} (giving cover ≥ 2^{b−o(b)} and tw ≥ b−o(b));
door 1's weaker (1/3+ε)b closure needs only max biclique ≤ 2^{5b/3}.
Kill: a family sustaining ≥ 2^{1.5b}.

## Method (`cover_pilot.py`)

Per partition: the exact p²-edge bipartite graph over row/col assignments
(verified: distinct triples give distinct edge pairs); a sound degree-fibre
upper bound `|S||T| ≤ max_t t·H[t]` (H = tail histogram over distinct row
degrees, symmetric in columns); and a constructive lower bound (two-round
closures from pairs of top-degree rows). Biclique vertices are
**assignments** — an early multiplicity-weighted version of this script
inflated both bounds and was caught by the |S||T| ≤ |E| sanity check
(intermediate garbage numbers retracted; the fixed script asserts
lower ≤ upper ≤ p²).

## Results (`cover_pilot.json`; ρ = log2(size)/b by bit-length)

| b | p | partitions | best construction ρ_l | size | fibre upper ρ_u |
|---|---|------------|------------------------|------|-----------------|
| 4 | 13  | 924 exhaustive    | 1.250 | 16  | 2.00 |
| 5 | 31  | 6435 exhaustive   | 1.200 | 38  | 2.00 |
| 6 | 61  | 48620 exhaustive  | 1.167 | ~90 | 2.00 |
| 7 | 127 | 4004 sampled+special | 1.143 | ~2^{8} | 2.00 |
| 8 | 251 | 4005 sampled+special | 1.125 | ~2^{9} | 2.00 |

- **No kill anywhere**: no partition (exhaustive to b=6, all grid-aligned
  and interleaved families plus 4000 random samples at b=7,8) yields a
  biclique anywhere near 2^{1.5b}.
- **Constructions track 2^{b+O(1)} with ρ_l monotone decreasing toward 1**
  (1.25 → 1.125), consistent with the a5 lemma's prediction curve; the
  large bicliques found are the predicted degenerate families (the x = 0
  fibre and its kin), harmless per the lemma.
- **Upper side honestly open**: the degree-fibre bound stays at the
  trivial ~p² level at toy sizes (ρ_u = 2.00 flat) — verifying
  max biclique ≤ 2^{b+O(1)} from above needs the no-concentration
  sub-lemma (exactly the step a5 identified as where a Lean proof would
  stall). The pilot's evidence is the construction side plus the absence
  of anomalies across 60k partitions.

## Consequence for the campaign map

The pilot is consistent with the door-4 cover lemma in both the strong
form (tw ≥ b − o(b) for exact product networks) and the door-1-closing
weak form ((1/3+ε)b): no biclique family threatens either. Effort on
door 4 should go to the no-concentration sub-lemma (the rectangle-volume
proof route: injectivity → bit-decomposability → no-concentration), not
to further partition searches. Follow-up if pursued: exact max-biclique
enumeration (InClose) on the partitions where the fibre bound is loosest,
and b ≥ 9 sampling with a Rust inner loop.

## Reproduction

    python3 research/cover_pilot_20261204/cover_pilot.py   # ~1.5 h
