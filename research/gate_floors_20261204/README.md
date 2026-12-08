# X8 — gate floors: generic constant multipliers are wide, degenerate ones are O(1)

Date: 2026-12-04. Campaign NEXT.md item 8, from delphi a1 (Lemma A, the
constant-multiplier / reduction floor that closes RNS, rational-
reconstruction and constant-basis encodings). Same branch/worktree.

## Claim tested (Lemma A)

The gate `G_c = {(y, z) : z ≡ c·y (mod p)}` carries the same floor as the
b×b product for generic c (predicted slope ≈ 1.0–1.25, the schoolbook
class), but collapses for degenerate c ∈ {1, 2^k, p−1} (predicted
constant width). Kill: a random-c network with tw < 0.35b at b ≥ 16.

## Relations (`cm-rand`, `cm-one`, `cm-two`, `cm-neg`)

Terminals y, z (b bits); `z = c·y mod p` under the encoder's canonical
modular circuit (schoolbook multiplier, folded constant rows, free
quotient witness, equality) for c = (p−1)/3 (generic), 1, 2; and the
canonical negation `z = 0 − y mod p` for c = p−1. Semantics validated
(2000 random positives/negatives each, plus non-canonical y ≥ p rejected
— pass at b = 8, 12).

## Measurements (`cm_rows.json`, `cm_rand_schoolbook.json`; schoolbook, 10 restarts)

| relation | lower bounds b=8/12/16/20/24 | fitted lower slope |
|---|---|---|
| cm-rand  | 14 / 16 / 22 / 25 / 32 | **1.125 / bit** |
| cm-one   | 2 / 2 / 2 / 2 / 2       | 0 |
| cm-two   | 6 / 6 / 6 / 6 / 6       | 0 |
| cm-neg   | 5 / 5 / 5 / 5 / 5       | 0 |

- **Generic c is wide**: 1.125b lower-bound slope, the same class as the
  b×b product (prod-bb measured 1.00b lower slope in X3-exp1); the kill
  (tw < 0.35b at b ≥ 16: lower 22 at b=16, 25 at b=20) is nowhere near.
- **Degenerate c collapses**: constant widths (lower 2–6, heuristic
  uppers 7–16) — exactly the A1 "c = 1, 2^k, p−1 → ≤ 3" class in the
  campaign's lower-bound metric.
- **Multiplier caveat (important for the record)**: with the encoder's
  DEFAULT Fourier multiplier, the same constant-multiplication circuit
  measured ~16b (131/197/259/389/389 — NTT butterfly vertices of large
  arity). That is an encoding property of the Fourier circuit, not of the
  function. Every gate-floor claim in this harness must name its
  multiplier; the schoolbook numbers are the ones comparable with the
  campaign's product-floor table.

## Consequence for the campaign map

Lemma A's mechanism is confirmed at toy size: a generic constant forces
the full multiplier + reduction structure, so the representation-
engineering routes that replace b×b products with constant
multiplications or base extensions (RNS/CRT, rational reconstruction,
constant-basis encodings) do not escape the product floor — they only
move it. Combined with X1 (per-split rank) and X5 (link rigidity), the
only surviving door-1 escape classes remain the ones a5 listed:
Monte-Carlo product checks, batched accounting outside |FB|·T, and
representations that never form a full product at all (the Thue family,
measured at 0.65× in X3).

## Reproduction

    ./target/release/tensor-treewidth --bits 8,12,16,20,24 \
      --relations cm-rand,cm-one,cm-two,cm-neg --multipliers schoolbook \
      --restarts 10 --minfill-max-bits 16 --out research/gate_floors_20261204/cm_rows.json
