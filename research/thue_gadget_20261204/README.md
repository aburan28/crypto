# X3 (experiment 1) — asymmetric schoolbook products: operand width drives network width

Date: 2026-12-04. Campaign NEXT.md item 3, first sub-experiment (the Thue
gadget's widest gate class). Same branch/worktree as X1/X2.

## Question

The Thue-relayed chain (delphi a2-m51med) replaces every b×b product of the
chained-S3 relation with b×(b/2) products (half-width Thue-pair operands).
Premise to verify before building the chain: does halving the smaller
operand actually narrow the network in the same harness metric?

## New relations: `prod-bb`, `prod-bh`, `prod-hh`

Terminals X, Y, Z with the exact schoolbook constraint X·Y = Z; operand
widths b×b, b×⌈b/2⌉, ⌈b/2⌉×⌈b/2⌉. Semantics validated exhaustively at
b = 8, 12 (every (X, Y) pair, accept Z = XY, reject Z = XY+1).

## Measurements (`prod_rows.json`, b = 8..24, schoolbook, 20 restarts)

| relation | min-fill width at b=8/12/16/20/24 | fitted width slope |
|---|---|---|
| prod-bb  | 32 / 49 / 75 / 97 / 119   | ≈ 5.44·b − 11 |
| prod-bh  | 17 / 30 / 43 / 57 / 72    | ≈ 3.44·b      |
| prod-hh  | 12 / 23 / 32 / 42 / 51    | ≈ 2.44·b      |

Ratios: bh/bb ≈ **0.63**, hh/bb ≈ **0.45** (lower-bound slopes: 1.00b,
0.95b, 0.65b — looser but same ordering). The premise holds: the widest
gate class of the Thue gadget is ~0.63× the full product in-width, matching
the a2-m51med prediction (its "0.63b+6 vs 1.25b+6" is the same 0.63 ratio
in the prior campaign's tighter gadget metric).

## Caveat (absolute comparability)

This crate's `schoolbook_multiply` accumulates rows through a full-width
addition chain, so its absolute widths (~5.4·b for b×b) are ~4.3× the prior
campaign's carry-save MUL gadget metric (1.25b+6). The ratio measurement is
internally consistent (same encoder for all three relations), but the full
Thue-relayed S3 step (next sub-experiment) must use a carry-save
accumulator layout before its width is compared against the 1.94b chained
family or the b/4 floor. Kill criterion status: "slope ≥ 1.1 ⇒ narrowing
the operand does not narrow the network" — not triggered; bh and hh narrow
substantially.

## Reproduction

    ./target/release/tensor-treewidth --bits 8,12,16,20,24 \
      --relations prod-bb,prod-bh,prod-hh --multipliers schoolbook \
      --restarts 20 --minfill-max-bits 24 --out research/thue_gadget_20261204/prod_rows.json
