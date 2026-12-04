# Gate-level terminal cut between the operands

Date: 2026-12-04. Rust measurement (`cargo run --release --bin terminal-cut --
results/seps/rows_b8.json`). Contract the operand input bits (A = P1's low
bits, B = P2's low bits plus the output/check vertex), make every gate vertex
capacity 1, and compute the minimum vertex cut through gates. This is the
optimal lopsided separator between the operands.

| relation | b | n | A | B | min gate terminal cut | b/2 | tw lower |
|---|---:|---:|---:|---:|---:|---:|---:|
| semaev-s3-smallx | 8 | 3850 | 4 | 5 | 8 | 4 | 22 |
| xonly-smallx | 8 | 9586 | 12 | 13 | 12 | 12 | 19 |
| s3-universal | 8 | 4483 | 4 | 6 | 8 | 4.5 | 22 |
| semaev-s3-smallx | 12 | 6600 | 6 | 7 | 12 | 6 | 30 |
| xonly-smallx | 12 | 16294 | 18 | 19 | 18 | 18 | 28 |
| s3-universal | 12 | 7574 | 6 | 7 | 12 | 6 | 30 |

## What this shows

- The minimum gate separator between the operands is at or above `b/2` in
  every measured encoder. The lopsided escape does **not** appear as a small
  operand cut; the rank/terminal-separator bound is not violated.
- The treewidth lower bounds are much larger (`22/19/22` at b=8,
  `30/28/30` at b=12) than the terminal cuts. The width is driven by the
  internal arithmetic, not by the operand separator.
- This is consistent with the terminal-separator lemma, but it does not prove
  `tw >= b/2`: a tree decomposition can have every bag below the terminal cut
  if the terminals are interleaved across bags (the path counterexample), and
  the gate cut only says one cut is large. The path/XOR gap remains.
- A counterexample to the theorem would need a decomposition whose max bag is
  below `b/2`; the measured lower bounds (`>= 19`) rule this out for these
  graphs, but not for all networks.

## Status

`tw >= b/2` remains open. The next proof obligation is an encoder-specific bag
lemma (or a stronger arithmetic-width lower bound); the gate-cut measurement
shows the lopsided escape is not a small operand cut in the measured graphs.

Artifacts: `crates/hashed-ecdl-tensor/src/bin/terminal-cut.rs`,
`terminal_cut_b8_rust.log`, `terminal_cut_b12_rust.log`.
