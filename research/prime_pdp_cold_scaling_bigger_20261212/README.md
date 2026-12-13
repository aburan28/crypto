# Extend the PDP cold-mechanism scaling to bigger prime fields

Task T-293, 2026-12-12. PR #7923. Cold lane: #7898 -> #7899 -> #7910 -> this.
Review fixes: T-551 (owner review 2026-12-12T09:19:45Z).

**Revision status.** The v1 receipt (`native/runs/raw-result.json`, preserved
untouched) measured the ladder beyond p=2^22 into p ~ 2^24..2^28 but carried
acceptance defects, unpriced work and two analytic errors (see
`REPORT.md` §"Corrections" C1–C8): per-arm hit masks were missing, the split
arm's witness was never verified, rule-chain mid-adds and the both-lazy linear
scan were uncharged, skipped DP comparisons were recorded as below-DP rather
than unknown, the state bound was 2B^2 instead of 4B(B-1), and group sizes
were mis-stated as growing 16x per rung (they grow ~4x). The v1 receipts are
**unqualified for reproducible A/B performance claims** (same seed across
cells, no per-target hashes, no replicate panel, no A/A control, hash
randomization not frozen).

The review-fixed receipt is `native/runs/raw-result-rev1.json` (schema v2),
superseded measurement-wise by `native/runs/raw-result-rev2.json` (T-611
Item A: BTreeMap r_seen; witnesses byte-identical to rev1, comparison
inversion eliminated):
explicit planned-cell identities, per-arm success masks and cross-arm witness
parity, strict witness checks (arity, base membership, rule chain, exact sum)
on all four arms, complete per-arm accounting (group-law calls and point
comparisons beside group additions), per-target input/witness hashes and cost
vectors, an independent replicate panel, an A/A control, deterministic
containers on the measured path, and counting-allocator phase snapshots.
Tests: `cargo test --release` 24/24 (20 original + 4 review-fix).

Ladder headline (rev2, complete accounting — T-611 Item A): under the declared
cold-cost unit the density-1 winner is both-lazy bounded (5.99x / 4.85x /
5.20x in adds; 4.51x / 3.65x / 3.91x in group-law calls), **but the winner is
convention-dependent, not unit-dependent**: under point comparisons full wins
(3 vs 13,769-58,719 per median query — the rev1 `r_seen` scan inversion was
eliminated by the BTreeMap fix, 1,694x-7,278x fewer comparisons with
byte-identical witnesses), and per-query/panel-total adds readings favor full
too; the cold-cost adds crossover sits at ~6 queries per construction
(derived). Below-DP is **confirmed only at the one measured DP cell**
(p=2^24 multiplier 2: split 16,640 states vs DP 8,513,280 — 511.615x fewer
states; construction 33,280 vs 48,192,560 — 1448.094x cheaper) and **unknown**
at the skipped rungs, where the corrected derived bound 4B(B-1) < 64·sqrt(n) <
n (n >= 4096) compares to group cardinality, not to the unmeasured DP table.
At the 2^24 multiplier-2 cell (density 0.54) right-lazy wins — the map's
density cutoff moves with the box, as the crossover study predicted. All
witnesses re-checked by strict verification (arity, base membership, rule
chain, exact sum) on all four arms; cross-arm parity holds per target on all
500 primary targets; rev1→rev2 witness hashes identical on every arm.

- `REPORT.md` — design, declared falsification target, corrections C1–C8,
  historical (unqualified) v1 cells, rev1 cells, rev2 measurements
  (T-611 Item A), decision.
- `native/` — Rust crate; `cargo test --release` 25/25,
  `cargo run --release` writes `runs/raw-result-rev2.json`, all hard checks pass.
- `native/runs/` — raw JSON; v1 and rev1 preserved as-run, rev2 beside them.
- `pipeline.svg` — visual summary.

All values group-addition units (winner rule), `[pcc:unverified]`.
