# Extend the PDP cold-mechanism scaling to bigger prime fields

Task T-293, 2026-12-12. PR #7923. The scaling ladder (PR #7910) stopped at
p=2^22, where the DP builder's memory and construction stop being
toy-feasible. This pushes the ladder into p ~ 2^24..2^28.

**Revision history.** v1 (this branch's original receipt,
`native/runs/raw-result.json`) carried the measurements below. The owner
review of 2026-12-12T09:19:45Z (pinned head `34d03d0a8f4c`) found acceptance
defects, unpriced work and two analytic errors; the fixes are Conductor
T-551. This file now carries: the corrections (§"Corrections"), the v1
measurements marked **historical and unqualified** (§"Historical measurements
(v1)"), and the review-fixed receipt (§"Rev1 measurements"). The v1 receipt
itself is preserved untouched.

## Design

Ladder p in {16777259, 67108879, 268435459} (2^24, 2^26, 2^28; the lane's
exact O(p) enumeration finds the prime-order curve at each size). Per rung:
a density-1 cell (box B = 4 n^{1/4}, multiplier 4) measuring all four cold
mechanisms; the DP comparison is retained only where construction and memory
stay feasible. One DP-comparison cell beyond 2^22 at the density the DP
builder can still carry (p=2^24, multiplier 2). 50 matched LCG targets per
cell (seed 0x20261212).

Falsification target (declared before running): (1) every density-1 cell
must have a no-construction arm winning, matching the 2^22 measurement, or
the deviation is reported; (2) the DP-comparison cell must confirm
below-DP; (3) skipped DP comparisons are named gaps, never silent.

## Corrections (owner review 2026-12-12T09:19:45Z)

### C1. State bound: 4B(B-1), not 2B^2

B is the **x-window width**, not the cardinality of the signed point set.
Each x yields at most two points (±y), and equal-x pairs are excluded. Each
half stores at most `4·binom(B,2) = 2B(B-1)` distinct sums (commutative
unordered pairs), so both halves together hold at most **4B(B-1)** states —
not the report's `2B^2` as a general bound. For `B = 4·floor(n^{1/4})` the
corrected universal upper bound is **< 64·sqrt(n)**, below `n` for `n >= 4096`.
This compares to the **full group cardinality**, NOT a lower bound on the
unmeasured DP table size.

### C2. Skipped DP comparisons are UNKNOWN, not below-DP

v1 wrote `below_dp: true` (and an analytic "holds at every density-1 rung
without measuring the DP") for the three DP-skipped cells. With C1's corrected
bound and the group-cardinality comparison above, the skipped comparisons are
**unknown** — named gaps, as the design promised, but not confirmed. The one
actually measured comparison is the p=16777259 multiplier-2 cell:
**511.615x fewer states** (8,513,280 DP vs 16,640 split) and **1448.094x
cheaper construction** (48,192,560 vs 33,280 counted adds).

### C3. Group sizes grow ~4x per rung, not 16x

The ladder steps 2^24 -> 2^26 -> 2^28: group sizes grow **~4x per rung**
(16x across the whole ladder). v1's "group sizes grow 16x per rung" was wrong.

### C4. Fixture-specific state bound from archived construction totals

The archived split construction totals give a stronger fixture-specific upper
bound on the two-table state count: `construction/2` = 61,008 / 117,648 /
227,528 / 16,640 (ordered-pair symmetry: construction counts ordered pairs,
states are unordered). All four observed split-state counts (60,936 / 117,612
/ 227,528 / 16,640) satisfy it.

### C5. Unpriced work in v1 (fixed in rev1)

- `lib.rs:2634` (`lazy_both_query`) used `r_seen.iter().position` — a linear
  scan of a growing vector, not a hash lookup. Its cost is not bounded by the
  group-addition counter. rev1 counts every element comparison
  (`point_comparisons`).
- `lib.rs:2346-2361` (`rule_chain_ok`) incremented the group-add counter only
  for the last addition: the two earlier calls on every successfully verified
  four-point witness were uncharged. `SplitTable::query`'s inline chain had
  the same defect. rev1 charges every group-law call (`group_law_calls`) and
  every point comparison (`point_comparisons`), on the measured path
  (construction sites included; the unmeasured utility DLP/log paths are
  outside the measured mechanisms and unchanged).
- Consequence: the v1 aggregate-count ratios (5.99x / 4.85x / 5.20x full vs
  both-lazy at the three rungs) recompute correctly from the v1 JSON as
  group-add ratios, but they were computed under incomplete accounting. rev1
  re-derives them under complete per-arm counters and reports winner
  robustness across units (adds / group-law calls / point comparisons).
  Timing and per-target cost evidence is retained in rev1 (per-target cost
  vectors), absent in v1.

### C6. Acceptance defects in v1 main.rs (fixed in rev1)

- `found` was incremented only from `split.query`; the other three arms'
  `None` results were silently accepted (only `Some` witnesses were checked,
  and the split arm's witness was never checked at all).
- The JSON never recorded per-arm hit masks, so `verified=true + density=1`
  did not imply the winning arm recovered every target.
- The high-density acceptance filter used `d > 0.9` instead of requiring the
  three planned multiplier-4 cells to complete; `dp_cells.iter().all(...)`
  passed vacuously on no DP cells.
- right-lazy was counted as a "no construction" arm although `left_constr`
  is charged. rev1's no-construction set is {on-demand, both-lazy}.
- rev1 requires: explicit planned-cell identities, per-arm success masks and
  cross-arm witness parity, failure/timeout records, and exact witness
  arity / base-membership / rule-chain checks before any median comparison.
  The original receipt is preserved.

### C7. Reproducibility of the v1 receipts

v1 used the same LCG seed (0x20261212) across all cells; the two cells on the
first curve intentionally share the target panel by source construction; no
per-target input/output hashes, no independent replicate panel, no A/A or
timing controls; HashSet/HashMap default hash randomization was not frozen.
**The v1 aggregate receipts are therefore unqualified for reproducible A/B
performance claims**; seeds are not retroactively invented. rev1 adds:
per-target input/witness hashes (FNV-1a 64), an independent replicate panel
(seed 0x20261213), an A/A control (deterministic fragments byte-identical),
deterministic containers on the measured path (BTreeSet/BTreeMap/Vec only),
per-target cost vectors, wall time and counting-allocator peak snapshots per
phase.

### C8. M31 note

No M31 run was performed. If a future authorized M31 run is admitted, the
existing registered curve should be used instead of O(p) curve discovery; the
active PDP lane owns the implementation.

## Historical measurements (v1) — UNQUALIFIED for reproducible A/B claims

Group-addition units, `[pcc:unverified]`; see Corrections C1–C8 and §C5 for
what v1 did not price. Preserved as-run.

### Density-1 cells (multiplier 4)

| p | n | B | split states / constr | cold: full / right-lazy / on-demand / both-lazy | winner |
|---|---|---|---|---|---|
| 16777259 | 16773749 | 252 | 60936 / 122016 | 122529 / 63101 / 261370 / **20454** | both-lazy |
| 67108879 | 67116523 | 360 | 117612 / 235296 | 236207 / 124115 / 1118449 / **48730** | both-lazy |
| 268435459 | 268420639 | 508 | 227528 / 455056 | 455987 / 236385 / 2125195 / **87641** | both-lazy |

DP skipped at all three rungs — named gap; v1's "analytic bound carries the
claim" is corrected by C1/C2 to **unknown**.

### DP-comparison cell beyond 2^22 (p=16777259, multiplier 2)

DP: 8,513,280 states, 48,192,560 construction additions. Split: 16,640
states, 33,280 additions. **Below-DP confirmed: 511.615x fewer states,
1448.094x cheaper construction.** Density 0.54; the winner there is
right-lazy (31,679 vs full 36,262, both-lazy 37,365) — a different winner
than the 2^22 multiplier-2 cell at density 0.50 (full won): the map's density
cutoff moves with the box, and at this cell right-lazy's construction saving
outweighs full's cheaper miss path.

### v1 findings (as recorded; corrected where noted)

1. The density-1 winner transferred across the whole ladder: both-lazy won
   at 2^24, 2^26 and 2^28 (5.99x / 4.85x / 5.20x below the full table as
   group-add ratios under v1's incomplete accounting — see C5), matching the
   2^22 high-density rung.
2. Below-DP holds at 2^24 where the DP is still measurable, with the gap
   widening (511.615x states, 1448.094x construction at 2^24 vs 31x/77x at
   2^16). At the skipped rungs: **unknown** (C2).
3. The DP-feasibility boundary is a result: the DP comparison stops being
   measurable between 2^22 (feasible) and 2^24 multiplier 4 (infeasible).
4. Split construction continues to scale ~B^2 (122K..455K additions across
   the ladder) while group sizes grow **~4x per rung** (C3, corrected from
   "16x per rung").
5. On-demand never won at any rung (box-scan cost scales with B).

## Rev1 measurements (review-fixed receipt)

Receipt: `native/runs/raw-result-rev1.json` (schema
`prime-pdp-cold-scaling-bigger/v2`); the v1 receipt is preserved untouched
(sha256 20116d54...). Conductor T-551. All values `[pcc:unverified]`.

**Hard checks: PASS** — planned-cell identities complete (3/3 mult-4 cells +
the DP cell measured), all witnesses strictly verified (arity, base
membership, prefix rule chain, exact sum) on all four arms, cross-arm
per-target parity on every target of every pass (10 passes x 50 targets),
A/A deterministic fragments byte-identical, replicate panel agrees at
density 1.00 with the same winner, no gaps. Allocator snapshots: query-phase
retention ~11 KB/cell; DP-cell peak 1.41 GB. Cell wall times (practicality
only): 4.6 s / 18.4 s / 43.2 s primary; 52.8 s DP.

**The accounting correction, quantified.** Every arm's median query gained
exactly **+2 group additions** — the two uncharged prefix-chain adds per
verified four-point witness (C5): v1 full 122529 -> rev1 122531, right-lazy
63101 -> 63103, on-demand 261370 -> 261372, both-lazy 20454 -> 20456 (at
2^24; same +2 at every rung). The v1 aggregate ratios therefore survive the
adds correction almost unchanged: **5.99x / 4.85x / 5.20x** (full vs
both-lazy), and under group-law calls (adds + negations): **4.51x / 3.65x /
3.91x** — both-lazy still wins those units.

**The ranking does not survive point comparisons.** The review's C5 concern —
`lazy_both_query`'s `r_seen.iter().position` linear scan, "not bounded by the
group-addition counter" — is now priced: both-lazy's median query costs
**23,324,366 / 132,216,433 / 427,379,384 point comparisons** at the three
rungs (the scan walks a growing vector per left state), while full split's
median query costs **3** (its BTreeMap lookups' internal comparisons are also
uncharged — ~16 per lookup, ~4k per query — which does not approach closing
the gap). **By point comparisons full wins by 7.8Mx / 44Mx / 142Mx.** The
winner is therefore unresolved across units: both-lazy bounded in adds and
group-law calls; full ahead by comparisons. Per the lane's ranking
discipline, no unit is privileged silently; all three readings are reported
beside each other in the receipt (`winner`, `winner_by_glc`,
`winner_by_pc`).

### Rev1 primary cells (density 1.00 on all four arms; m=4; 50 targets)

| p | B | median query adds (full/rl/od/bl) | total adds | winner (adds) | winner (glc) | winner (pc) | med pc (full / both-lazy) |
|---|---|---|---|---|---|---|---|
| 16777259 | 252 | 515 / 2095 / 261372 / 20456 | 122531 / 63103 / 261372 / 20456 | both_lazy | both_lazy | full | 3 / 23,324,366 |
| 67108879 | 360 | 913 / 6469 / 1118451 / 48732 | 236209 / 124117 / 1118451 / 48732 | both_lazy | both_lazy | full | 3 / 132,216,433 |
| 268435459 | 508 | 933 / 8859 / 2125197 / 87643 | 455989 / 236387 / 2125197 / 87643 | both_lazy | both_lazy | full | 3 / 427,379,384 |

Construction (charged): split 122016 / 235296 / 455056 adds (= glc);
left-half 61008 / 117648 / 227528 adds (= glc). Split states 60936 / 117612
/ 227528 — all below the fixture-specific bound construction/2 (C4).

### Rev1 DP cell (p=16777259, mult 2, density 0.54)

DP 8,513,280 states / 48,192,560 construction adds vs split 16,640 states /
33,280 adds: **below-DP measured — 511.615x states, 1448.094x construction**.
Winner right-lazy (31,681 vs full 36,264, both-lazy 37,367, on-demand
992,485) — the +2 rule-chain correction applied; v1's density-cutoff finding
stands.

### Determinism cross-check

The first rev1 attempt wrote malformed JSON (a `null`-prefixed dp field and
an extra hit_masks bracket — both fixed; the file is preserved as
`raw-result-rev1-malformed.json`). The corrected rerun reproduces the first
attempt exactly on every deterministic field: 500/500 input hashes,
2000/2000 witness hashes, 10/10 median vectors identical. A/A (in-run) and
the cross-attempt check together pin determinism of the measured path; wall
times are excluded from A/A by construction.

### Rev1 findings

1. **v1's undercount is exactly the rule-chain prefix adds**: +2 per verified
   witness query, every arm, every rung. No other counter moved.
2. **v1's 5.99x/4.85x/5.20x ratios hold under adds and under group-law
   calls** (4.51x/3.65x/3.91x) — the both-lazy advantage is real in those
   units.
3. **The hidden cost the review flagged is the r_seen scan**: 23M-427M point
   comparisons per median query, vs full's 3. Under comparisons the ranking
   inverts; the winner is unresolved across units and reported as such.
   A hash-based r_seen (or bounded scan) would remove the inversion — a
   mechanism change, recorded as the next step, not claimed here.
4. **Parity holds everywhere**: all four mechanisms agree per target on all
   500 targets of the primary panel and on the replicate/A-A panels.
5. **Below-DP is measured once** (511.615x / 1448.094x) and **unknown at the
   skipped rungs** (C2), with the corrected derived bound 4B(B-1) < 64 sqrt(n)
   comparing to group cardinality.

### Rev2 measurements (T-611 Item A: BTreeMap r_seen; receipt `raw-result-rev2.json`)

The owner review's unpriced-work item — `lazy_both_query`'s
`r_seen.iter().position` linear scan — is eliminated: `r_seen` is now a
`BTreeMap<Pt, Vec<usize>>` with first-inserted-witness semantics preserved
(identical witness selection, deterministic per the frozen-randomization
discipline), and its probes are charged as `table_lookups`.  The rev2 ladder
re-run (primary + DP + replicate + A/A, 10 passes) writes
`runs/raw-result-rev2.json`; rev1 and v1 are preserved untouched.

**Hard checks: PASS** — planned cells complete, all witnesses strictly
verified, parity 4/4 on every target, A/A byte-identical, replicate agrees at
density 1.00.  Allocator peak 1.41 GB (DP cell); query-phase retention ~11 KB.

**Semantic preservation, cross-checked:** rev1 ↔ rev2, all 10 passes:
input hashes identical (500/500), **every arm's per-target witness hashes
identical (including both-lazy's — the BTreeMap returns exactly the
first-inserted witness the linear scan returned)**, found masks identical,
and every arm's median add vector identical.  The fix changed the scan
structure and nothing else.

**The inversion is resolved.**  Both-lazy's median point comparisons fell
from 23,324,366 / 132,216,433 / 427,379,384 (rev1) to **13,769 / 32,713 /
58,719** (rev2) — a 1,694x / 4,042x / 7,278x reduction; the residual is the
pair-generation loop's same-x checks.  The remaining comparison-unit gap
(full's 3 vs both-lazy's 13,769-58,719 — 4,590x / 10,904x / 19,573x) is
structural: full's query is a table lookup with a 3-comparison chain, not a
scan.

**The winner is convention-dependent, not unit-dependent** (all readings
from the rev2 receipt):

| reading | full | right-lazy | on-demand | both-lazy | winner |
|---|---|---|---|---|---|
| cold-cost adds (construction-once + median query; the declared lane unit) | 122,531 / 236,209 / 455,989 | 63,103 / 124,117 / 236,387 | 261,372 / 1,118,451 / 2,125,197 | **20,456 / 48,732 / 87,643** | both-lazy (5.99x / 4.85x / 5.20x) |
| cold-cost group-law calls | 123,043 / 237,119 / 456,919 | 64,149 / 127,350 / 240,815 | 521,695 / 2,233,666 / 4,245,963 | **27,255 / 64,943 / 116,815** | both-lazy (4.51x / 3.65x / 3.91x) |
| point comparisons (any convention) | **3** | 1,059 / 3,256 / 4,451 | 1,059 / 3,256 / 4,451 | 13,769 / 32,713 / 58,719 | full (4,590x / 10,904x / 19,573x) |
| per-query adds (construction excluded) | **515 / 913 / 933** | 2,095 / 6,469 / 8,859 | 261,372 / 1,118,451 / 2,125,197 | 20,456 / 48,732 / 87,643 | full (40x / 53x / 94x) |
| panel-total adds (50 targets, construction once) | **147,766 / 181,859 / 273,649** (derived from medians) | — | — | 1,022,800 / 2,436,600 / 4,382,150 | full (~7x / ~13x / ~16x) |

Derived reading (labeled derived): the cold-cost adds crossover between
full and both-lazy sits at ~6 queries per construction at these densities
(122,016 / (20,456 − 515) ≈ 6.1 at 2^24): both-lazy pays for one-off cold
queries; full amortizes from ~7 targets onward.  The query-count crossover
is a distinct axis from the crossover study's density axis (PR #7899).

## Decision

(v1, as run — unqualified) the cold-mechanism conclusions extended to bigger
prime fields at every measured cell under v1's accounting.

(rev2, final) under the declared cold-cost unit the density-1 winner remains
both-lazy (5.99x / 4.85x / 5.20x in adds; 4.51x / 3.65x / 3.91x in
group-law calls); under point comparisons and per-query/panel-total adds
readings, full wins.  **The winner is reported per reading, not averaged**:
a mechanism choice needs the query regime (one-off cold query vs repeated
panel).  The r_seen pathology is eliminated (1,694x-7,278x fewer comparisons
per median query, witnesses byte-identical); below-DP is measured once
(511.615x states / 1448.094x construction) and unknown at the skipped rungs,
with the corrected derived bound 4B(B-1) < 64 sqrt(n) < n (n >= 4096)
comparing to group cardinality.  Class: engineering + accounting — scaling
measurements of existing mechanisms under complete accounting; no new
mechanism claimed.

## Caveats

- Group-addition units for the winner (declared lane unit); rev1 records
  group-law calls and point comparisons per arm beside it (C5). Construction
  charged per mechanism, median query per cell; 50 targets per cell; box
  construction, root work, hashing, memory unpriced and shared (rev1 adds
  counting-allocator phase snapshots as evidence, still unpriced in the
  winner rule).
- One curve per rung (the first prime-order curve the exact enumeration
  finds); one extra high-density cell per the declared design.
- The corrected below-DP statement at skipped rungs is **unknown**, with the
  derived bound labeled derived and comparing to group cardinality (C1/C2).
- Runtime is dominated by the exact O(p) point enumeration for curve
  discovery (the 2^28 rung alone enumerates ~268M points).
- v1 determinism claim ("repeated runs byte-identical") stands as a
  determinism observation only; v1 lacked the A/A control, replicate panel
  and frozen hash randomization to qualify it as a reproducible-A/B receipt
  (C7). rev1 carries all three.

## Reproduction

```
cd research/prime_pdp_cold_scaling_bigger_20261212/native
cargo test --release   # 24/24 (20 original + 4 review-fix tests)
cargo run --release    # writes runs/raw-result-rev1.json; all hard checks pass
# runs/raw-result.json (v1) is preserved and NOT rewritten by the program
```
