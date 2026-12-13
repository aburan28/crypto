# Protocol: resolving the PDP cold-mechanism winner across units

Frozen 2026-12-13 before any measurement code was written or any datum taken.
Policy `isogeny-labs/experiment-seeds/v1`; skill `controlled-experiment`.
Every number produced under this protocol is `[pcc:unverified]`.

## Question

PR #7923 (`research/prime_pdp_cold_scaling_bigger_20261212/`) reports the
density-1 cold winner as **unresolved across units**: both-lazy bounded wins
in group additions (5.99x / 4.85x / 5.20x) and group-law calls (4.51x / 3.65x
/ 3.91x), while full split wins in point comparisons by 7.8Mx / 44Mx / 142Mx.
Its own report names the cause and the next step: the both-lazy arm tests
`r_seen` membership with a linear scan, and "a hash-based or bounded `r_seen`
scan would remove the comparison-unit inversion ... recorded as the next step,
not claimed here".

Reading that code gives two distinct defects, which this study separates.

- **D1, implementation.** `lazy_both_query` phase 1 holds `r_seen` as a `Vec`
  and finds a complement by scanning it element by element, charging one point
  comparison per element (23M-427M per median query). Phase 2 of the same
  function already uses an ordered map.
- **D2, accounting.** The rival arms look membership up in a `BTreeMap`
  (`SplitTable::query` calls `self.left.get(&comp)`), and a `BTreeMap` lookup
  charges **zero** point comparisons; only `table_lookups` is bumped. The
  receipt shows full split at exactly 3 point comparisons per median query at
  every rung, with the left table growing from 60,936 to 227,528 states. A
  membership cost independent of table size is the signature of unpriced work.

So the reported inversion compares one arm's membership priced in full against
its rivals' membership priced at zero. The point-comparison unit is not
commensurable across arms as charged, and no winner can be read from it either
way. This study makes the unit commensurable and reports what survives.

## Design

One measurement binary holds every arm. The baseline arm is **the merged code
itself**, called through a path dependency on
`research/prime_pdp_cold_scaling_bigger_20261212/native`, not a copy: nothing
about the published behaviour can drift under this study's hands.

New in this study:

- `ChargedSet`, an open-addressing membership table (power-of-two capacity,
  linear probing, deterministic SplitMix64-derived hash of the point, growth
  at load factor 1/2, **first-wins** insertion). Every key comparison it
  actually performs is charged, one per occupied slot inspected, on insert, on
  probe and on every reinsertion during growth. Nothing is derived or modelled:
  the counter counts the comparisons the structure makes.
- `lazy_both_query_charged`: `lazy_both_query` with `r_seen` and the phase-2
  left set held in a `ChargedSet`. First-wins insertion reproduces the scan's
  choice of witness exactly, because the scan returns the earliest-inserted
  match.
- `split_query_charged`: `SplitTable::query` with the `BTreeMap::get`
  membership replaced by a `ChargedSet` probe, and the table's construction
  charged for its insertions. This is what prices D2.

## Arms and units

Arms per cell: `full_split` (as merged), `full_split_charged`, `right_lazy`
(as merged), `on_demand` (as merged), `both_lazy_scan` (as merged),
`both_lazy_charged`. Units reported for every arm: group additions,
group-law calls, point comparisons. The lane's declared winner unit is group
additions; this study adds no new unit and privileges none.

## Fixtures

The predecessor's ladder, unchanged: p = 16777259 (2^24), 67108879 (2^26),
268435459 (2^28), multiplier 4, m = 4, and its DP cell (p = 16777259,
multiplier 2). Curves come from the same deterministic discovery
(`prime_order_curve`), and this study records the discovered (a, b, n, G) in
its receipt so a replay need not repeat the O(p) enumeration. Target seeds:
primary `0x20261212` and replicate `0x20261213`, the predecessor's own, so the
targets are the same points; the A/A control re-runs the primary cells.

Target counts are 50 per cell as in the predecessor. If the baseline scan arm's
cost makes a cell infeasible in this container, the target count for that cell
is reduced and **the cell is recorded as a named gap with the exact resource
that broke and the count actually run** (the pinned goal's rule). No cell is
silently shortened.

## Preregistered predictions

- **P1, witness identity.** `both_lazy_charged` returns a byte-identical
  witness to `both_lazy_scan` on every target of every cell. This is the
  control that the change is bookkeeping, not mechanism.
- **P2, arithmetic invariance.** Group additions and group-law calls per
  target are identical between the two arms, on every target of every cell.
- **P3, D1.** `both_lazy_charged` point comparisons per median query fall by
  at least two orders of magnitude against `both_lazy_scan`.
- **P4, D2.** `full_split_charged` point comparisons per median query exceed
  the merged arm's 3, and unlike the merged arm they grow with the left
  table's state count across the ladder.
- **P5, resolution.** Under commensurate charging the three units name the
  same winner at a cell. If they do not, the winner stays reported as
  unresolved and the disagreement is attributed.

## Decision rule

- P1 or P2 fails: the new arm is a different mechanism; the comparison is void
  and nothing is concluded about the winner. The failure is reported.
- P1 and P2 hold, P3 and P4 hold, P5 holds: the inversion was an artifact of
  the two defects, and the winner under commensurate charging is reported as
  the measured one, in all three units, with no speed claim beyond the cells.
- P1 and P2 hold but P5 fails: the disagreement across units is intrinsic at
  that cell and is reported as such, with the arm and unit that disagree.

A winner is a statement about these cells under this accounting. No claim is
made about the leaderboard, about rho, or about any mechanism not measured.

## Controls

Parity (every arm returns a verified witness for the same target), strict
witness verification on every arm (arity, base membership, rule chain, exact
sum, reusing the merged `verify_witness`), the A/A control, the replicate
panel, per-target input and witness hashes, and the identity and invariance
controls P1 and P2.

## Not measured

Wall time (this is not a benchmark and no `bench.record` is created), memory
beyond allocation counts, the DP comparison at the skipped rungs (the
predecessor's open gap, untouched here), and any cell outside the ladder above.
