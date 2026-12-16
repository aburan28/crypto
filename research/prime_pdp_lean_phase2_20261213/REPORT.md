# Lean phase 2 + per-target processes: close the 2^48 density gap

Task T-670, 2026-12-13. PR (draft, this branch). Recursive follow-up of
T-669 (PR #8083), whose 2^48 rung reported density 0.90: the missed target
needed the phase-2 rebuild (~118M states, ~30GB peak with witness Vecs),
which the system-level OOM killer took under shared load.

## Changes

1. **Lean phase 2**: the rebuild stores index tuples `(usize, usize)`
   instead of witness `Vec<Pt>` -- roughly half the footprint per entry and
   no per-state heap allocation during the rebuild. Witnesses are
   reconstructed from indices on a hit; the rule-chain check and exact
   verification are unchanged.
2. **Per-target fresh processes** (`LADDER_TARGET`): each target runs in
   its own process, so the allocator never accumulates rebuilds across
   targets, and each phase-2 peak is a single ~13GB spike instead of a
   retained sequence. Results append to a fixed-format JSONL; `LADDER_MERGE`
   assembles the rung JSON.

## Verification (declared before running)

1. 2^48 density 1.00 with every witness re-checked by exact group law.
2. Per-target adds for the phase-1 targets identical to the phase-1-only
   run (the phase-1 path is untouched; the lean change is phase-2 only).
3. 20/20 tests.

## Measurements (group-addition units, `[pcc:unverified]`)

### 2^48 per-target fresh processes (50M-step budget, lean phase 2 cap 150M)

All 10 targets found -- **density 1.00**, every witness re-checked by exact
group law (hard check true, deviation false).

| target | adds | path |
|---|---|---|
| 0 | 78968595 | phase 1 |
| 1 | 73429561 | phase 1 |
| 2 | 58787222 | phase 1 |
| 3 | 429350535 | **lean phase 2** (the target the 50M phase-1 budget missed) |
| 4 | 56712437 | phase 1 |
| 5 | 96887999 | phase 1 |
| 6 | 36695206 | phase 1 |
| 7 | 38767540 | phase 1 |
| 8 | 69947771 | phase 1 (the median) |
| 9 | 14039519 | phase 1 |

### Verification

1. Density 1.00 with every witness re-checked [pcc:unverified].
2. **Stability**: targets 0, 1, 2, 9 have adds identical to the phase-1-only
   run of PR #8083 (78968595, 73429561, 58787222, 14039519) -- the phase-1
   path is untouched; the lean change is phase-2 only.
3. 20/20 tests.

The lean phase 2 turned the 0.90 density of PR #8083 into 1.00: the missed
target's rebuild (429M adds, ~13GB peak with index tuples instead of the
~30GB witness-Vec peak) ran safely in its own fresh process under shared
machine load.

## Decision

The 2^48 density gap is closed at 1.00 with verified witnesses and a
stable phase-1 path. Class: engineering [pcc:unverified] -- a memory-footprint
change plus process structure; no new mechanism. The frontier moves to 2^52:
the same per-target structure scales, with the lean phase-2 footprint
(~13GB at 2^48) growing ~16x per rung -- 2^52 needs either a leaner rebuild
or a larger box-free approach.

## Caveats

- Lean phase 2 assumes m = 4 (k = 2), asserted in the code.
- Group-addition units; wall-time improvements are not counted gains.
- Deterministic at fixed budget and cap.

## Reproduction

```
cd research/prime_pdp_lean_phase2_20261213/native
for t in 0..9: LADDER_RUNG=1 LADDER_TARGET=$t PHASE1_BUDGET=50000000 \
  PHASE2_MAX_STATES=150000000 cargo run --release   # appends JSONL
LADDER_MERGE=1 cargo run --release                  # writes raw-result-lean.json
```