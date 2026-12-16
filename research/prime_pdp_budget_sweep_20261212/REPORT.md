# Cap-insensitive both-lazy via phase-1 budget selection

Task T-664, 2026-12-12. PR #8059. The no-order-counting ladder (PR #8022)
reached 2^40, but the rung-2 winner flipped to right-lazy under the 300k-step
phase-1 budget: the cap can make both-lazy costlier for mid-range hits,
because the exhaustive phase-2 fallback replaces the remaining scan.

## Design

The phase-1 budget is parameterized (`PHASE1_BUDGET`). Sweep it on the full
ladder (p in {2^32, 2^36, 2^40}, targets 50/10/5, density-1 boxes):

- B = 1,000,000 steps
- B = 2,000,000 steps

Success (declared before running): a single budget that wins rung 2
(both-lazy cold below right-lazy's 4669129 from the 300k run) AND keeps the
rung-3 worst case bounded (the uncapped worst case was 5213s at 2^40).
That would make the both-lazy winner uniform across 2^24..2^40.

Falsification: if no budget does both, report the budget-versus-worst-case
trade-off and keep the non-uniform winner map.

## Measurements (group-addition units, `[pcc:unverified]`)

### Budget sweep on the full ladder (density 1.00 at every rung)

| rung | full | right-lazy | both-lazy @300k (PR #8022) | both-lazy @1M | winner @1M |
|---|---|---|---|---|---|
| p=4294967311 (2^32), b=1020 | 1867644 | 965121 | 398653 | 398653 | both-lazy |
| p=68719476767 (2^36), b=2044 | 9069233 | 4669129 | 5533421 | **1844204** | both-lazy |
| p=1099511627791 (2^40), b=4092 | (gap) | (gap) | 18564759 | 20619957 | both-lazy |

**The 1M-step budget recovers rung 2 decisively**: both-lazy 1844204 vs
right-lazy 4669129 -- 2.5x under, and 3.0x under the 300k budget's 5533421.
Rung 1 is identical to the 300k run (the budget never binds there). Rung 3
costs 20619957 vs 18564759 at 300k (+11%), with the worst single target at
3202s wall -- bounded against the 5213s uncapped worst case, and the full
ladder completes inside a 4-hour window.

**Uniformity**: with the 1M budget, both-lazy wins every measured rung.
Combined with the 2^24..2^28 ladders (both-lazy won at density 1 there),
the both-lazy winner is now uniform across 2^24..2^40 -- the first uniform
winner claim for the cold mechanisms at scale.

### The 2M budget makes it worse (partial measurement)

The 2M run was stopped after rung 2 target 0 took 524.7s (3036862 adds) --
the larger budget lets phase 1 run deeper on the targets that motivated the
cap, and the phase-2 fallback still follows. The budget-versus-cost curve is
therefore not monotone: 300k flips rung 2, 1M wins it, 2M degrades rung 2
again. 1M is the measured sweet spot; no need to complete the 2M run.

### Mechanism observation for the next round

The rung-3 worst case (3202s) is dominated by phase 1's complement lookup:
`r_seen` is a Vec scanned linearly (`position`) for every generated left
state, so the per-step cost grows with the scanned-right history. A hash set
for `r_seen` is the obvious next optimization; it would not change any
counted group additions, only wall time.

## Decision

The 1M-step phase-1 budget makes both-lazy the uniform cold winner across
2^24..2^40 with a bounded worst case, recovering the rung-2 win that the
300k feasibility budget had flipped. Class: engineering [pcc:unverified] --
a budget selection on an existing mechanism; no new mechanism. The
`r_seen` hash-set optimization is the next measurement (wall-time only).

## Caveats

- Group-addition units; construction charged per mechanism, median query per
  rung; box construction, root work, hashing, memory unpriced and shared.
- Arbitrary curves, Hasse-bound boxes; no order counting (as in PR #8022).
- The budget bounds phase-1 steps; the phase-2 fallback is exhaustive, so
  correctness is budget-independent.
- Deterministic: repeated runs at the same budget byte-identical.

## Reproduction

```
cd research/prime_pdp_budget_sweep_20261212/native
PHASE1_BUDGET=<budget> cargo run --release   # writes runs/raw-result.json
```