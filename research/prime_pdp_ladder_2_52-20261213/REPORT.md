# Extend the no-order-counting ladder to 2^52

Task T-671, 2026-12-13. PR #8088. Recursive follow-up of T-670 (PR #8087,
the 2^48 density close). The frontier moves to 2^52.

## Design

Single rung p = next_prime(2^52), m=4, density-1 Hasse-bound box
(b ~ 32768), 10 matched LCG targets (seed 0x20261212), phase-1 budget
200M steps (tuned to the run window).

Named gaps at this rung:

- **Table arms** (full split, right-lazy): estimated left space ~472M
  states; the 30M-state guard (and even a raised guard) exceeds feasible
  memory and time.
- **Phase-2 rebuild**: ~472M states at ~80-96B/entry even lean is ~38-45GB
  -- beyond the 44GB compute cap with the shared machine's load.
- **On-demand**: scan budget exceeded at this box size (dominated at every
  measured rung).

Falsification target (declared before running): density reported honestly
at the measured budget; a rung without a measurement is a named gap with
the exact resource that broke; deviations (density < 1.0) are reported,
not hidden.

## Measurements (group-addition units, `[pcc:unverified]`)

### 2^52 at the 200M-step budget (hard checks pass; deviation reported)

| target | found | adds | wall |
|---|---|---|---|
| 0 | yes | 251380793 | 82.1s |
| 1 | yes | 544418711 | 187.1s |
| 2 | yes | 475403318 | 161.2s |
| 3 | yes | 83473383 | 24.1s |
| 4 | yes | 153241051 | 49.4s |
| 5 | yes | 394314509 | 130.4s |
| 6 | **no** | 599975672 | 205.2s (budget exhausted) |
| 7 | yes | 363945931 | 128.7s |
| 8 | yes | 379127814 | 137.2s |
| 9 | yes | 242330554 | 81.4s |

**Density 0.90**, every found witness re-checked by exact group law; the
deviation is reported per the declared falsification target. The lean
scanned-right history (one HashMap<Pt, u64>, packed indices, ~48B/entry)
kept the 200M-budget history near ~10GB -- the first attempt with the
~136B/entry structure was killed by the system-level OOM under shared load
(cgroup peak 30.5GB < 44GB cap, oom events 0).

### Budget frontier (supplementary, fresh process)

Target 6 in isolation at a 400M-step budget: **found**, 717223835 adds
(~239M steps). So density 1.00 at 2^52 is reachable with a 400M budget;
the 200M measurement is the honest reported point and 400M is the
characterized frontier for the missed target.

### Named gaps at this rung

- Table arms (full split, right-lazy): estimated left space ~472M states;
  beyond feasible memory and time at any guard we measured.
- Phase-2 rebuild: ~472M states at ~80-96B/entry even lean is ~38-45GB,
  beyond the 44GB compute cap under shared load.
- On-demand: scan budget exceeded at this box size (dominated at every
  measured rung).

## Decision

The frontier moves to 2^52 with density 0.90 at the 200M budget and a
characterized 400M frontier for the missed target. Class: engineering
[pcc:unverified] -- a memory-footprint change (lean history) plus frontier
measurement; no new mechanism. The next recursive goal: close the 2^52
density at the full 400M budget (or a leaner phase 2), with the declared
verification being density 1.00 and per-target stability for the phase-1
targets.

## Caveats

- Group-addition units; box construction, root work, hashing, memory
  unpriced and shared.
- Arbitrary curves, Hasse-bound boxes; no order counting (as in PR #8022).
- Deterministic at fixed budget.

## Reproduction

```
cd research/prime_pdp_ladder_2_52-20261213/native
PHASE1_BUDGET=200000000 cargo run --release   # writes runs/raw-result.json
```