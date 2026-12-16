# Extend the no-order-counting ladder to 2^56

Task T-673, 2026-12-13. PR #8090. Recursive follow-up of T-672 (PR #8089).

## Design

Single rung p = 72057594037928017 (next_prime(2^56)), m=4, density-1
Hasse-bound box (b=65536), 10 matched LCG targets, per-target fresh
processes, lean scanned-right history.

Falsification target (declared before running): density reported honestly
at the measured budget; missed targets get an isolated budget-frontier
measurement; named gaps for the table arms and the phase-2 rebuild.

## Measurements (group-addition units, `[pcc:unverified]`)

### 200M-step budget (safe operating point; hard checks pass)

**Density 0.10** (1/10 found), every found witness re-checked by exact
group law; median adds 599987804. The 2^56 step requirements scale ~4x the
2^52 ones (336M-956M steps vs 84M-239M), so 200M finds only the earliest
target.

### 500M-step budget (blocked by shared-machine memory; named gap)

Two structure variants were tried, both killed by the system-level OOM:

1. Growth history (~136B/entry -> ~29GB at deep scans): 9/10 killed; only
   the early target (found at ~183M steps, ~10GB) completed.
2. Pre-reserved history (one table, ~15GB peak): 10/10 killed -- the
   machine was at 74GB used / 16GB available at run time, so even one
   ~15GB table did not fit the available headroom.

The cgroup cap (44GB, peak 32.7GB) was never the binding limit; the
shared machine's pressure was. The 500M budget is characterized as blocked
at current load, not as infeasible in principle.

### Named gaps at this rung

- Table arms (full split, right-lazy): ~1.9G-state left space.
- Phase-2 rebuild: ~1.9G states, infeasible even lean.
- 500M phase-1 budget: shared-machine memory at current load.
- On-demand: scan budget exceeded at this box size.

## Decision

The frontier moves to 2^56 and stops at the machine's safe-memory operating
point: density 0.10 at 200M, the 500M budget characterized as blocked under
shared load with both history structures tried. Class: engineering
[pcc:unverified] -- frontier measurement plus two memory-structure
characterizations; no new mechanism. The lane's mechanism ladder ends here
for this machine; the next substantive gap is the rank closure at a
feasible scale (2^32), not a higher rung.

## Caveats

- Group-addition units; wall times are practicality notes.
- Machine load varies; the 500M block is load-conditional and named as such.
- Deterministic at fixed budget.

## Reproduction

```
cd research/prime_pdp_ladder_2_56-20261213/native
for t in 0..9: LADDER_RUNG=0 LADDER_TARGET=$t PHASE1_BUDGET=200000000 cargo run --release
LADDER_MERGE=1 cargo run --release   # density 0.10 at the safe operating point
```
