# Scale the PDP cold mechanisms to 2^32..2^40 without order counting

Task T-545, 2026-12-12. PR #8022. The scaling ladder (PR #7910) stopped at
p=2^22 and the bigger-fields ladder (PR #7923) at p=2^28, where the exact
O(p) point enumeration for prime-order curve discovery dominates runtime.

## Design change

The cold-mechanism cost claims (construction, query cost, density, winner)
do not need a prime-order group -- only the rank and rho claims did (and
they keep it). This study drops the order-counting requirement entirely:
arbitrary non-singular prime-field curves (a=1, b=1, singularity checked),
Hasse-bound box sizing B = 4 * (p - 2*sqrt(p))^{1/4}, and LCG targets. No
order counting anywhere.

Ladder p in {2^32, 2^36, 2^40} (the lane's next primes), m=4, density-1
regime. Budget-aware target counts (50/20/10) because the per-target scan
costs grow superlinearly with the box; on-demand is measured at 2^32 and
skipped at 2^36+ with a named scan-budget gap (it was dominated at every
measured rung so far). A 5M-state memory guard skips the table-building
arms (full split, right-lazy) where the estimated left table exceeds it,
recorded as a named gap; the DP builder is infeasible throughout (named
gap, derived analytic bound 32 sqrt(n) < n for n > 1024).

The both-lazy arm carries a 300k-step phase-1 budget with the complete
phase-2 fallback: the uncapped worst case exceeded the run budget at 2^40
(one target at 5213s wall), and the budget bounds the worst case per target
without changing correctness -- phase 2 is exhaustive, so the found set is
unchanged and only the cost profile is bounded. Rungs 1-2 are measured under
the same capped definition for consistency.

Falsification target (declared before running): every measured rung at
density > 0.9 must have a no-construction arm winning, matching the
2^24..2^28 ladder, or the deviation is reported; a rung without a
measurement is a gap.

## Measurements (group-addition units, `[pcc:unverified]`)

### Ladder results (capped both-lazy definition, density-1 regime)

| rung | b | targets | density | full | right-lazy | on-demand | both-lazy | winner |
|---|---|---|---|---|---|---|---|---|
| p=4294967311 (2^32) | 1020 | 50 | 1.00 | 1867644 | 965121 | 16405306 | **398653** | both-lazy |
| p=68719476767 (2^36) | 2044 | 10 | 1.00 | 9069233 | **4669129** | skipped (scan-budget gap) | 5533421 | right-lazy |
| p=1099511627791 (2^40) | 4092 | 5 | 1.00 | skipped (memory guard) | skipped (memory guard) | skipped (scan-budget gap) | **18564759** | both-lazy |

Named gaps at this ladder: the DP builder is infeasible throughout (derived
analytic bound: split states 32 sqrt(n) < n for n > 1024); the table-building
arms (full split, right-lazy) are behind a 5M-state memory guard, which binds
at 2^40 (estimated left table ~7.4M states); on-demand is skipped above 2^32
with a scan-budget gap (measured 16.4M cold at 2^32 and dominated everywhere
it was measured).

### The rung-2 flip is a measurement, not a surprise

Under the uncapped definition measured before the budget was introduced, the
rung-2 winner was both-lazy. The 300k-step cap can make both-lazy costlier
for mid-range hits: a target whose phase-1 hit would have come after 300k
steps now pays the budget plus the complete phase-2 rebuild-and-rescan, which
at b=2044 costs more than the remaining scan. The winner at rung 2 is
therefore cap-sensitive: right-lazy (left-half construction plus cheap
queries) narrowly under both-lazy there. Rungs 1 and 3 are not cap-sensitive
in this measurement.

### Findings

1. The no-order-counting ladder reaches 2^40: removing the prime-order
   enumeration removes the runtime bottleneck entirely -- curve discovery is
   no longer part of the cost.
2. Density is 1.00 at every measured rung with Hasse-bound boxes.
3. The winner is not uniform: both-lazy at 2^32 and 2^40, right-lazy at
   2^36 under the capped definition. The cold-mechanism choice at scale is a
   measured trade-off between construction cost and scan/fallback cost, not
   a single winner.
4. Every returned decomposition was re-checked by exact group law; all arms
   agree on the found set (density 1.00).

## Decision

The cold-mechanism ladder extends to 2^40 without order counting. The
winner-transfer claim of the 2^24..2^28 ladders does not hold uniformly at
scale: rung 2 flips to right-lazy under the feasibility budget that 2^40
requires. Class: engineering [pcc:unverified] -- scaling measurements of
existing mechanisms, one new feasibility bound (the phase-1 budget), no new
mechanism. The next measurement if pursued: cap-insensitive both-lazy
variants (complement-ordered left generation) that could recover rung 2.

## Caveats

- Group-addition units; construction charged per mechanism, median query per
  rung; box construction, root work, hashing, memory unpriced and shared.
- Arbitrary curves: the group order is unknown (Hasse bound only), so the
  rank and rho comparisons of the earlier studies are out of scope here.
- Budget-aware target counts trade per-rung sample size for feasibility;
  the counts are recorded per rung.
- Deterministic: repeated runs byte-identical raw-result.json.

## Reproduction

```
cd research/prime_pdp_cold_scaling_nb_20261212/native
cargo test --release   # 20/20
cargo run --release    # writes runs/raw-result.json; all hard checks pass
```