# Scale the PDP cold mechanisms to larger prime fields

Task T-285, 2026-12-12. PR #7910. The crossover map (PR #7899) measured the
four cold mechanisms on p=4093; this extends it to a ladder of larger prime
fields with coverage-regime boxes.

## Design

Prime ladder p in {65537, 262147, 1048583, 4194319} (2^16..2^22, bounded by
the exact O(p) point enumeration the lane uses). Per rung: a prime-order
curve, a box B = multiplier x n^{1/4}, 50 matched LCG targets (seed
0x20261212). Measured per rung: DP and split construction (states and group
additions), per-mechanism cold cost, target density, winning mechanism.
Cells: the four coverage-regime rungs (multiplier 2) plus a high-density
rung at p=1048583 (multiplier 4) to test the crossover at scale.

Falsification target (declared before running): in the density-1 regime the
no-construction arm must win; the split table must stay below the DP state
space on every measured rung; a rung without a measurement is a gap. The
original assumption "coverage-regime boxes give density ~1" was itself a
prediction — it was tested, and it failed (see below).

## Measurements (group-addition units, `[pcc:unverified]`)

| rung | n | B | density | DP states / constr | split states / constr | below-DP | cold: full / lazy / on-demand / both-lazy | winner |
|---|---|---|---|---|---|---|---|---|
| p=65537 | 65719 | 32 | 0.46 | 22340 / 111876 | 728 / 1456 | yes | 1820 / 2184 / 21840 / 4264 | full |
| p=262147 | 262657 | 44 | 0.32 | 115220 / 641344 | 1836 / 3696 | yes | 4614 / 5544 / 85008 / 10920 | full |
| p=1048583 | 1047667 | 62 | 0.50 | 519170 / 2887424 | 3968 / 7936 | yes | 9920 / 11904 / 261888 / 23560 | full |
| p=4194319 | 4195879 | 90 | 0.34 | 1387558 / 6975188 | 6236 / 12480 | yes | 15598 / 18720 / 511680 / 37128 | full |
| p=1048583 (B-mult 4) | 1047667 | 124 | 1.00 | 1047520 / 33001488 | 14592 / 29280 | yes | 29377 / 15191 / 34044 / 5218 | both-lazy |

### Findings

1. **Below-DP holds on every rung.** Split states 728..14592 vs DP
   saturated 22340..1387558 (31x..222x fewer); split construction 1456..
   29280 vs DP 111876..33001488 (77x..1127x fewer). The original
   "below the DP state space" property of the split table scales from
   p=4093 to p=2^22.
2. **The density assumption failed.** Coverage-regime boxes at B = 2 n^{1/4}
   give density 0.32..0.50, not ~1: the 4-sum coverage of the box does not
   reach the group at that box size on these curves. Recorded as a
   falsified sub-prediction, not dropped.
3. **The crossover transfers to scale, with a moved threshold.** At density
   1.00 (B-mult 4) both-lazy wins (5218 vs full 29377), matching the
   p=4093 high-density cells. But at densities 0.46..0.50 the full table
   still wins, although 0.46..0.50 is above the map's 0.39 threshold: the
   threshold is box-size-specific, not universal. Between B=62 (full wins at
   d=0.50) and B=124 (both-lazy wins at d=1.00) the winner flips; the exact
   boundary is not resolved by one extra cell.
4. On-demand never wins at any rung (box-scan cost scales with B).
5. Construction scaling: split ~B^2 vs DP ~n·B, so the split construction
   advantage widens with the field size.

## Decision

The split table's below-DP property and the cold-mechanism winner map both
extend to larger prime fields at the measured rungs; the density threshold
of the map is box-size-specific and must not be quoted as universal. Class:
engineering [pcc:unverified] — scaling measurements of existing mechanisms,
no new mechanism claimed.

## Caveats

- Group-addition units; construction charged per mechanism, median query per
  rung; 50 targets per rung (not 200 as in the map study); box construction,
  root work, hashing, memory unpriced and shared.
- One curve per rung (the first prime-order curve the scan finds); one extra
  high-density cell; the winner boundary between the rungs is unresolved.
- The ladder is bounded by the exact O(p) enumeration; beyond ~2^22 the
  DP construction and point enumeration stop being toy-feasible.
- Deterministic: repeated runs byte-identical raw-result.json
  (sha256 617ff0c5...).

## Reproduction

```
cd research/prime_pdp_cold_scaling_20261212/native
cargo test --release   # 20/20
cargo run --release    # writes runs/raw-result.json; all hard checks pass
```