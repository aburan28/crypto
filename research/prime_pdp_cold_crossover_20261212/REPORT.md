# Cold-mechanism crossover map for prime-field PDP decomposition

Task T-269, 2026-12-12. PR #7899. The cold study (PR #7898) measured four
mechanisms at two points and predicted the lazy-vs-full crossover at hit
density d > ~0.39. This task maps the winner across box size and target
density and tests that prediction on the grid.

## Design

Fixture: p=4093 prime order (n=3967). m=4, boxes b in {8, 12, 16, 20, 25,
30}; 200 matched LCG targets per cell (seed 0x20261212). Per cell: found
rate (density) and each mechanism's cold cost (construction + median query)
in group-addition units. The m=2 boundary case is included. On-demand 2+1+1
is m=4 only.

Falsification target (declared before running): the grid must confirm or
refute the predicted crossover cell by cell; a grid without the prediction
check is a diagnostic.

## Measurements (toy tier, group-addition units, `[pcc:unverified]`)

### m=4 grid

| b | density | full split | right-lazy | on-demand | both-lazy | winner |
|---|---|---|---|---|---|---|
| 8 | 0.025 | **120** | 144 | 480 | 264 | full |
| 12 | 0.075 | **200** | 240 | 960 | 448 | full |
| 16 | 0.175 | **300** | 360 | 1680 | 680 | full |
| 20 | 0.295 | **420** | 504 | 2688 | 960 | full |
| 25 | 0.960 | 1069 | 581 | 665 | **391** | both-lazy |
| 30 | 1.000 | 1689 | 865 | 378 | **303** | both-lazy |

### m=2 boundary (b=20)

Density 0.015: full 14 = right-lazy 14 < both-lazy 28. At m=2 the full and
lazy mechanisms tie (the "table" is the box itself) and the interleaved
both-lazy overhead is not recovered; on-demand is N/A.

### Prediction check

The two-point prediction (right-lazy is below full for d > ~0.39) is confirmed
on **6/6 cells, 0 refuted** [pcc:unverified]: b=20 sits at d=0.295 where full still wins
(420 vs 504), b=25 at d=0.960 where lazy wins (581 vs 1069). The coverage
transition between b=20 and b=25 is sharp (density 0.295 -> 0.960), so the
grid resolves the crossover to the b in (20, 25] interval at this fixture;
the exact density threshold inside it is not resolved by six cells.

### Mechanism observations

- On-demand never wins on this grid: its per-right-pair box scan is
  box-size-sensitive and never drops below both-lazy's ~3-adds-per-step interleave.
- Both-lazy is the high-density winner but is the most expensive miss path
  (fallback rescan); at low density full split wins outright.
- The winner is a function of coverage density, not of the mechanism's
  correctness: all arms agree on the found set and every witness is
  re-checked by exact group law (hard check).

## Decision

The cold-mechanism choice is now a measured map, not a preference: full
split table below the crossover, both-lazy bounded above it, on-demand
dominated throughout at this fixture [pcc:unverified]. Class: engineering [pcc:unverified] —
the map prices the cold choice; no new mechanism is claimed.

## Caveats

- Group-addition units; construction charged per mechanism, median query per
  cell; box construction, root work, hashing, memory unpriced and shared.
- Six box sizes and one curve; the crossover interval (20, 25] is coarse.
- Targets are LCG-generated, not adversarial; density is the fixture's
  coverage, not a tunable input.
- Deterministic: repeated runs byte-identical raw-result.json
  (sha256 c9711da8...).

## Reproduction

```
cd research/prime_pdp_cold_crossover_20261212/native
cargo test --release   # 20/20
cargo run --release    # writes runs/raw-result.json; all hard checks pass
```