## ic end-to-end benchmark

Result: **PASS** — 3 of 3 rung(s) passed.

Rows are rungs; every figure is the whole method (select + collect + logs + pair table + descent) against the signed-Frobenius ρ on the same targets in the same process. Counters are pinned exactly; the wall ratio is a same-host paired ratio gated with a tolerance, never an absolute. Passing is engineering at most (AGENTS.md §3), never an advance.

| rung | n | log₂ r | targets | IC verified | ρ verified | counters | ρ/IC whole-process (frozen → now, floor) | ρ/IC charged (advisory) | e2e crossover | result |
|:--|--:|--:|--:|--:|--:|:--|:--|--:|:--|:--|
| `docs/ic/params/k0n31.json` | 31 | 20.5 | 32 | 32/32 | 32/32 | identical | 0.08 → 0.71 (≥ 0.04) | 8.05 | no | pass |
| `docs/ic/params/k0n41-subgroup-wide.json` | 41 | 39.0 | 32 | 32/32 | 32/32 | identical | 12.03 → 21.81 (≥ 6.02) | 135.29 | yes | pass |
| `docs/ic/params/k0n53-subgroup-wide.json` | 53 | 44.3 | 32 | 32/32 | 32/32 | identical | 29.88 → 27.81 (≥ 14.94) | 184.13 | yes | pass |

ρ baseline sanity (group additions per target per √r, measured / expected √(π/4n)): `docs/ic/params/k0n31.json` 0.142 / 0.159; `docs/ic/params/k0n41-subgroup-wide.json` 0.171 / 0.138; `docs/ic/params/k0n53-subgroup-wide.json` 0.218 / 0.122.

IC `S` is null on every row: the pinned IC counters are in mixed units with no measured conversion recorded (AGENTS.md §8).
