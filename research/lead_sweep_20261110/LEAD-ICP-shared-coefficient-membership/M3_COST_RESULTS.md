# Matched native m=3 membership cost result

Standing: `[pcc:unverified]` producer evidence only. This deterministic F17 toy panel is not a solver, wall-clock, growing-size, end-to-end ECDLP, or matched-rho claim.

All 18 exact model-set matches, historical totals, A/A counters, the negative control, and deterministic replay passed. The frozen verdict is **no_advantage_full_band**.

## Complete counted work

| Arm | fadd | fmul | native steps | cost w=0 | cost w=0.1 | cost w=1 |
|---|---:|---:|---:|---:|---:|---:|
| implicit | 584086 | 750452 | 298370 | 750452.0 | 838697.6 | 1632908.0 |
| explicit | 7364 | 49692 | 9410 | 49692.0 | 51369.4 | 66466.0 |

## Frozen ratios

| Weight | explicit / implicit |
|---|---:|
| 0 | 0.066216093767 |
| 0.1 | 0.061249012755 |
| 1 | 0.040704069060 |

Implicit membership costs more at every frozen weight. The representation/cost lead is killed on this complete panel even though every correctness control passes. No threshold or counter was changed after output.

## Evidence

- `m3-cost-manifest.json`: frozen complete input contract.
- `evidence/m3-cost-primary-rows.jsonl`: all 36 target/arm rows with exclusive phase ledgers.
- `evidence/m3-cost-primary-summary.json`: compact arm totals and ratios.
- `evidence/m3-cost-primary-aa.json` and `m3-cost-primary-negative.json`: controls.
- `evidence/m3-cost-replay-comparison.json`: byte-equal rows and semantically equal summaries.
- `M3_COST_PROTOCOL.md`: frozen counters, pricing, controls, and kill rule.
