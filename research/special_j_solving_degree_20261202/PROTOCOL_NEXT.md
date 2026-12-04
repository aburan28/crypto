# Frozen next protocol (not run here: exceeds the 10 min/run, 45 min total local budget)

> **CLOSED 2026-12-03 — Verdict: `KILL` on $j=0$ asymptotic PKM Kummer base lead (threshold shift closes at $t \ge 4$, $m=5$, and $m=6$; balanced `BAL` topology closes generic `(4,3)` to $D=6$ across all $j$).**
> Executed and resolved across `835` receipts (`273 / 273` SAT curve witnesses checked on $E(\mathbb{F}_p)$, `452 / 452` `msolve` leading-monomial matches) `[pcc:unverified]`. See [`CLOSURE_REPORT_20261203.md`](./CLOSURE_REPORT_20261203.md) and [`../semaev_dreg_optimization_20261203/REPORT.md`](../semaev_dreg_optimization_20261203/REPORT.md) for the complete cell-by-cell closure report, the $m=2$ tangent theorem (`3x_R^2 + a = 0` drops `ffd: 4 -> 3`), and the curve-universal `BAL + RootSlopeQuad + r4_wp_full` / `BAL_S4_3plus3_RootSlope` improvements `[pcc:unverified]`.

Frozen 2026-12-02. Same binary (`tool/`, hash of the Amendment-1 build in FROZEN_A1.sha256),
same master seed 20261202 and streams (curves [1,d], generic search [2,d], tower [3,d,t],
target [4,d,m,t,arm]), same arms (J0, G0a, G0b, J1728, G1a, G1b, CUSP).

## Question
Is the j = 0 drop at (m = 4, t = 3) (D 6 vs 7, dF 6 vs 7) a persistent or growing gap, or a
one-step delay of the generic degree step (a threshold shift that closes again)?

## Cells (one process per (draw, cell); SPECIALJ_DRAW_FROM=d)
| cell | draws | cmax | budget/closure | expected cost (from this study) |
|---|---|---|---|---|
| m=4, t=4 | 0..5 | 7 | 3600 s | F4 minutes/arm; closure c=7 > 120 s/arm |
| m=4, t=5 | 0..3 | 7 | 3600 s | unknown; F4 only if closure censors |
| m=5, t=3 | 0..5 | 7 | 3600 s | unknown |
| m=6, t=2 | 0..5 | 7 | 3600 s | small |
| m=4, t=3 | 4..9 | 6 | 600 s | replicate dF (J0 c=6 ≈ 80 s, generic c=6 < 1 s) |

Host: ≥ 32 GB, 8+ cores; local or isolab-eks per the repo's routing (owner authorization for
EKS needed). Memory cap 24 GB per process.

## Decision rules (fixed now)
Per cell, paired by draw, A/A pair must agree exactly (it did on every cell so far):
- "persistent": D(J0) < D(G0a) = D(G0b) on every draw of every cell at m = 4 with t ≥ 3, and
  dF likewise where measured.
- "growing": the gap D(G) − D(J0) is ≥ 2 in some cell.
- "threshold shift": D(J0) = D(G) at m = 4, t = 4 or 5 (the gap closes).
- Cost: report F4 muladds J0/G per cell; only a ratio < 0.9 on every draw of a cell, together
  with a persistent degree gap, would justify an IC-pipeline (ecbench) test of j = 0 bases.
Verdict mapping: threshold shift ⇒ KILL the lead for PKM Kummer bases; persistent but
cost-neutral ⇒ NARROWED (record as a degree curiosity); growing or cost < 0.9 ⇒ ALIVE, next
the matched-rho IC pipeline test.
