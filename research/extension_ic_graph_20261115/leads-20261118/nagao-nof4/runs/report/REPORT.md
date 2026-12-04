---
title: "nagao-nof4: the pruned F4 replay with a per-replay span check (primary arm C)"
date: 2026-12-04
---

All numbers are producer measurements, [pcc:unverified]. No pcc claim is
registered, and nothing here is a validated row or a ranking against rho. The
frozen protocol is `../../PROTOCOL.md`; the development record is `../../dev/README.md`
and the red-team review `../../dev/REDTEAM.md`.

## Question

In the Nagao descent, the trace replay does work whose result is structurally
discarded: 28 of the 125 trace pair rows reduce to zero in their step's RREF on
the certification residuals, and 61 of the 97 RREF pivot rows (those pivoting on
lcm columns) are back-substituted and then thrown away. Can the counted cost of
the Nagao step be cut by removing this work without changing any output? Scope:
236 targets over six strata — heldout-1009 (116), fresh-1009 (24) and the four
ladder primes p = 383, 661, 1009, 1511 (24 each).

## Method

- **Three arms, one binary per stratum.** A: unpruned baseline (no `F4_*` flag).
  B: row pruning (`F4_PRUNE=3`) guarded by a sound randomized span check with
  k = 6 combinations per pruned step. C (primary): the back-substitution skip
  alone (`F4_BACKSKIP=1`), which needs no certificate.
- **Why C needs no check [pcc:unverified].** In `rref32_deferred`, `back(i)`
  reduces row i only by the forward rows `known[i+1..]` and writes into a new
  vector; a skipped row is returned as its forward row. The skipped rows pivot on
  an lcm column, and the new-polynomial filter discards them, so every kept row
  is the same. This is why C carries no span check and B does.
- **Why B carries a check [pcc:unverified].** Row pruning drops rows that were
  dead on the certification replays. "Exact" would otherwise rest on the
  unproved assumption that three agreeing replays give the generic ranks
  (REDTEAM F1). The span check reduces k combinations of the skipped pair rows
  against the pruned step's reducers and RREF rows; any nonzero remainder redoes
  the step with every trace row. A step check misses with probability at most
  (1/p + 2^-64)^k.
- **Endpoints.** Paired by target; stratified paired bootstrap over the six
  strata, 20,000 resamples, seed 20261204. Primary R_nagao_C = Sum nagao(C) /
  Sum nagao(A). Decision rule (as in lacscale): MATERIAL-REDUCTION if U < 0.8,
  else REDUCES if U < 1.0, else INCREASES if L > 1.0, else INCONCLUSIVE, with L
  and U the 95% bootstrap limits. Source: `../analysis.json`, schema
  `nagao-nof4.analysis/v1`, `"pcc": "unverified"`.

## Findings (measured, [pcc:unverified])

All STOP-gates passed: CUSTODY, REPRO, IDENT (arm A has 27 det keys; B and C
equal A in every key except `counted`), HASH (per-replay basis hashes equal
across A, B, C), SHADOW (SB/SC byte-identical to B/C on the 20-target subset,
including residuals with no F_p root), REDO, CAP, WALL and clean exits. No
`stop.txt`. The verdict therefore stands [pcc:unverified].

![Counted-cost ratio by arm: arm C REDUCES on both endpoints, arm B INCREASES on both. Source: analysis.json. [pcc:unverified]](fig1_arm_ratio.svg)

- **Primary R_nagao_C = 0.94456 (95% 0.94344-0.94656): REDUCES** [pcc:unverified].
  R_descent_window_C = 0.95741 (95% 0.95608-0.95909): REDUCES.
- **Control R_nagao_B = 1.02373 (95% 1.02273-1.02442): INCREASES**
  [pcc:unverified]. R_descent_window_B = 1.01823 (95% 1.01739-1.01891):
  INCREASES.

The key finding [pcc:unverified]: made exact, full dead-row pruning is a net
loss. The sound span check costs about 21% of the Nagao step — more than the row
pruning saves — so arm B lands above the baseline. Only the back-substitution
skip (arm C), which is exact without a certificate, pays off.

![The span-check tradeoff on the Nagao step. Row pruning alone (dev v3) would save, but the sound k=6 check costs about +21% of the Nagao step, leaving arm B a net loss; only arm C pays off. Source: analysis.json, PROTOCOL sec.1/sec.5. [pcc:unverified]](fig3_tradeoff.svg)

![Per-stratum R_nagao_C across the six strata: dots are per-target ratios, diamonds the stratum point with 95% CI. Source: analysis.json, results.tsv. [pcc:unverified]](fig2_per_stratum.svg)

Arm C holds across all six strata, p383 through p1511 [pcc:unverified]:

| stratum (n) | R_nagao_C point | 95% CI |
|---|---|---|
| heldout-1009 (116) | 0.9434 | 0.9433-0.9435 |
| fresh-1009 (24) | 0.9434 | 0.9432-0.9436 |
| ladder-383 (24) | 0.9443 | 0.9440-0.9448 |
| ladder-661 (24) | 0.9458 | 0.9434-0.9506 |
| ladder-1009 (24) | 0.9504 | 0.9433-0.9636 |
| ladder-1511 (24) | 0.9434 | 0.9433-0.9435 |

## Span check

- 525339 counted span checks (`../controls.kv`; `analysis.json` records 480295
  over the counted arm), 0 span redos, 724 rank redos (all reached the recorded
  rank), 10 re-certifications. The union bound over the checks actually run is
  7.0e-12 (`analysis.json`), below the 1e-9 target.
- Flagged, not stopping: 6 of 236 targets certified a live-row set other than the
  dev mask (`97 of 125, ranks [3, 17, 27, 23, 18, 9]`). This does not affect arm
  C, which uses no mask.

## End to end (F8)

The compose-based descent share on the held-out targets is 0.1641, giving
R_e2e_C = 0.9929 — about -0.7% end to end [pcc:unverified]. R_e2e_B = 1.0031.
With the two cited shares the figures are:

| descent share | source | R_e2e_C | R_e2e_B |
|---|---|---|---|
| 0.1641 (compose) | `../e2e-l1c1/compose.per-target.json` | 0.9929 | 1.0031 |
| 0.31 | `../SUMMARY.md` round 10, line 316 | 0.9868 | 1.0057 |
| 0.159 | `../e2e-l1c1/README.md` | 0.9932 | 1.0029 |

The earlier dev -4.7% end-to-end figure does not survive at these shares
[pcc:unverified].

## Distance to rho (distance remaining, sec.5a)

Priced at bits(p) with the registered and Karatsuba models. Both sides are lower
bounds, so each row is the distance remaining, not a ranking (sec.5a). Arm C
reduces the remaining distance slightly at every size [pcc:unverified].

| stratum | A registered | C registered | A Karatsuba | C Karatsuba |
|---|---|---|---|---|
| ladder-1511 | 0.005509 | 0.005450 | 0.008796 | 0.008701 |
| ladder-1009 | 0.011563 | 0.011401 | 0.018300 | 0.018045 |
| heldout-1009 | 0.019488 | 0.019350 | 0.030845 | 0.030627 |

## Wall (F3, indicative)

The wall stage ran HOOKS=0 on a local, non-isolated host, so every wall result
is indicative. The A/A ratio is 1.0077 (95% 0.986-1.027), so the A/A gate is
NOISE and the wall verdicts are NOT-RESOLVED. For the record, R_wall_C point is
0.983 and R_wall_B 1.166 [pcc:unverified].

## Negative findings and limits

- **Arm B is a net loss [pcc:unverified].** The sound span check costs more than
  row pruning saves, so the full pruning does not reduce the Nagao step once made
  exact.
- End to end, arm C is about -0.7% at the compose share; the saving is a constant
  factor and does not change the exponent class [pcc:unverified].
- Block Wiedemann (F5) is unresolved, not negative; it is not measured here.
- The wall effect is not resolved (A/A noise, non-isolated host).
- research-kb could not be queried from this container, so there is no receipt
  (no `source_id`); the repository was searched with `rg` as a substitute
  (PROTOCOL sec.1).
- There is no S3 custody, no bench record and no validator report (AWS not
  available). Because of the validation gate, no `benchmarks/` or leaderboard row
  is added.

## Sources

- `../analysis.json` (all estimates), `../results.tsv` (per-target nagao_A/B/C
  and window_A/B/C), `../controls.kv`, `../seeds.kv`, `../shadow.tsv`,
  `../wall.tsv`, `../../PROTOCOL.md`, `../../dev/README.md`, `../../dev/REDTEAM.md`.
- `make_figures.py` regenerates every SVG and PNG from `../analysis.json` and
  `../results.tsv`.
