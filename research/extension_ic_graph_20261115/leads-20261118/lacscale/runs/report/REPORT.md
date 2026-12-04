---
title: "Graph-IC round 11: LACSCALE, Lanczos in the column-scaled basis"
date: 2026-12-03
---

All numbers are producer measurements, [pcc:unverified]. No pcc claim is registered, and nothing here is a validated row or a ranking against rho.

## Question

Can the counted cost of the rank-check Lanczos be cut without changing any output? The rank check is the linear-algebra phase, which grows as l^0.369, the only phase above 1/3 in bitops. Scope: the 96 ladder targets (p = 383, 661, 1009 and 1511, 24 each), fresh public targets with a drand nonce.

## Method

- **Proposed, then measured:** with the operator M = C Aᵀ D A C, track u = C·w instead of w. The column weights are then applied once (C²) per iteration instead of twice. Every scalar (d, α, β, projection) and the kernel are equal mod l.
- Frozen protocol `../../PROTOCOL.md` (commit 07369c6028). Arm A is the committed rankskip run; arm B adds `LACSCALE=1`.
- Gates: PC0, IDENTITY, STEPS and PHASES. Stratified paired bootstrap, seed 20261212.

![One Lanczos iteration, plain vs column-scaled (diagram).](fig3_iteration.svg)

## Findings (measured, [pcc:unverified])

- All gates pass on 96/96 rows.
- **R_linear_algebra = 0.9005 (95% 0.9004–0.9006): REDUCES.** The prediction was about 0.90.
- R_rank_products 0.8910, R_front 0.9907, R_total 0.9957.

![Per-target and per-size linear-algebra ratio.](fig1_la_ratio.svg)

- The exponent of linear algebra in l goes from 0.3692 to 0.3673 (Δα 0.0019). Width-normalized, arm B is 0.3234, below 1/3.
- The change is a constant factor whose per-attempt setup amortizes with size. It does not change the exponent class.

![Mean linear-algebra bitops vs l, both arms.](fig2_la_scaling.svg)

- **Distance to the rho model at p1511:** 0.00650 registered and 0.01038 Karatsuba. Both are lower bounds, and §5a gives no ranking.

## Negative findings and limits

- Linear algebra is about 6% of the end-to-end p1009 cost, so the end-to-end effect is about −0.6%.
- No new exponent results. With n ≈ p/2 and O(n) work per iteration, linear algebra is n² ∝ l^(1/3) by construction (session log, 2026-12-03 19:00 UTC).
- research-kb was unreachable, so there are no receipts.
- There is no S3 custody, no bench record and no validator report, because AWS is not available.
- Because of the validation gate, no `benchmarks/` or leaderboard row is added.

## Sources

- `../results.tsv` (arm B), `../../../rankskip/runs/results.tsv` (arm A), `../analysis.json`, `../controls.kv`, `../README.md`.
- `make_figures.py` regenerates every SVG and PNG.
