---
title: "Graph-IC round 10: qsplit (QSPLIT + DEGSKIP), frozen result"
date: 2026-12-03
---

All numbers in this report are producer measurements, [pcc:unverified]. No pcc claim is registered, and nothing here is a validated row or a ranking against rho.

## Question

Can the relation-collection stage of the graph-based extension-field index calculus be made cheaper, in counted bitops (bitop/v1), without changing any output byte? The scope is fresh public p1009 targets from the l1c1-cost run-1 family (drand nonce).

## Method

- Frozen protocol: `../../PROTOCOL.md`, freeze commit 3b053b1381.
- 128 targets. Arm A is fqkara; arm B adds `QSPLIT=1 DEGSKIP=1`. One process at a time on a local container.
- **QSPLIT** (measured): in the quartic split, t = r^{p+1} mod Q (Q = q1·q2) is congruent to a constant modulo each quadratic factor. So t² = s·t − n, and the power is taken in F_p[T]/(T² − sT + n). It returns the same polynomial.
- **DEGSKIP** (measured): the Frobenius and DDF stage is skipped when no target degree is feasible.
- Gates: IDENTITY (byte-identical outputs), RANK, PC1 and PC0. Analysis: `../../analyze.py`, ratio of sums, paired cluster bootstrap, seed 20261211.

![Where the two changes act in line enumeration (diagram).](fig3_stages.svg)

## Findings (measured, [pcc:unverified])

- All gates pass on 128/128 targets (`../controls.kv`).
- **R_relations = 0.9400 (95% 0.9397–0.9402): REDUCES.** The preregistered prediction was about 0.940.
- Per-target ratios run from 0.9347 to 0.9431, with median 0.9398.
- R_front is 0.9453. End to end with the L1+C1 descent, the ratio is 0.9616 (0.9605–0.9627).
- The CPU ratio, 0.965, is indicative only: the host was shared with dev work for part of the run.

![Per-target relations ratio, 128 targets; red: pooled ratio of sums with its 95% interval in the legend.](fig1_relations_ratio.svg)

- **End-to-end mean** (post hoc composition with run 1's counted L1+C1 descent, which is not credited with any saving): 1.677e12 → 1.612e12 bitops per target.
- **Distance to rho at w = 0:** 0.01083 → 0.01041 registered, and 0.01713 → 0.01648 under the Karatsuba model. Both sides are lower bounds, so §5a gives no ranking. This is the distance remaining.

![End-to-end mean counted bitops per target, by phase, arm A vs arm B (n = 128).](fig2_e2e_phases.svg)

## Negative and open findings (from the same round's dev records, all [pcc:unverified])

- **Learning-run charge** (`../../../learnbound/dev/`): the charge is an overcharge of about 263× on the RREF it bounds. Counting it exactly would save about 6.7% end to end, but that is accounting, so it is an owner decision and no saving is claimed.
- **Nagao early abort** (`../../../nagao-early-abort/dev/`): negative. A residual's failure is decidable only after about 95% of its work.
- **LACSCALE** (`../../../lacscale/dev/`): R_linear_algebra is about 0.90 in dev. It is the next frozen protocol.

## Uncertainty and gaps

- Raw outputs are in ephemeral local scratch. They are listed by SHA-256 in `../RAW.sha256.part*`. There is no S3 custody (AWS is unavailable to this lane), no `bench.record/v1`, and no validator report.
- Because of the validation gate, no row is added to `benchmarks/README.md` or to the IC leaderboard.

## Sources

- Run files: `../results.tsv`, `../analysis.json`, `../controls.kv`, `../README.md`.
- Descent composition: `../../../e2e-l1c1/compose.per-target.json`.
- Figures: `make_figures.py` regenerates every SVG and PNG from those files.
