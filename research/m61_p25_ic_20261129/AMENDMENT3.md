# Amendment 3: confirmatory root-versus-random test and E40 planted controls

Written 2026-11-29 after the toy yield cells were read and **before** the runs below.

## Observation that motivates it

P1 held in every toy cell (every arm within 3σ of the model; A/A within 1.7σ). The root
base nevertheless sat at or above the mean of the five random bases in 6 of 7 cell
comparisons, with z = −2.04, +2.13, +0.56, +0.35, +2.64, +1.61, +0.72 (K = 17 unprojected
and projected share a base and targets, so the seven are not independent). The largest,
+2.64σ at K = 31 n = 231 (root 0.02955 against random 0.02607 decompositions per target,
ratio 1.13), is below the frozen 3σ threshold and below a Bonferroni threshold for seven
looks. It is recorded as a possible small enrichment, not as a finding.

## Confirmatory test (fresh streams, frozen now)

- Cells: K = 31, unprojected, n = 231 (B = 98) with T = 100,000 targets, and n = 462
  (B = 229) with T = 20,000 targets.
- Arms: root, and 16 random bases with base seeds 201–216 (fresh), equal B.
- Targets: seed 21 (fresh) for every arm, paired.
- Statistic: z = (root mean − mean of the 16 random means) / SE, where SE combines the root
  arm's per-target variance over T with the variance of the 16 random-base means.
- Decision: **enrichment confirmed** if z ≥ 3 in the n = 231 cell **and** z > 0 in the n = 462
  cell; **not confirmed** if z < 2 in the n = 231 cell; otherwise inconclusive. Whatever the
  result, an x-base yield constant cannot change the m = 4 exponent; the test only decides
  whether "root bases have uniform-model yield" is stated without qualification.
- Expected under the observed ratio 1.13 at n = 231: z ≈ 5–6. Expected under the model: z
  within ±2.

## E40 planted positive controls

Before the two E40 yield runs: `p25 planted --k 61 --base root --n 4950 --count 16 --seed 3`
and the same at n = 12810. Every planted set must be returned; otherwise the E40 yield runs
are void until the oracle is fixed. (Without this control a zero-hit E40 run could not be
distinguished from a broken oracle.)
