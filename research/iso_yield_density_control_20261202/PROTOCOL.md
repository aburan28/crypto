# Protocol: is the ISO-YIELD seed-screen effect purely base size? (frozen 2026-12-02, before any control draw)

Lead #6 of `workspace:docs/ic-thesaurus/structure-generic.md`. All numbers `[pcc:unverified]`.

## Question
Screened PKM isogeny-tower seeds give 2.86x the blind F4 relation rate of bottom seeds (k = 20 Curve25519 miniature,
p = 1048573, A = 926, #E = 8 * 131203, t = 5, G = 3, m = 2), and rate tracks the on-curve count c of the |V| = 2^t tower
abscissae (Spearman +0.959). Hypothesis to falsify (H0, "pairs law / density only"): a random abscissa set of the same size
with the same on-curve count c reproduces the tower's relation yield, so the effect is base size and nothing tower-specific.

## Instrument (why no new F4 runs)
At m = 2 a blind target R in <G> is a hit iff R = P + Q with P, Q physical base points (both signs of every on-curve V
abscissa). The engine reports this exact count as `covered_points` and its F4 solve is complete (hits ~ Binomial(targets,
covered_points / (r - 1)); checked below as instrument control C0). F4 mul-adds per target are fixed by (t, G) to within
0.05 % across seeds (PR #4213, H8). So relation rate per mul-add = covered_points / (r - 1) / muladds_per_target, and the
density-matched control can be computed exactly without the engine. A random abscissa set has no tower parametrisation,
so the PKM tower oracle cannot run it; its F4 cost per target is *assumed equal* to the tower's (favourable to the control;
stated as a limit). Screening cost is charged from the dumps' tower ops (search + count + build).

The coverage calculator (`density_control.py`) is independent Python Montgomery arithmetic; it must reproduce the engine's
`covered_points` on every one of the 40 engine arms available (16 t = 5 screen arms, 24 lower-t arms) exactly (C1).

## Data (reused, not rerun)
- Tower abscissae: `curve25519_isogeny_seed_screen_20261115/screen/candidates.jsonl` (t = 5, seeds 21..60),
  `curve25519_isogeny_lower_t_20261115/screen/candidates_t4.jsonl`, `candidates_t3.jsonl` (seeds 201..240).
- Engine arms: `.../seed_screen_20261115/runs/s*_L0.json`, `.../lower_t_20261115/runs/*.json`.

## Frozen seeds (Python `random.Random`, stable logical streams)
- `SEED_MAIN = 2026120201`: density-matched random panel, K = 400 draws per (t, c) cell actually used by a tower.
- `SEED_AA   = 2026120202`: independent second panel, same K and cells (A/A control).
- `SEED_POS  = 2026120203`: positive-control panels (planted torsion bias), K = 400 per cell.
Each (stream, t, c) cell uses `Random(f"{seed}:{t}:{c}")` so cells are independent of evaluation order.

## Random-base construction (control arm)
Uniform 2^t distinct Montgomery abscissae from F_p conditioned on exactly c of them having x^3 + A x^2 + x a square
(nonzero or zero): c drawn uniformly without replacement from the on-curve abscissae, 2^t - c from the off-curve ones
(off-curve abscissae contribute no base points, so only the on-curve draw matters).

## Positive control (detector sensitivity)
Planted bias at the same c: on-curve abscissae drawn only from points whose 8-torsion component [r]P lies in E[2]
(classes {0}, {4}). Then P + Q in <G> needs matching classes for every pair, so coverage should be roughly 4x the random
value. Mild planted bias: half of the c abscissae from that class, half uniform. The detector must flag both (|z| > 3).

## Hypotheses and decision rules (fixed now)
- C0 (instrument): pooled over the 40 engine arms, observed hits / sum(covered_points/(r-1) * targets_done) has an exact
  Poisson 95 % interval containing 1.
- C1 (calculator): calculator `covered_points` equals the engine's on all 40 arms.
- H1 (seed-level density null): for every tower seed in the three dumps (120 towers), z = (cov_tower - mean_rand(t,c)) /
  sd_rand(t,c). Under H0 the mean z is 0: Stouffer statistic Z = sum z / sqrt(n) per t and pooled. H0 survives if |Z| < 2.58
  (alpha 0.01, two-sided) pooled and at each t; it is rejected (tower structure matters) otherwise. Also report the
  fraction of towers outside the central 95 % of their matched random panel (expect ~5 %).
- H2 (screen reproduction): for the top-8 / bottom-8 (t = 5) and top-4 / bottom-4 (t = 4, t = 3) groups of the prior
  studies, the ratio of density-matched expected coverage (sum of mean_rand over the group) reproduces the observed engine
  hit ratio: the observed hits of each group lie inside the exact Poisson 95 % interval of targets * sum mean_rand/(r-1).
  If all six groups pass, the screen effect is reproduced by density alone.
- A/A: the SEED_AA panel's draw means, scored against the SEED_MAIN panel as if they were towers, give |Z| < 2.58.
- Positive control: planted panels scored the same way give |Z| > 3 at every t (detector can see a structural effect).

Charged rate (descriptive): expected hits per 1e9 charged operations = coverage/(r-1) / (muladds_per_target +
w * screen_ops / targets) at w = 0, 0.1, 1 group operations per mul-add, screen_ops = all 40 candidates' tower ops divided by
the 8 (or 4) selected seeds, targets = 20000 per seed. Control: random base with no tower; its screening cost is c Legendre
symbols per candidate set, charged as 2^t ops per draw at the same w (generous upper bound).

## Out of scope
New F4 engine runs, the lifts arm (descriptive only if time), a matched rho arm, other k/p, degree measurements (none are
made: this study measures yield only; no XL or closure). No EKS/cloud; compute is local Python, minutes.
