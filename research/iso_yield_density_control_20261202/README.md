# ISO-YIELD: density-matched random-base control for the isogeny seed screen

Lead #6 of `workspace:docs/ic-thesaurus/structure-generic.md` ("Open leads" table row 6). Date 2026-12-02.
Every number here is `[pcc:unverified]` (no pcc claim ids; producer evidence only). Protocol: [PROTOCOL.md](PROTOCOL.md),
written and frozen before any control draw. Script: `density_control.py`; output: `results.txt`, `c_dispersion.txt`;
raw per-tower, per-arm and per-draw data: `raw.json`; hashes: `SHA256SUMS`.

## Question
Screened PKM isogeny-tower seeds give 2.86x the blind relation rate of bottom seeds, and the rate tracks c, the number of
the 2^t tower abscissae on the curve (Spearman +0.959). Is that purely base size, so that a random abscissa set with the same
c gives the same yield (H0, the hypothesis to falsify)? Or does the tower add structure beyond size?

## Method
- Toy: k = 20 Curve25519 miniature, p = 1048573, A = 926, #E = 8 * 131203, m = 2, blind arm. Same dumps and arms as the prior
  studies: t = 5 seeds 21..60 (`curve25519_isogeny_seed_screen_20261115`), t = 4 and t = 3 seeds 201..240
  (`curve25519_isogeny_lower_t_20261115`). That is 120 towers and 40 engine arms. No new engine runs.
- Instrument: at m = 2 a blind target R in <G> is a hit iff R = P + Q for physical base points P, Q. The quantity that sets
  the rate is the exact subgroup coverage (`covered_points` in the engine JSON). F4 cost per target is fixed by (t, G) to
  within 0.05 % across seeds (PR #4213 H8), so rate per mul-add is coverage / muladds_per_target. A Python Montgomery
  implementation, independent of the engine, computes coverage for any abscissa set.
- Control arm: 2^t abscissae with exactly c on-curve, drawn uniformly at random. K = 400 draws per (t, c) cell, seed
  `2026120201`. A/A panel: seed `2026120202`. Positive control: on-curve abscissae planted so that [r]P lies in E[2]
  (all of them, or half), seed `2026120203`. Streams are keyed by `seed:t:c:kind:frac`.
- No degree measurement is made (yield only), so the MutantXL-closure rule does not arise.

## Results

| check | outcome |
|---|---|
| C1 calculator = engine | 40 / 40 arms: `covered_points` and `base_points` match exactly |
| C0 hits follow exact coverage | 529 hits vs 489.9 expected, ratio 1.080 [0.990, 1.176]. PASS. (The t = 4 G = 2 and G = 3 arms share their targets, so 16 of the 40 arms are duplicates; the check is slightly optimistic in its n.) |
| **H1 tower vs density-matched random, per seed** | Stouffer Z = -1.04 (t=5), -0.01 (t=4), -0.31 (t=3); pooled n = 120, **Z = -0.79**. Mean tower/random coverage is 0.976, 0.991 and 0.978. 0/40, 1/40 and 2/40 towers fall outside the central 95 % of their matched panel (about 2 per 40 expected by chance). **H0 survives.** |
| A/A | Z = -0.99, +0.04, -0.59. PASS |
| Positive control, fully planted | Z = +113, +57, +36; coverage 3.98 to 4.02x random. DETECTED |
| Positive control, half planted | Z = +28, +14, +12; coverage 1.80 to 1.92x random. DETECTED |
| **H2 screen reproduction** | In all 6 independent group cells (8 rows, because t=4 G=2/G=3 repeat), the observed engine hits sit inside the Poisson 95 % interval of the density-matched expectation. t=5: top 146 vs 132.5 expected, bottom 51 vs 51.1. Top/bottom ratio: observed 2.86, density-matched prediction 2.59, the towers' own exact coverage 2.45. t=4: observed 6.17, predicted 6.39. t=3: observed 6.40, predicted 9.64 (from only 10 bottom hits). |
| Charged rate, t=5 G=3 (expected hits per 1e9 mul-adds, screening charged at w = 0 / 0.1 / 1) | top: tower 4.488, matched random 4.678; bottom: tower 1.830, matched random 1.804. The screen's tower ops (107,041 in total) change the rate by less than 1e-5 at every w. |
| Tower c distribution (descriptive) | Var(c) over the 40 towers vs Binomial(2^t, 0.5005): ratio 1.02 (t=5), 0.97 (t=4), 0.83 (t=3); chi2 39.7, 38.0, 32.2 on 39 df. The towers' on-curve counts look like those of random abscissa sets. |

## Verdict: KILLED (tower-specific component); the screen is base size only

At matched on-curve count, random abscissa sets reproduce the tower's coverage for each seed (pooled Z = -0.79). They also
reproduce the screen's group-level hits in 6 of 6 cells. The detector does see a planted 1.8x structural bias at Z > 11,
so the test had power. The 2.86x screen effect is therefore entirely the pairs law. Screening picks towers from the upper
tail of a Binomial(2^t, 1/2) on-curve count, and the base points grow as 2c, so coverage grows roughly as c^2. Nothing
tower-specific adds yield. Seed screening stays a legitimate bookkeeping lever: it is free at unit weight, and the F4
cost per target does not depend on c. But it is a constant factor bounded by the binomial tail: about 1.77x over an
unscreened seed at t = 5 with 40 candidates. It is not a structure lead, and it does not move the exponent or the distance
to rho.

## Limits
- One toy (k = 20) and one target set. Coverage is exact, but hits come from the existing engine runs.
- The random control cannot run on the PKM tower oracle, because it has no tower parametrisation. Its F4 cost per target
  is assumed equal to the tower's. That favours the control. A random base would actually need a higher-degree constraint,
  so the tower's real advantage is its cheap oracle, not its yield. That is a cost question this study does not measure.
- Lifts arm not analysed (calculator projected coverage is in `raw.json` per tower; not checked against the engine).
- No matched rho arm, so the distance to rho is unchanged. No figure or PDF: matplotlib is not installed here.
- research-kb MCP was not available in this subagent, so no `search_knowledge` receipt.

## Next action
Close ISO-YIELD's "tower structure" reading in `leads.log`. Record seed screening as a constant-factor seed-selection
rule (pairs law, binomial tail). If the lab wants more yield at fixed oracle cost, the discriminating question is
oracle cost, not seeds: would a non-tower base with c = 2^t on-curve abscissae, behind an equally cheap algebraic
constraint, beat the screened tower? That needs a new oracle, so it should be preregistered, not run here.

## Sources checked
- `research/curve25519_isogeny_seeds_20261114/` (README, PROTOCOL, run_seed.sh), `research/curve25519_isogeny_seed_cause_20261115/`
  (README, summary.txt, exploratory.py), `research/curve25519_isogeny_seed_screen_20261115/` (README, PROTOCOL, select_groups.py,
  groups.json, summary.txt, screen/candidates.jsonl, runs/), `research/curve25519_isogeny_seed_screen_lifts_20261115/README.md`,
  `research/curve25519_isogeny_lower_t_20261115/` (README, groups.txt, screen/, runs/).
- `leads.log` ISO-YIELD entry (line 332): next step "density-matched random controls" listed as not done.
- `grep -rli "density-matched"` over research/, docs/, leads.log: there are hits in unrelated studies (H2_hermitian, nist_cover, trace_incidence)
  and protocol mentions in isogeny_scaling and wave7 L5. No executed density-matched control for the isogeny seed screen was found.
- `src/bin/curve25519_family.rs` (f4cost `covered_points` definition, `isogeny@SEED` base) and
  `src/cryptanalysis/ic_framework/prime_tower.rs` (`build_isogeny_base`) to confirm that the instrument definition matches.
- research-kb `search_knowledge`: not available in this session (no MCP tool exposed).
Replay 2026-12-02: second full run of density_control.py produced byte-identical results.txt and raw.json.
