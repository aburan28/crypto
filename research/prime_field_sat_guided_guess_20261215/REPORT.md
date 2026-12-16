# SAT-guided guess for the prime-field decomposition systems

Date 2026-12-15. Branch `opencode/sat-guided-guess-20261215`, PR #8437,
Conductor T-873. Protocol `PROTOCOL.md` and `seed-manifest.json` were pushed
(`ae99eb9cae`) before any measurement. Every number is from this run and is
the author's own `[pcc:unverified]`.

## Result in one paragraph

On the 38 frozen systems of #8312, a guess lowers the engine's counted cost a
lot, but **which unknown is guessed makes no difference, so the SAT-guided
choice equals a random one**: the cost of guessing is identical for every
unknown of a system (all three unknowns of the `S₄` systems, both of the `S₃`
systems), on every system `[pcc:unverified]`. SAT-guided versus random is 0
wins, 0 losses, 38 ties. Guessing one unknown over its factor base and
summing the engine's `field_ops` over those values costs 14.6x (toy `p = 17`),
18.4–22.4x (family A), 30.8–34.2x (`p = 1021`), 76–81x (`p = 4093`),
254–259x (`p = 16381`) and 1121–1124x (`p = 65521`) less than the no-guess run,
and returns the same solutions in every arm `[pcc:unverified]`.

## Why there is no choice to learn here

`S₄(x₁, x₂, x₃; x_R)` is symmetric in its three unknowns and the three
membership polynomials are the same polynomial, so the systems of family B are
invariant under permuting the unknowns; family A and T have the same symmetry
in two unknowns. The cost of guessing `x_i` is therefore the same for every
`i`, by construction, and no rule that picks one unknown can beat a random
pick on these fixtures. The SAT probe does rank the unknowns (its hit counts
differ, and its pick varies across systems), but the ranking carries no cost
information on these systems. This is a property of the fixtures, not of the
rule; the companion study's candidates include a linear form (the laboratory's
hand-made rule), which is not symmetric and was not tried here.

## Reading of the probe

- Kissat 4.0.3-2 ended by the 60 s time limit on every system except the two
  toy controls (which it solved); no system reached 20 000 conflicts.
- On `p = 1021` and family A it reached 400–10 000 conflicts and the added
  clauses number 10⁵–10⁶. On `p ≥ 16381` it reported 0 conflicts at the
  limit, so the hit counts there come from preprocessing additions only (the
  limitation named in the protocol) and are nearly equal.
- The probe costs about 60 s per system, far more wall time than the engine
  needs on every system but `p = 65521` (no guess 240–250 s here; the engine
  finished all four within the 1800 s budget, where #8312's loaded run did
  not).

## Table

Cost is `field_ops` of `f4_fp::solve`, summed over the factor-base values of
the guessed unknown. "SAT pick" is `x(i+1)` with the hit counts per unknown.
Random is the exact mean over the unknowns; oracle is the cheapest unknown.
Correctness compares each arm's solution set with the exhaustive enumeration
of #8312. Raw records: `raw/*.json` (hashes in `raw_sha256.txt`).

| system | ref. solutions | no guess: field ops | SAT pick | SAT-guided: field ops | random: field ops | oracle: field ops | correctness (no guess / SAT-guided / random) | probe: conflicts, ended by |
|---|---:|---:|---|---:|---:|---:|---|---|
| toy_p17_sat | 3 | 1229 | x2 ([547,574] hits) | 84 | 84 | 84 | same / same / same | 170, solved |
| toy_p17_unsat | 0 | 6 | x1 ([5,5] hits) | 6 | 6 | 6 | same / same / same | 1, solved |
| s3_fb6_b16_k01 | 0 | 4159 | x1 ([8710,4550] hits) | 186 | 186 | 186 | same / same / same | 10070, time |
| s3_fb6_b16_k02 | 1 | 4160 | x2 ([2237,5918] hits) | 204 | 204 | 204 | same / same / same | 6453, time |
| s3_fb6_b16_k03 | 0 | 4159 | x2 ([1482,5856] hits) | 204 | 204 | 204 | same / same / same | 5172, time |
| s3_fb6_b16_k04 | 0 | 4159 | x2 ([2152,5478] hits) | 204 | 204 | 204 | same / same / same | 6463, time |
| s3_fb6_b20_k01 | 0 | 3748 | x1 ([4983,4286] hits) | 186 | 186 | 186 | same / same / same | 7142, time |
| s3_fb6_b20_k02 | 1 | 3742 | x2 ([2789,5185] hits) | 202 | 202 | 202 | same / same / same | 3920, time |
| s3_fb6_b20_k03 | 0 | 3748 | x2 ([2691,7153] hits) | 204 | 204 | 204 | same / same / same | 8149, time |
| s3_fb6_b20_k04 | 0 | 3748 | x2 ([2382,5592] hits) | 204 | 204 | 204 | same / same / same | 6749, time |
| s3_fb6_b24_k01 | 0 | 3748 | x2 ([3386,6162] hits) | 186 | 186 | 186 | same / same / same | 4156, time |
| s3_fb6_b24_k02 | 1 | 3742 | x2 ([3345,5593] hits) | 202 | 202 | 202 | same / same / same | 4171, time |
| s3_fb6_b24_k03 | 0 | 3748 | x2 ([4107,8556] hits) | 204 | 204 | 204 | same / same / same | 8416, time |
| s3_fb6_b24_k04 | 0 | 3748 | x2 ([3192,4862] hits) | 204 | 204 | 204 | same / same / same | 2796, time |
| s4_interval_p1021_cs1_ts1 | 6 | 22485564 | x1 ([2378,1217,1295] hits) | 706840 | 706840 | 706840 | same / same / same | 4327, time |
| s4_interval_p1021_cs1_ts2 | 6 | 22482933 | x3 ([686,762,3168] hits) | 728372 | 728372 | 728372 | same / same / same | 4025, time |
| s4_interval_p1021_cs1_ts3 | 9 | 23412225 | x2 ([753,2724,2090] hits) | 728164 | 728164 | 728164 | same / same / same | 5094, time |
| s4_interval_p1021_cs1_ts4 | 6 | 22464489 | x3 ([1357,1552,2436] hits) | 728580 | 728580 | 728580 | same / same / same | 5975, time |
| s4_interval_p1021_cs2_ts1 | 9 | 23238365 | x3 ([1372,1377,3015] hits) | 706877 | 706877 | 706877 | same / same / same | 3946, time |
| s4_interval_p1021_cs2_ts2 | 6 | 22489601 | x3 ([1363,890,2909] hits) | 728821 | 728821 | 728821 | same / same / same | 4617, time |
| s4_interval_p1021_cs2_ts3 | 18 | 25460574 | x3 ([690,1074,3563] hits) | 744915 | 744915 | 744915 | same / same / same | 4170, time |
| s4_interval_p1021_cs2_ts4 | 18 | 25487530 | x3 ([1021,1382,1912] hits) | 751008 | 751008 | 751008 | same / same / same | 3879, time |
| s4_interval_p16381_cs1_ts1 | 0 | 3895717109 | x1 ([1252,845,845] hits) | 15341282 | 15341282 | 15341282 | same / same / same | 0, time |
| s4_interval_p16381_cs1_ts2 | 12 | 3972946540 | x1 ([1222,1222,1222] hits) | 15344377 | 15344377 | 15344377 | same / same / same | 0, time |
| s4_interval_p16381_cs1_ts3 | 0 | 3896063757 | x1 ([1258,1258,1258] hits) | 15345037 | 15345037 | 15345037 | same / same / same | 0, time |
| s4_interval_p16381_cs1_ts4 | 9 | 3961934426 | x1 ([1079,1079,1069] hits) | 15345247 | 15345247 | 15345247 | same / same / same | 0, time |
| s4_interval_p4093_cs1_ts1 | 0 | 273850425 | x1 ([1494,1116,1215] hits) | 3604601 | 3604601 | 3604601 | same / same / same | 915, time |
| s4_interval_p4093_cs1_ts2 | 6 | 279282011 | x2 ([1036,1486,1134] hits) | 3603429 | 3603429 | 3603429 | same / same / same | 1000, time |
| s4_interval_p4093_cs1_ts3 | 0 | 272668695 | x3 ([1363,1094,1837] hits) | 3604517 | 3604517 | 3604517 | same / same / same | 2387, time |
| s4_interval_p4093_cs1_ts4 | 0 | 272710048 | x3 ([914,918,1419] hits) | 3604439 | 3604439 | 3604439 | same / same / same | 828, time |
| s4_interval_p4093_cs2_ts1 | 15 | 292453545 | x3 ([994,996,1430] hits) | 3636843 | 3636843 | 3636843 | same / same / same | 454, time |
| s4_interval_p4093_cs2_ts2 | 6 | 279273995 | x3 ([1114,1116,1586] hits) | 3604771 | 3604771 | 3604771 | same / same / same | 490, time |
| s4_interval_p4093_cs2_ts3 | 18 | 295118363 | x3 ([1156,1156,1690] hits) | 3637296 | 3637296 | 3637296 | same / same / same | 554, time |
| s4_interval_p4093_cs2_ts4 | 3 | 276999717 | x3 ([1036,1036,1451] hits) | 3604679 | 3604679 | 3604679 | same / same / same | 435, time |
| s4_interval_p65521_cs1_ts1 | 3 | 117976590962 | x1 ([1024,1024,1024] hits) | 105037584 | 105037584 | 105037584 | same / same / same | 0, time |
| s4_interval_p65521_cs1_ts2 | 0 | 117792736702 | x1 ([789,789,789] hits) | 105037359 | 105037359 | 105037359 | same / same / same | 0, time |
| s4_interval_p65521_cs1_ts3 | 6 | 118021539482 | x1 ([930,930,930] hits) | 105036515 | 105036515 | 105036515 | same / same / same | 0, time |
| s4_interval_p65521_cs1_ts4 | 3 | 117976184346 | x1 ([977,977,977] hits) | 105037924 | 105037924 | 105037924 | same / same / same | 0, time |

SAT-guided versus random, paired by system: 0 wins, 0 losses, 38 ties (0 systems undetermined). One-sided sign test p = 1.0000. [pcc:unverified]

## Controls

- `cargo test --release --example prime_field_sat_cnf`: 13 passed. New tests:
  the substitution against direct evaluation on both toy controls; an
  end-to-end record on `toy_p17_unsat` (engine, probe, every candidate,
  correctness flags); the sign test.
- All-`F_p` control (`guess toy_p17_sat … all_p`, pilot, `/tmp/opencode/sgg/pilot/toy.json`):
  totals over all 17 values equal the base-only totals (84 and 84).
- Correctness column: `same` in all three arms on all 38 systems.
- Wall time is a practicality note only; four single-threaded processes at a
  time on a shared host, through `exp compute`.

## Not attempted

Guessing a value of a linear form (for example a coordinate of a pair sum,
the laboratory's hand-made rule), which would break the symmetry and is the
first thing to try on these systems; asymmetric fixtures (distinct factor
bases per unknown, or a fixed `x_R`-dependent term); separating preprocessing
additions from learned clauses in the probe; other SAT statistics (decision
counts, VSIDS activity), which cannot change the outcome on these fixtures.

## Files

`PROTOCOL.md`, `seed-manifest.json`, `run.sh`, `table.md`, `REPORT.md`,
`raw/*.json`, `raw_sha256.txt`, `SHA256SUMS`, `kissat_version.txt`. The CNF,
partial proof and kissat log of each probe (3.8 GB together) were written
under `raw/` and are not committed.
