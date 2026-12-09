# Iteration 3 — amortized shared-setup IC standing (frozen protocol)

**Date frozen:** 2026-12-09, before any outcome. Builds on iteration 2
(`research/prime_ic_parallel_20261209`, PRs #7538/#7550): ratchet A = pw4
(serial build), B = sh4pw4. Iteration 2 showed the remaining cold gap is the
**per-target** pair-sum build (B: 39.5 ms of ~41.8 ms cold), while the build
is target-independent work paid once per (curve, base configuration).

## Question

With the base + pair-sum graph **shared** across k = 20 targets on the same
curve and base configuration (fixed base seed per instance), what is the
amortized cold cost per target,

    amortized_cold_i = shared_setup + online_i,
    shared_setup = median(fb_ms + graph_ms) over the k shared-setup runs,

against the matched same-point rho cold (median of 5 reps)? Instances:

| id | p | base | shared base seed | seeds |
|----|---|------|------------------|-------|
| A | 2147483647 | 24x24 | 24301 | 740001..740020 |
| B | 2147483647 | 48x32 | 24301 | 741001..741020 |
| C | 17179869143 | 48x32 | 24301 | 742001..742020 |

Seed ranges are contiguous and disjoint from every prior manifest (checked at
run time against iteration-1/2 seed lists and the 20261207 holdout manifest).

## Arms

- **shared**: parallel collector (workers=4) + sharded x4 build, fixed base
  seed per instance; one run per target; `online_i` and the run's
  `setup_ms` recorded; `entries`/`collapsed` recorded to prove the shared
  table content is identical across the k runs.
- **per-target reference**: iteration-2 ratchet pattern re-run per target
  (A: pw4 serial build; B: sh4pw4; C: sh4pw4, new for this field), base seed
  = target seed, giving the single-target cold column for the same instances.
- **rho**: `pollard_rho_brent_seeded`, 5 reps per target, median.

## Metrics and invariance

- Headline (secondary metric, named per AGENTS.md warm-amortization rule):
  median `amortized_cold_i / rho_cold_i` per instance, count below 1, with k
  and the shared cost named; the single-target cold column is reported
  alongside, never substituted for it.
- Invariance: every row verified + fixture_match; `entries` identical across
  the k shared runs per instance; rho deterministic per seed (rep, d,
  iterations).
- Independent replay: pure-Python coordinate check of every d and recomputation
  of every median/ratio from the raw rows.

## Claim discipline, limits, stop rules

As iteration 1/2: every number `[pcc:unverified]`; no pcc ids; no benchrec
record (no S3 on this host; raw committed as `.gz` under the 64 KiB bound);
single host, one process per target, 120 s + 1 GiB caps; hardware manifest in
the study report; >2 failed targets per instance per arm stops that arm; no
post-outcome parameter changes; amendments dated pre-outcome.

## Files

- Runner: `../prime_ic_parallel_20261209/runner.rs` (baseseed argument 9;
  default = target seed ^ 0x64, so prior studies are unchanged).
- `run_amortized.py` (drive + raw + summary), `verify_amortized.py`
  (independent replay), `RESULTS.md` (report + diagram pointers).
