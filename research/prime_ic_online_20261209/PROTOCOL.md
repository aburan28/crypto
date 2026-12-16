# Prime-field one-target online IC standing — frozen protocol

**Date frozen:** 2026-12-09 (before any outcome existed; amendments after
outcomes require a dated pre-outcome amendment file).
**Conductor:** T-90. **Owner session:** OpenCode, branch
`research/prime-ic-online-20261209`.

## Question

On the prime-field toy ladder, what is the **one-target online** wall time of
the anchor pair-graph index-calculus pipeline (setup excluded, per AGENTS.md's
one-target rule) against the matched same-point Pollard rho, and what is the
exclusive phase split (factor base, pair-graph build, relation collection,
solve, verification)? This is a **standing measurement**, not an improvement
claim: it records where the pipeline stands online on prime fields, which the
IC tool-program claims table has never covered (all 50 claim summaries are
Koblitz curves), while the cold ratios that the leaderboard quotes (family B
prime regime 5.5-8.3; the 20261207 study's 2.40 at 31 bits) are setup-
dominated: the 20261209 phase split at 48x32/31-bit charged 54.0 ms of 61.4 ms
cold to pair-graph build, with relation collection at 6.9 ms.

## Instances (frozen)

| id | p | base (A x B) | seeds |
|----|---|--------------|-------|
| A | 2147483647 (2^31-1) | 24 x 24 | 730001..730020 |
| B | 2147483647 | 48 x 32 | 731001..731020 |
| C | 17179869143 (34-bit) | 48 x 32 | 732001..732020 |

Curve rule (unchanged from the 20261207 anchor arm):
`find_prime_order_curve(p, p-3, 1, 4096)`, generator = first `lift_x`.
Seed ranges are contiguous integers chosen disjoint from prior manifests; the
run script re-checks them against `research/prime_field_leads_20261207/
holdout_manifest.json` and `scaling_raw.json` and refuses on overlap.

## Arms and windows (frozen)

- **IC arm** (engine config identical to the 20261207 `anchor` arm:
  `build_pair_graph(..., Membership::Hash, false, false)`,
  `collect_relations(..., need_cols = A+1, strides = B, max_trials = 50_000_000,
  restart_every = 1 << 14)`):
  - `setup_ms` = `build_anchor_base` + `build_pair_graph` (target-independent);
  - `online_ms` = clock starts after the graph exists and stops after
    `[d]G = Q` verification: relation collection + basis solve + verification;
  - `cold_ms` = the whole run (auxiliary, reported separately);
  - rho arm = `pollard_rho_brent_seeded` (negation-map walk), 5 reps per
    target, same public point, 200_000_000-iteration cap; rho online = its own
    wall (rho has no setup).
- Every target is a planted public point: the fixture scalar is used only to
  construct Q and to check `d == truth` outside both clocks; the solver never
  sees it. Verification is coordinate-only (`curve.scalar_mul(d, g) == Some(q)`).

## Controls (frozen)

1. **Fixture gate:** every row must carry `verified == true` and
   `fixture_match == true`; the runner exits nonzero otherwise.
2. **A/A:** for seeds 730001-730003 (instance A) the online window is re-run
   once on the same graph with the same seed; `online_ms_rep2` must reproduce
   `d` and the ratio spread quantifies timer noise.
3. **Negative control:** instance A with base 16 x 16 at seed 730099 must fail
   (`ic_failure: rank_or_collector`), proving the collector is not vacuously
   succeeding.
4. **Independent replay:** `verify_online.py` recomputes `[d]G = Q` from the
   coordinates in the raw rows and recomputes every reported ratio from the
   raw phase times; it shares no code with the runner.

## Isolation, limits, hardware

Single host, one thread per process, `ulimit -v 1048576` (1 GiB) and 120 s
timeout per target process; a timeout or nonzero exit is a row (failure), never
silently dropped. Hardware manifest (CPU model, cores, cache, kernel, cgroup
limits) recorded in the session log and the summary; no cross-host comparison.

## Outputs and statistics

`raw_online.jsonl` (one row per target per arm, phase-exclusive times),
`summary.json` (per instance: median paired online ratio `ic_online_ms /
rho_online_ms`, count below 1, median phase times, control outcomes). Headline
framing per AGENTS.md: the ratio is **distance remaining to rho**, not a
pass/fail gate; a median below 1 is reported as an online win at that instance
with its controls, and never as a cold or leaderboard claim.

## Claim discipline

Every statement in this study is `[pcc:unverified]`; no `PCC-*` ledger id is
minted (toy measurement, no coordinate-input evaluator over all nonzero
scalars). Raw data stays in Git (under 64 KiB); no S3 credentials on this
host, matching the precedent of the 20261207/20261209 prime studies (no
benchrec record; the bench-records workflow skips this PR because it adds no
`benchmarks/` entry). No speedup, exponent, or scoreboard claim.

## Stop rules

- More than 2 of 20 targets per instance failing (rank/collector/timeout):
  stop that instance, record it, do not tune mid-run.
- No parameter change after any outcome; amendments are dated pre-outcome
  files (this protocol is the frozen baseline for future improvements).

## Named next improvement (after this measurement lands)

Pair-graph build is the cold bottleneck (54.0 of 61.4 ms at 48x32/31-bit in
the 20261209 split). Next: lazy or incremental graph construction interleaved
with collection (RCstream-style cooperative cancellation until span recovery),
measured against this protocol's frozen config on instances A and B.
