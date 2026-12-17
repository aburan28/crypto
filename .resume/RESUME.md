# Resume: crypto @ opencode/ic-e2e-perf-20261214

<!-- Written for a fresh session with none of this conversation. A reader must
     be able to continue the work from this file and the checkpoint alone. -->

## Goal

Optimize the index-calculus tooling end to end (owner request, 2026-12-15),
iterating the standing loop in `docs/ic/perf/OPTIMIZATION_PLAN.md` against
the L3 gate — the three frozen `ic workflow` ledger rungs (`k0n31`,
`k0n41-subgroup-wide`, `k0n53-subgroup-wide`) gated by
`scripts/ic_e2e_benchmark.py` against `docs/ic/ci/ic-e2e-reference-v7.json`
— landing one measured hot-path improvement per round with every pinned
counter and every solution identical.

**Owner directive, 2026-12-16: keep iterating and get the gate to ρ parity
on all three rungs.** Parity is defined by the gate's own crossover metric
(`wall_of`, `scripts/ic_e2e_benchmark.py` line ~172):
`precompute + pair_table + descent < rho_total`. Current gate state
(`runs/r11-gate-00`, shipping binary `candidate/ic-merged-round11`, sha256
`3a1ca1e5…`, commit pending at resume time):

| rung | ic_whole (s) | rho_total (s) | crossover ratio | status |
| --- | --- | --- | --- | --- |
| k0n31 | 0.00769 | 0.00604 | 0.79 | **no** — floor 0.04 cleared with margin, parity still ~1.27× short on this draw |
| k0n41 | 0.03526 | 0.84519 | 23.97 | yes |
| k0n53 | 0.26787 | 8.36175 | 31.22 | yes |

So only k0n31 lags. Ladder: 0.08 frozen → 0.25 r6 → 0.45 r7 → 0.59 r8 →
0.69 r9 → 0.71 r10 → **0.79 r11**. The gate is a single draw per rung and ρ
is noisy (0.0047–0.007 s across runs); the round-11 A/B's candidate median
(0.00856 s paired median; crossover 3/15) straddles ρ, so parity is close
but not yet reliable on every draw. After round 11 the cold
`m_can_decompose` residual is the classes build (~1.11 ms:
`batch_scalar_mul` anomaly — 35 same-scalar muls at ~32 µs/mul vs ~1 µs
expected for a 20.4-bit mul); the witness fast path already bypasses the
walk's 0.76 ms batch + 0.4 ms replay on the TRUE verdict. Round-12 lever:
the classes build.

## Rounds landed (all recorded in plan §5, the session log, the benchrec
record `20261215T1926Z-ic-e2e-perf-loop-20261215`, and PR #8352)

- **Round 0 (measured):** knob screen — `SCAN_VFILTER` +14.3%,
  `WALK_VFILTER` +1.7%, `INV_TABLES` +0.9% instructions when disabled (all
  stay on); `KIC_FILTER_DOUBLE` host-dependent, default stays ON.
- **Round 1 (null):** `KIC_SCAN_LOOKAHEAD` 32→64 inside A/A spread.
- **Round 2 (KEEP):** shared partition-disjoint filter in `fold_partitioned`.
  Instructions −1.94%, minor faults −20/−9/−38%.
- **Round 3 (KEEP):** startup executable hash (46% of a k0n31 run) moved to
  a worker thread with mmap'd read-only mapping; digest pinned by tests.
  k0n31 process wall 1.082 → 0.968 s.
- **Round 4 (KEEP):** solve-loop per-target `state.json` fsync deferred to
  stage end. k0n31 1.618 → 0.920 s, k0n41 1.768 → 1.356 s (5/5 paired).
- **Round 5 (KEEP):** `write_atomic_no_fsync` for the three artifacts a
  resumed run re-derives behind an `exists()` guard; `state.json`,
  per-target `solutions.json` and the final report kept their fsync.
- **Round 6 (KEEP, head `4e550bb8c1`):** `state.json` also renames without
  fsync (all 9 write sites; helper doc comment records the self-healing
  rationale). `targeted_tail`, per-target `solutions.json`, final report
  keep fsync. Crossover numerators −83 %/−88 %/−65 % (n31/n41/n53),
  15/15 paired timer wins, no overlap. Ride-along fix (`e191894fb6`):
  `state.solved_targets` seeded from the verified per-target record at
  solve-stage start — a pre-existing resume defect (a resumed run with
  state.json deleted reported "32 of 32 targets unsolved" while holding
  the solutions); fresh runs field-identical.
- Resume contract verified empirically on the shipping binary, three
  combinations (state deleted + artifacts present; stale state with solve
  `pending`; everything deleted ⇒ full re-run): all complete 32/32.

- **Round 7 (KEEP, head `dbc3a9532c`):** workflow rayon pool capped at
  `min(available_parallelism, 8)` unless `RAYON_NUM_THREADS` is set
  explicitly. Per-target descent wall k0n31 0.000205 → 0.0000294 s at
  1 thread; scheduling-invariant work, only priced walls move. ic_whole
  k0n31 paired ratio 0.648× (5/5). Gate `runs/r7-gate-01`: crossover
  0.45 / 33.04 / 66.60.
- **Round 8 (KEEP, head `e535aa2e51`):** the `m_can_decompose` verdict is
  memoized in `FrobeniusFactorBase.derived` — a `OnceLock<(u64,
  Arc<bool>)>` cell keyed by `classes_fingerprint(kc)·A ^ m·B`, filled via
  `derived_or_build` (key mismatch rebuilds without overwriting). The logs
  extension's second collector construction no longer re-walks the sumset
  layer (kic_timing: 0.000704 s of the 0.000741 s construction, ~97%).
  Paired A/B 5 rounds vs round-7 candidate: ic_whole k0n31 ratio 0.474,
  5/5 wins; k0n41 0.949, k0n53 1.074 (noise-dominated). Counters
  identical, 0 mismatches in 30 runs. Gate `runs/r8-gate-00` PASS 3/3 —
  wall-ratio component passed on this host for the first time in the loop;
  crossover 0.59 / 25.43 / 32.41.
- **Round 9 (KEEP, head `240c4b90fc`):** `Pruned` over `Divisor` parents
  skip the parent materialisation — `retain_divisor_orbits_without_materializing`
  rebuilds the restricted base directly from the retained representatives'
  Frobenius x-orbits, reproducing parent metadata exactly as
  `build_frobenius_factor_base_from_divisor` does and finishing with the
  same `finish_factor_base_domain` (byte-identity by construction;
  validated by `direct_restrict_matches_recipe_rebuild` and
  `pruned_specs_round_trip_and_never_raise_expected_trials`). Divisor index
  sort/dedup/range checks, `span_f2` parent-x-set membership and per-x
  orbit-minimum checks preserved; guardrails `ell == 0 || ell > 20`,
  `kc.k != 1`, non-endomorphism fall back to the old path
  (`restrict_to_retained_abscissa_orbits`); non-Divisor parents (e.g.
  `TwoTorsionSaturated`) use the fallback. Paired A/B 5 rounds vs
  round-8 candidate: ic_whole k0n31 ratio 0.713, 4/5 wins; k0n41 0.994 /
  k0n53 0.928 neutral-within-noise (spec is `SubgroupOrbits`, untouched).
  Counters identical, 0 mismatches in 30 runs. Gate `runs/r9-gate-00`
  PASS 3/3 — crossover 0.694 / 24.97 / 34.13.
- **Round 10 (KEEP, commit `0d4c275a77`):** the
  `m_can_decompose` verdict walk skips its redundant layer-1 recomputation
  and exits early on the final layer. Lever A: seed the walk with the
  class points/keys (`shared_cofactor_classes`' closure) and loop from
  j = 2 (m ≤ 1 early-returns unchanged; m = 2 falls out of the empty
  loop). Lever C: on the **final layer only**, return true as soon as a
  grid seed's key is already in `class_keys` — sound because the classes
  are π/negation-closed and a finite invariant set of a bijection is
  closed under inverses, so orbit(s) ∩ class_keys ≠ ∅ ⇔ s ∈ class_keys.
  `class_keys` covers 1240 of the 1492 walk outputs (~83%), so the first
  grid seed lands in a class with high probability and the full 24800-point
  grid + 1492-point orbit closure never runs. Slow path and reference walk
  untouched; differential test pins the new verdict against the old
  implementation on m = 0..7 across 12+ curves
  (`m_can_decompose_matches_the_old_one_on_factor_bases`). Paired A/B:
  5-round full-rung run null under load ~80 (median 1.024 — measurement
  power); 15-round n31-only rerun (`RAYON_NUM_THREADS=1`, taskset 4-15):
  paired ic_whole cand/base median **0.835, 11/15 wins** (cand median
  0.00962 s vs base 0.01049 s; cand clean runs 0.00653–0.0082 s), 0
  counter mismatches across 30 runs; combined measured saving ~0.9–1.0 ms.
  Gate `runs/r10-gate-00` PASS 3/3 — crossover 0.7095 / 21.808 / 27.807
  (n31 still no; large-rung values noisy vs r9's 24.97/34.13, single draw).
- **Round 11 (KEEP, commit pending at resume time):** the `m_can_decompose`
  verdict gets a witness-based fast path. For `m >= 3` on the fast path
  (n <= 63), a fixed-seed `StdRng` (seed `0x0dca_fe0c_a11e_7715`) runs up
  to 256 trials of m−1 random class additions via `fast.add`, checking
  `class_keys.contains(&pack_fast(sum))`; hit → `return true` (exact
  certificate: c_m = −sum is a class by negation-closure), exhaustion →
  fall through to the existing deterministic walk unchanged (FALSE stays
  exact). This replaces the cold call's 24800-point grid batch (~0.76 ms)
  + replay (~0.4 ms) with the random search. m=1, m=2, slow path
  (n > 63) and `m_can_decompose_reference` untouched; three semantic tests
  pin the verdict against the reference (naive-walk differential,
  fast-vs-general differential, cofactor-class m=1..4) — all PASS.
  Paired A/B, 15 n31-only rounds (`RAYON_NUM_THREADS=1`, taskset 4-15):
  paired ic_whole cand/base median **0.836, 12/15 wins** (cand median
  0.00856 s vs base 0.01000 s; crossover base 0/15 → cand 3/15), 0 counter
  mismatches across 30 runs; measured saving ~1.4 ms, consistent with the
  ~1.2 ms prediction from the fine probe (cold mcd 2.328 ms = classes
  1.111 + reps 0.036 + batch 0.763 + ~0.4 replay/fingerprint).
  Gate `runs/r11-gate-00` PASS 3/3 — crossover 0.79 / 23.97 / 31.22
  (n31 still no; ic_whole 0.00769 s vs ρ 0.00604 s).

Loop status: one null, ten keeps; the stop rule (three consecutive
no-keep rounds) has not triggered.

## Spec

- Protocol: `research/ic_e2e_perf_20261215/PROTOCOL.md`.
- Host: shared Zen 5 container, 8 logical CPUs; walls are co-tenant-noisy —
  instructions, minor-fault counts and paired per-round timer ratios are the
  decision metrics (PROTOCOL §10 interleave, ≥5 paired rounds).
- Binaries: `candidate/ic-merged-round11` = shipping
  `target/release/ic` = `3a1ca1e5…` (round-11 witness fast path). Previous:
  `candidate/ic-merged-round10` = `1b7b056b…`.
  Baseline: `baseline/ic-77b62e9b1e` (`da147db2…`). Hashes in `SHA256SUMS`
  (`sha256sum -c` from the repo root, all ten OK).
- Toolchain: `export
  PATH=$HOME/.rustup/toolchains/stable-x86_64-unknown-linux-gnu/bin:$PATH`;
  builds via `exp build --name <name> -- cargo build --release --bin ic`
  (~9 min for a lib-crate change under load; ~14 s bin-only incremental).
  Candidate binaries are gitignored; SHA256SUMS + commits are the record.
- A/B harness: `/tmp/opencode/ab_round11_n31.py` (n31-only variant; full
  harness has k0n41/k0n53 RUNGS entries — restore them for full-rung
  rounds). Harnesses print to **stdout**; durable evidence is the 30
  per-run report JSONs + recomputed summary in
  `research/ic_e2e_perf_20261215/round11/` (`ab_runs/`,
  `ab_round11_n31_summary.json`) plus `round11/ab_stdout.txt`. For round
  12: adapt base = `candidate/ic-merged-round11`, write stdout to a file.
- Gate: `RAYON_NUM_THREADS=1 taskset -c 4-15 python3 scripts/ic_e2e_benchmark.py run --ic
  <bin> --output runs/<tag> --params <3 files>` then `… check --output
  runs/<tag> --reference docs/ic/ci/ic-e2e-reference-v7.json` (note
  `--output`, not positional).
- PR body source: `/tmp/opencode/pr8352-body.md` (through round 10; update
  to round 11 before the next push). `gh pr edit` fails on this repo —
  update with `gh api repos/isogeny-labs/crypto/pulls/8352 -X PATCH --input
  <payload>`; lint first with `tools/pcc/pcc.py lint-prose` (2 carried-over
  findings acceptable).

## State

- 2026-12-17T~12:00Z: round 11 implemented (witness fast path,
  `koblitz_index_calculus.rs` +24), semantic tests pass, A/B'd (KEEP:
  0.836 paired median, 12/15, 0 mismatches), gated PASS 3/3 (k0n31 0.79),
  and fully recorded (session log, plan §5, benchrec 52 metrics,
  SHA256SUMS + promote, `round11/` evidence incl. recomputed A/B summary,
  RESUME). **Commit + push pending** — working tree carries the round-11
  change and all records and evidence. HEAD `0589c50d1f` = remote; the
  round-11 commit will be the next one.
  origin/main is ~910 commits ahead of the merge-base
  (`12308af0dc`) and grew `docs/session-logs/2026-12-15.md` by 7880 lines
  (no round-10/11 entries there — verified); the session-log conflict is
  resolved at PR-merge time by keeping both sides in time order (lesson
  `L-1e09e78e395f`).
- Conductor: round-11 check `allow` (scopes `path:src/cryptanalysis/koblitz_index_calculus.rs`,
  `path:src/bin/ic/workflow.rs`, `path:docs/session-logs/2026-12-15.md`,
  mode `write_exclusive`). Round-10 check was `allow_with_warning`
  (advisory overlap with stale Dec-12 `speculative_write` leases on
  `benchmarks/records`).

## Next steps (pick up here)

1. **Commit + push round 11** (code +24 in `koblitz_index_calculus.rs`,
   session log, plan §5 row, benchrec record, SHA256SUMS, `round11/` and
   `runs/r11-gate-00/` evidence), then update the PR #8352 body (lint with
   `tools/pcc/pcc.py lint-prose`, then `gh api … -X PATCH`).
2. **Round 12: attack the classes build for ρ parity (gate gap: ic_whole
   0.00769 s vs ρ 0.00604 s, ~1.27× on the r11 draw; clean-run cand median
   0.00856 s already straddles ρ).** The cold-mcd residual is the classes
   build (~1.11 ms): `batch_scalar_mul` anomaly — 35 same-scalar muls take
   1.11 ms (~32 µs/mul) vs ~1 µs expected for a 20.4-bit mul. Investigate
   the batch API (`koblitz_fast_arith.rs`: `batch_scalar_mul` line 221,
   `batch_add` line 266), find the per-mul overhead, and land a fix.
   Conductor check, direction entry, implement, semantic tests, A/B vs
   `candidate/ic-merged-round11` (≥ 10 paired n31 rounds, stdout to a
   file), gate `runs/r12-gate-00`, records, commit + push, PR body.
3. Repeat while the change is above noise; stop rule = three consecutive
   no-keep rounds.
4. When the loop stops: tick the ACTIVE.md line, mark PR #8352 ready
   (`gh api … -X PATCH`), enable auto-merge; the PR body already reports
   the pre-existing ecbench policy mismatch and the `probe_budget` red.

## Known host conditions (recorded, not this branch's)

- Gate wall-ratio component failed here for baseline and candidate alike
  through round 7 (co-tenant memory pressure); from round 8 it passes on
  this host with clean runs (`runs/r8-gate-00`, `runs/r9-gate-00`,
  `runs/r10-gate-00`, `runs/r11-gate-00`). Counters + verification pass on
  every rung every round.
- `perf record` locked out post-restart (`perf_event_paranoid=4`, no
  password sudo) — profile via temporary `KIC_TIMING` instrumentation +
  report stage timers.
- Host swap saturated (88–224 KB free of 75 GB): absolute stage timers
  inflate ~6× vs a quiet host; only paired same-window ratios are
  decision-grade. Load swings between windows; re-check `uptime` before
  every measurement window.
- `scripts/checkpoint.sh push` blocked (no AWS creds/token on this host);
  the branch is pushed to GitHub instead.
- `cargo test --release --bin ic`: 141 pass, 1 fail — pre-existing
  `probe_budget` red (deterministic on main and this branch; reported on
  PR #8352, fix belongs to main), 1 ignored.
- `cargo test --release --lib koblitz`: reds fully classified after
  round 9 — one deterministic ecbench policy/registry mismatch red on main
  (reported on PR #8352) + 14 `ml_dataset::solvers::koblitz_m3::*`
  deadline-family load flakes (zero code dependency on the loop's changes:
  no `FactorBaseSpec`/`koblitz_factor_base_search`/`koblitz_index_calculus`
  reference in `koblitz_m3.rs`; 6 reproduce on the stashed round-8
  baseline, 7 pass recheck, 2 pass 3/3 sequential `--test-threads=1`).
  Recorded on PR #8352, not patched.
- `benchrec.py gate`: 163 inherited problems across 553 records (the loop
  record itself stays open until the loop stops).
- state.json status variants are `pending`/`complete`/`failed` only.

## Runs in flight

- None.

## Stop and success conditions

- Success per round: gate correctness/counters pass, ≥1 rung's deterministic
  metric or paired wall below the previous head's spread, no regression
  elsewhere (PROTOCOL.md).
- ρ parity: gate crossover `yes` on all three rungs (k0n31 is the laggard;
  needs ic_whole < ρ ≈ 0.0047–0.007 s across draws; r11 gate read 0.00769
  s vs ρ 0.00604 s — ~1.27× short on that draw; clean A/B candidate median
  0.00856 s with crossover 3/15 already straddles ρ).
- Stop: three consecutive no-keep rounds, or no candidate above noise.