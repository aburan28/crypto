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
`precompute + pair_table + descent < rho_total`.

**STATUS: ρ parity reached at round 12 — the loop is complete.** Gate
`runs/r12-gate-00` and confirmation draw `runs/r12-gate-01` both PASS 3/3
with crossover `yes` on every rung:

| rung | ic_whole (s, r12-gate-00) | rho_total (s) | crossover ratio | status |
| --- | --- | --- | --- | --- |
| k0n31 | 0.00456 | 0.00636 | **1.39** | **yes — parity** (confirmation draw r12-gate-01: 1.01, also yes) |
| k0n41 | 0.02804 | 0.75846 | 27.05 | yes |
| k0n53 | 0.17773 | 7.46841 | 42.02 | yes |

Ladder: 0.08 frozen → 0.25 r6 → 0.45 r7 → 0.59 r8 → 0.69 r9 → 0.71 r10 →
0.79 r11 → **1.39 r12**. The round-12 A/B's candidate median (0.00455 s)
sits below every ρ draw observed this session (lowest 0.00476 s), so the
crossover is robust against the ρ noise band, not a lucky draw.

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
- **Round 11 (KEEP, commit `4d45be52b9`):** the `m_can_decompose`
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
- **Round 12 (KEEP, commit pending at resume time):** eliminate the
  BinaryPoint round-trip in the cofactor-classes expansion. The
  pre-registered hypothesis (`batch_scalar_mul` dominates the cold
  `kic.mcd.classes` build) was **falsified by measurement**: a fine
  `KIC_TIMING` probe (reverted after) charged the 1.385 ms cold build as
  expansion loop 755 µs + HashMap dedup 674 µs ≈ 54%, with the batch only
  17 % — the lever is the conversions, not per-op speed. Change
  (`src/cryptanalysis/koblitz_index_calculus.rs`): `DerivedConstructions`
  gains a second cell `classes_fast: OnceLock<(u64,
  Arc<Vec<ArithFastPoint>>)>` beside `classes`, keyed by the same
  `classes_fingerprint`; `distinct_cofactor_classes` (pub) delegates to a
  shared `_fast`/`_general` split — the fast expansion stores words via
  `entry(pack_fast(candidate)).or_insert(candidate)` (no `from_fast_point`
  per class; identical `pack_fast` keys and insertion sequence, so class
  order and the round-11 fixed-seed witness sampling are bit-exact);
  `m_can_decompose_uncached` branches on fast availability before fetching
  classes and consumes the cached words directly (no per-class
  `to_fast_point` lift), `m == 1` becomes `contains(&None)` (Infinity ↔
  None exact); the general path keeps the original cell and
  `m_can_decompose_slow` unchanged. Semantic suite 992 passed; the 16
  failures are the inherited reds — 14 exact members of the round-9
  classified deadline-flake set plus one new member
  (`frozen_wide_worker…`, heavy n=47/61 F4/F5 deadline-driven test), all
  15 passing sequentially (`--test-threads=1`, 446 s, 15/15 pass; r9
  protocol verdict: load flakes); the only remaining red is the known
  pre-existing ecbench policy/registry mismatch (on the PR, not patched).
  Paired A/B, 15 n31-only rounds (`RAYON_NUM_THREADS=1`, taskset 4-15,
  base = `candidate/ic-merged-round11`): paired ic_whole cand/base median
  **0.874, 15/15 wins** (cand median 0.00455 s vs base 0.00519 s — ~0.64 ms
  saving, inside the 0.4–0.9 ms the conversion probe predicted),
  **crossover base 5/15 → cand 15/15**, 0 counter mismatches across 30
  runs. Gate `runs/r12-gate-00` PASS 3/3 — crossover **1.39 / 27.05 /
  42.02, all yes: ρ parity reached**; confirmation draw
  `runs/r12-gate-01` PASS 3/3 again (1.01 / 25.69 / 41.61, all yes).

Loop status: one null, eleven keeps; the stop rule's parity arm fired at
round 12. **The loop is complete.**

## Spec

- Protocol: `research/ic_e2e_perf_20261215/PROTOCOL.md`.
- Host: shared Zen 5 container, 8 logical CPUs; walls are co-tenant-noisy —
  instructions, minor-fault counts and paired per-round timer ratios are the
  decision metrics (PROTOCOL §10 interleave, ≥5 paired rounds).
- Binaries: `candidate/ic-merged-round12` = shipping
  `target/release/ic` = `96bb0286…` (round-12 classes fast cell). Previous:
  `candidate/ic-merged-round11` = `3a1ca1e5…`.
  Baseline: `baseline/ic-77b62e9b1e` (`da147db2…`). Hashes in `SHA256SUMS`
  (`sha256sum -c` from the repo root, all eleven OK).
- Toolchain: `export
  PATH=$HOME/.rustup/toolchains/stable-x86_64-unknown-linux-gnu/bin:$PATH`;
  builds via `exp build --name <name> -- cargo build --release --bin ic`
  (~6 min for a lib-crate change under load; ~14 s bin-only incremental).
  Candidate binaries are gitignored; SHA256SUMS + commits are the record.
- A/B harness: `/tmp/opencode/ab_round12_n31.py` (n31-only variant; full
  harness has k0n41/k0n53 RUNGS entries — restore them for full-rung
  rounds). Harnesses print to **stdout**; durable evidence is the 30
  per-run report JSONs + recomputed summary in
  `research/ic_e2e_perf_20261215/round12/` (`ab_runs/`,
  `ab_round12_n31_summary.json`) plus `round12/ab_stdout.txt`.
- Gate: `RAYON_NUM_THREADS=1 taskset -c 4-15 python3 scripts/ic_e2e_benchmark.py run --ic
  <bin> --output runs/<tag> --params <3 files>` then `… check --output
  runs/<tag> --reference docs/ic/ci/ic-e2e-reference-v7.json` (note
  `--output`, not positional).
- PR body source: `/tmp/opencode/pr8352-body.md` (through round 11; update
  to round 12 before the final push). `gh pr edit` fails on this repo —
  update with `gh api repos/isogeny-labs/crypto/pulls/8352 -X PATCH --input
  <payload>`; lint first with `tools/pcc/pcc.py lint-prose` (2 carried-over
  findings acceptable).

## State

- 2026-12-17T~13:00Z: round 12 implemented, tested (992 pass + 15/15
  sequential re-pass = no regression), A/B'd (KEEP: 0.874 paired median,
  15/15, 0 mismatches), gated PASS 3/3 twice (k0n31 1.39 and 1.01 — ρ
  parity), and fully recorded (session log, plan §5, benchrec 57 metrics,
  SHA256SUMS + promote, `round12/` evidence incl. recomputed A/B summary,
  `runs/r12-gate-00/` and `runs/r12-gate-01/`, RESUME).
  **Commit + push pending** — working tree carries the round-12 change and
  all records and evidence. HEAD `4d45be52b9` = remote; the round-12 commit
  will be the next one.
  origin/main is ~910 commits ahead of the merge-base
  (`12308af0dc`) and grew `docs/session-logs/2026-12-15.md` by 7880 lines
  (no round-10/11/12 entries there — verified); the session-log conflict is
  resolved at PR-merge time by keeping both sides in time order (lesson
  `L-1e09e78e395f`).
- Conductor: round-12 check `allow_with_warning` (only low-severity
  advisory overlaps on `dir:benchmarks/records`, own-session
  `speculative_write`); covers the full round-12 scope including record
  paths.

## Next steps (pick up here)

The loop is complete; only PR close-out remains:

1. **Commit + push round 12** (code in `koblitz_index_calculus.rs`,
   session log, plan §5 row, benchrec record, SHA256SUMS, `round12/` and
   `runs/r12-gate-00/` + `runs/r12-gate-01/` evidence), then update the
   PR #8352 body (lint with `tools/pcc/pcc.py lint-prose`, then
   `gh api … -X PATCH`).
2. **Close out**: tick the `docs/ACTIVE.md` line for this task, mark PR
   #8352 ready for review (`gh api … -X PATCH` `{"draft": false}`), enable
   auto-merge (`gh pr merge 8352 --auto --merge`). The PR body already
   reports the pre-existing ecbench policy mismatch, the `probe_budget`
   red and the `benchrec.py gate` inherited problems.
3. Merge set is `gate`, `size`, `artifacts` on the current head; fix any
   failure caused by the change, report failures that are not this
   change's (they are already on the PR body), record the episode per the
   default workflow when the PR merges.

## Known host conditions (recorded, not this branch's)

- Gate wall-ratio component failed here for baseline and candidate alike
  through round 7 (co-tenant memory pressure); from round 8 it passes on
  this host with clean runs (`runs/r8-gate-00` through
  `runs/r12-gate-01`). Counters + verification pass on every rung every
  round.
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
- `cargo test --release --lib koblitz`: reds fully classified — one
  deterministic ecbench policy/registry mismatch red on main (reported on
  PR #8352) + the `ml_dataset::solvers::koblitz_m3::*` deadline-family
  load flakes (zero code dependency on the loop's changes; round-12 run:
  15 failures, 14 exact members of the round-9 classified set + one new
  member, all 15 pass sequentially per the round-9 protocol). Recorded on
  PR #8352, not patched.
- `benchrec.py gate`: 163 inherited problems across 553 records (the loop
  record itself stays open until the loop stops — it is now stopped; the
  record may be closed at PR time or left open per the tool's rules).
- state.json status variants are `pending`/`complete`/`failed` only.

## Runs in flight

- None.

## Stop and success conditions

- Success per round: gate correctness/counters pass, ≥1 rung's deterministic
  metric or paired wall below the previous head's spread, no regression
  elsewhere (PROTOCOL.md).
- ρ parity: **reached at round 12** — gate crossover `yes` on all three
  rungs on two independent draws (k0n31 1.39 and 1.01); the candidate's
  A/B median ic_whole (0.00455 s) is below every ρ draw observed this
  session (lowest 0.00476 s).
- Stop: **fired** — the parity arm of the stop rule. Loop complete after
  12 rounds (one null, eleven keeps).