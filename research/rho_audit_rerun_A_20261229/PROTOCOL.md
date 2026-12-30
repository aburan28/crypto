# Plan A rerun: row 32, multi-target IC vs the best rho, batched and unbatched, at 2^24 and 2^28

Frozen before any main-phase data. Study ID `crypto-rho-audit-rerun-A-20261229`.
Source: `research/rho_reference_audit_20261121/AUDIT.md` (revision 5), step 5, "Plan A".
Bench record: `benchmarks/records/20261127T0609Z-rho-audit-rerun-multitarget-row32.json`.
Nothing in this file or in `seeds.json` is edited after `FROZEN.sha256` exists; any later change goes
in a dated `ADDENDUM.md` with its reason.

## 1. Question and claims

Row 32 of the audit table is the rematch's result that multi-target IC is **at or below** the best
rho at 2^24-2^28 (IC-B / best rho 0.872-0.964, `research/mt_rho_rematch_20261115/RESULTS.md` L26-31).
The rematch's rho panel contained no **batched** walk. At 2^32-2^36 the IC's lead vanished once rho
was batched (`research/mt_lanes_20261115/`). This rerun asks whether row 32 survives an honestly
strong rho at 2^24 and 2^28, where "strong" now includes the batched distinguished-point walk
`rhodpb`.

- **C1 (primary).** In counted units priced across the section 5a band, best IC is dearer than the
  best of {`rho2xksp`, `rhodpup`, `rhodpb`} in every 2^24-2^28 cell, on 4 of 4 instances.
- **C2.** `rhodpb` is cheaper than `rho2xksp` at 2^24-2^28 (the batching lever exists at these sizes).
- **C3 (control).** The rematch's wall-time reading IC-B / best rematch-rho reproduces its published
  per-cell medians 0.872-0.964 on this host.
- **C4 (re-read, no extra cost).** Row 18 (NOT-A-CLAIM, unranked) re-read at h = 0, 0.1, 1.

Predictions recorded before data (AUDIT.md's projection): if `rhodpb` beats `rho2xksp` by the 2^32
batching gain, IC / rho rises to about 1.1-1.25 on the rematch's metric; if it does not, row 32
stands at the rematch value and the remaining lever is a batched retention walk, which does not
exist in this repository.

## 2. Arms

One binary, one process at a time, single-threaded, pinned with `taskset -c 2`. 53 keys per cell:

| family | keys | n |
|---|---|---|
| IC (rematch controls) | `IC-A` = `ic5b <inst> <T> 43 1.0 4 1.2 std 1`; `IC-B` = `... 1.0 4 1.2 flat 32` | 2 |
| IC (batched/flat/prefetch) | `ic:B<B>:mu<mu>` = `ic5b <inst> <T> 43 <mu> 4 1.2 flatf <B> bi pf`, B in {32,128,256}, mu in {0.85, 1.0} | 6 |
| rho retention, tuned | `rho2xksp:<k>`, k in {0.05, 0.1, 0.25, 0.5} | 4 |
| rho retention, untuned control | `rho2xks:<k>`, same k | 4 |
| rho DP, tuned | `rhodpup:<k>:<off>`, k in {0.0, 0.25}, off in {-1,0,1} | 6 |
| rho DP, untuned control | `rhodpu:<k>:<off>`, same | 6 |
| **rho DP, batched** | `rhodpb:L<lanes>:<k>:<off>`, lanes in {16,32,64,128}, same k, off | 24 |
| A/A twin | `rho2xkspAA:0.1`, byte-identical command to `rho2xksp:0.1`, scheduled as a separate key | 1 |

Plan A names `ic5b 4 1.2 flatf <B> bi pf` and cites `mt_lanes_20261115/run.py` L14-16, which uses
mu = 0.85; the rematch IC arms use mu = 1.0. Both mu are run, so the IC side is given its best over
the frozen grid (a deliberately IC-favourable choice: it can only make C1 harder to establish).

Dropped from Plan A's grid: nothing. The grid is the full plan (2 sizes x 3 T x 4 instances x 53
keys x 3 repeats = 3,816 executions; measured per-execution times 0.04-0.8 s, so about 20-30 min).

## 3. Instances and seeds

`research/mt_fieldops_v5_20261112/instances/W24-{0,1,2,3}.json` and `W28-{0,1,2,3}.json` (the
rematch's instances, unchanged), T in {1024, 4096, 16384}, instance/target seed 43. See `seeds.json`
(policy `isogeny-labs/experiment-seeds/v1`). The workload key (instance, T, seed) excludes the arm:
every arm in a cell solves exactly the same T targets on the same curve.

## 4. Build and binary identity

`examples/mt_fieldops.rs` at HEAD `155640d2f73bc8a1e2a8c953f82bf75f18580342`
(sha256 `38cd39e096e6bbcb534471c509d8afe1b13bcfa78d5f8d731a802019541cd815`, 4,705 lines) is compiled
as a **standalone scratch crate** (`/tmp/claude-0/s/980096273447/scratchpad/reruns/A/crate/`,
`src/main.rs` = that file verbatim, `rand = {version="0.8", features=["small_rng"]}`,
`serde_json = {version="1.0", features=["arbitrary_precision","raw_value"]}`, default release
profile, no `mt-fasthash`), `CARGO_TARGET_DIR=/tmp/claude-0/s/980096273447/scratchpad/reruns/A/tgt`,
`cargo 1.100.1` / `rustc 1.100.1`, build time 11.0 s.

Disclosure: this is the route a 2026-11-27 attempt took (that attempt cited commit `3a53f555ba`,
which is **not reachable in this checkout**, so HEAD's copy of the file is used instead). The route
is taken because the whole-crate `--example` build is impractical here (AUDIT.md measured 10m54s);
it is verified, not assumed, by the reproduction check in section 5. The crate's feature set matches
the main crate's defaults (`mt-fasthash` is not a default feature; no `[profile.release]` override
exists in the main `Cargo.toml`).

Binary sha256 `fc7974c6b8cc9d9fd6cfa2ea41e62622ea20472b8dbb4272985355e2d685cc93`.
`taskset`, `python3` (3.12), `cargo`/`rustc` 1.100.1 are the only other binaries used; `sha256sum`
of the measurement binary is re-printed by the launcher into the bench record's command log.

## 5. Controls and the reproduction check (phase `repro`, before the main phase)

Run first; a failure stops the study.

1. **Rematch-row reproduction.** Three rows of
   `research/mt_rho_rematch_20261115/results/smoke/runs.jsonl` (W24-0, T = 1024, seed 43) must
   reproduce their counted fields I, M, S, H, L, N **exactly**: `rho2xksp:0.1`, `rhodpup:0.0:0`,
   `IC-B`. This is the identity control that ties this binary to the rematch instrument.
2. **Identity control `rhodpup` == `rhodpu`.** The prefetched DP walk must equal the unprefetched one
   on all six counted fields and on `ok` (the rematch's `check_rho.py` rule), at 2^24 and 2^28.
3. **Identity control `ic5b` == `ic5`.** `ic5b ... std 1` and `ic5b ... flat 32` must equal `ic5` on
   all six counted fields, at 2^24 and 2^28.
4. **`rho2xksp` correctness.** It must recover every target; its counted step total is reported
   against `rho2xks`'s.
5. **A/A.** `rho2xkspAA:0.1` is the byte-identical twin of `rho2xksp:0.1`, interleaved as a separate
   key. On the **counted** fields the binary is deterministic, so the A/A noise floor there is
   exactly zero and any difference between repeats is a correctness failure (reported as
   `counted_nondeterminism`); the A/A twin therefore measures the **wall-time** noise floor only.
6. **Correctness.** Every execution must report `ok == targets`. Every trial, failure and timeout is
   retained in `runs.jsonl`.

## 6. Execution

`PIN=2`, one process at a time, `taskset -c 2`; at most 2 threads on this shared 4-vCPU host (we use
1). All repeats of all keys are interleaved in one fixed-seed shuffled order (scheduling seed
20261229; it touches no arm's randomness). Phases: `repro`, then `smoke` (1 cell, 1 repeat), then
`main` (REPEATS=3). Everything runs under
`python3 tools/benchrec.py run benchmarks/records/20261127T0609Z-rho-audit-rerun-multitarget-row32.json -- bash research/rho_audit_rerun_A_20261229/launch.sh`.

## 7. Analysis (frozen in `analyze.py`; run exactly as frozen)

**Primary metric, counted and host-independent** (AGENTS.md section 5a, identical to
`research/mt_fieldops_v5_20261112/analyze.py` L10):

    cost per target, in GAE = [ (cI*I + M + cS*S)/(cI + 2 + cS) + h*(H + L + N) ] / T,  cS = 1

with the inversion price cI = 10 primary and cI in {3, 10, 30} as the sensitivity, and the native /
hash / solver price h in {0, 0.1, 1} GAE (the section 5a band). A key's cost in a configuration is
the median over its repeats; a family's cost is the minimum over its keys; "best rho" is the minimum
over `rho2xksp`, `rhodpup` and `rhodpb` (Plan A's three families). Ratios are per instance; a cell
summary is the median over its 4 instances with a 95% bootstrap interval (4,000 resamples, seed 1).

**Wall time (`ms_arm`) is secondary and unverified**: this is a shared 4-vCPU container (L0), another
agent is working on it, and no L2 admission applies. It is reported only for C3.

**Frozen decision rules, in AUDIT.md's terms.** Per cell, at cI = 10:
- the cell is `dearer` if IC / best rho > 1 on 4 of 4 instances at **every** h in {0, 0.1, 1};
- `cheaper` if < 1 on 4 of 4 at every h;
- otherwise `unranked` (the section 5a rule: rank only where the order holds across the band).

Row verdict, evaluated in this order:
- **REVERSED** if all six cells are `dearer`.
- **SURVIVES** if all six cells are `cheaper` **and** C3 holds (each cell's wall median IC-B / best
  rematch-rho is within 0.08 absolute of the rematch's published value for that cell).
- **NOT DECIDED BY BATCHING** if neither of the above and `rhodpb` never beats `rho2xksp` (the median
  over instances of best-`rhodpb` / best-`rho2xksp` is >= 1 in every cell at every cI and h). The row
  then stays AT-RISK with the remaining lever named (a batched retention walk).
- **UNRESOLVED** otherwise.

The correctness gate (`failed_or_unverified` = 0 and `counted_nondeterminism` empty) precedes all of
it; a failure makes the verdict UNRESOLVED whatever the ratios say.

**C4, row 18 re-read:** the same cells' IC / best rho medians at h = 0, 0.1, 1, cI = 10, reported
beside the leaderboard's published values.

## 8. Outputs

`results/{repro,smoke,main}/`, `summary.json`, `RESULTS.md`, `fig_planA.{svg,png}`, `REPORT.typ`,
`REPORT.pdf`. Every sentence with a number carries `[pcc:unverified]`.

## 9. Sources checked

- `research/rho_reference_audit_20261121/AUDIT.md` revision 5, step 5 Plan A, and the row 18 / 32 rows.
- `research/mt_rho_rematch_20261115/{PROTOCOL.md,RESULTS.md,run.py,analyze.py,check_rho.py,results/smoke/runs.jsonl}`.
- `research/mt_lanes_20261115/{run.py,analyze.py}`; `research/mt_fieldops_v5_20261112/analyze.py`.
- `docs/ic/LEADERBOARD.md`, the multi-target section (row 18's published band).
- `docs/experiment-seeds.md`, policy `isogeny-labs/experiment-seeds/v1`.
- **research-kb: unavailable.** No `search_knowledge` / `kb_status` MCP tool is exposed to this
  session (checked with ToolSearch); no knowledge-base source ids could be recorded.
