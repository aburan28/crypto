# Protocol: the symmetric PKM tower cell `m = 3`, `N = 21`

Written and committed before any measurement of this cell. Every number in this
directory is the author's own and is `[pcc:unverified]`. No `PCC-*` claim is minted
(no coordinate-input evaluator is in scope).

## 1. The cell and where its specification comes from

- **Lead.** `LEAD-ICP-pkm-tower-algebraic-oracle` (crypto-autoresearcher
  `knowledge/leads/ecdlp/ic-prime/LEAD-ICP-pkm-tower-algebraic-oracle.yaml`,
  `disposition: open_blocked`). Its next action reads: "First run the symmetric
  `m = 3`, `N = 21` cell on a dedicated host with at least about 32 GB: it is the
  registered discriminator between `D = 6` staying flat and the observed staircase
  rising to 7."
- **Study.** `research/pkm_symmetric_lead1_20261026/` (README, `run.log`,
  `rows.jsonl`, `rows_n18.jsonl`). Its recorded `m = 3` line over
  `N = 6, 9, 12, 15, 18` is `D = 4, 5, 5, 6, 6`. Its README names `N = 21` as the
  discriminating cell, where the two readings predict 6 and 7.
- **Instrument.** `examples/pkm_symmetric_tower.rs` at `origin/main`
  `674767f815` (branch head `3f0f66db1a` differs only by the `docs/ACTIVE.md` line),
  engine `crypto_lib::cryptanalysis::f4_fp`, grevlex, degree bound `n + d + 6`,
  arm `symmetric`, prime `p = 786433`, two random targets.
- **What this is not.** It is not the plain-tower `N = 21` cell of
  `RESEARCH_PKM_TOWER_ORACLE.md` round 7 (`pkm_tower_pilot`, `p = 2^31 − 1`), nor the
  msolve cells of `PRIME_FIELD_IC_CLOSURE_20261112.md` §4 (chain at `m ≥ 6`), nor
  Spec A or Spec B of PR #7688 (an `m = 3` F4 profiling solve, and the `D(8, 3)`
  cell). None of those three sources contains this cell's command; the command is
  the one recorded in the study's `run.log`.

## 2. Command

Build (once, before anything is measured):

```
exp build -- cargo build --release --example pkm_symmetric_tower -j 4
```

Stage 1, identity check (the `N = 15` cell, about two minutes per target in the
recorded run):

```
RAYON_NUM_THREADS=4 timeout 5400 target/release/examples/pkm_symmetric_tower \
  --p 786433 --m 3 --t-min 5 --t-max-m3 5 --random 2 --budget 1800 --arms symmetric
```

Stage 2, the cell:

```
RAYON_NUM_THREADS=4 timeout 16200 target/release/examples/pkm_symmetric_tower \
  --p 786433 --m 3 --t-min 7 --t-max-m3 7 --random 2 --budget 7200 --arms symmetric
```

- The study's recorded command is `RAYON_NUM_THREADS=4 timeout 7200
  target/release/examples/pkm_symmetric_tower --p 786433 --m 3 --t-max-m3 7 --random 2
  --budget 7200 --arms symmetric` (`run.log`, first line of the command block), a
  sweep from `t = 1`. Its arguments are kept. Two things differ, both stated here:
  - `--t-min 7` restricts the sweep to the cell, which is how the same study ran
    the `N = 18` cell alone (`--t-min 6`). The instrument seeds its generator per
    `(m, t)` (`Rng(0x504B_4D53 ^ ((m as u64) << 32) ^ t as u64)`,
    `examples/pkm_symmetric_tower.rs:1615`), so the `t = 7` instance and targets are
    the same with or without the earlier cells. Stage 1 tests that claim at `t = 5`.
  - The outer `timeout` is `16200` instead of `7200`, so that each of the two
    targets receives the recorded `--budget 7200`; the instrument's own budget is
    unchanged.
- Nothing in the instrument is edited.

## 3. Frozen inputs and seeds

`SEED_MANIFEST.json` is the seed record required by `docs/experiment-seeds.md`.
In short: the instrument has no seed argument. Its generator is initialised from
the constants `m` and `t`; the instance (`ζ`, `a`, `b`, `g`), the planted
decomposition and the two target abscissae are drawn from it in a fixed order.
No wall-clock, process or host entropy enters. Hashes of the instrument source,
the engine source, `Cargo.lock`, `Cargo.toml` and the binary are in
`manifest.build.json` and `manifest.precall.json`, written before stage 1.

Gap, recorded: the instrument does not print the drawn instance or the two target
abscissae, so the manifest pins the algorithm and its initial state but not the
drawn values. The instrument is left as it is.

## 4. Limits

- **Time.** Stage 2: `--budget 7200` per target system (the recorded argument; the
  engine then stops and reports `timed_out`), two targets in sequence, outer
  `timeout 16200` seconds. Stage 1: `--budget 1800` per target, outer `timeout 5400`.
- **Memory.** 22 GB as a hard address-space limit (`ulimit -v 22000000` KiB) on
  each run, inside `exp compute` (whose own cap, 44 GB, is therefore not reached).
  At 22:21Z the host reported about 29 GB available, with another session's
  `pkm_tower_pilot` job (22.9 GB resident, started 00:34Z) in the same compute
  slice; 22 GB leaves about 7 GB for those. The cap is not raised, whatever happens.
- **Threads.** 4 (`RAYON_NUM_THREADS=4`, as recorded), on the compute pool only.
- The run is **contended**: the other job and other sessions' builds share the host
  and the slice. Counted units (`D`, widths, `field_ops`) do not depend on that;
  wall time does, and so does how much work fits in the wall-clock budget.

## 5. Predictions, before the runs

1. Stage 1 reproduces the committed `N = 15` rows: `D = 6`, `max_cols = 10532`,
   `steps = 17`, `inconsistent = true`, on both targets. `field_ops` equal the
   committed counts (`52,883,265,170` and `52,883,229,541`) unless the engine
   changed since; a difference is reported, not reconciled away.
2. Stage 2 does not finish inside its budget. This is an extrapolation from one
   ratio, not a measurement: the recorded time per system grew 39 times from
   `N = 15` to `18` (50 s to 1,941 s). Confidence moderate.
3. Whether 22 GB holds until the budget expires is not predicted.

No prediction is made for `D = 6` against `D = 7`.

## 6. What each outcome means

The readings are the lead record's own (`discriminates`).

| Stage 2 outcome | Reading |
|:--|:--|
| finished, `D = 7` on both targets | the measured staircase continues to 7 |
| finished, `D = 6` on both targets | the bounded-`D` reading stays live; the next registered cell is needed |
| finished, targets disagree, or any row `inconsistent = false` | not covered by the lead's text; reported as observed, no reading |
| `timed_out = true` | no disposition evidence; the row's `degree_reached` and `field_ops` are a lower bound and a partial cost |
| allocation failure under the cap, or killed | no disposition evidence; recorded, and the run is not repeated |

"A timeout, allocation failure, code cap, replay mismatch or unrun cell is no
disposition evidence" (lead record). In every case the lead stays `open_blocked`.

## 7. Checks

- **Instrument first.** The instrument asserts that every equation vanishes at a
  planted decomposition before it measures a cell. If that assertion fails the run
  stops, and nothing is read.
- **Identity.** Stage 1 against the committed `N = 15` rows (prediction 1). A
  mismatch in `D`, `max_cols` or `steps` voids stage 2's reading until explained.
- **Two targets.** `D` and `max_cols` agree between the two targets, as in every
  recorded cell.
- **Class.** A stage diagnostic of the solver axis (`AGENTS.md` §2): no algorithm
  changed and nothing is priced. No `S`, no scoreboard or leaderboard row, no
  comparison with rho.

## 8. Inadmissible

Changing the engine, the cell, the arguments, the budget, the memory cap or the
instrument after stage 1 starts; dropping a target; repeating a system to get a
different answer; reading a stopped run as a degree.

## 9. Standing blockers, recorded before the run

- **Resume checkpoint.** `scripts/checkpoint.sh gate` fails: the machine has no
  checkpoint upload token or cloud credentials, and `.resume/RESUME.md` is a tracked
  file on `main` that belongs to another lane, so it is not edited. The run is
  local and its record is this directory and the PR.
- **Host.** The lead asks for a dedicated host with about 32 GB. This host is
  shared and had about 29 GB available; the cap of §4 is below the lead's figure.

## Sources checked (KB)

`research-kb` revision `d47bbc4827ae4884b5df841f6110b2f2`, last refresh
2026-11-20 (older than the December records, which were read from the repository):

- `source:0ac2e5271a2e8868d253203f0f6976ab`,
  `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-pkm-tower-algebraic-oracle.yaml`
  (at `504a02a599dc`): gave the lead's next action and the reading of each outcome;
  it named the **symmetric** cell, which fixed the instrument.
- Queries: `LEAD-ICP-pkm-tower-algebraic-oracle`; `PKM tower m = 3 N = 21 next step
  host`; `pkm tower open_blocked`.

Read in the repository: `research/pkm_symmetric_lead1_20261026/{README.md,run.log,
rows.jsonl,rows_n18.jsonl}`, `research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md`
§16, `research/notes/index-calculus/PRIME_FIELD_IC_CLOSURE_20261112.md` §4,
`docs/session-logs/2026-12-10.md` (PR #7688 entry), PR #7688,
`examples/pkm_symmetric_tower.rs`.
