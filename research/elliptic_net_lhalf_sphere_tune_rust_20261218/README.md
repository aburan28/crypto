# Profile-guided fast-path tuning of the elliptic-net L[1/2] sphere search

Date: 2026-12-18. OpenCode session `ses_2ff02a027fb2e2edfebda60a4fc73b3cada68ff5`,
PR #8568 (branch `research/ecdlp-net-lhalf-sphere-tune-rust-20261218`).

Ports the verified Python tuning wins (~1.4x on the F_47 toy sphere grid,
PR #8563) into the canonical native Rust implementation of the elliptic-net
L[1/2] search (`src/cryptanalysis/elliptic_net_lhalf.rs` and submodules),
measured per AGENTS.md §10 against the frozen baseline.

## Layout

- `report.typ` / `report.pdf` — the measurement report (visual record).
- `evidence/host_manifest.txt` — host manifest at freeze time.
- `evidence/baseline_binaries.sha256` — frozen baseline binary hashes.
- `evidence/probe_fast.rs`, `evidence/inv_check.rs` — the output-pinned
  probe and the `inv_mod` differential checker (standalone, `rustc` direct).
- `evidence/f47_ledger.txt`, `evidence/p8191_ledger.txt` — frozen baseline
  ledger tables; `…_tuned.txt` — the candidate's output, byte-identical rows.
- `evidence/wall_clock_base.txt` — the frozen wall-clock table.
- `evidence/perf_fast.data.gz` — the native perf capture behind the levers
  (`perf record -F 999 -g --call-graph dwarf`, 1500 iterations, 2695 samples;
  gzip of the root-owned 23 MB capture, > 1 MiB so it goes through the
  artifact store).
- `evidence/ab_runs.tar.xz` — the §10 raw run tree (203,903 B, sha256
  `61faf9f1…a89bf`), store-managed through `tools/artifacts/artifacts.py`
  (manifest `evidence/.artifacts.json`): inside it, `ab_records.jsonl`
  (the isolated_bench records, one JSON line per run: conditions, wall,
  CPU, switches, faults, other-process CPU seconds, contended flag) and
  `ab_runs/` (per-run stdout/stderr: probe ms/iter + sink pin; wall-clock
  test tables). Extract with `tar -xf ab_runs.tar.xz`; re-check with
  `sha256sum -c` against the manifest.
- `evidence/make_chart.py` — the chart generator (recorded values only).
- `chart-data.csv`, `chart.svg`, `chart.png`, `chart.pdf` — the visual
  record; `benchmarks/20261218-enl-f8191-tune-ab/` carries the same chart
  with the entry README.

## Levers (all count-preserving, commit `9ee3aa765c`)

> Pre-rebase commit hashes are frozen in the evidence as written and are
> kept there; the branch was rebased and then merged with `origin/main`
> (`fcdad00ed0`), so each pre-rebase hash maps to its post-rebase successor:
> `141053512f` → `447c60d511` (closeout), `9ee3aa765c` → `985cacb83f`
> (levers), `2cca737b8e` → `e879a66e71` (session-log levers commit). Old
> commits remain resolvable on GitHub by SHA.

From the real fast-path profile (SipHash key hashing ~34%, `__divti3` i128
Euclid ~13.7%, u128 `%` in `Fp::mul` ~9%):

1. `net.rs`: the net cache's SipHash replaced by a small multiplicative
   `IndexHash` mixer (hash quality affects lookup speed only).
2. `field.rs` `Fp::mul`: u64 remainder fast path when p < 2^32 (product of
   two residues exact in u64); u128 fallback kept.
3. `field.rs` `inv_mod`: i64 extended-Euclid fast path for m < 2^32
   (hardware division replaces `__divti3`); i128 path kept.

Not taken (count-changing, recorded as future candidates): precomputing the
line evaluator's per-step inverse; hoisting `mono` powers.

## Equivalence gate

- Both frozen ledgers byte-identical between arms (all four instances, both
  paths).
- Standalone suite: 17 passed, 0 failed, 2 ignored.
- `inv_mod` differential sweep: 3,709,481,137 cases, 0 disagreements.
- Probe output pin: order=r and log=k asserted every iteration; identical
  sink across all probe runs.
- `cargo test --release --lib`: see report.

## Measurement

§10 protocol: A/A 5 rounds (10 runs), interleaved ABAB 7 rounds (14 runs),
canonical wall-clock test 3 interleaved rounds (6 runs), all under
`tools/isolated_bench.py run --cpus 4,36 --max-other-cpu 22 --settle 3
--max-psi 8` on the shared Threadripper PRO 9975WX. Machine carried
~16-17 CPUs of other-session background load during the stage; the preflight
budget was calibrated to that baseline and every run's conditions are
recorded. Counted units are the metric (byte-identical between arms); wall
time is a practicality note. Hardware class: Linux x86-64 (AMD Zen 4),
not Arm64/GPU/FPGA. `[pcc:unverified]`

benchrec record: `benchmarks/records/20261218T0156Z-enl-f8191-tune-ab.json`.