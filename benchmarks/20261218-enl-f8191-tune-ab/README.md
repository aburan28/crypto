# elliptic-net L½ fast-path tuning, frozen-baseline isolated A/B (2026-12-18)

Profile-guided tuning of `src/cryptanalysis/elliptic_net_lhalf` (PR #8568),
measured per AGENTS.md §10 against the frozen baseline of the same module:

- arm base = unmodified commit `b239b0aa86` (`enl_base` binary sha256
  `92ba4420…`, `probe_fast_base` sha256 `7de07d88…`)
- arm tuned = commit `9ee3aa765c` (`elliptic_net_lhalf: profile-guided
  fast-path tuning, counts unchanged`): three count-preserving levers from
  the real fast-path perf profile (SipHash net-cache key hashing ~34%,
  `__divti3` i128 Euclid ~13.7%, u128 `%` in `Fp::mul` ~9%): a multiplicative
  `IndexHash` cache hasher, a u64-remainder `Fp::mul` fast path for
  p < 2^32, and an i64 extended-Euclid `inv_mod` fast path for m < 2^32.

Pre-rebase commit hashes are frozen in this record as written and are kept
there; the branch was rebased and then merged with `origin/main`
(`fcdad00ed0`), so `141053512f` → `447c60d511` (closeout),
`9ee3aa765c` → `985cacb83f` (levers), `2cca737b8e` → `e879a66e71`
(session-log levers commit). Old commits remain resolvable on GitHub by SHA.

Workload: the frozen F₈₁₉₁ fast-path instance (`fast_tests::
fast_ledger_p8191`, r=4063, k=3141), 500 output-pinned iterations per run
(order=r and log=k asserted every iteration; sink = 0 in all 24 probe runs),
plus the canonical `fast_ledger_wall_clock` test. Under
`tools/isolated_bench.py run --wait --cpus 4,36 --max-other-cpu 22
--settle 3 --max-psi 8` on the shared Threadripper PRO 9975WX (host carried
~16–17 CPUs of other-session background load; the threshold is calibrated
to that baseline and the per-run conditions are in the record): 5 A/A
rounds (n=10), 7 interleaved ABAB rounds, base first (n=14), 3
wall-clock rounds (n=6): 30/30 runs exit 0, 2/30 runs flagged contended by
the harness; no contended run is pooled with an uncontended one.

Results (Linux x86-64 Threadripper PRO 9975WX; full tables in the report):

| metric | base | tuned |
|---|---|---|
| probe ms/iter, median of per-round ABAB ratios | 2.3868 | 1.1169 (2.176× median of ratios; clean rounds 2.090×–2.213×; round 7 base a wall-stall outlier, excluded from the spread) |
| wall-clock fast path, F₈₁₉₁ (median of 3 interleaved rounds) | 2.289 ms | 1.055 ms |
| wall-clock fast path, F₄₇ toy | 0.054 ms | 0.023 ms |
| wall-clock fast path, F₁₂₂₈₉ | 1.224 ms | 0.586 ms |
| wall-clock merged path, F₈₁₉₁ | 0.794838 s | 0.415863 s |

Equivalence gate: frozen ledger tables byte-identical between arms (F₄₇
r=49/r=59, F₈₁₉₁, F₁₂₂₈₉ — all four instances, both paths); full
standalone suite 17 passed, 0 failed; `inv_mod` differential sweep
3,709,481,137 cases, 0 disagreements.

- [Measurement report](report.pdf) — report, A/A + ABAB tables, wall-clock
  table, chart
- [Chart](chart.svg) (`chart.png` / `chart.pdf` renders and `chart-data.csv`
  alongside; matplotlib generator `make_chart.py` in the study directory)
- [Study and raw evidence](../../research/elliptic_net_lhalf_sphere_tune_rust_20261218/)
  (report, host manifest, ledgers, perf capture; store-managed raw run tree
  `evidence/ab_runs.tar.xz`, sha256 `61faf9f1…a89bf`, manifest in the
  study's `evidence/.artifacts.json`)
- Benchmark record:
  `../records/20261218T0156Z-enl-f8191-tune-ab.json`

Classification: engineering throughput on the ECDLP fast-path track; wall
time is a practicality note, the counted ledger units are the metric (and
are pinned identical). This entry is outside admitted performance results:
component tuning of the search kernel, no matched ECDLP baseline, no
scaling claim, no independent replay yet. `[pcc:unverified]`
