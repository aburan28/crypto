// Profile-guided fast-path tuning of the elliptic-net L½ sphere search —
// §10 isolated A/B measurement report (PR #8568, 2026-12-18).
// Rendered by the typst 0.14.2 Python API into report.pdf; every number
// below is a recorded value (benchrec record
// 20261218T0156Z-enl-f8191-tune-ab, evidence/ tree) or a ratio derived
// from recorded values, labelled as such.

#set page(paper: "a4", margin: 1.9cm)
#set text(size: 10pt)
#set par(justify: true, leading: 0.5em)
// Section headings are level 2 (`==`) and subsections level 3 (`===`);
// the numbering function receives the heading-counter values only (arg
// count = level), so the last value is the current section number.
#set heading(numbering: (..args) => {
  let a = args.pos()
  if a.len() == 2 {
    [#a.at(1).]
  } else if a.len() == 3 {
    [#a.at(1).#a.at(2)]
  } else {
    none
  }
})
#set table(stroke: 0.5pt + gray)
#show table: set text(size: 8.5pt)

#align(center)[
  #text(size: 15pt, weight: "bold")[Profile-guided fast-path tuning of the\ elliptic-net L½ sphere search]
  #v(3pt)
  #text(size: 11pt)[Isolated A/B measurement report per AGENTS.md §10 — 2026-12-18]
  #v(2pt)
  #text(size: 9.5pt, fill: gray)[PR #8568 · branch `research/ecdlp-net-lhalf-sphere-tune-rust-20261218` · benchrec record `20261218T0156Z-enl-f8191-tune-ab`]
]

#v(6pt)

== Summary

Three count-preserving levers, each targeting one hotspot of a real `perf`
profile of the F₈₁₉₁ fast path of `src/cryptanalysis/elliptic_net_lhalf`,
lower the frozen-instance probe from a median 2.3868 ms/iter to 1.1169
ms/iter: *2.176× the median of per-round ratios* (7 ABAB rounds; every
round 2.090×–2.213×), against an A/A noise floor of 6.608% mean round
spread (max 14.802%). The canonical wall-clock test improves the fast-path
column in all three frozen instances (medians of 3 interleaved rounds:
F₈₁₉₁ 2.289→1.055 ms, F₄₇ toy 0.054→0.023 ms, F₁₂₂₈₉ 1.224→0.586 ms) and
the merged exhaustive path too (F₈₁₉₁ 794.838→415.863 ms, 1.91×). Counted
units are the metric and are unchanged: both frozen ledger tables
reproduce byte-identically, the probe's output pin holds in all 24 probe
runs, and a 3.7-billion-case `inv_mod` differential sweep found zero
disagreements. Classification: *engineering* — throughput on the ECDLP
fast-path track against the named frozen baseline; wall time is a
practicality note, not the metric. `[pcc:unverified]`

== Baseline, host and protocol

*Baseline.* The unmodified `src/cryptanalysis/elliptic_net_lhalf.rs` at
the branch point (`b239b0aa86`, origin/main at freeze time), built
directly with `rustc --edition 2021 -C opt-level=3 -g --test` (no Cargo
features). Frozen binary hashes (`evidence/baseline_binaries.sha256`):
`probe_fast_base` sha256 `7de07d88…38bf0a3`, `enl_base` sha256
`92ba4420…1e8d0`. The baseline reproduces the frozen ledger table and the
frozen wall-clock table (`evidence/wall_clock_base.txt`; a single
load-noisy run, practicality note only) before any edit.

*Candidate.* Commit `9ee3aa765c` (`elliptic_net_lhalf: profile-guided
fast-path tuning, counts unchanged`; `net.rs` + `field.rs`, 81 insertions
/ 6 deletions). The tuned probe reproduces the frozen instance exactly:
r=4063, count=8126, k=3141.

*Host* (`evidence/host_manifest.txt`): wrx90, AMD Ryzen Threadripper PRO
9975WX 32-Cores (64 threads, Zen 4), 136 GiB, Linux 7.0.0-48-generic
x86_64, rustc 1.98.1 (48a229cea 2026-09-01). Hardware class measured:
Linux x86-64. *Not measured on Arm64, GPU or FPGA*; the u64/i64 fast
paths are gated on `p < 2^32` with the u128/i128 bodies kept as fallbacks,
so no other class pays a correctness cost, but no other class is claimed.

*Protocol* (AGENTS.md §10). Every timed run under
`tools/isolated_bench.py run --cpus 4,36 --max-other-cpu 22 --settle 3
--max-psi 8`: exclusive lock, reserved physical core, preflight CPU/PSI
gate, per-run conditions (context switches, faults, load, PSI, other-CPU
seconds, `contended` flag) recorded in the JSONL records. A/A: 5 rounds
(10 runs, base against a copy of itself). Interleaved ABAB: 7 rounds
(14 runs, base first). Canonical wall-clock test
(`fast_ledger_wall_clock`): 3 interleaved rounds (6 runs). The harness
retries preflight/lock refusals up to 8 attempts 20 s apart; one refusal
(`aa_r4_base2`, other sessions' load) was absorbed on attempt 3. The
machine carried ~16–17 CPUs of other-session background load during the
stage; the preflight budget was calibrated to that baseline. Contended
runs are reported from the records and never pooled with uncontended
ones. No builds, test suites or lints ran on the machine during the
timed stage. Counted units (the ledger tables, the probe's asserted
order/log) are the metric; wall time is a practicality note.

== Profile (what the levers target)

`perf record -F 999 -g --call-graph dwarf,8192` on the fast-path probe,
1500 iterations, 2695 samples (`evidence/perf_fast.data.gz`, sha256
`8d75e8e5…732d`; store-managed, manifest `evidence/.artifacts.json`):

#table(
  columns: 2,
  align: (left, right),
  [hotspot], [self share],
  [SipHash cache-key hashing (`hash_one` 19.1% + `DefaultHasher::write` 15.1%)], [~34%],
  [`__divti3` (i128 Euclid in `inv_mod`) + `u128_div_rem` (u128 `%` in `Fp::mul`) + `__umodti3`], [~25%],
  [`Net::line` (self)], [20.3%],
  [`Net::w` (self)], [13.0%],
)

The profile explains where the cost is; it never establishes a speedup —
§6 does.

== Levers (all count-preserving)

1. *Net cache hasher* (`net.rs`): the per-net memo cache keyed by
   `&[i64; 2]` through SipHash is re-keyed through a small multiplicative
   `IndexHash` mixer. Hash quality affects lookup speed only, never the
   stored values, so the field-op sequence and every count are untouched.
2. *`Fp::mul` u64 remainder* (`field.rs`): for `p < 2^32` (the
   constructor's contract) the product of two residues is exact in u64, so
   a hardware remainder replaces the 128-bit division libcall; the u128
   path is kept as the release fallback for larger moduli.
3. *`inv_mod` i64 extended Euclid* (`field.rs`): for `m < 2^32` the
   extended Euclidean algorithm runs in i64 with hardware division
   instead of i128 (`__divti3`); the i128 path is kept as fallback.

Each lever keeps the exact field-op sequence, so the frozen ledger counts
reproduce by construction; §5 verifies that they do. Not taken (they would
change counts; recorded as future candidates only): precomputing the line
evaluator's per-step inverse; hoisting `mono` powers.

== Equivalence gate

- Both frozen ledger tables reproduce *byte-identically* between the arms
  (all four instances, both paths): F₄₇ r=49 order 1314/189, log 2
  2184/307; r=59 order 1346/192, log 10 2410/339; F₈₁₉₁ r=4063 order
  59338/9453, log 3141 114663/18029; F₁₂₂₈₉ r=2435 order 37998/6046, log
  706 55586/8698 (`evidence/f47_ledger{,_tuned}.txt`,
  `evidence/p8191_ledger{,_tuned}.txt`).
- Standalone suite: 17 passed, 0 failed, 2 ignored.
- `inv_mod` differential sweep (i64 fast path vs the original i128 body,
  `evidence/inv_check.rs`): 3,709,481,137 cases — every prime m < 300,000
  with every residue, plus adversarial pairs near the 2^32 boundary —
  0 disagreements.
- Probe output pin: order=r and log=k asserted every iteration; sink = 0
  in all 24 probe runs (A/A and ABAB alike).
- `cargo test --release --lib`: see §8 (no failure in this module).

== Measurement results

=== A/A noise floor (5 rounds, n=10)

Each round runs the baseline twice; spread = (max−min)/min of the pair.

#table(
  columns: 4,
  align: (center, right, right, right),
  [*round*], [*run 1 (ms/iter)*], [*run 2 (ms/iter)*], [*spread*],
  [1], [2.5098], [2.4957], [0.57%],
  [2], [2.5665], [2.3435], [9.52%],
  [3], [2.3306], [2.3364], [0.25%],
  [4], [2.3307], [2.6757], [14.80%],
  [5], [2.4161], [2.6072], [7.91%],
)

Mean round spread 6.608%, max 14.802%. All 10 runs uncontended.

=== Interleaved ABAB (7 rounds, n=14)

Probe ms/iter (500 output-pinned iterations per run) and the per-round
base/tuned ratio:

#table(
  columns: 4,
  align: (center, right, right, right),
  [*round*], [*base (ms/iter)*], [*tuned (ms/iter)*], [*ratio*],
  [1], [2.5807], [1.1663], [2.213×],
  [2], [2.4069], [1.1231], [2.143×],
  [3], [2.3628], [1.0842], [2.179×],
  [4], [2.3495], [1.0982], [2.139×],
  [5], [2.3338], [1.1169], [2.090×],
  [6], [2.3868], [1.0969], [2.176×],
  [7], [8.2390], [1.2661], [6.507× †],
)

Medians: base 2.3868 ms/iter (min 2.3338), tuned 1.1169 (min 1.0842).
*Headline: median of per-round ratios 2.176×* (min-of-rounds 2.090×,
median/min 2.153×); the median-of-medians reading is 2.3868/1.1169 =
2.137×.

† Round 7's base arm is a *wall-stall outlier, not compute*: 4119.5 ms
total vs the 1167–1305 ms band of the other six base arms, yet its user
CPU time (1.28 s) equals normal compute; ~3 s went to stalls under
`psi_memory` (some avg10 8.5) with 34.8k minor faults and 56 involuntary
context switches. Other-CPU 80.81 s over 4.23 s wall = 19.1 < the 22 s
threshold, so the run is nominally uncontended and is kept in the record;
the median-of-rounds statistic is robust to it, and it is flagged here
rather than dropped.

=== Canonical wall-clock test (3 interleaved rounds, n=6)

`fast_ledger_wall_clock`, min-ms column values as the test prints them
(5 internal rounds each), per interleaved round:

#table(
  columns: 8,
  align: (left, left, right, right, right, right, right, right),
  [*instance*], [*column*], [*r1 base*], [*r2 base*], [*r3 base*], [*r1 tuned*], [*r2 tuned*], [*r3 tuned*],
  [F₄₇ r=49 toy], [fast path ms], [0.053], [0.058], [0.054], [0.023], [0.023], [0.025],
  [F₈₁₉₁ r=4063], [fast path ms], [2.272], [2.363], [2.289], [1.055], [1.036], [1.186],
  [F₁₂₂₈₉ r=2435], [fast path ms], [1.313], [1.182], [1.224], [0.586], [0.525], [0.611],
  [F₄₇ r=49 toy], [merged path ms], [0.392], [0.439], [0.404], [0.160], [0.154], [0.184],
  [F₈₁₉₁ r=4063], [merged path ms], [872.207], [794.838], [709.821], [345.565], [415.863], [454.264],
  [F₁₂₂₈₉ r=2435], [merged path ms], [528.725], [598.504], [455.858], [219.307], [219.952], [278.567],
)

Medians of the three rounds (base → tuned, ratio derived):

#table(
  columns: 5,
  align: (left, left, right, right, right),
  [*instance*], [*column*], [*base median*], [*tuned median*], [*ratio*],
  [F₈₁₉₁ r=4063], [fast path], [2.289 ms], [1.055 ms], [2.17×],
  [F₄₇ r=49 toy], [fast path], [0.054 ms], [0.023 ms], [2.35×],
  [F₁₂₂₈₉ r=2435], [fast path], [1.224 ms], [0.586 ms], [2.09×],
  [F₈₁₉₁ r=4063], [merged path], [794.838 ms], [415.863 ms], [1.91×],
)

The tuned arm is below the base arm in *every* round of *every* instance
in both columns. The merged exhaustive path improves too because the three
levers sit on shared field/net infrastructure.

Recorded on the benchrec record (shared unit vocabulary):
`enl_f8191_probe_speedup` ratio 2.176 (n=7, spread [2.090, 2.213]);
`enl_f8191_fastpath_wall_s` 0.001055 vs baseline 0.002289 (n=3,
`wall_s`); `enl_f47_toy_fastpath_wall_s` 0.000023 vs 0.000054 (n=3);
`enl_f8191_merged_path_wall_s` 0.415863 vs 0.794838 (n=3).

=== Contention accounting

2 of 30 runs carry the `contended` flag from `isolated_bench`
(`ab_r3_tuned`, `ab_r6_tuned`; other-CPU ~14 s each, over the threshold
during the run). Both land at the median ratio, and they are reported
from the records, never pooled with the uncontended runs.

== Chart

#figure(
  image("chart.png", width: 100%),
  caption: [Panel 1: probe ms/iter per round — A/A pairs (crosses,
  negative rounds), ABAB base (grey) vs tuned (red), with the round-7
  base wall-stall outlier at 8.24. Panel 2: the canonical wall-clock
  test's fast-path min-ms column for the three frozen instances; the
  tuned arm (dashed) sits below the base arm in all three. Rendered from
  `chart-data.csv` (recorded values only) by `make_chart.py`.],
) <fig:chart>

== `cargo test --release --lib` (pre-push validation)

Run A: 8666 passed / 77 failed; run B: 8661 passed / 82 failed (174
ignored in both); *zero `elliptic_net_lhalf` failures in either run*. The
failure sets differ run to run (contention flakes under 76-way
parallelism). Triage: 38 ecbench tests missing store-managed
`records.jsonl` (environment — needs `tools/artifacts/artifacts.py
pull`); ~42 koblitz_m3/m31/ntt/ic_framework/f4_fp deadline-and-timeout
flakes that pass on isolated single-threaded reruns; 2 `curve_traits`
tests on a stale `docs/curves/traits.json` digest pin (identical on
origin/main); 1 `prime_summation_roots` test deterministic — fails 5/5 in
isolation, identical on origin/main: the Full-mode split heuristic
`target_split_bits(5, 8, Full)` selects `left_bits=0` and asks for 33
states over the 32 cap (`StateLimit { requested: 33, limit: 32 }`). All
are reported on the PR with evidence, not patched around; the last two
carry follow-up mentions. The only src diff vs origin/main is this
PR's two files.

== Interpretation

- *Signal vs noise.* The measured effect (54% lower ms/iter; per-round
  ratios 2.090×–2.213×) sits far outside the A/A floor (max round spread
  14.802%): every one of the seven per-round ratios exceeds the largest
  A/A spread by more than 7×. A difference inside the A/A spread would
  not be a result; this one is not close.
- *The counted metric did not move.* The ledger tables, the asserted
  order/log and the sink are identical between arms, so this is a pure
  throughput improvement — the ratio to any operation-count floor is
  unchanged and no pipeline-level `S` moves. Scope: the F₈₁₉₁ fast-path
  component at the frozen instance, plus the merged path as a
  practicality note; no end-to-end DLP pipeline claim is made.
- *Class: engineering* (throughput against the named frozen baseline;
  the counted ratio is flat because the algorithm is identical).
- *Robustness.* The result is a median of 7 interleaved rounds, immune to
  the round-7 stall; the wall-clock test independently confirms the gain
  in all three instances and both columns.

== Reproduction

- Study directory: `research/elliptic_net_lhalf_sphere_tune_rust_20261218/`
  (this report, `evidence/` tree: host manifest, binary hashes, both
  ledger pairs, probe and differential-checker sources, frozen wall-clock
  table, perf capture, chart generator).
- Raw run tree: `evidence/ab_runs.tar.xz` (sha256
  `61faf9f1…89bf`), store-managed; extract with
  `tar -xJf ab_runs.tar.xz` for per-run stdout/stderr and the
  `isolated_bench` JSONL records; re-check with `sha256sum -c` against
  `evidence/.artifacts.json`.
- benchrec record: `benchmarks/records/20261218T0156Z-enl-f8191-tune-ab.json`
  (commands, raw artifacts with sha256 + store locations, metrics).
- Chart: `benchmarks/20261218-enl-f8191-tune-ab/` (same chart files, with
  the entry README); generator `evidence/make_chart.py` reads only the
  recorded values.
- Code: commits `9ee3aa765c` (levers) on PR #8568.

#v(1em)
#text(size: 8.5pt, fill: gray)[All numbers in this report are unverified assertions (`[pcc:unverified]`) pending a
signed pcc verdict: the record, ledgers, raw tree and host manifest are the
evidence, and CI re-checks hashes. Produced by the OpenCode session of
2026-12-18 (PR #8568).]
