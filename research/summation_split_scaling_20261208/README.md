# Rust split-domain scaling replay

## Reproduce from source

From the repository root on Linux, run this with Bash, a current Rust compiler and GNU coreutils. Choose a new absolute directory. The replay refuses to overwrite an earlier run.

```sh
research/summation_split_scaling_20261208/replay-source.sh "/tmp/s4-replay-$$"
```

The command builds the existing Rust differential checker, algebraic checker and operation counter. It checks [the original source manifest](source-scaled.sha256) and [the frozen CSVs](replay-inputs.sha256), builds with overflow checks and enforces 512 MiB of virtual memory and 120 seconds per check. The timeout is a safety limit. The only performance metric is the operation count. The output directory retains the generated Rust, compiler version, hashes, logs, exit statuses and CSVs.

[`extract_helpers.rs`](extract_helpers.rs) reads the repository's primality, inverse, ordering, Barrett arithmetic and normalization definitions directly. The script pins the assembled Rust by SHA-256 before linking it. It replaces the inactive visitor and JV accounting observers with empty functions and treats accounting overflow as fatal. The active grid and interpolation counters come from the unchanged [instrumenter](instrument.rs). This standalone build covers the numerical paths used here. It does not exercise the full crate's accounting sessions or replace the F4 integration tests.

The [local replay receipt](reports/run-20261212T0208Z/receipt.txt) records 12 matching basis comparisons, two complete grid checks, a rejected mutation and six identical operation-count rows. Its script hash refers to revision `f7dc1a8096`, before the additional formula check described below. [pcc:unverified]

## Inputs and baseline

This producer-written differential replay uses two deterministic S4 systems on the curve `y²=x³+x+1`. For each field 65519 and 4294967291 and width 11, 32, 64, 96, 128, or 160, it generates distinct curve points from the fixed Rust SplitMix64 seed and plants a target from their elliptic sum. The ordered x-coordinate domain is shared across all three variables. The full specification is in `generator.rs`.

`baseline.rs` is the original split-domain implementation with its test module omitted, its grid cap changed to 4,200,000, and its point cap to 600. `examples/split_domain_scaling_check.rs` compares its complete result to the current source module using `Limits::scaled()`; for grids above 200,000 cells it also verifies that the default entry point refuses. The checker links the same field and normalization helpers to both arms. These inputs were previously explored and are not a holdout. [pcc:unverified]

Freeze hashes for the checker, both modules, generator, binary, and cached helper before replay. Execute with overflow checks, one Rayon thread, a 512 MiB virtual-memory cap and a 120-second timeout. Preserve output and exit status; any mismatch or unexpected refusal invalidates the replay. This is a correctness comparison, not a timing benchmark.

The original December 8 run used a prebuilt helper library with unknown source provenance. The source replay above removes that dependency. A separate [library run](https://github.com/isogeny-labs/crypto/actions/runs/48149014369) built revision `8a46299ca7` and passed all seven scaled-module tests. The overall suite had 8,539 passes, 11 failures and 172 ignored tests. The causes of those failures remain unverified. [pcc:unverified]

## Opting in

The original `split_domain::basis` and its limits remain unchanged because a sealed historical benchmark records that module's exact source. The separate `split_domain_scaled` module retains the same default bounds and lets callers explicitly request the larger resource envelope:

```rust
use crypto_lib::cryptanalysis::f4_fp::split_domain_scaled::{basis_with_limits, Limits};
let (basis, points) = basis_with_limits(&polynomial, &domains, p, Limits::scaled())?;
```

The scaled preset is bounded at 4,200,000 cells per grid or intermediate tensor and 600 solution points. Larger inputs still return an error. The dense symmetry path checks the full coefficient tensor and requires three identical ordered domains, degree shape `[5,5,5]`, at least 100 nonzero coefficients, and width at least 32; all other inputs use the general path. The zero-factor skip applies to interpolation independently of the grid path. The preset can require substantially more memory and work than the default.

The `ic_semaev_gb` example exposes the preset with `SEMAEV_SPLIT_DOMAIN=scaled`. Other values of `SEMAEV_SPLIT_DOMAIN` retain the original behavior.

## Local replay and algebraic checks

The source-module unit run passed seven tests, including direct u128 grid checks, a symmetry-versus-general complete-basis check, default and scaled boundary cases, and comparisons with F4 on small systems. The first attempt under the 512 MiB cap failed because Rayon could not initialize its default thread pool; setting `RAYON_NUM_THREADS=1` passed. Both logs are retained.

The fixed 12-case differential replay matched every complete basis with the baseline. At width 160 it covered 4,096,000 cells and 528 or 6 solutions. The independent producer-written checker used polynomial reductions, monicity and reducedness checks, Buchberger S-pairs, and a separate u128 grid scan of all cells. All 78 S-pairs for the 528-point case and all three S-pairs for the six-point case reduced to zero. A deliberately changed nonleading coefficient failed the Buchberger check. [pcc:unverified]

To repeat the historical run including its seven unit tests, provide the exact cached helper and its dependency tree. The source replay above needs neither.

```sh
research/summation_split_scaling_20261208/reproduce.sh \
  /absolute/path/to/libcrypto_lib.rlib /absolute/path/to/native-libraries \
  /absolute/path/to/new/output-directory /absolute/path/to/dependency/build [...]
```

The script checks `source-scaled.sha256` and the fixed helper hash, compiles Rust with overflow checks, runs the seven unit tests, checks the 12 complete bases, replays the algebraic and mutation checks, and compares instrumented operation counts. It preserves the outputs and binary hashes. `results/reproduction/` records one successful local rerun. Full Cargo compilation was not performed in this local replay. The earlier `source.sha256` is retained unchanged as raw evidence for the first registered run, before the production module was moved; the implementation bytes themselves are identical.

## Operation accounting

`instrument.rs` adds counters to copies of the production solver and the baseline with larger caps. `count.rs` compares complete bases and counts grid multiplications, additions and remainders, including coefficient loading and powers. It computes interpolation charges from cell updates and pivot lengths. This partial accounting excludes branches, memory, primality, inversion, matrix construction and output. [pcc:unverified]

The final step runs [`check_counts.rs`](check_counts.rs). It reconstructs the grid columns without calling either solver. For width `w`, the baseline contracts `25w + 5w² + w³` output cells with five products each. The candidate forms coefficients for `w(w+1)/2` pairs and uses four Horner steps on each of `w(w+1)(w+2)/6` triples. The checker reads the coefficient support from the fixed generator. It also sums pivot lengths, checks the bounds on saved cells and recomputes the interpolation totals using the measured update counts. The candidate's exact number of skipped cells still comes from instrumentation. The command writes the six comparisons to `accounting.txt` and prints them.

| field | width | cells | points | baseline grid operations | candidate grid operations | baseline elimination operations | candidate elimination operations |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 65519 | 64 | 262144 | 30 | 3128634 | 1876922 | 69030 | 56930 |
| 65519 | 128 | 2097152 | 282 | 24009082 | 10266234 | 48423630 | 34687422 |
| 65519 | 160 | 4096000 | 528 | 46513050 | 18213850 | 309157200 | 208548796 |
| 4294967291 | 64 | 262144 | 6 | 4265530 | 1876922 | 858 | 750 |
| 4294967291 | 128 | 2097152 | 6 | 32738170 | 10266234 | 858 | 750 |
| 4294967291 | 160 | 4096000 | 6 | 63425050 | 18213850 | 858 | 750 |

For the 528-point case, the grid charge is 60.84% lower and the interpolation charge is 32.54% lower. Each percentage is `100 × (baseline − candidate) / baseline` for that stage. The [counter protocol](count-protocol.txt) charges two operations for a pivot scaling and four for a cell update, counting a modular subtraction as one subtraction and one remainder. Both replays were written by the producer. Independent review is outstanding. [pcc:unverified]

`chart.rs` renders the same `results/count.csv` to SVG, PNG, and PDF using Cairo. For systems with the Cairo development library, build it with `rustc --edition=2021 -C opt-level=2 research/summation_split_scaling_20261208/chart.rs -lcairo -o /tmp/split-scale-chart` and run `/tmp/split-scale-chart research/summation_split_scaling_20261208/results/count.csv /absolute/output/directory`.

A local compatibility check also compiled `ic_semaev_gb.rs` against a small shim exposing the new source module and the cached helper crate. `SEMAEV_SPLIT_DOMAIN=1` and `SEMAEV_SPLIT_DOMAIN=scaled` produced identical non-timing summaries for the `k=6` example; both reported the 20 planted four-sum checks passing and one solution in each domain family. The [default](results/semaev-default-summary.txt) and [scaled](results/semaev-scaled-summary.txt) summaries are retained. This shim is not a complete source-built production crate. [pcc:unverified]
