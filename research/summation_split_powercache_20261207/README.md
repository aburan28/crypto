# Rust interpolation power-cache experiment

The candidate caches powers of each coordinate while constructing the
interpolation matrix for the split-domain solver. The baseline is the current
optimized split-domain library function. The experimental copy and the paired
runner are isolated from production until a correctness and cost comparison
supports a change. The baseline is compiled in the library and the candidate
in the example, so compilation and code placement may affect the result.

## Frozen panel and comparison

The 20-system panel is fixed before its first solver replay and profile. It
uses the five prime fields 4099, 8191, 65519, 2147483647 and 4294967291,
with domain widths 4, 6, 8 and 11, one seed for each cell, and S4 inputs
generated from the curve `y² = x³ + x + 1`. The Rust generator checks a
nondegenerate planted relation. The public seed for a cell is the unsigned
big-endian integer in the first eight bytes of SHA-256 over the exact ASCII
string, without a newline,
`split-domain-powercache-confirm-v1|master=26c7d15a08e493bf|prime=P|width=W|replicate=0|stream=fixture`.
P and W are decimal. SplitMix64 and the remaining generation details are in
`generate.rs`; `manifest.rs` produces the complete seed table.

| File | SHA-256 |
| --- | --- |
| `manifest.rs` | `7bd63ee33b845f4e58c0c276876b2e1c1b8670fd8987013d0750eb04a09f88fe` |
| `seeds.tsv` | `bb0a0b545094255be0a4c82751629cb07c458bb5c0acd83656b9abb6ba563d71` |
| `generate.rs` | `915f38dab242d1ad3bd0aad32ec9fb144298051505df271c41f15628e815a884` |
| `fixtures.tsv` | `5a2794b97a56036d8935fd3d5f845168d076a6e618b9c718ccdf7e6f01cbdc7d` |
| `powercache.rs` | `2b8899a9727738c55c0d09979b5d9c1cc4c85b530775ff4980328fb628584a10` |
| `examples/split_domain_powercache_bench.rs` | `6ab563bb736461369b06219cb38fecbfe0d28cccc02d1921d5a720d138ff8c81` |

The initial local profiling binary is SHA-256
`36392eefc922128663f4b1dfd91ddcb65755d858b48aa0e37855cf8103e3dca0`.
It was built with rustc 1.100.1, `-C opt-level=3`, and a prebuilt production
library with SHA-256
`ad35fa4cc0a5e1bd31bf2a3759ef57cf3261c4bdbcb1a5c049b50d52c634f22a`.
The prebuilt library's complete source revision has not been independently
pinned. Any observation from this binary is exploratory; a clean source build
and independent review are required before integrating the candidate.

First run `--verify-only fixtures.tsv`, which compares complete bases for each
input. Then use Callgrind 3.26.0 with collection initially disabled and toggle
collection at `*split_domain::basis`, `*powercache::basis`, and a repeat of
`*split_domain::basis`, in that order. Each run uses `9 fixtures.tsv`, one
precheck and ten calls per arm per case; the runner compares full outputs on
every call and emits a basis digest. Count function-inclusive `Ir` only. The
baseline A/A totals and all per-case digests must match; a mismatch invalidates
the comparison. Retain each raw profile, every CSV and log, command, host and
hash under a benchmark record. The single-thread process uses
`RAYON_NUM_THREADS=1`.

The panel is one input per field/width cell, not a broad workload distribution.
Instruction counts do not establish a wall-clock or end-to-end solve speedup.
If the host is contended, the runner's clock columns are invalid for timing.
An isolated, paired wall-time experiment with A/A controls would be separate.

## Local instruction screen

The [run report](reports/run-20261207T2252Z/report.pdf) and its adjacent raw
files preserve the completed comparison. The baseline, candidate and baseline
repeat recorded 74,884,376, 75,636,314 and 74,884,376 instructions. The
candidate count was 1.004% higher; the candidate was not integrated. All
20 complete basis digests matched, and the producer-written Rust verifier
checked sample coverage, fixture identity and the repeated baseline count.
This observation has not received an independent signed replay and does not
establish a wall-time comparison. `[pcc:unverified]`

Recheck the saved files from the repository root with:

```sh
rustc --edition=2021 -O research/summation_split_powercache_20261207/reports/run-20261207T2252Z/verify.rs -o /tmp/powercache-ir-verify
/tmp/powercache-ir-verify research/summation_split_powercache_20261207/reports/run-20261207T2252Z research/summation_split_powercache_20261207/fixtures.tsv
```

## Same-crate follow-up protocol

The first screen compiled the baseline in a prebuilt library and the candidate
in an example. To probe that compilation-boundary limitation, the follow-up
compiles a byte-identical copy of the current baseline and the power-cache
candidate as sibling modules in one Rust example, sharing the same library
helpers. `samecrate-baseline.rs` is copied from commit
`4031a420f8b550ff6f977ff1efb91c85d40ebaa8` and has SHA-256
`4330151c1626eec5170485e559bf5a3e83d9226b98da1f7dda5b2647aced22d1`;
the follow-up example has SHA-256
`61d0d123e159cee7795a3f26e1f497ab8f5df9c88d65a3be8025e1387f549a4b`.
Its release-profile binary has SHA-256
`80b7d6fba6df075123e9ade8cba3bda35e4c125e123af2f15c4d94de48689e07`.
It links the same hash-pinned prebuilt helper library described above.

This is a post-hoc control on the same 20 systems, already inspected in the
first screen. It is not a new holdout. The analysis will compare the baseline,
candidate and repeated baseline with Callgrind `Ir` toggles
`*baseline::basis`, `*powercache::basis`, and `*baseline::basis`, using the
same 220 calls per arm and complete-result comparisons. Record each command,
raw profile, input and output digest. A changed basis or repeated-baseline
count invalidates the comparison. The host remains contended, so no wall-time
claim follows. Even sibling modules may differ in code generation or layout;
this control narrows a specific concern and does not certify a general result.

The [same-crate control](reports/run-20261207T2258Z-samecrate/report.pdf)
recorded 74,656,775 baseline, 75,533,673 candidate and 74,656,775 repeated
baseline instructions. The candidate count was 1.175% higher on these same
inputs. All full basis digests matched. This post-hoc producer-checked
observation is not independently reviewed and does not establish a wall-time
result. The candidate remains unintegrated. `[pcc:unverified]`

Recheck the saved control with:

```sh
rustc --edition=2021 -O research/summation_split_powercache_20261207/reports/run-20261207T2258Z-samecrate/verify.rs -o /tmp/powercache-samecrate-ir-verify
/tmp/powercache-samecrate-ir-verify research/summation_split_powercache_20261207/reports/run-20261207T2258Z-samecrate research/summation_split_powercache_20261207/fixtures.tsv
```
