# S59 generic F4 storage replay

The historical workload is the `s59_registry` row in
[`pkm_nist_pm1_20261122`](../pkm_nist_pm1_20261122/run.sh).
It uses the prime 288230445959117953, the short Weierstrass coefficients
112459185902291534 and 225627685978838802, and a four-abscissa Kummer factor
base with multiplier 110602583370978702 and root of unity 183729905635147119.
The decomposition size is two. The native degree bound is 14, the solve budget
is 15 seconds per target, and the nonzero-entry cap is 1,000,000. These limits
apply identically to every arm. The panel adds depth-four S59 cases, with
independently seeded curves and targets, and the existing P-521 control. Each
pair uses a single Rayon worker and the same native fixture and target draws.

The two switches enable borrowing coefficients for shifts without tower
rewrites, and releasing unused coefficients before a symbolic batch is
collected. The branches are opt-in and can be tested individually. On a
promoted pivot with a nonunit leading coefficient, copy-on-write isolates
the normalization. A sparse coefficient vector or tower rewrite uses
the original product builder. The signature engine is outside this change.

## Build and replay

Use the same Rust toolchain, environment, release profile and feature flags
for both builds. Use separate checkouts and keep the baseline binary.

```sh
git worktree add --detach /tmp/s59-f4-baseline d73992506431d924af90b0b914cbb979a927b95b
git diff d73992506431d924af90b0b914cbb979a927b95b -- examples/pkm_tower_wide/wide.rs |
  git -C /tmp/s59-f4-baseline apply
(cd /tmp/s59-f4-baseline && cargo build --locked --release --example pkm_tower_pilot)
cargo build --locked --release --example pkm_tower_pilot
cc -O2 -Wall -Wextra research/s59_f4_storage_20261201/measure.c -o /tmp/s59-f4-measure
python3 research/s59_f4_storage_20261201/replay.py \
  --baseline /tmp/s59-f4-baseline/target/release/examples/pkm_tower_pilot \
  --candidate target/release/examples/pkm_tower_pilot \
  --measure /tmp/s59-f4-measure --split historical --out /tmp/s59-f4-historical
```

Use `--split development` for tuning and `--split held-out` after selecting
a candidate. Save `rustc -Vv`, Cargo profile and flags, the two source revisions,
and the complete output directory. The runner records the process high-water
RSS via Linux `wait4`, including worker allocations and any reuse preparation,
and monotonic wall time from before fork through process exit. A small native
launcher keeps the Python controller’s inherited RSS out of the measurement. Native trace
output includes construction, reduction and echelon times. Each cold process
builds one set of curve and factor-base data and solves one planted and one
random target, as in the historical replay. Each repeated process uses that
data across sixteen planted and sixteen random targets. The ABBA order retains
two independent baseline invocations per comparison, with all exit statuses,
native timeout flags and oracle outcomes.

## Evidence boundary

The wide pilot generates a Gröbner basis. Its existing verifier independently
enumerates unsigned decompositions and evaluates the input and basis with
BigUint arithmetic. The optional common benchmark harness intersects the
returned basis with the finite factor base, checks the original equations,
and accepts a signed relation only if the two lifted points sum to the
original target. It uses the planted target's original sign and a deterministic
square root for a random target, which the original workload stores as an
abscissa. Recovery evaluates pairs of factor-base entries, so its cost is
quadratic in the base size. Both arms use this same postprocessing patch.
The script records distinct signed relations per process and the rate
across its entire elapsed time. Use `--matrix-only` for a basis-only replay.

Any performance acceptance decision requires qualified runs with the frozen
baseline binary and the same measurement policy in both arms. The historical
result is a workload reference, and the replay code records fresh measurements.

## Independent S59 group reference

`reference.py` reconstructs the four recorded Kummer abscissae from `g` and
`zeta`, lifts them with integer modular arithmetic, and enumerates the
signed group sums. Its two [raw rows](reference.jsonl) give one distinct
relation for each possible sign of the planted target and zero for the
random target. This establishes the expected group outcomes of the archived
fixture. It measures no solver performance.

```sh
python3 research/s59_f4_storage_20261201/reference.py \
  research/pkm_nist_pm1_20261122/results/s59_registry.jsonl
```

## Candidate executable correctness

The release candidate was exercised on the archived S59 case, both
depth-four development cases, and the P-521 control with one Rayon worker.
The switches-off, borrow, support-only, and combined configurations
completed all 32 target attempts. In each configuration each planted input
gave one signed verified relation and each random input gave zero. Relation
keys, oracle results, solver step counts, maximum columns and nonzero
entries, and field multiply-add counts matched within every case. Every
reported signed relation also passed an independent integer group addition.
The [correctness records](candidate-correctness.jsonl) identify the tested
binary. This pass uses one candidate executable for all configurations and
qualifies correctness only. The held-out seeds remain reserved for the
frozen-baseline comparison.

## Residual row follow-up

The depth-four S59 traces showed up to 127 residual rows and 5,149 dense
reducer entries. For this follow-up, the fixture manifest, bounds, deadlines,
worker count, and group verification remain fixed. The new switches stay
opt-in while their performance is evaluated.

- `F4_TOWER_STREAM_S_ROWS=1` forms and scatters one S-row at a time, releasing
  its support and coefficients before forming the next row.
- `F4_TOWER_COMPACT_RESIDUES=1` stores exact field elements across the parallel
  to serial boundary when they are smaller than the backend's wide slots.
  A row with a nonzero coefficient at a newly installed pivot is lifted into
  a reusable wide buffer and reduced in the original pivot order.
  Other rows can be normalized directly in field elements.

Run the historical, development, and held-out splits with
`--study residual --rounds 5` in the command above. Compare the frozen
executable and a second pass with the candidate executable in both
`--baseline` and `--candidate`. The latter controls for executable layout
and isolates the optional changes. Both comparisons test the switches
individually before the combined configuration. The round count, CPU
affinity and switch values are recorded alongside the native outputs.

### Residual row follow-up results

All 98 paired cells agreed on native solver counters and signed relations.
There were 33,216 attempted targets and 16,608 relation-producing attempts,
with zero timeouts, resource failures, process failures, or independent
group-check failures. The workspace all-target and wide-variable Rust
checks passed. [Implementation and complete results](https://github.com/isogeny-labs/crypto/pull/6265)

On the 15-round confirmed S59 repeated-solve replay, both switches together
gave these local development observations [pcc:unverified].

| Control | Distinct verified relations/s | Maximum process RSS |
| --- | ---: | ---: |
| Frozen d7399250 executable | 6.42 → 6.09 (−5.1%) | 6,544 → 7,708 KiB |
| Same executable with switches off | 6.36 → 6.42 (+0.9%) | 7,708 → 7,676 KiB |

One slow control dominated the apparent gain in each initial five-round
panel. The full panels are retained. On the two fresh depth-four seeds,
streaming alone improved same-executable repeated throughput by 4.5% and
6.5%. Compact storage alone and the combined switches slowed both seeds.
Both switches stay opt-in. Neither experimental performance target was
established. [pcc:unverified]

In the confirmed case, sampled executable-code RSS was 4,460 KiB on the
frozen pilot, 5,396 KiB on the new pilot with switches off, and 5,372 KiB
with both enabled. On the new pilot, both switches lowered sampled heap
RSS from 476 to 464 KiB. The mapped code footprint dominated peak RSS at
this matrix size. [pcc:unverified]

The raw workspace archive is `s59-residual-replay.tar.gz`, SHA-256
`beedeef3ffac9688856ecd47590b0a9460a5ab61eaf3df828725dcbc5b7b4140`.
It contains the fixed manifest, the two fresh seeds, the per-process
records and stage traces, the complete control repeats, and the memory
mapping samples.

## Focused wide Fp64 pilot

Set `PKM_TOWER_WIDE_FP64_ONLY` at build time to retain only the existing wide
Fp64 solver in the pilot executable. Use `--builder wide --engine generic`
and a prime whose selected backend is Fp64. The focused executable rejects
other builders, engines and backends. Leave the environment variable unset
for the general pilot, including its P-521 and legacy u64 paths. The two builds
share the command parser, target generation, matrix solver and signed oracle.

Build and keep separate copies of both executable variants. The
`executable` replay comparison disables all optional solver switches.

```sh
env -u PKM_TOWER_WIDE_FP64_ONLY cargo build --locked --release --example pkm_tower_pilot
cp target/release/examples/pkm_tower_pilot /tmp/s59-general
PKM_TOWER_WIDE_FP64_ONLY=1 cargo build --locked --release --example pkm_tower_pilot
cp target/release/examples/pkm_tower_pilot /tmp/s59-fp64
cc -O2 -Wall -Wextra research/s59_f4_storage_20261201/measure.c -o /tmp/s59-measure
taskset -c 0 python3 research/s59_f4_storage_20261201/replay.py \
  --study executable --split historical --cases s59_registry --rounds 5 \
  --baseline /tmp/s59-general --candidate /tmp/s59-fp64 \
  --measure /tmp/s59-measure --out /tmp/s59-fp64-paired
```

The first comparison used a pinned build revision and identical dependencies.
On the confirmed S59 repeated solve, peak RSS was 7,572 KiB for the general
build and 2,652 KiB for the focused build, with identical signed relations
and solver counters. Relative to the original frozen executable, the focused
build used 59.4% less repeated-run peak RSS. These were local one-worker
measurements. [Footprint experiment](https://github.com/isogeny-labs/crypto/pull/6309) [pcc:unverified]

### Footprint confirmation

In the 15-round local replay against the frozen solver, the default focused
build used 62.6% less peak RSS cold and 58.6% less on repeated solves.
Cold pooled throughput rose 23.4% amid large control variation. Repeated
throughput fell 8.2%. With one codegen unit and streaming enabled, repeated
throughput rose 8.4% and peak RSS fell 59.9%. This configuration retained over
50% lower RSS on both fresh depth-four cases, with throughput increases of
10.1% and 2.5%. The local memory target was met. The sustained throughput
target remains open. [Complete result and settings](https://github.com/isogeny-labs/crypto/pull/6309) [pcc:unverified]

All 122 paired cells preserved solver counters and signed relation outcomes.
There were 45,616 timed attempts, 22,808 relation-producing attempts, and
zero timeouts, oversize exits, child failures, or independent group-check
failures. The general build also passed separate legacy u64 and P-521
comparisons. Two-worker scaling is recorded separately in #6309.

The raw workspace archive is `s59-pilot-footprint.tar.gz`, SHA-256
`d426a918d6b1a3b828907d86b43ce2ab28fb3fba722a0356a97dd052db095407`.
It contains the build and replay commands, source patch, full manifests and
timed outputs, native stage traces, and sampled Linux memory maps.

## Row-local reduction and single-worker dispatch

The row-local arm applies the triangular reducers directly to each S-row
after loading its free columns. Each row sees the same increasing column
IDs that it saw in the original block-wide sort. The serial arm runs the
existing stages on the calling thread when the Rayon pool has one worker.
Both arms use the same chunk boundaries and keep the parallel defaults.

The development panel uses the registry case and both existing depth-four
development cases. The original panel also retains the earlier held-out
cases. The two new depth-four seeds in
`reduction-validation.json` come from the first eight SHA-256 bytes of
`s59-row-local-reducers-v1/validation-1` and
`s59-row-local-reducers-v1/validation-2`, interpreted in big-endian order.
The manifest SHA-256 is
`5c1f178a32c5374663cbbef55cdd198f9a66f2bf36e7b85588c1e5b3de15da90`.

The native replay tests `F4_TOWER_ROW_LOCAL_REDUCERS=1` and
`F4_TOWER_SERIAL_SINGLE_WORKER=1` individually before testing both together.
Use a focused candidate executable on S59. Keep the P-521 regression check
on the general executable. Pass the focused candidate as both binary
arguments for a same-executable ablation. Use the original general frozen
binary for the comparison to `d7399250`.

```sh
cargo build --locked --release --example pkm_tower_paired_replay
cc -O2 -Wall -Wextra research/s59_f4_storage_20261201/measure.c -o /tmp/s59-measure
python3 tools/isolated_bench.py run --cpus 0 --out /tmp/s59-isolation.jsonl -- \
  target/release/examples/pkm_tower_paired_replay \
    --manifest research/s59_f4_storage_20261201/panel.json \
    --cases s59_registry --rounds 5 \
    --baseline /tmp/s59-frozen --candidate /tmp/s59-fp64 \
    --measure /tmp/s59-measure --out /tmp/s59-reduction-registry
```

The replay retains the pilot's elapsed time for comparisons with the earlier
studies. The charged time also includes output parsing, independent group
checks in Rust, and deduplication within each invocation. The output keeps
every invocation's status, high-water RSS, counters, and signed relations.

### Control profile

The focused release control was built from
`47a7fb04754c7f348a35499ca5e339883f3324ea` with rustc 1.100.1 and ordinary
locked Cargo release settings. Its binary SHA-256 is
`676f6ceed7daf30c102e3f0fe98888b9dea2cac3bf0a1e56604f38b45cc9380f`.
The AMD EPYC 9V74 Cloud host exposed five logical CPUs, four CPUs of cgroup
quota and 16 GiB of cgroup memory. The replay used one Rayon worker on CPU
0. The repository isolation tool recorded 0.01 CPU seconds of other work
and missing host PSI counters.

In this local control profile, all 816 attempted targets agreed across
repeats. There were 408 relation-producing attempts and zero timeouts,
oversize exits, child failures, or independent oracle failures. The largest
process RSS was 2,656 KiB on repeated registry solves and 3,168 KiB on
the repeated depth-four case. Rounded native phase counters on the
depth-four repeated case attributed 542 ms to residual reduction and
echelon work out of 1,853 ms of total solver time across 12 invocations.
Sub-millisecond stage times round to zero in the trace. The raw process
records are in `runs/profile/processes.jsonl` inside `reduction-profile.tar.xz`. [pcc:unverified]

### Paired focused runs

The table reports the combined switches. The historical registry and the
two development cases use the candidate executable with both switches off
as their control. The two new validation seeds use the pre-change focused
build. P-521 uses the general candidate executable in both arms. All
comparisons use one worker and the same ABBA process order. The rate counts
the union of independently checked relation keys across each arm and divides by all of
that arm's charged time. Peak RSS is the maximum high-water reading for a
pilot process, including its worker allocations and native verification.

| Workload | Cold throughput change | Repeated throughput change | Repeated maximum RSS |
| --- | ---: | ---: | ---: |
| Registry S59 | +18.2% | +24.8% | 2,748 → 2,684 KiB |
| S59 depth four, development 1 | +16.0% | +21.2% | 3,196 → 3,068 KiB |
| S59 depth four, development 2 | +23.7% | +23.8% | 3,196 → 3,128 KiB |
| S59 depth four, fresh 1 | +12.0% | +18.2% | 3,192 → 3,068 KiB |
| S59 depth four, fresh 2 | +17.4% | +18.6% | 3,268 → 3,096 KiB |
| P-521 general build | +4.6% | −5.7% | 7,428 → 7,200 KiB |

On the repeated registry case, serial dispatch alone gave +27.4% and
row-local reduction alone gave −2.9%. Both switches helped in the repeated
depth-four development cases. Their combination reduced total solver time
from 1,462 to 1,189 ms in the first depth-four case and from 1,426 to
1,122 ms in the second. The associated rounded residual totals fell from
432 to 327 ms and from 365 to 328 ms. P-521 verification took 211 ms on the
combined control and 252 ms on the candidate, while the solver took 156
and 144 ms respectively. These are local measurements. [pcc:unverified]

All paired outputs preserved targets, solver counters, and signed relation
keys across 11,424 attempts, of which 5,712 produced a relation that passed the group check.
There were zero timeouts, resource exits, process failures or independent
group-check failures. The maintained Rust replay test and both focused
kernel tests passed. The P-521 checks exercise the same generic matrix
path with a wider field backend. The isolation tool recorded no contention
above its default CPU threshold. Host PSI was unavailable.

The fixed-worker focused, validation, and P-521 per-process records and
isolation receipts are in `reduction-focused-process-records.tar.xz`.
Recompute the tables with the recorded process data.

```sh
tar -xJf reduction-focused-process-records.tar.xz
jq -cs -f summarize_reduction.jq runs/focused-ablation/processes.jsonl
```

### Original frozen comparison

The rebuilt general executable from
`d73992506431d924af90b0b914cbb979a927b95b` matched the SHA-256 reported
by the original frozen replay byte for byte.
`581da4a159a6ac27f702cbb459c787b9e79ae559ad356de15ad7dbcf5f56485c`
The only source patch adds the common signed group recovery and is included
in the archive. The focused candidate's SHA-256 is
`0e13c0fee5a9316811f727067ec658abab325fb0f4fd0014ff0381817e5366e2`.
Its source is recorded in commit `9abd4c752ae81300f4e4d22eda19bee0c83af6db`.

| Workload | Mode | Distinct relations/s | Throughput change | Peak RSS KiB | RSS reduction |
| --- | --- | ---: | ---: | ---: | ---: |
| Registry S59 | Cold | 9.56 → 11.17 | +16.8% | 6,980 → 2,292 | 67.2% |
| Registry S59 | Repeated | 5.29 → 6.80 | +28.5% | 7,392 → 2,684 | 63.7% |
| Fresh depth four, seed 1 | Cold | 8.27 → 9.74 | +17.8% | 7,392 → 2,680 | 63.7% |
| Fresh depth four, seed 1 | Repeated | 9.42 → 11.78 | +25.1% | 7,880 → 3,068 | 61.1% |
| Fresh depth four, seed 2 | Cold | 8.32 → 9.88 | +18.8% | 7,516 → 2,684 | 64.3% |
| Fresh depth four, seed 2 | Repeated | 7.74 → 9.67 | +25.0% | 7,872 → 3,068 | 61.0% |

The table uses both switches on the focused candidate. The 15-round registry
repeated comparison had a median paired throughput gain of 31.4%, and
individual rounds ranged from +2.0% to +60.0%. The maximum difference
between the two control invocations within a round was 102.6%. The two
five-round validation cases had median repeated gains of 18.9% and 20.6%.
Serial dispatch alone gave a 29.3% pooled registry repeated gain, with a
28.4% median. Row-local reduction alone gave −1.4% pooled on that case.
These are local development observations. [pcc:unverified]

| Repeated workload | Total solver ms | Rounded residual ms | Reference oracle ms | Signed recovery ms |
| --- | ---: | ---: | ---: | ---: |
| Registry S59 | 305.76 → 138.87 | 1 → 0 | 104.77 → 91.15 | 2.44 → 2.31 |
| Fresh depth four, seed 1 | 1,397.71 → 1,099.09 | 346 → 327 | 80.47 → 63.72 | 2.29 → 2.09 |
| Fresh depth four, seed 2 | 1,431.81 → 1,159.59 | 402 → 335 | 66.18 → 67.96 | 2.20 → 1.97 |

The focused build accounts for most of the RSS reduction. The same-binary
ablation identifies single-worker dispatch as the main throughput gain on
the registry case. Residual work remains the largest named matrix stage
on the depth-four cases. Native verification, independent replay checks,
and process overhead take a larger share in the registry case.

The separate worker sweep pinned the process to CPUs 0 and 1 in both
conditions and used alternating worker counts 1, 2, 2, 1. With both
switches requested, registry repeated throughput fell 35.6% at two
workers and peak RSS rose from 2,612 to 2,644 KiB. On the first depth-four
development case, throughput fell 3.6% and peak RSS rose from 2,996 to
3,384 KiB. Both fit below the 7,392 KiB observed frozen registry budget.
Signed relation keys matched between worker counts. [pcc:unverified]

The frozen and worker sweeps add 13,464 attempts, with 6,732
relation-producing attempts and zero timeouts, resource exits, child
failures, or failed group checks. Including the focused control profile,
all runs cover 25,704 attempts and 12,852 relation-producing attempts.

The frozen and worker per-process records, source patch, and isolation
receipts are in `reduction-frozen-process-records.tar.xz`. Extract it in a
fresh directory and use `summarize_reduction.jq` on
`runs/frozen-registry/processes.jsonl` and
`runs/frozen-validation/processes.jsonl`. Use `--rounds 15` for the registry
comparison and five rounds with `reduction-validation.json` for the fresh
seeds. The Cloud host had no PSI counters. The fixed-worker measurements
used the repository's local isolation tool and carry no Iso Lab L2 admission.

Sources checked include the generic tower solver's documented elimination
order and the S59 storage and footprint experiments in #6265 and #6309.
The shared research KB executable was unavailable on this host.

The complete pilot output and trace capture is `s59-f4-complete-replay.tar.xz`
with SHA-256
`fa46cdb9d844918dfb1fc6eed8b420485316da6534f1f792ef37201d88a9533d`.
The two smaller archives in this PR retain every process's status, signed
relation keys, charged timing, RSS, and stage totals.
