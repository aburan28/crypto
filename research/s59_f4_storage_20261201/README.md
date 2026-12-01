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
