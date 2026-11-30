# Weekly speed of the index-calculus steps

Every Monday `.github/workflows/ic-steps-weekly.yml` times each step of the
Koblitz index-calculus pipeline on **one shared curve panel**
([`ic-steps-panel.json`](ic-steps-panel.json)) and appends the run to the
[`ic-steps-history`](https://github.com/aburan28/crypto/tree/ic-steps-history)
branch, with a speed-over-time graph (`ic-steps.png`) and a table of the
latest run against the previous one and the first (`IC_STEPS.md`).

| step | entry point |
|:--|:--|
| relation finding | `RelationCollector::collect`, the production pair-table oracle, over a fixed probe range |
| F4 | `groebner_decompose` with `SolverEngine::MatrixF4 { max_degree }` |
| F5 | `groebner_decompose` with `SolverEngine::MatrixF5 { max_degree }` |
| brute-force decomposer | `enumerate_decompose`, the exhaustive `|F|^(m-1)` reference |
| SAT | `sat_decompose`, native XOR CDCL with degree-2 Macaulay preprocessing |
| prime-field F4, 4 threads | `f4_fp::f4` via `examples/f4_fp_bench`, on the panel's `prime_field_f4` cases |

Each panel cell fixes a Koblitz curve, a Frobenius-invariant factor base of
dimension `ell` (the `examples/pdp_bench.rs` base rule), a summand count `m`
and a seeded target set (planted sums of `m` base points and random `[k]G`).
All five steps see the same curves and targets. One thread, pinned to one
core; one warm-up pass, then the median of `repeats` timed passes.

The sixth panel times the prime-field F4 (`cryptanalysis::f4_fp`) on a few
fixed-seed systems of `examples/f4_fp_bench` at 4 threads, unpinned, so a
change that is only slower with several threads (as the 16-wide Barrett
unroll of #5477 was, reverted in #5489) shows up week over week. It does not
replace the interleaved A/B of `examples/f4_ab_confirm.rs`, which is what a
speedup claim needs.

```bash
cargo build --release --example ic_steps_weekly --example f4_fp_bench
python3 scripts/perf/ic_steps_weekly.py record \
    --binary target/release/examples/ic_steps_weekly --history /tmp/ic-steps/runs \
    --fp-binary target/release/examples/f4_fp_bench
python3 scripts/perf/ic_steps_weekly.py render --history /tmp/ic-steps/runs \
    --png /tmp/ic-steps/ic-steps.png --md /tmp/ic-steps/IC_STEPS.md
# a new cell: list the admissible ell for a curve and summand count
target/release/examples/ic_steps_weekly bases --n 17 --m 2
```

## What it guards

Every returned decomposition is re-checked in the curve group, and the four
decomposers' verdicts are compared target by target. A disagreement or a bad
witness fails the run, and so does a prime-field F4 case whose basis
fingerprint differs from the previous run's: a step that got faster by
answering differently is not faster.

## What it does not claim

These are engineering (stage) wall times in the sense of `AGENTS.md` §3. They
make no end-to-end ECDLP claim, carry no matched rho reference and do not
enter the IC leaderboard or `benchmarks/README.md`. Wall time on shared CI
hosts is noisy: a change under about 10 % on one run is noise, a trend is the
signal. The graph breaks a line when the CPU model or the panel changes, and
the table gives no week-over-week change across such a break. The per-push,
instruction-count history of individual kernels stays in
[`PERFORMANCE_INDEX.md`](PERFORMANCE_INDEX.md).

Changing `ic-steps-panel.json` starts a new segment of the history; add cells
rather than editing existing ones where possible.
