# Resume: factor-base sweep total-cost calibration

## Goal

Complete the requested factor-base cost instrumentation and one frozen matched
local prime-field diagnostic without promoting a relation-stage observation to
a complete-DLP result.

## Lead / hypothesis

Instrument the remaining observed factor-base sweep costs, run the frozen
matched local prime-field diagnostic, compare independent relation rank per
total cold operational cost, and preserve complete-DLP promotion as null until
a complete replay-verified cold solve exists.

## Spec

- Branch: `codex/factor-base-sweep-total-cost-20261203`
- Draft PR: #6699
- Protocol: `research/factor_base_sweep_total_cost_20261203/protocol.json`
- Narrative: `research/factor_base_sweep_total_cost_20261203/PROTOCOL.md`
- Plan: `research/factor_base_sweep_total_cost_20261203/plan.json`
- Canonical protocol checker: unavailable because the sibling repository's
  skill and checker are encrypted in this workspace. The local diagnostic is
  not represented as a validated protocol freeze.
- Conductor: unavailable in this environment; scoped paths are recorded in the
  PR and active queue.
- Research KB: wrapper present, executable/catalog unavailable; four requested
  searches and status check returned the same explicit blocker.

## State

Each trial records exclusive operational nanoseconds for target generation,
independent truth census, system construction, F4 recursion/final filtering,
witness processing and relation-matrix work. F4 root selection is exposed from
the solver's existing exclusive span. Exact coordinate comparisons,
verification group operations, root-evaluation field multiplications, F4 field
multiplications and relation row operations remain separate native counters.

The cold productive denominator is setup + positive control + training.
Holdout cost is reported separately. Raw decomposition count and peak F4
memory remain null. Symmetric cross-unit native pricing remains incomplete.
The summary orders replayed arms by rank per cold operational nanosecond but
marks every row ineligible for promotion; complete-DLP fields remain null.

The exact source/protocol checkpoint is published on PR #6699. The checkpoint
gate now parses every required resume section but cannot upload: this
environment has no AWS profile `ecc-challenges-new`, no
`CHECKPOINT_UPLOAD_TOKEN`, and no checkpoint token file. No scientific run was
started and no result directory exists.

## Checks completed before the run

- `cargo test --release --bin factor-base-sweep`: 24 passed.
- focused binary/prime CLI replay-and-resume integration test: passed.
- Rust 1.98.0 locked release binary built locally.

## Next steps

1. Format/check the current tree and run the focused suites after the native
   summary change.
2. Commit and publish this exact source and protocol to draft PR #6699.
3. Restore one documented checkpoint upload route and rerun
   `scripts/checkpoint.sh gate` against the published checkpoint.
4. Only after that gate passes, execute `plan.json` once through
   `tools/benchrec.py run`; run no unrecorded substitute.
5. Independently replay the sealed candidate attempts, generate the run report,
   quantitative visual and inspected PDF, and update the applicable benchmark
   index. Do not populate complete-DLP promotion fields.

## Runs in flight

None. No scientific run has started.

## Stop and success conditions

Stop the diagnostic after the fixed plan completes or any declared candidate,
memory, matrix or validity gate fires. No retries, seed changes or arm deletion.
A result is invalid if the positive control, independent replay, plan hash,
binary hash or cost reconciliation fails.
