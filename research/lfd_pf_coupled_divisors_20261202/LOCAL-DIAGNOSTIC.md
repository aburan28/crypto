# Prospective local L0 diagnostic

Frozen before the first natural target in this local stream at
`2026-12-02T22:31:18Z`.

AWS/EKS is unavailable. This diagnostic therefore reuses the unchanged v2
instrument commit `ea4004e1315fbad4264fcea2e5f89f181d0bb074`, canonical
protocol hash
`411e4572dd215500dd56948dbdc56040c49c53d266a2c1b176bf8e81a13a0227`,
curve panel, targets, seeds, schedules, budgets, retry rules, accounting, raw
replay, and analyser. It changes only the execution environment:

- build the exact release instrument with Rust 1.99.1, `--locked`,
  `--no-default-features`, `x86_64-unknown-linux-musl`, and
  `RUSTFLAGS=-C target-cpu=x86-64`;
- pin the parent and all child processes to logical CPU 0 on the current cloud
  workspace;
- label every row `local-isolated-l0`;
- execute the full nine-curve, three-size panel once, retaining all natural and
  planted rows, failures, timeouts, retries, verification, rank, memory, degree,
  and matrix telemetry;
- independently replay and analyse the raw file without an L2 admission receipt
  or external-solver receipt.

The local host is shared and is not an admitted timing environment. Wall-time
ratios are descriptive. The run cannot clear the frozen 20% engineering gate,
cannot establish a fastest-solver claim, and cannot authorize S59 or an
end-to-end DLP claim. Counted-work, correctness, rank, timeout, degree, matrix,
and memory evidence remain useful diagnostics. There is no automatic rerun;
if execution is interrupted, inspect the durable JSONL before deciding how to
report the partial result.

The intended run ID is `local-l0-20261202T223118Z`. Outputs live under
`research/lfd_pf_coupled_divisors_20261202/local-l0-20261202/`.

## Pre-data build-target amendment

Filed at `2026-12-02T22:33:35Z`, still before any natural or planted target in
this local stream. Rust's musl standard library installed successfully, but the
exact release build stopped because this unprivileged workspace has neither
`x86_64-linux-musl-gcc` nor permission to install `musl-tools`. The failed
build log and cost receipt are retained as `build-attempt-1.*`.

The local diagnostic will therefore use Rust 1.99.1's installed
`x86_64-unknown-linux-gnu` target with the same release profile, lockfile,
disabled default features, `RUSTFLAGS=-C target-cpu=x86-64`, and frozen source
identity. This target substitution applies identically to every arm. It does
not change algebra, schedules, seeds, resource caps, replay, or accounting,
but it is another reason the wall measurements are descriptive L0 evidence
only. Counted-work and correctness comparisons remain in scope.
