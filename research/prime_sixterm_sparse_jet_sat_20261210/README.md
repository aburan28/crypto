# Prime-field six-term sparse-jet SAT locator

This directory tracks the prospective experiment frozen in
[`PROTOCOL.md`](PROTOCOL.md). It tests whether the classical
Frobenius–Stickelberger seven-jet condition becomes a useful six-term locator
when encoded directly as weight-six sparse linear decoding, rather than as a
nonlinear EC-sum circuit or a cubic 3+3 table. `[pcc:unverified]`

Current state: the frozen experiment is complete with verdict
`KILL_SIXTERM_SPARSE_JET_LOCATOR`; see [`RESULTS.md`](RESULTS.md). All 12
retained rewrites were either supercubic on the complete development ladder or
stopped by a frozen timeout. B24/B31 truth was not opened. The
model-blocking correction in
[`PRE_SOURCE_AMENDMENT.md`](PRE_SOURCE_AMENDMENT.md) has precedence over the
original mutation item. Tracking PR: #7752.

The candidate receives only public curve, base-point and residual coordinates.
Scalar labels, planted supports and direct truth sets are forbidden solver
inputs. All artifacts for this lane remain in Git; S3 is not used.

Run the current semantic controls with:

```sh
CARGO_TARGET_DIR=/workspace/.cargo-target-sixterm \
  cargo test --locked --offline \
  --manifest-path research/prime_sixterm_sparse_jet_sat_20261210/Cargo.toml
```
