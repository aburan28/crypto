# m3 projected-AllSAT tool

This crate implements the prospective experiment in `../PROTOCOL.md`.
`m3-candidate` consumes only a neutral public relation and its canonical CNF;
`m3-grader` owns fixture labels, target scalars, exhaustive truth and the native
2+1 table; `m3-runner` enforces the committed prepare/run boundary. Candidate
case IDs and paths are `case-00`, `case-01`, ... and do not disclose planted,
absent or rank roles. `[pcc:unverified]`

The runner has four one-shot modes:

```text
m3-runner prepare-controls B REPOSITORY NEW_OUTPUT RECEIPT
m3-runner run-controls B REPOSITORY OUTPUT RECEIPT
m3-runner prepare-rank B REPOSITORY OUTPUT RECEIPT
m3-runner run-rank B REPOSITORY OUTPUT RECEIPT
```

Every `prepare-*` mode writes formulas and a zero-call pre-call manifest, then
returns without solving. Those artifacts must be committed. Every `run-*`
mode refuses a dirty repository, an untracked pre-call artifact, a changed
hash, a different executable receipt, or a source commit outside the current
history. The rank phase is unavailable until the committed control summary
admits it. Git is the sole artifact store; the runner has no S3 code.
`[pcc:unverified]`

Pre-release checks use the task-local toolchain and dependency cache:

```sh
PATH=/workspace/.cargo-prime31/bin:/home/agent/.local/bin:$PATH \
CARGO_HOME=/workspace/.cargo-prime31 \
RUSTUP_HOME=/workspace/.rustup-prime31 \
cargo test --all-targets --locked

PATH=/workspace/.cargo-prime31/bin:/home/agent/.local/bin:$PATH \
CARGO_HOME=/workspace/.cargo-prime31 \
RUSTUP_HOME=/workspace/.rustup-prime31 \
cargo clippy --all-targets --locked -- -D warnings
```

No registered fixture or solver call is authorized until the source commit,
release build and executable receipt are committed. `[pcc:unverified]`
