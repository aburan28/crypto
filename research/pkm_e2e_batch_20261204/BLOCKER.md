# Execution blocker

Recorded 2026-12-04 before any benchmark, warmup, or timing run.

## Checkpoint transport

The mandatory resume note is complete at `.resume/RESUME.md`, but both
`scripts/checkpoint.sh push` and `scripts/checkpoint.sh gate` stop with:

```text
checkpoint: no way to upload: no AWS profile 'ecc-challenges-new', no CHECKPOINT_UPLOAD_TOKEN, no /home/agent/.config/checkpoint/upload-token
checkpoint: cannot upload, so nothing was checkpointed
```

Repository policy forbids launching the experiment until that gate passes.
No local timing substitute was run.

## Development release-test capacity

Rust 1.98.0 was installed in the user scope, matching the ecbench CI pin. The
focused existing parity test was attempted once:

```text
cargo test --locked --release --lib \
  prime_rootfind_oracles_agree_with_mitm_on_an_abscissa_base \
  -- --exact --nocapture
```

The monolithic `crypto` lib-test compile reached approximately 16.2 GiB RSS
on this 17 GiB, no-swap host and was terminated by SIGKILL after about twenty
minutes. The test body did not execute, so this is neither a pass nor a
correctness failure. It was not retried with a different artifact.

On the next goal continuation, a correctness-only debug retry was made with
`CARGO_BUILD_JOBS=1`. Its monolithic compile stayed within memory, but the
final link filled the 32 GiB workspace filesystem and `ld` terminated with a
bus error before the test body executed. Only the generated 9.4 GiB
`target/debug` tree was then deleted, restoring about 9.4 GiB of workspace
capacity. Source, protocol, research evidence and release artifacts were not
removed. This attempt also supplies no parity verdict or timing evidence.

## Resume condition

Provide an existing authorized checkpoint upload route and a native L2 build
route with enough memory for the release artifact. Then follow `PROTOCOL.md`
unchanged: checkpoint, plan validation, benchmark-record initialization,
p24 mechanism cell, and only then the held-out p28 decision cell.

