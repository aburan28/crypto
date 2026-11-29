# Degree-311 implementation handoff

## Current status: local qualification passed

After the owner's instruction “Run it locally,” the first attempt stopped at
the source-generator check because b contained an extra hexadecimal digit.
The corrected standard coefficient was checked against OpenSSL prime192v1,
a base-integer regression test was added, and all four tests pass.
`runs/local-20261129T1954Z/result.json` records the successful corrected run;
`runs/local-20261129T1951Z/` preserves the failure. See LOCAL_RUN_REPORT.md and
LOCAL_RUN_AMENDMENT.md. No S3 admission or timing advantage is claimed.
The next research work is a separately frozen timing/control comparison;
Round-72 remains separate. The earlier handoff below is historical.

## Historical implementation handoff before local authorization

Implementation source: `native/src/lib.rs` and `native/src/main.rs`; fixed
protocol: `PROTOCOL.md`; evidence and limitations: `REPORT.md`.
Tracking PR #5658 merged with only the ACTIVE entry and protocol. The source
and report belong to branch `codex/p192-fp5-velu-implementation-20261129`,
[implementation PR #5666](https://github.com/isogeny-labs/crypto/pull/5666).
Initial substantive remote commit: `af14a0972079f2d61a0af7bfb595b6109e0075ab`.
All twelve uploaded study artifact blobs matched their local Git object hashes.

The local branch retains equivalent source/report commits made before connector
publication. Its Git history is not the remote branch history: fetch and reconcile
after CLI authentication is restored; do not force-push the local branch.

Development commands:

```sh
cargo test --offline --locked --manifest-path research/p192_fp5_velu_20261129/native/Cargo.toml
cargo fmt --check --manifest-path research/p192_fp5_velu_20261129/native/Cargo.toml
cargo build --release --offline --locked --manifest-path research/p192_fp5_velu_20261129/native/Cargo.toml
```

This workspace uses `RUSTUP_HOME=/workspace/.rustup-degree311`,
`CARGO_HOME=/workspace/.cargo-degree311`, `CARGO_BUILD_JOBS=1` and the cargo
binary under that CARGO_HOME. Scientific execution has not occurred.

The next scientific entry point is the release binary with
`--out NEW_RESULT.json`, under an external 120-second limit and the repository's
supported execution route. The binary reserves a new output file before any
work and refuses an existing filename. A process timeout or panic may leave
an empty output; retain stderr/status and do not label it a successful row.
No expensive run is authorized by a successful build or by the toy tests.

`scripts/checkpoint.sh push` and `gate` both failed: no AWS profile
`ecc-challenges-new`, no `CHECKPOINT_UPLOAD_TOKEN`, and no default upload-token
file. Managed-environment status exposed no configured secret bindings or
outbound identities. AWS and kubectl executables are absent. No credential
values are recorded here. Restore supported checkpoint/execution admission
before running the fixed P-192 case; do not weaken or silently bypass it.

The original `.resume/RESUME.md` belonged to other research work and was
restored. This file is the task-specific continuation record. Git CLI auth
expired after the protocol push; use the working GitHub connector for
publication without changing any unrelated authentication configuration.

Keep the parent task open until a checked P-192 kernel, exact target and full
evaluation receipt exist. Leave Round-72 extraction separate. Do not infer
rho speedup, an optimal trigger frequency, or a cheap return map from these
toy checks.
