# Degree-311 implementation handoff

## Current external PARI qualification

`pari/REPORT.md` and `pari/runs/local-20261129-a/result.json` retain the
external-library construction and application checks. PARI 2.19.1 receives
only the source curve and kernel polynomial D; it reproduces every D/N/M
coefficient, the codomain and all 40 signed full-point outputs. All 16 frozen
checks pass. Raw SHA256 starts `f0d9db5e4aa5`; source freeze `8410d78823e`.
This qualifies external implementation correctness on the same host, using
GMP underneath PARI; it is not an independent reviewer signature or query
timing. The next measurement needs matched setup and query intervals for
the existing polynomial evaluator and PARI. [pcc:unverified]

## Current GMP replay result

`replay/REPORT.md` and `replay/runs/local-20261129-a/result.json` retain the
separate C++/GMP reconstruction: all 310 kernel points, D/N/M coefficients,
target curve, 28 stored and 12 additional signed outputs match. All 34 named
checks pass, including a negated-M control that passes the target equation
but fails normalization. Source freeze70dead82a45e, result hash264293c97014.
This is separate arithmetic by the same author/host, not an external reviewer
signature or a new performance measurement. External same-map timings and
carrier/return/walk costs remain open; Round-72 stays separate. [pcc:unverified]

## Current base-field polynomial result

`BASEFIELD_REPORT.md` records the new same-map implementation: all 28 signed
P-192 outputs and the exact degree-933 target-equation residual pass; D/N/M
coefficients are retained. Query counts are 648 base multiplications,
632 adds/subtractions, one opaque base inversion and zero extension operations.
Nine paired rounds give CPU13.022x and wall12.999x over trace; all A/A pairs
pass. Polynomial construction CPU48.382 ms and certification536.582 ms are
separately charged. Raw `basefield/local-20261129-a`, frozen source06eb2b83741b,
record20261129T2219Z-p192-degree311-basefield-local. Same-map external timings,
external adjudication and actual return/carrier/walk costs remain
open. The subsequent GMP arithmetic replay is documented above. Round-72 is separate. The preceding timing study's wall failure below
remains historical evidence. [pcc:unverified]

## Historical trace timing evidence

The bounded local timing run completed with all outputs matching. See
TIMING_REPORT.md, TIMING_VALIDATION.json and timing/local-20261129-a/.
Median trace thread CPU time is 2.336 ms; paired per-round CPU ratios are
9.503 versus original Vélu and 5.047 versus paired Vélu. Both CPU A/A controls
pass; trace wall A/A fails at 1.333 versus the frozen 1.25 upper limit.
Do not report a wall speedup or rerun unchanged to discard this failure.
The local wrapper observed low competing CPU but could not observe PSI or
move all user threads. No L2 admission is claimed. The CPU benchmark is closed in record
`20261129T2143Z-p192-degree311-local-timing`. New-record validation passes;
the global benchrec gate retains 121 older-record failures (see
TIMING_REPOSITORY_CHECK.txt). A next evaluator optimization is to construct
the Frobenius-stable kernel polynomial over Fp and check its rational full-point
map against these fixtures, with its setup charged. Stable wall comparison
and actual carrier/return-map/walk costs remain open; Round-72 stays separate. The later sections below describe preceding implementation stages.

## Historical local qualification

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
