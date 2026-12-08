# Frozen SAT toolchain

Frozen: 2026-12-08T06:49:36Z, before any BTMS1 formula was passed to an
external solver or proof checker.

This directory contains the exact x86-64 executables admitted by the protocol:

- CaDiCaL 3.1.0, tag `rel-3.1.0`, commit
  `6b3d70b9ce00ecbce3f829bab76d185f0e92618c`;
- `drat-trim`, upstream `master` commit
  `2e3b2dc0ecf938addbd779d42877b6ed69d9a985`.

[`RECEIPT.json`](RECEIPT.json) binds source, build, host, linkage, hashes,
discarded pre-freeze build errors and the planned single-thread invocation.
[`build.sh`](build.sh) reproduces the two binaries from exact commits. Run
`sha256sum -c SHA256SUMS` from this directory before every scientific call.

CaDiCaL will receive `--no-binary`, so any UNSAT certificate is textual DRAT
and independently consumable by the frozen checker. A solver exit or banner is
never evidence by itself: UNSAT counts only after `drat-trim` accepts the exact
formula/proof pair, while SAT counts only after native model decoding,
exhaustive multiplication replay and actual-graph order verification.

The executables are local Git artifacts as requested; no S3 object is involved.
Their upstream MIT licenses are retained under `licenses/`.
