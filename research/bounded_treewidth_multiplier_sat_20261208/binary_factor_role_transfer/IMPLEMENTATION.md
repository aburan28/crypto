# BTMS1 binary-factor semantic-role transfer implementation

Implemented: 2026-12-08T11:37:30Z, after protocol PR #7360 was remotely
published and merged

Status: source and tests only. The registered audit command has not been
invoked, no width-three deep-order score or resource profile exists, and no
width-four/width-five candidate has been constructed by the command.

## Source binding

- Protocol SHA-256:
  `86c87bf6dedab72ee9935008367f644dad57c46bbd1234bc87c01ce0ec4e5a3f`
- Implemented source:
  `crates/hashed-ecdl-tensor/src/bin/tensor-multiplier-synth.rs`
- Source-file SHA-256:
  `4d9ffbf2130401932d613f23796ab102eeb574c35e22f3c56d50816fdf09f9b5`
- Command shape:

  ```text
  tensor-multiplier-synth binary-factor-role-transfer-audit <w> <out-dir>
  ```

The command accepts only `w in 3..=5` and refuses a nonempty output
directory. Merely compiling and testing the source does not open any cell.

## Construction

The registered schoolbook builder now accepts an exact map from semantic
`(row,column)` cells to an outer sum operation. Existing callers pass an empty
map and retain their prior bytes. The candidate maps only `(1,1)` to `XOR2`:

```text
inner = XOR2(partial, incoming_carry)
sum   = XOR2(accumulated, inner)
```

The frozen mutation uses the same cell and inner gate but changes only the
outer operation to `AND2`. Site range, operation class, application count,
slot cap and exactly-one-added-live-gate checks are explicit. Local semantic
normalization is then applied independently to baseline, candidate and mutant.

At width three, tests require normalized candidate JSON to be byte-identical
to sealed panel configuration 48 and require both candidate SHA-256 values,
canonical hashes, 64-restart exact costs, widths, lower bounds, edge/degree
counts, live gates and strict-order SHA-256 values to match the sealed result.

## Order audit

For minimum fill and minimum degree separately, the implementation enumerates
the deterministic order and seeds `1..restarts-1`. It recomputes the integer
table-operation count from every explicit order and chooses by width, exact
operations, order, then restart index. The pooled tie rule prefers minimum fill
before minimum degree, preserving the registered compatibility convention.

Each arm records per-score histograms, distinct-order counts and digests, a
seed-to-score-and-order digest, per-heuristic champions and the pooled
champion. The compatibility audit uses 64 restarts and the unopened deep audit
uses 4,096. No heuristic result is labelled optimal.

## Exact resource audit

The strict canonical network is eliminated with exact `BigUint` tables under
the pooled deep order. The implementation records every initial and generated
factor scope, allocation-time live entries and logical payload bits, exact
scalar additions/multiplications and the coefficient-bit profile. The final
unfixed count must be `2^(2w)`.

Every generated factor with at least two open indices receives an exact
fraction-free canonical balanced-flattening rank. Width-attaining separators
of at most 12 bits also enumerate all balanced splits and retain complete minor
row/column indices plus signed determinant certificates. A wider separator is
censored rather than promoted.

The candidate must be componentwise no worse in both scalar-operation counts,
maximum coefficient bits, both peak-memory measures and both rank envelopes.
Per-heuristic order sensitivity, structural equality/regression and resource
regression have separate stop verdicts.

## Source-only verification

The scoped binary suite passes 34/34 tests. New controls establish:

- exact byte equality with sealed width-three configuration 48 and its
  compatibility orders;
- exhaustive semantic equality for the role transfer and mutation detection
  at widths three through five;
- deterministic exact-integer order-audit output; and
- an exact count, arithmetic, precision, memory and rank audit on a small
  strict multiplier.

Scoped Clippy passes with `-D warnings -A dead_code`; the only emitted warnings
are the already inherited library `BitSampleIndex` dead-code warnings. The new
audit command was not called during these checks. `[pcc:unverified]`

## Next custody boundary

Commit and publish this source without outcome artifacts. Only after that
source is remotely stable may a release runner be built. A separate remote
pre-call receipt must bind the merged source commit/file hash, protocol hash,
toolchain, new runner, preserved old replay runner, allowed width `3`, and
exactly two fresh output paths before the first command invocation. S3 remains
outside this Git-only lane.
