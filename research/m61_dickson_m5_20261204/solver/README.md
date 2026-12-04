# Coordinate-only m5 F4 candidate

This crate implements the unrestricted four-parameter x-quintic system of
`../PROTOCOL.md`. The CLI takes only public curve/base parameters and target
coordinates, never planted leaves or a supplied section. It writes a JSON
receipt. A complete empty F4 variety is a toy miss; positive sections require
independent point replay. Timeouts, degree truncations, allocation admission
and incomplete root extraction remain censored.

Build and call with an opaque ID derived from public input:

```sh
RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  CARGO_TARGET_DIR=/workspace/.cargo-target PATH=/workspace/.cargo/bin:$PATH \
  cargo build --offline --release --manifest-path \
  research/m61_dickson_m5_20261204/solver/Cargo.toml
/workspace/.cargo-target/release/m61-dickson-m5-solver \
  qde2bbb2c6b078cbb 8191 8 7706 1806 120 /tmp/m5-query.json
```

The ID is echoed but never controls solver logic. The receipt schema is
`m5-coordinate-solver/v1`, with `status=relation|miss|undetermined`, a
`complete` flag, `censor_reason`, independently replayable witnesses,
symbolic construction counters, and partial F4 counters. The solver makes
one direct `f4` preflight call to preserve its exact resource refusal,
then calls `solve` for field assignments if needed. **Both calls are charged.**
The source also caps symbolic construction at 30 million term products and
250,000 terms per intermediate polynomial; those refusals are incomplete.

The direct F4 input expands the five remainder equations. Its costs are
measured and may exceed the protocol's O(B) query target. No M61 F4 search,
ECDLP speed claim or PCC ID follows from a toy result.
