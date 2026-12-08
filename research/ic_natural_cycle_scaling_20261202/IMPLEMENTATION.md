# Native capture, replay, and stopping-event analysis

This directory implements the preregistered protocol without executing the
32-seed study panel. The collector remains the retained generic B677 four-sum
source; a small standalone Cargo manifest avoids its unrelated, currently stale
F4 source-closure build dependency.

## Binaries

- `natural-cycle-capture <queries> --capture <hex-seed>` executes every query
  through the fixed terminal boundary, even after target recovery. It retains
  the raw accepted relation stream, four nested `K` classifications, and one
  probe ledger per query.
- `natural-cycle-verify-capture <capture.json>` independently rebuilds the
  fixture with a `BTreeMap`/`BTreeSet` implementation, regenerates every query,
  probe, complement match, rejection, and accepted relation, checks each SHA-256
  ledger, and group-replays every retained relation.
- `natural-cycle-analyze <capture.json> <result.json>` validates fixed-terminal
  structure and computes ordinary-cycle, gain-balanced-cycle, LP-dependency,
  target-projection, projected-rank, and exact-target-uniqueness transitions for
  every nested `K` panel.

The decision-ledger byte encoding begins with
`UTF-8("ic-natural-cycle-probe/v1") || 0x00`. Each record then uses a one-byte
tag (`0` no complement, `1` overlapping support, `2` duplicate relation, `3`
first accepted relation), a query label as `u32` big endian, and the left pair
`i || j || si || sj` as `u16 || u16 || i8 || i8`. Match records append the right
pair, then a one-byte canonical-term count and each `u16` index plus `i8` sign;
the overlap record has term count zero. The digest covers records in exact
source order.

## Development checks

From `research/ic_natural_cycle_scaling_20261202/native`:

```sh
cargo fmt --check
cargo test
cargo run --release --bin natural-cycle-capture -- \
  1 --capture 7033315f6d340101 > capture.json
cargo run --release --bin natural-cycle-verify-capture -- capture.json
cargo run --release --bin natural-cycle-analyze -- capture.json analysis.json
```

Local historical compatibility checks on 2026-12-02, excluded from the study
panel, established:

- two independent one-query captures had the same normalized SHA-256
  `02b802e69c160d82ebdda8021ec4e6b3e074e3c16ea2e91d013c2f43a4abc0d0`;
- the new one-query output and the retained producer evidence had the same
  normalized SHA-256
  `7077be16b19df26f4fd94307c3feeeb4368a06c7be556b09b5f16a913d1223ce`;
- the complete ten-query relation/rank output matched retained evidence at
  normalized SHA-256
  `850cd94d40a25316321ee79cbd85ab88b6fad4cebe0d5650b6212eb339a1a615`;
- regenerating and analyzing the historical first 512 admitted `K = 168` rows
  reproduced the retained panels at SHA-256
  `48fa9d72e454f8a7f1ed1a0d51be3809419d22f271f048ed643b379571d0041c`;
- native and prior Python analyzers agreed exactly on the one-query `K = 168`
  panel at SHA-256
  `2b1318f381b337fa24f6b9c3d4f3f88f9359656c3827b2e8ac40d847c6a3d148`;
- independent replay accepted the unmodified 52-relation capture and rejected a
  one-nibble digest mutation with exit code 1.

These are plumbing and historical-replay checks, not outcomes from the frozen
32-seed panel and not performance evidence. [pcc:unverified]
