# Native exploratory saturation diagnostic — SCRATCH-UNCERTIFIED

Date: 2026-12-04 UTC. This bounded native Rust diagnostic ran outside the
repository before the formal producer/protocol source freeze. It has a
pre-call local hash manifest and a passing producer self-check, but no
independent verifier, S3 checkpoint, benchmark record, or formally frozen
repository HEAD. **It is not a qualified scientific panel or a speed claim.**
The formal run was not launched after the repository checkpoint gate refused.

## Reproduction and custody

- Native source: [`source/main.rs`](source/main.rs), SHA-256
  `30a46ae5e96028ce66d4024d3cf327c6f83b63b8da04da9976636f675f883731`.
  [`source/Cargo.toml`](source/Cargo.toml) SHA-256
  `aca7e8311a3357859339cbb8d8bc26872f7b33a87ccff30d153373726cd4e0a6`;
  [`source/Cargo.lock`](source/Cargo.lock) SHA-256
  `86b58d5cb66bf0e7ec359b0c34d57437bfe152cd98dacae152ef9ebef17d2b80`.
- The release binary was copied to a mode-0555 `qualifier` in `/tmp` before
  its self-check and sole data call. Binary SHA-256
  `945f58f9fa662a78f9e4567db40c3065b72ec7e52caf38da4a6d57793955de0d`.
  It is not committed; the native source and lock file are committed.
- Committed source census gzip SHA-256
  `30a16f03dc25ea1a4e28b9c28eea9a65263a85b81f41f047886f56aa246693a1`;
  its decompressed JSON input SHA-256
  `8aaa84d1abc6d8082348c9a62902377468d95e01661f1e0560af022b3d214cd1`.
- [`precall_manifest.txt`](precall_manifest.txt) SHA-256
  `b2a898359d7e691618dbaa2c3936b5f59feac5c67a617fdc9a15ec42cdbe7719`
  existed before the sole data call. The command applied `ulimit -v 524288`
  and `timeout 10s` to the binary. Exit code 0. [`stdout.json`](stdout.json)
  SHA-256 `6b7a152dbb7e54ecba79ada1a9e3fa00c7cb50cd260408cdecaaf9b26d8de5f4`;
  [`stderr.txt`](stderr.txt) is empty, SHA-256
  `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855`.
- Post-call source, binary, and input hashes matched the pre-call values.
  The output is a **posthoc census scan**, not a relation-generation timing
  measurement. It reuses the complete m8 truth archive as input.

| K | Exact rational filter points | 18-partition occurrences | 18-partition unique | All-70 incidence hits | All-70 unique eligible |
|---:|---:|---:|---:|---:|---:|
| 64 | 60 | 2 | 2 | 771 | 593 |
| 128 | 126 | 4 | 4 | 1,461 | 901 |
| 256 | 260 | 13 | 13 | 3,063 | 1,245 |
| 512 | 548 | 26 | 25 | 6,506 | 1,378 |
| 1,024 | 992 | 39 | 34 | 11,797 | 1,385 |
| 2,048 | 2,060 | 82 | 54 | 25,147 | 1,385 |

There are 1,385 input rows and 335 unfiltered occurrences over the 18
fixed partitions. At K=512 the selected rank is 18/18 and 4 partitions
are empty. The 70-subset census also has rank 18/18, with 7 rows ineligible
under every first-four choice. The original frozen m8 coordinate-filter
receipt independently reported 26 occurrences and 25 unique rows for the
18-partition K=512 case; this cross-check is narrower than independent
verification of the new all-70 count.

The later repository checkpoint attempt is recorded separately in
[`checkpoint_push.txt`](checkpoint_push.txt) and
[`checkpoint_gate.txt`](checkpoint_gate.txt), both SHA-256
`2f1014b06fd1d5dbb602d7aef98a2e484b85b75101c52555f59d783097048012`.
Both exited 1: no AWS profile, upload token, or token file. Thus the
formal repository producer was not called.
