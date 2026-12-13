# Run receipt

Producer run on 2026-12-10, source checkpoint
`05124b25f2a21dda39fc45c915655b4b7a40f8ed`, with the truthful local override
in [admission/](admission/). `[pcc:unverified]`

## Environment and bounds

- Linux x86-64, Intel Xeon Platinum 8573C virtual host, five visible cores;
  each scientific process was single-threaded.
- Rust/Cargo 1.100.1, LLVM 23.1.5.
- One local process, 2,147,483,648-byte address-space cap.
- Ladder outer cap 180 seconds; each extraction replay outer cap 300 seconds.
- No timing claim, SAT, CAS, paid backend or S3 operation.
- `scripts/checkpoint.sh gate` failed exactly as recorded in
  [admission/ADMISSION.md](admission/ADMISSION.md); no failure was relabelled.

## Commands

With `RUSTUP_HOME=/workspace/.toolchains/rustup`,
`CARGO_HOME=/workspace/.toolchains/cargo`, the Cargo bin directory on `PATH`,
and fresh external build/run directories:

```sh
cargo build --release --locked --offline \
  --manifest-path research/prime_factor_base_degree_20261031/parallel_20261031/ladder/Cargo.toml
timeout --signal=TERM --kill-after=5s 180s bash -c '
  ulimit -v 2097152
  exec LADDERTARGET/release/secant-graph-ladder run \
    research/prime_factor_base_degree_20261031/parallel_20261031/ladder/spec.json \
    FRESH_RUN_ROOT/panel --admission-receipt \
    research/prime_split_graph_triangular_20261210/admission/ladder-local.json
'

cargo build --release --locked --offline \
  --manifest-path research/prime_split_graph_triangular_20261210/Cargo.toml
timeout --signal=TERM --kill-after=5s 300s bash -c '
  ulimit -v 2097152
  exec EXTRACTORTARGET/release/split-graph-shared-extractor run \
    research/prime_split_graph_triangular_20261210/protocol.json \
    FRESH_RUN_ROOT/panel FRESH_OUTPUT --admission-receipt \
    research/prime_split_graph_triangular_20261210/admission/extractor-local.json
'
```

Two independent clean extractor target directories produced byte-identical
binaries, results and manifests. A third invocation materialized the committed
copy and matched both.

## Generator and output hashes

| Object | SHA-256 |
| --- | --- |
| ladder binary | `bb1baa9e74fd45f44fa1039c635754571ddb14b74938faf3610af521fba66aac` |
| ladder manifest | `c92986cf316d11312bb0a4847756b4d13b8c8aa0162d14d011f7707f3d3a45ee` |
| ladder stdout | `72ad845a3f5b19d2dba1bae9ee4090117058ab82030c88e00fe6f32859a6e019` |
| ladder stderr (empty) | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| extractor binary A/B | `2667cd1be8a049b6e72448eb7595c279ba1d3afd47b98131a0c0a8db9ffd8c5b` |
| canonical result A/B | `99cf6e6a8fc47f16640cdb192cda9bd42f58eb99ea442b40f5b797ec1ab02692` |
| canonical manifest A/B | `707ffd541812549c17ab0297bb7b5118f6ffc9ede5ee3a1f932f7c960c0c93ca` |
| extractor stdout A/B | `da24e044eb3f9fb8a60ec1722b5963be82ca0ce66c446c96e349a961778e96bc` |
| extractor stderr A/B (empty) | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |

## Deterministic systems files

The nine files total 27,123,343 bytes and are regenerated rather than
committed. Their hashes are also embedded in the canonical result.

| Field / degree | Systems | SHA-256 |
| --- | ---: | --- |
| F83 / 3 | 1,170 | `b3906b6581b2000e7f7821e66feef050df4ddf5d8d9ef0ed688e6ecd5cdf6318` |
| F83 / 4 | 1,170 | `1f2d85615004f1d40a69c851a1a5f528775d477ddb1b4cce76b2507aeccdcd08` |
| F83 / 5 | 1,170 | `181dde8ad754170898d8a5f1857cc396a1e8617077696ad4eb4460b21a0dfd0a` |
| F101 / 3 | 1,440 | `d1f7b7fadd7fbf654c9aeccbefaecbed81dcbc70a9100d9b18e8b9a8ad6c828f` |
| F101 / 4 | 1,440 | `ab51d03fa9a368c60fdc8ad2983333afc58fe17a5c09411bc0ecd20d5559fe16` |
| F101 / 5 | 1,440 | `22250d232c168f77426e297094912789af5dbd7e9424e3fdb467cb584c7657f4` |
| F127 / 3 | 2,070 | `377bacd45b5688afad2d984a56736325888bcc8f108d295895d82665db5dd222` |
| F127 / 4 | 2,070 | `c825fb96caec27b76f45a49abdbcf60f371a82f444316ff34b4d2666d0c56fcf` |
| F127 / 5 | 2,070 | `fbd03cafaa85ce55793af7de844dd994edf104c82859e1726dbcd12330826616` |

The F127/d5 file is the complete deterministic population from which the
prior 26 capped records came. Exact cap labels live only in the unavailable
raw archive; this run makes no claim to have reconstructed those labels.

