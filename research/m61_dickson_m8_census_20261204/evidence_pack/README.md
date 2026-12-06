# Lossless m8 evidence archive

This post-run Rust crate packages the already completed m8 census evidence.
It never invokes the producer or verifier, and it does not edit the frozen
scientific source or the raw run directory.

From the repository root:

```sh
cargo test --offline --manifest-path research/m61_dickson_m8_census_20261204/evidence_pack/Cargo.toml
cargo run --release --offline --locked --manifest-path research/m61_dickson_m8_census_20261204/evidence_pack/Cargo.toml -- pack RAW_DIR ARCHIVE_DIR
cargo run --release --offline --locked --manifest-path research/m61_dickson_m8_census_20261204/evidence_pack/Cargo.toml -- verify ARCHIVE_DIR [RAW_DIR]
cargo run --release --offline --locked --manifest-path research/m61_dickson_m8_census_20261204/evidence_pack/Cargo.toml -- unpack ARCHIVE_DIR OUTPUT_DIR [QUALIFIER_BINARY]
```

`pack` requires a new or empty sibling archive directory. It compresses
`analysis.json`, `census.json`, `census.stdout` and `panel_summary.json` as
deterministic gzip streams (mtime zero, OS 255, level 9). Streams at least
65,536 bytes are split into ordered chunks of at most 61,440 bytes. Other
small raw files are copied byte for byte. `manifest.json` records every
original byte length and SHA-256, each packed component's length and hash,
the concatenated gzip length and hash, and the packer's source SHA-256.
Every archive component, including the manifest, is below 64 KiB.

The copied `qualifier/verifier` executable is **not stored**. Its original
length, SHA-256, and mode 0555 are pinned in the manifest. `verify` checks
the archive alone or also compares it byte for byte with a supplied raw
directory, including that executable. `unpack` reconstructs all text files;
if supplied a matching verifier binary, it restores the executable mode
0555 and verifies the full reconstructed directory. No alternative binary
is accepted.

The frozen `native_panel analyze OUTPUT` compares absolute path strings
inside the original run manifests. A reconstructed directory at a new path
can be checked with `verify ARCHIVE_DIR OUTPUT_DIR`, while direct native
analysis requires restoration at the original absolute path. The archive
manifest and independent post-run archive audit preserve the original
evidence identity without rewriting those frozen manifests.
