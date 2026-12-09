# Frozen local SAT toolchain

This directory freezes the source and executable identities for the primary
solver arms before any registered E40 formula is generated or read by a
solver. The executable bytes remain local build products; their hashes and
complete source recipes are in `BUILD_RECEIPT.json`.

The CryptoMiniSat arm reuses `tools/b0-ext-solvers` and its committed lockfile.
Prepare the crates.io `cryptominisat/5.8.0` source with the repository's
`0001-stats-limits-nosqlite-cstdint.patch` and the prior selector study's
`0002-disable-mpi-discovery.patch`, then build with the pinned Rust and CMake
versions in the receipt. The wrapper provides one-thread CNF and native-XOR
arms, counters, a conflict limit, and only the semantic model prefix.

The proof-producing arm is the upstream CaDiCaL `rel-3.0.1` release built by
`./configure && make -j2`. Invoke it with `--no-binary FORMULA PROOF`. The
checker is the repository-vendored `drat-trim` source at upstream commit
`2e3b2dc`, compiled on this Linux host with:

```text
cc -D_GNU_SOURCE -std=c99 -O2 drat-trim.c -o drat-trim-2e3b2dc
```

The `-D_GNU_SOURCE` declaration is required for the Linux `getc_unlocked`
prototype under strict C99. A synthetic contradictory-unit formula completed
with CaDiCaL exit 20 and a fresh `drat-trim` `VERIFIED` verdict. No registered
formula was involved in that control.

The local absolute executable paths are intentionally frozen. The bounded
runner must reject a path, size, or SHA-256 mismatch before a scientific call.
S3 custody is disabled by user direction; outcome artifacts are retained in
Git.
