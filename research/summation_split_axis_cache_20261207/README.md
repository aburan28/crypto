# Modeled cache behavior for the Rust tensor loop order

This diagnostic probes whether the merged tensor loop order's changed memory
access pattern may matter on larger, still-supported S4 grids. It uses
Callgrind's cache simulator, not hardware counters or wall time. The simulator
models a 32 KiB 8-way instruction cache, a 48 KiB 12-way data cache, and a
1 MiB 16-way unified last-level cache, all with 64-byte lines. These match
the local CPU's reported L1 instruction, L1 data and L2 geometry, but the
two-level model omits the physical L3 and other processor effects.

## Frozen input and procedure

Before any solver replay or profile, the panel is fixed at eight cases: the
previously inspected width-11 S4 polynomial for each of fields 4099 and
4294967291, with its 11 original domain elements retained and extended to
widths 16, 32, 48 and 58. Each width gets its own deterministic domain; all
three variables use the same domain. Width 58 gives 195,112 grid entries,
below the solver's 200,000-entry limit. The cases within each field share
the same polynomial and original roots, so they are correlated, not eight
independent workload families.

For decimal P and W, the generator uses the first eight SHA-256 bytes as a
big-endian SplitMix64 seed for the exact ASCII string without a newline:
`split-domain-axis-cache-v1|master=bf7491c208e63a5d|prime=P|width=W|stream=fixture`.
The remaining generation details are in `generate.rs`. The source panel has
SHA-256 `f524523846a82d694c4f9b743924353fc869b8fc48f9531eb4a198f4e13c48ff`;
the expanded fixture has SHA-256
`4121d7e592b69796b576c8e4561eddb0feb22bde036308e2f241266c18cc7e81`;
and the generator has SHA-256
`6852909e5540601b2316d1de4068ff6c808f4b8e7f666ac9d2ae1e743e38213d`.

For each case the Rust orchestrator first runs `--verify-only`, then profiles
baseline, candidate and repeated baseline separately with Callgrind 3.26.0,
collection initially disabled and function toggles at `*baseline::basis`,
`*axis_reorder::basis`, and `*baseline::basis`. Each profile uses `1`, giving
one precheck and two calls per arm. It checks complete basis equality,
per-call digests, sample coverage, cache geometry, event names and the
repeated baseline instruction count. It reports `Ir`, simulated data-L1
read-plus-write misses (`D1mr + D1mw`) and simulated unified-cache
read-plus-write misses (`DLmr + DLmw`), retaining both baseline controls.
Modeled miss counts may vary with address placement; neither a difference nor
a match establishes actual hardware performance.

A case where the baseline explicitly refuses more than 256 interpolation
points is retained as censored. Other verification failures, timeouts, changed
bases, changed repeated-baseline instruction counts or missing profile data
invalidate the run. Every input, profile, CSV, log and failure is retained.
The binary uses `RAYON_NUM_THREADS=1`. No wall-time result may be inferred
from the contended host or from this simulator.

The Rust orchestrator source SHA-256 is
`0f3c5330c678127589e3adcb789911d4c203ae91fd6529db4a38b261836001b1`;
its initial binary SHA-256 is
`6cdce5eb6725cbcf8e27afd28e8400d337e7d9f167424002e2c89217be33e8a4`.
The paired benchmark binary is the prior screen's SHA-256
`97b3fdd5817b69db9e7022f5ff887c48cddf76cc03fc626fb8545b93e1b39387`.
It uses source copies compiled as sibling modules with hash-pinned prebuilt
helpers whose complete source revision was not independently pinned. A clean
source build and separate review remain necessary.

The orchestrator takes fixture TSV, absolute benchmark binary, Valgrind
executable, `VALGRIND_LIB` directory and run directory as arguments. It creates
a new `cases/` directory. Run it under the repository benchmark recorder and
retain failures; this producer-written model is not an independent signed
replay or a substitute for isolated timing.

## Local model result

The [report](run-20261207T2336Z/report.pdf) and adjacent files retain the
producer-checked simulation. All eight cases returned matching full bases.
Candidate instructions were lower in all eight, while simulated L1 data
misses were higher in all eight, with candidate/baseline ratios from 1.068
to 24.998. Baseline repeats matched for instructions and modeled data-cache
misses. A second producer-written Rust verifier re-read the case files and
rejected one changed count in a copy. This is a cache-model warning, not a
measured wall-time regression, and has not had independent review.
`[pcc:unverified]`

The verifier source is `run-20261207T2336Z/verify.rs` and uses the repository
`sha2` dependency. Its SHA-256 is
`29ecc2608a9db38d6ac046014e2fafb0d48b1aa58323a1a7ef8a89aa56b33a50`.
After building a `sha2`-using example, set `SHA2_RLIB` and `DEPENDENCY_DIR`
to the matching compiled library and dependency directory, then run:

```sh
rustc --edition=2021 -O research/summation_split_axis_cache_20261207/run-20261207T2336Z/verify.rs --extern "sha2=$SHA2_RLIB" -L "dependency=$DEPENDENCY_DIR" -o /tmp/axis-cache-verify
/tmp/axis-cache-verify research/summation_split_axis_cache_20261207/fixtures.tsv research/summation_split_axis_cache_20261207/run-20261207T2336Z
```
