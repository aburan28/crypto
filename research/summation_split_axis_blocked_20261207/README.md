# Bounded Rust tensor loop comparison

This preregisters a diagnostic comparison of the pre-reorder prefix-major
loop, the merged reordered loop, and a prefix-blocked candidate. The candidate
limits the combined input/output tensor working set per group to 2,048 `u64`
elements (16 KiB) when possible; it always admits at least one prefix. It
retains the exponent accumulation order for each output. This threshold was
chosen after inspecting the cache diagnostic in PR #7234 and is a tuning
choice, not a universal hardware claim.

The 28 cases combine the 20 previously inspected small S4 systems with the
eight previously inspected larger cache cases. Neither panel is a fresh
holdout; the four large cases in each field share a polynomial and original
roots. Their results do not establish general performance. [pcc:unverified]

Each case runs a full-basis equality precheck, followed by separate Callgrind
3.26.0 profiles of baseline, reordered, blocked, and repeated baseline. All
three implementations are sibling Rust modules in one optimized binary and use
the same prepared input and helpers. Each profile performs one precheck and
two calls per arm; all per-call basis digests and point counts must match the
saved reference. Repeated baseline instruction counts must match exactly.
All failures, timeouts, missing profiles, or digest mismatches invalidate the
run. The producer-written checks are not an independent signed replay.

The simulation has 32 KiB 8-way I1, 48 KiB 12-way D1, and 1 MiB 16-way
unified LL caches, with 64-byte lines. Report `Ir`, `D1mr + D1mw`, and
`DLmr + DLmw`; retain the repeated baseline for all metrics. The two-level
model represents local L1/L2 geometry but omits the physical L3 and processor
timing. Simulated misses can vary with address placement, are not hardware
counters, and do not establish wall-time speed. Wall times on the contended
host are invalid. A source build and clean isolated timing remain necessary.

The benchmark was built with `rustc 1.100.1`, `-C opt-level=3`, and
`-C strip=debuginfo`. The helper library is prebuilt with SHA-256
`ad35fa4cc0a5e1bd31bf2a3759ef57cf3261c4bdbcb1a5c049b50d52c634f22a`;
its complete source revision was not independently pinned. The benchmark
binary SHA-256 is
`e0cae80afc199c2c892e25e15e773506828befaca19e8fb0a927817edafbbfa4`;
the profiling binary is
`bb8e3629282bff837c2160efa26408db2d464c7d29ff43f5e0aa16a275603c63`.

Frozen source and input SHA-256 values:

| File | SHA-256 |
| --- | --- |
| `baseline.rs` | `4330151c1626eec5170485e559bf5a3e83d9226b98da1f7dda5b2647aced22d1` |
| `reordered.rs` | `0563a1e407dc80388229532eba8f2df126be8383174d406cbbb1ced9d5ae99d4` |
| `blocked.rs` | `e14e2e5bc8bd78236e59795a756d320e9fa284126beb0276734cc883f1caa6e9` |
| `small.tsv` | `f524523846a82d694c4f9b743924353fc869b8fc48f9531eb4a198f4e13c48ff` |
| `large.tsv` | `4121d7e592b69796b576c8e4561eddb0feb22bde036308e2f241266c18cc7e81` |
| `fixtures.tsv` | `4f2a77aa4998cd0e423aa491e7dc5a1a818f71ad849fa4ddc26979dbe55a49ba` |
| `expected.csv` | `8e676e248fe32c28397b4c2b1e1d4ae915e433a62008d03c9666aa5546b5db06` |
| `examples/split_domain_axis_blocked_bench.rs` | `dc87facf4941462488651cfe2fdd70b28154d478612d4c4bbcc08b67b5133171` |
| `examples/split_domain_axis_blocked_profile.rs` | `907b23568e79931b910a4bdb39a3f4505c1e333206f9eb53be727aead867b29c` |

The profiler accepts the fixtures, expected CSV, absolute benchmark binary,
Valgrind executable, `VALGRIND_LIB` directory and a new run directory. Run it
under the repository benchmark recorder, retaining raw profiles and logs. The
candidate is eligible for a reviewable production proposal only if the
measured tradeoff warrants it; this diagnostic does not measure wall time.

## Observed diagnostic

On the 28 previously inspected cases, full basis results matched saved
references and all baseline repeats matched in instructions and both simulated
miss counts. On the eight larger cases, blocked had fewer simulated L1 data
misses than reordered in all eight, but 1.037–1.125 times the original loop's
count. On the 20 small cases, blocked used 18,981,858 instructions versus
18,922,311 for reordered in this same-binary comparison: 0.315% more in total.
Twelve cells had fewer blocked instructions and eight had more, with a maximum
17.209% per-cell increase. The blocked candidate also had substantial
instruction regressions on large grids in the larger field. These producer
observations do not establish wall speed and do not justify replacing the
merged loop without further work. [pcc:unverified]

The [report](run-20261207T2351Z/report.pdf),
[raw profiles](run-20261207T2351Z/cases/),
[results](run-20261207T2351Z/results.csv),
[producer verifier](run-20261207T2351Z/verify.rs) and
[benchmark record](../../benchmarks/records/20261207T2351Z-split-domain-axis-blocked-profile.json)
retain the diagnostic. The verifier reconciled 420 case files and rejected a
mutated result. The first setup invocation failed before any solver ran because
the local Valgrind path was wrong; its invalid record and logs are retained.
