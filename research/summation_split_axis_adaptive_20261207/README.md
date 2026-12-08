# Conditional Rust tensor blocking: frozen comparison

The previous 28-case diagnostic found that prefix blocking reduced modeled L1
data misses on larger grids but increased instructions on some larger-field
systems. This candidate keeps the 2,048-element prefix working-set bound when
bounded modular accumulation is safe and otherwise uses a single block of all
prefixes. The rule is selected from those same observations: this is a tuning
comparison, not a fresh holdout. [pcc:unverified]

Use the exact 28 fixtures and expected basis digests from
`research/summation_split_axis_blocked_20261207` (fixture SHA-256
`4f2a77aa4998cd0e423aa491e7dc5a1a818f71ad849fa4ddc26979dbe55a49ba`, expected
SHA-256 `8e676e248fe32c28397b4c2b1e1d4ae915e433a62008d03c9666aa5546b5db06`).
The eight larger cases share a polynomial and original roots within each
field; they are correlated. No broader performance conclusion follows.

The same-binary Rust harness compares original prefix-major, merged reordered,
and conditional candidate modules, and the profiler measures each followed by
a repeated original baseline. The profiler's `blocked` labels refer to this
conditional candidate. Every profile has a precheck and two calls per arm;
full basis equality, all digests, case coverage, cache geometry, event names
and repeat-baseline instructions must match. Failures, timeouts, missing data,
or mismatches invalidate the run. Retain all profiles and errors and reconcile
them with a producer-written Rust verifier and mutation control. Independent
review is outstanding.

Use Callgrind 3.26.0 with the prior model: 32 KiB 8-way I1, 48 KiB 12-way D1,
and 1 MiB 16-way unified LL, with 64-byte lines. Record `Ir`, `D1mr + D1mw`
and `DLmr + DLmw` for all arms and baseline repeat. These are simulated events,
not hardware counters; the model omits physical L3 and processor timing.
Address placement may affect modeled misses, and the busy host's wall fields
are invalid. The candidate is not eligible for a production performance claim
without a clean source build and isolated timing.

The exact candidate source SHA-256 is
`4f33deb030159e88fc4eee33cb3f097de0ac0436646a083bbd07afdcd0969394`;
the harness source is
`7b256da8f10415679f4c42f2712a608db9b85bbb7c5b568066e57f4020dbc2fc`;
the profiling source is
`080da51a9dacf62f22e2dcd7c6e3be0e16c1636c975438ab6172c33cb1f91222`.
The harness was built with `rustc 1.100.1`, `-C opt-level=3`, and
`-C strip=debuginfo`; its binary SHA-256 is
`8564b676161317eea4151ad3aa08415aaab11cb2b8191eb5fb0abcc9f280fdd0`.
The profiler binary SHA-256 is
`35c05843a20386cf0e6160a5b5ef1d4ebec8257b6194b08e5a695c17113e469d`.
The prebuilt helper library SHA-256 is
`ad35fa4cc0a5e1bd31bf2a3759ef57cf3261c4bdbcb1a5c049b50d52c634f22a`;
its complete source revision was not independently pinned. The baseline and
reordered sibling sources have SHA-256
`4330151c1626eec5170485e559bf5a3e83d9226b98da1f7dda5b2647aced22d1` and
`0563a1e407dc80388229532eba8f2df126be8383174d406cbbb1ced9d5ae99d4`.

The profiler takes fixture TSV, expected CSV, absolute benchmark binary,
Valgrind executable, `VALGRIND_LIB` directory and a new run directory. Use the
repository benchmark recorder, preserve all raw files and report results as
conditional producer observations. [pcc:unverified]

## Observed diagnostic

All 28 full basis outputs matched. Repeated baseline instruction counts
matched in all cases; modeled L1 and unified-cache counts matched in 27 of 28.
Conditional blocking reduced simulated L1 misses versus reordered on five of
the eight larger cases. On the larger-field width-58 case it still had about
22.95 times the original loop's modeled misses. It used 19,143,351 instructions
across the small panel versus 18,922,311 for reordered, an aggregate 1.168%
increase; all 20 cases recorded more instructions. This producer-written,
post-hoc simulation does not establish wall-time performance, and the
conditional candidate was not integrated. [pcc:unverified]

The [report](run-20261208T0003Z/report.pdf),
[results](run-20261208T0003Z/results.csv),
[raw profiles](run-20261208T0003Z/cases/),
[verifier](run-20261208T0003Z/verify.rs) and
[record](../../benchmarks/records/20261208T0003Z-split-domain-axis-adaptive.json)
retain the evidence. The verifier reconciled 420 case files and rejected a
mutated result; it is producer-written and not an independent signed replay.
