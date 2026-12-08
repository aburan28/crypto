# Rust Barrett tensor-contraction experiment

The candidate keeps the merged tensor loop order but replaces modular
remainders in its contraction with a precomputed Barrett reciprocal. For
`p >= 2`, `m = floor(2^64/p)` fits in `u64`; for `x < 2^64`,
`q = floor(x*m/2^64)` is either `floor(x/p)` or one less. Thus `x-q*p` is
below `2p` and one conditional subtraction yields the exact remainder. The
entry point rejects non-primes and `p >= 2^32`; existing accumulation bounds
keep each reduced input in `u64`. The modulus and reciprocal are computed once
per call. Other solver operations use their existing arithmetic. [pcc:unverified]

## Frozen comparison

Use the 28 previously inspected cases and saved basis digests from
`research/summation_split_axis_blocked_20261207`: fixture SHA-256
`4f2a77aa4998cd0e423aa491e7dc5a1a818f71ad849fa4ddc26979dbe55a49ba`, expected
SHA-256 `8e676e248fe32c28397b4c2b1e1d4ae915e433a62008d03c9666aa5546b5db06`.
These are tuning inputs, not a fresh holdout. The four larger cases in each
field share a polynomial and original roots, and are correlated.

The same-binary Rust harness compares original prefix-major, merged reordered,
and reciprocal candidates. The reused profiler calls the candidate `blocked`.
For each case, run a complete-basis precheck and separately profile original,
reordered, candidate, and repeated original with Callgrind 3.26.0. Each
profile has a precheck and two calls per arm. Require all full basis digests,
point counts, sample coverage, function labels and repeated baseline
instruction counts to match; any mismatch, timeout or missing data invalidates
the run. Retain all raw data and reconcile it with a separately implemented
producer Rust verifier and a mutation control. Independent review is pending.

The model uses 32 KiB 8-way I1, 48 KiB 12-way D1 and 1 MiB 16-way unified LL,
64-byte lines. Report `Ir`, simulated D1 data misses `D1mr + D1mw`, and
simulated LL data misses `DLmr + DLmw`, retaining the baseline repeat. It
omits physical L3 and processor timing, and modeled counts may vary by
placement. These are not hardware counters. Instruction count does not price
division versus multiply and cannot establish a wall-time change; the busy
host's wall fields are invalid. [pcc:unverified]

The Rust candidate source SHA-256 is
`b36f5fb6ffc7b90f0e33d399bb262ffd729c0aa2fa988450727557b04d86cfc3`;
the harness source is
`46c44e343e8c452675fe95c5e3fde353d6f573deee80075b2375b28bcdf04ebf`;
the profiler source is
`cf551c570bb0df666e09d2b75eb8c742a0abb093a38c99f3b4eb7b6b9ac207c3`.
Built with `rustc 1.100.1`, `-C opt-level=3`, `-C strip=debuginfo`, the
harness binary SHA-256 is
`b464be8f4bb60301d48b26a51fd3f4a73a81842334807cc019e07561a0ead9b7`;
the profiler binary SHA-256 is
`f66bd4258a9faad326da4f36ff0500ecc7df84825523e8a69e3e39e29edba6ea`.
The harness uses a prebuilt helper SHA-256
`ad35fa4cc0a5e1bd31bf2a3759ef57cf3261c4bdbcb1a5c049b50d52c634f22a`;
its complete source revision was not independently pinned. Original and
reordered sibling hashes are respectively
`4330151c1626eec5170485e559bf5a3e83d9226b98da1f7dda5b2647aced22d1` and
`0563a1e407dc80388229532eba8f2df126be8383174d406cbbb1ced9d5ae99d4`.

The profiler takes fixture TSV, expected CSV, absolute harness path, Valgrind
executable, `VALGRIND_LIB` directory and a new run directory. Use the
repository benchmark recorder and retain all inputs, logs, profiles and
reports. A clean source build, fresh holdout and isolated wall-time evidence
are required for a production performance conclusion. [pcc:unverified]

## Observed diagnostic

All 28 full bases matched saved references. Baseline instruction and modeled
cache repeats matched on every case. The reciprocal loop recorded 12,434,875
instructions versus 12,795,815 for reordered across the 12 small-field cases
(2.821% fewer); for the eight larger-field cases it recorded 8,717,618 versus
6,126,496 (42.294% more). In aggregate over all 20 small cases, it recorded
21,152,493 versus 18,922,311 instructions. These producer observations do not
price divisions or establish wall speed, so the candidate was not integrated.
[pcc:unverified]

The [report](run-20261208T0018Z/report.pdf),
[results](run-20261208T0018Z/results.csv),
[raw profiles](run-20261208T0018Z/cases/),
[verifier](run-20261208T0018Z/verify.rs) and
[record](../../benchmarks/records/20261208T0018Z-split-domain-axis-barrett.json)
retain the evidence. The producer-written verifier reconciled 420 case files
and rejected a mutated result; independent review remains outstanding.
