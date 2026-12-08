# Guarded Rust Barrett tensor-contraction experiment

The previous reciprocal candidate reduced instruction counts on smaller fields
but increased them on larger fields. This candidate applies the same Barrett
reduction only in the existing overflow-safe batched accumulation branch and
retains the existing remainder operations in the other branch. The selection
rule follows the previous observations and is a tuning choice. [pcc:unverified]

For `p >= 2`, `m = floor(2^64/p)` fits in `u64`; for `x < 2^64`,
`q = floor(x*m/2^64)` is either `floor(x/p)` or one less. Thus `x-q*p` is
below `2p` and one conditional subtraction yields the exact remainder. The
entry point rejects non-primes and `p >= 2^32`; the existing batch guard keeps
each accumulated input in `u64`. Reciprocal setup is once per solver call.
The unbatched path and other solver operations retain existing arithmetic.
[pcc:unverified]

## Frozen comparison

Use the 28 previously inspected cases and saved basis digests from
`research/summation_split_axis_blocked_20261207`: fixture SHA-256
`4f2a77aa4998cd0e423aa491e7dc5a1a818f71ad849fa4ddc26979dbe55a49ba`, expected
SHA-256 `8e676e248fe32c28397b4c2b1e1d4ae915e433a62008d03c9666aa5546b5db06`.
These are tuning inputs, not a fresh holdout. Larger cases within each field
share a polynomial and original roots, and are correlated.

The same-binary Rust harness compares original prefix-major, merged reordered,
and guarded reciprocal candidates. The reused profiler calls the candidate
`blocked`. For each case, run a complete-basis precheck and separately profile
original, reordered, candidate and repeated original with Callgrind 3.26.0.
Each profile has a precheck and two calls per arm. Require all full basis
digests, point counts, sample coverage, function labels and repeated baseline
instruction counts to match; a mismatch, timeout or missing data invalidates
the run. Retain all raw data and reconcile it with a separately implemented
producer Rust verifier and mutation control. Independent review is pending.

The model uses 32 KiB 8-way I1, 48 KiB 12-way D1 and 1 MiB 16-way unified LL,
64-byte lines. Report `Ir`, simulated D1 misses `D1mr + D1mw`, and simulated
LL misses `DLmr + DLmw`, retaining the baseline repeat. It omits physical L3
and processor timing, and modeled counts may vary by placement. These are not
hardware counters. Instruction count does not price division versus multiply
and cannot establish a wall-time change; the busy host's wall fields are
invalid. [pcc:unverified]

The Rust candidate source SHA-256 is
`7dc4ce500b37f67a948688ec19bf79e9a16a7cec7d6b892d628f9a111040a4ca`;
the harness source is
`3e42ade25d651ddd90763aae42a32c7090b58ecc11f3e52f440543fea85137a3`;
the profiler source is
`b893b35a6cedaf266d5f07c51a4d5afeca8ce688dc221914c5a2214befa65bbc`.
Built with `rustc 1.100.1`, `-C opt-level=3`, `-C strip=debuginfo`, the
harness binary SHA-256 is
`4ed0b04b02e585dd2b758aa106e3f03ea6d6049f1a4e53e4aadaf6e5a7d303a5`;
the profiler binary SHA-256 is
`af0a4f7aaba3d5732665a064ef48f5a30862c2f4050814a01cf8186ad9d5b31d`.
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

All 28 complete bases matched saved references. Repeated original baseline
instruction and simulated L1 counts matched on every case; simulated unified
cache counts matched on 27 of 28, differing by one miss in the remaining case.
On 12 smaller-field cases, the guarded candidate used 13,113,105 versus
12,795,880 reordered instructions (2.479% more). On eight larger-field cases it
used 6,051,088 versus 6,126,529 instructions (1.231% fewer). Aggregate small
panel counts were 19,164,193 versus 18,922,409. These producer observations
do not price divisions or establish wall speed; the candidate was not
integrated. [pcc:unverified]

The [report](run-20261208T0025Z/report.pdf),
[results](run-20261208T0025Z/results.csv),
[raw profiles](run-20261208T0025Z/cases/),
[verifier](run-20261208T0025Z/verify.rs) and
[record](../../benchmarks/records/20261208T0025Z-split-domain-axis-barrett-guarded.json)
retain the evidence. The producer verifier reconciled 420 case files and
rejected a mutation; independent review is pending.
