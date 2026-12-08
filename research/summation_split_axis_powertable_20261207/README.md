# Prefix-local Rust power-table experiment

The earlier tensor loop-order diagnostic found a modeled cache tradeoff on
larger grids. This candidate precomputes powers for each coordinate and then
processes one prefix at a time, keeping tensor access prefix-local while
reusing powers. The table is used only when there is more than one prefix and
`new * old <= 8192` elements (at most 64 KiB); otherwise the merged reordered
loop runs. Checked multiplication guards table size. Each output still receives
its terms in exponent order and uses the existing overflow guard for deferred
reduction. This design was chosen after inspecting prior results. [pcc:unverified]

## Frozen comparison

Use the 28 previously inspected cases and saved basis digests from
`research/summation_split_axis_blocked_20261207`: fixture SHA-256
`4f2a77aa4998cd0e423aa491e7dc5a1a818f71ad849fa4ddc26979dbe55a49ba`, expected
SHA-256 `8e676e248fe32c28397b4c2b1e1d4ae915e433a62008d03c9666aa5546b5db06`.
These are tuning inputs, not a fresh holdout. The four larger cases within
each field share a polynomial and original roots, so they are correlated.

A same-binary Rust harness compares the original prefix-major loop, the merged
reordered loop, and the proposed table loop. The profiler calls the candidate
`blocked` for continuity with the prior harness. For each case it runs a
complete-basis precheck and then separately profiles original, reordered,
candidate and repeated original with Callgrind 3.26.0. Each profile has a
precheck and two calls per arm. Full basis digests, points, sample coverage,
function labels, event names and repeated baseline instruction counts must
match; a mismatch, timeout or missing data invalidates the run. Retain all raw
profiles and verify them with a separately implemented producer Rust checker
and a mutation control. Independent review is still required.

The model has a 32 KiB 8-way I1, 48 KiB 12-way D1 and 1 MiB 16-way unified LL
cache, with 64-byte lines. Report instruction counts `Ir`, simulated D1 data
misses `D1mr + D1mw`, and simulated LL data misses `DLmr + DLmw` plus the
repeated baseline. This two-level model omits the physical L3 and processor
timing; simulated counts can vary with placement and are not hardware
counters. Wall fields on the contended host cannot measure speed. [pcc:unverified]

The Rust candidate source SHA-256 is
`2a82b175cf92785f8007a2870ab59de4be1feaf54e21af9a7517f1ea85d06ac0`;
the harness source is
`00b6b328710c9ec6b11fb919d39e6534cd34be119b11d554cafc743b6655849d`;
the profiler source is
`2c8aa7871fce5ea7e71e7bb8b26ebf7351255ff6f07ec7b38edc9a0e495ac5c2`.
With `rustc 1.100.1`, `-C opt-level=3`, `-C strip=debuginfo`, the harness
binary SHA-256 is
`3bca82532de026bfa3312800e09c835de40cd0411d3e609260cc30fc156b74d3`;
the profiler binary SHA-256 is
`0e1153afe25c3bdd686e904c3b3032f1e697b0ba966bcf945cbc20375fda5db8`.
The harness uses a prebuilt helper with SHA-256
`ad35fa4cc0a5e1bd31bf2a3759ef57cf3261c4bdbcb1a5c049b50d52c634f22a`;
its complete source revision is not independently pinned. The original and
reordered sibling source hashes are respectively
`4330151c1626eec5170485e559bf5a3e83d9226b98da1f7dda5b2647aced22d1` and
`0563a1e407dc80388229532eba8f2df126be8383174d406cbbb1ced9d5ae99d4`.

The profiler takes fixture TSV, expected CSV, absolute harness path, Valgrind
executable, `VALGRIND_LIB` directory and a new run directory. Run it under the
repository benchmark recorder and retain all inputs, logs, profiles and
reports. A clean source build, a fresh holdout and isolated wall-time evidence
are required for a production performance conclusion. [pcc:unverified]

## Observed diagnostic

The full bases matched on all 28 cases, and the repeated original baseline
matched in instructions and both modeled cache counts. The power-table loop
had fewer simulated L1 data misses than reordered in seven of eight larger
cases; its simulated miss counts were 1.070–1.126 times the original loop.
The power-table loop used 20,695,805 instructions on the 20 small cases,
versus 18,931,896 for reordered, a 9.317% increase in aggregate and an
increase on all 20 cases. These post-hoc producer observations do not establish
wall speed; the candidate was not integrated. [pcc:unverified]

The [report](run-20261208T0012Z/report.pdf),
[results](run-20261208T0012Z/results.csv),
[raw profiles](run-20261208T0012Z/cases/),
[verifier](run-20261208T0012Z/verify.rs) and
[record](../../benchmarks/records/20261208T0012Z-split-domain-axis-powertable.json)
retain the evidence. The verifier reconciled 420 case files and rejected a
mutated result; it is producer-written, not an independent signed replay.
