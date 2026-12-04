# Round72 paired clipped tails and row multipoint evaluation

Prospective protocol, 2026-11-30. Successor to the immutable coordinate-input
extractor in `../p192_round72_extractor_20261130` (source #5808, results #5814).
This tests two concrete implementation leads against its complete control set.
Public/toy coordinates only; no private or production target is used.

## Four arms and exact boundary

Arm 0 is the inherited explicit-tail/direct evaluator. Arm 1 changes only the
tail to paired clipping. Arm 2 changes only evaluation to FLINT row multipoint.
Arm 3 combines both. `--solve INPUT OUT ARM` takes curve/field, G, Q, P, U,
r, public alpha/beta, width and coverage, as in the predecessor. The solver
never receives a generating scalar or the direct-reference result. Guards,
label verification, witness recovery and final [k]G=Q verification are retained.

For m=2b+1, the paired arm uses ceil(coverage/m) blocks centred at b+i*m.
The final block may extend beyond the prefix. Every centre or signed baby
candidate j is accepted only if j<coverage. The intervals c-b..c+b are
disjoint and cover the prefix; the inherited nonrational 2P guard still excludes
paired-formula poles and opposite-sign x collisions. Extra zeros from clipped
indices, including residues wrapping modulo r, may cause leaf scans but cannot
produce an out-of-range witness. Signed additions for clipped candidates are
still charged. No zero is assumed to imply an in-range witness.

For each surface A(T,V)+W B(T,V), write each channel as sum a_i(T)V^i.
G,Q and their baby points are rational, so T,V,W lie in Fp. Split each Fp2
coefficient into constant and quadratic-generator coordinates, evaluate each
nonzero Fp row at all T values, reconstruct Fp2, and Horner-combine in V.
One FLINT product tree is built per solver call and reused across channels,
rows and chunks. Leaf evaluation remains direct. This standard row method is
not a Kedlaya–Umans backend and implies no new complexity theorem.

Both backends hash every ordered (chunk start, baby index, canonical surface
value) through streaming SHA256. Equal-tail arms must have identical transcripts
and zero sets, in addition to equal witness/scalar outputs across all four arms.
The transcript uses decimal coefficients, comma delimiters, colon-separated
indices and newline records; zero has no coefficient token. It stores no
full-coverage table. A SHA256 comparison is a fingerprint, not a formal proof.

## Frozen finite scope

Retain every predecessor case: all k=0..r-1 on F11/r7, F17/r19, F211/r199,
two original layouts, U=G; U=O and U=2(G-Q) denominator controls for k>1;
changed scalar, rational shift and wrong-j-sign rejection; complete CM
transport and target-only CM for all 199 scalars and both layouts. Retain all
24 historical P192 planted-U rejections, nine synthetic recoveries, and three
actual public target outcomes at coverage 27, b=4. Do not drop a failing arm.

Additional F211 prefix controls: all 199 scalars, both layouts, coverage 1
and 198, U=G. Additional P192 controls: coverage {1,26,28}, b=4 and synthetic
k=1-1/s for s in {2,26,27,28,31,35}, U=G. Recovery must occur exactly when
s<coverage. Every result is checked against a separate sequential point walk.
Fixture k is used only outside solve. The arithmetic primitives are shared
with the reference; this is not independent arithmetic replication.

Development before freeze is limited to F11 k=0..3, both layouts and prefixes
1 and 6. Complete tests execute only after source publication and freeze of
the separately copied qualifier. Native audit compares all original arm-0
primitive stage ledgers against the prior raw result, apart from the newly
charged transcript stage. All four arms retain their full result JSON and
incremental JSONL. Result parsing uses a stream, fixing the old 4 MiB reader
limit in this successor without changing frozen predecessor files.

## Cost boundary and timing matrix

The measured prior stage profile motivates the experiment: F211 standard
sqrt queries used 1,513,514 outside-group field multiplications; cubic used
616,494 and a 57-index explicit tail, versus four indices for sqrt. These are
separate operation units, not equivalent total costs or timing predictions.

Preserve group and outside-group field counts and add FLINT tree, conversion,
row, dense-slot and teardown counts. FLINT-internal arithmetic, allocations
and GMP internals are opaque. One row call is not one field operation. Full
timings include these operations rather than silently treating them as free.

Native `--timing OUT` runs three fixed two-query workloads: F211 sqrt and
cubic layouts at full coverage with k={2,73}, and P192 coverage 28/b=4 with
s={26,28}. Each query includes all solver guards, labels, layout, products,
evaluation, transcript encoding/hashing, tree setup/conversion/destruction,
scalar recovery/final verification, JSON construction and exact equality to
its prequalified arm result. Fixture generation, primality-independent field
checks, direct reference and four-arm qualification are separately timed as
setup. JSON disk output is outside the timed query; Q input parsing is in the
setup. Timings therefore describe this instrumented component boundary.

Calibration doubles repetitions from 1 to at most 256 until a two-query
batch reaches 50 ms process CPU time. Retain every calibration call and use
its final count for that arm. Nine rounds run all eight slots (four arms,
two A/A replicas) in deterministic rotating/reversing order. No PRNG or seeds
are involved. Record CLOCK_PROCESS_CPUTIME_ID and monotonic wall nanoseconds.
Median is the sorted upper middle observation, including for even counts.

Per-arm A/A admission requires relative median CPU and wall differences <=5%
and median paired CPU discrepancy <=10%. Comparison requires both that arm
and arm 0 to pass. Record every failure with the raw observations; do not rerun
an unchanged workload to obtain admission. The CPU ratio is arm median divided
by arm-0 median; below one means less time within this boundary. Local isolation
must also be uncontended before interpreting a timing comparison. No L2,
fastest-external-tool, matched-rho or asymptotic claim is made.

## Execution, replay and custody

Build C++20/GMP/OpenSSL/FLINT. Debian FLINT package is 3.1.3-2; its header
reports 3.1.0. Use the installed legacy `_evaluate_fmpz_vec_fast_precomp`
API, not the different generic vector dispatcher. All conversion buffers are
canonical, output buffers distinct, and the tree is freed with its original
root count. Native run is one process, CPU0 under isolated_bench, 2 GiB virtual
memory, 120 seconds per command, no parallel heavy work, no cloud jobs.
Run each small/P192 arm once, audit all eight results, then timing once only
if audit passes. A failure stops dependent stages and is preserved. Repairs
require a new prospectively named version/run.

Fresh-source O2 diagnostic replays every deterministic result exactly and
cross-checks the full matrix. Separately mutated scalar and witness copies
must fail native replay. Timings are not deterministic replay outputs.
Publish raw results, manifests, failed attempts and reports. Existing explicit
local execution and local/Git custody carry forward; S3 admission remains
unavailable and is not asserted. Bench records preserve this limitation.

## Sources checked

Read the full predecessor source/protocol/results and Round71
`../cm-isogeny-attack-20261107/round71-p192/surface-product-proof.md`.
Pinned FLINT v3.1.3 commit a300f5a741b8f12cf9b6d4236631f62260f805a4:
[evaluate_fmpz_vec.c](https://github.com/flintlib/flint/blob/a300f5a741b8f12cf9b6d4236631f62260f805a4/src/fmpz_mod_poly/evaluate_fmpz_vec.c)
and [tree.c](https://github.com/flintlib/flint/blob/a300f5a741b8f12cf9b6d4236631f62260f805a4/src/fmpz_mod_poly/tree.c),
plus installed headers. Source SHA256 respectively
24837cfa441d00670a4b1ce75da9abf11c821f3c301a7c36042a3cba7b92f0cc and
77ab013f6a2e48ea5f7e3488c00100fc0996d09b1064db5cf94c4d9e73c73741.
Current web documentation warns of a rewrite and omits this low-level API;
the pinned implementation determines the chosen interface and tree lifetime.
Initial guessed source filenames returned 404; actual directory inspection
resolved them. No novelty claim is made. Research-KB/Conductor executables
remain unavailable; documented repository fallback applies.

CM evidence remains separate: full F211 transport previously preserved every
solver ledger and added conversion cost. P192 c_pi=1 and the retained long
degree311 ideal-class order do not supply a cheap CM cycle or an extractor.
The new complete CM controls test whether backend changes alter that observed
cost relationship. Full-order P192 extraction and KU implementation remain open.
