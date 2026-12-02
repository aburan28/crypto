# Round72 four-arm results

The FLINT row evaluator reduced the recorded instrumented-query CPU cost on
both F211 layouts. Pairing the clipped tail alone increased cost; combining
it with FLINT gave a CPU ratio of 0.607389 on the cubic workload. The P192
timing comparison did not pass the prospective A/A threshold. Full CM
transport preserved the solver operation ledger in every tested case.

These are engineering measurements on two fixed coordinate targets per
workload. They are not a one-target ECDLP price, matched-rho comparison,
fastest-implementation claim or new asymptotic result. Scalar extraction for
the full P192 instance remains open; this row backend is not Kedlaya–Umans MME.

## Measured boundary and outcomes

Run `local-20261130-a`, frozen source
`f531d4c60a799f3671647ef37cd618f18655ef24`, published in
[source PR #5831](https://github.com/isogeny-labs/crypto/pull/5831) before execution.
All 64 source-publication blobs were checked against local bytes. Each
instrumented query includes guards, labels, layout, products, evaluation,
tree setup/conversion/destruction, transcript, recovery, final verification,
JSON construction and exact result equality. Parsing, fixture construction,
field checks and reference qualification are outside that query boundary and
separately recorded as setup. Setup CPU totals were 83,412,908 ns for F211
sqrt, 60,941,358 ns for cubic and 94,809,701 ns for P192; these totals include
four-arm qualification and cannot be read as isolated candidate setup prices.

Each entry below is the median of 18 normalized batch timings: nine rounds,
two A/A replicas, each repetition containing two fixed targets. CPU ms/query
is a unit conversion of the native nanosecond value; ratios are copied from
the native runner. Every calibration batch and sample is retained.

| Workload | Arm 0 explicit/direct | Arm 1 paired/direct | Arm 2 explicit/FLINT | Arm 3 paired/FLINT |
|---|---:|---:|---:|---:|
| F211 sqrt, CPU ms/query | 6.985651 | 7.438514 | 4.946072 | 5.008053 |
| CPU ratio to arm 0 | 1.000000 | 1.064828 | 0.708033 | 0.716906 |
| F211 cubic, CPU ms/query | 3.804927 | 4.986638 | 2.641843 | 2.311072 |
| CPU ratio to arm 0 | 1.000000 | 1.310574 | 0.694322 | 0.607389 |
| P192 prefix 28, CPU ms/query, **unadmitted** | 7.808685 | 8.261531 | 7.885325 | 8.009227 |
| Raw CPU ratio, **unadmitted** | 1.000000 | 1.057993 | 1.009815 | 1.025682 |

All F211 cells pass the declared A/A conditions. P192 arm 0 has CPU relative
median difference 0.050308156400960424 and wall difference
0.050306459540629955, both above the frozen 0.05 limit. Although the other
three arms pass their own A/A conditions, none has an admitted comparison
against that baseline. The failed condition is retained without an unchanged
rerun or a relaxed cutoff. P192 timing values are excluded from admitted
progress metrics. Observed ranges in the figure are not confidence intervals.

![Recorded timings and CM controls](query-costs.svg)

The timing wrapper was uncontended on CPU0: other processes used 0.03 CPU s
during its 17.566942 s command. Host: Intel Xeon Platinum 8573C, five visible
logical CPUs, Linux 6.18.57. PSI was unavailable and host visibility partial;
there is no L2 admission. A resident Rust compiler was explicitly SIGSTOP
paused throughout measurement and replay, then resumed at 04:53:16.995279016Z.
Its pause/memory receipts are retained. No compiler CPU work overlapped the
native window. This local condition is not a dedicated bare-metal claim.

## Complete correctness and CM evidence

Every arm retains all 450 standard small-curve cases, 876 denominator
controls, 398 complete-CM and 398 target-only-CM cases, 796 new F211 prefix
controls, 36 original P192 cases and 18 new P192 prefix controls. The main
native comparison checked 8,916 cross-arm result pairs, 5,944 same-tail
surface fingerprints and 2,158 unchanged predecessor primitive ledgers.

Fresh O2 native replay matched all eight complete result files. The separate
scope checker verified all 8,704 journal records, exact fixture membership,
mandatory CM objects and recomputed summaries. Changed scalar and witness
copies failed full replay. Missing prefixes, missing CM objects and altered
summary copies failed the supplementary checker with their expected errors.
The comparator alone is not a complete-scope or independent arithmetic
certificate. The direct reference shares GMP field/group primitives; the
supplementary checker performs structural/counter checks, not curve arithmetic.

Full CM transport matched all 398 solver ledgers in **each** arm and incurred
1,590 separately recorded outside-group field multiplications per arm.
The inherited target-only control snapshots costs before its final psi(Q)
conversion. Its additional 396 multiplications per arm are therefore reported
as **source-derived accounting**, not measured counters; saved raw counters
are unchanged. The source-derived total over four arms is 1,584. Recorded CM
calibration is retained; its cubic-root search is not expanded into the
operation ledger. There is no measured CM timing benefit in this study.

Group operations, FLINT-internal arithmetic, allocations and GMP internals
are opaque units in the operation ledger. Whole instrumented timings include
them; a FLINT row call is never priced as one field multiplication. Reported
logical slots are not peak process memory. The per-workload targets and
normalization are fixed in [PROTOCOL.md](PROTOCOL.md).

## Reproduction and next obligation

[RUN.md](RUN.md) describes execution and retained failures. Archives and
reproduction commands are in [README.md](README.md). Direct data links:
[native comparison](publication/AUDIT.json), [timing](publication/timing.json),
[complete scope](publication/SCOPE.json), and [archive hashes](publication/RESULT_INPUTS.sha256).
All native builds and their failed setup attempts are retained. The broader
repository Rust library check remains in flight at report preparation after
sparse-file recovery and a memory-limited attempt; native replay is complete.
Existing local/Git custody applies; S3 admission is not asserted.

The discriminating follow-up is a prospectively frozen larger-prefix P192
study that measures polynomial work separately from fixed query guards, while
retaining the same complete correctness obligations. This is a new workload,
not a retry of the rejected small-prefix timing. The current result does not
establish that larger-prefix behavior or solve full-order extraction.

The engineering component display and benchmark progress are updated from
these native records. Validated whole-pipeline tables A–C, curve identities,
matched-rho prices and the earlier degree311/CM figures are unchanged because
this experiment supplies none of those missing measurements.
