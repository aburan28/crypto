#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 10pt)
#set par(justify: false)
= Round72: row evaluation and tails
Qualified local component results · 2026-11-30 · source PR #5831

FLINT row evaluation reduced the recorded F211 instrumented-query CPU cost.
Pairing the tail alone increased cost. On the cubic workload, combining both
changes gave a CPU ratio of 0.607389 versus explicit-tail/direct evaluation.
P192 timing failed its prospective noise condition; no P192 comparison is admitted.

#table(columns: (1.35fr, 1fr, 1fr, 1fr, 1fr), inset: 4pt,
  [CPU ratio], [Explicit\ direct], [Paired\ direct], [Explicit\ FLINT], [Paired\ FLINT],
  [F211 sqrt], [1.000000], [1.064828], [0.708033], [0.716906],
  [F211 cubic], [1.000000], [1.310574], [0.694322], [0.607389],
  [P192, rejected], [1.000000], [1.057993], [1.009815], [1.025682],
)

#image("query-costs.svg", width: 100%)

Ratios are native-recorded medians of normalized batch costs: 9 rounds,
2 replicas, 2 fixed targets per repetition. P192 baseline A/A CPU difference
was 5.030816% and wall difference 5.030646%, above the fixed 5% cutoff.
The failed comparison is retained; no unchanged rerun or relaxed cutoff.

#pagebreak()
= Evidence, accounting and limits

All eight complete small/P192 files passed fresh O2 native replay. The main
comparison checked 8,916 equal result pairs, 5,944 equal same-tail surface
fingerprints and 2,158 unchanged predecessor primitive ledgers. The supplementary
checker verified 8,704 ordered journal records, complete fixture membership,
mandatory CM objects and independently recomputed summaries.

Five deliberately changed copies were rejected: scalar and witness changes
by full replay; missing prefixes, missing CM and an altered summary by the
supplementary checker. Both diagnostic builds completed without warnings.
The comparator alone is not a complete-scope certificate. The sequential
reference shares GMP field/group primitives; the structural checker performs
no curve arithmetic. This is not independent arithmetic replication.

== Complete CM controls
For every arm, all 398 full-CM solver ledgers match the corresponding original
ledgers. Complete transport costs 1,590 separately recorded outside-group field
multiplications per arm. The inherited target-only conversion is not present
in that snapshot: its 396 additional multiplications per arm are reported
separately as *source-derived accounting*, not measured counters. Raw counters
remain unchanged. Calibration is retained; cubic-root search is not expanded
in the operation ledger. No CM timing benefit was measured.

== Full stated query boundary
Timing includes guards, labels, layout, products, evaluation, tree setup,
conversions and destruction, hashing, recovery, final scalar verification,
JSON construction and exact result equality. Parsing, fixture construction,
field checks and reference qualification are separately recorded setup:
83,412,908 ns (F211 sqrt), 60,941,358 ns (cubic), 94,809,701 ns (P192).
These setup totals include four-arm qualification; they are not isolated
candidate setup prices. FLINT/GMP internals and group calls are opaque counter
units, not free work. The timings include their execution.

== Host and custody
Intel Xeon Platinum 8573C, five visible CPUs, Linux 6.18.57. Local CPU0 wrapper
reported no contention; other processes used 0.03 CPU seconds during timing.
PSI was unavailable and host visibility partial; no L2 admission. A resident
Rust compiler was SIGSTOP paused throughout native measurement and replay,
then resumed at 04:53:16.995279016Z. Pause and memory receipts are retained.
The broader root Rust library check was still running at report preparation.

Source f531d4c60a799f3671647ef37cd618f18655ef24 was published and all 64 blobs
checked before calls. Raw and qualification archives, native timing/AUDIT/SCOPE
JSON, manifests, commands, failures and figure source accompany this report.
Reproduction: README.md; exact workload and thresholds: PROTOCOL.md.
Existing local/Git custody applies; no S3 admission is asserted.

This is a two-target engineering component measurement, not a one-target
ECDLP price, fastest-implementation claim or matched-rho result. The row
backend is not Kedlaya–Umans MME. Full-order P192 extraction remains open.
The next discriminating test is a newly frozen larger-prefix workload that
separates polynomial work from fixed query guards; it has not been run here.
