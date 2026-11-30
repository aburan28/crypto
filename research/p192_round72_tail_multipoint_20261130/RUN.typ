#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 9.5pt)
= Local four-arm execution
Run local-20261130-a · bench record 20261130T0447Z-p192-round72-tail-multipoint

All eight correctness commands, the native comparison and timing command
exited zero. Fresh O2 replay matched every result file; five intentionally
changed copies were rejected. Complete scope and ordered journals passed.

#image("query-costs.svg", width: 100%)

== Execution and retained conditions
Source f531d4c60a799f3671647ef37cd618f18655ef24 was published in PR #5831 and
64 blobs verified before calls. Each scientific command had a 120 s deadline,
2 GiB virtual-memory cap and CPU0 isolation. Native C++/GMP/FLINT performed
all research computations; Python wrappers recorded metadata and drew this figure.
Inputs are exhaustive tiny controls and fixed public/synthetic fixtures, with
no randomized sampling. Exact scope and commands are in PROTOCOL.md/README.md.

The timing command was uncontended locally (other CPU 0.03 s; wall 17.566942 s)
on Xeon Platinum 8573C, Linux 6.18.57, five visible CPUs. PSI was unavailable,
visibility partial, and no L2 admission claimed. The resident Rust build was
paused through the native window, then resumed at 04:53:16.995279016Z.

== Observed failures and qualifications
P192 baseline CPU/wall A/A differences exceeded 5%; its comparisons were
rejected without an unchanged repeat. Earlier missing FLINT headers, sparse
Rust prerequisites, a near-memory-limit build stop and metadata option/key
errors are retained. The single-job root check remained running at preparation.
Complete CM transport costs are recorded; the omitted target-only conversion
is separately source-derived. Arithmetic primitives are shared with the
reference. There is no S3 admission. Raw trees, all failed copies, native
summaries and hashes are retained in publication/; RESULTS.md gives interpretation.
