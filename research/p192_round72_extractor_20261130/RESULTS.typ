#set page(paper: "a4", margin: 17mm)
#set text(font: "DejaVu Sans", size: 10pt)
#set par(justify: false)
= Round72 extraction and the CM control
Native exact results · 2026-11-30 · Run local-20261130-a

The coordinate-input extractor passes the complete original finite scope and
all prescribed P192 prefix tests. Full CM transport on F211 preserves every
witness set and recorded solver ledger; this use adds transport work without
reducing the extraction work counted here.

#table(columns: (3fr, 2fr), inset: 6pt,
  [*Control*], [*Exact result*],
  [All finite targets, two layouts], [450/450 scalar answers],
  [Finite zero-denominator controls], [876/876 reject recovery],
  [Complete CM / target-only CM], [398/398 pass in each arm],
  [Historical P192 planted U], [24/24 reject zero denominator],
  [Synthetic P192 prefix targets], [9/9 recover and verify],
  [Actual public P192 targets], [3/3 no hit in indices 0–26],
)

The synthetic targets deliberately place their witness in the prefix. The
candidate receives Q only by coordinates; the generating scalar belongs to
the harness. A prefix no-hit says nothing about the other indices.

#image("cm-costs.svg", width: 100%)

F211 has psi(x,y)=(14x,y), eigenvalue 106 modulo 199. Complete transport of
G,Q,P,U preserves k. Transforming Q alone returns 106k relative to unchanged
G. All 398 complete transports preserve the entire per-target solver ledger.
Transport adds 1,590 field multiplications, plus public calibration (20 group
calls, one field multiplication; small root searches outside those counters).

The cubic layout uses fewer field calls but more group calls: its direct tail
has 57 indices, versus four for the sqrt layout. Units remain separate; no
timing advantage is inferred. These controls do not construct a P192 cheap
endomorphism. The reviewed JMV table gives P192 c_pi=1.

#pagebreak()
= Evidence, costs and next work

== Native replay and retained failure
Source was published in PR #5808 at commit
#text(size: 8pt)[8b50168925b9e5a30ed7eb19c93cebd567f61b99], with 26 remote blobs
checked before execution. Both scientific commands exited 0; all frozen
pre/post hashes agree. A fresh O2 build produces byte-identical complete files.
Changed scalar and witness copies fail replay with “full native replay differs”.
The native audit checks full coverage, equations, counters and 1,362 journal rows.

The first replay attempt failed before arithmetic because the inherited 4 MiB
reader rejected the 4.3 MiB pretty result. Its stderr is preserved. Exact output
comparison and a native lossless compact transport solve the qualification
problem without modifying source or scientific outputs. The evidence utility’s
first build warning is retained; it was fixed before use. No scientific retry.

== Accounting boundary
Stage ledgers cover guards, public labels, layout, product formation/evaluation,
localization, signed checks, tail, inversion and final verification. Group calls
are opaque units; field operations outside those calls are separate. Logical
storage slots do not measure RSS. Parsing, source setup, reference work,
allocations and GMP internals remain in whole-command receipts, not expanded
candidate counts. The direct reference shares arithmetic primitives. This is
same-author replay, not independent replication.

#table(columns: (2fr, 1fr, 1fr), inset: 6pt,
 [*Whole command, including controls*], [*Small*], [*P192*],
 [Resource wall seconds], [19.407691], [0.426404],
 [Maximum RSS, KiB], [27,816], [14,208],
 [Competing CPU seconds observed], [0.05], [0],
)
Xeon Platinum 8573C, CPU0, one native process; 2 GiB cap and 120-second deadlines.
Both wrappers report uncontended. PSI is unavailable and host visibility is
partial. These receipts are not solver latency or an A/A comparison; no L2 claim.

== Open technical work
The finite coordinate extractor is implemented. Next targets: pair the long
clipped tail and implement a faster multipoint backend. A CM optimization must
reduce actual products, queries or evaluation cost after transport is charged.
Complete transport did not do so here. Full-order P192 extraction and independent
arithmetic replication remain open. Earlier degree311 benchmarks stay unchanged.

== Custody and sources
S3 checkpoint upload failed: no AWS profile/upload token. The inherited local/Git
exception applies; errors and all raw files remain in Git. See PROTOCOL.md,
RESULTS.md, QUALIFICATION.md and qualification/AUDIT.json for exact commands,
source references and limits. Source review: Round71 surface proof/native formula,
Round72 scope, retained CM/class-group assessment, Jao–Miller–Venkatesan theorem 1.1
and Figure 1. Classical sparse evaluation is used; KU is not implemented.

#text(size: 7.5pt)[
Small SHA256: f390669d132e28058d503719e44b33d2879f23363d6f0f82ffc24777ee5a8b82 \
P192 SHA256: 6daebbebb20a051541bce709c898f1b2b6f120aa99d7bd3fbf43760868893fce
]
