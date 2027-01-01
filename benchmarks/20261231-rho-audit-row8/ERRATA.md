# Errata: the two closed bench records carry retracted phase-1 text

The records were closed before the repair round that followed the independent
re-verification, so their `summary` fields state conclusions the study has since
retracted. The records are **not edited**: a closed `bench.record/v1` is left byte-equal and
corrected here, as the lab's convention for pinned artifacts requires. Their commands, raw
files and metrics are unaffected; only the human-facing summaries are wrong.

## `benchmarks/records/20261231T0104Z-rho-audit-row8-genus6-10.json` (closed 02:00:40Z)

Its summary says **"Row 8 is ROBUST at every at-risk cell but g6 p31"** and quotes a
**bound of 4.40-5.10**. Both are retracted [pcc:unverified]:

- the frozen verdict word for this outcome is **"still open"** (`PROTOCOL.md` §7), and the
  rule's prescription is to write and measure the law, not to decline it;
- **Floor A is withdrawn as a floor.** It is exceeded by a measurement (a 2.155 ceiling
  against 2.512 measured at g3 p8209 under the other admissible calibration), and its
  calibration prime was chosen after the freeze. The two-floor method as frozen is reported
  unsound; what survives is Floor B alone, and `B = max(B_A, B_B)` equals `B_B` at all 16
  cells in both calibrations, so no cell's number moves.

## `benchmarks/records/20261231T0226Z-rho-audit-row8-phase2-nagao.json` (closed 02:55:45Z)

Its summary is substantially correct. One correction [pcc:unverified]: the g3 p31 anchor factor
is overstated by 1.0% through mismatched denominators (`ADDENDUM.md` §20). It does not move a
verdict; g3 p31 is an anchor cell, not an at-risk cell.

**Retraction within this errata (2027-01-01).** An earlier revision of this file asserted a second
correction: that the record's factor range "is quoted as 1.06-1.87 where the genus 6-10 range
reported in `RESULTS.md` is 1.28-1.87". That was wrong, and the record was right. `RESULTS.md` §11
reports a measured factor at every g = 6-10 cell from **1.060** (g10 p11) to **1.866** (g6 p211),
and §13 summarises it as 1.06x-1.87x. The 1.28 lower end is the lowest *at-risk* cell (g8 p17,
§5), not the law's measured range. [pcc:unverified] The error was the lead session's, propagated
from its own summaries into this errata; no measured number changed.

## Where the current conclusions are

`research/rho_audit_row8_20261231/RESULTS.md`, `ADDENDUM.md` §§13-20, and `REPORT.pdf`.
`report.py` is a retracted phase-1 renderer: it no longer writes `REPORT.pdf`
(`ADDENDUM.md` §19). `FROZEN.sha256` still fails 5 of its 9 entries and is deliberately left
as written; `MANIFEST_PHASE1_AS_RUN.sha256` records the versions that actually ran.
