# Rho-reference audit row 8: the ceiling on a faster group law at genus 6-10, and a faster law written and measured (2026-12-31) [pcc:unverified]

Study: `research/rho_audit_row8_20261231` (PROTOCOL.md and seeds.json frozen before data;
ADDENDUM.md, RESULTS.md, figure.svg / figure.png, REPORT.pdf). Record:
`benchmarks/records/20261231T0104Z-rho-audit-row8-genus6-10.json`.

Row 8 of `research/rho_reference_audit_20261121/AUDIT.md` (revision 6) is its last AT-RISK row.
Its rho reference prices the step by Cantor arithmetic, and the audit **estimated** the
Cantor-versus-faster-law factor at 1.2-2.5 without measuring it. This phase measures where
Cantor's field work actually goes at g = 6-10 with the instrument's own counters, derives an
upper bound on what any faster law in that family could recover, and reprices every cell.
Phase 1 wrote no law; **phase 2 did**, and the section below reports it. [pcc:unverified]

Measured, per group operation, on the walk mix the rho reference is priced on: the **reduction
loop**, not composition, carries the work, and its share grows from 52% of the multiplications
at g = 3 to 70% at g = 10, while the extended gcd falls from 21% to 10% and the inversion term
`10 * inv` falls from 19% of `FPM_1` to 3.8%. A Cantor operation costs 1079-1123 `FPM_1` at
g = 6, 1541-1631 at g = 7, 2000-2158 at g = 8 and 3502-3540 at g = 10. [pcc:unverified]

Upper bound on the factor: **4.40-5.10** at g = 6-10. The at-risk cells need 4.4x (g6 p31),
5.0x (g8 p17), 10.2x (g7 p31) and 16.0x (g6 p53). Sanity check at the two genera where a
faster law exists: the bound is 3.95 at g = 3 where the measured factor is 2.512, and the
out-of-sample prediction at g = 4 is 2.767 against a measured 2.313. [pcc:unverified]

Verdict: **row 8 is ROBUST at every at-risk cell but g = 6, p = 31**, which clears the rule by
1% (`E(B) = 1.010`); g = 8, p = 17 fails it by 2% (0.981). `g = 7, p = 31` is the clearest robust
cell: it needs 10.2x against a bound of 4.94x.
AUDIT.md's at-risk entry `g10 p11 0.725` rests on a figure its own erratum E3b withdrew; the
cell reproduces at 1.027, at rho rather than below it. [pcc:unverified]

Control IC2 (this harness against row 8's own recorded rho runs) failed the first frozen run at
-48% and was repaired and re-run; it now agrees within -0.72% to +0.19% at all 11 cells.
The discarded run is retained. IC0 (crate tests on the instrumented worktree) is **blocked**:
the test build is killed for lack of memory on this host. Not a leaderboard row: no
VALIDATION.json. One producer, not independently verified. [pcc:unverified]

## Phase 2: the law, written and measured [pcc:unverified]

Study files: `PROTOCOL_PHASE2.md`, `seeds_phase2.json`, `FROZEN_PHASE2.sha256`,
`RESULTS.md` part II, `figure_phase2.svg` / `.png`, `REPORT.typ` / `REPORT.pdf`. Record:
`benchmarks/records/20261231T0226Z-rho-audit-row8-phase2-nagao.json`.

Phase 1 left one at-risk cell unsettled against an **accounting** floor, so phase 2 wrote the
law. `NagaoJ` (`src/cryptanalysis/genus_ladder_nagao.rs`, additive; the default path stays
Cantor) is the genus-generic form of the scheme `FastJ` implements at genus 3 and 4: no
extended gcd (a `g x g` linear solve instead), one reduction step folded into the composition,
and a reduction loop that computes only the coefficients the exact quotient needs.

Correctness first: the law returns **exactly** Cantor's divisor on 960000 random generic pairs
across 48 (cell, curve) combinations and on 1344 degenerate cases, with **0 mismatches**; the
two arms walk the same walk (equal SHA-256 fingerprint chains) and the Cantor arm reproduces
phase 1's counts exactly. [pcc:unverified]

Measured per group operation, fallback included: the factor over Cantor is **1.54 at g6 p31,
1.28 at g8 p17, 1.55 at g7 p31 and 1.06-1.87 across g = 6-10**, against 2.30 at g = 3 and 2.10
at g = 4 on the same harness. The factor **falls** with genus while phase 1's bound rises.
[pcc:unverified]

Verdict under the rule frozen before the repricing: **every at-risk cell SURVIVES except
g = 6, p = 31, which is UNRESOLVED by the bound and not by the law** (the law leaves it at
0.515 where 1.0 is its matched rho, a factor of 2.9 short). Under the "LA at g^2" price
convention two further cells, g7 p31 and g8 p17, become UNRESOLVED by the bound, while the
measured law still leaves them at 0.52 and 0.59. [pcc:unverified]

Not a leaderboard row: no VALIDATION.json, one producer, not independently verified. Control
C6 (`cargo test` on the instrumented worktree) is reported in `ADDENDUM.md` section 8; the
identity control above stands in its place at full grid scale. [pcc:unverified]
