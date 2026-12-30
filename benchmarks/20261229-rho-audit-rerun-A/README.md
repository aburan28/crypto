# Rho-reference audit rerun A: multi-target IC against a strengthened rho (2026-12-29)

Study: `research/rho_audit_rerun_A_20261229` (PROTOCOL.md and seeds.json frozen before data;
RESULTS.md, ADDENDUM.md, REPORT.typ / report.pdf). Record:
`benchmarks/records/20261127T0609Z-rho-audit-rerun-multitarget-row32.json`.

Row 32 of `research/rho_reference_audit_20261121/AUDIT.md` rerun against the best of three rho
families, including a batched distinguished-point walk the original rematch never ran. 3,816
executions, 0 errors, counted fields bit-identical across all three repeats; the rematch rows
reproduced exactly.

Verdict **UNRESOLVED** by the frozen rule [pcc:unverified]. Best IC / best rho is 0.886-0.968 at
h = 0 at the primary inversion price, but 1.071-1.185 at cI = 3, so the ranking does not hold
across the band; the wall-time control fails in all six cells on this L0 host, where the
byte-identical A/A twin deviates by up to 1.034. Post-hoc and descriptive only: held at row 32's
own IC arm, the IC loses (1.191-1.476). Independently verified (4 nits, none affecting a number).
Not a leaderboard row: no VALIDATION.json.
