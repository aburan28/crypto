# Rho-reference audit rerun B: genus-3 IC against a fast-group-law rho (2026-12-29)

Study: `research/rho_audit_rerun_B_20261229` (PROTOCOL.md and seeds.json frozen before data;
RESULTS.md, ADDENDUM.md, REPORT.typ / report.pdf). Record:
`benchmarks/records/20261127T0609Z-rho-audit-rerun-genus3-fastlaw-row5.json`.

Row 5 of `research/rho_reference_audit_20261121/AUDIT.md` rerun with the repository's existing
fast Jacobian group law (`FastJ`) routed into rho's walk behind a new `--group-law fast` switch.
The identity control passed with 0 mismatches on 24 pairs, and the fast law costs 2.512x fewer
field multiplications per group operation, close to the 2.3-2.5x the audit projected.

Verdict **REVERSED** at the frozen reading point [pcc:unverified]: 2LP+pre / rho at p = 32771 is
1.651 [1.213, 2.450] repriced and 1.543 [1.147, 2.706] measured, against a recorded
0.537 [0.407, 0.686]. Outside the frozen rule the same reading is 0.458 [0.338, 0.674] where an
inversion costs one multiplication, so the reversal is band-dependent. This is an FPM-band
reading only: audit revision 5 records rows 4 and 5 as unranked across the GAE band, so the row's
standing is NOT-A-CLAIM before and after.

Verified independently [pcc:unverified] after one repair round (six defects, all fixed: salted-hash bootstrap
keys replaced with a SHA-256 derivation that reproduces across processes; the fast-law cost at
the decision prime measured in situ instead of substituted; a verification-closure mispricing
corrected). Not a leaderboard row: no VALIDATION.json.
