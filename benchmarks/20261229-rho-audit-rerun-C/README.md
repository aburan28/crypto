# Rho-reference audit rerun C: GHS-weak IC against a batched negation rho (2026-12-29)

Study: `research/rho_audit_rerun_C_20261229` (PROTOCOL.md and seeds.json frozen before data;
RESULTS.md, ADDENDUM-20261229.md, REPORT.typ / report.pdf). Record:
`benchmarks/records/20261127T0609Z-rho-audit-rerun-ghs-weak-batched-row16.json`.

Rows 16 and 28 of `research/rho_reference_audit_20261121/AUDIT.md` rerun against a new
`rho_neg_lanes` arm added to the N4v2 instrument: the existing negation-map walk advanced in
16 to 64 lockstep lanes with one simultaneous inversion per round, counted through the same
counter. 5,180 runs in the frozen panel.

Verdict **NOT DECIDED BY BATCHING**, and the batching lever is dead [pcc:unverified]: seed-matched
after deduplicating the reference pool, the best batched arm stays inside the +/-0.206 A/A spread
of the unbatched walk at every at-risk q (1.044 [0.966, 1.122] at q = 991, 0.902 [0.813, 0.996] at
q = 2011, where the batched arm is slower). The audit's assumed 1.2-1.6x batching factor for these
rows is therefore not supported here.

The verdict carries a stated limitation: the frozen rule's antecedent holds while its consequent
does not. Two cells change standing (row 16 B0 against plain rho at q = 4051, row 28 B2 at
q = 991, both SURVIVES to UNRESOLVED), and both move on the negation map, a change of reference
walk the antecedent does not cover. Only 2 of the 19 published rows are preregistered at both
ends of the band, so most w = 1 readings rest on post-freeze inputs; row 28 B2 at q = 991 is one
whose verdict does. Verified independently after two repair rounds [pcc:unverified]. Not a
leaderboard row: no VALIDATION.json.
