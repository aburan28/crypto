# Resolving the PDP cold-mechanism winner across units

Pinned goal (PDP cold-mechanism scaling), 2026-12-13, PR #8038. Closes the gap
`research/prime_pdp_cold_scaling_bigger_20261212/` (PR #7923) left open.

That study reports its cold winner as unresolved across units because the
both-lazy arm's membership test is a linear scan charged in full, while its
rival arms look membership up in a `BTreeMap` that charges nothing. This study
prices membership the same way for every arm and re-measures.

Result, `[pcc:unverified]`: with every arm's membership counted, the published
cross-unit inversion of 7.8 million to 142 million times falls to about 1.5 to
2.5 times at density 1. The units still disagree, so the winner stays reported
as unresolved, but the disagreement is now a real difference between amortising
and not amortising construction, not an artifact. Group addition and group-law
readings are unchanged and reproduce PR #7923 exactly.

- `PROTOCOL.md` frozen before any measurement code; `REPORT.md` the findings and
  decision; `records/SUMMARY.md` the per-cell tables.
- `native/` Rust instrument. The baseline arms are the merged crate's own
  functions through a path dependency, never a copy; the charged arms differ
  from them in the membership structure and nothing else, which the equivalence
  tests and the per-target identity and invariance controls check.
- `records/` receipts, `SHA256SUMS`, the curve cache and `GAPS.md`.
- `figures/`, `REPORT.pdf`.

No new mechanism, no speed claim, no leaderboard change.
