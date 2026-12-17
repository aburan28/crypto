# apchain-m2-controls — entry for bench record `20261214T1641Z-apchain-m2-controls`

Study: `research/prime_correlated_la_ap_followup_20261214` (PR isogeny-labs/crypto#8170), follow-up to #8148.
Decision: reproduced adverse effect (open lead) — "survives the controls"; see `REPORT.md` there. Every number is
`[pcc:unverified]`; no `PCC-*` id is minted; no solver, speed-up, sub-rho or NIST-size claim is made.

- Figures (copies): `figure-giant.svg` (primary panel), `figure-controls.svg` (standardized differences on `giant`
  for every control pair), `figure-density.svg` (A5 coverage sweep).
- Raw data: `results/{primary,confirm}/results-summary.cells.jsonl` in the `isogeny-labs/artifacts` store
  (study `20261214-prime-correlated-la-ap-followup`, pointers in `.artifacts.json`); density rows in Git.
- Command recorded under the record: the primary panel with `--replay-check` (byte-identical replay), 1 thread,
  `taskset -c 17`.
