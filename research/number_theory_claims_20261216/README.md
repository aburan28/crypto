# December 2026 AI-claimed number theory results — assessment

Read-only literature assessment requested by the owner on 2026-12-16. No new
experiment, proof, PCC claim, benchmark row, leaderboard row or scoreboard
update is supplied, and no new `PCC-*` id is minted. Every external claim
assessed here is an unverified assertion `[pcc:unverified]`.

Conclusion: of the seven claims reported in the source post, one (the extended
Riemann hypothesis for Dedekind zeta functions) touches this repository's work,
and it would discharge a hypothesis rather than change any exponent, measured
cost or row. No pipeline change is recommended.

- [REPORT.md](REPORT.md): the assessment — claim inventory, per-claim bearing,
  the GRH dependency map, the matrix-multiplication channel, verification
  posture, and recommended actions.
- [SOURCES.md](SOURCES.md): the external source, the KB-unavailable record and
  the substitution used, every cited `repo:path`, and the standing rules
  recorded as blocked in this runtime.
- [RELEVANCE.svg](RELEVANCE.svg) / [RELEVANCE.png](RELEVANCE.png): the one
  explanatory figure — claims against lab threads, shaded by bearing. Not a
  measured performance chart.
- [REPORT.pdf](REPORT.pdf): the report plus the figure in one document.
- [render_report.py](render_report.py): document-generation glue only; performs
  no cryptographic arithmetic or validation.
- [SHA256SUMS](SHA256SUMS): checksums of the deliverables in this directory.

## Rebuild

```sh
python3 research/number_theory_claims_20261216/render_report.py
```
