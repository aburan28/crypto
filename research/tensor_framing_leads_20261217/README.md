# Tensor-framing ECDLP leads — proposals, 2026-12-17

Four lead proposals raised in conversation on 2026-12-16/17, tracked at the
owner's request. **Proposals only**: no experiment, no measurement, no `PCC-*`
id, no benchmark record, no leaderboard row, no validation-gate artifact. Every
in-repo number quoted is that producer's assertion `[pcc:unverified]`.

| id | lead | status |
|---|---|---|
| L1 | `LEAD-TEN-pairing-transfer-independent-point` | closed in scope — already priced in `transfer_audit_20261011` |
| L2 | `LEAD-TEN-summation-macaulay-tensor-rank` | live, relabelling risk flagged |
| L3 | `LEAD-TEN-isogeny-class-contraction-structure` | live — the Tier 2 question |
| L4 | `LEAD-TEN-tate-module-frobenius-nonalternating` | reframed from a search into a closure target |

- [LEADS.md](LEADS.md): the four proposals — mechanism, exact claim,
  preregistered prediction, cheapest discriminating test, falsification
  criterion, and the standing in-repo constraint each must answer.
- [SOURCES.md](SOURCES.md): every cited `repo:path`, the standing rules
  recorded as blocked in this runtime, and the `ACTIVE.md` PR-number
  discrepancy found while opening PR #9.
- [LEAD_MAP.svg](LEAD_MAP.svg) / [LEAD_MAP.png](LEAD_MAP.png): status board.
  Not a measured performance chart.
- [LEADS.pdf](LEADS.pdf): proposals plus the status board in one document.
- [render_leads.py](render_leads.py): document-generation glue only.
- [SHA256SUMS](SHA256SUMS): checksums of the deliverables here.

## Rebuild

```sh
python3 research/tensor_framing_leads_20261217/render_leads.py
```
