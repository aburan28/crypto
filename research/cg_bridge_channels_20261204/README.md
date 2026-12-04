# cg_bridge_channels_20261204 — the non-generic channel census

Founding round of the bridge lane (LEAD-STR-class-group-ecdlp-bridge,
atlas PR #3569): after the corrected simulation lemma was machine-checked
end-to-end (`research/p192_cg_simulator_20261204/`, crypto PRs
#6872–#6880), the bridge lead's question — an explicit sub-√N bridge or
a proof none exists — reduces to a precise search: THEORY.md's **escape
criterion** (the model is linear in the challenge scalar; a bridge must
be a non-linear interaction of D-carriers) and CHANNELS.md's **census**
of the six candidate channels with their statuses.

This round's measurement (`pairing_price.sage`, frozen in
PAIRING_PRICE_RESULTS.json, deterministic seeds): the bilinear/pairing
channel (C2, the canonical escape) is **dead at every measured
instance** — the four real-class toys and a pinned generic 61-bit
prime-order instance whose embedding degree is **exactly k = r−1**
(maximal; the transfer field is ~10^20 bits). Toy disclosures frozen in
the same results: the p = 61 toy is anomalous (trace 1, Smart-trivial,
pairings degenerate) and p = 149 is special-trace (−1) — the toys
measure the model's label algebra, not instance security. The lab's
K-163 transfer-audit record (MOV + Frey–Rück at +243.9 bits over
matched rho) is cited as the real-curve anchor.

Open after this round: C3 (point-to-class encodings — the main target,
screened by Lane 1's descent-consistency machinery), C4
(self-pairing-type invariants — first question: existence and
computability at toy scale), and C1's escape branch (a ray-class-level
move with non-linear label action). Observations only, no verdict; no
leaderboard or performance-graph change. [pcc:unverified]

## Reproduction

```
sage pairing_price.sage   # ~5 s, writes PAIRING_PRICE_RESULTS.json
```

## Contents

- `THEORY.md` — the escape criterion against the machine-checked
  simulator; the organization of the bridge search into three classes.
- `CHANNELS.md` — the census (C1–C6): status, evidence, and the
  discriminating experiment per channel.
- `pairing_price.sage` — the C2 measurement (embedding degrees,
  transfer-field sizes, trace/anomaly flags), deterministic.
- `PAIRING_PRICE_RESULTS.json` — frozen results.
- `RESULTS_HASHES.txt` — SHA-256 hashes.
