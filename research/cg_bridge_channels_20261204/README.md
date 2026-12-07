# cg_bridge_channels_20261204 — the non-generic channel census

**Closed lane. `REPORT.md` is the closure document**: the lead's question,
the escape criterion, the six-channel census with final statuses, the
evidence as one observation per channel, the residual (a transparent
non-homomorphic encoding of the challenge group into ray-class fiber
data — named, no candidate), what is open, provenance, and the ledger.
Start there. [pcc:unverified]

The question (LEAD-STR-class-group-ecdlp-bridge): does CM/class-group
structure yield an explicit, computable bridge to a sub-√N discrete
logarithm on a prime-order instance, or does none exist? The corrected
simulation lemma bounds the counted-moves curve-aware generic model
end-to-end (`research/p192_cg_simulator_20261204/`, machine-checked in
core Lean 4), so a bridge must exploit structure that model does not
represent. This lane says what that structure must be: because the model
is linear in the challenge scalar, an escape must be a **non-linear
interaction of D-carriers**. It does not claim security of any curve and
does not exhibit a bridge.

## Contents

- `REPORT.md` — the lane's closure document (start here).
- `THEORY.md` — the escape criterion against the machine-checked
  simulator; the three classes of candidate bridge.
- `CHANNELS.md` — the census (C1–C6): status, observation, and the
  discriminating experiment per channel.
- `C3_DICHOTOMY.md` — point-to-class encodings: the conductor dichotomy,
  the capacity observation, writing maps and readings, the residual.
- `RESULTS_HASHES.txt` — SHA-256 hashes of the four documents.

## Why there are no scripts here

The lane's four rounds each paired prose with a toy-scale computation —
embedding degrees, an endomorphism's action on n-torsion, unit-group
orders, hash collision rates. Those are parameter-side evaluations, which
`AGENTS.md` ("Research Gate", §1) keeps out of the tree. They were
committed in PRs #6883, #6885, #6888 and #6896 and removed in the
compliance follow-up; REPORT.md's provenance table lists the commit that
holds each, and the numbers survive there as recorded observations.
