# New prime-field ECDLP leads and frozen experiment designs

Source-linked desk lead assessment and unrun experiment protocols dated
2026-12-14; **no experiment was run, no implementation was added, and no
speed, exponent or security claim is made.** All locally added statements
are `[pcc:unverified]`. Tracking PR:
[isogeny-labs/crypto#8298](https://github.com/isogeny-labs/crypto/pull/8298).
Relocated here from the closed cryptanalysis PR #2899 because `crypto` is
the repository that holds ECDLP lead assessments and APS experiments.

## Files

- [REPORT.md](REPORT.md) — full source-linked report: prior-art boundary,
  six ranked lead cards, frozen predictions, kill conditions, cheapest
  Rust-first tests, sources and claim limits.
- [EXPERIMENTS.md](EXPERIMENTS.md) — master frozen experiment design:
  shared contract, exact toy/ladder fixtures, charging ledger, controls,
  stop rules and dispatch order.
- [EXPERIMENTS.json](EXPERIMENTS.json) — machine-readable experiment cards.
- `experiments/EXP-AMO-*.md` — six per-lead protocols:
  `EXP-AMO-L2-PROTOCOL.md`, `EXP-AMO-L4-PROTOCOL.md`,
  `EXP-AMO-L3-PROTOCOL.md`, `EXP-AMO-L1-PROTOCOL.md`,
  `EXP-AMO-L5-PROTOCOL.md`, `EXP-AMO-L6-PROTOCOL.md`.
- `experiments/run_20261214/` — executed L1–L4 Rust sources, raw records and
  per-experiment results, cube-root chase audit/results, and consolidated
  `RUN_REPORT.md` / `RUN_REPORT.pdf` / `RUN_VISUAL.svg` / `RUN_VISUAL.png`.
- [SEED_MANIFEST.json](SEED_MANIFEST.json) and
  [SEED_MANIFEST.sha256](SEED_MANIFEST.sha256) — frozen
  `isogeny-labs/experiment-seeds/v1` seed contract for all future streams.
- [LEADS.json](LEADS.json) — machine-readable lead cards.
- [PRIOR_ART.md](PRIOR_ART.md) — lead-atlas snapshot (commit `7c4f0fd480`),
  match log and nearest existing rows.
- [LEAD_MAP.svg](LEAD_MAP.svg) and [LEAD_MAP.png](LEAD_MAP.png) — explanatory
  map of the six lead families to their deltas and first falsifiers.
- [REPORT.pdf](REPORT.pdf) — report, map and experiment dossier in one PDF.
- [make_visuals.py](make_visuals.py) and [render_report.py](render_report.py)
  — deterministic document-generation glue only (no research computation).
- [SHA256SUMS](SHA256SUMS) — hashes of the published files.

## Headline

Six delta mechanisms absent from the ECDLP lead-atlas snapshot and existing
APS implementation studies:

- **L2:** general `L(mO)` Riemann–Roch divisor APS (`m=4`
  parabola/quartic norm-divisor encoding);
- **L4:** APS `m=4` split-`S_3` pair-root hash join over `F_p`/`F_{p²}`;
- **L3:** additive-closure labeled factor base with exact alias-rank
  quotient;
- **L1:** anchored-target APS with `B+1=0` branch retained;
- **L5:** deterministic affine-interval factor-base sumset coverage audit
  for ePrint 2026/3020 and 2026/3145;
- **L6:** explicit-index Boolean tensor network for APS.

Priority order and frozen predictions/kill conditions are in REPORT.md §4
and the per-lead protocols under `experiments/`. The designs are frozen
before any call; no experiment is claimed complete or reproducible yet.
