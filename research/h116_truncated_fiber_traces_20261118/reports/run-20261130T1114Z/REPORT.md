---
title: "H116 reciprocal fixed-subgroup class-23/27 screen"
date: "2026-11-30"
geometry: margin=0.72in
fontsize: 10pt
---

Status: replay-qualified calibrated nonexact result; all claims remain
`[pcc:unverified]`.

# Result

The frozen reciprocal ordinary/twist `E[4]` discriminator did not yield an
exact scalar predicate on the unchanged five-curve panel.  Among 1,520 scalar
targets and 11,984 admitted marked models, the candidate covered 63 targets,
matched 39 and had family-wise empirical `p=0.386380278252` under 4,096
within-curve shuffles.  No rule was total exact or covered exact.

![Frozen candidate and both controls](fixed-subgroup-result.png)

Both frozen controls are retained without replacement: the signature-only
control matched 26/49 with `p=0.999267756895`; the covered-bit cyclic placebo
matched 42/66 with `p=0.212838662436`.  The placebo's lower p-value does not
promote it into a candidate.  All 63 candidate observations occurred on the
`p=241` curve, so the result is not cross-curve validation.

# Reproducibility and controls

Run `46407409078` at merged-main revision `9a5226040d` executed three
byte-identical geometry ledgers, scored results and seed receipts.  Two
separately executed independent verifier passes reconstructed the complete
result.  All 11,984 ordinary and twist torsion checks and 60,264 explicit
Frobenius-sign checks passed.

The verifier rejected all three frozen mutations: one ordinary `E[4]` count,
one twist `E[4]` count and one placebo offset.  The exact Protocol 005
predecessor geometry was reproduced byte for byte.  No scientific timing
comparison was admitted.

The GitHub verification artifact is `15373046978`, archive SHA-256
`2caa7a3a...e93b5e0`.  The primary evidence artifact is `15373001749`,
archive SHA-256 `b64d1171...479e780`; the build artifact is `15373990572`,
archive SHA-256 `ef9d1ba3...cdb7dee`.  All archive and internal manifests
pass.  The tracked evidence package preserves lossless compressed ledgers,
an exact seed-stream regeneration receipt, all three mutation receipts and
the exact replay metadata.

# Exact reading

For selected feature 5, the uncomplemented candidate gives `39/63`.  This is
the score chosen by the frozen 16-rule family-wise procedure, not a fitted
post-run decoder.  The complete three-arm feature tables and all receipt
hashes are retained in
`evidence/h116-fixed-subgroup-23-27-46407409078/`.

# Claim boundary

This finite result closes only the named class-`23/27` rule on this panel.  It
does not establish scalar recovery, a generic ECDLP algorithm, an asymptotic
bound, subexponential runtime or a speed improvement.  Independent replay is
not signed PCC verification. [pcc:unverified]
