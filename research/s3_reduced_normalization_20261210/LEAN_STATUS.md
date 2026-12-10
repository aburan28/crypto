# Lean status — reduced-S₃ bridge identities

**Repo:** `aburan28/crypto-lean`, branch
`research/s3-reduced-normalization-20261210`, commit `b2775c6`, draft PR
[aburan28/crypto-lean#53](https://github.com/aburan28/crypto-lean/pull/53).
**Toolchain pin:** `lean-toolchain` = `leanprover/lean4:v4.35.0`; Mathlib pin
from `lake-manifest.json` rev
`cfc55fc58714a59dc06e6e79edc6d1d95140d3c2` (copied from that commit per the
repo rule).
**Module:** `CryptoLean/Semaev/S3Reduced.lean` (additive; no frozen file
edited).

## What is proved

| theorem | content | axioms |
|---|---|---|
| `fRedSymm_eq_S3` | the symmetric Vieta-elimination form `(a−e₂)²−4e₁(e₃+b)` of the measurement crate *is* `CryptoLean.Semaev.S3` | [propext, Quot.sound] |
| `cofactor_identity` | `(x₁−x₂)²·S3 = T²−4f₁f₂`, standalone (the identity `S3Laws` uses inline) | [propext, Quot.sound] |
| `fElim_eq_diag_sq_S3` | `f_elim = (x₂−x₁)²·S3` — PR #7622's "extra components" are exactly the double diagonal | [propext, Quot.sound] |
| `vieta_elim_forward` | collinear triple on `y=mx+c` ⇒ `(a−e₂)² = 4e₁(e₃+b)` | [propext, Quot.sound] |
| `vieta_elim_converse` | over an algebraically closed field with `(2:K)≠0`, the condition exhibits `(m,c)` | [propext, Classical.choice, Quot.sound] |
| `fRedSymm_eq_zero_iff_exists_collinear` | central identity, existential-sign form: `f_red=0` iff some sign choice is collinear (cleared chord), `x₁≠x₂`, algebraically closed | [propext, Classical.choice, Quot.sound] |

Build: `lake build CryptoLean.Semaev.S3Reduced` — ok (13 s on the prebuilt
`.lake`). `#print axioms` receipt:
[`lean/axioms_receipt.txt`](lean/axioms_receipt.txt); probe file
[`lean/axioms_probe.lean`](lean/axioms_probe.lean). No `sorryAx`, no
`native_decide`, no user axioms; standard foundations only.

## Scope notes (what is NOT claimed)

- The existing formalization (`CryptoLean/Semaev/S3.lean`, `S3Laws.lean`)
  already contained the forward direction in both nondegenerate cases, the
  factorization `S3_factor`, and the cleared iff `S3_eq_zero_iff` *given the
  lifts*; this PR adds the bridges to the study's symmetric form, the
  standalone cofactor identity, the `f_elim` factorization, the Vieta
  elimination in both directions, and the existential-sign central identity.
- The diagonal `x₁ = x₂` is excluded from the existential-sign theorem by
  hypothesis (there the quadratic in x₃ degenerates; the tangent case
  `S3_eq_zero_of_tangent` applies, and `f_elim` carries the extra factor).
- The converse Vieta elimination needs `(2:K) ≠ 0`; in characteristic 2 the
  middle relation degenerates to `e₂ = a` and the statement must be modified.
  The study's curve is over `F₁₇`.
- No characteristic-smoothness hypothesis (`4a³+27b² ≠ 0`) is needed for any
  of the six theorems; they are identities/implications of the affine chord
  and doubling relations, not of smoothness.
