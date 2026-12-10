# Sources checked for pencil-discriminant smoothness

## Knowledge base

`kb_status` was ready at revision `d758be66abe64ec8ba2b61797afcea1a`, last
refresh `2026-12-05T06:55:11Z`; lexical current, hybrid not built.  Current
repository files were read directly because they postdate the refresh.

Queries used:

- `pencil discriminant elliptic curve point smoothness shared singular fibers`
- `net of cubics point selected pencil discriminant discrete logarithm`
- `discriminant polynomial factorization elliptic curve relation representation`
- `singular fiber shared factor elliptic curve point decomposition`

### Closest records and their effect

- `source:2f7b8cfcd02838390eeae079c39c4208` and its live duplicate
  `source:f9667c9fa82d4834f46568cb329ac9fa`,
  `knowledge/findings/KN-FIND-6b3e17.md`: a pencil of plane cubics already
  supplies a rational elliptic surface, degree-12 discriminant, squarefree
  control and Shioda–Tate rank accounting.  This batch uses the discriminant as
  a target representation, but does not claim that the existing pencil result
  supplies a smoothness algorithm.
- `source:85fa1238c39106e8b6bae55d284c55e8`,
  `ideas/rejected/ECDLP-IDEA-300_elliptic_spectrum_theorem_of_cube_source_factorization_hypothesis.md`:
  a cubical/elliptic spectrum with a factor claim was already rejected when it
  recorded curve data rather than source decomposition.  The protocol therefore
  requires an explicit shared-factor-to-relation inverse.
- `source:55709eee23a7ecb0e830a12a842eba60`,
  `ideas/rejected/ECDLP-IDEA-106_straight_line_factor_atomizer_hypothesis.md`:
  compact polynomial factorization does not itself supply factor-to-point
  inverses.  This is a direct control for the proposed mechanism.
- `source:90652013dfa651bd4754d499336824db`,
  `ideas/reviews/DEDUP-20260717T152707-0700.md`: prior compressed-product and
  related proposals failed when witness recovery or relation density was
  missing.  Both are mandatory here.

No result is treated as proof of absence.  The construction remains
novelty-unverified.

## Current repository records

- `research/smoothness_fp_20261205/NOTE.md`: section criterion, rational
  elliptic surfaces and the need for a cheap inverse section.
- `research/smoothness_k3_20261206/PROTOCOL.md`: exact planted-surface controls
  and the intrinsic section-solver gap.
- `research/prime_field_smoothness_leads_20261209/MATHEMATICS.md`: dual-tangent,
  split-cubic and jet candidates from the preceding batch.
- `research/decomposition_envelope_20261209/THEORY.md`: envelope factorization
  and the resultant-restatement obstruction.
- `research/elliptic_surface_tangent_20261209/README.md`: existing tangent
  readout, not reused as the new construction.

## Literature

- Semaev, *Summation polynomials and the discrete logarithm problem on elliptic
  curves*: https://eprint.iacr.org/2004/031
  Supplies the exact relation-solving reference.
- Schütt and Shioda, *Elliptic Surfaces*: https://arxiv.org/abs/0907.0298
  Supplies elliptic-surface, section and discriminant background.
- Sturmfels, *Solving Systems of Polynomial Equations*:
  https://math.berkeley.edu/~bernd/cbms.pdf
  Supplies resultant/elimination semantics and support assumptions.
- Kaltofen, *Factorization of polynomials given by straight-line programs*:
  https://kaltofen.math.ncsu.edu/bibliography/89/Ka89_slpfac.pdf
  Compact factorization is relevant to representation cost, but does not supply
  a point-relation inverse.

## Gap

No reviewed source supplies the proposed shared-discriminant-factor relation
inverse or its charged cost.  This is a scoped evidence gap, not a
nonexistence claim.  The protocol is designed to reject the representation if
that inverse cannot be constructed cheaply.
