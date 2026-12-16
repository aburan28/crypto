# Sources checked for decomposition envelopes

## Knowledge base

The KB was ready at revision `d758be66abe64ec8ba2b61797afcea1a`, last refresh
`2026-12-05T06:55:11Z`; lexical search was current and hybrid was not built.
Current repository files were read directly because the refresh predates them.

Queries used:

- `decomposition envelope polynomial elliptic curve smoothness relation witnesses`
- `norm form resultant factorization elliptic curve point decomposition`
- `translation operator factorization elliptic curve discrete logarithm representation`
- `Chow form relation variety elliptic curve smoothness`

### Closest records and their effect

- `source:90652013dfa651bd4754d499336824db`,
  `crypto-autoresearcher-notes-goals:ideas/reviews/DEDUP-20260717T152707-0700.md`:
  records rejection of a compressed elliptic Cauchy product when witness
  recovery and relation density were not supplied.  This protocol therefore
  requires root-to-witness recovery and full relation rank.
- `source:6e81a89686766b8d21f5fe842a9c0013`,
  `crypto-autoresearcher-notes-goals:ideas/deferred/ECDLP-IDEA-121_shared_bivariate_common_norm_hypothesis.md`:
  common-norm/resultant computation already has a cost obstruction.  The
  envelope cannot claim a gain from merely naming a resultant.
- `source:5ae05aae34fc2ef25184e276efdf2907`,
  `crypto-autoresearcher-notes-goals:ideas/rejected/ECDLP-IDEA-015_compressed_theta_group_translation_logarithm_hypothesis.md`:
  compressed translation operators are already indexed.  No theta/operator
  logarithm is proposed here.
- `source:3f9d4ec8ba8ce53696fc8edc3af0282e`,
  `crypto-autoresearcher-notes-goals:ideas/deferred/ECDLP-IDEA-052_elliptic_wedge_witness_identity_hypothesis.md`:
  an exterior-coordinate witness identity is already deferred.  This batch uses
  no wedge identity.
- `source:0d568a8ba85c75e0d73b94cfe6cf9487`,
  `crypto-autoresearcher:ledger/proposals/IDEA-20260825-fc85c6.yaml`:
  root-free remainder states still need exact computation and lineage.  The
  protocol's collision and multiplicity controls address that boundary.

These are relevance-guided prior-work records, not proof that no related object
has appeared elsewhere.  The envelope remains novelty-unverified.

## Repository records

- `research/smoothness_fp_20261205/NOTE.md`: the section criterion and the need
  for a cheap decomposition section.
- `research/prime_field_smoothness_leads_20261209/MATHEMATICS.md`: dual-tangent,
  split-cubic and jet formulas used as specializations/controls.
- `research/cm_smoothness_20261204/README.md`: exposure that already reveals the
  logarithm is not a useful intermediate representation.
- `research/prime_field_moreleads_20261209/`: matched component cost and closure
  conventions.

## Literature

- Semaev, *Summation polynomials and the discrete logarithm problem on elliptic
  curves*: https://eprint.iacr.org/2004/031
  Supplies the incumbent relation system, not an envelope algorithm.
- Sturmfels, *Solving Systems of Polynomial Equations*:
  https://math.berkeley.edu/~bernd/cbms.pdf
  Resultant/elimination semantics and their support assumptions.
- Moroz and Schost, *A Fast Algorithm for Computing the Truncated Resultant*:
  https://arxiv.org/abs/1609.04259
  A possible future component reference if only a bounded coefficient prefix is
  needed; the present protocol does not assume that truncation finds roots.
- Neiger, Salvy, Schost and Villard, *Modular composition using two relation
  matrices*: https://arxiv.org/abs/2601.17422
  A current modular-composition reference for any later direct construction.

## Gap

No reviewed source supplies a cheap direct computation of the proposed envelope
for arbitrary prime-field targets.  This is a scoped evidence gap, not a
nonexistence claim.  The protocol is designed to distinguish a useful direct
construction from a resultant restatement.
