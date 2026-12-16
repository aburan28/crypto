# Sources checked for the post-pencil lead batch

## Knowledge-base receipt

`kb_status` was ready at revision `d758be66abe64ec8ba2b61797afcea1a`, last
refresh `2026-12-05T06:55:11Z`; lexical search was current and hybrid was not
built.  The refresh predates the December pencil work, so current repository
files and PR #7611 were checked directly.  Scores were used only for relevance.

Queries included:

- `pencil discriminant elliptic curve point relation shared singular member`
- `shared discriminant factor does not imply elliptic curve relation`
- `prime field ECDLP summation polynomial relation recovery incidence correspondence`
- `plane cubic pencil singular member normalization node elliptic curve discrete logarithm`
- `Semaev discriminant repeated root relation inverse`
- `osculating conic elliptic curve relation ECDLP`
- `subresultant witness extraction Semaev factor base`
- `dual tangent incidence oracle elliptic curve relation`
- `Cayley Bacharach ninth point elliptic curve factor base relation`
- `contact discriminant pencil restricted elliptic curve repeated root`
- `third order contact cubic elliptic curve relation`

The repository-local `tools/lead_atlas.py` wrapper is unavailable in this
checkout.  The KB's indexed atlas, proposal, review and evidence records were
used instead; this is not a claim that no other prior work exists.

## Accepted sources and their effect on the batch

- `source:c8772f55d67f5ee60c0ad36bded97442`,
  `crypto-autoresearcher:knowledge/findings/KN-FIND-14706d.md`: the Semaev
  branch-discriminant quadratic-character filter collapses to on-curve
  membership.  No character-only selector is proposed.  The repeated-root lead
  must return a point and exact relation.
- `source:8ad98c30941f974367c5d1a3e86f47db`,
  `crypto-autoresearcher:ledger/proposals/IDEA-20260807-8027a2.yaml`: the
  `disc_T S_3` identity, root-set and sign-resolution controls already exist.
  Independent review applied the symmetric identity to the proposed summand-
  variable discriminant, giving `16 f(x) f(x(Q))` and no generic affine roots
  away from two-torsion.  The Semaev repeated-root formulation is withdrawn.
- `source:a724e6d62e98fca027ad6d9e2a34b69f`,
  `crypto-autoresearcher-notes-goals:ideas/rejected/ECDLP-IDEA-255_chow_lam_incidence_form_source_lift_hypothesis.md`:
  a projection/incidence form without a unique contact-to-row inverse was
  rejected.  Every incidence/contact proposal here has an explicit point inverse
  and exact curve replay.
- `source:4e0874b8810ef346226d2bc9ca141e9e`,
  `crypto-autoresearcher:knowledge/open-problems/KN-OPEN-005.md`: jets and
  incidence reporting require a generic-group-model simulability screen.  The
  dual-tangent protocol carries that screen and separates engineering cost from
  any sub-birthday interpretation.
- `source:473bf6398f50cef3d7763960002e4c6a` (`H-SUBRES-001`) and
  `source:e62d65e8ef9714208957000dffd31b00` (`EV-SDEG-4a1c3d`): generic
  subresultant PRS and Semaev serial-split measurements already exist.  A
  generic subresultant-witness lead was excluded as a duplicate.
- `source:284991dc71e713c202a7c2d8bf5ad61f`,
  `crypto-autoresearcher-notes-goals:ideas/catalogue-20260805/A1-index-calculus.md`:
  Cayley–Bacharach free-relation interpolation was already treated as an
  identity with no new relation supply.  A ninth-point interpolation lead was
  excluded rather than repackaged.
- `paper:77aa5aa8eb70cfdc3d96112303c02074ff798a8c4caa97fc544f34a5401db33c`
  (`research-pdfs:files/edpairing.pdf`): its Theorem 5 uses a conic intersection
  divisor for the twisted-Edwards group law.  Conic intersection geometry is
  therefore prior art; only the target-conditioned contact/residual inverse and
  its charged comparison are proposed here.

`get_source`, bounded `get_context` and `find_related` were used on the closest
records.  No result is treated as proof of absence.

## Current repository records

- `research/pencil_discriminant_20261210/THEORY.md`: the ambient discriminant
  has no automatic shared-factor-to-relation inverse.  The contact-restriction
  lead instead discriminates the residual intersection on E.
- PR #7611, `research/pencil_discriminant_20261210/RESULTS.md` on that unmerged
  execution branch: the local development case produced four candidates and
  zero exact relations; the holdout had no shared factor.  These unmerged toy
  observations motivate the batch and are not independent verification.
- `research/decomposition_envelope_20261209/THEORY.md`: the section criterion,
  witness separation and resultant-restatement obstruction.
- `research/prime_field_smoothness_leads_20261209/MATHEMATICS.md`: existing
  dual-tangent concurrency, split-cubic and local-jet constructions.  The new
  dual lead queries tangent incidence to obtain `2P+Q=O`; the third-order lead
  uses jets only as a contact check for a global cubic residual.
- `research/prime_field_moreleads_20261209/CLOSURE_EXPERIMENTS.md`: common
  matched-cost, holdout, control and closure discipline.

## Primary literature anchors

- Semaev, *Summation polynomials and the discrete logarithm problem on elliptic
  curves*: https://eprint.iacr.org/2004/031 — exact relation-solving reference.
- Schütt and Shioda, *Elliptic Surfaces*: https://arxiv.org/abs/0907.0298 —
  pencil, section and singular-fibre background.
- Pratt and Sturmfels, *The Chow–Lam Form*: https://arxiv.org/abs/2401.10795 and
  Pratt and Ranestad, *Chow–Lam Recovery*: https://arxiv.org/abs/2412.02691 —
  projection forms and recovery limits; not evidence for the proposed inverses.
- Collins (1967) and Brown–Traub (1971), subresultant PRS — prior art for the
  excluded generic subresultant direction.

## Evidence gap

No reviewed source supplies the four target-conditioned contact/incidence
inverses at a lower fully charged cost than their matched references.  This is a
scoped search result, not a novelty proof or nonexistence claim.  The protocols
are designed to reject constructions that provide only identities, selectors or
trivial relations.

## Independent mathematical review

The first draft was reviewed without editing or executing it.  The review
withdrew the Semaev discriminant formulation by the identity above; corrected
plane cubics from `P^8` to `P^9`; required an independent off-E normalization
for the third-order cubic; strengthened contact gcd with y/sign, membership,
±P-collision, nonlinear-gcd and local-multiplicity checks; and added direct
factor-base enumeration and `-2P` table references.  It also required inline
qualification of the unmerged PR #7611 diagnostic.  The replacement PR #7618
contains those corrections.
