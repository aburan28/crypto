# Sources checked for Dickson/torus factor-base smoothness

## Knowledge-base availability

The `research-kb` MCP namespace was unavailable in this runtime.  The repository
fallback was attempted after materializing `scripts/research-kb`:

```text
scripts/research-kb status
research-kb: no executable found; set RESEARCH_KB_BIN or put research-kb on PATH
```

The review therefore used current repository records and primary literature.
No novelty or absence claim is inferred from the unavailable catalog.

## Untrusted repository records

Every report below is an unverified historical claim, not accepted evidence.
None supports a positive or negative conclusion in this assessment.  They supply
candidate controls and replay obligations only; an execution must independently
rebuild and check their inputs, implementations and outputs before citing any
claim.

- `research/smoothness_fp_20261205/NOTE.md`: distinguishes factor-base
  smoothness from smooth group orders and gives the section criterion.  The
  present assessment uses only the explicit section definition and treats the
  note's remaining producer claims as unverified.
- `research/norm_one_torus_base_compare_20261126/REPORT.md`: its producer claims
  identical full-query operation vectors for matched torus and ordinary bases.
  The protocol independently tests that hypothesis rather than accepting a null.
- `research/norm_one_torus_ablation_20261127/REPORT.md`: its producer reports
  component-level changes from batching, negation and x-only queries with
  explicit timing and custody limits.  A future comparison must independently
  qualify the strongest implementation rather than trust the reported control.
- `research/pkm_dickson_torus_20261015/README.md`: its producer claims equal
  torus and split-Dickson F4 degrees in the recorded cells and derives a shared
  degeneracy at infinity.  Both measurement and derivation require independent
  review before use.
- `research/pplus_torus_binomial_support_20261127/REPORT.md`: its producer claims
  full-box support and a quadratic norm/resultant intermediate.  The Dickson
  identity is standard primary background, but the claimed support and cost
  computation are not accepted without replay.
- `research/pplus_dickson_displacement_20261129/REPORT.md`: its producer claims
  full rank for five displacement operators.  If independently confirmed, that
  would motivate testing other operators; no general obstruction is inferred.
- `research/pplus_s5_dickson_transfer_20261203/REPORT.md` and
  `PACKING_OBSTRUCTION.md`: these claim base-four obstructions for named circuit
  classes.  The protocol does not rely on those claims or revive the classes
  under a smoothness label.
- `research/pencil_discriminant_20261210/THEORY.md` and merged execution PR #7611:
  their selector/candidate records motivate exact witness recovery, but their
  outcomes are not assumed correct and are not used as evidence here.

## Primary literature

- Abhyankar–Cohen–Zieve, Dickson functional identity, equation (1.6):
  https://sites.lsa.umich.edu/zieve/wp-content/uploads/sites/822/2026/03/acz.pdf
  The PDF was not re-fetched because the web reader does not support PDF input;
  the committed primary-source review was used and the protocol independently
  checks the identity on every executed fixture.
- Semaev, *Summation polynomials and the discrete logarithm problem on elliptic
  curves*: https://eprint.iacr.org/2004/031 — exact algebraic relation reference;
  the ePrint metadata page was read directly.
- D'Andrea–Sombra, sparse resultants and partial-degree formulas:
  https://www.maia.ub.edu/~sombra/publications/SparseResultants/SparseResultants.pdf
  — background for binomial-specialized elimination, not evidence of a cheap
  witness inverse.
- Emiris–Canny, sparse elimination and resultant matrices:
  https://people.eecs.berkeley.edu/~jfc/papers/95/cejsc95.pdf — matrix
  construction background.
- Petit–Kosters–Messeng, prime-field ECDLP decomposition:
  https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf — incumbent
  decomposition context.
- Amadori–Pintore–Sala, prime-field elliptic DLP systems:
  https://iris.unitn.it/retrieve/e3835194-60e8-72ef-e053-3705fe0ad821/Amadori%2C%20Pintore%2C%20Sala%20-%20On%20DLP%20for%20prime-field%20EC%20%28rev%29.pdf
  — comparison context; no solver cost is imported without a matched run.
- Shoup, *Lower bounds for discrete logarithms and related problems*:
  https://www.shoup.net/papers/dlbounds1.pdf — generic-group comparison
  boundary.  The PDF was not re-fetched because the web reader lacks PDF input.

## Evidence gap

The primary mathematics supplies a torus/Dickson selector and inversion symmetry,
not a cheap factor-base decomposition section.  Historical producer claims are
not used to fill that gap.  A special-resultant, orbit or displacement advantage
remains an unrun hypothesis with the exact witness and charged-cost obligations
in `PROTOCOL.md`.
