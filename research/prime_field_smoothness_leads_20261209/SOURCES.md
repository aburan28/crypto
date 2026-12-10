# Sources checked for the smoothness-representation batch

## Knowledge-base receipt

`kb_status` succeeded on 2026-12-09:

- `revision`: `d758be66abe64ec8ba2b61797afcea1a`
- `last_refresh`: `2026-12-05T06:55:11Z`
- `ready`: true; backend `sqlite-fts5`
- `hybrid_current`: false, so exact lexical terms were used.

The refresh predates the newest repository work, so current files were also
read directly.  Scores were used only to locate sources.  No result is treated
as proof of absence.

### Queries

1. `elliptic curve point smoothness representation section relation x-coordinate`
2. `elliptic curve smoothness representation no decomposition coordinate negative`
3. `elliptic surface sections smoothness prime field ECDLP`
4. `divisor class representation smoothness elliptic curve points relation`
5. `dual curve tangent representation elliptic curve point decomposition smoothness`
6. `biextension Poincare line bundle elliptic curve discrete logarithm relation`
7. `Milnor K2 tame symbol elliptic curve point relation smoothness`
8. `addition correspondence splitting elliptic curve discrete logarithm index calculus`

### Accepted sources and what they changed

- `source:c11bc86b6a25d91b03a4f52c42e2803f`,
  `crypto-autoresearcher-notes-goals:ideas/rejected/ECDLP-IDEA-046_shioda_intersection_coordinate_descent_hypothesis.md`:
  Shioda intersection-coordinate descent already requires exact section-level
  inverse witnesses.  This batch does not present a lift as self-evidently new.
- `source:64f9a93d837903a50fda042d5c1f06ec`,
  `crypto-autoresearcher-notes-goals:ideas/README.md`: the broader registry
  contains split-Jacobian, height-lift, elliptic-net, Miller S-unit,
  pairing-return, torsor, coregular-orbit, toric and prime-to-p jet proposals.
  Those mechanisms were excluded from the new representation claims.
- `source:87ce35822a499d5195655fbb21dfb264`,
  `crypto-autoresearcher-notes-goals:ideas/reviews/DEDUP-20260717T124917-0700.md`:
  prior dedup review requires a new operation and an inverse witness, not a
  new invariant name.  The protocols therefore require exact relation recovery.
- `source:f239672643a1d2a06ecae3e8cfd9a41c`,
  `crypto-autoresearcher-live:docs/reports/ecdlp-lead-discovery-20261024/FOLD.md`:
  atlas hits include xedni lifts, curve models, coordinate statistics and
  representation subset sum.  These remain controls, not claimed new leads.
- `source:9ffb1ee6702b0c40981da574ce2383e4`,
  `crypto-autoresearcher-notes-goals:ideas/rejected/ECDLP-IDEA-040_arithmetic_surface_double_tame_symbol_descent_hypothesis.md`:
  double-tame-symbol descent already exists.  No Milnor/K2 lead is included.
- `source:962ce2c2567f1bacf95e8952f8f4d0ec`,
  `crypto-autoresearcher-live:docs/reports/ecdlp-lead-discovery-20261024/scouting/gate-additive-combinatorics-s-AC-1-conductor-controlled-Kummer-x-Lang-.md`:
  torsor/cubical/biextension descent is already indexed.  No bare biextension
  lead is included.

## Current repository records read

- `research/smoothness_fp_20261205/NOTE.md`: smoothness-as-section definition,
  homomorphic/lift obstructions and the selector branch.
- `research/smoothness_k3_20261206/PROTOCOL.md`: planted K3 controls and the
  missing intrinsic section solver.
- `research/novel_smoothness_k3_vs_section_20261206/README.md`: comparison of
  section and Tate/Cynthia probes; neither supplies a measured smoothness win.
- `research/elliptic_surface_tangent_20261209/README.md`: anomalous-fibre
  first-order readout.  The higher-order-jet lead explicitly excludes that
  characteristic-order mechanism.
- `research/cm_smoothness_20261204/README.md`: CM class exposure reveals the
  logarithm; future structures need both factorization and non-revealing access.
- `research/prime_field_moreleads_20261209/`: the second batch's solver/table
  baselines and closure vocabulary.

## Primary literature used

- Semaev, summation polynomials and the point-decomposition baseline, as indexed
  by the repository's `KN-LIT-005` record and prior protocols.
- MIT algebraic-geometry notes on tangent lines, dual curves, resultants and
  discriminants:
  https://math.mit.edu/classes/18.702/ag-feb6-2021.pdf
  These support the dual-tangent formulas; they do not imply an ECDLP gain.
- Björklund, Husfeldt, Kaski and Koivisto, *Fourier meets Möbius: fast subset
  convolution*: https://arxiv.org/abs/cs/0611101
  The `O(n^2 2^n)` subset-convolution bound is compared against the actual
  table semantics, not assumed to apply to group sums automatically.
- Gao and Mateer, *Additive Fast Fourier Transforms over Finite Fields*:
  https://www.math.clemson.edu/~sgao/papers/GM10.pdf
  Their structured finite-field evaluation domains motivate the additive-FFT
  screen; prime-field applicability must be constructed, not assumed.
- Collart, Kalkbrener and Mall, *Converting Bases with the Gröbner Walk*, and
  Fukuda, Jensen, Lauritzen and Thomas, *The generic Gröbner walk*:
  https://arxiv.org/abs/math/0501345
  Walk conversion is a candidate alternative to FGLM, with every cone crossing
  charged.
- Sommese, Verschelde and Wampler, *Introduction to Numerical Algebraic
  Geometry*: https://academicweb.nd.edu/~cwample1/Preprints/intro2AlgGeom.pdf
  Witness sets motivate exact finite-field slices.  Numerical complex path
  tracking is not itself a finite-field ECDLP algorithm.
- Wetzler, Heule and Hunt, *DRAT-trim: Efficient Checking and Trimming Using
  Expressive Clausal Proofs*:
  https://www.cs.utexas.edu/~marijn/publications/drat-trim.pdf
  Proof generation and independent checking are both priced.
- Baek, Carneiro and Heule, *A Flexible Proof Format for SAT
  Solver-Elaborator Communication*: https://arxiv.org/abs/2109.09665
  FRAT/LRAT elaboration is an alternative proof-checking arm, not a free
  certificate.

- Indyk and Motwani, *Approximate Nearest Neighbors: Towards Removing the Curse
  of Dimensionality*: https://www.cs.princeton.edu/courses/archive/spr04/cos598B/bib/IndykM-curse.pdf
  LSH supplies approximate candidate generation only; exact group collisions
  still require deterministic checks.
- Liffiton and Sakallah, *Algorithms for Computing Minimal Unsatisfiable Subsets
  of Constraints*: https://link.springer.com/article/10.1007/s10817-007-9084-z
  MUS minimality and extraction cost motivate the reduced-query controls.
- Cousot and Cousot, *Abstract interpretation: a unified lattice model for
  static analysis*: https://www.di.ens.fr/~cousot/publications.www/CousotCousot-POPL-77-ACM-p238--252-1977.pdf
  Sound abstraction and fixpoint semantics motivate the carry-interval protocol;
  an abstract domain is never allowed to delete a concrete solution.

## Evidence and novelty gaps

The searches are scoped to the KB revision and sources above.  They do not
establish world-first novelty for the three candidate constructions.  No source
reviewed supplies the cheap section required for a prime-field smoothness
claim; that is a gap in the reviewed record, not a nonexistence theorem.
