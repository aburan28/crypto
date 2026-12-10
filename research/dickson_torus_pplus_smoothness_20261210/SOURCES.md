# Sources checked for Dickson/torus `p+1` smoothness

## Knowledge-base availability

The `research-kb` MCP namespace was unavailable in this runtime.  The repository
fallback was attempted after materializing `scripts/research-kb`:

```text
scripts/research-kb status
research-kb: no executable found; set RESEARCH_KB_BIN or put research-kb on PATH
```

The review therefore used current repository records and primary literature.
No novelty or absence claim is inferred from the unavailable catalog.

## Untrusted repository records and their effect

Every report below is an unverified historical claim, not accepted evidence.
None is used to support the mathematical conclusion.  They supply candidate
controls and replay obligations only; an execution must independently rebuild
and check their inputs, implementations and outputs before citing any claim.

- `research/smoothness_fp_20261205/NOTE.md`: distinguishes factor-base
  smoothness from smooth group orders and gives the section criterion.  This
  assessment therefore does not equate arithmetic smoothness of `p+1` with a
  cheap decomposition section.
- `research/norm_one_torus_base_compare_20261126/REPORT.md`: its producer claims
  identical full-query operation vectors for matched torus and ordinary bases.
  The protocol treats a base swap as a hypothesis requiring independent replay,
  not as an accepted null.
- `research/norm_one_torus_ablation_20261127/REPORT.md`: its producer reports
  component-level changes from batching, negation and x-only queries with
  explicit timing and custody limits.  A future arithmetic comparison must find
  and independently qualify the strongest implementation rather than trust that
  report's control.
- `research/pkm_dickson_torus_20261015/README.md`: its producer claims equal
  torus and split-Dickson F4 degrees in the recorded cells and derives a shared
  degeneracy at infinity.  Both the measurements and derivation need independent
  review before use.
- `research/pplus_torus_binomial_support_20261127/REPORT.md`: its producer claims
  full-box support and a quadratic norm/resultant intermediate.  The Dickson
  identity is standard primary background, but the claimed support and cost
  computation are not accepted without replay.
- `research/pplus_dickson_displacement_20261129/REPORT.md`: its producer claims
  full rank for five displacement operators.  A compact second elimination would
  need a different operator or identity regardless of that unverified claim.
- `research/pplus_s5_dickson_transfer_20261203/REPORT.md` and
  `PACKING_OBSTRUCTION.md`: these claim base-four obstructions for named circuit
  classes.  The protocol does not rely on those claims or revive the classes
  under a smoothness label.
- `research/pencil_discriminant_20261210/THEORY.md` and merged execution PR #7611:
  algebraic selectors/candidates require exact relation recovery.  The same
  witness-and-cost gate is applied here.

## Primary literature

- Abhyankar–Cohen–Zieve, Dickson functional identity, equation (1.6):
  https://sites.lsa.umich.edu/zieve/wp-content/uploads/sites/822/2026/03/acz.pdf
  The repository's exact support study quotes and applies this identity.  The
  PDF was not re-fetched by this runtime because the web reader does not support
  PDF content; the committed primary-source review was used.
- Menezes–Okamoto–Vanstone, *Reducing elliptic curve logarithms to logarithms in
  a finite field*, IEEE Transactions on Information Theory 39 (1993), 1639–1646,
  DOI https://doi.org/10.1109/18.259647 — MOV transfer.
- Frey–Rück, *A remark concerning m-divisibility and the discrete logarithm in
  the divisor class group of curves*, Mathematics of Computation 62(206) (1994),
  865–874, DOI https://doi.org/10.1090/S0025-5718-1994-1218343-6 —
  divisor/pairing transfer.
- Pohlig–Hellman, *An improved algorithm for computing logarithms over GF(p) and
  its cryptographic significance*, IEEE Transactions on Information Theory 24
  (1978), 106–110, DOI https://doi.org/10.1109/TIT.1978.1055817 — smooth-order
  DLP decomposition.  `[pcc:unverified]`.
- Shoup, *Lower bounds for discrete logarithms and related problems*:
  https://www.shoup.net/papers/dlbounds1.pdf — generic-group comparison
  boundary.  The PDF was not re-fetched because the web reader lacks PDF input.
- Semaev, *Summation polynomials and the discrete logarithm problem on elliptic
  curves*: https://eprint.iacr.org/2004/031 — algebraic decomposition reference;
  the ePrint metadata page was read directly.

## Evidence gap

The reviewed primary mathematics supplies no generic Dickson/torus advantage
from `p+1` smoothness alone.  Historical producer claims are not used for that
assessment.  Neither primary sources nor those claims rule out a new exact
arithmetic circuit or special-curve transfer with a fully charged gain.  The
unrun protocol is the discriminating test for that narrower possibility.
