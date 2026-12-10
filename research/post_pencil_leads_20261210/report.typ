#set page(paper: "a4", margin: 17mm)
#set text(size: 10.5pt)

= Post-pencil prime-field ECDLP leads

*Proposal PR:* https://github.com/isogeny-labs/crypto/pull/7616 \
*Status:* five proposals, designed but not run, novelty-unverified, `[pcc:unverified]`.

== Objective

The local pencil-discriminant diagnostic in PR #7611 found candidates without exact curve relations. This batch therefore requires every algebraic signal to return a point, multiplicity and exact relation on the original curve. A selector, discriminant or incidence statistic alone is insufficient.

== Lead inventory

#table(
  columns: (1.25fr, 1.7fr, 1.55fr),
  inset: 5pt,
  [*Lead*], [*Mechanism*], [*Required inverse / reference*],
  [Contact restriction gcd], [Discriminant of a target-selected pencil restricted to E], [Repeated residual root and contact point; ambient-pencil and Semaev arms],
  [Semaev repeated-root inverse], [Discriminant in a summand variable], [`gcd(S_3, partial_t S_3)`; full S3 root solve],
  [Dual tangent incidence], [Exact query against the dual tangent set], [Point P with `2P+Q=O`; tangent scan and Semaev],
  [Osculating conic residual], [Second-order contact with six intersection points], [Residual T; direct group sum and Semaev],
  [Third-order contact cubic], [Triple contact with nine intersection points], [Residual T; direct group sum and Semaev],
)

#figure(
  image("lead-map.svg", width: 100%),
  caption: [Every proposed mechanism must pass the same exact-relation and charged-cost boundary.],
)

== Mathematical boundary

For a degree-d plane curve not containing the plane cubic E, the intersection divisor has degree 3d and its points sum to O under the chord-tangent law. Contact of order k at P contributes kP. This identity is a control, not an algorithmic advance.

The contact-restriction lead discriminates the residual intersection on E rather than the ambient cubic. The Semaev lead uses a summand-variable discriminant and must recover a nontrivial repeated-coordinate relation; it is not the reviewed quadratic-character filter. The dual-tangent lead includes the generic-group-model simulability screen. The conic and cubic leads are compared against direct residual group addition so that a global-curve restatement cannot be mistaken for a gain.

== Closure contract

Positive closure requires exact nontrivial relations, measured independent rank and fully charged `C/R <= 0.90` on three development sizes and a fresh holdout. Negative closure applies only to the stated protocol when the inverse fails, outputs are trivial or no gain exceeds A/A. Obstructed closure names the construction, memory, recovery or verification cost that exceeds the reference. Failed controls, inequivalent encodings or incomplete coverage are inconclusive.

All targets enter solely by coordinates. Setup, misses, exceptional charts, recovery and verification are charged. Execution must use native Rust or an existing native backend. No experiment in this batch has been run, and no performance or cryptographic-scale claim is made.

== Prior-art controls

The KB receipt and full query list are in `SOURCES.md`. The review excludes a generic subresultant lead (`H-SUBRES-001` and `EV-SDEG-4a1c3d`) and a Cayley–Bacharach interpolation lead already treated as an identity. It distinguishes the repeated-root inverse from the existing `disc_T S_3` identity and requires an explicit point inverse after reviewing the rejected Chow–Lam incidence-form proposal. Conic intersection group-law geometry is treated as prior art.

== Tracking

`CLOSURE_EXPERIMENTS.md` gives a separate experiment and positive, negative, obstructed and inconclusive conditions for every lead. `TRACKING.md` leaves all execution PRs pending. `seed-manifest.json` freezes public smoke, development and holdout streams before outcomes.
