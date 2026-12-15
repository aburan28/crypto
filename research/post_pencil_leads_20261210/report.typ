#set page(paper: "a4", margin: 17mm)
#set text(size: 10.5pt)

= Post-pencil prime-field ECDLP leads

*Replacement proposal PR:* https://github.com/isogeny-labs/crypto/pull/7618 \
*Status:* four proposals, designed but not run, novelty-unverified, `[pcc:unverified]`.

== Objective

The unmerged, `[pcc:unverified]` pencil-discriminant diagnostic in PR #7611 reported candidates without exact curve relations. This batch therefore requires every algebraic signal to recover a certified witness and exact relation on the original curve. A selector, discriminant or incidence statistic alone is insufficient.

== Lead inventory

#table(
  columns: (1.25fr, 1.7fr, 1.55fr),
  inset: 5pt,
  [*Lead*], [*Mechanism*], [*Witness recovery / references*],
  [Contact restriction gcd], [Discriminant of a target-selected pencil restricted to E], [Factor gcd; recover y/sign, membership, local multiplicity and residual divisor; direct enumeration and Semaev],
  [Dual tangent incidence], [Exact query against the dual tangent set], [Point P with `2P+Q=O`; direct `-2P` table, tangent scan and Semaev],
  [Osculating conic residual], [Second-order contact with six intersection points], [Residual T; direct group sum and Semaev],
  [Normalized contact cubic], [Triple contact plus an independent off-E condition], [Residual T; direct group sum and Semaev],
)

#figure(
  image("lead-map.svg", width: 100%),
  caption: [Every proposed mechanism must pass the same exact-relation and charged-cost boundary.],
)

== Mathematical boundary

For a degree-d plane curve not containing the plane cubic E, the intersection divisor has degree 3d and its points sum to O under the chord-tangent law. Certified contact of order k at P contributes kP. This identity is a control, not an algorithmic advance.

The contact-restriction lead discriminates the residual intersection on E rather than the ambient cubic. A repeated x-root is only a candidate until y/sign, point membership, ±P collisions, nonlinear gcd factors, local multiplicity and the residual divisor are checked. The dual-tangent lead includes direct `-2P` tabulation and the generic-group-model simulability screen.

Plane cubics form P9. Third-order contact, one target and four base points give eight conditions, so the cubic lead adds a ninth independent off-E condition. Without it, the ambiguous pencil reduces to the excluded Cayley–Bacharach ninth-point mechanism and is not accepted. Conic and cubic constructions are compared against direct residual group addition.

== Review corrections

An initial Semaev summand-discriminant lead was withdrawn: symmetry and the accepted identity reduce it to `16 f(x) f(x(Q))`, with no generic affine roots away from two-torsion. The review also corrected cubic dimensionality, strengthened contact recovery and added direct enumeration controls. PR #7616 was automation-merged at its tracking head; replacement PR #7618 carries the actual corrected proposal without rewriting merged history.

== Closure contract

Positive closure requires exact nontrivial relations, measured independent rank and fully charged `C/R <= 0.90` on three development sizes and a fresh holdout. Negative closure applies only to the stated protocol when the inverse fails, outputs are trivial or no gain exceeds A/A. Obstructed closure names the construction, memory, recovery or verification cost that exceeds the reference. Failed controls, inequivalent encodings or incomplete coverage are inconclusive.

All targets enter solely by coordinates. Setup, misses, exceptional charts, recovery and verification are charged. Execution must use native Rust or an existing native backend. No experiment in this batch has been run, and no performance or cryptographic-scale claim is made.

== Prior-art controls and tracking

The KB receipt and full query list are in `SOURCES.md`. The review excludes generic subresultant PRS (`H-SUBRES-001` and `EV-SDEG-4a1c3d`) and Cayley–Bacharach free-relation interpolation. It distinguishes the withdrawn Semaev formulation from a valid relation inverse and treats conic intersection group-law geometry as prior art.

`CLOSURE_EXPERIMENTS.md` gives a separate experiment and positive, negative, obstructed and inconclusive conditions for every retained lead. `TRACKING.md` leaves all execution PRs pending. `seed-manifest.json` freezes public smoke, development and holdout streams before outcomes.
