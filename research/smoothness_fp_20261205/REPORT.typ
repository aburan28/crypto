
#set page(paper: "a4", margin: 1.8cm)
#set text(size: 9.5pt)
#set heading(numbering: "1.")
#show link: underline

#align(center)[#text(size: 15pt, weight: "bold")[Smoothness on prime-field elliptic curves: the section criterion and the rigid-lift closure]]
#align(center)[Research report, 2026-12-06. crypto PR \#6960, branch claude/zen-edison-9pfapm. Every number is [pcc:unverified]; no speed claim, no breakthrough claim; toy primes only.]

= Question and answer

*Request.* "Identify a novel approach and method to finding smoothness on elliptic curve structures that use prime finite fields."

*Answer.* Smoothness, as index calculus needs it, is a _section_: a cheap partial inverse $s$ of a homomorphism $pi: M -> E(FF_p)$ from a free abelian group. The note (`NOTE.md`) gives a *section criterion*: every proposed exposure is (A) a near-homomorphism, which is constant or the log itself; (B) a lift to a Mordell-Weil group, which by the _rigidity_ of sections is the bounded-coefficient decomposition over the base points in disguise, for every decider (Lemma B, closing the global-lift desk's residue R2); or (C) a low-complexity selector, where the lab's existing walls apply. A native instrument checks the lift branch exactly on rational elliptic surfaces over $FF_p$: 26,641 section classes to height 8 (the $E_8$ theta series), each the unique curve in its class, each specializing where Cayley-Bacharach predicts, and every collision between two sections located by the tangent cone at $O$ of their difference (Lemma C). The outcome is a triage tool and a closure, not a new smoothness.

= Sources

Knowledge base: `research-kb` MCP is not configured in this cloud session and the lead atlas vault is not readable; receipt recorded in NOTE.md Section 2. Lab record read directly: `cm_smoothness_20261204`, `pplus_primefield_ic_20261123`, `RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md`, `fp_ic_p25_20261129`, `exotic_ecdlp_20261021/H5_ulmer_f2`, `ic_lead_queue_20261114/C_global_lift/DESK.md`, `ecdlp_subexp_ideas_20261110`, `prime_field_lead_assessment_20261107/atlas_survey.md`, `lead_sweep_20261110/LEAD-ICP-*`, `notes/index-calculus/RESEARCH_EXOTIC_COORDINATES.md`. Literature in NOTE.md Section 2 (Miller, Semaev, Gaudry, Diem, Petit-Quisquater, Silverman, JKSST, Huang-Raskind, Cheng, Shoup, Corrigan-Gibbs-Kogan, Lenstra, Lenstra-Pila-Pomerance, Shioda, Schuett-Shioda, Manin, Oguiso-Shioda, Green-Ruzsa, Masser, Petsche).

= Method (instrument `native/surface-sections`, Rust, no dependencies)

Pencil of cubics through eight points of a prime-order curve $E/FF_p$ with sum $O$ plus $O$ itself; blow-up gives a rational elliptic surface $X -> PP^1$ with fibre $t=0$ equal to $E$. Sections are the $(-1)$-classes $d H - sum m_i E_i$, $sum m_i = 3d-1$, $sum m_i^2 = d^2+1$, height $2 + 2 m_9$. Checks: one curve per class (rigidity); predicted moving point $X_t = d dot h_t - sum m_i P_i$ on the class's curve, fibres $t = 0, 1, 2, 3$ (general chord-tangent law with origin $O$, associativity self-check, singularity scan, Hasse bound); for every colliding pair on fibre 0 the difference $tau = sigma minus sigma'$ (Shioda), the identity $sigma dot sigma' = m_9(tau)$, the tangent cone of $C_tau$ at $O$ and the fibres tangent to its rational roots, with fibre 0 required among them; a positive-control fibre $t^*$ carrying the largest predicted block of joint collisions, checked exactly; 378 pairs of disjoint lines through base points checked without any group law. Controls for coverage: 20 random-base arms and an arithmetic-progression base. Seeds: SplitMix64 20261205 and 20261206; enumeration degree $<= 20$, height $<= 8$, difference sections resolved to degree $<= 30$. Source sha256 3b8b7a943b2e8415...; records/surface\_sections\_seed20261205.json sha256 cde1a602f4e3e0b2e3aa6acfceda7f5d5a1caf8bab8f5dc383c653f6f5a3990a; records/surface\_sections\_seed20261206.json sha256 3516f7e89ed7dde642ca1cf47d659eec4260a148ed5b48f043233746b243558c.

= Results

== Enumeration (p-independent)
#table(columns: 4, align: left, stroke: 0.4pt, inset: 4pt,
  [*height*], [*classes*], [*E8 theta expected*], [*match*],
  [0], [1], [1], [yes],
  [2], [240], [240], [yes],
  [4], [2160], [2160], [yes],
  [6], [6720], [6720], [yes],
  [8], [17520], [17520], [yes],
)

== Exact checks
#table(columns: 9, align: left, stroke: 0.4pt, inset: 4pt,
  [*p*], [*N*], [*rigidity ok/fail*], [*on-curve fibre 0*], [*on-curve fibres t*], [*identity ok/fail*], [*tangent cone has fibre 0*], [*lines ok/fail*], [*wall s (not a benchmark)*],
  [1021], [1063], [26641/0], [26641/0], [79896/0 (0 skipped)], [325782/0], [773/0], [1512/0], [347],
  [2039], [2113], [26641/0], [26641/0], [79896/0 (0 skipped)], [166545/0], [364/0], [1512/0], [226],
  [4093], [4021], [26641/0], [26641/0], [79896/0 (0 skipped)], [86581/0], [205/0], [1512/0], [190],
  [8191], [8167], [26641/0], [26641/0], [79896/0 (0 skipped)], [40318/0], [95/0], [1512/0], [157],
)

== Coverage of $E(FF_p)$ by the lift's smooth set, fibre 0, height $<= 8$
#table(columns: 8, align: left, stroke: 0.4pt, inset: 4pt,
  [*p*], [*N*], [*sections distinct*], [*random mean (sd) [min, max]*], [*arms \>= / \<= sections*], [*uniform formula*], [*progression control*], [*collision pairs sections / random mean*],
  [1021], [1063], [1063], [1060.7 (10.3) [1017, 1063]], [19 / 20 of 20], [1063.0], [256], [325782 / 340913],
  [2039], [2113], [2113], [2112.9 (0.2) [2112, 2113]], [19 / 20 of 20], [2113.0], [256], [166545 / 167083],
  [4093], [4021], [4007], [4015.2 (10.0) [3976, 4021]], [18 / 2 of 20], [4015.7], [256], [86581 / 87409],
  [8191], [8167], [8025], [7808.1 (304.5) [6694, 7980]], [0 / 20 of 20], [7854.2], [256], [40318 / 43649],
)

#figure(image("figures/coverage.png", width: 100%), caption: [Coverage of $E(FF_p)$ by the images of the section classes on fibre 0 against the random-base arms and the progression control. Inside the spread of the random arms at p = 1021, 2039 and at p = 4093 (first seed); below every arm at p = 4093 (second seed); above every arm at p = 8191 (both seeds). Read in NOTE.md Section 6 as heavy-tailed collision-block statistics, not as an effect on the decomposition cost.])

== Collision locus and joint collisions
#table(columns: 10, align: left, stroke: 0.4pt, inset: 4pt,
  [*p*], [*colliding pairs fibre 0*], [*tau distinct (resolved)*], [*pairs resolved*], [*other dirs rational / non-rational*], [*fibres hit*], [*joint t=1 obs/pred/chance*], [*t=2*], [*t=3*], [*t\* pred/obs/chance*],
  [1021], [325782], [2601 (773)], [291073], [731 / 4665], [411], [9 / 0 / 308.3], [0 / 0 / 294.2], [116 / 99 / 298.5], [t=398: 6128 / 6293 (165 unresolved) / 329.8],
  [2039], [166545], [1262 (364)], [148308], [317 / 2179], [219], [0 / 0 / 78.3], [76 / 0 / 88.5], [224 / 179 / 79.4], [t=1240: 5845 / 5845 (0 unresolved) / 78.2],
  [4093], [86581], [659 (205)], [78004], [224 / 1206], [164], [0 / 0 / 20.5], [0 / 0 / 22.7], [0 / 0 / 19.3], [t=2083: 3912 / 3913 (1 unresolved) / 18.7],
  [8191], [40318], [319 (95)], [36106], [113 / 555], [81], [0 / 0 / 4.1], [0 / 0 / 5.5], [0 / 0 / 4.4], [t=870: 2596 / 2596 (0 unresolved) / 6.3],
)

Predicted joint collisions with fibre 0 over all rational fibres $t != 0$ (resolved $tau$ only): the mean matches the chance expectation, the median is 0.
#table(columns: 9, align: left, stroke: 0.4pt, inset: 4pt,
  [*p*], [*fibres*], [*fibres with 0*], [*mean*], [*median*], [*q90*], [*q99*], [*max*], [*chance at t = 1*],
  [1021], [1021], [610], [291.6], [0], [855], [3912], [6128], [308.3],
  [2039], [2039], [1820], [73.7], [0], [48], [2596], [5845], [78.3],
  [4093], [4093], [3929], [19.6], [0], [0], [676], [3912], [20.5],
  [8191], [8191], [8110], [4.5], [0], [0], [0], [2596], [4.1],
)

#figure(image("figures/joint_collisions.png", width: 100%), caption: [Joint collisions between fibre 0 and a second fibre: chance expectation under fibre independence, the exact prediction from the tangent cones of the difference sections, and the observation. The fibres t = 1, 2, 3 receive nothing or a predicted tau block; the positive-control fibre $t^*$ receives exactly its predicted block on the resolved pairs.])

#figure(image("figures/joint_distribution.png", width: 100%), caption: [Distribution over all rational fibres of the predicted joint collisions with fibre 0: the mean equals the chance expectation, the median is zero, and a few fibres carry blocks of thousands of pairs.])

#figure(image("figures/tau_resolution.png", width: 100%), caption: [Difference sections of colliding pairs by degree, and where their other tangent-cone directions at $O$ point: mostly to non-rational (conjugate) fibres, the rational ones spread over hundreds of fibres.])

== A/A second seed 20261206

#table(columns: 10, align: left, stroke: 0.4pt, inset: 4pt,
  [*p*], [*N*], [*rigidity fail*], [*on-curve fail*], [*identity fail*], [*tangent-cone fail*], [*lines fail*], [*sections vs random mean (sd), arms \>= / \<=*], [*joint t=1,2,3*], [*t\* pred / obs*],
  [1021], [971], [0], [0], [0], [0], [0], [971 vs 971.0 (0.2), 19 / 20], [676, 10, 168 (all resolved pairs predicted)], [8504 / 8793 (289 unresolved)],
  [2039], [2111], [0], [0], [0], [0], [0], [2111 vs 2110.9 (0.2), 19 / 20], [8, 0, 0 (all resolved pairs predicted)], [6334 / 6341 (7 unresolved)],
  [4093], [4093], [0], [0], [0], [0], [0], [3963 vs 4080.8 (20.6), 20 / 0], [0, 0, 0 (all resolved pairs predicted)], [3912 / 3913 (1 unresolved)],
  [8191], [8147], [0], [0], [0], [0], [0], [8081 vs 7776.9 (485.3), 0 / 20], [0, 0, 0 (all resolved pairs predicted)], [2596 / 2596 (0 unresolved)],
)

= Reading

Branch (B) is closed as a source of smoothness: finding the section of height $<= H$ through a point is, up to polynomial-time linear algebra, the bounded decomposition of that point over the base points (Lemma B); the instrument confirms the rigidity it rests on at every class, and Lemma C shows that the relations of the lifted factor base (the specialization kernel) are a $p$-dependent tangent-cone condition that the lattice does not see. The coverage of the lift's smooth set at height $<= 8$ lies inside the spread of the 20 random arms at p = 1021, 2039 and at p = 4093 in the first seed, below every arm at p = 4093 in the second seed and above every arm at p = 8191 in both seeds: a few percent of N with prime-dependent sign, consistent with the heavy-tailed collision-block structure that Lemma C gives both arms (a height-4 kernel element on fibre 0 at p = 4093 in both seeds, none at p = 8191), recorded as a deviation from the preregistered prediction and not as a result. Residue R1 of the global-lift desk stays open. What remains for smoothness on $E(FF_p)$ is branch (C), where the acceptance test is the lab's `lead-sweep`: selector density times decomposition cost below the matched rho step cost.

= Scope

Toy primes 1021 to 8191, synthetic curves, no production targets. Exact checks are exact; statistics carry controls and a second seed. Lemmas carry prose proofs `[pcc:unverified]`; no Lean built in this session (recorded as proof obligations). No S3 checkpoint, no benchmark record, no leaderboard change: this is an exact toy, not a timing or an experiment launcher.
