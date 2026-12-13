#set page(paper: "a4", margin: 2cm)
#set text(size: 10pt)
#set heading(numbering: "1.")
#align(center)[#text(size: 15pt, weight: "bold")[p+1 as a source of smoothness for prime-field ECDLP index calculus] \
#text(size: 9pt)[`research/pplus1_smoothness_fp_ic_20261206` · started 2026-12-06, census 2026-12-13 · every number `[pcc:unverified]` · no speed or breakthrough claim]]

= Question and answer
The owner asked whether p+1 can be a source of smoothness for ECDLP over F_p inside index calculus. Over F_p the integer p+1 is the order of one algebraic object, the norm-one torus $T_2(F_p) = mu_(p+1) subset F_(p^2)^times$; its trace image (the "p+1 half" of $F_p$), its Dickson coset and subgroup fibres (the PKM torus tower), the supersingular auxiliary curve of order p+1, the nodal cubic $y^2 = x^3 + nu x^2$ and the quadratic twist are all views of it. For an ordinary prime-order curve E there is no nonzero homomorphism between $E(F_p)$ and any group of order p+1, p−1 or p+1+t (Lemma 1: $gcd(N, p+1) = 1$), so the transfer reading is closed. The density reading is capped by Lemma 2 (at most $binom(n, m)$ targets are m-sums of any n-point base, and a random base attains it up to $1 - o(1)$); the exact census below finds every p+1-structured base random-like. The remaining lever is the solving degree of the Dickson tower, which the lab's record measures equal to the split tower. p+1 is a representation, not a smoothness.

= Lemmas (proof obligations for Lean; Lean unavailable this session)
*Lemma 1.* $p > 16$, $\# E(F_p) = N$ prime, $N in.not {p, p+1}$ $arrow.r.double$ $gcd(N, p+1) = gcd(N, p-1) = gcd(N, p+1+t) = 1$, hence $"Hom"(E(F_p), G) = 0$ for every abelian $G$ of those orders. Proof: Hasse's bound leaves no proper divisor of p±1 in $[p+1-2sqrt(p), p+1+2sqrt(p)]$; $N | 2(p+1) - N$ reduces to $N | p+1$. \
*Lemma 2.* $sum_Q r_V(Q) = binom(n, m)$ for every $V$ with $|V| = n$; so the hit probability of a uniform target is $<= binom(n, m) \/ N$ whatever structure $V$ carries (the identity behind `KN-FIND-007`, `EV-FBG-001`). \
*Lemma 3.* $|union.big_(d | p+1, d <= B) "Tr"(mu_d)| = 2 + sum_(2 < d <= B, d | p+1) phi(d)\/2 <= 2 + B tau(p+1)\/2$: the smooth-order union is no more concentrated than an interval.

= Census design (frozen `PROTOCOL.md`, errata `PROTOCOL_ERRATA.md`)
Instrument `native/pplus1-census` (Rust, no dependencies, exact arithmetic, 5 unit tests). Four primes, two master seeds (`0x…20261206`, `0x…20261207`, A/A). Smooth p+1: 69119 ($2^9 dot 3^3 dot 5$), 1866239 ($2^9 dot 3^6 dot 5$); rough controls 65557, 1048681 ((p+1)/2 prime). Per prime a seeded ordinary prime-order curve, its full log table, and for m = 2, 3, 4 the exact census of unordered m-subsets of every base: distinct nonzero sums, multiplicity histogram, p+1-half fraction. Arms: Dickson coset fibres (two cosets per d), Dickson subgroups, smooth-order unions; per size an interval (negative control), an arithmetic progression (planted concentration), 20 matched random bases (null, z-scores). Positive control: the same Dickson sets on the nodal cubic, whose group is $mu_(p+1)$ (isomorphism checked on all p+1 points, 0 failures).

= Results (`records/SUMMARY.md`)
#table(columns: (auto, 1fr), stroke: 0.4pt, inset: 4pt,
[*P1 null*], [352 of 353 cells within $|z| <= 3$. Dickson and union arms: 101 informative cells, max $|z|$ = 2.63, mean z = +0.07. Interval arms: 134 cells, max $|z|$ = 3.28 (`interval_L64`, p = 1048681, one seed only; +0.35 at the other).],
[*P2 detector*], [arithmetic-progression arms at m = 2: z from −130 to −1279; holds.],
[*P3 torus control*], [as worded ("≤ d") mis-stated for the signed base; corrected exact values $(m+1)d - [m "even"]$ (coset) and $d - 1$ (subgroup) met in every nodal cell of both seeds, residue check true, z from −373 to −8.3 × 10#super[6] (erratum 1).],
[*P4 A/A*], [no Dickson or union cell disagrees between seeds; the single P1 exception is the preregistered multiple-comparison case (expectation ≈ 0.95 cells at $|z| > 3$ over 353).],
)
Every Dickson coset base lies entirely in the p+1 half, yet its 2-sums split 1/2 : 1/2 between the halves within one random sd: the half is a property of abscissae that the group law forgets at the first addition.

#figure(image("figures/zscores.svg", width: 100%), caption: [z of the distinct m-sum count against 20 matched random bases; grey band $|z| <= 3$; arithmetic-progression arms off scale.])
#figure(image("figures/nodal_control.svg", width: 72%), caption: [Positive control: the same Dickson sets on the nodal cubic collapse to $(m+1)d - [m "even"]$ distinct sums.])
#figure(image("figures/half_fraction.svg", width: 72%), caption: [Fraction of distinct 2-sums in the p+1 half, all arms.])

= Verdict and what remains
Under the frozen rule: p+1 structure is invisible to the m-sum census on an ordinary prime-order curve (Lemma 2, `KN-FIND-007`); transfer is closed by Lemma 1; the only lever is R2, the solving degree of the Dickson/torus presentation, already measured equal to the split Dickson tower (`pkm_torus_tower_20261114`) with the M31/M61 wall at m ≥ 5. Nothing here justifies a new instrument; a `lead-sweep` arm on the existing `prime-isogeny` plug-in is the standing test. Limits: p ≤ 2^21, m ≤ 4, two curves per prime, wall times are not a benchmark. Blockers: research-kb, ecdb, lead atlas, Lean, Conductor and the S3 checkpoint push were unavailable (recorded in `NOTE.md` §7).
