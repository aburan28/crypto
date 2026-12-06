= Status
<status>
#strong[Exact structural computation; no ECDLP cost measurement, no speed claim.] Requested by the owner on 2026-12-05 ("deep dive on NIST P-256 and Curve25519 for the complex multiplication characteristics"). Instrument: PARI/GP 2.15.4 (compiled C library; transcripts in #link("gp/")[`gp/`]). Public standardized curves only (FIPS 186-4 / SP 800-186 P-256, RFC 7748 Curve25519), with secp256k1 as the small-discriminant foil. Branch `claude/nist-p256-curve25519-mult-a9hs71`, crypto PR \#6970 (the `docs/ACTIVE.md` line went up in draft PR \#6965, which the owner merged on its own), workspace PR \#421 (results-index record).

Evidence labels, as in `research/p224_class_number_20261022/`: #strong[EXACT] (a theorem plus exact integer or finite-field arithmetic, every prime factor proved prime by PARI `isprime`, APR-CL), #strong[ESTIMATE] (a truncated Euler product with a stated control), #strong[EXTERNAL] (copied from a cited page or study and re-derived here where marked), #strong[HEURISTIC] (random model). Every headline number is an unverified assertion in the sense of the repository’s proof-carrying-claim rule, `[pcc:unverified]`, reproducible from the transcripts with the commands in section 14.

= 1. Question and scope
<question-and-scope>
For an ordinary elliptic curve `E/F_p` with trace `t`, the Frobenius endomorphism `π` satisfies `π² − tπ + p = 0`, so `Z[π]` is an order in the imaginary quadratic field `K = Q(√(t² − 4p))`, and

```
Z[π]  ⊆  End(E)  ⊆  O_K,        disc Z[π] = Δ_π = t² − 4p = f_π² D_K,
disc End(E) = f_E² D_K  with  f_E | f_π.
```

"CM characteristics" of a curve therefore means: the Frobenius discriminant `Δ_π` and its factorization, the fundamental discriminant `D_K` and the conductor `f_π`, which order in the ladder is the actual endomorphism ring (decided prime by prime by the position of `E` in its `ℓ`-isogeny volcanoes), the class number `h(O_K)` (the number of curves on the crater of every volcano, the degree of the Hilbert class polynomial), and the consequences: whether any endomorphism other than `±1` is cheap enough to speed up scalar multiplication (GLV) or to fold a rho walk, what the small primes look like (Elkies / Atkin / ramified), and the twist and embedding-degree facts that share the same input. The curve-algebra skill’s four discriminants are kept apart throughout (section 4).

Both curves were generated without the CM method (P-256 from a SHA-1 seed, Curve25519 as the smallest Montgomery coefficient meeting the order conditions), so the expected answer is "no useful CM"; the point of the deep dive is to make that exact: which order, which conductor, which volcano level, how large the class group is, and how far the cheapest non-trivial endomorphism is from being useful.

= 2. Results at a glance
<results-at-a-glance>
#align(center)[#table(
  columns: 4,
  align: (col, row) => (left,left,left,left,).at(col),
  inset: 6pt,
  [], [NIST P-256 (secp256r1)], [Curve25519], [secp256k1 (foil)],
  [field],
  [`p = 2²⁵⁶ − 2²²⁴ + 2¹⁹² + 2⁹⁶ − 1` (256 bits), `p ≡ 7 mod 8`],
  [`p = 2²⁵⁵ − 19` (255 bits), `p ≡ 5 mod 8`],
  [`p = 2²⁵⁶ − 2³² − 977`],
  [model],
  [`y² = x³ − 3x + b`],
  [`y² = x³ + 486662x² + x` (Montgomery)],
  [`y² = x³ + 7`],
  [`#E(F_p)` (SEA re-check, EXACT)],
  [`n`, prime, `E(F_p)` cyclic],
  [`8ℓ`, `ℓ` a 253-bit prime, `E(F_p) ≅ Z/8ℓ` cyclic],
  [`n`, prime],
  [trace `t`],
  [`89188191154553853111372247798585809583` (127 bits, odd)],
  [`−221938542218978828286815502327069187962` (128 bits, `t/2` odd)],
  [`432420386565659656852420866390673177327`],
  [`Δ_π = t² − 4p`],
  [258 bits, `≡ 5 mod 8`],
  [257 bits, `v₂ = 4`, `Δ_π/16 ≡ 7 mod 8`],
  [`−3·f_π²`],
  [factorization of `|Δ_π|` (EXACT)],
  [`3 · 5 · 456597257999 · 1428624589419343516204097 · 46523541035814968339936406074986559003387` (2, 3, 39, 81, 136 bits)],
  [`2⁴ · 16451 · 8312956054562778877481 · 83326725728999296701078628838522133333655224556987` (15, 73, 166 bits)],
  [`3 · f_π²`, `f_π = 303414439467246543595250775667605759171` (128 bits)],
  [fundamental discriminant `D_K`],
  [`= Δ_π` (squarefree, `≡ 1 mod 4`), 258 bits, `log₂|D_K| = 257.975`],
  [`= Δ_π/4 = −4 · 16451 · q₇₃ · q₁₆₆`, 255 bits, `log₂|D_K| = 254.655`],
  [`−3`],
  [conductor `f_π = [O_K : Z[π]]`],
  [#strong[1]],
  [#strong[2]],
  [`f_π` (128 bits)],
  [splitting of 2 in `O_K`],
  [inert (`D_K ≡ 5 mod 8`)],
  [ramified (`D_K ≡ 4 mod 8`, `D_K/4 ≡ 3 mod 4`)],
  [inert],
  [#strong[End(E)] (EXACT)],
  [#strong[`= Z[π] = O_K`] (maximal order; `f_E = f_π = 1`)],
  [#strong[`= Z[π]`, index 2 in `O_K`]: `E` is on the floor of its depth-1 2-volcano (one rational 2-isogeny)],
  [`= O_K = Z[ζ₃]` (`j = 0`)],
  [disc End(E)],
  [`D_K`],
  [`Δ_π = 4·D_K`],
  [`−3`],
  [`Aut(E)`],
  [`{±1}`],
  [`{±1}`],
  [`μ₆`],
  [2-rank of `Cl(O_K)` (genus theory, EXACT given the factorization)],
  [`ω(D_K) − 1 = 4`],
  [`ω(D_K) − 1 = 3`],
  [0],
  [`h(O_K)`],
  [ESTIMATE `1.5517 × 10³⁸ = 2^126.867`],
  [ESTIMATE `3.6076 × 10³⁷ = 2^124.762`],
  [1 (EXACT)],
  [`h(End(E))`],
  [same],
  [`h(Z[π]) = 2·h(O_K)` (ESTIMATE `2^125.762`)],
  [1],
  [cheapest non-integer endomorphism (geometric degree, EXACT lower bound)],
  [`⌈|D_K|/4⌉`, a 256-bit integer],
  [`⌈|Δ_π|/4⌉ = |D_K|`, a 255-bit integer],
  [degree 1: `(x, y) ↦ (βx, y)`, verified `φ(G) = [λ]G`],
  [rational `ℓ`-isogenies, `ℓ ≤ 47`],
  [2: none; 3, 5: one each (ramified); 7, 19, 31: none (Atkin); 11, 13, 17, 23, 29, 37, 41, 43, 47: two (Elkies)],
  [2: one (floor); 3–19, 37, 43: none (Atkin); 23, 29, 31, 41, 47: two (Elkies)],
  [—],
  [quadratic twist order (EXACT)],
  [`3 · 5 · 13 · 179 · q₂₄₁`, `q₂₄₁` a 241-bit prime],
  [`4 · ℓ′`, `ℓ′` a 253-bit prime; twist cyclic, also on the floor],
  [—],
  [embedding degree of the prime-order subgroup (EXACT)],
  [`k = (n − 1)/3 ≥ 2²⁵⁴`],
  [`k = (ℓ − 1)/6 ≥ 2²⁴⁹`],
  [—],
  [anomalous (`#E = p`), supersingular],
  [no, no],
  [no, no],
  [no, no],
  [registry `end` field (`docs/curves/ICV1.md`) today],
  [`unk`],
  [`unk`],
  [`unk`],
)
]

Reading the table: both curves have the generic CM profile of a randomly chosen ordinary curve — a fundamental discriminant of about the size of `4p`, a class group of about `√|D_K|` elements, and no endomorphism of degree below `2²⁵⁵`. What is new relative to the registry and the public pages is the exact determination of the ring: P-256’s endomorphism ring is the full maximal order `O_K`; Curve25519’s is the Frobenius order `Z[π]` itself, one step below `O_K` at the prime 2, and the single rational 2-isogeny of Curve25519 climbs to a curve whose ring is `O_K` (its `j`-invariant is given in section 6). Figures: #link("figures/fig2_order_ladder.svg")[fig2] (ladder), #link("figures/fig3_volcanoes.svg")[fig3] (volcanoes), #link("figures/fig1_convergence.svg")[fig1] (class-number estimate), #link("figures/fig4_landscape.svg")[fig4] (landscape).

#figure([#image("figures/fig2_order_ladder.svg")],
  caption: [
    Figure 2. The order ladder Z\[π\] ⊆ End(E) ⊆ O\_K for secp256k1, P-256 and Curve25519: discriminants, indices and class numbers (h exact only for D \= −3). Source: figures/data.json from gp/\*.out.
  ]
)

= 3. Inputs, verified
<inputs-verified>
`gp/cm_main.out`, section headers "NIST P-256" and "Curve25519":

- The published base points lie on the curves (`ellisoncurve`), `[n]G = O` for P-256 and `[ℓ]G = O`, `[8ℓ]G = O` for Curve25519’s `u = 9` (its `y`-coordinate agrees with RFC 7748 up to sign).
- `ellcard` (PARI’s SEA) recomputes the group orders independently of the standards: `115792089210356248762697446949407573529996955224135760342422259061068512044369` for P-256 (1.8 s) and `57896044618658097711785492504343953926856930875039260848015607506283634007912 = 8ℓ` for Curve25519 (1.3 s); both equal the declared orders. `n` and `ℓ` are proved prime (`isprime`, `gp/verify_known.out`).
- `ellgroup`: both groups are cyclic. For Curve25519 the 2-division cubic has exactly one `F_p`-root (`A² − 4 = 486660 · 486664` is a non-square mod `p`), so `E(F_p)[2] ≅ Z/2` and the 2-part is `Z/8`. P-256 has no rational 2-torsion (odd order).
- Both model discriminants are nonzero (nonsingular); both traces are nonzero mod `p` (ordinary); neither order equals `p` (not anomalous).
- The external parameter pages agree with the standards (`sources/SOURCES.md`; the hex traces, twist orders and CM-discriminant values of DiSSECT are re-derived exactly in `gp/verify_known.out`).

= 4. Four discriminants, kept apart
<four-discriminants-kept-apart>
#align(center)[#table(
  columns: 5,
  align: (col, row) => (left,left,left,left,left,).at(col),
  inset: 6pt,
  [symbol], [formula], [P-256], [Curve25519], [role],
  [`Δ_model`],
  [`−16(4a³ + 27b²)` (short Weierstrass)],
  [nonzero mod `p`; std-curves prints `47064476442213300654454205837611899485069387829947879813735601543372794627813`, re-derived],
  [Montgomery model `y² = x³ + Ax² + x`: std-curves prints `3789438435840 = 16(A² − 4)`],
  [nonsingularity only; says nothing about CM],
  [`Δ_π`],
  [`t² − 4p`],
  [`−455213823400003756884736869668539463648899917731097708475249543966132856781915` (258 bits)],
  [`−182327461952346943041501861960574501101830607238491160231834140453704173566352` (257 bits)],
  [discriminant of the Frobenius order `Z[π]`],
  [`disc End(E)`],
  [`f_E² D_K`, `f_E | f_π`],
  [`= Δ_π`],
  [`= Δ_π`],
  [discriminant of the actual ring (section 6)],
  [`D_K`],
  [squarefree kernel of `Δ_π` with the discriminant congruence],
  [`= Δ_π`],
  [`= Δ_π / 4 = −45581865488086735760375465490143625275457651809622790057958535113426043391588` (255 bits)],
  [discriminant of the CM field `K`; `h(D_K)` counts the crater],
)
]

The DiSSECT "CM discriminant" is `Δ_π` for P-256 and `Δ_π/4 = D_K` for Curve25519, i.e. the fundamental discriminant in both cases (`gp/verify_known.out`). std-curves prints `Δ_π` for P-256 and no CM value for Curve25519; its Curve25519 "Discriminant" `3789438435840` is the Montgomery model discriminant `16(A² − 4)`, not a CM quantity.

= 5. Frobenius discriminants: factorization, fundamental discriminant, conductor
<frobenius-discriminants-factorization-fundamental-discriminant-conductor>
#strong[P-256 (EXACT).] `Δ_π = −3 · 5 · 456597257999 · 1428624589419343516204097 · 46523541035814968339936406074986559003387`. Trial division to `10⁷` finds `3 · 5` and leaves a 255-bit composite cofactor (`gp/cm_main.out`); the three large factors are the ones recorded in `research/p224_class_number_20261022/README.md` (from the SafeCurves factorization, "probable" there). Here `gp/verify_known.out` checks the product exactly and proves all five factors prime with `isprime` (APR-CL), so the factorization is now #strong[proved], not probable. `Δ_π` is odd, squarefree and `≡ 1 mod 4` (`≡ 5 mod 8`), so `D_K = Δ_π` is fundamental and `f_π = 1`: `Z[π]` is already the maximal order. The 2-adic rule is visible in the trace: `t` odd gives `X² − tX + p ≡ X² + X + 1 mod 2`, irreducible, so 2 is inert in `Z[π]`, there is no rational 2-torsion, and no 2-volcano exists.

#strong[Curve25519 (EXACT).] `Δ_π = −2⁴ · 16451 · 8312956054562778877481 · 83326725728999296701078628838522133333655224556987`. Trial division finds `2⁴ · 16451` and leaves a 239-bit (72-digit) composite; `factorint` splits it in 56 s (`gp/disc255_cofactor.out`: ECM finds the 22-digit prime, the 50-digit cofactor is proved prime), product and `isprime` checked, both exponents 1. The 2-adic rule: `t` even with `t/2` odd and `p ≡ 5 mod 8` give `v₂(Δ_π) = 4` and `Δ_π/16 ≡ 7 mod 8`, i.e. `Δ_π/16 ≡ 3 mod 4`, so the fundamental discriminant keeps a factor 4: `D_K = Δ_π/4 = −4 · 16451 · q₇₃ · q₁₆₆` (`coredisc` agrees), `f_π = 2`, and 2 is #strong[ramified] in `O_K`. The odd part is squarefree, so no odd prime divides the conductor. `[O_K : Z[π]] = 2`.

#strong[secp256k1 (foil, EXACT).] `Δ_π = −3 · f_π²` with `f_π = 303414439467246543595250775667605759171` (128 bits): a huge conductor over a tiny field discriminant. Because `j = 0` is the class-number-one invariant of `D = −3`, `End(E) = O_K = Z[ζ₃]` sits at the top of a 128-bit-deep tower of orders; the Frobenius order is far from maximal. This is the opposite corner of the landscape (figure 4) from the two random curves.

= 6. The endomorphism ring: which rung of the ladder
<the-endomorphism-ring-which-rung-of-the-ladder>
The rule (Kohel 1996; Fouquet–Morain 2002; Sutherland 2012): for a prime `ℓ | f_π` the connected component of `E` in the graph of rational `ℓ`-isogenies is a volcano of depth `v_ℓ(f_π)`; `v_ℓ(f_E) = depth − (height of E above the floor)`; a vertex is on the floor iff it has exactly one rational `ℓ`-isogeny (one root of `Φ_ℓ(X, j(E))` in `F_p`), and interior and crater vertices have `ℓ + 1`. For `ℓ ∤ f_π` nothing is to decide: `End(E)` is maximal at `ℓ`, and the number of rational `ℓ`-isogenies is 0, 1 or 2 according as `ℓ` is inert, ramified or split in `O_K` (`(D_K/ℓ) = −1, 0, +1`). Figure 3 draws what was computed.

#strong[P-256.] `f_π = 1`, so there is nothing to decide: `End(E) = O_K` (EXACT). The computed root counts of `Φ_ℓ(X, j)` match the splitting of `D_K` at every `ℓ ≤ 47` (section 8): `ℓ = 3` and `ℓ = 5` divide `D_K` once each and give exactly one rational isogeny (the horizontal, ramified edge of a depth-0 volcano); the inert primes give none; the split primes give two. The registry entry `icv1-fp256-t89188191154553853111372247798585809583-f188c491` can carry `end = D_K` (the number in section 4) and `level = crater` at every `ℓ`.

#strong[Curve25519.] `f_π = 2`: the 2-volcano has depth 1, so the only question is whether `E` sits on the crater (`End = O_K`) or on the floor (`End = Z[π]`). `Φ₂(X, j(E))` has exactly #strong[one] root in `F_p` (`gp/cm_main.out`, line `l=2: ... #rational l-isogenies=1 ... walk [1, 0, 0]`), consistent with `E(F_p)[2] ≅ Z/2` (one kernel `⟨(0,0)⟩`). Hence `E` is on the floor and #strong[`End(E) = Z[π]`], `disc End(E) = Δ_π = 4 D_K`, index 2 in `O_K` (EXACT). The climb is explicit: the Vélu 2-isogeny with kernel `⟨(0,0)⟩` maps `y² = x³ + Ax² + x` to `Y² = X³ − 2AX² + (A² − 4)X`, whose invariant

```
j' = 43568718494741276676866088815864995635559167777804559368335083089150099697741
```

is a root of `Φ₂(X, j(E))`, has the same group order `8ℓ` (SEA), full rational 2-torsion (`E'(F_p) ≅ Z/2 × Z/4ℓ`), and #strong[three] rational 2-isogenies: it is a crater vertex with `End(E') = O_K`. Its three neighbours are Curve25519 itself (one rational 2-isogeny, floor), a second floor curve (`j = 49448804496334377399414066571719315954670311870371249815798391467038171309892`, one rational 2-isogeny) and the other crater vertex (`j'' = 18734953496051071385294018418999294216227180062912144985581487815619741358693`, three rational 2-isogenies). That the horizontal edge joins two distinct vertices says the class of the ramified prime `𝔩 | 2` has order exactly 2 in `Cl(O_K)`, not 1. The quadratic twist (`Y² = X³ + 2AX² + 4X`, order `4ℓ′`, cyclic, same `j`) also has one rational 2-isogeny: the twist’s ring is likewise `Z[−π] = Z[π]`. For the registry: `end = Δ_π` (section 4), `level = floor` at `ℓ = 2`, crater at every other `ℓ`.

Consequences of `End(E) = Z[π]` rather than `O_K` for Curve25519: the endomorphism algebra is unchanged (`K`), so nothing changes for the ECDLP reductions that depend on `K`; but the isogeny class splits as `h(O_K)` crater curves plus `h(Z[π]) = 2h(O_K)` floor curves (the class-number formula for the non-maximal order, `h(Z[π]) = h(O_K) · f_π · ∏_{ℓ|f_π}(1 − (D_K/ℓ)/ℓ) = 2 h(O_K)` since `(D_K/2) = 0`), i.e. the class of Curve25519 contains about `3 h(O_K) ≈ 2^126.3` `F_p`-isomorphism classes, two thirds of them on the floor with Curve25519.

#figure([#image("figures/fig3_volcanoes.svg")],
  caption: [
    Figure 3. The computed small-prime pictures: (a) Curve25519’s depth-1 2-volcano with the curve on the floor and the Vélu climb to the crater curve j’; (b) P-256 at ℓ \= 2 (inert, isolated) and ℓ \= 3, 5 (one horizontal ramified edge each); (c) the shape of an Elkies crater, not walkable at h ≈ 2^127.
  ]
)

= 7. Class numbers: estimates, controls, genus theory
<class-numbers-estimates-controls-genus-theory>
Dirichlet’s formula for `D < −4`: `h(D) = √|D| · L(1, χ_D) / π`, with `L(1, χ) = ∏_q (1 − χ(q)/q)⁻¹` over primes. An exact `h` for a 255–258-bit discriminant is out of reach here (the earlier study’s section "Can `h` be computed exactly?" applies unchanged: Buchmann’s subexponential algorithm is practical only to roughly 100 bits of discriminant on this hardware), so the value is an #strong[ESTIMATE] from the truncated product, `h_B = √|D| L_B(1, χ)/π`.

#align(center)[#table(
  columns: 3,
  align: (col, row) => (right,right,right,).at(col),
  inset: 6pt,
  [`B`], [P-256 `log₂ h_B`], [Curve25519 `log₂ h_B`],
  [`10³`],
  [126.87994],
  [124.75269],
  [`10⁴`],
  [126.87181],
  [124.75516],
  [`10⁵`],
  [126.86668],
  [124.75985],
  [`10⁶`],
  [126.86728],
  [124.76171],
  [`10⁷`],
  [126.86705],
  [124.76246],
  [`10⁸`],
  [126.86716],
  [124.76235],
  [`10¹⁰` (this study, `gp/euler_1e10.out`)],
  [126.86716],
  [124.76239],
  [`10¹⁰` (EXTERNAL: `research/p224_class_number_20261022`, native Rust sieve, `L = 0.722539`)],
  [126.8672],
  [—],
)
]

Headline: #strong[`h(O_K) ≈ 1.5517 × 10³⁸ = 2^126.87` for P-256 and `≈ 3.6076 × 10³⁷ = 2^124.76` for Curve25519] (figure 1; the `10¹⁰` values of section 7a). The P-256 value reproduces the earlier study’s `B = 10¹⁰` number to five significant figures with a different implementation (PARI `forprime` + `kronecker` against the study’s Rust segmented sieve), which is the cross-check the two instruments owe each other.

Controls. (i) The estimator against exact class numbers: 12 random fundamental discriminants of 60–67 bits drawn with `setrand(20261206)`, `quadclassunit` (GRH) for the exact `h`, Euler product to `B = 10⁷`: maximum relative error `1.5 × 10⁻⁴`, mean `−4.1 × 10⁻⁵` (`gp/cm_main.out`, last section). (ii) The earlier study’s 400 consecutive discriminants below `−10⁷` with exact `h` by reduced forms (EXTERNAL, pre-registered): the heuristic random-sign `3σ` band covered 99.75–100 % at `B = 10³..10⁵`. (iii) HEURISTIC tail: under the random-sign model the standard deviation of `ln L` beyond `B` is about `1/√(B ln B)`: `2.1 × 10⁻⁶` at `B = 10¹⁰`, `2.3 × 10⁻⁵` at `10⁸`. The GRH-conditional explicit interval of the earlier study (half-width 0.0167 in `ln L` at `B = 10¹⁰` for P-256 with the assumed constant `c = 1/π`) is not recomputed here; for P-256 it carries over verbatim since `D_K` is the same number. Nothing about `h` is proved beyond what genus theory gives.

Genus theory (EXACT, given the proved factorizations). The 2-rank of `Cl(O_K)` is one less than the number of prime discriminants dividing `D_K`: P-256 has five (`−3, 5, −456597257999, …`), rank #strong[4], so `16 | h`; Curve25519 has four (`−4, −16451, q₇₃, q₁₆₆` with the signs that make each `≡ 1 mod 4` or equal `−4`), rank #strong[3], so `8 | h`. The earlier study’s Rédei 4-rank 0 for P-256 (so `v₂(h) = 4` exactly) is EXTERNAL and not recomputed.

What `h ≈ 2^125`–`2^127` means. The Hilbert class polynomial `H_{D_K}` has degree `h(O_K)`; neither curve can have been produced by the CM method, and no CM-based construction can be run on their field. The crater of every Elkies volcano of either curve is a cycle of length `ord[𝔩] | h(O_K)`, so the isogeny classes are generic: about `h(O_K)` curves for P-256, about `3h(O_K)` for Curve25519 (section 6). None of this is an ECDLP statement: the discrete logarithm transfers unchanged along every isogeny, and the size of a class group says nothing by itself about the hardness of the curve’s DLP (the same caveat as the earlier study).

= 7a. Euler product to B \= 1e10 (this study)
<a.-euler-product-to-b-1e10-this-study>
The job `gp/euler_1e10.gp` records `ln L_B`, `L_B`, `h_B`, the split / inert / dividing prime counts and the wall time at the checkpoints `1, 2, 5 × 10^k`, `k = 3..10`, for both fundamental discriminants (`gp/euler_1e10.out`). The final values and the counts are in that file and plotted in figure 1; the table below is filled from it.

#align(center)[#table(
  columns: 6,
  align: (col, row) => (left,right,right,right,left,right,).at(col),
  inset: 6pt,
  [discriminant], [`L_{10¹⁰}(1, χ)`], [`h_{10¹⁰}`], [`log₂ h`], [primes `≤ 10¹⁰`: split / inert / dividing `D_K`], [wall],
  [P-256 `D_K`],
  [0.7225392],
  [`1.55174 × 10³⁸`],
  [126.86716],
  [227 535 706 / 227 516 803 / 2 (`3`, `5`)],
  [396 s],
  [Curve25519 `D_K`],
  [0.5308557],
  [`3.60764 × 10³⁷`],
  [124.76239],
  [227 543 511 / 227 508 998 / 2 (`2`, `16451`)],
  [397 s],
)
]

The P-256 line agrees with the earlier study’s `L = 0.722539`, `h = 1.5517 × 10³⁸`, `2^126.8672` (EXTERNAL, Rust sieve, `B = 10¹⁰`) to the digits that study prints. For both discriminants the last two decades (`10⁸ → 10¹⁰`) move `log₂ h` by less than `10⁻⁴`, in line with the heuristic tail `σ(ln L) ≈ 1/√(B ln B) = 2.1 × 10⁻⁶` at `B = 10¹⁰` (HEURISTIC). The two primes dividing each `D_K` below `10¹⁰` are the small ramified ones; the remaining prime factors (39, 81, 136 bits; 73, 166 bits) are above the bound.

#figure([#image("figures/fig1_convergence.svg")],
  caption: [
    Figure 1. Truncated Euler-product estimate of h(O\_K) against the bound B for both fundamental discriminants (PARI/GP, B ≤ 10^8 in gp/cm\_main.out and checkpoints to 10^10 in gp/euler\_1e10.out); the dotted line is the earlier study’s B \= 10^10 value for P-256.
  ]
)

= 8. Small primes: Elkies, Atkin, ramified
<small-primes-elkies-atkin-ramified>
`gp/cm_main.out`, block "small primes l" for each curve: `kronecker(Δ_π, ℓ)`, the number of `F_p`-roots of `Φ_ℓ(X, j)` (PARI `polmodular`), `v_ℓ(Δ_π)`, and the volcano depth where `ℓ | Δ_π`.

#align(center)[#table(
  columns: 16,
  align: (col, row) => (left,auto,auto,auto,auto,auto,auto,auto,auto,auto,auto,auto,auto,auto,auto,auto,).at(col),
  inset: 6pt,
  [`ℓ`], [2], [3], [5], [7], [11], [13], [17], [19], [23], [29], [31], [37], [41], [43], [47],
  [P-256: `(Δ_π/ℓ)`],
  [−1],
  [0],
  [0],
  [−1],
  [+1],
  [+1],
  [+1],
  [−1],
  [+1],
  [+1],
  [−1],
  [+1],
  [+1],
  [+1],
  [+1],
  [P-256: rational `ℓ`-isogenies],
  [0],
  [1],
  [1],
  [0],
  [2],
  [2],
  [2],
  [0],
  [2],
  [2],
  [0],
  [2],
  [2],
  [2],
  [2],
  [Curve25519: `(Δ_π/ℓ)`],
  [0],
  [−1],
  [−1],
  [−1],
  [−1],
  [−1],
  [−1],
  [−1],
  [+1],
  [+1],
  [+1],
  [−1],
  [+1],
  [−1],
  [+1],
  [Curve25519: rational `ℓ`-isogenies],
  [1],
  [0],
  [0],
  [0],
  [0],
  [0],
  [0],
  [0],
  [2],
  [2],
  [2],
  [0],
  [2],
  [0],
  [2],
)
]

Every root count equals what the Kronecker symbol predicts (0 inert, 2 split, 1 ramified with depth 0, 1 on the floor of the one depth-1 volcano). For SEA this is the usual Elkies / Atkin split; for the isogeny graph it says the degree of each vertex. Curve25519’s run of eight consecutive inert odd primes (`3` to `19`) is why its `L(1, χ)` (0.531) is smaller than P-256’s (0.723): each inert prime contributes a factor `(1 + 1/ℓ)⁻¹`. The same effect is the whole of the gap between the two class numbers once `√|D_K|` is accounted for.

= 9. Twists and embedding degree
<twists-and-embedding-degree>
#align(center)[#table(
  columns: 3,
  align: (col, row) => (left,left,left,).at(col),
  inset: 6pt,
  [], [P-256], [Curve25519],
  [twist order `p + 1 + t`],
  [`3 · 5 · 13 · 179 · 3317349640749355357762425066592395746459685764401801118712075735758936647` (last factor a proved 241-bit prime)],
  [`4 · 14474011154664524427946373126085988481603263447650325797860494125407373907997` (proved 253-bit prime)],
  [generic rho on the twist’s large subgroup (ideal iteration count `√q`, unpriced)],
  [about `2^120.5`],
  [about `2^126.5`],
  [`n − 1` or `ℓ − 1`],
  [`2⁴ · 3 · 71 · 131 · 373 · 3407 · 17449 · 38189 · 187019741 · 622491383 · 1002328039319 · 2624747550333869278416773953`],
  [`2² · 3 · 11 · 198211423230930754013084525763697 · 276602624281642239937218680557139826668747`],
  [embedding degree `k = ord(p mod n)`],
  [`(n − 1)/3` (DiSSECT: complement 3, same)],
  [`(ℓ − 1)/6` (DiSSECT: complement 6, same)],
  [Frobenius on `E[n]`],
  [eigenvalues `1` and `p ≡ t − 1 mod n`],
  [eigenvalues `1` and `p ≡ t − 1 mod ℓ`],
)
]

Both embedding degrees are within a factor 3 or 6 of their maximum, so the MOV / Frey–Rück transfer lands in `F_{p^k}` with `k > 2²⁴⁹`: no transfer. The twists are strong in the usual sense (a twist-insecure curve would have a smooth `p + 1 + t`); the P-256 twist has a 241-bit prime factor, the Curve25519 twist is `4 ×` prime (the design condition of RFC 7748). The DiSSECT `kn_factorization(k=1)` lists are the factorizations of `n ∓ 1` for P-256 and of `8ℓ ∓ 1` (the full group order) for Curve25519 (`gp/verify_known.out`, `gp/cm_main.out`).

= 10. Endomorphisms and scalar multiplication (GLV), with the foil
<endomorphisms-and-scalar-multiplication-glv-with-the-foil>
The curve-algebra contract: a non-integer element `α = a + bω` of an order of discriminant `D` has norm `(T² + |D| b²)/4 ≥ ⌈|D|/4⌉`, and for an actual endomorphism the norm is its geometric degree, a lower bound on the cost of evaluating it (it is not a field-operation count).

- #strong[P-256]: `End(E) = O_K`, `|D_K| ≈ 2^257.98`, so every endomorphism other than an integer has degree at least `⌈|D_K|/4⌉ ≈ 2^255.98` — a 256-bit integer (`gp/cm_main.out`). Evaluating it costs more than the scalar multiplication it would replace. `Aut(E) = {±1}` (`j ≠ 0, 1728`). The only cheap endomorphism is negation; the only rho folding available is the negation map (ideal factor `√2`, with its own fruitless-cycle cost).
- #strong[Curve25519]: `End(E) = Z[π]`, `|Δ_π| ≈ 2^256.65`, minimal non-integer degree `⌈|Δ_π|/4⌉ = |D_K| ≈ 2^254.65` (255 bits). Same conclusion; `Aut = {±1}`. (In the larger ring `O_K`, which is #emph[not] `End(E)`, the bound would be `2^252.65`; it does not apply to Curve25519 itself.)
- #strong[secp256k1 (foil)]: `O_K = Z[ζ₃]` contains `ζ₃` of norm 1, realized as `φ(x, y) = (βx, y)` with `β³ = 1`. `gp/cm_main.out` verifies on the actual base point that `φ(G) = [λ]G` for `(β, λ) = (55594575648329892869085402983802832744385952214688224221778511981742606582254,   37718080363155996902926221483475020450927657555482586988616620542887997980018)` and for the other pair `(β², λ²)`; `λ² + λ + 1 ≡ 0 mod n`. This is the GLV bridge of the skill’s math contract: a degree-1 map, a verified subgroup action, a kernel lattice of determinant `n` with a short basis, and the `√n`-size decomposition. The `√6` ideal rho folding by `μ₆ × {±1}` follows the same way. None of that exists for P-256 or Curve25519: a 128-bit Frobenius conductor over `D = −3` (secp256k1) versus conductors 1 and 2 over 258- and 255-bit field discriminants (P-256, Curve25519).

The standard "SafeCurves `|D| > 2¹⁰⁰`" criterion (cited from memory; the page returned HTTP 502 twice during this session) is met by a margin of about 155 bits for both curves.

#figure([#image("figures/fig4_landscape.svg")],
  caption: [
    Figure 4. Landscape: log2|D\_K|, log2 h(O\_K) and the log2 of the minimal degree of a non-integer endomorphism for secp256k1, P-224 (from research/p224\_class\_number\_20261022), P-256 and Curve25519.
  ]
)

= 11. Comparison with published values
<comparison-with-published-values>
#align(center)[#table(
  columns: 5,
  align: (col, row) => (left,left,left,left,left,).at(col),
  inset: 6pt,
  [quantity], [source], [P-256], [Curve25519], [agreement (`gp/verify_known.out`)],
  [trace `t` (hex)],
  [DiSSECT],
  [`0x4319055358e8617b0c46353d039cdaaf`],
  [`-0xa6f7cef517bce6b2c09318d2e7ae9f7a`],
  [exact],
  ["CM discriminant"],
  [DiSSECT],
  [`-0x3ee69e4c05512a2feb42c40318a014ae4c618ec481b963d8454f2455ea5e97c5b` `= Δ_π = D_K`],
  [`-0x64c66bee483cf65c231138c2de80a413a110920000d1b1d90bf4b83b29b3ce64` `= Δ_π/4 = D_K`],
  [exact],
  [CM-discriminant (decimal)],
  [std-curves],
  [`−455213823400003756884736869668539463648899917731097708475249543966132856781915`],
  [not given],
  [exact],
  [factorization of `D_K`, class number],
  [DiSSECT],
  ["NO DATA (timed out)"],
  [None / "NO DATA"],
  [this study supplies both (section 5, 7)],
  [factorization of `D_K`],
  [`research/p224_class_number_20261022`],
  [same five factors, "probable"],
  [—],
  [proved here],
  [`h(O_K)` at `B = 10¹⁰`],
  [same study],
  [`1.5517 × 10³⁸`, `2^126.8672`],
  [—],
  [`2^126.8672` here (section 7, 7a)],
  [embedding degree],
  [DiSSECT],
  [`(n − 1)/3`],
  [`(ℓ − 1)/6`],
  [exact],
  [twist order],
  [DiSSECT],
  [hex value `= p + 1 + t`],
  [hex value `= p + 1 + t`],
  [exact; factored here],
  [`volcano(l=2)`],
  [DiSSECT],
  [`crater_degree 0, depth 0`],
  [present, not copied],
  [P-256 agrees (2 inert)],
  [SafeCurves disc / twist / transfer],
  [SafeCurves],
  [not retrieved (HTTP 502 ×2)],
  [not retrieved],
  [—],
)
]

= 12. What this does and does not say about the ECDLP (scoped)
<what-this-does-and-does-not-say-about-the-ecdlp-scoped>
Within the standing transfer and structure detectors (Smart, MOV / Frey–Rück, GLV folding, isogeny transfer, small-CM structure), both curves are generic: not anomalous, embedding degree above `2²⁴⁹`, no endomorphism of degree below `2²⁵⁴`, class groups of size about `2^125`–`2^127`, strong twists. This is a structural negative at the scope of these detectors, not a hardness statement, and it changes nothing in the index-calculus programme’s distance-to-rho accounting; it is recorded so that the registry’s `end: unk` for both curves can be closed and so that any future lead that needs "a small CM discriminant" or "a cheap non-trivial endomorphism" on P-256 or Curve25519 can be killed by citation.

= 13. Questions with answers
<questions-with-answers>
- #emph[Does a huge `|D_K|` alone rule out a fast endomorphism?] Yes for `End(E)`’s non-integer elements, whose degree is at least `⌈|disc End(E)|/4⌉` (section 10). It does not rule out other structure that is not an endomorphism (none of the standard ones applies here either, section 12).
- #emph[Why is Curve25519’s ring smaller than its maximal order while P-256’s is not?] Because `t` is even with `t/2` odd and `p ≡ 5 mod 8`, which forces `16 | Δ_π` with `Δ_π/16 ≡ 3 mod 4`: 2 divides the conductor once and 2 is ramified in `K`. The single rational 2-torsion point then places `E` on the floor. P-256 has odd `t`, so 2 is inert and the conductor is 1.
- #emph[Does being on the floor matter for security?] No: the DLP moves across the 2-isogeny to the crater curve `j'` and back at the cost of one 2-isogeny evaluation; `K` and `h(O_K)` are the same. It matters for bookkeeping (which curves are in the class, the `end` and `level` fields) and for any construction that needs `O_K` itself (e.g. the CM action on the crater).
- #emph[Is `h ≈ 2^126.87` a theorem?] No. It is a truncated Euler product (ESTIMATE) with a measured control (`1.5 × 10⁻⁴` relative error on seeded 64-bit discriminants at `B = 10⁷`) and an agreement with an independent implementation at `B = 10¹⁰`; the 2-rank (4 and 3) is exact.
- #emph[Does degree `2^255` mean `2^255` field multiplications?] It is a geometric degree, a lower bound on the evaluation cost, not an operation count.
- #emph[Why is `λ` a root of `x² + x + 1 mod n` for secp256k1?] Apply `φ² + φ + 1 = 0` to the order-`n` generator; the verified action `φ(G) = [λ]G` then forces the congruence. A root alone is only a candidate eigenvalue; the action was checked on `G`.

= 14. Reproduction and files
<reproduction-and-files>
```
apt-get install pari-gp                # PARI/GP 2.15.4 was used
cd research/cm_p256_curve25519_20261205/gp
gp -q -f cm_main.gp         > cm_main.out            # 1 m 51 s (SEA, polmodular, Euler product to 10^8, twist, 2-isogeny, foil, control)
gp -q -f disc255_cofactor.gp > disc255_cofactor.out  # 4 m 44 s wall (factorint 56 s + isprime of the factors)
gp -q -f verify_known.gp    > verify_known.out       # seconds (P-256 factorization proof, twist primes, hex identities)
gp -q -f euler_1e10.gp      > euler_1e10.out         # 13 m 17 s for both discriminants (Euler product to 10^10)
# figures (layout only, from figures/data.json): <venv>/bin/python figures/make_figures.py
# PDF: pandoc --wrap=none REPORT.md -t typst -o body.typ; compile report.typ with Typst (header of report.typ)
```

#align(center)[#table(
  columns: 2,
  align: (col, row) => (left,left,).at(col),
  inset: 6pt,
  [file], [content],
  [`gp/cm_main.gp`, `gp/cm_main.out`],
  [the main transcript (both curves, twist, 2-isogeny climb, foil, estimator control)],
  [`gp/cm_main_run1_ellgroup_error.out`],
  [the first run, kept: identical values up to the `ellgroup` argument error that stopped it],
  [`gp/disc255_cofactor.gp`, `.out`],
  [Curve25519 `Δ_π` cofactor factorization and primality proofs, `coredisc`, `f_π`],
  [`gp/verify_known.gp`, `.out`],
  [P-256 factorization proved, twist primes, embedding degrees, DiSSECT / std-curves identities],
  [`gp/euler_1e10.gp`, `.out`],
  [Euler product to `10¹⁰` for both `D_K` with checkpoints],
  [`figures/data.json`, `make_figures.py`, `fig*.svg`, `fig*.png`],
  [recorded values and the four figures (SVG and 150-dpi PNG)],
  [`sources/SOURCES.md`],
  [the knowledge-base receipt (what was unavailable, the fallback) and the external values as fetched],
  [`report.typ`, `report.pdf`],
  [the rendered report],
)
]

Host: the session’s 4-vCPU cloud container (shared; no isolation claim; no timing in this report is a measurement of anything but PARI’s convenience). Seeds: the only randomized step is the estimator control, `setrand(20261206)` (docs/experiment-seeds.md: seed recorded, replayable). Conductor task: the Conductor binary is not installed in this container; no task card exists for this work (recorded in the session log).

= Sources checked
<sources-checked>
See #link("sources/SOURCES.md")[`sources/SOURCES.md`]: research-kb MCP not loaded and the wrapper has no executable here; ecdb MCP unreachable (no token); lead atlas absent; fallback sweep of `research/*/README.md` found the P-224/P-256 class-number study (used and cited above) and no prior CM-structure record of Curve25519; DiSSECT and std-curves pages fetched by a Haiku web-fetch subagent; SafeCurves not retrieved (HTTP 502). Mathematics: Sutherland 18.783 lectures 13 and 16; Kohel 1996; Fouquet–Morain 2002; Sutherland, Isogeny volcanoes, 2012; Cohen, A Course in Computational Algebraic Number Theory, §5.10; Gallant–Lambert–Vanstone 2001; Bernstein 2006 / RFC 7748; FIPS 186-4, SP 800-186, SEC 2.
