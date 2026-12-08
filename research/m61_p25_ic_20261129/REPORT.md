# m = 4 index calculus at the p^(2/5) balance on selected E40 (M61): mechanisms, cost ledgers, small tests

2026-11-29 · Claude Code, branch `claude/index-calculus-ecdlp-hr5zxn`, draft PR #5556 ·
protocol frozen before data in [PROTOCOL.md](PROTOCOL.md) (`REGISTRATION.sha256`) ·
public synthetic curve, no security claim · every statement below is `[pcc:unverified]`;
no `PCC-*` id is minted and no solver or speedup is implied (AGENTS.md §4, "Scoped
Research Without a PCC Claim").

**Standing.** This note answers the owner's 2026-11-29 goal at its honest scope. It (i)
derives what an O(p^(2/5)) prime-field index calculus requires, (ii) reformulates the
four-point decomposition problem on the selected curve geometrically, (iii) writes a
miss-inclusive cost ledger for every relation-generation mechanism considered, each with
its verdict, and (iv) measures the two oracle-independent halves of the balance (yield
and rank) on the a = −3, b = 40 Mersenne family, plus the generic oracle's cost on E40
itself. It does not supply the p^(o(1)) decomposition oracle that the exponent needs;
section 6 states exactly what such an oracle must do. Section 0 is filled from the frozen
outputs in `out/`.

## 0. Outcome

- **The m = 4 balance needs an oracle that may not read the factor base.** A total below
  rho with B = p^a and linear algebra below rho requires a per-trial oracle cost below
  p^(3a−1/2), which is below B for every a < 1/4. At the p^(2/5) point (a = 1/5) the
  oracle must cost p^(o(1)). §2.1 derives this.
- **Generic methods cannot meet it.** Combining the Corrigan-Gibbs–Kogan preprocessing
  bound with the descent shows that any oracle generic in the group law costs at least
  about p^(1/5) per query, so a generic m = 4 method costs at least p^(3/5) (§2.2). A
  p^(2/5) total must therefore use the coordinate structure of F_p. Bernstein–Lange
  preprocessing rho already reaches p^(2/5) per target with p^(1/5) advice; the open part
  is the precomputation.
- **Geometric reformulation.** On the elliptic normal quintic E40 ⊂ P⁴, a decomposition
  of R is a set of four base points coplanar on the target's elliptic quartic in P³. That
  is a point of multiplicity four in an arrangement of 2B planes (§3). Pencil and
  arrangement searches reproduce the enumeration costs exactly. The one rational
  quadric cone is the negation map that the x-coordinate base already quotients out.
- **Precise failures.** Seventeen relation-generation mechanisms have miss-inclusive
  ledgers (§4). None passes the filter. They include root (μ_n) and Dickson bases,
  interval bases with small-root lattices, cofactor projection, large primes, isogeny
  transport, extension to F_{p²}, group-structured bases and pencil searches. The
  comparable family where Q^(2/5) is real, E over a degree-5 extension (Gaudry;
  Joux–Vitse), needs a subfield. The lab has measured that family end to end
  (`research/joux_vitse_n1_20261015/`: 1.2×10⁶–1.8×10⁸ times rho at q ≤ 61, crossover
  extrapolated near q ≈ 2^58); it does not transfer to F_p.
- **Measured: yield and rank behave exactly as the model assumes** (§5).
  - All 42 yield runs land within 3σ of λ = 16·C(B,4)/N on the a = −3, b = 40 family
    over 2^17−1, 2^19−1 and 2^31−1, for root bases, random bases and A/A pairs.
  - Every planted target was found, and the additive-progression control departs from
    the model as it should.
  - With one relation per target, rank B arrives after 0.73–1.47 times the
    coupon-collector count.
  - Every toy solve verified all base logs and recovered the planted logarithm.

  The oracle is therefore the only missing piece.
- **Confirmatory test.** An apparent root-base yield enrichment (6 of 7 cells, at most
  +2.64σ) was **not confirmed** on fresh streams with 16 random bases (z = −0.80 at
  100,000 targets).
- **E40 itself.** The generic 2+2 oracle with root bases found 4 relations in 37,333
  targets at B = 2447 (λT = 2.70) and 8 in 3,895 targets at B = 6502 (λT = 14.08). All 12
  replay independently, and both counts lie inside their exact Poisson intervals. The
  measured relation phase is 2.7×10¹⁴ group additions at either size, about 5.3–5.4×10⁵
  times matched rho. That is the distance a p^(2/5) oracle would have to remove.

## 1. Instance and prior state

The selected curve is `E40: y² = x³ − 3x + 40` over `p = 2^61 − 1 = 2305843009213693951`
with `#E = N = 2305843009662956113 = 7·r`, `r = 329406144237565159` prime, trace
`−449262161` (ordinary; no rational 2-torsion since N is odd, so `x³ − 3x + 40` is
irreducible over F_p). The lab's root-base fixture
([`research/m61_root_relation_20261126/`](../m61_root_relation_20261126/README.md))
certifies these facts natively, builds the multiplicative-root x-base `x ∈ μ_4950` with
`B = 2447` lift-valid coordinates, counts cofactor classes exactly, verifies supplied
rows, and provides a sparse Wiedemann solver; its
[locator contract](../m61_root_relation_20261126/locator_contract.md) states that no
relation locator exists and prices the direct routes (pair table Θ(B²), triple inventory
Θ(B³), three-versus-four matching Θ(B⁴)). The matched rho reference for the order-r
subgroup is `√(πr/4) ≈ 5.09×10⁸` group steps (negation map, random-walk model, not a
measured benchmark). The scale markers are `p^(1/5) ≈ 4705` and `p^(2/5) ≈ 2.2×10⁷`.

### Sources checked

The shared `research-kb` MCP server and its CLI fallback were absent in this runtime
(`scripts/research-kb status`: no executable), the `ecdb` MCP server was absent and the
Secrets Manager read of `ecdb/api` was refused by the session's AWS identity, and the
sibling `crypto-autoresearcher` checkout with the lead atlas is not cloned here. The
prior-art check therefore used repository records only; this is not a claim that all
prior art has been exhausted.

| Source (`repo:path`) | What it settles for this note |
| --- | --- |
| `crypto:research/m61_root_relation_20261126/{README,locator_contract,three_pair_gap,large_prime_recombination,pair_energy,pair_sum_census}.md` | E40 census (`N = 7r`, `B = 2447`), exact pair-sum distinctness (no pair-collision compression), one-large-prime and three-pair random-model ledgers, root-vs-random pair-sum energy at toy scale (no enrichment). |
| `crypto:research/p61_dickson_m7_20261127/REPORT.md` | The m = 7 Dickson-root analogue on the prime-order P-61 testbed: conditional p^(1/3) only with an exact seven-sum oracle at O(q^(4/3)); finite ledger method reused here for m = 4. |
| `crypto:docs/session-logs/2026-11-22.md` (23:19Z, PR #4924) | Dense Θ(B⁴) materialization of degree-B symmetric m = 4 generators costs p^(4/5) cold at B ≈ p^(1/5); "naive p^(2/5) oracle-only aspiration" invalidated for that route. |
| `crypto:docs/session-logs/2026-11-29.md` (ordinary graph-stage bound entry) | Generic 2+3 five-sum table law p^(5/9), fitted 0.547 [0.543, 0.554] on 36–48 bits; Kaarelson's p^(2/5+o(1)) needs a distinct p^(o(1)) oracle. |
| `crypto:RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md` §0–§1, §4.6 | Generic ceiling `S·T² ≳ n`; Coppersmith reach short of Semaev needs; multiplicative-subgroup bases make the membership polynomial sparse without changing the relation-search exponent (closed on paper 2026-10-08). |
| `crypto:docs/leads/2026-11-18/fast-ecdlp-v2-assessment/REPORT.md`, `crypto:research/kaarelson_coverage_20261118/RESULT.md` | External p^(2/m+o(1)) claim and its standing (engine-conditional oracle, enormous constants); its coverage theorem reproduces engine-free at m = 2. |
| `crypto:research/prime_ksum_k5_20261028/README.md` | Generic k-sum tables are bounded by BSGS and sit 9.7–11× above rho at 40–48 bits. |
| `crypto:research/jv_sieve_negrho_20261102/VALIDATION.json` (`VAL-20261103-c31c76`), `crypto:src/cryptanalysis/jv_cover.rs`, `crypto:research/leads_20261111/lane_C_prime_ext_cover.md`, `crypto:research/ecgfp5_representation_audit_20261102/README.md` | The comparable-family route (small-degree extensions, Joux–Vitse) exists in the lab with a validated below-rho accounting row on a weak E(F_{p^6}) class; it needs a subfield and does not transfer to F_p. |
| `crypto:research/joux_vitse_n1_20261015/{README,MODEL}.md`, `crypto:docs/ic/LEADERBOARD.md` (rows 2026-10-15, 2026-10-20), `crypto:problems/k5-joux-vitse-trial-cost-and-fpk-ecbench.md`, `crypto:research/ecgfp5_lead_evaluation_20261031/README.md` | Added 2026-12-05, after the first version of this note missed them: the (n − 1) route on E(F_{q^5}) is measured end to end (complete DLPs at q = 11–61, 1.2×10⁶–1.8×10⁸× rho, C_trial ≈ 7.5×10⁹ flat in q, crossover q ≈ 2^58) and the EcGFp5 evaluation gives it a CLOSE verdict. The follow-up item this note first proposed was a duplicate and has been retargeted (§6, item 2). |
| `crypto:docs/ACTIVE.md` (2026-11-29); `crypto:research/fp_ic_p25_20261129/sweep/R7-sealed-bounds.md`, `R8-literature.md`, `R9-problems-backlog.md` (PR #5560) | A sibling Claude Code session (branch `claude/optimistic-pascal-ah2680`) works the same owner goal through the Prime31 chained-S3/graph pipeline, F4 and generalized root finding. Its read-only sweep records that no sealed lab bound has an index-calculus exponent below 0.5 (lowest admissible: prime mitm, α = 0.841 [0.646, 0.953], linear algebra charged at zero) and that no surveyed paper states a p^(2/5) exponent for prime fields; 2/5 appears only as the m = 4 balance with a free oracle. This note covers the E40 m = 4 balance, the geometric reformulation and the yield/rank/oracle-cost measurements, and does not duplicate that lane. |

## 2. What O(p^(2/5)) requires

### 2.1 The balance point

Let the factor base be B = p^a x-coordinates (2B signed points), decompositions use m
points, and the relation phase decomposes known multiples R_t = [a_t]G. The expected
number of index-distinct signed m-decompositions of a uniform target is
λ_m = 2^m·C(B, m)/N_eff ≈ (2B)^m/(m!·N_eff). About B relations are needed, so the number
of trials is T ≈ B/λ_m ≈ m!·N_eff/(2^m B^(m−1)), and the relation phase costs T·c_oracle.
Sparse linear algebra on a B×B system with m nonzeros per row costs Õ(B²). With m = 4 and
N_eff ≍ p:

- trials T ≍ p^(1−3a), linear algebra ≍ p^(2a); the two balance at a = 1/5, where both are
  p^(2/5); this is the only reason p^(2/5) is the natural target for m = 4;
- the relation phase is p^(2/5)·c_oracle, so the exponent 2/5 survives only if
  c_oracle = p^(o(1)) **per trial, misses included**;
- to beat rho at all (total < p^(1/2)) with linear algebra below p^(1/2), one needs a < 1/4
  and c_oracle < p^(3a−1/2); at a = 1/5 that is c_oracle < p^(1/10); at a = 0.24 it is
  c_oracle < p^(0.22).

Because 3a − 1/2 < a for every a < 1/4, the oracle's cost bound is always below B = p^a:
**an m = 4 oracle that beats rho may not even read the factor base once per query.** Any
mechanism that scans the base (or a table of size ≥ B) per target is excluded before any
measurement. This single inequality is the filter applied to every mechanism in §4.

### 2.2 What the generic-group bounds say

In the generic group model with S words of target-independent advice and T group
operations per target, S·T² ≳ N (Corrigan-Gibbs–Kogan 2018; the lab's program §1). An
m = 4 index calculus at a = 1/5 stores S = B = p^(1/5) logs; its online descent is one
decomposition of the target, T ≈ c_oracle·p^(1/5) (the descent repeats until a trial
succeeds). The bound forces T ≳ p^(2/5), hence **any decomposition oracle that treats E as
a black-box group with coordinate hashing costs ≳ p^(1/5) per query**, and the whole
method costs ≳ p^(3/5). A p^(2/5) total is therefore necessarily non-generic: it must use
the algebraic structure of coordinates in F_p, which is exactly what prime fields are
short of (no subfield, no Frobenius, no nontrivial automorphism for generic j).

The same bound shows what *is* available generically: Bernstein–Lange preprocessing rho
with S = p^(1/5) distinguished points answers each target in about 2√(N/S) ≈ 2p^(2/5)
online steps after a p^(3/5) precomputation. So "p^(2/5) per target with p^(1/5)
advice" already exists; the content of the goal is p^(2/5) **including** the
precomputation, which is the non-generic part.

### 2.3 The known case where the oracle is algebraic

On E(F_{q^n}) with n fixed, Gaudry and Diem's summation-polynomial index calculus takes a
base of x ∈ F_q (size q = Q^(1/n), Q = q^n the group size) and decomposes into m = n points
by Weil descent of S_{n+1}: the membership condition x^q = x descends to n cheap equations,
so the oracle is a Gröbner basis of a fixed-size system, p^(o(1)) in Q. The exponent is
Q^(2−2/n)/… = Q^((2n−2)/n²)·…; for n = 4 it is Q^(3/8) < Q^(2/5) and for n = 5 it is
Q^(8/25). The comparable family on which "O(Q^(2/5))" holds is therefore E over a small-degree
extension. Basic Gaudry index calculus on E(F_{q^5}) costs Õ(q²) = Õ(Q^(2/5)) with a
p^(o(1)) (fixed-n Gröbner) oracle. Joux and Vitse's n − 1 variant (ePrint 2010/157)
makes that oracle practical by overdetermining the system. The lab already works this
family:

- **E(F_{p^6}).** The Joux–Vitse cover-and-decomposition reproduction
  (`src/cryptanalysis/jv_cover.rs`) has a validated *accounting* row on the weak class
  (full rational 2-torsion, genus-3 cover) at p = 1511: 0.00647 [0.00546, 0.00802] of
  matched negation rho in group-addition equivalents (`VAL-20261103-c31c76`,
  `research/jv_sieve_negrho_20261102/VALIDATION.json`).
- **E(F_{p^5}) itself, end to end.** The lab has already run exactly this route:
  Joux–Vitse (n − 1)-decompositions at n = 5 with the base x ∈ F_p
  (`src/cryptanalysis/joux_vitse.rs`, `research/joux_vitse_n1_20261015/`), with complete,
  verified DLPs at q = 11, 31, 41 and 61 paired with rho on the same targets. Measured
  there: one decomposition trial costs about 7.5×10⁹ F_p multiplications and is flat in
  q; about 25q trials buy one relation and q/2 relations are needed, so the relation
  search is ≈ 12q²·C_trial against rho's ≈ 0.89q^(5/2) group operations. The ratio falls
  only as q^(−1/2) from a constant near 4×10⁷, and the complete solves sit at
  1.2×10⁶–1.8×10⁸ times rho (leaderboard rows of 2026-10-15 and 2026-10-20). The
  extrapolated crossover is q ≈ 2^58, a group of about 2^291 (Vitse's thesis says 2^60).
  The named obstruction is the per-trial Gröbner constant
  (`problems/k5-joux-vitse-trial-cost-and-fpk-ecbench.md`). The q^(2/5)-type exponent is
  therefore real and measured in the lab, and useless at any size it can run.
- **EcGFp5.** The m = 5 representation audit is in `research/ecgfp5_representation_audit_20261102/`;
  the lead evaluation (`research/ecgfp5_lead_evaluation_20261031/`) gives the Joux–Vitse
  full-DLP route a CLOSE verdict within ±2.5 bits of rho at about 2^71 bytes of memory.
- **Binary fields.** The composite-binary goal covers them.

The selected E40 lives over a prime field. None of that machinery applies to it,
because there is no subfield to descend to. Over F_p the only subset of F_p
whose membership polynomial has a polylogarithmic straight-line program is a
multiplicative subgroup μ_n (x^n − 1), which the lab examined (§4.6 of the program) and
PKM examined (PKC 2016, §3.3): the sparse membership does not lower the solving degree.

Embedding E(F_p) into E(F_{p²}) does not create structure either: E(F_{p²}) ≅ E(F_p) ⊕
E'(F_p) (coprime orders, E' the quadratic twist), the points with x ∈ F_p are exactly the
union of the two summands, and the trace P ↦ P + π(P) kills the twist summand; a Weil
descent decomposition of R + T (R ∈ E(F_p), T a twist point) into points with x ∈ F_p
separates into a decomposition of R with the **whole** of E(F_p) as base. The extension
adds an algebraic oracle only for a base of size p.

## 3. Geometric reformulation on the selected curve

Let V = L(5·O) be the five-dimensional space of functions on E with at most a quintuple
pole at infinity: F = A(x) + y·B(x), deg A ≤ 2, deg B ≤ 1. The complete linear system |5O|
embeds E as an **elliptic normal quintic** E ⊂ P⁴ = P(V*), the point Q going to the
evaluation functional ev_Q. Hyperplane sections of this quintic are exactly the divisors
Q_1 + … + Q_5 with Q_1 + … + Q_5 = O in the group. Hence:

> R = s_1 P_1 + s_2 P_2 + s_3 P_3 + s_4 P_4 with P_i in the signed base **iff** the five
> points s_1 P_1, …, s_4 P_4, −R of the quintic lie on one hyperplane of P⁴, i.e. the five
> vectors ev_{s_i P_i}, ev_{−R} ∈ F_p⁵ are linearly dependent.

Projecting from ev_{−R} maps the quintic to an **elliptic quartic E'_R ⊂ P³**, the
complete intersection of two quadrics, and the base to 2B points on it; a decomposition
of R is a set of four base points that are **coplanar** on E'_R. Dually, each projected
base point gives a plane Π_Q in the space P³* of planes, and decompositions are the points
of P³* lying on four of the 2B planes Π_Q (multiplicity-four points of the arrangement).
This is the lab's seven-point evaluation determinant (`seven_eval_rank.rs`) in the
m = 4 + 1 case, read as geometry. Three consequences:

1. **It is 4SUM.** Coplanarity of four points of E'_R is the group relation
   Σ s_i P_i = R; the geometry relabels the problem but cannot remove the generic-group
   obstruction of §2.2. Any algebraic shortcut must use the *coordinates* of the base
   points on the quartic, i.e. structure of the base as a subset of F_p.
2. **Pencils reduce to enumeration.** For a line ℓ ⊂ P³ the planes through ℓ form a
   pencil; the induced degree-4 map g_ℓ: E'_R → P¹ sends the 2B base points to roots of
   P_ℓ(t) = ∏_Q (t − g_ℓ(Q)), of degree 2B, and a relation plane in the pencil is a root of
   multiplicity four. Computing P_ℓ and gcd(P_ℓ, P_ℓ', P_ℓ'', P_ℓ''') costs Õ(B), the same as
   evaluating g_ℓ on the base, and a fixed pencil contains a given relation plane only if
   ℓ lies in it, probability about p^(−2); the per-target expectation of about 10⁻⁵
   relation planes forces about p² pencils. The one-dimensional slice gives nothing; the
   full three-dimensional arrangement needs its C(2B, 3) triple points, which is the
   locator contract's Θ(B³) row. **Precise failure:** the pencil and arrangement views
   reproduce the enumeration costs exactly and add no algebraic lever.
3. **The quadric pencil's only coordinate structure is already used.** The pencil of
   quadrics through E'_R has four singular members (cones), whose rulings pair the points
   of E'_R by involutions P ↦ c_i − P with c_i − c_j ∈ E[2]. Since x³ − 3x + 40 is
   irreducible over F_p, exactly one cone is F_p-rational, and its involution is the
   negation P ↦ −P that the x-coordinate base already quotients by. A base stable under
   a *nontrivial* involution P ↦ c − P would yield abundant but rank-deficient rows
   (P + ιP = c), the CM-control phenomenon of the fixture; a generic base has none.

The reformulation is kept because it is the correct language for any future algebraic
attempt: an oracle is a procedure that finds multiplicity-four points of a plane
arrangement whose 2B planes are indexed by a set with a cheap membership predicate, in
time o(B). Section 6 records this as the open problem.

## 4. Mechanisms considered, with miss-inclusive ledgers

All costs are per trial unless marked; B = p^a with a = 1/5 for exponents; "GA" is one
affine group addition. Verdicts: **analyzed failure** (exceeds the §2.1 filter by
analysis, no measurement needed), **exponent-neutral** (changes constants only),
**external** (claimed elsewhere, unverified here), **measured** (this study).

| # | Mechanism | Per-trial cost (misses included) | Total exponent at a = 1/5 | Verdict |
| --- | --- | --- | --- | --- |
| M1 | Generic 2+2 meet-in-the-middle: table of B(B−1) signed pair sums, per target 2B(B−1) subtractions and probes | 2B(B−1) GA ≍ p^(2/5) | relation phase p^(4/5); table p^(2/5) | measured (§5); the finite constants on E40 are in Table 2 |
| M2 | Generic 1+3: table of 8·C(B,3) signed triple sums, per target 2B probes | 2B GA ≍ p^(1/5); table p^(3/5) memory and time | p^(3/5) | analyzed failure (also the lab's p^(5/9) five-sum law is this family at m = 5) |
| M3 | 2+1 with a doubled leaf (2P_i + P_j + P_k = R): table 4B², per target 2B probes | 2B GA; yield smaller by 1/B | p^(3/5) with worse constants | analyzed failure |
| M4 | Root base x ∈ μ_n with the sparse membership x^n − 1; algebraic 2+2 via the pair-sum eliminant Φ₂(z) of degree 2B² and gcd(Φ₂(z), Res(S₃(z, ·, x_R), Φ₂)) | Õ(B²) (degree of the eliminant), same as scanning; the quotient-ring test x^n ≡ 1 mod N_F(x) verifies a *given* quartic in O(log n) but the search over the three-parameter family of F remains | p^(4/5) | analyzed failure; agrees with program §4.6 and PKM §3.3 |
| M5 | Interval base x ∈ [1, B] with Coppersmith on S₅ (degree 8 in each of 4 unknowns) | polynomial, but the small-root reach is far below the needed product p^(4/5) of root bounds; the lab's lattice probes A–C confirm | no complete decompositions at a = 1/5 | analyzed failure (program §0) |
| M6 | Cofactor projection by h (E[7] here): accept Σ s_i P_i − R ∈ E[h] | multiplies the yield by h | exponent-neutral relative to the subgroup order r (rho also runs in the order-r subgroup); a family with large smooth h just shrinks r | exponent-neutral; used in the finite ledger |
| M7 | One or two large primes (partial rows with an unrestricted point L) | uniform-model collisions need about √r partial rows for one match | p^(7/12) at a = 1/6 in the lab's ledger; worse at a = 1/5 | analyzed failure (fixture note) |
| M8 | Weil descent after extension to F_{p²} | polynomial-time oracle, but only for the base "all of E(F_p)" (§2.3) | linear algebra p² | analyzed failure |
| M9 | Transport through F_p-isogenies (the 3.6×10⁸-vertex class census) | a relation on E_i among φ_i(S) pulls back to a relation on E in S with a relabeled target | unchanged | analyzed failure (relabels targets) |
| M10 | Group-structured bases (P_i = [i]G₀ or [2^i]G₀): trivial oracle | O(√B) or polylog per query, but 4S covers ≤ 4B points so the yield is p^(−4/5) | p^(4/5) trials | analyzed failure; the cover/oracle trade-off is §2.2 in disguise |
| M11 | Batched 3SUM over all trials by FFT/convolution, or by characters of E(F_p) | needs the isomorphism E(F_p) ≅ Z/N, i.e. the logarithm | circular | analyzed failure |
| M12 | Pencil/arrangement multiplicity search (§3) | Õ(B) per pencil, p² pencils per target; or Θ(B³) triple points | ≥ p^(3/5) | analyzed failure |
| M13 | Kaarelson v2 Boolean-network counting oracle for interval bases | claimed p^(o(1)) conditional on an unrefereed engine; constants place the crossover far beyond 61 bits (lab assessment) | p^(2/5+o(1)) if the claim stands | external, unverified; not testable here |
| M14 | Doubling/halving fibres, [2^k]-torsion cosets, rational isogeny kernels as bases | need rational kernels; E40 has only E[7] rational, i.e. M6 | — | analyzed failure |
| M15 | Lift to characteristic zero and use heights (xedni calculus) | a lifted relation needs a curve over Q of large rank through the lifted points; the published analysis (Jacobson, Koblitz, Silverman, Stein, Teske 2000) finds success probability decaying with the height bound | no subexponential or p^(2/5) route known | analyzed failure (literature) |
| M16 | p-adic transfer (anomalous curves) | applies only when #E = p | — | not applicable: #E40 = 7r ≠ p (trace −449262161) |
| M17 | Pairing transfer to F_{p^k}^* (MOV, Frey–Rück) | needs small embedding degree k | — | not examined here; an ordinary curve with a random-looking 59-bit r has k far too large unless constructed otherwise, and the canonical curve record should carry k |

No mechanism in the table reaches the §2.1 filter. The two that are neither analyzed
failures nor inapplicable (M6, M13) do not supply an oracle. The measured mechanism M1 is the honest
baseline that any proposal must be compared with, and §5 gives its constants.

## 5. Measurements

Design: [PROTOCOL.md](PROTOCOL.md), with three amendments, each hashed in
`REGISTRATION.sha256` before the runs it governs.
[AMENDMENT1](AMENDMENT1.md) was written after smoke runs and before any cell.
[AMENDMENT2](AMENDMENT2.md) adds an observable after the default solves were read; it is
exploratory. [AMENDMENT3](AMENDMENT3.md) adds a confirmatory test and the E40 planted
controls. Every number below is read from a JSON record in `out/`, produced by the native
binary `p25` (`native/`, no dependencies, 11 unit tests, deterministic). The commands
are in `out/COMMANDS.md`. Toy records carry no wall time.

### 5.1 Instrument checks and controls

- **Group orders.** The binary computes orders by baby-step giant-step over the Hasse
  interval and verifies them on fresh points. It reports `#E_17 = 131017 = 37·3541`
  (the lab's certified toy value), `#E_19 = 525472 = 2^5·16421`,
  `#E_31 = 2147503912 = 2^3·13249·20261` and the certified
  `#E_61 = 7·329406144237565159`. An independent Python check (not part of the
  measurement) confirmed all four lie in the Hasse interval and annihilate five random
  points.
- **Oracle exactness.** A unit test compares the oracle with brute-force enumeration of
  all signed four-sets on a 14-point base, projected and unprojected, for 60 targets each.
  The two sets are equal. Every reported decomposition in every run was re-summed
  directly, with zero failures.
- **Planted targets.** All 112 planted four-sets across 7 toy cells were returned. On
  E40, all 16 planted four-sets were returned at B = 2447 and all 16 at B = 6502. Each E40
  planted target had exactly one decomposition, the planted one (AMENDMENT3).
- **Additive-progression control.** The control base `P_i = [i]G₀` returned 0
  decompositions in every K = 31 cell, as P4 predicts for 4B ≪ N. In the small cells it
  departs from the model by 23–135σ, with variance-to-mean ratios of 27 to 4.7×10⁵. The
  instrument therefore detects structure when structure is present.
- **Cost accounting.** Every run charged exactly 2B(B−1) group additions per target
  (P6). For example, 5,512 at B = 53 and 465,612 at B = 483.

### 5.2 Yield follows the uniform model (P1)

Unprojected runs use λ = 16·C(B,4)/N with N the full group order. Projected runs use
N_eff = r. All 42 root, random and A/A yield runs land within 3σ of λ. The largest
deviation is −2.56σ (a projected random arm at K = 17); the largest root-arm deviation is
+2.27σ. Wherever λT ≥ 100 the variance-to-mean ratio lies in 0.8–1.2, as P1 requires,
except in the four projected K = 17 arms with λ ≈ 1323. There it ranges from 0.49 to
2.41 (root 1.24). That cell is saturated: B = 53 columns support 1323 decompositions per
target, so the decompositions of one target share columns and are not independent
events. P1's dispersion clause therefore fails in that one saturated cell and holds
everywhere else. In projected runs the fraction of hits that are exact full-group relations is
0.0265–0.0272, equal to 1/h = 1/37 = 0.0270. The additive-progression base gives 0.049.

![Observed decompositions per target against the uniform model: all toy arms and the two E40 runs (root bases, the two leftmost blue points). Open circles are zero counts, drawn with their 95 % upper bound.](reports/yield_vs_model.svg)

| K | n | B | λ (model) | root mean (z) | random means, 5 bases | A/A 104 vs 105 |
|---:|---:|---:|---:|---:|---|---:|
| 17 | 102 | 54 | 38.62 | 37.99 (−2.03) | 38.20–39.27 | −1.68σ |
| 19 | 171 | 79 | 45.75 | 45.98 (+0.69) | 45.33–46.20 | −0.27σ |
| 19 | 342 | 178 | 1231 | 1232 (+0.25) | 1229–1233 | +1.68σ |
| 31 | 231 | 98 | 0.02691 | 0.02955 (+2.27) | 0.0244–0.0272 | −0.53σ |
| 31 | 462 | 229 | 0.8315 | 0.8405 (+0.62) | 0.807–0.820 | −0.22σ |
| 31 | 1023 | 483 | 16.69 | 16.77 (+0.44) | 16.28–16.91 | +1.25σ |

All rows are unprojected (K = 17 projected: root 1327 against λ = 1323, z = +2.02). The
complete per-arm table is generated by `reports/summarize.py` and saved as
`reports/tables.md`.

### 5.3 Root versus random bases

The root base sat at or above the random mean in 6 of 7 cell comparisons, with the
largest gap +2.64σ at K = 31 n = 231. That is below the frozen 3σ threshold, so the
confirmatory test of AMENDMENT3 ran on fresh target and base streams with 16 random
bases.

| n | B | T | root mean | mean of 16 random means | SD of random means | z | root / random |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 231 | 98 | 100,000 | 0.02658 | 0.02701 | 0.000467 | −0.80 | 0.984 |
| 462 | 229 | 20,000 | 0.8344 | 0.8336 | 0.00653 | +0.11 | 1.001 |

**Not confirmed** under the frozen rule (z < 2 at n = 231). On fresh targets the root base
yields 0.984 times the random-base mean at n = 231 and 1.001 times at n = 462. The
earlier +2.64σ gap was noise. The study therefore states without qualification that
multiplicative-root x-bases have uniform-model four-point yield at these sizes. That is
consistent with the lab's pair-energy result for the same family and the same bases
(`research/m61_root_relation_20261126/pair_energy.md`).

### 5.4 Relation rank and complete toy solves (P2, P3, AMENDMENT2)

**All decompositions of successive targets** (the frozen `solve`, projected to the
order-r subgroup):

| K | n | B | r | rank of first B+16 | untouched columns | relations used (targets) | rank | logs verified | descent |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 17 | 102 | 53 | 3,541 | 50 | 2 | 1,250 (1) | 53 | 53/53 | k′ = k |
| 19 | 171 | 79 | 16,421 | 75 | 4 | 1,467 (1) | 79 | 79/79 | k′ = k |
| 19 | 342 | 178 | 16,421 | 159 | 14 | 39,615 (1) | 178 | 178/178 | k′ = k |
| 31 | 231 | 98 | 20,261 | 94 | 4 | 2,861 (1) | 98 | 98/98 | k′ = k |
| 31 | 462 | 229 | 20,261 | 207 | 16 | 87,936 (1) | 229 | 229/229 | k′ = k |
| 31 | 1023 | 482 | 20,261 | 412 | 56 | 1,754,706 (1) | 482 | 482/482 | k′ = k |

P3 holds in every cell. Every base logarithm was verified by scalar multiplication, and
the planted logarithm was recovered after one descent trial. P2 as literally frozen
("rank B from B + 16 relations") fails in every cell. In each case the rank equals B
minus the untouched columns, so the shortfall is untouched columns, as AMENDMENT1
anticipated. These solves sit in the saturated regime, where one target yields hundreds
to 1.75 million decompositions. They show that the relations of a single target already
have full rank. They do not represent the λ < 1 regime of a p^(2/5) index calculus.

**One relation per target** (AMENDMENT2, exploratory):

| K | n | mode | B | rank of first B+16 | untouched | rank deficit on touched columns | relations to reach rank B | (B/4)(ln B + γ) |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 17 | 102 | full group | 54 | 54 | 0 | 0 | 64 | 62 |
| 17 | 102 | projected | 53 | 53 | 0 | 0 | 53 | 60 |
| 19 | 171 | full group | 79 | 76 | 3 | 0 | 116 | 98 |
| 19 | 171 | projected | 79 | 78 | 1 | 0 | 105 | 98 |
| 19 | 342 | full group | 178 | 177 | 1 | 0 | 207 | 256 |
| 19 | 342 | projected | 178 | 176 | 1 | **1** | 230 | 256 |
| 31 | 231 | full group | 98 | 95 | 2 | **1** | 185 | 126 |
| 31 | 231 | projected | 98 | 98 | 0 | 0 | 98 | 126 |
| 31 | 462 | full group | 229 | 229 | 0 | 0 | 243 | 344 |
| 31 | 462 | projected | 229 | 225 | 4 | 0 | 306 | 344 |
| 31 | 1023 | full group | 483 | 473 | 10 | 0 | 953 | 816 |

The projected K = 31 n = 1023 cell did not complete. It was stopped after 22 minutes of
wall time: in the 20261-element subgroup each target has about 1.78 million
decompositions, all enumerated before one is drawn. It is not reported. Its default-mode
solve above covers the cell.

Expectation E1 (no rank deficit on the touched columns) **fails in 2 of 11 cells**, by
one rank each. An opt-in structural check (`--structural`, `out/struct/`) recomputed each
deficit three ways: structural rank (maximum matching), rank modulo r, and rank modulo
2^61 − 1.

| cell | untouched | rank mod r | structural rank | rank mod 2^61−1 | relations to rank B | all three ranks at full rank |
|---|---:|---:|---:|---:|---:|---:|
| K = 19, n = 342, projected | 1 | 176 | 176 | 176 | 230 | 178 |
| K = 31, n = 231, full group | 2 | 95 | 96 | 95 | 185 | 98 |
| controls (K = 17 n = 102 proj., K = 19 n = 171 proj., K = 31 n = 462 full) | 0, 1, 0 | 53, 78, 229 | equal | equal | 53, 105, 243 | equal to B |

The K = 19 deficit is **combinatorial**: the support pattern itself has no matching that
covers the touched columns. The K = 31 deficit is a **sign cancellation**: the pattern
admits a full matching, but the ±1 rows are dependent modulo both a 15-bit and a 61-bit
prime, so the dependency very likely holds over Q (two primes, not an exact rational
rank). Both are small-support effects of sparse rows near the coupon threshold, and both
vanish as relations are added. E2 holds in every cell: rank B was reached after 0.73–1.47
times the coupon-collector estimate, and after at most 1.89·B relations. Projected solves verified
every log and recovered the planted logarithm in every cell. For the cost model of
§2.1, this confirms that about B·(1 + o(1)) relations of weight four suffice. The
B-relation assumption carries no hidden factor at these sizes.

### 5.5 The selected curve E40 (P5, P6)

Root x-bases on E40 with cofactor-7 projection, generic 2+2 oracle, targets
R = [a_t]G for seeded a_t. Each run had 60 minutes on 4 threads on this 4-vCPU
container; binary sha256 `608c30ac…6df6` (`out/e40-binary.sha256`). The first attempt
at B = 6502 shared one wrapper with the B = 2447 run. The session's 2-hour
background-task limit killed it seconds before it would have written its record, so
nothing from it was observed. The identical command was rerun alone (`out/COMMANDS.md`).

| n | B | targets T | λ (per target) | λT | relations found | exact 95 % interval for the mean | exact in the full group | GA per target | s per target per thread |
|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|
| 4950 | 2447 | 37,333 | 7.24×10⁻⁵ | 2.70 | 4 | [1.09, 10.24] | 2 of 4 | 11,970,724 | 0.386 |
| 12810 | 6502 | 3,895 | 3.61×10⁻³ | 14.08 | 8 | [3.45, 15.76] | 1 of 8 | 84,539,004 | 3.70 |

**P5 holds in both runs.** At B = 2447 the expected count 2.70 lies inside the exact
Poisson interval for the 4 observed relations; P(X ≥ 4 | λT) = 0.29. At B = 6502 the
expected 14.08 lies inside the interval for 8 observed relations; the count is on the
low side, with P(X ≤ 8 | λT) = 0.06. Pooled, 12 relations were observed against 16.8
expected. All 12 are index-distinct signed four-sets. All 12 replay from first principles in an
independent check (`reports/replay_e40_relations.py`; `out/e40-n4950-replay.txt`,
`out/e40-n12810-replay.txt`). That check rebuilds the root base from the least
primitive root 37 and verifies Σ sᵢ[7]Pᵢ = [a_t]G with its own arithmetic. Three of the
12 also hold exactly in the full group of order 7r, close to the 1/7 expected; the
rest hold up to rational 7-torsion. **P6 holds:** the
oracle charged exactly 2B(B − 1) group additions per target.

**What these numbers say about the generic oracle on E40.** A complete relation phase
needs about B relations.

| B | targets per relation | group additions per relation | relation phase, measured | phase / matched rho | model phase / rho | days on this 4-thread host |
|---:|---:|---:|---:|---:|---:|---:|
| 2447 | 9,333 | 1.12×10¹¹ | 2.7×10¹⁴ | 5.4×10⁵ | 8.0×10⁵ | 25 |
| 6502 | 487 | 4.12×10¹⁰ | 2.7×10¹⁴ | 5.3×10⁵ | 3.0×10⁵ | 34 |

Matched rho is √(πr/4) = 5.09×10⁸ group steps. The measured rates agree with the model
within their Poisson error, so the gap is entirely oracle cost, as §2.1 says. The model
column falls as B grows because the generic 2+2 phase costs about 3r/B. Linear algebra
costs about B², so the total is smallest near B ≈ r^(1/3), at about r^(2/3). That is
above rho for every B, as the generic bound of §2.2 requires. These are distances remaining in the lab's
counted unit, not a benchmark row.

### 5.6 Gate: what the generic oracles cost on E40

![Per-trial cost of the generic 2+2 and 1+3 oracles against the per-trial budget that matched rho leaves, as a function of the factor-base size on E40.](reports/gate_budget.svg)

For B between 2447 and 20000 on E40, with cofactor-7 projection, the matched rho count
`√(πr/4) = 5.09×10⁸` leaves between 14.9 and 1937 group additions per trial after the B²
linear-algebra charge. The `p25 gate` table has columns for λ, trials, budget, and the
ratio of each oracle's cost to the budget. The generic 2+2 oracle exceeds the budget by
a factor of 2.3×10⁵ to 8.1×10⁵. The 1+3 oracle's probes alone exceed it by 15–329×, and
its triple table of 8·C(B,3) sums (1.95×10¹⁰ entries at B = 2447) makes its total
280–21,000× rho. These are distances remaining, not verdicts. Nothing measured here is a
candidate for a matched-rho comparison.

## 6. What a p^(2/5) oracle must do (the open problem, stated precisely)

Given the 2B planes Π_Q of §3 for a base whose x-coordinates have a polylogarithmic
membership predicate (μ_n is the only known kind), and a target-dependent projection,
find a multiplicity-four point of the arrangement, or certify that none exists, in
o(B) operations — i.e. without reading the base. Equivalently: solve 4SUM for 2B points
of an elliptic normal quintic over F_p in o(B) time using only the coordinate structure of
the point set. §2.2 shows no generic method can; §2.3 shows a subfield would suffice;
§3–§4 show that pencils, multiplicative structure, cofactors, large primes, isogenies and
field extensions do not. A proposal that passes the filter is testable at once with the
instrument of §5: replace the 2+2 oracle by the candidate, keep the targets, and compare
counted operations per trial against Table 2's budget.

### Next discriminating experiments

1. **Any candidate oracle against the generic one.** The instrument's oracle is one
   function (`Table::query` in `native/src/oracle.rs`). A candidate can replace it and run
   on the same frozen targets, with the planted controls as its correctness gate. It is
   then compared per trial against the budget in `out/gate.json`. A candidate that cannot
   state its per-trial cost, misses included, is not ready for this test.
2. **The comparable family: lower the trial constant, not re-measure the trend.** The
   first version of this note proposed measuring Joux–Vitse (n − 1) on E(F_{q^5}); that
   measurement already exists (`research/joux_vitse_n1_20261015/`, §2.3), with the trial
   ladder in its `data/ladder/`. What remains open there is the per-trial Gröbner
   constant C_trial ≈ 7.5×10⁹ F_p multiplications, which fixes the crossover near
   q ≈ 2^58 (`problems/k5-joux-vitse-trial-cost-and-fpk-ecbench.md`). A discriminating
   experiment on that family is a C_trial reduction with the trace-replay and 2-torsion
   Edwards variants as the baseline, not a new ladder.
3. **Kaarelson's exact-count network on a root base.** The P-61 Dickson audit's gate
   applies unchanged at m = 4. It needs a network that counts generic decompositions over
   x ∈ μ_n with every prefix exact, including empty answers, using O(L) shared bits.

## 7. Reproduce

```sh
cd research/m61_p25_ic_20261129/native
RUSTFLAGS="-D warnings" cargo build --release --offline
cargo test --release --offline            # 12 tests
cd ../out
./run_cells.sh            # toy cells (PROTOCOL + AMENDMENT1), deterministic
./run_one_per_target.sh   # AMENDMENT2 (the projected K=31 n=1023 cell was stopped; see COMMANDS.md)
./run_confirm.sh          # AMENDMENT3: confirmatory test and E40 planted controls
./run_e40.sh              # two 60-minute E40 runs, 4 threads (wall-time bounded, so T varies by host)
cd .. && sha256sum -c SHA256SUMS
bash reports/render.sh    # SVG figures, reports/tables.md, REPORT.pdf (pandoc + Playwright Chromium)
```

Every file in `out/` except the E40 yield records is byte-reproducible; the toy records
null their wall-time fields. `out/COMMANDS.md` lists each command in the order it ran.
