# p+1 as a source of smoothness for prime-field ECDLP index calculus

**Date**: 2026-12-06 (started), 2026-12-13 (census and note). **Owner request**:
"Investigate p+1 as a source of smoothness for ECDLP over prime fields as part of
index calculus." **Scope**: public and synthetic toy parameters only. **Status**:
research note with one exact native controlled census; every number is
`[pcc:unverified]` until a validator replays `records/`. No speed, leaderboard
or breakthrough claim is made.

## 0. Answer in one paragraph

Over F_p the integer p+1 is the order of exactly one natural algebraic object,
the norm-one torus T_2(F_p) = μ_{p+1} ⊂ F_{p²}^×, and every "p+1 route" the lab
has tried or could try is a view of that object: its trace image (the "p+1 half"
of F_p), its Dickson coset and subgroup fibres (the PKM torus tower), the
supersingular auxiliary curve with #E'(F_p) = p+1 (whose group is a twisted form
of it), the nodal cubic y² = x³ + νx² (whose nonsingular points *are* it), and the
quadratic twist (whose order p+1+t is p+1 only when t = 0). For an ordinary
prime-order curve E/F_p there is no nonzero homomorphism between E(F_p) and any
of these groups (Lemma 1: gcd(N, p+1) = 1), so p+1 cannot be a source of
smoothness in the *transfer* sense that makes MOV work on supersingular curves.
In the *density* sense it cannot help either: the number of targets reachable
as m-fold sums of any base of n points is at most C(n, m), the random base
already attains that bound up to a 1−o(1) factor, and the exact census here
finds every Dickson, union and interval base random-like (|z| ≤ 3 against 20
matched random bases in 352 of 353 cells, the one exception a control arm at a
single seed), while the same Dickson sets on the nodal cubic collapse exactly as
the torus structure predicts. What remains is the *cheap-test* sense: a
Dickson/torus base has an algebraic membership test and a tower presentation
that can change the solving degree of the decomposition system. That is the PKM
torus tower, and the lab's record on it is already saturated at the measured
sizes (same F4 degree as the split Dickson tower, M31 wall at m ≥ 5). The honest
summary is: p+1 is a representation, not a smoothness; the only lever it gives is
the solving-degree lever, which is open and measured elsewhere.

## 1. Where p+1 lives: five objects, one group

| object | group | order | how p+1 enters | relation to E(F_p), N prime, ordinary |
|---|---|---|---|---|
| norm-one torus T_2(F_p) = {z ∈ F_{p²} : z^{p+1} = 1} | cyclic | p+1 | definition | Hom = 0 (Lemma 1) |
| trace image Tr(T_2) ⊂ F_p, "p+1 half" | not a group | (p+1)/2 + 1 traces | x = z + 1/z, x² − 4 a non-square | a set of abscissae; the group law of E does not preserve it (§4, fig. `half_fraction`) |
| Dickson fibres {Tr(w h) : h ∈ μ_d}, d \| p+1 | coset of a subgroup, seen through Tr | d (as a coset), d/2 + 1 traces | D_d(x) = Tr(w^d) constant on the fibre | the PKM/torus-tower factor base |
| supersingular E'/F_p, #E' = p+1 | E'(F_p) | p+1 | trace 0 | E'(F_p) ≅ a twisted form of the torus: embedding degree 2, MOV into T_2 (the classical p+1 route; pinned workspace goal "supersingular MOV into T2") |
| nodal cubic y² = x³ + νx², ν non-square | E_ns(F_p) ≅ μ_{p+1} | p+1 | φ(x, y) = (y + s x)/(y − s x), s² = ν | the degenerate curve whose group IS the torus; used here as the positive control |
| quadratic twist E^t | E^t(F_p) | p + 1 + t | 2(p+1) = N + N' | gcd(N, N') = 1; no homomorphism either way |

Two other "p+1"s in the literature are different integers: Cheon's d \| n+1 is a
divisor of the **group order plus one** (the DLP with auxiliary inputs; never
more than a few bits on standard curves, see the lab's SRS/Cheon census), and
Williams' p+1 factoring concerns the smoothness of q+1 for a prime factor q of
an integer to be factored (the Lucas-sequence analogue of Pollard p−1). Neither
touches the decomposition problem of index calculus on E(F_p).

## 2. Three readings of "smoothness" and the lemmas

The lab's `research/smoothness_fp_20261205/NOTE.md` defines factor-base
smoothness as a set D ⊆ E(F_p) *plus a cheap section* s(Q) = (P_1, …, P_m)
into a free relation module, and sorts proposals into branches (A) coefficient
exposure, (B) group transfer, (C) exposure by a selector. The three readings of
the owner's question map onto it:

- **R3, transfer (branch B).** Move the ECDLP, or part of it, into a group of
  order p+1 where smoothness exists (T_2 with Gaussian-integer norms, or a
  subgroup chain of μ_{p+1}).
- **R1, density (branch C, the set D).** A base cut out by the p+1 structure
  whose m-fold sums cover more targets, or cover them more evenly, than a random
  base of the same size.
- **R2, cheap section (branch C, the map s).** A base whose membership test
  (D_d(x) = c, "x in the p+1 half", tower coordinates) makes the decomposition
  system cheaper to solve than Semaev on a generic base.

**Lemma 1 (no transfer).** Let p > 16 be prime, E/F_p an elliptic curve with
#E(F_p) = N prime and N ∉ {p, p+1}. Then gcd(N, p+1) = 1, gcd(N, p−1) = 1 and
gcd(N, p+1+t) = 1 where t = p+1−N; hence Hom(E(F_p), G) = 0 and Hom(G, E(F_p)) = 0
for every finite abelian group G of order p+1, p−1 or p+1+t (in particular T_2,
E'(F_p) for supersingular E', E_ns of the nodal cubic, and E^t(F_p)).
*Proof.* N is prime, so N \| p+1 forces N = p+1 (excluded) or N ≤ (p+1)/2, which
contradicts Hasse's N ≥ p+1−2√p for p > 16. Likewise N \| p−1 forces N ≤ (p−1)/2
or N = p−1, both outside the Hasse interval for p > 16 (N = p−1 would need
t = 2, allowed by Hasse; but then N = p−1 is even, not prime, for p > 3).
N \| p+1+t = 2(p+1) − N forces N \| 2(p+1), and N odd gives N \| p+1 again.
A homomorphism between cyclic groups of coprime orders is zero. ∎
*Consequence.* The pairing route needs an embedding degree k with N \| p^k − 1;
k = 2 is N \| p+1, excluded. MOV applies to the supersingular E', not to E; the
workspace pinned goal "supersingular MOV into T2 … confirm ordinary curves lack
it" is exactly this lemma. *Lean obligation (not discharged here; Lean and
`search_theorems` were unavailable in this session):*
`theorem no_hom_of_coprime_card (G H) [AddCommGroup G] [AddCommGroup H] [Fintype G] [Fintype H] (h : Nat.Coprime (Fintype.card G) (Fintype.card H)) (f : G →+ H) : f = 0`
together with `Nat.Coprime N (p+1)` from `N.Prime`, `N ≠ p+1`, and the Hasse bound.

**Lemma 2 (density cannot exceed the random base).** Let V ⊆ E(F_p), |V| = n,
and let r_V(Q) be the number of unordered m-subsets of V summing to Q. Then
Σ_Q r_V(Q) = C(n, m) for every V, so #{Q : r_V(Q) ≥ 1} ≤ C(n, m) and the
probability that a uniform target decomposes over V is at most C(n, m)/N
whatever structure V has. For a uniformly random V with C(n, m) = o(N) the
expected number of reachable targets is N(1 − (1 − 1/N)^{C(n,m)})(1 + o(1)) =
C(n, m)(1 − O(C(n, m)/N)), so a structured base can at best match the random
base's coverage and does so only when its sums do not collide more often. This
is the identity behind the lab's `KN-FIND-007` (mean yield C(B+m−1, m)/N for
every base) and `EV-FBG-001` (288 exact cells, three geometries, exact mean
equal to the formula). The census of §4 measures the collision side: distinct
sums, multiplicity histogram, maximum multiplicity.

**Lemma 3 (the smooth-order union has no compression).** With V_{≤B} =
⋃_{d \| p+1, d ≤ B} Tr(μ_d): |V_{≤B}| = 2 + Σ_{d \| p+1, 2 < d ≤ B} φ(d)/2 ≤
2 + B·τ(p+1)/2, where τ is the divisor count. Since τ(p+1) = p^{o(1)}, a union
base of n points needs B ≥ n/p^{o(1)}: its traces are no more concentrated than
an interval of the same length, and the instrument checks the size formula
exactly (`union_formula_ok` in every record; 245 and 525 points at B = 128, 256
for p = 69119, against a crude bound of 2050).

## 3. What the lab had already established, per reading

| reading | record (path) | standing recorded there | what it says for p+1 |
|---|---|---|---|
| R1 | `research/lever2_closure_20261031/REPORT.md` (`KN-FIND-007`, `EV-FBG-001`) | closure | mean yield base-independent; concentrated bases lose coverage |
| R1 | `research/norm_one_torus_base_compare_20261126/REPORT.md` | producer claim | matched torus and ordinary bases: identical retained-table sizes and full-scan work |
| R1 | `research/pkm_dickson_torus_20261015/README.md` (AR TT4 κ 1.0172) | producer claim | Dickson bases "indistinguishable from random" in relation yield |
| R1 | **this study** `records/SUMMARY.md` | exact census, two seeds | 352/353 cells within \|z\| ≤ 3; nodal control collapses exactly |
| R2 | `research/pkm_torus_tower_20261114/README.md` (H_same) | measured | torus tower = split Dickson tower in F4 solving degree |
| R2 | `research/pkm_odd_tower_f4_20261114/PROTOCOL.md`, `research/pkm_radix_grading_20261104/REPORT.md` | measured | odd/mixed radix towers on the p−1 side; radix grading constant-factor only |
| R2 | `research/pplus_primefield_ic_20261123/README.md`, `research/pplus_torus_binomial_support_20261127/REPORT.md`, `research/pplus_dickson_m7_elimination_20261127/`, `research/pplus_s5_*_2026120[2-4]/` | measured / designed | Laurent substitution x = z + 1/z gives full-box support and a quadratic norm intermediate; special-resultant, block-Krylov and displacement variants did not lower the fully charged cost |
| R2 | `research/pkm_pplus1_fibre_gate_20261125.md`, `research/pkm_nonenum_decomp_20261125/WIDE_M3_GATE.md` | measured | fibre gate at m = 3: no non-enumerative decomposition found cheaper than the enumerative one |
| R2 | `research/m61_dickson_m5_sat_20261208/RESULTS.md`, `research/m61_dickson_m5_cnf_b16_20261208/RESULTS.md` | measured (after 2026-12-06) | SAT/CNF encodings of the Dickson m = 5 cell at M61: no completion below the F4 wall |
| R2 | `research/dickson_torus_pplus_smoothness_20261210/README.md` (PR #7630) | scoped assessment, unrun protocol | same conclusion in prose: "a representation, not a decomposition algorithm"; proposes the equal-cardinality comparison that §4 here runs for the density half |
| R2 | `problems/prime31-exact-pair-spectrum-query.md` | open | the exact pair spectrum query that would make the m = 2 Dickson test cheap |
| R3 | `research/pplus1_aux_twist_relations_20261125/REPORT.md` | measured | auxiliary supersingular curve and twist give no relations on E (gcd obstruction, Lemma 1) |
| R3 | `research/pkm_isogeny_tower_p192_20261015/README.md` | measured | isogeny/prime-isogeny towers (2^t \| p+1) are a factor-base presentation, not a transfer |
| R3 | `research/notes/ecdlp-general/RESEARCH_SRS_CHEON_CENSUS.md`, `RESEARCH_TORSION_AUXILIARY_INPUTS.md` | survey | Cheon d \| n+1: a few bits at most on standard curves |
| R3 | `research/cm_smoothness_20261204/README.md`, `research/smoothness_fp_20261205/NOTE.md` | closure / criterion | CM and transfer proposals must name a section; none does |
| all | `docs/ic/factor-base-encyclopedia/README.md` §0.1, 0.2, A4, A5; `docs/ic/ECDLP_RESEARCH_TECHNIQUES.md` (PKM towers) | reference | prime-kummer (2^t \| p−1) and prime-isogeny/torus (2^t \| p+1) bases are the two PKM shapes |

Nothing in the record, before or after 2026-12-06, claims a p+1 effect on
density or a p+1 transfer on an ordinary curve; the one live lever is R2's
solving degree, where the Dickson tower is measured equal to the split tower.

## 4. The census (R1, exact, controlled)

**Design** (`PROTOCOL.md`, frozen 2026-12-13 before data; errata in
`PROTOCOL_ERRATA.md`). For each of four primes and two master seeds the
instrument `native/pplus1-census` (Rust, no dependencies, 5 unit tests) picks an
ordinary prime-order curve from a seeded stream, builds its full log table, and
censuses exactly, for m = 2, 3, 4, the unordered m-subsets of each base: distinct
nonzero sums, multiplicity histogram, maximum multiplicity, and the fraction of
distinct sums whose abscissa lies in the p+1 half. Bases: Dickson coset fibres
(two cosets per d), Dickson subgroup fibres, smooth-order unions, and for every
size an interval (negative control), an arithmetic progression (planted
concentration, detector control) and 20 matched random bases (null; mean, sd,
z). Positive control for the torus structure: the same Dickson sets mapped to
the nodal cubic (isomorphism checked on all p+1 points, 0 failures in every
record).

**Fixtures.** Smooth p+1: p = 69119 (p+1 = 2^9·3^3·5) and p = 1866239
(2^9·3^6·5), chosen as the first prime ≥ 2^k with a fixed divisor; rough
p+1: p = 65557 and 1048681 ((p+1)/2 prime). Curves per seed (a, b, N, t):
69119: (35726, 36328, 69193, −73), (5794, 50871, 69203, −83); 1866239:
(600475, 1379830, 1865221, 1019), (1035376, 1607770, 1865431, 809); 65557:
(60232, 6593, 65497, 61), (52285, 44907, 65647, −89); 1048681: (932980, 923849,
1047229, 1453), (240039, 625666, 1047467, 1215). All N prime, all log tables
close.

**Results** (`records/SUMMARY.md`, figures `figures/zscores.*`,
`figures/nodal_control.*`, `figures/half_fraction.*`):

| prediction | outcome |
|---|---|
| P1 null: Dickson coset / subgroup / union / interval arms within \|z\| ≤ 3 of 20 matched random arms, every m | 352 of 353 cells. Dickson and union arms: 101 informative cells (random sd > 0), max \|z\| = 2.63, mean z = +0.07. Interval arms: 134 informative cells, max \|z\| = 3.28 (`interval_L64`, p = 1048681, seed ...1207, m = 2; z = +0.35 at the other seed). The remaining cells are saturated (every random base already reaches all N−1 targets; the arm does too). |
| P2 detector: arithmetic-progression arms \|z\| > 10 at m = 2 | holds; min \|z\| = 130, range −130 to −1279 at m = 2 |
| P3 torus positive control | as worded ("≤ d") fails for the signed base; the corrected exact values (m+1)d − [m even] for coset arms and d − 1 for subgroup arms are met in every nodal cell of both seeds, residue check true, z against matched random sets in the nodal group between −373 and −8.3 × 10^6 (38 cells with a finite z; the rest have random sd = 0 because random sets of that size cover the whole nodal group) (erratum 1) |
| P4 A/A | the one P1 exception is at one seed only (the preregistered multiple-comparison case: 353 cells, expectation ≈ 0.95 at \|z\| > 3); no Dickson or union cell disagrees between seeds |

Two further exact facts from the records. Every Dickson coset base lies
entirely in the p+1 half (base_in_pplus1_half = n in all 48 coset arms), yet
the distinct 2-sums of those bases split between the halves as 0.4985 : 0.5015
(p = 69119, d = 128) and within one random sd of 1/2 everywhere: the "half" is a
property of abscissae that the group law of E forgets at the first addition.
And the multiplicity histogram of a Dickson coset base (p = 69119, d = 128, n = 120,
m = 2: 62452 targets with 0 representations, 6418 with 1, 304 with 2, 18 with 3, maximum 3)
is what a random base of 120 points gives in expectation (Poisson with mean 7140/69192 ≈ 0.103:
62408, 6440, 332, 11).

**Verdict under the frozen decision rule.** P2 and P3 (corrected) hold, so the
instrument sees structure where structure is; P1 holds in every Dickson and
union cell at both seeds; the single \|z\| = 3.28 cell is an interval control at
one seed and is reported, not interpreted. The p+1 structure is invisible to the
m-sum census on an ordinary prime-order curve, consistent with Lemma 2 and with
`KN-FIND-007` / `EV-FBG-001`. No speed claim follows in either direction.
`[pcc:unverified]`

**Limits.** Toy primes (≤ 2^21); m ≤ 4; two curves per prime; the census
measures density and collisions, not solving degree; wall times (3.5 s to 168 s
per record) are a side note, not a benchmark, and no `bench.record` exists.

## 5. What would change the answer, and the needle

- **R1** can only be reopened by a base whose sums collide *less* than random,
  which Lemma 2 caps at a 1−o(1) factor: not a lever.
- **R3** is closed for ordinary prime-order curves by Lemma 1; it is the
  supersingular/MOV story only, and the workspace's pinned toy demonstration of
  that route is the right place for it.
- **R2** is the lever: the Dickson/torus presentation changes the *equations*,
  not the set. The needle is a Dickson-tower cell that completes below the split
  tower's F4 degree, or a special-resultant circuit for the Laurent system that
  avoids the quadratic norm intermediate with an exact witness (the 2026-12-10
  assessment's "positive mechanism" list). The lab's record says neither has
  happened at M31/M61 for m ≥ 5. A `lead-sweep` arm on the existing
  `prime-isogeny` plug-in against the baseline is the standing instrument;
  nothing here justifies a new one.

## 6. Sources checked

Knowledge base: the `research-kb` MCP server, `scripts/research-kb`, the `ecdb`
MCP server, `tools/lead_atlas.py` and Lean/`search_theorems` were all
unavailable in this session (recorded blocker; fallback = repository sweep,
lesson L-f2ff07653111). Repository paths read: every record in the table of §3,
plus `research/pplus_pair_divisor_transfer_20261127/REPORT.md`,
`research/pplus_s5_nonlinear_batched_20261204/PROTOCOL.md`,
`research/prime_field_smoothness_leads_20261209/README.md`,
`research/smoothness_fp_20261205/{README.md,REPORT.typ}`,
`research/dickson_torus_pplus_smoothness_20261210/{README,PROTOCOL,SOURCES}.md`,
`src/cryptanalysis/ic_framework/{prime_tower,pkm_semaev}.rs`,
`RESEARCH_FREE_RELATIONS_CENSUS_20261012.md`, `problems/refined-rr5-cold-comparison.md`,
`docs/experiment-seeds.md`, workspace `docs/ACTIVE.md` (pinned p+1 goals of
2026-11-25) and `docs/notes/ant-ecdlp-leads-20261207/` (L-ANT-3). Literature
(from memory, not re-fetched): Petit–Kosters–Messeng, PKC 2016 (prime-field
factor bases from 2^t \| p±1); Cheon, Eurocrypt 2006 (d \| n±1); Williams 1982
(p+1 factoring); Rubin–Silverberg (torus-based cryptography, T_2 and traces);
Menezes–Okamoto–Vanstone 1993 (embedding degree 2 for supersingular curves).

## 7. Blockers and deviations recorded

- Conductor not installed (hooks warned and let edits through); research-kb,
  ecdb, lead atlas, Lean, PARI absent; S3 checkpoint push impossible (upload
  token expired 2026-11-12, no AWS identity): `.resume/RESUME.md` was filled
  and `scripts/checkpoint.sh status` passes, `push` fails and is recorded.
- The first draft PR (#6978) and the workspace PR (#424) were merged by the
  owner on 2026-12-06 with only the ACTIVE lines; the work continues on a fresh
  PR from the same branch name. Following lesson L-c8247bd5ac36 the new PR is
  opened only after every work commit is pushed.
- Protocol errata 1–3 (`PROTOCOL_ERRATA.md`): P3 wording, cell count, trace field.
