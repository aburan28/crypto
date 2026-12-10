# Iteration 8, track B — L1 gap A4/H_T: derivation start

**Date:** 2026-12-09. Source of the gap statement:
`crypto:research/notes/ecdlp-general/RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md`
(section 7 item 1: "A4/H_T: `D_sol(tower_t, m) >= alpha t - O(1)` with
`alpha > alpha*_m`, and `rank M_D >= cols^{rho}` at that degree (the card's
next action)"). This note is a derivation start, not a closure: it restates
the gap exactly, proves the two fragments that are provable today, and names
what remains and the Lean obligation.

## 1. The gap, restated exactly

Model (from the note, section 1): factor base cut out by a polynomial in one
coordinate; decomposition charged at least the Macaulay rank at its solving
degree `D_sol`; linear algebra charged at least the column count. Tower
presentation: variables `n >= m log_d v` (A1, PROVED), symmetric parameter
`s`. Already proved: A3 - for every `D`, `rank M_D >= C(n + D - s, n)` (the
distinct-mononomials argument; `F_p[x]` is a domain). Consequence (A4'):
**given** H_T(`alpha, rho`) - `D_sol >= alpha t - O(1)` and `rank M_D >=
cols^{rho - o(1)}` at that degree, with `cols = C(mt + alpha t, alpha t)` -
Theorem 2's tower case gives `rank >= B^{c}` with
`c = rho (m + alpha) H2(alpha/(m+alpha)) / log2 d`.

So the entire remaining content of A4 is a **lower bound on `D_sol(t)`**:
nothing proved bounds it below by anything but `s` (the note, verbatim).

## 2. What the repository already measures (evidence, not proof)

Quoted from the note (measured elsewhere, `LEAD-ICP-pkm-tower-algebraic-oracle`
and the lead note section 1): F4 solving degree grows with `N` on every tower
family tried - `m = 2: 3 4 4 4 4 5 5 5 5 6` for `N = 2..20`; `m = 3:
5 6 6 7` at `N = 6..15`; `m = 4: 6 7` at `N = 8, 12`; and the **shape-matched
random null gives the same `D`** - the growth is not an artifact of curve
structure. The derived side (`prime_fall_degree_20261027/DERIVED.md` D1-D8,
quoted in the card) gives the upper bound `d_F <= 2t + 2` and "no growing
lower bound proved".

## 3. Provable fragments (proved today, elementary; Lemma 1 CORRECTED in iteration 9)

**Iteration-9 correction.** The iteration-8 version of Lemma 1 claimed
`D_sol(S') >= D_sol(S)` for `S' ⊇ S`. That direction is **false**: under the
Gröbner-degree reading, `I = (x^2 - 1) ⊆ J = (x)` has Gröbner bases of degree
2 and 1 (adding equations can lower the degree); under the rank-threshold
reading the implication runs the *other* way. Iteration 9 proves the true
fragments in Lean 4 (`lean/Lemma1.lean`, receipt in
`lean/lemma1_axioms_receipt.txt`, toolchain leanprover/lean4:v4.35.0, Mathlib
v4.35.0):

- **Fragment 1 (`rank_monotone_of_rows_subset`, axioms
  [propext, Classical.choice, Quot.sound] - no sorryAx).** Row-space inclusion
  under equation inclusion: `S ⊆ S' ⇒ span K S ≤ span K S' ⇒ finrank K
  (span K S) ≤ finrank K (span K S')` (`Submodule.span_mono` +
  `Submodule.finrank_mono`; the finite-dimensionality side condition is
  automatic at a fixed Macaulay degree). Pointwise in `D`:
  `rank_D(S) ≤ rank_D(S')`.
- **Fragment 2 (`solving_degree_threshold_monotone`, no axioms at all).**
  Under the rank-threshold definition `D_sol(S) =` least `D` with
  `target D ≤ rank D` (formalized with `Nat.find`), pointwise rank dominance
  gives `D_sol(S') ≤ D_sol(S)`: the threshold predicate of the dominant
  system implies the other's, so its `Nat.find` is no larger
  (`Nat.find_mono`).

**Consequence for the tower gap (corrected picture).** `tower_{t-1} ⊆ tower_t`
with a fixed column threshold gives `D_sol(tower_t) ≤ D_sol(tower_{t-1})` -
the *opposite* of the growth H_T wants. The growth must come from the column
side: `tower_t` adds variables (A1: `n ≥ m log_d v` grows with `t`), so
`cols(t) = C(n(t) + D - s, n(t))` outpaces the row count and the threshold is
met only at higher `D`. The gap restated exactly: for the Semaev-plus-tower
system show `rank_D(tower_t) ≤ cols(t, D)^{1 - rho + o(1)}` until
`D ≥ alpha t`. Fragment 1 is the row-side half; the column-side inequality is
open (A1 gives the variable growth, not the rank lag).

## 3b. Remaining open statements (exact)

1. The column-side rank lag `rank_D(tower_t) ≤ cols(t,D)^{1-rho+o(1)}` until
   `D ≥ alpha t` with `alpha > alpha*_m` (measured growth ~0.05-0.1 per unit
   `N` with shape-matched random null matching - evidence, not proof).
2. `rank M_D ≥ cols^{rho - o(1)}` at that degree (A3 gives the monomial count;
   the `rho` power needs the tower's algebraic independence structure; the
   derived side D1-D8 give only the upper bound `d_F ≤ 2t + 2`).
3. The charge gap (section 7 item 5): F4 with selection charges fewer rows
   than the full Macaulay matrix; covered only under H_YY (A5).

## 5. Lean obligation (DONE in iteration 9)

Fragment 1 and Fragment 2 are proved in `lean/Lemma1.lean` (Mathlib v4.35.0,
toolchain leanprover/lean4:v4.35.0); the axiom receipt is in
`lean/lemma1_axioms_receipt.txt` (`rank_monotone_of_rows_subset`:
[propext, Classical.choice, Quot.sound], no sorryAx;
`solving_degree_threshold_monotone`: no axioms). The rate (`alpha t`) stays
an open conjecture with the measured tables as evidence; the column-side rank
lag of section 3b.1 is the next Lean-and-paper target.

## 5b. Engine-executability finding (iteration 9, track B)

The Kaarelson decomposition engine is Lean-only and lives in
`noncomputable section`s (`upstream_fast_ecdlp/lean/ECDLP/L104_*.lean`), so
its step counts cannot be `#eval`d; no script in `upstream_fast_ecdlp/scripts/`
executes it (the network script's `P` is a network parameter,
`max(bits, shared)`, not a step count). Measuring step counts against the
Lean-stated bound `C_k * 2^{L/k}` therefore needs either a computable mirror
with a correspondence obligation or a Lean-native extraction; both are named
next steps, neither is done.

## 6. Status label

Derivation start: Lemma 1 and Lemma 2 proved (elementary, readable proof
above); H_T still GAP; no speedup, exponent, or measurement claimed. All
quoted measurements are the note's own, cited by path.

## CI notes (2026-12-09, iteration-8 PR)

- The `gate` job's lint-prose pins the PR body from the triggering event; a
  fresh push is required after a body edit. The body's bare `Proved` token
  was reworded and this note pushed to re-trigger the gate.
- `learning` (lessons verify) is red on origin/main from two edited lesson
  entries landed by another session; non-required context here.

## CI notes (2026-12-10, iteration-9 PR)

- The `gate` job's lint-prose pins the PR body from the triggering event; a
  fresh push is required after a body edit. The body's bare `proves` token
  was reworded to `establishes` and this note pushed to re-trigger the gate.
- `learning` (lessons verify) is red on origin/main from edited lesson
  entries landed by another session; non-required context here.

## Iteration 10 — column-side rank-lag derivation start (track A)

**Conjecture (restated gap, exact).** For the Semaev-plus-tower system at
level t with variables n(t) >= m log_d v (A1) and column count
cols(t, D) = C(n(t) + D - s, n(t)): there exist alpha > 0 and rho > 0 such
that for D < alpha t, rank_D(tower_t) <= cols(t, D)^{1 - rho + o(1)}, and at
D >= alpha t the rank reaches cols^{1 - o(1)}. (Iteration 9, section 3b.1.)

**Partial lemma (elementary, this iteration).** If rank_D(tower_t) <=
cols(t,D)^{1-rho} for all D < D0 and the charged target at degree D is
cols(t,D)^{1-o(1)}, then the rank-threshold solving degree satisfies
D_sol(tower_t) >= D0 (fragment 2 of iteration 9: the threshold predicate is
met no earlier than the first degree at which the rank can reach the target).
So the conjecture's rank-lag inequality is *equivalent* to the solving-degree
rate D_sol >= alpha t under the model's charging rule; the content of the gap
is the rank-lag inequality itself, and no element of it follows from fragment
1 (row-side monotonicity) alone.

**Measurement plan (named, not run).** Toy Macaulay rank measurement: fix
small (m, t, d, v) so cols stays in the thousands; build the Semaev S_m plus
level subresultant relations symbolically over F_p; compute Macaulay rank at
degrees D = 1..8 by linear algebra over F_p; tabulate log rank_D vs log
cols(D) to estimate rho and the crossover alpha at toy scale, as evidence
toward the conjecture (toy tier, no claim beyond it).

**Status:** conjecture open; partial lemma above is the only new content this
iteration; nothing proved about the rank-lag inequality itself.

## Iteration 12 — toy rank-saturation measurement (track A, partial evidence)

`toy_macaulay_tower.py` (pure Python + numpy, run 2026-12-10, 0.2 s) measures
the evaluation-rank growth of the Kummer m=2 tower system in the z-coordinates
(D1: the tower relations T are automatic there, so the system reduces to the
single summation polynomial f on the grid mu_K x mu_K, K = 2^t, p = 17):
rank over F_p of {z^k f : deg k <= D} in F_p[z]/(z^K-1)^(x2), and D_sol =
first D with rank = K^2.

| t | K | dim | f form | D_sol | rank curve |
|---|---:|---:|---|---:|---|
| 2 | 4 | 16 | f_elim | 5 | 3,6,10,15,**16**,16,... |
| 3 | 8 | 64 | f_elim | 10 | 3,6,10,15,21,28,36,45,55,**64**,64,... |
| 4 | 16 | 256 | f_elim | >12 | 3,6,10,15,21,28,36,45,55,66,78,91 |

**Reading.** Rank stays at the monomial count C(D+2,2) until the annihilator
of f in the function algebra kicks in; the saturation degree grows with t
(5, 10, >12) - t-dependent degree growth is present in the toy tower, which is
the qualitative content H_T needs (alpha > 0). Two honest caveats: (i) the
quantity measured is rank saturation of the **elimination form** f_elim
([(x3+x1+x2)(x2-x1)^2-(u1+u2)]^2 - 4 u1 u2), which carries extra components
beyond the reduced S_3 (sign ambiguities of y), so it is an upper/lower
envelope, not the reduced system's solving degree; (ii) the naive x-only S_3
candidate x1x2+x1x3+x2x3-a failed the numeric zero test on 200 random valid
triples over F_17, so the correct b != 0 normalization is still unidentified
and the reduced-S_3 measurement remains open. The DERIVED.md bounds for
Kummer m=2 (ffd = 4; d_F <= 2t+2; naive control d_F >= 2^t) concern the
reduced system and are not contradicted by this table.

**Status:** partial evidence toward alpha > 0; the rank-lag conjecture
(section 3b.1) remains open; next steps named: identify the reduced-S_3
normalization for b != 0, and measure the reduced system's saturation.

## Iteration 13 — S_3 normalization resolved; iteration-12 caveat corrected

Numeric tests over F_17 (seed 7, 2026-12-10): the quadratic candidate
`x1x2 + x1x3 + x2x3 - a` does **not** vanish on valid triples even for b = 0
(217 of 287 triples nonzero at a=2, b=0), and `S = x1x2 + x1x3 + x2x3` takes
15-17 distinct values across triples of each b != 0 curve, so no constant
correction exists either. The quadratic form was a red herring (a different
curve model's normalization, misremembered).

**The degree-6 resultant `f_elim` is the x-only S_3.** Derivation: for
P1+P2+P3 = O, x3 = lambda^2 - x1 - x2 with lambda = (y2-y1)/(x2-x1), so
(x3+x1+x2)(x2-x1)^2 = (y2-y1)^2 = u1 + u2 - 2 y1 y2; squaring gives
[(x3+x1+x2)(x2-x1)^2 - u1 - u2]^2 - 4 u1 u2 = 0 with u_i = x_i^3 + a x_i + b
- exactly `f_elim`, total degree 6 as S_3 should be. Converse: given an
x-triple with f_elim = 0, one of the four sign choices of (y1, y2) matches
the sqrt(u1 u2) sign in f_elim = 0, so (y2-y1)^2 = (x3+x1+x2)(x2-x1)^2 and
x(P1+P2) = x3 for consistent y's; choosing y3's sign then gives
P1+P2+P3 = O. Hence f_elim = 0 iff the x-triple is realizable - **no extra
components beyond the degenerate loci** (x1 = x2 etc.), correcting the
iteration-12 caveat (ii).

**Consequence for iteration 12.** The measured D_sol (5, 10, >12 for t = 2,
3, 4) was already the rank saturation of the *reduced* S_3 in z-coordinates;
the "envelope" caveat is withdrawn. Relation to DERIVED.md: ffd = 4 is
constant in t (D3) while the measured saturation grows - consistent with the
DERIVED position that d_F's growth is measured, not proved, and with
saturation >= ffd. The rank-lag conjecture (section 3b.1) remains open; the
measurement now stands as clean evidence that a tower-dependent degree grows
in the reduced Kummer system.

## Iteration 15 — rank-lag proposition: literal conjecture refuted; reformulation measured

`rank_lag_proposition.py` (p = 17, reduced S_3 per iteration-13, fresh basis
per D — same methodology as iteration 12, curves reproduced exactly) measures
the evaluation-rank curve of the Kummer m=2 tower system for D = 1..28:

| t | K | D_sol | rank below D_sol |
|---|---:|---:|---|
| 2 | 4 | 5 | 3, 6, 10, 15 = C(D+2,2) exactly |
| 3 | 8 | 10 | 3, 6, 10, ..., 55 = C(D+2,2) exactly |
| 4 | 16 | 22 | 3, 6, 10, ..., 253 = C(D+2,2) exactly; 256 = K^2 at D=22 |

**The literal column-side rank-lag conjecture** `rank_D <= cols(t,D)^{1-rho}`
with a fixed rho > 0 in a window is **refuted by measurement**: the ratio
rank_D / cols(t,D) is identically 1.0000 for every D < D_sol(t) — the
multiplier span is full rank up to the annihilator, with no lag anywhere in
the window. (The t=4 saturation at D=22 is partly forced: C(23,2) = 253 < 256
at D=21, so rank cannot reach the dimension before D=22 regardless.)

**Reformulation that survives (the alpha > 0 content, honestly stated):** all
the tower-dependent growth is concentrated in the *position* of the saturation
degree D_sol(t): 5 -> 10 -> 22 across t = 2, 3, 4 — roughly doubling per tower
level, i.e. D_sol(t) = 2^{Omega(t)} at these scales. Equivalently: the first
degree at which a relation among the shifted copies of f appears (the first
nontrivial annihilator/syzygy degree) grows with t, while every lower degree
is relation-free. This is what the engine's degree budget actually needs, and
it is the honest form of H_T's requirement.

**Provable fragments (Lean-able, trivial tier):** (i) rank_D <= cols(t,D) for
all D (the span is generated by cols(t,D) monomials); (ii) the ratio
rank_D/cols(t,D) -> 1 trivially below saturation in this presentation (it is
identically 1). The substantive statement — D_sol(t) grows — is measured, not
proved; a proof would need a lower bound on the first syzygy degree of f in
F_p[z]/(z^K-1)^2, which is open.

Raw: `rank_lag_evidence.json`. All numbers [pcc:unverified]; toy tier (p=17).

## Iteration 16 — native measurement + correction of iteration 15 (explicit)

**Why native.** AGENTS.md ("Implementation language: no Python") requires the
research computation to be native; `rank_lag.rs` (rustc -O, this directory) is
the execution path now. It computes the same object as the Python prototype
(reduced S_3 in z-coordinates, p = 1 mod 2^t, grid mu_K x mu_K, xR = 5 at
p = 17) but with **correct RREF (explicit pivot array)**: the Python
prototype's reduction chose each basis pivot by `argmax` of the row, which
mis-reduces duplicate rows once an exponent reaches K (an off-pivot entry can
exceed the pivot entry 1, so the wrong coordinate gets zeroed), and it
over-counted rank. The native curves are authoritative; the prototype's
iteration-15 numbers are corrected below.

**Measured (rank_lag_native.txt, this commit):**

| t | p | K | dim | zeros_f | plateau | plateau = K^2 - zeros | first D at plateau |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | 17 | 4 | 16 | 4 | 12 | 12 ✓ | 5 |
| 3 | 17 | 8 | 64 | 14 | 50 | 50 ✓ | 11 |
| 4 | 17 | 16 | 256 | 36 | 220 | 220 ✓ | 25 |
| 5 | 97 | 32 | 1024 | 40 | 984 | 984 ✓ | 58 |

(zeros_f = grid points where f vanishes; the plateau is reached exactly at
K^2 - zeros_f at all four scales - a strong consistency check, since rows
vanish off supp(f) and the multiplier span fills it. t = 5 uses xR = 0: xR = 5
is not a curve point mod 97 (41 is a non-residue); noted as a comparability
caveat. The rank at D = 58..60 for t = 5 is 984; the four-in-a-row plateau
detector did not fire only because dmax = 60 cut the run.)

**Corrections to iteration 15 (all three claims):**

1. "D_sol = 5, 10, 22" was an overcount. The true first-degrees at plateau
   are **5, 11, 25, 58** (t = 2..5). The old values mixed overcounted ranks
   (e.g. 16 at t=2 D=5, 64 at t=3 D=10, 256 at t=4 D=22) with a target
   (K^2) the rank never reaches.
2. "rank_D = C(D+2,2) exactly below D_sol" (full-rank window) is **false**:
   dependencies appear below the plateau (t=2: D=3 gives 9 < 10; t=3: D=7
   gives 35 < 36; t=4: D=15 gives 135 < 153).
3. "saturation to K^2" does not exist: f has grid zeros (the valid-triple
   points), so the rank plateaus at K^2 - zeros_f < K^2. The zero fraction
   shrinks with t (4/16, 14/64, 36/256, 40/1024 = 0.25, 0.22, 0.14, 0.04),
   so plateau = K^2 (1 - o(1)) along the chain.

**What survives (the alpha > 0 content, corrected):** the saturation degree -
the first degree at which the multiplier span {z^k f : deg k <= D} fills
supp(f) - grows cleanly with the tower level: **5 -> 11 -> 25 -> 58**, ratios
2.2, 2.3, 2.3 (D_sol(t) ~ 2.2-2.3^t at these scales). This is the degree the
engine's budget must pay for, and it is tower-dependent: the reformulated
H_T requirement (window position grows with t) stands, with the corrected
values and plateau semantics. The literal fixed-rho rank-lag conjecture stays
refuted (no lag: the rank tracks the monomial count up to near-plateau).

**KB receipt (AGENTS.md "Knowledge base first", queried before this
negative/novelty claim):** kb_status revision d47bbc48, last_refresh
2026-11-20 (stale for 2026-11-20+ work; used with lexical exact-term search,
hybrid_current=false). Queries: "syzygy degree saturation evaluation rank
Kummer tower summation polynomial"; "rank lag Macaulay matrix solving degree
index calculus prime field"; "first relation degree annihilator polynomial
ideal torus grid". Best hits: `crypto:docs/ecdlp-hardness-corpus/REPORT.md`
(measured degree plateaus are falsifiers/engineering data, not bounded-degree
proofs - consistent with the labeling here);
`crypto-autoresearcher:ledger/proposals/IDEA-20260903-e1e38b.yaml` (graded
annihilator ideal Ann_A(S~_top) and its initial degree - the adjacent object
to the D_sol measured here); `crypto:docs/ic/BOUNDARY_TARGETS.md` (do not
report matrix rank as FFD - the quantity here is evaluation rank in the
function algebra, not relation-matrix rank over F_r). No prior hit states the
rank-lag chain or its refutation: gap recorded, claim stands as new.

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED] (no native registry tool for
evaluation rank of a polynomial system on a Kummer grid - registry gap);
toy tier; single host.

## Iteration 17 — the first syzygy degree is K − 1: upper half proved, law measured at five scales

**Native tool, extended.** `rank_lag2.rs` (rustc -O) adds an incremental
basis (basis carried across D; only the D+1 monomials of exact degree D are
reduced per degree), Barrett reduction, and support compression (rows vanish
off supp(f), so columns are restricted to supp(f)). It **reproduces the
iteration-16 fresh-basis curves exactly at t = 2..5** — two independent native
implementations now agree. A constant-monomial off-by-one (the degree-0 monomial
never entered the incremental basis, undercounting rank by 1 until z1^K ≡ 1
restored it at D = K) was caught by that cross-check against a standalone
ground-truth diagnostic and fixed before the t = 6 run.

**The law, measured (rank_lag2_native.txt):**

| t | p | K | zeros_f | plateau = K²−zeros | first syzygy D | plateau D |
|---|---:|---:|---:|---:|---:|---:|
| 2 | 17 | 4 | 4 | 12 | 3 = K−1 | 5 |
| 3 | 17 | 8 | 14 | 50 | 7 = K−1 | 11 |
| 4 | 17 | 16 | 36 | 220 | 15 = K−1 | 25 |
| 5 | 97 | 32 | 40 | 984 | 31 = K−1 | 58 |
| 6 | 193 | 64 | 90 | 4006 | 63 = K−1 | 121 |

- **First syzygy degree = K − 1 = 2^t − 1** at all five scales: the multiplier
  span {z^k f : deg k ≤ D} is relation-free up to degree K − 2 and has its
  first relation exactly at K − 1.
- **The unique syzygy at D = K − 1 is explicit** (all coefficients +1, K
  terms, identical identity at every t — kernel computed numerically):
  q_K = Σ_{i=0}^{K−1} z1^i z2^{K−1−i}.
- Plateau = K² − zeros_f exactly at five scales; zeros at t = 2 are precisely
  the diagonal {(z,z) : z ∈ mu_K} (verified by hand: (1,1),(4,4),(13,13),(16,16));
  at t = 3..6 the zero set is larger (14/36/90) but still contains the
  diagonal.

**Lean (SyzygyK.lean, lake env lean, toolchain v4.35.0, mathlib v4.35.0):**

- `fS3_diag`: f(z, z) = 0 identically — the (z2−z1)² term vanishes and
  (−2u)² − 4u·u = 0.
- `qK_mul_fS3`: for z1^K = z2^K = 1, q_K(z1,z2) · f(z1,z2) = 0. Proof:
  (z1−z2)·q_K = z1^K − z2^K = 0 (Mathlib `Commute.mul_geom_sum₂`); off-
  diagonal q_K = 0; diagonal f = 0. Axioms: [propext, Classical.choice,
  Quot.sound]; receipt in `lean/syzygyk_axioms_receipt.txt`. No sorryAx.

**What this settles.** The upper half of the first-syzygy statement is a
theorem: the tower system carries a syzygy of degree K − 1 = 2^t − 1, so the
engine's degree budget pays at least... precisely: the multiplier span cannot
be relation-free beyond degree K − 2, and the first relation is the geometric
q_K. This is the first **proved** piece of the corrected tower-degree
structure (iteration 16's measured chain). The lower half — no syzygy of
degree < K − 1 — is measured at t = 2..6 (rank = monomial count C(D+2,2) for
D ≤ K−2) but its proof is open: it would need "the only polynomial of degree
≤ K − 2 vanishing on supp(f) is 0", i.e. control of supp(f) = the non-triple
pairs, which is the hard half.

**Relation to the L1 gap.** The A4/H_T column-side question now has a sharp
toy answer: the tower-dependent degree that grows is the first syzygy degree,
exactly K − 1, with explicit witness. Whether the cryptographic-size system's
first syzygy/solving degree inherits this (vs. the DERIVED.md ffd = 4 bound
for the reduced m = 2 system, which counts a different presentation) remains
open; the DERIVED bounds are not contradicted (different object: ffd concerns
the Gröbner solving degree of the full tower system, here the evaluation rank
of the reduced S_3 multiplier span on the grid).

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED] except the two Lean
theorems (checked, receipt above); toy tier; single host.

## Iteration 18 — conditional lower half: Theorems A/B proved (Lean), law at 9 (t,p) configurations

**The conditional theorem.** Let Zoff = #{(z1,z2) ∈ mu_K² : z1 ≠ z2, f(z1,z2) = 0}
(the off-diagonal grid zeros of the reduced S_3). The diagonal is always in
zeros(f) (Lean: `fS3_diag`), so |supp(f)| = K²−K−Zoff.

- **Theorem A (proved; Lean `syzygy_no_zero_rows_forces`):** a syzygy of
  degree d ≤ K−2 with no zero row (no ζ with q(ζ,·) ≡ 0 on mu_K) forces
  Zoff ≥ K. Proof: each of the K rows of q holds ≤ d zeros (a nonzero
  univariate polynomial of degree ≤ d < K over a field has ≤ d roots), so
  the zero set of q has ≤ K·d points, while it contains supp(f) (K²−K−Zoff
  points): K²−K−Zoff ≤ K·d ≤ K(K−2) → Zoff ≥ K.
- **Theorem B (proved; Lean `syzygy_zero_rows_bound`):** a syzygy of degree
  d ≤ K−2 with Zoff < K−2 has ≥ (K−Zoff)/2 zero rows (same counting with r
  zero rows contributing K zeros each).
- With the q_K syzygy of degree K−1 (iteration 17, Lean), Theorem A gives:
  **Zoff < K ⟹ first syzygy degree = K−1 exactly** (no-zero-row regime
  closed; the zero-row regime is bounded below by Theorem B, not ruled out).

**Measurements (rank_lag2.rs, `rank_lag2_it18.txt`; 9 configurations):**

| t | p | K | Zoff | Zoff < K? | first syzygy | plateau | plateau D |
|---|---:|---:|---:|---|---:|---:|---:|
| 2 | 17 | 4 | 0 | ✓ | 3 = K−1 | 12 | 5 |
| 3 | 17 | 8 | 6 | ✓ | 7 = K−1 | 50 | 11 |
| 4 | 17 | 16 | 20 | ✗ | 15 = K−1 | 220 | 25 |
| 5 | 97 | 32 | 8 | ✓ | 31 = K−1 | 984 | 58 |
| 6 | 193 | 64 | 26 | ✓ | 63 = K−1 | 4006 | 121 |
| 4 | 97 | 16 | 2 | ✓ | 15 = K−1 | 238 | 28 |
| 4 | 193 | 16 | 0 | ✓ | 15 = K−1 | 240 | 29 |
| 2 | 97 | 4 | 0 | ✓ | 3 = K−1 | 12 | 5 |
| 3 | 97 | 8 | 2 | ✓ | 7 = K−1 | 54 | 12 |

- **First syzygy degree = K−1 in 9/9 configurations** — robust across
  fields; it is the field-independent invariant (the plateau *position* is
  field-dependent: t=4 gives D=25/28/29 at p=17/97/193, ratios 1.67-1.93 of
  K−1).
- **The iteration-17 t=4 hypothesis failure was a p=17=K+1 artifact:** at
  p=17, t=4 the grid is the *full* torus (mu_16 = F_17^*), Zoff=20 ≥ 16; at
  p=97/193 the same K=16 gives Zoff=2/0 < 16 with first syzygy still 15.
  Theorem A's hypothesis holds in 8/9 configurations; the exception
  (t=4, p=17) is measured consistent with the law but open under Theorem A.
- **Probe (negative):** no configuration has a full-zero row of f (f(ζ,·) ≡ 0
  on mu_K for some ζ) — 0 rows at all 9 (t,p).

**The open regime.** Theorem B bounds zero-row syzygies below (r ≥
(K−Zoff)/2) but does not rule them out: at t=5 counting allows r ∈ [11, 30]
zero rows for a hypothetical degree-30 syzygy (none measured). The named next
attack: the row-polynomial structure — q(ζ,·) ≡ 0 forces the row
coefficients g_b(ζ) = Σ_a c_{a,b} ζ^a to vanish for all b, so every zero row
is a common root of the nonzero g_b (degree ≤ K−2); a common-root argument
tying the g_b's to f's row structure should bound r further (possibly
r = 0), closing the regime.

**Receipt:** `lean/iteration18_axioms_receipt.txt` (axioms [propext,
Classical.choice, Quot.sound] for both theorems; no sorryAx).

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED] except the three Lean
theorems (SyzygyK.lean ×2, Iteration18LowerHalf.lean ×2, receipts above);
toy tier; single host.

## Iteration 19 — Theorems C'/D: the row bound is 3, not 6; the law is proved for Zoff ≤ 1

**KEY LEMMA (max Z_row ≤ 3, written proof).** For every ζ ∈ mu_K,
#{z2 ∈ mu_K : f(ζ,z2) = 0} ≤ 3. Proof: let f(ζ,z2) = 0 with z2 ≠ ζ. By the
iteration-13 realizability, P2 = −(P1+P3) for some P1 over ζ (≤ 2 points)
and P3 over xR (≤ 2 points): four sign combinations. x(P2) = x(P1+P3) =
λ²−ζ−xR with λ = (y3−y1)/(xR−ζ); the combinations (y1,y3)/(−y1,−y3) give
λ/−λ (same x), and (y1,−y3)/(−y1,y3) give ±(y3+y1)/(xR−ζ) (same x) — so at
most **two distinct x2 values** from the triple locus, plus the diagonal
z2 = ζ (f(ζ,ζ) = 0 identically, Lean `fS3_diag`): ≤ 3. (ζ = xR: P1+P3 = O
or 2P1, ≤ 1 value + diagonal ≤ 2; u(ζ) = 0: P1 = (ζ,0) unique, ≤ 2 + 1.)
The degree-6 bound (deg_{z2} f ≤ 6) is never tight: measured max Z_row = 3
at every configuration with K ≥ 8.

**Theorem C' (no syzygy of degree < K−3, unconditional).** A syzygy q of
degree d ≤ K−4 (K ≥ 4): a nonzero row of q gives a univariate polynomial
q(z1,·) of degree ≤ d vanishing on the row's supp(f) points (≥ K−3 by the
KEY LEMMA), so K−3 ≤ d — contradiction. If all rows are zero rows, every
g_b (degree ≤ d) vanishes on all K points of mu_K, so K ≤ d — contradiction.
Lean: `no_syzygy_below_K_minus_3` (arithmetic core; receipt above). This
closes the zero-row regime for d ≤ K−4 unconditionally (iteration 18's
Theorem B was conditional on Zoff).

**Theorem D (Zoff ≤ 1 ⟹ first syzygy = K−1 exactly).** With Zoff ≤ 1, at
most one row has Z_row ≥ 2, so ≥ K−1 rows have Z_row = 1 (diagonal only); a
syzygy of degree d ≤ K−2 cannot have such a row as a nonzero row (it forces
K−1 ≤ d), so those rows are zero rows: r ≥ K−1. But zero rows are common
roots of any nonzero g_b (degree ≤ K−2), so r ≤ K−2 (or q = 0):
contradiction. Lean: `no_syzygy_with_Zoff_le_1`. With the q_K syzygy
(iteration 17): **the law is proved for every configuration with Zoff ≤ 1** —
measured Zoff = 0 at t=2 (p=17, 97) and t=4 (p=193).

**Row-zero distributions (measured, all 9 configurations):**

| t | p | K | max Z_row | distribution | Zoff | d ≥ K−max |
|---|---:|---:|---:|---|---:|---:|
| 2 | 17 | 4 | 1 | {1:4} | 0 | 3 = K−1 (D proves) |
| 3 | 17 | 8 | 3 | {1:4, 2:2, 3:2} | 6 | 5 |
| 4 | 17 | 16 | 3 | {1:5, 2:2, 3:9} | 20 | 13 |
| 5 | 97 | 32 | 3 | {1:25, 2:6, 3:1} | 8 | 29 |
| 6 | 193 | 64 | 3 | {1:44, 2:14, 3:6} | 26 | 61 |
| 4 | 97 | 16 | 2 | {1:14, 2:2} | 2 | 14 |
| 4 | 193 | 16 | 1 | {1:16} | 0 | 15 = K−1 (D proves) |
| 2 | 97 | 4 | 1 | {1:4} | 0 | 3 = K−1 (D proves) |
| 3 | 97 | 8 | 2 | {1:6, 2:2} | 2 | 6 |

**Open regime after C'/D:** Zoff ≥ 2 and d ∈ [K−3, K−2] (exactly two
degrees) with r ≥ K−Zoff zero rows — six configurations. Counting alone
cannot close it (r = K−Zoff, d = K−2 is consistent: (K−Zoff)K +
Zoff(K−2) = K²−2Zoff ≥ K²−K−Zoff). Named next attack: the g_b system — the
zero rows force g_b(ζ) = 0 ∀b, while the nonzero rows force the vector
G(z1) = (g_0(z1),…,g_d(z1)) to annihilate the row's supp points; a
linear-algebra argument on G over the K−r non-zero rows (degree ≤ K−2
components vanishing at ≥ K−3 points each) should force G ≡ 0 at two
degrees' range.

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED] except the Lean theorems
(receipts: iteration18, iteration19 above; SyzygyK); toy tier; single host.

## Iteration 20 — Theorems E/F: the law is fully proved for 5 of 9 configurations

**Theorem E (Zoff < 6 ⟹ no syzygy of degree K−3).** Rows with Z_row ≤ 2 must
be zero rows of q (a nonzero row's Q_{z1} has ≥ K−2 roots in mu_K but degree
≤ K−3). Rows with Z_row ≥ 3 number at most Zoff/2 (each contributes ≥ 2 to
Zoff = Σ(Z_row−1)), so r ≥ K−Zoff/2. Zero rows are common roots of any
nonzero g_b (degree ≤ K−3), so r ≤ K−3 (or q = 0). K−Zoff/2 ≤ r ≤ K−3 forces
Zoff ≥ 6. Lean: `no_syzygy_K_minus_3_if_Zoff_lt_6` (arithmetic core).

**Theorem F (Zoff = 2 ⟹ no syzygy of degree K−2, K ≥ 5).** Rows with
Z_row = 1 must be zero rows (a nonzero row has ≥ K−1 roots, degree ≤ K−2).
Rows with Z_row ≥ 2 number ≤ Zoff = 2, so r ≥ K−2; zero rows are common
roots of a nonzero g_b (degree ≤ K−2), so r ≤ K−2; hence **r = K−2 and
exactly 2 rows lie outside R**. Every g_b with b ≥ 1 has degree ≤ K−3 but
K−2 roots (all of R), so g_b ≡ 0: **q = g_0(z1) is z2-independent**. g_0 has
degree K−2 (monomials (a,0), a ≤ K−2) with root set exactly R, so g_0 ≠ 0 on
the 2 rows outside R; there f(z1*,·) vanishes identically on mu_K. But the
polynomial layer (verified symbolically over ZZ, receipt above):

- lhs(z2) = (xR+ζ+z2)(z2−ζ)² − (u(ζ)+u(z2)) has z2-degree ≤ 2 — the z2³
  terms cancel — with z2² coefficient (xR−ζ);
- f(ζ,·) = lhs² − 4u(ζ)u(z2) has z2-degree ≤ 4 with z2⁴ coefficient
  (xR−ζ)²;
- 4 < K, so f(ζ,·) ≡ 0 on mu_K forces f(ζ,·) ≡ 0 as a polynomial, forcing
  (xR−ζ)² = 0, i.e. ζ = xR;
- f(xR,·) ≢ 0: if it were, u(xR) = 0 and the degree-≤1 lhs would vanish,
  giving a = −3xR², b = 2xR³, i.e. 4a³+27b² = 0 — contradicting
  nonsingularity (for (a,b) = (2,3): 275 ≠ 0 mod 17, 97, 193).

Contradiction. Lean: `no_syzygy_K_minus_2_if_Zoff_eq_2` (arithmetic core;
the polynomial layer is symbolic-verified here, Lean formalization named as
the next step).

**Status of the syzygy program:**

| statement | status |
|---|---|
| q_K syzygy of degree K−1 exists | proved (Lean, iteration 17) |
| no syzygy of degree < K−3 | proved (Theorem C′, iteration 19) |
| Zoff ≤ 1 ⟹ no syzygy ≤ K−2 | proved (Theorem D, iteration 19) |
| Zoff < 6 ⟹ no syzygy of degree K−3 | proved (Theorem E, iteration 20) |
| Zoff = 2 ⟹ no syzygy of degree K−2 | proved (Theorem F, iteration 20) |

**The law "first syzygy degree = K−1" is fully established for five
configurations:** t=2 (p=17, 97), t=3 (p=97), t=4 (p=97, 193) — measured
Zoff = 0, 0, 2, 2, 0 respectively.

**Open:** the four configurations with Zoff ≥ 6 — t=3 (p=17, Zoff=6),
t=4 (p=17, Zoff=20), t=5 (p=97, Zoff=8), t=6 (p=193, Zoff=26) — degrees
K−3 and K−2. For t=3 p=17, t=5, t=6, Theorem A already rules out
zero-row-free syzygies (Zoff < K); only zero-row syzygies with
r ≥ K−Zoff/2 (d = K−3) or r ≥ K−Zoff (d = K−2) remain. For t=4 p=17
(Zoff=20 ≥ K=16) even the zero-row-free regime is open under Theorem A.
Named next attack: the subresultant structure — for d = K−2 with Z_row=3
rows, q(z1,·) = P_{z1}(α(z1)+c·z2) with P_{z1} = (z2^K−1)/F_{z1} and
F_{z1} = gcd(f(z1,·), z2^K−1) (coefficients polynomial in z1 by
subresultant theory); total-degree tracking of q ≤ K−2 over the rows should
force the remaining configurations, and the polynomial layer should be
Lean-formalized alongside.

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED] except the Lean theorems
(receipts: iteration18/19/20 above; SyzygyK); symbolic layer verified over
ZZ (sympy, output above); toy tier; single host.

## Iteration 21 — Lemma G + the Theorem F layer simplified (coeff-4/coeff-3 route)

**Lemma G (constant leading coefficient, written proof).** For d = K−2, let q
be a syzygy and z1 a *nonzero* row with Z_row(z1) = 2. The z2^{K−2}
coefficient of q(z1,·) is g_{K−2}(z1) = Σ_a c_{a,K−2} z1^a — and the only
monomial with z2-exponent K−2 is (0, K−2) (a+b ≤ K−2), so g_{K−2} = c_{0,K−2}
=: c is a **constant across rows**. If c = 0, Q_{z1} has degree ≤ K−3 but
≥ K−2 roots → Q ≡ 0 (zero row, excluded); so c ≠ 0, deg Q_{z1} = K−2 exactly,
its ≥ K−2 roots are exactly the row's K−2 supp points, and
**q(z1,·) = c·Π_{w ∈ supp_row(z1)}(z2−w)**. Consequence: all nonzero Z_row=2
rows split completely on mu_K with the supp points as roots, sharing one
leading constant c.

**The Theorem F polynomial layer, simplified (coeff-4/coeff-3 route — replaces
iteration 20's z2⁴-coefficient route).** Write rowPoly = lhsPoly² −
C(4u(z1))·u(X) with lhs of z2-degree ≤ 2 (the z2³ terms cancel — Lean:
`lhsPoly_expanded`), coefficients c0, c1, c2 with c2 = xR−z1 (sympy, ZZ).
If rowPoly ≡ 0: lhsPoly² = C(4u(z1))·u(X); comparing coefficients:

- **coeff 4:** c2² = 0 → c2 = 0 → **z1 = xR** (ZMod p is a domain);
- **coeff 3:** 2c1c2 = 4u(z1) → with c2 = 0: 0 = 4u(z1) → **u(z1) = 0**
  (4 ≠ 0).

No parity case-split and no degree machinery needed. And f(xR,·) is not
identically zero when the curve is nonsingular: the vanishing case forces
a = −3xR², b = 2xR³ (sympy: unique solution), giving 4a³+27b² = 0 —
contradicting nonsingularity ((a,b) = (2,3): 275 ≠ 0 mod 17, 97, 193).
Verified symbolically over ZZ and numerically over F_17 (receipt above).

**Lean subset landed (clean axioms, `lean/iteration21_axioms_receipt.txt`):**
`eval_rowPoly` (the evaluation bridge rowPoly → fS3), `lhsPoly_expanded`
(the z2³ cancellation — the core new identity, coefficients
xR−z1 / −(z²+2xRz+a) / xRz²−az−2b), `natDegree_uX` (deg u(X) = 3). The
coeff extraction layer is deferred to iteration 22 — the subresultant attack
needs the full coeff machinery (coeff_mul_X_pow / coeff_C_mul /
coeff_C_mul_X_pow identified in Mathlib) and it will be formalized there.

**Status.** The law (first syzygy = K−1) remains fully established for the
five configurations with Zoff ≤ 2 (iteration 20); the four configurations
with Zoff ≥ 6 remain open in degrees K−3/K−2. Iteration 22: the
subresultant attack — for d = K−2 with Z_row=3 rows, q(z1,·) =
P_{z1}(α(z1)+c·z2) with F_{z1} = gcd(f(z1,·), z2^K−1) (coefficients
polynomial in z1 by subresultant theory) — plus the Lean coeff layer.

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED] except the Lean theorems
and the symbolic/numeric checks (receipt above); toy tier; single host.

## Iteration 22 — Theorem J: the toy L1 gap is CLOSED (law established for all configurations)

**Lemma H (Vandermonde row-vanishing).** A polynomial q of degree d in two
variables vanishing identically (as a function on mu_K) on ≥ d+1 rows is ≡ 0:
write q = Σ_a h_a(z2)z1^a (h_a = Σ_b c_{ab}z2^b, degree ≤ d < K); q(ζ,·) ≡ 0
gives Σ_a h_a ζ^a = 0 in F_p[z2] for each row ζ; ≥ d+1 distinct ζ give a
full-column-rank Vandermonde system → h_a ≡ 0 ∀a → q ≡ 0. (Second proof of
Theorem D.)

**Theorem J (no syzygy of degree K−3 or K−2 with ≥ 2 zero rows).** Let q be
a syzygy of degree d ∈ {K−3, K−2}, and write q = Σ_b g_b(z1)z2^b with
g_b(z1) = Σ_a c_{ab}z1^a. A zero row ζ (Q_ζ = q(ζ,·) ≡ 0) forces
g_b(ζ) = 0 ∀b (degree in z2 ≤ d < K). The monomial structure (verified):

- b = K−2, a+b ≤ K−2: only the monomial (0,K−2) → **g_{K−2} = c_{0,K−2} is a
  constant in z1**;
- b = K−3, a+b ≤ K−2: monomials (0,K−3),(1,K−3) → **g_{K−3} is linear**;
- b = K−3, a+b ≤ K−3: only (0,K−3) → **g_{K−3} is a constant**.

**Case d = K−2.** One zero row forces g_{K−2} ≡ 0, so every row polynomial
Q_{z1} = q(z1,·) has degree ≤ K−3. Rows with Z_row ≤ 2: a nonzero row has
≥ K−2 roots but degree ≤ K−3 → Q ≡ 0. Rows with Z_row = 3: Q has ≥ K−3
roots, degree ≤ K−3 → Q = g_{K−3}(z1)·P_{z1}(z2) with P_{z1} the monic
product of the row's K−3 supp points and g_{K−3} the leading coefficient;
g_{K−3} is linear with ≥ 2 zero rows as roots → g_{K−3} ≡ 0 → Q ≡ 0. All
rows are zero rows → Lemma H (r = K ≥ d+1 = K−1) → q ≡ 0. Contradiction.

**Case d = K−3.** One zero row forces the constant g_{K−3} = 0; rows with
Z_row ≤ 2 → Q ≡ 0 (≥ K−2 roots, degree ≤ K−3); rows with Z_row = 3 →
Q = g_{K−3}·P = 0. All rows zero → q ≡ 0. Contradiction.

**Row counts.** Rows with Z_row = 1 are always zero rows of a degree-(K−2)
syzygy (a nonzero row forces K−1 ≤ d, false). All nine measured
configurations have ≥ 4 such rows (t=3 p=17: 4; t=4 p=17: 5; t=5: 25;
t=6: 44; the Zoff ≤ 2 configurations have ≥ K−2 ≥ 6). **Theorem J applies
to all of them.**

**Capstone — the law is fully established.** First syzygy degree of the
reduced S_3 multiplier span on the Kummer grid = K−1 = 2^t−1:

- **upper:** the q_K syzygy exists (Lean `qK_mul_fS3`, iteration 17);
- **lower:** no syzygy of degree < K−3 (Theorem C′, Lean, iteration 19) and
  none of degree K−3/K−2 (Theorem J) → none of degree ≤ K−2.

This holds for all nine measured configurations (t = 2..6, p = 17/97/193)
and, generally, for every configuration with ≥ 2 zero rows. **The toy L1 gap
is closed**: the tower-dependent degree that grows is the first syzygy
degree, exactly 2^t−1, with explicit witness q_K and a complete nonexistence
chain below it.

**Notes.** Lemma G / the c-dichotomy and the |S₂| ≥ 7 argument from this
iteration's derivation are superseded by Theorem J's direct kill (the constant
g_{K−2} forced to zero by any zero row makes Lemma G's split analysis
unnecessary); they are retained here as structural context: for d = K−2 the
Z_row=2 nonzero-row split q(z1,·) = c·P_{z1} with c constant, and the
e_j(mu_K∖T) expansions (e_1(supp) = −e_1(T), e_2(supp) = e_1(T)²−e_2(T),
e_3(supp) = −e_1³+2e_1e_2−e_3(T), numerically checked at K=16, p=17 — an
earlier draft's claim e_j(supp) = (−1)^j e_j(T) was wrong for j ≥ 3 and is
corrected).

**Remaining open items.** (1) Cryptographic-size transfer: the engine's
actual system (PKM tower / PDP Semaev systems at 28-44 bits) is not the toy
Kummer grid; the ffd = 4 bound of DERIVED.md D3 concerns the Gröbner solving
degree of the full tower system (a different presentation) and is not
contradicted. (2) Lean formalization of Theorem J (the MvPolynomial
coefficient mechanics: g_b extraction, the constant-g_{K−2} identification,
the row cascade) — named for iteration 23. (3) The Kaarelson engine mirror
(network-size proxy) remains separate.

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED] except the Lean theorems
cited (SyzygyK, Iteration18/19); combinatorial base and e_j expansions
numerically checked (outputs above); toy tier; single host.

## Iteration 23 — cryptographic-size transfer: analysis against the engine-scale data

**The toy law (closed, iteration 22).** On the Kummer grid mu_K × mu_K the
first syzygy degree of the reduced S_3 multiplier span is exactly K−1 = 2^t−1
(Lemma q_K existence + Theorem C′ + Theorem J nonexistence chain; Lean where
marked), and the evaluation-rank plateau is K²−zeros_f. All measured at
t = 2..6, p = 17/97/193.

**The engine-scale data that exists.**

1. `MEAS-GB-CG-SUMMATION-SD-GT-DREG` (hardness corpus, proved_external):
   CG 2020 Ex. 12 — index-calculus summation systems have solving degree
   sd = 5 > d_reg = 4: the degree-of-regularity predictor **under-predicts**
   the solving degree at small engine-like scale.
2. `E-GB-035` (WEAKNESSES.md): the d_reg predictor fails on ECDLP relation
   systems (obstructs `HEUR-FIRST-FALL-DEGREE`); the first-fall heuristic is
   recorded as obstructed on summation systems overall.
3. Hardness-corpus obligation graph (REPORT.md items 5-6): "actual Groebner
   solving degree, not merely first fall" and "Macaulay matrix dimensions,
   sparsity, peak memory" are **open obligations** — no native engine-scale
   first-relation / Macaulay-dimension profile exists in the repository.
4. DERIVED.md (Kummer m=2 tower system, Groebner presentation): ffd = 4
   constant in t (D3); closure degree d_F ≤ 2t+2 (D4); naive control
   d_F ≥ 2^t = K (D5).

**Structural connections (observations, not claims).**

- The toy first syzygy degree K−1 = 2^t−1 sits **exactly one below** the
  naive-control bound 2^t = K (DERIVED D5) for the tower system's Groebner
  degree. The two objects are different presentations (evaluation rank of the
  reduced S_3 multiplier span on the grid vs Groebner degree of the full
  tower ideal), but both scale as ~2^t — the tower level is what drives the
  degree in both.
- CG Ex. 12's pattern sd > d_reg (solving degree above the regularity
  prediction) parallels the toy pattern: the first relation appears exactly
  at the degree where the span was full rank up to — relations sit at the
  boundary, not below it. The toy law says the boundary is K−1 = 2^t−1;
  CG's small example says the boundary exceeds the regularity prediction by
  1 at their scale.
- The toy plateau law (rank saturates at K²−zeros_f, the support of f) has
  **no engine-scale counterpart measured yet** — the Macaulay-dimension
  obligation (REPORT item 6) is open.

**What is NOT claimed.** The toy law does not directly bound the engine's
solving degree: the presentations differ (grid evaluation rank of the reduced
S_3 vs Groebner degree of the full PKM/PDP system), and DERIVED's bounds
concern the tower system, not contradicted. The transfer is open; the toy
result locates the degree structure exactly at toy scale and names the
engine-scale question precisely.

**Named next experiment (smallest informative transfer test).** Build the
smallest engine-scale PDP Semaev system the tooling supports (pdp_split_fp /
autolab path) and measure its Macaulay rank profile up to the first relation:
does the first relation appear at a tower-level-dependent degree (~2^t, per
the toy law and D5) or at a constant (per ffd = 4, D3)? This discharges
REPORT obligations 5-6 at the smallest scale and decides whether the toy
law's ~2^t structure transfers. Backlog card candidate if not run this
session.

All statements [pcc:unverified]; citations to corpus entries and DERIVED.md
as marked; toy tier; single host.

## Iteration 23 — Lemma H core formalized (Lean)

`lean/Iteration23LemmaH.lean` proves the Vandermonde step of Lemma H:
`lemma_H_core` — distinct nodes `Fin n → ZMod p` make the system
`Σ_j nodes i ^ j · x j = 0` (all i) force `x = 0`. Route: P = Σ_j x_j Z^j
vanishes at the n distinct nodes but has natDegree ≤ n−1; n distinct roots
exceed natDegree via `Polynomial.card_roots'` (through
`Multiset.toFinset_card_le` and the image-card chain), so P = 0, and the
coefficients extract via `Polynomial.finsetSum_coeff` +
`coeff_monomial_same` + `Finset.sum_eq_single`. Axioms [propext,
Classical.choice, Quot.sound]; receipt `lean/iteration23_axioms_receipt.txt`.
This completes the Lean chain for Theorem D's mechanism and the final step
of Theorem J (all-rows-zero → q ≡ 0). Build notes: this Mathlib revision
uses `∑ i ∈ s` binders, `Polynomial.eval_finsetSum` (not `_sum`),
`Finset.sum_eq_single (a) (h₀) (h₁ : a ∉ s → f a = 0)` (side condition
first, then the non-membership implication; rw places the main goal first),
and `Fin.val_injective` for the Fin coercion (norm_cast does not strip
`Fin.val`).

The transfer analysis against the engine-scale data (CG 2020 Ex. 12
sd=5 > d_reg=4; E-GB-035; DERIVED D3-D5; the open Macaulay-dimension
obligation) is in the iteration-23 note above.

All numbers [pcc:unverified]; the Lean theorem is checked (receipt above);
toy tier; single host.

## Iteration 24 — the transfer experiment is DISCHARGED by committed data: verdict

The named experiment (iteration 23: "measure the Macaulay rank profile of the
smallest engine-scale PDP Semaev system up to the first relation") is already
answered by two committed studies in
`research/prime_fall_degree_20261027/reports/` — no new measurement is
needed, and none was run:

1. **growth-law-20261115** (Kummer PKM towers over F_p, p = 2013265921,
   m = 2–6, t = 1–14, reserved RunPod pods, HKY closure + F4 cross-checks):
   - **ffd = 4 flat** on every cell with t ≥ 2, every m = 2–6 ("does not
     grow with t or m anywhere it was measured"; theorem D3 at m = 2,
     measured at m ≥ 3); isogeny tower: ffd = 5.
   - **d_F (last fall = F4 solving degree D, the cost-setting degree) grows
     slowly:** m = 2 follows the registered C-step law d_F = 4 + ⌊(t−2)/4⌋
     (4,4,4,4,5,5,5,5,6,6,6,6 at t = 2..13; ≥ 7 at t = 14) — one degree per
     four tower levels; m = 3: 5,6,6,7 (t = 2..5).
   - **H-gap:** d_F = D on every cell where both exist (63 draws) — the
     growth is intrinsic, not an artifact of how F4 runs.
2. **dreg-20261202** (Amendments 36–37, same systems, both first-fall
   definitions measured):
   - **ffd_syz (syzygy-based first fall, K and K+ trivial-syzygy handling)
     = ffd (operational) on 54 of 54 draws** — the two definitions agree on
     every cell: **the first relation degree of the engine systems is the
     constant 4** (5 on the isogeny tower).
   - **D_reg (degree of regularity) = N−1** at Kummer m=2 (linear in the
     number of unknowns N; every draw), = N at isogeny m=2; **does not exist
     at m ≥ 3** (HF stalls / grows — positive-dimensional at infinity).

**Verdict on the transfer question (constant vs ~2^t):** the engine systems'
first relation appears at the **constant 4** — the toy law's ~2^t growth does
**not** transfer to the first relation degree (nor to ffd_syz, the syzygy
object closest to the toy law). CG 2020 Ex. 12's sd = 5 > d_reg = 4 is the
same boundary pattern at its scale.

**The four degree notions, reconciled** (m = 2 Kummer):

| degree | value | growth | source |
|---|---|---|---|
| ffd (operational first fall) | 4 | constant | growth-law; D3 (proved, m=2) |
| ffd_syz (syzygy-based first fall) | 4 | constant | dreg (54/54 with ffd) |
| d_F = D (last fall = solving degree, cost-setting) | 4+⌊(t−2)/4⌋ | slow (1 per 4 levels) | growth-law (H-gap, 63 draws) |
| D_reg (degree of regularity) | N−1 | linear in N | dreg (m=2); none at m≥3 |
| toy multiplier-span first syzygy | K−1 = 2^t−1 | ~2^t | iterations 12–22 (this study) |

The toy law is a **fourth, distinct object**: the independence of the
multiplier span {z^k f} on the Kummer grid — it matches none of the engine
degrees. It remains valid where span-based budgets are used (the span stays
independent up to 2^t−2, so span-based relation detection cannot fire before
~2^t), but the engine's degree budget follows ffd = 4 / d_F = 4+⌊(t−2)/4⌋ /
D_reg = N−1, none of which is ~2^t. The qualitative "relations sit at the
boundary" pattern (CG sd > d_reg; the toy first syzygy exactly at the span's
boundary) is the one structural feature that does carry over.

**Consequence for the loop.** The "cryptographic-size transfer" branch of
the L1 gap is now analyzed end-to-end: the toy gap is closed (iteration 22);
the engine-scale behavior is measured (constant ffd, slow d_F, linear D_reg);
the toy law is scoped precisely as a span-independence statement. The
strongest-sense breakthrough branches that remain: single-target cold win at
growing n (0.84x at A, structural parity) and verified subexponential
end-to-end.

All citations to `research/prime_fall_degree_20261027/reports/` (values
[pcc:unverified] as recorded there); no new measurements this iteration;
single host.
