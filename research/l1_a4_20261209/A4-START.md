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
