# NOTES.md — the reduced S₃ normalization for the Kummer m=2 tower over F₁₇

Study: `research/s3_reduced_normalization_20261210/` (OpenCode, 2026-12-10,
branch `research/s3-reduced-normalization-20261210`, PR #7636 merged
ACTIVE-only + this work PR). Fixes the S₃ measurement of PR #7622
(`research/l1_a4_20261209/toy_macaulay_tower.py`, lane branch
`research/iteration-10-20261209`), tracking gap card
`research/notes/ecdlp-general/RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md` §7 item 1
(A4/H_T). All numbers `[pcc:unverified]`; toy tier.

## 1. The exact object measured by PR #7622

`toy_macaulay_tower.py` (run with seed 20261210) measures, per
t ∈ {2,3,4}, K = 2^t:

- curve: short Weierstrass y² = x³ + ax + b over F₁₇ with a, b ∈ {1,…,16}
  (both nonzero) and 4a³ + 27b² ≢ 0 (smooth);
- grid: μ_K × μ_K with μ_K = {z ∈ F₁₇* : z^K = 1} (K² points; z₁ outer,
  z₂ inner), K ∈ {4, 8, 16};
- x₃ = xR fixed (a random curve point's x-coordinate), x₁ = z₁, x₂ = z₂;
- the measured polynomial f(z₁, z₂) = f_elim(z₁, z₂, xR, a, b) with
  f_elim(x₁,x₂,x₃) = [(x₃+x₁+x₂)(x₂−x₁)² − (u₁+u₂)]² − 4u₁u₂,
  u_i = x_i³ + a x_i + b;
- for each degree D: the rank over F₁₇ of the evaluations on the grid of
  { z₁^e₁ z₂^e₂ · f : 0 ≤ e₁, e₂, e₁ + e₂ ≤ D } (exponents act mod K on
  the grid, since z^K = 1 there) in the K²-dimensional function space
  F_p[z₁,z₂]/(z₁^K−1, z₂^K−1) ≅ F_p^{μ_K²} (DERIVED.md D1–D2);
- D_sol := first D with rank = K² (the script's threshold).

The frozen instances (extracted by replaying the script's RNG; pinned by
reproducing its published curves exactly — `measure.rs` test
`frozen_curve_reproduces_published_table`):

| t | K | a | b | xR | 3xR²+a (D3 hypothesis) |
|---|---|-----|-----|----|------------------------|
| 2 | 4 | 10 | 16 | 9 | 15 (holds) |
| 3 | 8 | 5 | 14 | 2 | 0 (FAILS: det M = −2(3xR²+a) = 0) |
| 4 | 16 | 12 | 5 | 3 | 5 (holds) |

## 2. Derivation of the reduced S₃ (verified, not assumed)

For a line y = mx + c substituted into y² = x³ + ax + b:

    x³ − m²x² + (a − 2mc)x + (b − c²) = 0,

whose roots are the x-coordinates of the (up to three) intersection points.
P₁ + P₂ + P₃ = O with all P_i affine and the line non-vertical means the
three points are collinear (chord or tangent), so x₁, x₂, x₃ are the roots
and Vieta gives

    e₁ = x₁+x₂+x₃ = m²,   e₂ = Σ xᵢxⱼ = a − 2mc,   e₃ = x₁x₂x₃ = c² − b.

Eliminating m, c: from e₂, 2mc = a − e₂; from e₃, c² = e₃ + b; and m² = e₁.
Squaring the first relation, (2mc)² = 4m²c² yields the single consistency
condition

    **(a − e₂)² = 4·e₁·(e₃ + b)**,

i.e. the x-only reduced S₃

    **f_red(x₁,x₂,x₃) = (a − e₂)² − 4·e₁·(e₃ + b)**

is the elimination resultant. Degree bookkeeping: (a−e₂)² has total degree 4
and degree 2 in each variable; 4e₁(e₃+b) likewise. With x₃ = xR fixed this
is bidegree (2,2) in (x₁, x₂) — exactly the "bidegree (2,2) curve, genus 1"
of DERIVED.md D8, and in the Kummer tower normal form (y_j = z^{2^j}, degree
= popcount) it reduces to degree ≤ 2 as D3's f = f₂ + f_{≤1} describes
(det M = −2g⁶(3xR²+a), g = 1 here).

Conversely, over F̄_p, f_red(x₁,x₂,x₃) = 0 gives m = √e₁ and c = (a−e₂)/(2m)
(with the degenerate loci e₁ = 0, x₁ = x₂ handled separately, §4), and then
the line y = mx + c meets the curve at points with x-coordinates x₁, x₂, x₃
and y-coordinates mxᵢ + c = ±√u_i: **some sign choice (±y_i) is collinear,
hence realizable as P₁ + P₂ + P₃ = O**. This is the sign/branch convention
used throughout: f_red lives in the x-coordinates only and detects
*realizability* (existence of a consistent sign choice), not a fixed sign
pattern.

## 3. The exact relation to f_elim: f_elim = (x₂−x₁)² · f_red

Algebraically (hand-checked, then verified exhaustively in Rust over all
17³ triples × four curves — `s3.rs` tests
`identity_f_elim_equals_diag_sq_times_f_red_exhaustive` and
`identity_g_factor_equals_f_red_exhaustive`):

    f_elim = e₁²s⁴ − 2e₁s²(u₁+u₂) + (u₁−u₂)²,   s = x₂−x₁,
    (u₁−u₂)² = s²·Q²,                            Q = x₁²+x₁x₂+x₂²+a,
    ⇒ f_elim = s²·[e₁²s² − 2e₁(u₁+u₂) + Q²] = (x₂−x₁)² · f_red,

with the bracket equal to f_red exactly (c = 1, verified pointwise on 400
samples per instance and exhaustively as G ≡ f_red).

**Consequences.**

- The "extra components beyond the reduced S₃" that PR #7622's caveat
  suspected are *exactly the double diagonal* x₁ = x₂: f_elim vanishes
  identically there (lhs = −2u(x), so f_elim = 4u² − 4u² = 0), while f_red
  does not. Off the diagonal the two polynomials have the same zero set.
- The lane branch's iteration-13 note ("f_elim is the x-only S₃; the caveat
  is withdrawn") is right about the zero set off the diagonal but wrong to
  withdraw the caveat for the rank measurement: the diagonal component is
  *present in the polynomial*, it contributes K grid zeros (the diagonal
  μ_K ⊂ grid), and those zeros cap the evaluation rank of {z^k·f_elim} at
  K² − K < K² — the script's own threshold (rank = K²) is unreachable for
  f_elim at every t, before any rank-bug is considered.
- Therefore the reduced system to re-measure is f_red itself, on the same
  grid, same instances, same threshold (RESULTS.md).

## 4. Zero-test convention and the quadratic structure in x₃

Convention (documented per the task): f_red = 0 says SOME sign choice is
collinear. Valid triples are generated with signs consistent by
construction: sample affine P₁, P₂ ∈ E(F₁₇) (the script's point set), set
P₃ = −(P₁+P₂) via the crate's own group law (`curve.rs`), and test
f_red(x₁,x₂,x₃) = 0 on the exact recorded coordinates. Pairs with
P₁+P₂ = O (vertical line, P₃ = O) are skipped and counted. No sign
ambiguity remains: the group law picks the collinear representative.

For x₁ ≠ x₂, f_red(x₁, x₂, ·) is a genuine quadratic in x₃ with leading
coefficient (x₁−x₂)² ≠ 0 (`s3.rs::f_red_quadratic_in_x3`, verified against
direct evaluation exhaustively):

    f_red = (x₁−x₂)²·x₃² + [−2(x₁+x₂)(a+x₁x₂) − 4b]·x₃ + [(a−x₁x₂)² − 4(x₁+x₂)b].

Its root set (computed from the coefficients, not from evaluating f_red) is
exactly the realizable set {x(P₁+P₂), x(P₁−P₂)} for any lifts — verified
against the group law on every invalid sample that has lifts in F₁₇
(`zerotest.rs`: realizable ⊆ roots on all samples, equality whenever both
sets have two elements; 27/29/18 lift-bearing samples per instance). This
gives the invalid triples without circularity: choose x₃ off the root set ⇒
f_red ≠ 0 by the algebra, not by evaluation.

## 5. Why the naive candidate e₂ − a failed

From Vieta for a collinear triple on y = mx + c: e₂ = a − 2mc, hence

    **e₂ − a = −2mc**   (verified on every sampled valid triple; `main.rs`
    asserts it and classifies every zero).

The naive candidate vanishes exactly when m = 0 (horizontal line) or c = 0
(line through the origin) — a strict minority of collinear triples. Counts
on 220 sampled valid triples per instance (`receipts/zero_test.json`):

| instance | naive zeros | horizontal (m=0) | through origin (c=0) | other (mc≠0) |
|----------|------------|------------------|----------------------|--------------|
| t=2 (a=10,b=16) | 12 | 12 | 0 | 0 |
| t=3 (a=5,b=14)  | 32 | 12 | 20 | 0 |
| t=4 (a=12,b=5)  | 40 | 21 | 19 | 0 |

Zero "other" cases in every instance: the failure of e₂ − a is fully
explained by the dropped −2mc term, not by a sign or curve-model subtlety.
(The lane's iteration-13 note attributes the candidate to "a different
curve model's normalization, misremembered"; the −2mc reading is the precise
algebraic content of that failure on this model. On b = 0 curves it fails
too — iteration 13 measured 217/287 nonzero at a=2, b=0 — consistent with
e₂−a = −2mc having nothing to do with b.)

## 6. The rank bug in `rank_upto` (frozen measurement, part 2)

The frozen `rank_upto` does incremental elimination: for each new row, one
pass subtracting multiples of the existing basis rows at their `argmax`
positions, accepting any row that survives, normalizing at the first nonzero
coordinate, and clearing that column only in *later* basis rows. Two defects:

1. the reduction pivot (`argmax(basis[b])`) need not be the row's structural
   pivot, and the basis is never kept in reduced row echelon form;
2. a single pass therefore does not fully reduce a row against the span —
   rows already in the span survive the pass and are falsely counted.

Concrete overcount, pinned by `rank.rs::buggy_overcounts_a_dependent_row`:
rows (1,1,0,0), (1,2,16,0), (1,2,16,0) have true rank 2; the frozen
algorithm returns 3 (the dependent row reduces to (0,2,15,0) ≠ 0 because
basis row 1's argmax sits at column 2, not its pivot column 1).

The overcount appears exactly in the saturation region, which is where the
published D_sol values live. Correct full-RREF rank (this crate,
`rank.rs::correct_rank`, cross-checked by an incremental builder against
independent per-D RREF):

| t | frozen curve (buggy) | correct curve | divergence |
|---|----------------------|---------------|------------|
| 2 | 3,6,10,15,**16**,… | 3,6,9,11,**12**,12,… | from D=3; frozen hits K²=16, true max is 12 |
| 3 | 3,6,10,15,21,28,36,**45**,55,**64**,… | 3,6,10,15,21,28,35,41,46,49,50,50 | from D=7; frozen hits K²=64, true max is 50 |
| 4 | 3,6,10,15,21,28,36,45,55,66,78,91 | same through D=12 | diverges later; true max is 226 |

So the published D_sol = 5 (t=2) and 10 (t=3) are pure artifacts; even
t=4's ">12" survives only trivially (rank(12) = 91 < 256 under both
algorithms, and the true saturation is at D = 27–28).

## 7. Consistency of the reduced system on the grids (D1)

DERIVED.md D1: the m=2 system is inconsistent iff f has no zero on the grid
iff f is a unit of R. Measured zero sets (`receipts/remeasurement.json`):

| t | f_red zeros on grid | f_elim zeros | f_elim diagonal zeros |
|---|---------------------|--------------|-----------------------|
| 2 | **0** (unit ⇒ inconsistent system, D_sol exists) | 4 | 4 |
| 3 | **6** (realizable pairs, e.g. (2,13) with xR=2) | 14 | 8 |
| 4 | **14** | 30 | 16 |

f_elim zeros = diagonal ∪ f_red zeros, verified per instance. At t=3,4 the
reduced system is *consistent*: xR is decomposable as x(P₁+P₂) with
x₁,x₂ ∈ μ_K, so no certificate of 1 ∈ (f_red) exists and the rank never
reaches K². (DERIVED.md D2's "no zero on the grid" measured check holds on
*its* draws — larger p — but not on these p=17 instances; the p=17 grid is
dense relative to the curve, so grid zeros are common.)

## 8. Sources checked

- `pr/iter10:research/l1_a4_20261209/A4-START.md` (gap statement, iteration
  12 table, iteration 13 normalization claim) — read from the fetched lane
  branch `refs/heads/research/iteration-10-20261209` (head 249d58ed04).
- `pr/iter10:research/l1_a4_20261209/toy_macaulay_tower.py` — the exact
  measured object; run unmodified in a scratch dir to confirm the published
  table.
- `research/notes/ecdlp-general/RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md` §7.1
  (gap card A4/H_T); `research/prime_fall_degree_20261027/DERIVED.md`
  D1–D10 (tower quotient, Kummer normal form, ffd=4, d_F ≤ 2t+2, naive
  control, bidegree (2,2) statement).
- PR #7622 body (frozen caveat and D_sol table).
- KB (research-kb): `kb_status` revision d47bbc4827ae4884b5df841f6110b2f2,
  last_refresh 2026-11-20 (predates the December lane notes, which were read
  directly from the branch). Queries: "summation polynomial S3 normalization
  short Weierstrass" (top hit `source:3d136dbf…`,
  crypto-autoresearcher:experiments/EXP-SDEG-8dfcf9/specification.yaml,
  citing Semaev 2015 §2 eq (1) for the short-Weierstrass S₃, char ≥ 5 —
  consistent with the derivation above); "Kummer tower degree of regularity
  solving degree D_sol growth" (hits: the gap card itself,
  `crypto:research/notes/ecdlp-general/RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md`,
  and `crypto:papers/ecdlp-index-calculus-treatise/sections/falldegree.tex`).
  No competing S₃ normalization found in the KB; nothing in the plan changed
  beyond the citations.
- Literature (background, not re-derived here): Semaev's summation
  polynomials (Semaev 2004/2015) and Frese's thesis for the classical S₃ of
  the short Weierstrass model; the derivation in §2 is self-contained.
