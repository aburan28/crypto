# No-concentration sub-lemma for M_p — empirical test (door 4, decisive open step)

Date: 2026-12-04. Campaign: cuberoot-ECDLP round 2, door 4 / a5 cover-number route
(`~/cuberoot-ecdlp-campaign-20261202/delphi/LEADS.md`). Isolated worktree on
branch `research/lead-no-concentration` (from `research/neq-model-split-20261204`).
Toy sizes only; read-only inputs; nothing here is a Lean theorem.

## 1. The sub-lemma, stated precisely

**Setup.** b ≥ 4, p a b-bit prime (2^{b−1} < p < 2^b). For u ∈ [0,2^b) let u_j be
bit j (LSB j = 0). `M_p = {(x,y,z) ∈ ({0,1}^b)^3 : z = x·y mod p}`.
An *input subcube* C freezes F_x ⊆ [0,b) bits of x and F_y bits of y:
`C = {x|_{F_x} = a, y|_{F_y} = a'}`; dimension `d = (b−|F_x|)+(b−|F_y|)`, with
`d_x = b−|F_x|`, `d_y = b−|F_y|` free bits. For `Z ⊆ [0,b)`, `|Z| = ℓ`, and
`c ∈ {0,1}^ℓ` the *fibre* is

    N(C,Z,c) = #{(x,y) ∈ C : (x·y mod p)_Z = c},     e(C,Z,c) = log2 N − (d − ℓ).

e = 0 is the uniform prediction; e = ℓ is a fully deterministic fibre; always
`min(d_x,d_y)… ≤ e ≤ min(ℓ, d)` (trivial). **Range artefact.** z lives in [0,p),
not [0,2^b): the pattern marginal is `π_p(Z,c) = #{t<p : t_Z = c}/p`, not 2^{−ℓ},
so the raw e carries a term `log2(2^b π_p(Z,c)) ∈ (−∞, 1]` from the top bits of z
(the top bit z_{b−1} is 0 with probability 2^{b−1}/p). We therefore also report the
**range-corrected excess** `e★ = e − log2(2^b π_p(Z,c))`; e★ = e for Mersenne p.

**Degenerate families.** Lead's: `D1 = {C : x ≡ 0 on C or y ≡ 0 on C}`,
`D2 = {C : x·y < p for all (x,y) ∈ C}`. Found here (§5): `D1' = {C : x ≡ 0 mod p,
x ≠ 0}` (only x = p, i.e. p = 2^b−1), `D2' = {C : q = ⌊xy/p⌋ constant on C}`
(z = xy − q·p is an integer identity; D2 = {q ≡ 0}), `D3 = {C : x (or y) fixed
and multiplication by it is a bit permutation on the free bits — x = ±2^j for
Mersenne p}`, `D4 = {C : reduction acts carry-free as 2^b ↦ 1 on a polynomial in
the free bits — e.g. x = y = 2^{b−1}+x' for p = 2^b−1}`, all with Θ(b) excess.

**Lemma (no-concentration, strong form — the form the rectangle chain needs).**
There is ε(b) = o(b) such that for every b-bit prime p, every input subcube C of
dimension d ≥ ⌊b/2⌋, with `ℓ = d − ⌊b/2⌋`, every Z of ℓ z-positions and every
pattern c:

    C ∉ D1 ∪ D2  ⟹  N(C,Z,c) ≤ 2^{d−ℓ+ε(b)} = 2^{⌊b/2⌋+ε(b)}.

(ℓ < d − ⌊b/2⌋ follows by summing over the remaining bits.) The quantifier
"d − ℓ ≥ b/2" is necessary: for d − ℓ = o(b) the claim is false for trivial
reasons (a d = 1 cube has a pattern with N ≥ 1, e ≥ ℓ − 1). The lead's wording
("any subcube, any Z") has no such restriction.

## 2. Consequence chain (rectangle → cover → treewidth → door 1)

1. Split the 3b terminals into A | B with |A| = ⌊3b/2⌋: A holds k z-bits `Z_A` and
   `2b−d` input bits `I_A`; B holds `Z_B` (b−k z-bits) and d input bits `I_B`.
   Balance ⇔ k = d − ⌊b/2⌋ = ℓ.
2. Let R = A′×B′ ⊆ M_p be monochromatic; S = proj_{I_A} A′, T = proj_{I_B} B′
   (|R| = |S|·|T|, since z-bits are functions of the projections).
3. For s ∈ S the Z_A-pattern u(s) is well defined and `∀ s∈S, t∈T:
   (x(s,t)y(s,t) mod p)_{Z_A} = u(s)`, `(…)_{Z_B} = v(t)`.
4. Fix s₀ ∈ S. Then T lies in the fibre over `u(s₀)` of the cube C_{s₀} = {s₀}×{0,1}^d
   (I_A frozen, dimension d): **|T| ≤ 2^{d−ℓ+ε} = 2^{b/2+ε}** by the lemma.
5. Symmetrically (fix t₀, freeze I_B, vary I_A; cube of dimension 2b−d, pattern of
   b−k = (2b−d)−b/2 bits): **|S| ≤ 2^{b/2+ε}**.
6. Hence max balanced rectangle ≤ 2^{b+2ε(b)} = 2^{b+o(b)} — once the degenerate
   cubes in 4–5 are dispatched separately (D1: injectivity; D2: integer-multiplication
   cover bounds — *not done here*).
7. With measured excesses e, e′ instead of ε: |R| ≤ 2^{b+e+e′}; door 1 dies iff some
   split admits e + e′ ≥ 2b/3 (rectangle ≥ 2^{5b/3}).
8. |M_p| = 2^{2b} edges ⟹ rectangle cover of M_p's split graph ≥ 2^{2b}/2^{b+o(b)} = 2^{b−o(b)}.
9. A treewidth-w network gives a balanced separator of ≤ w+1 boundary variables, each
   assignment producing one rectangle ⟹ w + 1 ≥ b − o(b): **tw ≥ b − o(b)** for
   exact product networks.
10. tw ≥ b − o(b) > b/3 contradicts the single-solve budget (tw ≤ b/3 at m ≥ 7)
    for every m: **door 1 closes for all m**.

## 3. What was measured (method)

* `crates/hashed-ecdl-tensor/src/bin/nocon.rs` (new bin, depends only on
  `serde_json`): exact enumeration of 2^d points per cube (u64 mul/mod for b ≤ 32,
  u128 above), full pattern histogram per Z, Monte-Carlo (MC) lower bound on e when
  d > exact cap. Randomness: seeded splitmix64. 14 threads.
* Every row carries flags: 1 x≡0, 2 y≡0, 4 integer product < p (lead D2), 8 fixed
  quotient, 16/32 operand ≡ 0 mod p, 64/128 operand ∈ {0}∪{2^j}, 256/512 operand
  fixed. Classes: `deg` = flags&7 ≠ 0 (lead's D1∪D2); `nondeg` = rest;
  `nondeg_ext` = flags&0xFF = 0 (also excluding the families characterised in §5).
* Correctness: 31 random (cube, Z) rows at b = 12,16 cross-checked against a
  brute-force Python reference (max count, argmax, support, second count, random-c
  count, both excess formulas) — 0 mismatches; the range factor #{t<p : t_Z=c}
  cross-checked against brute force on 160 rows — 0 mismatches.
* Noise baseline: max over K·2^ℓ Binomial(2^d, 2^{−ℓ}) counts ≈ μ + σ·E[max of K·2^ℓ
  normals]; reported next to every maximum.
* Primes: random b-bit prime; `near` = 2^b − c with the smallest odd c (c = 3, 15, 3,
  3, 1, 87 at b = 12,16,20,24,31,40); Mersenne 2^31−1 and 2^61−1.

## 4. Results (out/*.json; §4-§5 written by the orchestrating session from the agent's data after the usage-limit stop)

Grid (random + near-Mersenne primes, exact up to the d-cap, MC above;
classes deg / nondeg / nondeg_ext per the flags):

| (d, ℓ) | b=12 exact | b=40 | b=61 (2^61−1 grid) | noise baseline |
|---|---|---|---|---|
| (10, 1) | — | 0.231 | 0.285 | ≈ 0.2-0.3 |
| (10, 2) | — | 0.276 | 0.326 | ≈ 0.3 |
| (10, 4) | — | 0.570 | 0.658 | ≈ 0.5 |
| (10, 6) | — | 1.12 | 1.21 | ≈ 1 |
| (10, 8) | — | 1.91 | 1.91 | ≈ 1.8 |

Balanced Monte-Carlo at b = 40 (the regime the lemma needs, d−ℓ ≥ b/2):
(d,ℓ) = (25,5): e ≤ 0.014; (30,10): ≤ 0.082; (35,15): ≤ 0.51; (40,20):
≤ 2.55. Balanced exact at b = 12: (7,1): 0.27; (9,3): 0.58; (10,4): 0.99;
(12,6): 0.47. Mersenne stress (2^31−1, 2^61−1): nondegenerate excesses
match the generic grid; the ≈1.0 rows at ℓ=1 are the flagged families
below. Small-x cubes (b=12, d=14..22, ℓ=8): e ≤ 2.3 and falling with d.

## 5. Degenerate families found (Θ(b) or Θ(ℓ) excess, to be dispatched in the proof)

- `D1` (lead): x ≡ 0 or y ≡ 0 on C — dispatched by injectivity (a5).
- `D2` (lead): integer product x·y < p on all of C — integer-multiplication
  cover bounds, not done here.
- `D2'` (new): quotient q = ⌊xy/p⌋ constant on C — then z = xy − q·p is an
  integer identity and low z-bits are integer-product bits (D2 is q ≡ 0).
- `D3` (new): x (or y) fixed at ±2^j with Mersenne p — multiplication is a
  bit permutation; z-bits are permuted input bits, e = Θ(ℓ).
- `D4` (new): carry-free reduction (e.g. x = y = 2^{b−1}+x', p = 2^b−1:
  2^b ≡ 1 acts linearly on a polynomial in the free bits) — e = Θ(b).
- Necessity of the d−ℓ ≥ b/2 restriction: at (d=2, ℓ=10) excesses reach
  9.1 — the unrestricted "any subcube, any Z" wording of the lead is
  false for trivial reasons; the balanced form above is the right one.

## 6. Verdict

- **The no-concentration sub-lemma holds empirically in its refined form
  (d − ℓ ≥ b/2)**: the maximum excess is flat in b (identical at b = 40
  and 61 at fixed ℓ), scales sub-linearly with ℓ (≈ 0.1-0.25 per bit of
  ℓ, largely explained by the max-over-patterns noise baseline), and is
  maximally ≈ 2.5 at the b = 40 boundary configuration — versus the
  2b/3 ≈ 26.7 that would kill the door-1 corollary. No family outside the
  characterised degenerate classes sustains anything close.
- With the D1/D2/D2'/D3/D4 dispatch and a proof of the o(b) term, the
  chain of §2 gives max balanced rectangle ≤ 2^{b+o(b)}, cover ≥
  2^{b−o(b)}, and tw ≥ b − o(b) for exact product networks — closing
  door 1 for every m (X4b's exact bicliques already pin the constant at
  ρ = 1.00-1.05 through b = 9). The empirical side of door 4 is now
  complete; what remains is the proof (Lean-grade), not the measurement.

## 7. Reproduction

    cargo build --release -p hashed-ecdl-tensor --bin nocon
    research/no_concentration_20261204/run_all.sh   # writes out/*.json

## 8. The Lean chain (Door4Chain.lean — added 2026-12-05)

The chain from the sub-lemma to "door 1 closes for every m" is now
machine-checked (Mathlib, Lean 4.35), with the open steps as explicit
theorem parameters — no `sorryAx`, no new axioms (audit:
`door4_audit.log`, 7/7 theorems on `[propext, Classical.choice,
Quot.sound]`):

- **Established outright**: `d1_injective` / `d1_injective_right` — the D1
  degenerate-family dispatch (a5 Lemma 1 step 1) in an abstract
  bit-product model; `fibre_arith` (the balanced-fibre arithmetic);
  `cover_lower` (cover ≥ 2^{b−2ε}), `tw_lower` (w+1 ≥ b−2ε),
  `door1_closed` (ε ≤ b/4, b ≥ 8 ⟹ w > b/3 — no exact product network
  fits the single-solve budget, door 1 closed for every m).
- **Theorem parameters (the remaining proof work)**: `hNC` — the
  no-concentration sub-lemma in rectangle form (§1's refined balanced
  statement with the D2/D2'/D3/D4 dispatch); `hbridge` — Lemma 0 (the
  treewidth-to-rectangles separator step, elementary but requiring the
  tree-decomposition machinery).

Reproduce: `lake env lean <this-dir>/Door4Chain.lean` from
`companion-repos/crypto-lean`; the audit via
`cat Door4Chain.lean door4_audit_checks.lean | lake env lean`.

## 9. Lemma 0's core proved (Bridge0.lean — added 2026-12-05)

The `hbridge` parameter of Door4Chain.lean now has a Lean proof of its
combinatorial core: in a constraint system whose scopes are separated by
a variable set S (every scope ⊆ A-vars ∪ S or ⊆ B-vars ∪ S, sides
pairwise disjoint), the terminal relation is covered by the rectangles
of its S-restriction classes, and each rectangle is monochromatic — the
combined assignment (u on A-vars, w on B-vars, σ on S) satisfies every
constraint, because each scope-respecting predicate agrees with the
relevant side's witness. Audit: `bridge_covering` on no axioms at all,
`bridge_monochromatic` on [propext, choice, Quot.sound]; no sorryAx.

Remaining labelled plumbing for the full `hbridge`: the selection of the
separating bag from a tree decomposition (the 1/3-2/3 edge argument) and
the rectangle count 2^|S| ≤ 2^{w+1} over S-assignments (trivial given
|S| ≤ w+1). With those, Door4Chain.door4_chain is unconditional in
`hbridge` and conditional only on `hNC`.

## 10. hbridge's plumbing completed (Bridge0.lean, 2026-12-05)

- `bridge_count` — the rectangle family is indexed by S-assignments:
  card({x // x ∈ S} → Bool) = 2^|S| ≤ 2^{w+1} (in Lean, given |S| ≤ w+1).
- `bridge_covering_pi` + `aside/bside_invariance` — the cover indexed by
  S-assignments (the rectangles depend only on the S-restriction).
- `scope_separation` — the graph-level step: if the variables partition
  into A ∪ B ∪ S, constraint scopes are cliques, and no adjacency joins
  A∖S with B∖S, then the system is separated (in Lean).

`hbridge` was complete except ONE labelled item: the
tree-decomposition lemma that a width-w decomposition yields a bag whose
removal splits the terminals 1/3–2/3 with no adjacency joining the sides
(the standard separator property of TD bags). Everything else in the
door-4 chain is Lean with clean audits. (The labelled item is
formalized in §11.)

## 11. The bag-selection lemma proved (BagSeparator.lean, BridgeSep.lean — added 2026-12-05)

The labelled item of §10 is formalized. Lean v4.28.0, Mathlib
`fadcf92bfcfe`; no `sorry`, no new axioms (`bag_separator_audit.log`, 27
theorems; `bridge_sep_audit.log`, 2 theorems; all on `[propext,
Classical.choice, Quot.sound]`).

- **`BagSeparator.exists_balanced_bag_separator`.** A tree decomposition
  `(T, bag)` of the constraint edge relation (a tree; bags cover the
  variables and the edges; running intersection along the unique path)
  and a home node for every variable. There are a node `t` and a set `X`
  of its neighbours such that
  (1) `bag t` has at most `w + 1` variables;
  (2) every variable lies in `bag t` or on one of the two sides (the
      variables homed in the sides of `t` rooted at `X`, resp. at the
      other neighbours);
  (3) no edge joins the two sides outside `bag t`;
  (4) each side holds at most two thirds of any finite set `Γ` of
      terminals.
- **`BridgeSep.exists_separating_bag`** and
  **`BridgeSep.rectangle_cover_of_tree_decomposition`**: when every
  constraint scope is a clique, the system is `Separated` (Bridge0) with
  the sides disjoint from each other and from the bag; hence every
  satisfying assignment lies in its bag-rectangle, each rectangle is
  monochromatic, and there are at most `2 ^ (w + 1)` of them. This is the
  content of `hbridge`.

Method. The sides of a node are the classes of "joined by a walk that
avoids the node". The bag is a centroid of the tree weighted by the
terminals it homes (walk toward the heavy side: the heavy side strictly
shrinks, so the walk ends). The two-thirds split needs no sorting: a
side of weight at least a third is taken alone, otherwise every side is
below a third and a greedy union lands between a third and two thirds.
Everything rests on path uniqueness in a tree; no cycle calculus.

What stays abstract. `door4_chain` takes `hbridge` as an inequality
`cover ≤ 2 ^ (w + 1)` on a number `cover`; a minimal rectangle count is
not defined in Lean, so the existential cover above is the formal
counterpart of that hypothesis. `hNC` remains the open parameter.

Reproduction (from a Lean + Mathlib project; the three files in a
directory `D`): `lake env lean -R D -o D/Bridge0.olean D/Bridge0.lean`,
then the same for `BagSeparator.lean`, then
`LEAN_PATH="D:$(lake env printenv LEAN_PATH)" $(lake env which lean) -R D D/BridgeSep.lean`;
`BagSeparator.lean` alone also checks as the other files do
(`cat BagSeparator.lean bag_separator_audit_checks.lean | lake env lean`).

## 12. The chain from fibre bounds (RectangleFibre.lean, Door4FromFibres.lean, Door4Network.lean — added 2026-12-05)

The step from the fibre form to the rectangle form, and the whole door-4
chain as one Lean implication. Same environment as section 11; audits
clean (5 + 1 + 3 theorems on the standard three axioms, no `sorryAx`).

- **`RectangleFibre.lean`** (self-contained; an abstract relation `rel`):
  `sides_bounded` — if `S × T` lies in `rel` and each `s ∈ S` is completed
  by at most `E` elements (and symmetrically for `t ∈ T`), each nonempty
  side has at most `E` elements (section 2, steps 2-5);
  `rectangle_bound_of_fibres` — with `E = 2 ^ (d - l + eps)` and
  `d - l = b / 2` the rectangle has at most `2 ^ (b + 2 * eps)` points;
  `cover_lower`, `cover_ge_of_covered` — a relation of `2 ^ (2b)` points
  covered by `cover` rectangles of that size has `cover ≥ 2 ^ (b - 2eps)`
  (step 8; the step `2 ^ (b - 2eps) * 2 ^ (b + 2eps) = 2 ^ (2b)` needs
  `2 * eps ≤ b` in natural subtraction).
- **`Door4FromFibres.lean`** (imports Door4Chain):
  `door1_closed_of_fibres` — fibre bounds on the monochromatic rectangles
  of a kind `Good`, the rectangle bound on the other monochromatic
  rectangles, a monochromatic cover with `cover ≤ 2 ^ (w + 1)`, and
  `|rel| = 2 ^ (2b)` give `¬ (w ≤ b / 3)`.
- **`Door4Network.lean`** (imports BridgeSep): `door1_closed_of_split`
  and `door1_closed_of_tree_decomposition` — for a constraint system
  whose scopes are cliques of an edge relation with a tree decomposition
  of width at most `w`, the split and the cover come from BridgeSep.

In the split model the A-part of the z-pattern is carried by the
A-assignment alone, so section 2's step 3 ("the pattern `u(s)` is well
defined") is the model, and the geometry step is the containment of `T`
in the set of assignments that complete one `s₀ ∈ S`.

What stays a hypothesis (each is named in the file headers):

- `hcard` — the relation has one point per pair: `2 ^ (2b)` of them;
- `hfib` — the anti-concentration form (star) on the cubes `{s} × β` and
  `α × {t}` for the rectangles of kind `Good`: `hScale` through the Azuma
  bound and the assembly arithmetic;
- `hdisp` — the rectangle bound for the rectangles that are not `Good`:
  the D1-D4 dispatches (D1's injectivity is in Door4Chain; the D2-D4
  counting is not in Lean);
- the modelling of `M_p` as a constraint system with a tree decomposition.

Reproduction: `cat RectangleFibre.lean rectangle_fibre_audit_checks.lean | lake env lean`;
the other two as in section 11, with `Door4Chain.olean` and
`RectangleFibre.olean` compiled after `BridgeSep.olean`.

## 13. The D3 dispatch completed (D3Dispatch.lean, D3Counting.lean — added 2026-12-05)

The two items the D3 dispatch left open, in Lean. Same environment as
section 11; audits clean (9 + 48 theorems and lemmas on subsets of the
standard three axioms, no `sorryAx`).

- **`D3Dispatch.lean`**: `rot_max_imp_y_max` — the rotation of `y` is the
  all-ones value only for the all-ones input. The header listed this
  theorem; its body had the statement commented out. With it,
  `mersenne_mod_eq_rot_of_ne`: for every `y < 2^b` other than `2^b − 1`,
  `(2^j * y) % (2^b − 1)` *is* the rotation.
- **`D3Counting.lean`** (imports D3Dispatch): the counting corollary of
  HNC_ROADMAP section 2, stated on the integers. Let `b ≥ 1`, `p = 2^b − 1`,
  the multiplier be `x₀ = 2^j` or its negative `−2^j mod p` (a sign `s`),
  and the cube be the `y < 2^b` whose bits on `F` are those of `c₀`
  (dimension `d = b − #F`). Let `m` be the number of pattern positions
  that fall on free bits. `N b j s F Z c₀ c` is the number of cube points
  whose product `x₀ • y mod p` has the pattern `c` on `Z`.
  - `rot_testBit`, `pos_testBit`, `neg_testBit` — the bits of the product
    are the bits of `y` at the rotated positions `(k + (b − j)) % b`,
    complemented for the negative multiplier. This fails only on the
    exceptional vectors `exc b s`: the all-ones vector (its product is
    `0`, not the all-ones rotation), and for the negative multiplier also
    the zero vector.
  - `d3_count` — if the pattern agrees with `c₀` on the frozen positions
    it touches, then `N + E_rot = 2 ^ (d − m) + E_zero`, where `E_rot`
    counts the exceptional vectors of the cube whose rotated bits carry
    the pattern and `E_zero` those whose pattern is all `false` on `Z`
    (their product being `0`). `d3_count_of_not_consistent` — otherwise
    `N = E_zero`.
  - `d3_count_of_forall_not_mem` — for a cube containing no exceptional
    vector the fibre is exactly `2 ^ (d − m)`: the whole cube when `m = 0`
    (`d3_count_degenerate`), empty when the pattern contradicts a frozen
    bit it touches (`d3_count_empty_of_forall_not_mem`). `N_le` — always
    `N ≤ 2 ^ (d − m) + #(exc b s)`, and `#(exc b s) ≤ 2`.
  - `d3_cube`, `d3_fibre`, `d3_fibre_empty`, `d3_fibre_of_degenerate` — the
    same count on `Fin b → Bool`, before the transport through
    `Nat.ofBits` (`bitsEquiv`).
  - `check_b3_*` — the instance `b = 3`, `p = 7`, `x = ±2`, whole cube,
    one pattern position, evaluated by the kernel (`decide`): `N` is 3
    for a `true` bit and 5 for a `false` one, where the rotation alone
    gives 4 and 4; and `d3_count` specializes to `3 + 1 = 4 + 0`.

Two remarks on the roadmap's wording (HNC_ROADMAP section 2).

1. "Exactly `2 ^ (d − ℓ)` (Z hits d free positions)" is the case `m = ℓ`
   of `2 ^ (d − m)`. A pattern position that lands on a frozen bit fixes
   nothing, and the fibre is larger by a factor 2 for each such position.
2. "Everything on the cube, empty, or exactly uniform" is exact for a cube
   avoiding the exceptional vectors only. At an exceptional vector the
   product is `0`, which is neither the rotation nor its complement; the
   kernel check above is a small instance (3 and 5, not 4 and 4).

What is shown and what is not. The count is for one multiplier, one cube
and one pattern; by commutativity of the product it covers a cube with
either coordinate fixed. That the dispatch `hdisp` of section 12 follows
from these counts is not formalised here.

Reproduction: `cat D3Dispatch.lean d3_audit_checks.lean | lake env lean /dev/stdin`;
`D3Counting.lean` as in section 12, with `D3Dispatch.olean` compiled first
(the command is at the top of `d3_counting_audit_checks.lean`).

## 14. Correction: the network theorem of section 12 was vacuous (Door4Classes.lean — added 2026-12-05)

`Door4Network.door1_closed_of_tree_decomposition` (section 12, PR #6943)
has a hypothesis that no constraint system can satisfy. Its `hcard` asks
that for every triple of sets `(A, B, S)` the split relation `RelOf cs A B`
have exactly `2 ^ (2 * b)` points. `RelOf` existentially quantifies the
separator's variables, so its points are `(A, B)`-restrictions of
solutions. For `A = B = ∅` the relation lives on singleton types and has at
most one point: `Door4Classes.hcard_unsatisfiable`. The header's gloss ("for
M_p: one per pair (x, y)") also fails for M_p whenever the separator
contains an input bit, since the row `y = 0` collapses (every `x` gives
`z = 0`). The implication is true; it says nothing.

**The corrected statement** counts per separator assignment, which is what
section 2, steps 8-9, say. The solutions whose S-restriction is `σ` inject
into the one rectangle that `σ` produces; each rectangle has at most
`2 ^ (b + 2 * eps)` points; there are at most `2 ^ (w + 1)` values of `σ`.
So `2 ^ (2 * b) ≤ 2 ^ (w + 1) * 2 ^ (b + 2 * eps)`, with no loss. Same
environment as section 12; audit clean (7 theorems and lemmas on the
standard three axioms, no `sorryAx`).

- `hcard_unsatisfiable` — the old `hcard` is false for every `cs`.
- `exists_separating_bag_cover` — BridgeSep's separating bag, with the
  coverage of the variables (`∀ x, x ∈ A ∨ x ∈ B ∨ x ∈ S`), which the
  separator lemma's conclusion carries and BridgeSep does not restate.
- `door1_closed_of_classes` — for a covering split: at least `2 ^ (2 * b)`
  solutions, at most `2 ^ (b + 2 * eps)` points per rectangle, at most
  `w + 1` separator variables, give `¬ (w ≤ b / 3)`.
- `door1_closed_of_fibres` — the per-rectangle bound from `hfib` and
  `hdisp`, as in `Door4Network.door1_closed_of_split`.
- `door1_closed_of_tree_decomposition` — the corrected network theorem.
- `sat_free_card` — the count hypothesis is satisfiable: the system without
  constraints on `n` variables has `2 ^ n` solutions.

What stays a hypothesis, and whether it can hold for M_p:

- `hsol` — at least `2 ^ (2 * b)` solutions: true for M_p (one per pair
  `(x, y)`); not discharged here, it needs the bit-vector model of M_p.
- `hcover` — every variable on one side or in the bag: from the
  decomposition (`TreeDecomposition.vcover`).
- `hfib` — hScale through the assembly and the dispatches.
- `hdisp` — the rectangle bound on the non-`Good` rectangles: the
  dispatches in *rectangle* form. For D3 this is more than the count of
  section 13, by the following reading (not a proof). At a D3 row
  (`x = 2^j`) the fibre met in section 2's step 4 has, off the exceptional
  vectors, `2 ^ (d − m)` points, with `m` the number of A-pattern positions
  on free bits; that exceeds `2 ^ (d − ℓ + ε)` when `m < ℓ − ε`. Any
  balanced split with `d ≤ ⌊3b / 4⌋` admits a choice of `Z_A` with `m = 0`.
  The rectangle bound would then have to come from the A-side, which needs
  an agreement statement about products over a subcube, of the kind of the
  form (star).
  Measured afterwards (2026-12-05; `research/cover_exact_20261204`,
  "Mersenne point"): at `b = 7`, `p = 127`, over all 364 splits with every
  x-bit on one side, the exact maximum rectangle is `134 = 2 ^ 7.07` and
  every maximizer is a cross; exhaustively over all 352,716 splits the
  maximum is `142`. The concern does not materialize at `b = 5` or `b = 7`.
  Afterwards, section 16: rectangles through such rows and columns need
  only the fibre bounds on the other rows and columns, up to a factor
  `2b + 2`. The reading above is too pessimistic; what it leaves open is
  D2 and D4.

Reproduction: as in section 12, with `Door4Network.olean` compiled after
`BridgeSep.olean` and `Door4FromFibres.olean` (the commands are at the top
of `door4_classes_audit_checks.lean`).

## 15. The model: `M_p` as a constraint system, and its solution count (MpModel.lean — added 2026-12-05)

The count hypothesis of section 14 is a fact about `M_p`. Same environment
as section 12; audit clean (10 theorems and lemmas on subsets of the
standard three axioms, no `sorryAx`).

- The terminals are the `b` bits of `x`, the `b` bits of `y` and the `b`
  bits of `z` (`Var b`); an assignment is a point of `M_p` when its z-bits
  are the bits of `x · y mod p` (`IsMp`). No assumption on `p`.
- `card_mp` — `M_p` has exactly `2 ^ (2 * b)` points: one per pair `(x, y)`.
  `check_b3_mp` — at `b = 3`, `p = 7`: 64 points, by kernel reduction.
- `mpConstraint`, `sat_mpConstraint` — one constraint on all the terminals
  whose solutions are exactly the points of `M_p`.
- `card_sat_of_model` — every constraint system whose solutions are the
  points of `M_p` has `2 ^ (2 * b)` solutions: the `hsol` of section 14.
- `door1_closed_of_mp` — for every constraint system with the solutions of
  `M_p` and every tree decomposition of its scope cliques, `hfib` and
  `hdisp` give `¬ (w ≤ b / 3)`.

So for `M_p` the chain has two inputs left: `hfib` (hScale through the
assembly and the dispatches) and `hdisp` (the rectangle-form dispatches:
section 2's step 6 lists D1 by injectivity and D2 as not done, and section
14 records that D3 needs more than its count). The split and the coverage
of the variables are BridgeSep's; nothing in this section depends on the
bit-level structure beyond the count.

Reproduction: as in section 14, with `Door4Classes.olean` compiled first
(the commands are at the top of `mp_model_audit_checks.lean`).

Afterwards (section 18): these systems are on the terminals alone. A network
has gate variables; section 18 adds them.

## 16. The rectangle bound with a few exceptional rows (RectangleExcept.lean — added 2026-12-05)

Section 14 closed with a reading: the rectangle bound through a D3 row
would need an agreement statement beyond the anti-concentration form. That
is too pessimistic. The measurement in `research/cover_exact_20261204`
("Mersenne point") had said that the concern does not materialize at
`b = 5` or `b = 7`; this section states a reason as an abstract lemma.

`RectangleFibre.rectangle_bound` needs every row of `S` to be completed by
at most `E` elements. A D3 row fails that (`2 ^ (d − m)` completions,
section 13), but such rows are few. In the split of section 2 the rows are
the assignments to the `2b − d` input bits `I_A` (step 2). A row fixes an
operand only when all `b` of its bits are in `I_A`, that is `d ≤ b`; the
rows with that operand equal to one given value are then `2 ^ (b − d)`, its
other input bits. So the rows with an operand in `{0} ∪ {±2^j}` (the zero
rows of D1, the rows of D3) number at most `(2b + 1) * 2 ^ (b − d)`; for
`d ≥ 1` at most one operand is fixed by the rows. A row completes at most
the `2 ^ d` assignments to `I_B`. For columns the same holds, and only when
`d = b` can the columns fix an operand as well. Same environment as section
12; audit clean (23 theorems and lemmas on the standard three axioms, no
`sorryAx`).

- `rectangle_bound_of_fibres_with_exceptions` — for `S × T` in a relation,
  at most `R` exceptional rows and `R'` exceptional columns, fibre bounds
  `E₁` on the other rows and `E₂` on the other columns, and any bounds `F`
  and `F'` on the completing sets of the rows and of the columns:
  `|S| · |T| ≤ max (R * F) (max (R' * F') ((R + E₂) * E₁))`. If some row is
  not exceptional, all of `T` lies in its completing set; if then some
  column is not exceptional, every row completes it or is exceptional; if
  every column is exceptional, `T` is small and one column bounds `S`. If
  every row is exceptional, `S` is small and one row bounds `T`.
- `rectangle_bound_of_fibres_with_row_exceptions` — no exceptional column:
  `|S| · |T| ≤ max (R * F) ((R + E₂) * E₁)`.
- `rectangle_bound_of_fibres_with_exceptions'` — the chain's shape:
  `R * F ≤ (2b + 1) * 2 ^ b`, `R' * F' ≤ (2b + 1) * 2 ^ b`,
  `E * E ≤ 2 ^ (b + 2ε)` and `E ≤ F` (in the chain, `b / 2 + ε ≤ d`) give
  `|S| · |T| ≤ (2b + 2) * 2 ^ (b + 2ε)`.
- `toy_*` — the process rule of section 14 applied to this file. On
  `toyRel` (row `0` completes every column, the other rows only
  themselves) the row-exceptions bound `3` holds and is attained, by the
  rectangle `{0} × univ`, for which `rectangle_bound` needs `E = 3` and
  gives `9`. On `toyRelBoth` (row `0` and column `0` complete everything)
  the two-sided bound `6` holds, the hypothesis of the row-exceptions lemma
  is false (column `0` completes `3` rows), and the chain-shape corollary
  applies with `b = 4`, `ε = 0`.

What this shows and what it does not. Rectangles through D1 and D3 rows
and columns cost a factor `2b + 2` on top of the fibre bounds for the other
rows and columns: nothing beyond the anti-concentration form is needed for
them. It does not touch D2 and D4, which are not few-row families. Not
formalised: the counts `R`, `R'` and the bounds `F`, `F'` in the model of
section 15, and the composition with the cover. The composition is
section 17; the counts in the model are still open.

Reproduction: as for the importers of RectangleFibre.lean (section 12); the
commands are at the top of `rectangle_except_audit_checks.lean`.

## 17. The chain with a factor on the rectangle bound (Door4Except.lean — added 2026-12-05)

Section 16 bounds the rectangles through a few exceptional rows and
columns by `(2b + 2) * 2 ^ (b + 2ε)`. `MpModel.door1_closed_of_mp`
(section 15) asks for `2 ^ (b + 2ε)` on every rectangle that is not
`Good`. This section carries the factor through the chain: the rectangles
with exceptions become a third kind, and `hdisp` is required for the rest
only. Same environment as section 15; audit clean (26 theorems on the
standard three axioms, no `sorryAx`).

- `loss K = log₂ K + 1`, so `K < 2 ^ loss K`. `tw_lower_of_factor` — if
  `2 ^ (2b)` points need at most `2 ^ (w + 1)` rectangles of at most
  `K * 2 ^ (b + 2ε)` points, then `w + 1 + loss K ≥ b − 2ε`.
  `door1_closed_with_loss` — with `4ε + 2L ≤ b` and `b ≥ 8`, that rules
  out `w ≤ b / 3`: the loss is paid from the slack that `4ε ≤ b` leaves.
- `rectangle_bound_of_three_kinds` — a rectangle that is `Good`, or `Exc`
  (at most `R` exceptional rows and `R'` exceptional columns, in the sense
  of section 16), or dispatched by `hdisp`, has at most
  `(2b + 2) * 2 ^ (b + 2ε)` points.
- `door1_closed_of_fibres_with_exceptions` — the chain from fibre bounds of
  section 12 with the third kind. `door1_closed_of_classes_with_factor` —
  the count per separator assignment of section 14 with a factor `K`.
  `door1_closed_of_split_with_exceptions`,
  `door1_closed_of_tree_decomposition_with_exceptions` and
  `door1_closed_of_mp_with_exceptions` — the replays of sections 14 and 15
  up to the model. The chain loses `loss (2b + 2)` bits, so the hypothesis
  on `ε` becomes `4ε + 2 * loss (2b + 2) ≤ b`.
- `toy_*` — the process rule of section 14, at the two levels that carry
  an argument. Arithmetic: `loss 22 = 5`, and at `b = 10`, `ε = 0`,
  `w = 9` the loss is exactly paid. Abstract chain: a block relation with
  `2 ^ 20` points (a row and a column is `(i, e)` with `i` a 10-bit and
  `e` a 5-bit string; `(i, e)` completes `(j, f)` iff `i = j`). Every
  rectangle with both sides nonempty is `Exc` with all of its rows and
  columns exceptional, a cover has `2 ^ 10` rectangles, and `w = 9`.

What this shows and what it does not. In `door1_closed_of_mp_with_exceptions`
an `Exc` rectangle needs the fibre bounds off its exceptional rows and
columns, and four numbers `R`, `R'`, `F`, `F'` with `R * F` and `R' * F'`
at most `(2b + 1) * 2 ^ b` and the fibre bound at most `F`. That in the
model `R = (2b + 1) * 2 ^ (b − d)` rows fix an operand at `0` or `±2^j`,
and that a row completes at most `F = 2 ^ d` columns, is not formalised:
that is the next file's content. The toy instantiations at the
constraint-system and model levels are the open ones of sections 14 and
15.

Reproduction: as for MpModel.lean (section 15), with RectangleExcept.olean
compiled after RectangleFibre.olean; the commands are at the top of
`door4_except_audit_checks.lean`.

The count hypothesis of the chain, for a network with gate variables, is
section 18.

## 18. Networks: constraint systems with gate variables (MpNets.lean — added 2026-12-06)

Section 15 models `M_p` by constraint systems on the terminals alone: the
solutions of `cs : Set (Constraint (Var b))` are the points of `M_p`. A
network that computes `z = x · y mod p` has gate variables, and its
solutions project onto the points of `M_p`. This section adds them and
states the identity that connects the two levels. Same environment as
section 17; audit clean (29 theorems and lemmas on subsets of the standard
three axioms, no `sorryAx`).

- `NetVar b g` — the terminals and `g` gate variables. `Projects`: the
  solutions project onto the points of `M_p`, and every point is the
  terminal part of a solution. `Determined`: a solution is determined by
  its input bits.
- `combine`, `combine_sat`, `combine_eqOn_A`, `_B`, `_S` — the bridge of
  Bridge0 with its separator agreement: the combined assignment (`u` on
  A, `w` on B, `σ` on S) satisfies the system and agrees with `σ` on S.
  `Bridge0.bridge_monochromatic` states the agreements with `u` and `w`
  only.
- `card_sat_of_net` — a network for `M_p` that is determined by its inputs
  has `2 ^ (2b)` solutions. `door1_closed_of_mp_net` — the chain's end for
  a network, `Door4Except.door1_closed_of_mp_with_exceptions` for a system
  with gate variables: `hfib`, `hexc` and `hdisp` remain the inputs.
- `card_rect_eq` — per separator assignment `σ`, the rectangle
  `AsideF σ ×ˢ BsideF σ` of a covering, separated split has as many points
  as there are input pairs whose solution has restriction `σ`: a bijection,
  by the bridge and by determination.
- `toy_*` — the process rule of section 14 on a one-gate network at
  `b = 1`, `p = 3` (`g = x ∧ y`, `z = g`): `Projects` and `Determined`
  hold, it has four solutions, and on the split `A = {x, y}`, `B = {z}`,
  `S = {g}` the rectangle for `σ = 0` has `3` points.

Why this identity. In a separated system **on the terminals alone** no
split puts an x-bit on the A side and a y-bit on the B side. Otherwise the
A-part of the point `(2 ^ i, 0)` and the B-part of the point `(0, 2 ^ j)`
lie in one σ-rectangle (both products are `0`, so the S-restrictions
agree), and the rectangle property completes them to a solution with
inputs `(2 ^ i, 2 ^ j)` and every z-bit `0`: against `2 ^ (i + j) mod p ≠ 0`
for odd `p`. Section 19 shows this, and shows that it fails with gate
variables: a gate can copy `x` into the separator. (This paragraph first
stated it without the qualifier "on the terminals alone".) For a system on
the terminals, then, a row that fixes an operand faces a side without
input bits, so the degenerate cubes of sections 5 and 13 are not
rectangles of the variable space. They are rectangles of the terminal
relation `M_p`, and the identity above carries a bound for those (on the
input pairs with a given separator restriction) to the per-assignment
rectangles, which is the count hypothesis of sections 14 and 17.

What this shows and what it does not. The gate model is in place and the
count is discharged for it. The reading above is the subject of section
19. Not formalised: the bound on the input pairs with a given separator
restriction (the terminal rectangle bound, where `hScale` and the D1–D4
dispatches live); and a toy for the tree-decomposition level, as in
sections 14–17.

Reproduction: as for Door4Except.lean (section 17), with
Door4Except.olean compiled first; the commands are at the top of
`mp_nets_audit_checks.lean`.

## 19. A system on the terminals alone does not split the operands; with gate variables it can (MpSplit.lean — added 2026-12-06)

Section 18 recorded a reading without its qualifier. This section states
it with the qualifier, shows it, and shows that the qualifier is needed.
Same environment as section 18; audit clean (18 theorems and lemmas on
subsets of the standard three axioms, no `sorryAx`).

- `inputs_not_split` — **for a system on the terminals whose solutions are
  the points of `M_p`, with `2 ≤ p ≤ 2 ^ b` and `p` odd, no separated
  split has an x-bit on the A side and a y-bit on the B side.** The two
  points of `M_p` with one input bit set (`ptX`, `ptY`) have product `0`,
  so they agree on every z-bit, and they agree on the separator (an x-bit
  in A is not in S, nor is a y-bit in B). So the A-part of one and the
  B-part of the other lie in one σ-rectangle, and the bridge
  (`MpNets.combine_sat`) completes them to a solution whose inputs are
  `(2 ^ i, 2 ^ j)` and whose z-bits are all `0`. A point of `M_p` with
  those inputs has `2 ^ (i + j) mod p` in its z-register, which is not
  `0` (`ofBits_indicator`, `eq_zero_of_testBit_false`, `not_dvd_two_pow`).
- `y_bits_not_in_B` — for a covering split of such a system that puts an
  x-bit on the A side, every y-bit is on the A side or in the separator.
- `toy_not_separated` — the monolithic constraint `z = x · y mod 3` at
  `b = 2` is not separated by the split `{x₀} | {y₀} | ∅`.
- `network_splits` — **with gate variables the statement fails.** A
  network at `b = 1`, `p = 3` with a gate `s` that copies `x` and a gate
  `g = s ∧ y` (`z = g`) computes `M_3` and is determined by its inputs,
  and its split `A = {x}`, `B = {y, g, z}`, `S = {s}` is separated, with
  the x-bit on the A side and the y-bit on the B side. The gate `s`
  carries the value of `x` across the separator, which the two points
  cannot do when S holds terminals only.

What this changes. The reading of section 18 holds for systems on the
terminals alone. Such a system is not a network, and the consequence drawn
there (a row that fixes an operand faces a side without input bits) is
about these systems only. For a network the sides may hold input bits of
both operands, and the rows that fix an operand are a live matter: the
item planned after section 17 ("rows fixing an operand at `0` or `±2^j`
are few") is not degenerate for networks, as section 18 said it was. The
identity `MpNets.card_rect_eq` is unaffected.

Reproduction: as for MpNets.lean (section 18), with MpNets.olean compiled
first; the commands are at the top of `mp_split_audit_checks.lean`.

Section 20 states what the input pairs of section 18's identity are: a
rectangle per separator assignment.

## 20. Per separator assignment, the input pairs form a rectangle (MpRect.lean — added 2026-12-06)

The identity of section 18 counts the per-assignment rectangle of a
network by the input pairs whose solution has that separator restriction.
This section says what those input pairs are. Same environment as section
19; audit clean (12 theorems and lemmas on subsets of the standard three
axioms, no `sorryAx`).

- `input_pairs_rect` — **if the solutions of two input pairs `qA` and `qB`
  both have restriction `σ`, then so does the solution of the pair whose
  A-side input bits come from `qA` and whose other input bits come from
  `qB`** (`mixPairs`). With `qA` and `qB` exchanged this is the other
  cross. So for every `σ` the input pairs with restriction `σ` form a
  rectangle for the partition of the input bits into the A side and the
  rest. The bridge completes the A-side of one solution and the B-side of
  the other to a solution agreeing with `σ` on the separator; the network
  being determined, that solution is the solution of its own input pair,
  which is the mixed pair (the input bits in the separator are the same in
  both).
- `copy_*` — the toy, on the copy network of section 19: the split's
  disjointness and coverage hold, and with `σ = 0` the input pairs with
  restriction `σ` are `(0, 0)` and `(0, 1)`: a `1 × 2` rectangle.

What this gives the chain. By `MpNets.card_rect_eq` the per-assignment
rectangle of a network has as many points as these input pairs. So the
count hypothesis of sections 14 and 17 is, for a network, a statement
about `M_p` alone: for every separator assignment, at most
`2 ^ (b + 2ε)` input pairs have a solution with that restriction; and the
set is a rectangle for the input-bit split `I_A | I_B`, with the input
bits of the separator fixed. That is the rectangle of section 2, steps
2–5. Its rows are the A-side input bits: a row fixes `x` when the x-bits
lie on the A side or in the separator, and the rows with
`x ∈ {0} ∪ {±2^j}` are the exceptional rows of section 16.

What this does not do. The bound on these rectangles is not shown: it is
the anti-concentration form (star) with the dispatches of sections 5, 13
and 16, at the level of the terminal relation. Not stated either: the
matching of these rectangles to the abstract `rel` of `RectangleFibre.lean`
and `RectangleExcept.lean`.

Reproduction: as for MpSplit.lean (section 19), with MpSplit.olean compiled
first; the commands are at the top of `mp_rect_audit_checks.lean`.

What the fibres do on the rows that bound has to cover, and the regime of
the D4 family, is section 21.

## 21. The mechanism of the fibre excess (CoarseFibre.lean — added 2026-12-06)

The open input of sections 12–20 is the fibre bound (`hfib`, `hScale`).
This section records what the fibres do, and reduces the coarse-regime
half of the lemma to a lattice count. The bound itself is not proved.
The computations are in `research/fibre_bilinear_20261206/` (its README
has the tables; every number there is `[pcc:unverified]`).

`CoarseFibre.lean` (imports Mathlib only). *Coarse regime*: every free bit
of both operands at a position at least `ℓ`, pattern the low `ℓ` bits of
`z`. Then `x·y ≡ x_f·y_f (mod 2^ℓ)` on the cube, and `z = x·y − q·p` with
`q = ⌊x·y/p⌋` gives `(z : ZMod 2^ℓ) = x_f·y_f − q·p` with `p` a unit. So
the pattern is a condition on `q` alone:

    z % 2^ℓ = c  ⇔  (q : ZMod 2^ℓ) = (x_f·y_f − c)·p⁻¹ =: r
               ⇔  ∃ t, (r + t·2^ℓ)·p ≤ x·y < (r + t·2^ℓ + 1)·p.

- `isUnit_of_odd`, `pattern_iff_quotient`, `pattern_iff_strip`, and
  `fibre_eq_strip_count`: the two filtered cardinals on `U ×ˢ V` are equal.
- `toy_*` (the process rule of section 14): `p = 7`, one pattern bit,
  `x ∈ {2, 4}`, `y ∈ {4, 6}`. Products `8, 12, 16, 24`, quotients
  `1, 1, 2, 3`, `r = 1`: the pattern `1` selects the three points with an
  odd quotient on both sides.
- Audit: `coarse_fibre_audit.log` (7 theorems on `[propext,
  Classical.choice, Quot.sound]`, no `sorryAx`).

What the fibre does (exact computation at toy sizes).

- **The excess is structure, not selection noise.** It sits in the strip
  that holds the critical value of the bilinear lift
  `E = g·uv + a·u + b·v + c₀ ≡ x·y (mod 2^ℓ·p)`. At `b = 16`,
  `p = 2^16 − 15`, `x_f = y_f = 1015`, free bits `[10, 16)`: fibre 1611 on
  pattern `0111` against 256 predicted, all of it in that one strip.
- **Size law, independent of `b`:** for the saddle row of a prime
  `p = 2^b − c`, excess `= ℓ − log₂ c + log₂(1 + ln c) + 1 − δ` with
  `δ ∈ [0.11, 0.36]` (`c = 17`: 2.492 bits at `ℓ = 4` for `b = 20, 24, 32`
  alike, one bit more per bit of `ℓ`).
- **Regime.** The lift's coefficient can be small only when
  `m_x + m_y ≥ b + ℓ` (`m` the lowest free position), which forces
  `d ≤ b − ℓ` and `ℓ ≤ ⌊(b+1)/4⌋`. No saddle row exists above that.
- **The uniform budget is false.** The lossless chain (`4ε ≤ b`) at
  `ε = ⌊b/4⌋` needs `N ≤ 2^{⌊b/2⌋ + ⌊b/4⌋}` on the rows it does not
  dispatch. A family of at most four rows per configuration reaches
  `1.193` times that at `(b, ℓ) = (32, 10)`: `p = 2^32 − 1441793`,
  `x_f = y_f = 4293394463`, free bits `[5, 18)`, 20,021,923 of `2^26`
  points on one pattern (10 of 1024 patterns occur). The family is empty
  for primes near `2^b`.

What this changes for the chain.

1. D4-type rows can be `Good` at `ε = ⌊b/4⌋`: their full fibres lie within
   the budget, except for one bit at Mersenne primes with `b ≡ 3
   (mod 4)`. The "not a few-row family" of section 16 needs no rectangle
   dispatch of its own for the fibre bound.
2. The hypothesis of `Door4FromFibres.door1_closed_of_fibres` (every row
   of a `Good` rectangle satisfies the bound) is stronger than its proof
   uses: `rectangle_bound` takes one row and one column. A one-sided form
   (`min_s fibre(s) · min_t fibre′(t) ≤ 2^{b + 2ε}` per rectangle, or
   "exceptional rows only in rectangles all of whose columns are `Good`")
   is what the four-row family above needs. Not formalised.
3. The chain of section 17 (`4ε + 2·loss(2b + 2) ≤ b`) cannot run at
   `ε = ⌊b/4⌋`. For the families identified so far it is not needed: D1 is
   by injectivity, D3-type rows are within the budget (paper), and the
   four-row family costs `R·F ≤ 2^{b+2}`.

What this does not show. The bound on a generic row: no proof, at any `ε`.
The dyadic variant of the four-row family at `b > 16`. The one-sided
hypothesis in Lean.

Reproduction: as for the Lean files of this directory, with no dependency
on the others; the commands are at the top of
`coarse_fibre_audit_checks.lean`.

What the rectangle side of the chain should ask for, given that: section 22.

## 22. The one-sided rectangle bound (RectangleOneSided.lean — added 2026-12-06)

Section 21, item 2. `RectangleFibre.rectangle_bound` asks the fibre bound on
every row of a rectangle. Its proof does not: it takes one `s ∈ S` to bound
`T` by `|completes s|` and one `t ∈ T` to bound `S` by `|completesLeft t|`.
This file states the one-sided form, and the row-exception case that the
four-row family of `research/fibre_bilinear_20261206/` needs.

- `completes_card_le`, `completesLeft_card_le`: the trivial bounds `card β`
  and `card α` (in the chain `F = 2 ^ d`).
- `rectangle_bound_one_sided`: if some `s ∈ S` completes at most `E₁`
  elements and every `t ∈ T` is completed by at most `E₂`, then
  `|S| · |T| ≤ E₁ · E₂`. (`rectangle_bound_all_rows_one_column`: the
  symmetric form, all rows good and one good column.)
- `rectangle_bound_of_row_exceptions`: at most `R` rows exceed `E₁` (the set
  `D` contains them), every row is at most `F`, every column at most `E₂`:
  `|S| · |T| ≤ max (R · F) (E₁ · E₂)`. The second term carries no `R +`
  factor: that is the sharp form of section 16's row-exception lemma when
  only one good row is needed.
- `regime_le`: `d = b / 2 + l`, `b + l ≤ m`, `d ≤ 2 * b - m` imply
  `l ≤ (b + 1) / 4` (section 21's regime, now machine-checked).
- `full_fibre_le_budget`: `l ≤ b / 4` puts a full fibre `2 ^ (b/2 + l)`
  inside `2 ^ (b/2 + b/4)`.
- Toy, on `Fin 4` with `rel s t ↔ t = 0 ∨ s = t`: the rectangle
  `univ × {0}` has four points; the one-sided bound with `E₁ = 1` (row `0`
  completes `{0}`) and `E₂ = 4` (column `0` is completed by all four) is
  attained; `E₂ = 2` fails, so it is sharp; and `rectangle_bound` with
  `E = 1` does not apply, because row `1` completes two elements.
- Audit: `rectangle_one_sided_audit.log` (11 theorems, standard axioms, no
  `sorryAx`).

What this gives the chain. The hypothesis `hfib` can be weakened from "every
row of a `Good` rectangle" to "one row per rectangle, with all columns
bounded" — exactly what the four-row family requires: at most four rows are
exceptional (`R = 4`, `F = 2 ^ d`, so `R · F ≤ 2 ^ (b + 2)`), and the other
side of such a rectangle is `Good`. With that, the family costs nothing on
top of the fibre bound (section 21).

What this does not do. It does not show that a given rectangle has a good
row: that is the dispatch content. The fibre bound itself is untouched.

Reproduction: as for RectangleFibre.lean (section 12) with RectangleFibre.olean
compiled first; the commands are at the top of
`rectangle_one_sided_audit_checks.lean`.

The D2/D4 counting at the rectangle level — integer products on a hyperbola —
is section 23.

## 23. Integer-product rectangles: the divisor bound (HyperbolaRect.lean — added 2026-12-06)

Section 21's item 3 and section 16's open "D2 and D4 in rectangle form". On
a D2 rectangle (integer product, `q = 0`) or a D4 rectangle (carry-free:
`z = 2^l · P` with `P` an integer product of the shifted parts), all `b` bits
of `z` are pinned by the rectangle's two sides, and the product is an integer
identity:

    (x_A s + x_B t) * (y_A s + y_B t) = P    for all s ∈ S, t ∈ T,

with `P ≠ 0` the nondegenerate case (`P = 0` is `x = 0` or `y = 0`, the D1
family; `x_A = x_B = 0` with distinct `y` parts gives an arbitrarily large
rectangle with every product zero, so no divisor bound can hold there).

- `divisor_pairs_card_le`: a finite set of integer pairs with fixed nonzero
  product `P` has at most `2 d(|P|)` elements (inject `X` into the divisors
  of `|P|` with both signs).
- `hyperbola_rect`: with `(x_A, y_A)` injective on `S`, `(x_B, y_B)`
  injective on `T` and the identity above, `|S| · |T| ≤ (2 d(|P|))²`.
- Toy: `d(12) = 6`; three explicit divisor pairs against the bound; a `1 × 3`
  and a `2 × 1` rectangle on `X Y = 6`; and the degenerate `P = 0` rectangle
  of four points, recorded to show why `P ≠ 0` is a hypothesis.
- Audit: `hyperbola_rect_audit.log` (7 theorems, standard axioms, no
  `sorryAx`).

What this gives the chain. On such a rectangle
`|S| · |T| ≤ (2 d(P))² = 2 ^ (O(b / log log b))`, far below `2 ^ (b + 2ε)`
for every `ε`: D2/D4 rectangles are dispatched with room to spare, and with
section 22 only the model-level content remains — that a rectangle of these
kinds has all `z`-bits pinned with the product an integer identity, and that
the side parts are injective (a side assignment determines its operand
parts), which `MpModel`/`MpNets` must supply.

What this does not do. It does not instantiate the model: the pinning of
`z`, the integer identity and the injectivity of the side parts are the
hypotheses, not conclusions. The `P = 0` case stays with D1's injectivity.

Reproduction: imports Mathlib only; the commands are at the top of
`hyperbola_rect_audit_checks.lean`.

The per-row count of section 21, as a theorem about arithmetic
progressions, is section 24.

## 24. The per-row bound (APInterval.lean — added 2026-12-06)

Section 21's row analysis rests on an elementary fact about an arithmetic
progression in an interval, now machine-checked.  A row of a fibre count is
the progression `v ↦ (τ + v s) mod N` of length `M`, and the class is an
interval of length `L`; `hits` is the set of steps whose value lies in it.

- `hits_card_le`: for `N > 0`, `s > 0`, `τ < N`,
  `|hits| ≤ (M s / N + 2) (L / s + 1)`.  Each term has a quotient
  `q = (τ + v s) / N` in a range of `M s / N + 2` values, and for a fixed
  `q` the terms form an interval of length `L` in steps of `s`, so at most
  `L / s + 1` of them.
- `reflect_val`, `hits_reflect`: the same progression is the progression of
  step `N - s` from `(τ + (M-1) s) mod N`, read backwards;
  `hits_card_le_rev`: `|hits| ≤ (M (N - s) / N + 2) (L / (N - s) + 1)`.
- `hits_card_le_real`, `hits_card_le_real_rev`: the real forms
  `M L / N + M s / N + 2 (L / s) + 2`; `hits_card_le_min`: at most the
  smaller of the two.
- Toy: `N = 100`, `M = 50`, `L = 8`, `s = 7`, `τ = 3`, `a = 20`: five hits
  against the bound ten; with `s = 93` the direct bound is 48 and the
  reflected one 10.  The constants are not tight: no small instance in a
  scan of `N ≤ 30`, `M ≤ 40` attains the bound (Python check, this session).
- Audit: `ap_interval_audit.log` (11 declarations on subsets of the standard
  three axioms; `toy_rev_direct` uses none).

What this gives section 21.  The `2 p / s` term and its `N - s` twin are
theorems, not estimates.  In the fibre application
`M = 2 ^ (d_y)`, `L = p`, `N = 2 ^ l p`: `M L / N = 2 ^ (d_y - l)` and
`2 L / s = 2 p / s`, so the per-row bound of section 21 is
`min` of the two forms, summed over the rows.

What this does not do.  It says nothing about the distribution of `s` across
rows — the `m`-fold form of the bound and that distribution are the open
part (section 21, and `research/fibre_bilinear_20261206/` section 7).

Reproduction: imports Mathlib only; the commands are at the top of
`ap_interval_audit_checks.lean`.

Section 24 bounded one side; the chain of sections 2 and 21 uses both, and
the two need not carry the same excess.  Section 25 is the composition.

## 25. The door-4 chain with two excesses (Door4TwoExcess.lean — added 2026-12-06)

The fibre analysis bounds the two sides of a rectangle separately: the row
side at `2 ^ (d - l + e1)` and the column side at `2 ^ (d - l + e2)`.  The
chain never needs the two excesses to be equal — only their sum enters, and
the price is `e1 + e2 <= 2 * eps`.  `Door4TwoExcess.lean` states the
composition as theorems.

- `rectangle_bound_two`: rows at most `A`, columns at most `C` => the
  rectangle has at most `A * C` points (a column bounds `S.card`, a row
  bounds `T.card`; `RectangleFibre.rectangle_bound` is the case `A = C`).
- `rectangle_bound_two_excess`: with `d - l = b / 2`,
  `|S| * |T| <= 2 ^ (b + e1 + e2)` — the `2 * (d - l) <= b` floor is the
  only arithmetic.
- `one_sided_two_excess`: one good row at `2 ^ (d - l + e1)` and all
  columns at `2 ^ (d - l + e2)` give the same product.  This is the shape of
  the one-sided chain hypothesis of section 21 / `RectangleOneSided`: the
  two factors may come from different sides with different excesses.
- `row_exceptions_two_excess`: the row-exception form of
  `RectangleOneSided.rectangle_bound_of_row_exceptions`, priced at
  `2 ^ (b + E)` by two explicit hypotheses — the exceptional mass
  `R * F <= 2 ^ (b + E)` and the exponents `A + C <= b + E`.
- `cover_lower_excess`: `cover * maxRect >= 2 ^ (2 b)` and
  `maxRect <= 2 ^ (b + E)` (with `E <= b`) give `cover >= 2 ^ (b - E)`;
  `tw_lower_excess`: `w + 1 >= b - E`; `door1_closed_of_excess`: with
  `E <= 2 * eps`, `4 * eps <= b`, `b >= 8`, the budget `w <= b / 3` is
  unreachable.  (`Door4Chain.cover_lower`, `tw_lower`, `door1_closed` are
  the case `E = 2 * eps`.)
- `door1_closed_of_two_excess_fibres`: the packaged theorem.  Same as
  `Door4FromFibres.door1_closed_of_fibres`, but the `Good` rectangles carry
  `2 ^ (d - l + e1)` per row and `2 ^ (d - l + e2)` per column; the
  dispatched rectangles keep `2 ^ (b + 2 * eps)`; the price is
  `e1 + e2 <= 2 * eps`.
- Toys: at `b = 6`, `eps = 1` the split `(1, 2)` has sum `3 > 2`; a cover of
  `8` rectangles of `512 = 2 ^ (6 + 1 + 2)` points covers
  `8 * 512 = 2 ^ (2 * 6)` points yet `8 < 2 ^ (6 - 2) = 16`, so the sum
  condition cannot be dropped (`toy_price_necessary`).  `toy_chain_closes`:
  at `b = 8`, `eps = 1`, `E = 2` the chain gives `w + 1 >= 6` and
  `w <= 8 / 3 = 2` is impossible.  `toy_two_factors`: on `Fin 2` with
  every row completing `{0}`, the bounds `A = 1`, `C = 2` are attained
  (`univ x {0}` has `2 = 1 * 2` points).  `toy_split_price`: at `eps = 1`
  the split `(0, 2)` is allowed although the second side exceeds `eps`.
- Audit: `door4_two_excess_audit.log` (12 declarations on subsets of the
  standard three axioms, no `sorryAx`).

What this gives the chain.  A per-side fibre bound with excesses `e1` and
`e2` is enough whenever `e1 + e2 <= 2 * eps`: the `hNC` hypothesis of
`Door4Chain.door4_chain` follows from two one-sided bounds rather than from
a uniform two-sided one.  In particular the one-good-row form of section 21
(forced by the four-row counterexample of section 15) composes with the
chain.

What this does not do.  It is arithmetic: it does not produce `e1` or `e2`,
nor the distribution of the row steps; that remains the open part of
`hScale` (section 21, `research/fibre_bilinear_20261206/` section 7).  It
also does not formalise the dispatch that a rectangle has a good row.

Reproduction: imports `Door4Chain`, `RectangleFibre`, `RectangleOneSided`
(compiled to olean first); the commands are at the top of
`door4_two_excess_audit_checks.lean`.

Section 25 priced the two sides.  Section 24 bounded one step.  The rows the
one-step bound does not see are the subject of section 26.

## 26. The m-fold subsequence form of the per-row bound (MFold.lean — added 2026-12-06)

The mechanism rows of section 21 (`research/fibre_bilinear_20261206/`
section 6) are not one-step rows: their step `s` is large, but a multiple
`m s` is close to a multiple of `N`, so every `m`-th point moves slowly and
one residue class can fill an interval.  `MFold.lean` states the
decomposition and the bound.

- `sub_val`: for `v = r + m k`,
  `(τ + v s) mod N = ((τ + r s) mod N + k ρ) mod N`, `ρ = (m s) mod N` —
  the class-`r` subsequence is an arithmetic progression of step `ρ`.
- `class_card_le`: the steps `v < M` with `v ≡ r (mod m)` that hit the
  interval number at most the `ρ`-progression bound of length
  `M / m + 1` (the map `v ↦ v / m` is injective on the class and lands in
  that progression; no further hypotheses).
- `hits_card_le_mfold`: `|hits| ≤ m ((M / m + 1) ρ / N + 2) (L / ρ + 1)`
  for `ρ > 0` — split into the `m` classes mod `m` and bound each.
- `hits_card_le_mfold_min`: at most the smaller of this and the one-step
  bound of section 24.  This is the form the row analysis should use: the
  one-step bound is better for small steps, the `m`-fold bound for steps
  whose multiple is small.
- Toys.  `N = 61`, `s = 20`, so `3 s = N − 1`: the row of length 27 from
  `τ = 8` has nine hits in `[0, 9)`, all of the class `v ≡ 0 (mod 3)`
  (`toy_mechanism_class0` = 9, the other two classes = 0) — the mechanism
  at `M / 3`; the one-step bound is 10 and the `m`-fold bound at `m = 3` is
  33, so here the minimum is the one-step one.  `N = 101`, `s = 51`,
  `2 s = N + 1`: the row of length 100 in an interval of length 3 has at
  most 3 hits, the one-step bound is 52 and the `m`-fold bound at `m = 2`
  is 16 (`toy_gain_min_value`: the minimum is 16) — here the `m`-fold bound
  is the better one.  A Python scan of 40,000 random instances finds no
  violation of the `m`-fold inequality.
- Audit: `mfold_audit.log` (14 declarations on subsets of the standard
  three axioms, no `sorryAx`; `sub_val` and `toy_gain_ap` use `propext`
  only).

What this buys.  The minimum over `m` of the elementary bounds, which is
the `m`-fold subsequence form named as the natural next object in
`research/fibre_bilinear_20261206/` section 7.  The campaign's own rows
(`3 · 21824 = p − 49`, `3 s_u − p = 416`) are the case `m = 3`, `ρ` small;
the miniature at `N = 61` is the exact same algebra with exact counts.

The negative.  In the clustering regime — `ρ` small and the class length
`M / m` at most `L / ρ` — the `m`-fold bound is `≥ M / m` per class, i.e.
trivial up to a factor `m`.  The excess of the mechanism rows is therefore
not an artifact of a loose estimate: interval counting admits a whole class
inside one interval.  `hScale` cannot be reached by sharpening this bound;
the mechanism rows need the structural dispatch (the families of
`research/fibre_bilinear_20261206/` section 6), not a better arithmetic
progression count.  This is a negative result on the analytic route.

What this does not do.  It gives no bound that excludes the mechanism, no
distribution of the row steps across rows, and no model-level dispatch.

Reproduction: imports `APInterval` (compiled to olean first); the commands
are at the top of `mfold_audit_checks.lean`.

Section 5 left D2 ("integer product on the cube") as "integer-multiplication
cover bounds, not done here".  Section 27 does the low-bit half of it.

## 27. The D2 low-bit fibre, exactly (D2Fibre.lean — added 2026-12-06)

On a D2 cube the integer product stays below `p`, so `z = x·y` and the low
`l` bits of `z` are the low `l` bits of the integer product; they depend only
on the low `l` bits of the operands (`D2Dispatch.mul_mod_pow_two`).  What
those bits are distributed like is the arithmetic of the family, and it is
exactly computable.  Write

    N_l(c) = #{ (a, b) : 0 ≤ a, b < 2^l,  a·b ≡ c (mod 2^l) }.

- `d2_fibre`: take the cube `{x₁·2^l + a} × {y₁·2^l + b}`, `a, b < 2^l`,
  with `(x₁·2^l + 2^l − 1)(y₁·2^l + 2^l − 1) < p` (D2).  Then the fibre of
  the low-`l` pattern `c` is exactly `N_l(c)`.  Extra free bits above the
  window multiply the cube and every fibre by the same factor, so `N_l` is
  the whole low-bit D2 distribution.
- `odd_unique`: for odd `a` the map `b ↦ a·b (mod 2^l)` is injective (an odd
  `a` is a unit mod `2^l`); `odd_part_le`: the odd rows contribute at most
  `2^(l−1)` in total.
- `even_val`, `even_part_le`, `even_part_zero`: the even rows are a double
  cover of the `l−1` problem — `a = 2a'` turns the `l`-bit condition into the
  `l−1`-bit condition on `a'·b`, and each low-`l−1` solution has exactly two
  lifts — or nothing when `c` is odd.
- `N_decomp`, `N_le_rec`: `N_l(c) ≤ 2^(l−1) + [c even] · 2·N_(l−1)(c/2)`.
- `N_le`: **`N_l(c) ≤ (l+2)·2^(l−1)`**; `two_mul_N_le`:
  `2·N_l(c) ≤ (l+2)·2^l`.  The excess over the uniform `2^l` is at most the
  factor `(l+2)/2`, i.e. `log₂(l+2) − 1` bits — sublinear in `b`.
- Sharpness: `N_l(0) = (l+2)·2^(l−1)` is attained at `c = 0` (a Python scan
  of `l ≤ 10` shows the maximum at `c = 0` in every case), and
  `toy_N4_zero` records `N_4(0) = 48 = (4+2)·2^3` by kernel computation.
- Campaign prime: `p = 65521`, `l = 4`, `x₁ = 3, y₁ = 2` (the cube
  `[48, 64) × [32, 48)`, products ≤ `63·47 = 2961 < p`): `toy_campaign`
  records the D2 condition and the exact fibre `48` of the pattern `0`
  against the uniform `16`, the factor `3 = (l+2)/2`.
- Audit: `d2_fibre_audit.log` (19 declarations on subsets of the standard
  three axioms, no `sorryAx`; `pow_split`, `even_val` and `toy_N4_bound`
  use `propext` only).

What this gives the dispatch.  D2 rows with a *low* pattern are `Good` with
excess at most `log₂(l+2) − 1` bits: sublinear, hence inside the chain's
budget whenever `l` is not absurdly large relative to `2^(2ε)`.  This is the
first of the two non-few-row families to be counted exactly.  What it does
not cover: D2 cubes with a *high* pattern — the top bits of the integer
product are not governed by the low-bit locality (that is the few-wraps
`dfw` mechanism of `research/fibre_bilinear_20261206/` section 6) — and D4.

Reproduction: imports Mathlib only; the commands are at the top of
`d2_fibre_audit_checks.lean`.

Section 27 counted the D2 low-bit fibre.  Section 28 does D4.

## 28. The D4 low-bit fibre, exactly (D4Fibre.lean — added 2026-12-06)

D4 is the carry-free family: `p = 2^b − 1`, `x = y = 2^(b−1) + t`, so

    x² = 2^(2b−2) + 2^b t + t² ≡ 2^(b−2) + t + t²  (mod p),

and `t² + t` is always even (the l = 1 concentration of `D4Dispatch.lean`).
This section does the low-bit fibre for every `l`.

Write `Q_l(c) = #{ t < 2^l : t² + t ≡ c (mod 2^l) }`.

- `phi_lift` — the Hensel step: `(t + 2^(l−1))² + (t + 2^(l−1)) ≡ t² + t +
  2^(l−1) (mod 2^l)` for `l ≥ 2`; `phi_move_ne` — so adding the half always
  changes the value: the two lifts of a residue never both solve.
- `Q_succ` — `Q_l(c) = Q_(l−1)(c mod 2^(l−1))` for `c < 2^l`: the map
  `t ↦ t mod 2^(l−1)` is a bijection from the `l`-bit solutions to the
  `l−1`-bit ones (exactly one of the two lifts is again a solution).
- `Q_count` — **`Q_l(c) = 2` for even `c < 2^l` and `0` for odd `c`**: the
  map `t ↦ t² + t` is 2-to-1 onto the even residues, for every `l ≥ 1`.
- `d4_collapse`, `d4_z` — the carry-free reduction, and `z` explicitly on
  the no-wrap cube.
- `d4_fibre`, `d4_count` — the model statement: on the D4 cube `t < 2^l`
  with no wrap, the low-`l` fibre of `z = x² mod p` is `Q_l(c)`, i.e. `2`
  for an even pattern and `0` for an odd one — **exactly twice the uniform
  `1`, for every `l`**.
- Toys: `Q 4 0 = 2`, `Q 4 1 = 0`, `Q 4 2 = 2` (kernel computation); the
  cubes `p = 63 = 2^6 − 1` at `l = 2` (`z = 16, 18, 22, 28`, classes
  `0, 2, 2, 0`) and `p = 127` at `l = 3` (classes `0,2,6,4,4,6,2,0`), both
  with fibre `2` on the even class and `0` on the odd one.
- Audit: `d4_fibre_audit.log` (13 declarations on subsets of the standard
  three axioms, no `sorryAx`; `phi_lift` uses `propext` only).

What this gives the dispatch.  D4 rows with a *low* pattern are `Good` at
excess exactly one bit — not Θ(b).  The Θ(b) label the family carries must
come from patterns that include high bits, where the carry-free polynomial
acts rather than the parity; that part is not treated here.  Together with
section 27 this settles both non-few-row families at the low bits: D2 at
`log₂(l+2) − 1` bits, D4 at exactly 1.

Reproduction: imports Mathlib only; the commands are at the top of
`d4_fibre_audit_checks.lean`.

Sections 27 and 28 counted the two families at the low bits.  Section 29
prices them in the chain.

## 29. The dispatch price of the low-bit fibre counts (DispatchPrice.lean — added 2026-12-06)

The per-side fibre counts are `2 · N_l(c) ≤ (l+2) · 2^(l-1)`-shaped (D2,
section 27) and `Q_l(c) = 2` (D4, section 28).  On a balanced rectangle
(`d − l = b/2`) the two-sided product of `Door4TwoExcess` consumes them
directly.

- `d2_low_rectangle` — two sides with `2 · A, 2 · C ≤ (l+2) · 2^(d−l)`:
  `4 · (A · C) ≤ (l+2)^2 · 2^b`.
- `d2_price` — if `(l+2)^2 ≤ 4 · 2^(2ε)` then `A · C ≤ 2^(b + 2ε)`: the
  D2-low rectangle fits the chain at excess `ε` (per side `log₂(l+2) − 1`,
  exactly the count of section 27).
- `d4_low_rectangle` — two sides with `A, C ≤ 2 · 2^(d−l)`:
  `A · C ≤ 4 · 2^b = 2^(b+2)`; `d4_price` — `A · C ≤ 2^(b+2)`, excess one
  per side.
- `d4_chain`, `d2_chain` — the cover/treewidth chain at total excess `E = 2`
  and `E = 2ε`: `cover ≥ 2^(b−E)`, `w + 1 ≥ b − E`, and for `4ε ≤ b`,
  `b ≥ 8`, `w > b/3`.
- Toys/instances: at `b = 16`, `l = 4` the D2 price is met at `ε = 2`
  (`(4+2)^2 = 36 ≤ 4 · 2^4 = 64`, and `4ε = 8 ≤ 16`), the concrete sides
  `A = C = 3 · 2^8 = 768` giving `768² ≤ 2^20`, and `ε = 1` is
  *impossible* (`36 > 16`) — the price condition is binding
  (`toy_d2_price_binding`).  D4 at `b = 16`: `A = C = 2 · 2^8 = 512`,
  `512² = 2^18 = 2^(16+2)`, and the chain runs from `b = 8`.
- Audit: `dispatch_price_audit.log` (11 declarations on subsets of the
  standard three axioms, no `sorryAx`).

What this gives.  Both low-bit excesses are `o(b)` — D4 exactly one bit,
D2 `log₂(l+2) − 1` — so for every fixed pattern size `l` the chain's budget
`4ε ≤ b` is met once `b` is large enough, and the bound on the cover and on
the treewidth is `b − O(log l)`.  What this does not do: the model link —
the passage from the fibre of a cube (sections 27, 28) to the completions of
a side in the split model — is the per-side hypothesis here, exactly as it
is in `RectangleFibre.rectangle_bound`.  That link, the high-bit patterns of
both families, and the few-row counts `R, R', F, F'` are what remain.

Reproduction: imports `Door4TwoExcess` (compiled to olean first); the
commands are at the top of `dispatch_price_audit_checks.lean`.

Section 16 said "not formalised: the counts `R`, `R'`".  Section 30 does them.

## 30. The exceptional-row counts `R` (RowCounts.lean — added 2026-12-06)

The rows of the rectangle are the assignments to the A-side input bits
`I_A ⊆ Fin b ⊕ Fin b` (section 2, step 2); `d = 2b − |I_A|` is the number of
free input bits.  A row fixes an operand when all `b` of its bits lie in
`I_A`.  `RowCounts.lean` counts them.

- `sel` — the value of a chosen family of `b` positions on a row (the x-bits,
  the y-bits, or any injective `Fin b → Pos b` with image in `I_A`);
  `sel_testBit` — its bits are the row's values.
- `fiber_card_le` — for every value `v`, the rows with `sel r = v` number at
  most `2^(|I_A| − b)`: a row with a fixed read-off is determined by its
  values on the free part `I_A \ image`.
- `exceptional_rows_le` — the rows with `sel r ∈ E` number at most
  `|E| · 2^(|I_A| − b)`; `exceptional_rows_le_x`, `_y` — the x- and
  y-instances (the rows with `x ∈ E`, with `y ∈ E`).
- `exceptional_times_le` — with `F = 2^(2b − |I_A|)` the assignments to the
  other input positions: `R · F ≤ (2b + 1) · 2^b` for `|E| ≤ 2b + 1`,
  `b ≤ |I_A| ≤ 2b` — the `R · F` of section 16 and the `hRF` hypothesis of
  `RectangleExcept.rectangle_bound_of_fibres_with_row_exceptions`.
- `not_both_fixed` — with fewer than `2b` positions the rows cannot fix both
  operands: "for `d ≥ 1` at most one operand is fixed" (section 16).
- Toys: `b = 2`, all four positions in `I_A`: rows with `x = 0` are four
  (`toy_x_zero`, by kernel computation); the exceptional set `{0,1,2}`
  counts twelve rows and the product `12 · 1 ≤ 5 · 4` holds (`toy_product`).
- Audit: `row_counts_audit.log` (10 declarations on subsets of the standard
  three axioms, no `sorryAx`; `sel_testBit` uses `propext` only).

What this closes.  The count `R` of exceptional rows in the model of
section 15, and the shape `R · F ≤ (2b + 1) · 2^b` that the row-exceptions
rectangle bound consumes — the item section 16 left open.  What it does not
do: it counts rows, not completions; the fibre bound on the completing set
is the model link from `D2Fibre`/`D4Fibre` to the split model, which stays
open.

Reproduction: imports Mathlib only; the commands are at the top of
`row_counts_audit_checks.lean`.

`CoarseFibre.lean` reduces the fibre to a union of strips.  Section 31 takes
the short-product range, where the union is one strip.

## 31. The few-wraps regime: one strip, and the per-row count (FewWraps.lean — added 2026-12-06)

In the coarse regime the fibre of a low-`l` pattern is the number of cube
points whose integer product lies in one of the strips
`[(r + t 2^l) p, (r + t 2^l + 1) p)`, `t ∈ ℕ` (section 21).  When every
product is below `2^l p` — the "few wraps" of
`research/fibre_bilinear_20261206/` section 6 — only `t = 0` survives.

- `strip_pred_collapse`: for `X < 2^l p`, the strip predicate is
  `r p ≤ X < (r+1) p`; `fibre_eq_single_strip`: hence the pattern fibre on
  the cube is the single-strip count
  `#{(u,v) : r p ≤ (x_f+u)(y_f+v) < (r+1) p}`.
- `row_count_le`: the products along one row are an arithmetic progression of
  integer step `s`; an interval of length `p` holds at most `p / s + 1` of
  them (`toy_row` attains it at `s = 2`, `p = 7`, `V = 5`: four points).
- `fibre_le_sum`: with `V` the multiples of `2^l` below `2^l · V₀` and every
  product below `2^l p`, the fibre is at most
  `Σ_{u ∈ U} (p / ((x_f+u) 2^l) + 1)` — the few-wraps per-row bound, one
  strip per row.  The hypothesis `x_f + u > 0` is needed and is the D1
  exclusion of the `x = 0` row, which is dispatched separately.
- Toys: `toy_collapse` at `p = 7`, `l = 1`; `toy_row`/`toy_row_le` (the row
  bound is attained).
- Audit: `few_wraps_audit.log` (7 declarations on subsets of the standard
  three axioms, no `sorryAx`; `strip_pred_collapse` uses `propext` only).

What this shows.  In the few-wraps regime the fibre is a single-strip count
and each row contributes at most `p / (x 2^l) + 1`.  What it does not show:
that the bound is small — at the campaign's scale the row term can be large
when the strip sits at the hyperbolic peak (the `q = 0` row of
`research/fibre_bilinear_20261206/` section 6), which is exactly the `dfw`
concentration.  This is the analytic form of the mechanism's cost, not a
dispatch; the few-wraps family still needs the structural treatment.

Reproduction: imports `CoarseFibre` (compiled to olean first); the commands
are at the top of `few_wraps_audit_checks.lean`.

Section 16 left two things open: the counts `R`, `R'` (section 30) and the
composition with the cover.  Section 32 is the composition.

## 32. The row-exception bound composed with the cover (CoverExcept.lean — added 2026-12-06)

`RectangleExcept.rectangle_bound_of_fibres_with_row_exceptions` bounds a
rectangle through exceptional rows by `max (R · F) ((R + E₂) · E₁)`.  The
cover argument needs one uniform rectangle bound, so the two masses have to
be priced against the same budget.

- `maxRect_le` — `R · F ≤ 2^(b+E)` and `E₁ · E₂ ≤ 2^(b+E)` give
  `max (R·F) (E₁·E₂) ≤ 2^(b+E)`.
- `cover_ge_with_exceptions` — a cover by `cover` rectangles, each of size at
  most `max (R·F) (E₁·E₂)` with both masses at most `2^(b+E)`, of a relation
  with `2^(2b)` points, has `cover ≥ 2^(b−E)`.
- `tw_with_exceptions` — `w + 1 ≥ b − E`; with `E ≤ 2ε`, `4ε ≤ b`, `b ≥ 8`,
  `w > b/3`.
- `exceptions_price` — the section-16 arithmetic: if `R · F ≤ (2b+1) · 2^b`
  (the count of `RowCounts.lean`) and `2b+1 ≤ 2^E`, then `R · F ≤ 2^(b+E)`:
  the exceptional rows cost `E = ⌈log₂(2b+1)⌉` bits.
- Instance: at `b = 16` the exceptions cost `6` bits (`33 ≤ 64`), so with the
  fibre excess `2ε_f` the total is `E = max 6 (2ε_f)`; at `ε = 3` the chain's
  budget `4 · 3 = 12 ≤ 16` holds (`toy_chain`).
- Audit: `cover_except_audit.log` (7 declarations on subsets of the standard
  three axioms, no `sorryAx`; `exceptions_price` uses `[propext,
  Quot.sound]`).

What this closes.  The composition of the row-exception rectangle bound with
the cover — the second item section 16 left open — is now a theorem chain:
`R · F` priced at `⌈log₂(2b+1)⌉` bits, the fibre mass priced at `2ε_f`, the
uniform max, and the treewidth kill at the total.  What it does not do: it
does not make the exceptional rows cheaper (the `log₂(2b+1)` is real), nor
does it touch the model link from cube fibres to completion counts.

Reproduction: imports `Door4TwoExcess` (compiled to olean first); the
commands are at the top of `cover_except_audit_checks.lean`.

Sections 14–17 called the passage from `completes` to a fibre the "model
link" and left it unformalised.  Section 33 states it.

## 33. The model link: completions are an input-pair fibre (ModelLink.lean — added 2026-12-06)

The chain's per-row input is a bound on `completes rel s`, the number of
B-side assignments completing a fixed A-side assignment.  In the bit-product
model (`Door4Chain.BitProduct`) the glue `mkZ (zA s) (zB t)` — the relation
`z = f x y` — is injective in its `zB` argument.  So for a fixed row and fixed
B-side *inputs* `(xB, yB)` the value `z`, and hence `zB t`, is determined:
`t ↦ (xB t, yB t)` is injective on the completing set.

- `inputFibre P zApart s` — the B-side input pairs whose `z`-A-part (read off
  by `zApart`) is `zA s`.
- `completes_card_le_inputFibre` — **`|completes s| ≤ |inputFibre s|`**: the
  completing set is no larger than the input-pair fibre.  The one structural
  hypothesis is `zApart (mkZ a b) = a`, the read-off of the A-part of the
  glue, which the concrete split provides.
- `rectangle_bound_of_input_fibre` — one row whose input fibre is at most
  `2^(d−l+eps)`, every column's completing set at most the same, and the
  rectangle has at most `2^(b+2 eps)` points (the one-sided bound with the
  fibre replaced by the input fibre).
- Toy: the smallest non-degenerate `BitProduct` (`Fin 1` on each side, inputs
  in `Fin 2`, glued value in `Fin 1`): one completing `t`, four input pairs,
  `toy_link` gives `1 ≤ 4`.
- Audit: `model_link_audit.log` (3 declarations on subsets of the standard
  three axioms, no `sorryAx`).

What this does.  The chain's `completes` is now a *fibre count*: the set of
B-side input pairs whose `z`-pattern is the row's.  The fibre bounds of
sections 27 and 28 are exactly bounds on this object (for the lower-window
cubes).  What it does not do: it does not bound the input fibre for an
*arbitrary* separator restriction — the free input bits are an arbitrary
subset, and that bound is the open `hScale`.  So the link is closed; the
analysis on the other side of it is not.

Reproduction: imports `Door4Chain` and `RectangleOneSided` (compiled to
olean first); the commands are at the top of `model_link_audit_checks.lean`.

Section 27 counted the D2 low-bit fibre on the full window; the model link
(section 33) leaves an arbitrary set of free bits on each side.  Section 34
takes that case.

## 34. The D2 low-bit fibre for arbitrary free low-bit subsets (D2General.lean — added 2026-12-06)

A general cube `x = x₀ + a + 2^l·ξ`, `y = y₀ + b + 2^l·η` with `a ∈ S_A`,
`b ∈ S_B` (any sets of residues below `2^l`), `ξ < Hx`, `η < Hy`: its low-`l`
pattern depends only on `(x₀ + a)(y₀ + b) mod 2^l`, and the high parts
multiply the fibre by `Hx · Hy`.

- `residue_pairs_le` — the coset count `#{(a,b) ∈ S_A × S_B :
  (x₀+a)(y₀+b) ≡ c (mod 2^l)}` is at most `N_l(c)`: the map
  `(a,b) ↦ ((x₀+a) mod 2^l, (y₀+b) mod 2^l)` is injective (the low parts are
  below `2^l`) and lands in the full-window fibre, so the coset fibre is a
  *sub-count* of the full window.
- `residue_pairs_le_window` — hence at most `(l+2)·2^(l−1)`, the full-window
  constant, for *every* choice of free low-bit subset and frozen low residue.
- Toy: the even residues at `l = 4`, `x₀ = y₀ = 0`: the pattern `0` has
  thirty-two pairs of the sixty-four (uniform is four), within the bound
  `48` — concentration, but below the full-window worst case.
- Audit: `d2_general_audit.log` (4 declarations on subsets of the standard
  three axioms, no `sorryAx`).

What this gives.  The D2 low-bit bound does not depend on *which* low bits
are free: the input fibre of a D2 row (no wrap) is at most
`2^(#high free) · (l+2) · 2^(l−1)`.  In terms of the excess over the uniform
`2^(d−l)`, this is `log₂((l+2)/2) + (l − |A| − |B|)` bits — the full-window
constant when most low bits are free, and larger when they are not.  What it
does not do: it is the D2 (no-wrap) case.  A cube whose products wrap modulo
`p` is not a D2 cube, and there the low-bit pattern depends on the quotient
too (the strip reduction of section 21); that, and the D4 high patterns, are
the open parts.

Reproduction: imports `D2Fibre` (compiled to olean first); the commands are
at the top of `d2_general_audit_checks.lean`.

Section 34 showed the D2 low-bit count is subset-robust.  Section 35 shows
the D4 count is not.

## 35. The D4 low-bit concentration on a frozen block (D4Block.lean — added 2026-12-06)

Section 28 counted the low-`l` fibre of `t² + t` on the full cube `t < 2^l`:
exactly `2` on the even patterns, `0` on the odd ones — one bit of excess.
That is the *full* cube.  On a block of multiples of `2^l` the quadratic
degenerates completely.

- `block_val` — for `t = 2^l k`, `t² + t ≡ 0 (mod 2^l)`.
- `block_fibre` — the fibre of the pattern `0` over `{2^l k : k < K}` is the
  whole block, `K`.
- `block_excess` — `K / 2^l < K` (for `K > 0`, `l ≥ 1`): the fibre exceeds
  the uniform `K / 2^l` by the full factor `2^l`, i.e. `l` bits — against the
  one bit of the full cube.
- Toys: `l = 2`, `K = 4`: `t = 0, 4, 8, 12`, all in the class `0`, fibre `4`
  against the uniform `1`.
- Audit: `d4_block_audit.log` (5 declarations on subsets of the standard
  three axioms, no `sorryAx`; `block_val` uses `propext` only).

The contrast with section 34 is the point.  The D2 low-bit count is a
sub-count of the full window for *every* free low-bit subset; the D4 count is
not — a cube that freezes the low `l` bits to a block concentrates all `l`
bits.  So the model-link input fibre can be the whole cube for a D4 row (no
wrap), and no subset-robust bound exists there: the D4 rows must be
dispatched, which is exactly the D4 family of the classification.

Reproduction: imports Mathlib only; the commands are at the top of
`d4_block_audit_checks.lean`.

Section 35 showed the D4 low bits are dangerous.  Section 36 shows the high
bits are not.

## 36. The D4 high-bit fibre is small (D4High.lean — added 2026-12-06)

On the no-wrap D4 cube `z = 2^(b−2) + t² + t` (section 28).  A *high*
pattern — the top `l` bits of `z` — is one interval of `z` of length
`H = 2^(b−l)`, hence a condition `A ≤ t² + t < A + H` on the quadratic.
Unlike the low bits, this cannot concentrate: `t ↦ t² + t` is strictly
increasing, so the fibre is an interval of `t`s whose span `d` satisfies
`d(d+1) < H`.

- `quad_strictMono` — `t ↦ t² + t` is strictly increasing on `ℕ`.
- `d4_interval_fibre` — at most `√H + 1` values of `t` lie in any interval
  `[A, A+H)` (any `A`, any cube `t < M`, `H > 0`): the span `d` has
  `d² < H`, so `d ≤ √H`.
- `d4_interval_fibre_pow` — with `H = 2^(2k)`: at most `2^k + 1`.
- Toys: `A = 0`, `H = 128`, `M = 16`: the fibre is `t = 0..10`, eleven
  points against the uniform `4` — 1.46 bits, sublinear in `l`.
- Audit: `d4_high_audit.log` (5 declarations on subsets of the standard
  three axioms, no `sorryAx`; `quad_strictMono` uses `propext` only).

What this gives.  A D4 top-`l` class costs at most `√(2^(b−l)) + 1 =
2^((b−l)/2) + 1` points; against the uniform `2^(m−l)` (cube `t < 2^m`) that
is `l/2` bits of excess, so for `l ≤ b/2` the D4 *high* patterns are inside
the chain's budget.  The D4 danger is the low bits only (section 35), which
is why the family is dispatched there.  What it does not do: the wrap case —
if the products wrap modulo `p`, the class is clipped and split, and `t²+t`
is not the whole story; that part is open.

Reproduction: imports Mathlib only; the commands are at the top of
`d4_high_audit_checks.lean`.

Section 5 listed D2' (constant quotient) among the families and left it at
that.  Section 37 shows it is D2 in disguise at the low bits.

## 37. The D2' family has the D2 low-bit count (D2Prime.lean — added 2026-12-06)

On a cube with constant quotient `q = ⌊x y / p⌋`, `z = x y mod p = x y − q p`
is an integer identity, so the low-`l` pattern of `z` is the low-`l` pattern
of `x y` shifted by `q p`:

    (x y − q p) ≡ c (mod 2^l)   ⟺   x y ≡ c + q p (mod 2^l).

So the D2' low-bit fibre is a D2 residue count at the shifted class
`c' = (c + q p) mod 2^l`, and `D2General.lean` bounds it by the full-window
constant for *any* free low-bit subsets.

- `d2prime_shift` — the shift identity (`q p ≤ x y`, `c < 2^l`).
- `d2prime_residue_le` — on a cube of low parts `S_A × S_B` with `q p ≤ x y`
  throughout: the fibre of `z = x y − q p` is at most `(l+2) · 2^(l−1)`.
- Toys: `p = 7`, `q = 1`, `x ∈ {2}`, `y ∈ {4, 6}`: products `8, 12` in
  `[7, 14)`, `z = 1, 5`, both `≡ 1 (mod 4)` — the class `1` has fibre `2`,
  within the bound `(2+2)·2^1 = 8`.
- Audit: `d2prime_audit.log` (4 declarations on subsets of the standard
  three axioms, no `sorryAx`; `d2prime_shift` uses `propext` only).

What this shows.  D2' costs the same as D2 at the low bits: no new
mechanism.  What it does not do: a cube on which the quotient takes
*several* values (`q ≡ r mod 2^l` over a range of the strips) is not a D2'
cube, and there the fibre is a union of strips — the general wrap case,
which is the open one.

Reproduction: imports `D2General` (compiled to olean first); the commands
are at the top of `d2prime_audit_checks.lean`.

Section 34 bounded the D2 residue count; the model link's cube also has high
free bits.  Section 38 puts them back.

## 38. The D2 input fibre at the model level (D2Model.lean — added 2026-12-06)

The model-link cube is `x = x₀ + a + 2^l·ξ`, `y = y₀ + b + 2^l·η` with
`a ∈ S_A`, `b ∈ S_B` (any residues below `2^l`), `ξ < Hx`, `η < Hy`.  The
high parts do not touch the low residue, so every low pair carries `Hx·Hy`
high assignments and the fibre is `Hx·Hy` copies of the residue count.

- `cube`, `pat` — the cube and the low-`l` pattern of a point.
- `d2_model_le` — with all products below `p`: the fibre of the pattern `c`
  is at most `Hx · Hy · (l+2) · 2^(l−1)`.
- Toys: `l = 2`, `Hx = Hy = 2`, `S_A = S_B = {0}`: four points, all in the
  class `0`; the bound is `2·2·(2+2)·2^1 = 32`.
- Audit: `d2_model_audit.log` (3 declarations on subsets of the standard
  three axioms, no `sorryAx`).

What this gives.  For the D2 (no-wrap) family the model link's input fibre
is at most `2^(#high free) · (l+2) · 2^(l−1)` at *every* separator
restriction — this is the chain's `hfib` hypothesis for the D2 rows, at the
model level rather than at the residue level.  What it does not do: the wrap
case, where the quotient varies and the pattern is a union of strips.

Reproduction: imports `D2General` (compiled to olean first); the commands are
at the top of `d2_model_audit_checks.lean`.

Section 28 counted the D4 low-bit fibre on the self-similar cube `t < 2^l`.
Section 39 lifts it to any cube size.

## 39. The D4 low-bit fibre at any cube size (D4General.lean — added 2026-12-06)

A D4 cube's free range is `t < 2^m` with `m > l` in general.  Splitting by
`t mod 2^l` — on which `t² + t` depends — each residue class contributes
`2^(m−l)` points, so the fibre is `Q_l(c) · 2^(m−l)`.

- `class_card` — a residue class mod `2^l` below `2^m` has `2^(m−l)`
  members (`l ≤ m`).
- `d4_general_count` — for `1 ≤ l ≤ m`, `c < 2^l`:
  `#{t < 2^m : t² + t ≡ c (mod 2^l)} = 2^(m−l+1)` for even `c` and `0` for
  odd `c` — **exactly twice the uniform `2^(m−l)`, one bit at every cube
  size**.
- `d4_general_le` — the bound form, at most `2^(m−l+1)`.
- Toys: `l = 2`, `m = 4`: `c = 0` gives eight of sixteen, `c = 1` gives
  none.
- Audit: `d4_general_audit.log` (5 declarations on subsets of the standard
  three axioms, no `sorryAx`).

What this gives.  The D4 low-bit concentration on the full cube is one bit,
independent of the cube size — so the D4 hazard is the frozen low block of
section 35 and nothing else on the low side.  What it does not do: the wrap
case, where `t² + t` is reduced modulo `p = 2^b − 1` and the class is not an
interval of the quadratic.

Reproduction: imports `D4Fibre` (compiled to olean first); the commands are
at the top of `d4_general_audit_checks.lean`.

Section 38 put the high bits back for D2; section 40 does the same for D2'.

## 40. The D2' input fibre at the model level (D2PrimeModel.lean — added 2026-12-06)

A constant-quotient cube with high free bits, `x = x₀ + a + 2^l ξ`,
`y = y₀ + b + 2^l η`, `a ∈ S_A`, `b ∈ S_B`, `ξ < Hx`, `η < Hy`.  The high
parts are multiples of `2^l` and `q p` is a constant, so they do not touch
`(x y − q p) mod 2^l` either: each low pair carries `Hx·Hy` points and the
fibre is `Hx·Hy` copies of the D2' residue count.

- `patP` — the point's pattern `(x y − q p) mod 2^l`.
- `d2prime_model_le` — with `q p` at most the low products (true on a
  constant-quotient cube): the fibre is at most `Hx · Hy · (l+2) · 2^(l−1)`.
- Toys: `l = 2`, `Hx = Hy = 2`, `S_A = S_B = {0}`, `q = 1`, `p = 7`,
  `x₀ = 2`, `y₀ = 4`: the points give `8, 16, 24, 48`, all `≡ 1 (mod 4)`
  after `−7`; the fibre is `4`, the bound `32`.
- Audit: `d2prime_model_audit.log` (3 declarations on subsets of the
  standard three axioms, no `sorryAx`).

What this gives.  For D2' the model link's input fibre is at most
`2^(#high free) · (l+2) · 2^(l−1)` at every separator restriction — the
chain's `hfib` for D2' rows, matching the D2 statement of section 38.  With
sections 34, 37, 38 and 40, the D2/D2' family is closed at the model level.
What it does not do: the wrap case, where the quotient varies.

Reproduction: imports `D2Prime` and `D2Model` (compiled to olean first); the
commands are at the top of `d2prime_model_audit_checks.lean`.

Section 40 closed the D2/D2' model-level counts.  Section 41 gives the
bit-level instance of the model link that sections 33/38 assumed.

## 41. The model link at the bit level (BitSplit.lean — added 2026-12-06)

`ModelLink.lean` (section 33) states that a row's completing set injects into
an input-pair fibre, under the read-off hypothesis `zApart (mkZ a b) = a`.
This section supplies that read-off concretely.

The model.  The terminals are the `b` bits of `x`, `y`, `z`.  The split puts
the position sets `X_A`, `Y_A`, `Z_A` on the A side; a side assignment is a
bit-vector supported on its side (`Side S = {v : Fin b → Bool // ∀ i ∉ S, v i
= false}`); the glue is the pointwise OR; the relation is `z = x·y mod p`.

- `glue_apply_mem`, `glue_apply_notmem` — the glue reads the supported side.
- `completes_card_eq_pairFibre` — **the completing set of a row has the same
  cardinality as its pair fibre** `{(u,v) : ∀ i ∈ Z_A, (x·y mod p).testBit i
  = s_z i}`: the `z`-B part is forced, so each matching pair extends to
  exactly one completing `t`.
- `toy_two_bits` — the identity at `b = 2`, `p = 3`, `X_A = Y_A = {0}`,
  `Z_A = {1}`, for every row.
- Audit: `bit_split_audit.log` (4 declarations on subsets of the standard
  three axioms, no `sorryAx`).

What this gives.  At the bit level the read-off hypothesis of section 33 is
not an assumption: with the natural split it holds by construction, and the
completing set *is* the cube fibre that `D2Model`/`D4General` bound.  What it
does not do: connect this bit split to the chain's constraint-system model
(`Door4Classes`/`MpNets`, the network semantics); that correspondence is the
remaining formalisation project, separate from the open analytic bound.

Reproduction: imports Mathlib only; the commands are at the top of
`bit_split_audit_checks.lean`.

Section 41 gave the bit split and its pair fibre; section 33's abstract
model carried structural hypotheses.  Section 42 supplies the instance.

## 42. The bit split as a `BitProduct` (BitInstance.lean — added 2026-12-06)

`Door4Chain.BitProduct` (section 33's model) is a split with per-variable
gluing and two structural hypotheses on the `z`-glue: `hzLeft`/`hzRight`,
injectivity in each argument.  Read as pointwise OR on full bit-vectors the
glue is *not* injective (two vectors agreeing on a support OR to the same
value), so it is not obvious the hypotheses are satisfiable at all.  This
section gives a finite instance where they are, and on which the relation is
exactly the bit relation of section 41.

- `vecXor`, `vecXor_cancel_right`, `vecXor_cancel_left` — pointwise XOR and
  its cancellation.
- `bitProduct` — the instance: `X = Y = Z = Fin b → Bool`, the A/B parts are
  the padded bit-vectors, the `x`/`y` glues are OR (bit concatenation read
  position by position), the `z` glue is XOR, and `f` is `x·y mod p` read bit
  by bit.  All four structural hypotheses are discharged: `hdet`/`hdetB`
  because an assignment is its three parts, `hzLeft`/`hzRight` by XOR
  cancellation.  The `z`-parts have disjoint supports, so XOR and OR agree
  there; the XOR is what makes the glue injective on a finite `Z`.
- `inM_iff_rel` — membership in the instance's relation is exactly
  `BitSplit.rel`: at each position the A side carries `z` on `Z_A` and the B
  side off it, and OR equals XOR on disjoint supports.
- `completes_bitProduct_eq_pairFibre` — **the chain's completing set on the
  instance has the cardinality of the pair fibre** (so `≤` as well,
  `completes_bitProduct_le_pairFibre`).  With section 41 this is the model
  link made concrete on a genuine `BitProduct`.
- Toys: `b = 2`, `p = 3`, `X_A = Y_A = {0}`, `Z_A = {1}`.
- Audit: `bit_instance_audit.log` (6 declarations on subsets of the standard
  three axioms, no `sorryAx`).

What this gives.  The abstract model of sections 33/38 is faithful: its
hypotheses are met by the bit split with finite `Z`, and `completes` on the
instance *is* the cube fibre that `D2Model`/`D4General` bound.  So the chain's
per-row hypothesis can be read as a statement about that fibre without any
modelling gap.  What it does not do: bound the fibre for arbitrary free-bit
sets — the open `hScale`/wrap case, untouched here.

Reproduction: imports `BitSplit`, `Door4Chain`, `RectangleFibre` (compiled to
oleans first); the commands are at the top of `bit_instance_audit_checks.lean`.

Sections 34-42 give the counts at constant quotient.  Section 43 pins the
other side: how large the excess `eps` must be.

## 43. The fibre excess is at least logarithmic (SmallProd.lean — added 2026-12-06)

The chain's per-row hypothesis is `completes ≤ 2^(d-l+eps)` with
`d - l = b/2`; the D2/D2'/D4 sections give `eps = 0` on the constant-quotient
strips.  This section gives a family where `eps` cannot be bounded.

The family.  At `b = 2k`, take the row with the top `k` bits of `x`, `y` and
`z` fixed to zero (`d = 2k` free input bits, `l = k` pattern bits, so
`d - l = k = b/2`).  Every pair with `x·y < 2^k` has `z = x·y mod p = x·y`
(since `x·y < 2^k < p`), so it is in the fibre.  The number of such pairs is
the hyperbola sum `#{(x,y) : x,y < 2^k, x·y < 2^k}`, and the divisor sum is
bounded below by the harmonic bound `log(n+1) ≤ H_n`.

- `card_smallPairs` — the hyperbola count `Σ_{x≤2^k-1} ⌊(2^k-1)/x⌋`.
- `divSum_lower` — `M·log M / 2 ≤ Σ_{x≤M} ⌊M/x⌋` for `M ≥ 8`.
- `fibre_lower` — **`2^k·(k-1)·log 2 / 4 ≤ fibre k`** for `k ≥ 4`.
- `excess_lower` — if `fibre k ≤ 2^k·2^eps` then
  `(k-1)·log 2 / 4 ≤ 2^eps`, i.e. `eps ≥ log₂(k-1) - 3` bits.
- Toys: `fibre 4 = 76` by decision; the bound at `k = 4`.
- Audit: `small_prod_audit.log` (5 declarations on subsets of the standard
  three axioms, no `sorryAx`).

What this gives.  Any `hScale` with `eps = O(1)` is false.  The measured
`~2.4` bits of excess at `b = 16` is this family (at `k = 8` the count is
`≈ 2^k·k·log 2`, about `2.5` bits).  The campaign's target `eps = o(b)` is
consistent: `log₂ k = o(b)`, but the statement must carry a growing `eps`,
and the cost ledger has to pay at least `log₂ b` bits.  What it does not do:
the matching upper bound, i.e. `hScale` itself.

Reproduction: imports Mathlib only; the commands are at the top of
`small_prod_audit_checks.lean`.

Section 43 gave the lower bound on the excess.  Section 44 gives the
matching upper bound on the same family.

## 44. The matching upper bound: the excess is Θ(log b) (SmallProdUpper.lean — added 2026-12-06)

At `b = 2k`, `L = 2^k` and `p > 2^(2k-1)` the quotient `⌊xy/p⌋` is at most
`1` for `x, y < L` (since `xy < L² ≤ 2p`).  So the fibre of the low-`L`
pattern is exactly the union of two strips:

    { xy < L }  ∪  { p ≤ xy < p + L },

the small products and one strip just above `p`.  Each is counted by rows:
for fixed `x`, the admissible `y` lie in an interval of length `L/x`, and
`Σ_{x<L} L/x ≤ L·(1 + log L)`.

- `fibreModL_subset` — the two-strip decomposition when `L² ≤ 2p`.
- `divSum_upper` — `Σ_{x≤M} ⌊M/x⌋ ≤ M·(1 + log M)`.
- `row1_le` — one row of the second strip has at most `L/x + 2` values.
- `strip0L_card_real_le`, `strip1L_card_real_le` — each strip is at most
  `L·(1 + log L) + 2L`.
- `fibreModL_card_real_le` — the whole fibre is at most `2L·(1 + log L) + 4L`.
- `fibreMod_upper` — at `L = 2^k`, at most `2^k·(2k·log 2 + 8)`.
- **`excess_two_sided`** — with section 43, the ratio of the fibre to `2^k`
  lies between `(k−1)·log 2/4` and `2k·log 2 + 8`: **the excess is Θ(log k)**.
- Toys: `fibreModL 16 211` has `77` points by decision (`76` small products
  plus `15·15 = 225` in the strip); the two-sided bound at `k = 4`.
- Audit: `small_prod_upper_audit.log` (9 declarations on subsets of the
  standard three axioms, no `sorryAx`).

What this gives.  On this family the strip method closes: the wrap count is
`2`, the divisor/row count supplies the matching upper bound, and the
excess is `Θ(log b)` rather than merely `Ω(log b)`.  What it does not do:
`hScale` itself.  The remaining case is exactly when the wrap count is not
bounded — the quotient taking many values in a mod-`2^l` class — where the
per-strip sum loses a factor equal to the wrap count and section 43's
`Σ`-method does not apply.

Reproduction: imports `SmallProd` (compiled to olean first); the commands
are at the top of `small_prod_upper_audit_checks.lean`.

Section 44 handled the case of two strips.  Section 45 makes the wrap
count explicit.

## 45. The wrap ledger (SmallProdWraps.lean — added 2026-12-06)

The row is `z < Z` (the top bits of `z` fixed to zero) on the input cube
`x, y < X`, with `X = 2^f` and `Z = 2^g` allowed to differ.  Every fibre
point lies in the strip

    q·p ≤ xy < q·p + Z,     q = ⌊xy/p⌋,

and `q < W := ⌊(X²−1)/p⌋ + 1`.  For fixed `x`, the admissible `y` lie in an
interval of length `Z/x`, so each strip contributes at most
`Z·(1 + log X) + 3X` (the `3X` covers the `x = 0` row), and

- `row_interval_le` — one row of a strip has at most `Z/x + 2` values.
- `sum_div_gen` — `Σ_{x<X} Z/x ≤ Z·(1 + log X)`.
- `stripXZ_card_real_le` — each strip is at most `Z·(1 + log X) + 3X`.
- `fibreXZ_subset_wraps` — the `W`-strip cover.
- **`fibreXZ_card_wraps`** — `fibre ≤ W·(Z·(1 + log X) + 3X)`.
- `fibreXZ_upper` — at `X = 2^f`, `Z = 2^g`, the same with logarithms
  evaluated.
- Toys: `W = 2` at `X = 16`, `p = 211`; `W = 3` at `p = 113`.
- Audit: `small_prod_wraps_audit.log` (8 declarations on subsets of the
  standard three axioms, no `sorryAx`).

What this gives.  The cost of the strip decomposition is exactly the wrap
count `W`, machine-checked.  In the chain's regime `d = 2f`, `d − l = b/2`
(so `Z = 2^(b−l) = 2^(3b/2−2f)`) and `p > 2^(b−1)`, `W ≤ 2^(2f−b+1)`, and
the ratio of the bound to the target `2^(2f−l)` is

    2·(1 + f·log 2) + 3·2^(3f−3b/2+1).

At the critical `f = b/2` this is `O(b)`, recovering section 44; for
`f > b/2` the second term is the price of the wraps.  With the budget
`4·ε ≤ b` the method covers `f ≲ 7b/12`, i.e. pattern sizes `l ≲ 2b/3`.
What it does not do: bound the fibre when `W` is large.  That is exactly the
open `hScale` — the spread-out subcube where the quotient takes many values.

Reproduction: imports `SmallProdUpper` (compiled to olean first); the
commands are at the top of `small_prod_wraps_audit_checks.lean`.
