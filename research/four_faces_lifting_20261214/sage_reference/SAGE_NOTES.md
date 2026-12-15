# The Four Faces of Lifting for the ECDLP — Global Nontorsion Lifts (slides 16–23)

SageMath reproduction of the "Global Nontorsion Lifts" section of *The Four
Faces of Lifting for the ECDLP* talk.  Every claim on the slides is checked
by an assertion in the script.

## Run

```
sage four_faces.sage
```

(Sage 10.10; on this machine: `PATH=~/miniforge3/envs/sage/bin:$PATH exp compute -- sage four_faces.sage`.)

## What it does

**§0  Setup.**  `E : Y² = X³ + 23X + 11` over `F₂₅₇` (#E = 249), `S = (7,1)`
(order 83), `T_easy = (110,15) = 59·S`, `T_hard = (140,71) = 5·S`.

**§1  The Easy Lifting Method — an example (slide 17).**  Lifts
`Ê : Y² = X³ + (23+257α)X + (11+257β)` by solving the 2×2 *linear* system
obtained by substituting S and T:  α = −5186/103, β = 36096/103, i.e.
`Ê : Y² = X³ − (1330433/103)X + 9277805/103` — exactly the slide's curve.
Then shows Ŝ, T̂ are **linearly independent** in Ê(ℚ) via the canonical-height
Gram matrix (det = regulator ≈ 49.2 > 0): the easy method fails here, as
Masser's theorem predicts (dependent lifts form a density-0 set).

**§2  The Easy Lifting Method in general (slide 18).**

* `lift_weierstrass_indeterminates` — treats `(a1,…,a6)` as indeterminates
  ("substitute up to 5 points and solve"); accepts the lift only if it is a
  257-adic deformation of E.
* `lift_cubic_10` — the slide's 10-coefficient cubic: 9 points impose 9
  linear conditions on the 10 coefficients of `F(X,Y,Z)`; the kernel generator
  is rescaled to be ≡ E's cubic form mod p.  Smoothness is automatic
  (disc(F) ≢ 0 mod p since F ≡ E mod p and E is smooth).
* `cubic_to_weierstrass` — converts the lifted smooth ternary cubic + a
  rational point to a short Weierstrass model `Y² = X³+AX+B` with an explicit
  isomorphism φ sending the chosen point to O (pencil of lines through P →
  double cover `w² = Δ(s)` → monic/depressed quartic → classical quartic→
  Weierstrass transformation).  Verified symbolically (quotient-ring
  identity) and on synthetic data (j-invariant, torsion, group homomorphism).
* `find_small_relation` / `height_gram` — relation search among lifted points
  (canonical-height Gram matrix; singular Gram ⇔ a relation exists).
* `relation_solves_ecdlp` — given `Σ nᵢQᵢ = O` with `Qᵢ = aᵢS − bᵢT`,
  verifies and exploits `(Σnᵢaᵢ)S = (Σnᵢbᵢ)T` to extract the ECDLP answer m.

**Demo A** lifts 5 random combinations `Qᵢ = aᵢS − bᵢT` and runs the
relation search (Gram-matrix verdict first, then bounded group searches and
the height-ratio fallback); **Demo A′** demonstrates the ECDLP pipeline with
the constructed relation −5·Q₁ + Q₂ = O (T_hard = 5S) → m = 5; **Demo B** does
the full 10-coefficient cubic lift through 9 combinations, converts to a
Weierstrass model, and reports the height-Gram verdict (independence =
Masser's obstacle).

## Verified results (Sage 10.10, `run6.out`)

* T_easy = (110,15) = **59·S** and T_hard = (140,71) = **5·S** in E(F₂₅₇).
* §1: the slide's lift is reproduced exactly (α = −5186/103,
  β = 36096/103); Ŝ, T̂ are independent (Gram det ≈ 49.2).
* Demo A: seeds 2-4 give independent lifts (Masser); the seed-5
  lift is *dependent*: Q̂₃ + Q̂₄ = O with Q₃ = (8,129), Q₄ = (8,128) = −Q₃
  mod p — the relation search finds it and the ECDLP step returns
  **(−256)S = (−183)T_easy ⇒ m = 59**, matching T_easy = 59·S.
* Demo B: the unique 10-coefficient cubic lift through 9 combinations, its
  Weierstrass model, and all 9 lifted points verified on E′(ℚ); they are
  independent (Gram det ≈ 4.3·10¹³) — Masser's obstacle.
* §3: T̂ = 5·Ŝ verified; T̂ mod 257 = (140,71); ĥ(T̂)/ĥ(Ŝ) = 25 = 5².
* §4: 53·Ŝ has 2569-digit coordinates ("thousands of digits" ✓);
  ĥ(53·Ŝ) = 53²·ĥ(Ŝ) verified.

**§3  The Hard Lifting Method (slides 20–21).**  Verifies the slide's
`Ê : Y² = X³ + 23X − 503`, `Ŝ = (7,1)`, and the huge rational point
`T̂ = (62394310869880049863559/8736078981416085105625, …)`: it is on Ê,
`T̂ = 5·Ŝ`, and `T̂ mod 257 = (140,71) = 5S` — the ECDLP answer m = 5.  Also
shows the height method: ĥ(T̂)/ĥ(Ŝ) = 25 = 5² → m = 5.

**§4  The obstacle (slide 22).**  ĥ(T̂) = m²ĥ(Ŝ) (verified), bit lengths of
T̂'s coordinates, the m = 53 example ("thousands of digits" — verified), and
the scaling to p ≈ 2¹⁶⁰: writing down T̂ takes O(p²) bits.

**§5  Summary (slide 23).**  The four faces of lifting.

## Notes

* In Sage 10, `P.height()` is the Néron–Tate canonical height and
  `E.height_pairing_matrix(pts)` computes the Gram matrix of pairings;
  `E.rank()` (Simon two-descent) and even mwrank are slow for the large
  rational coefficients arising here, so rank is *not* computed — the Gram
  determinant decides independence (and lower-bounds the rank) instead.
* `mwrank` via `E.mwrank('-v0 -l')` on a minimal model is available
  (`rank_mwrank`) but unused in the demos for speed.
* Known degenerate cases are handled: the cubic lift is rejected unless it
  is a p-adic deformation of E; if the X²Y coefficient c₁ vanishes the
  conversion takes the cubic-Δ branch (complete the cube, rescale
  X = A·s + B/3, Y = A·w — verified on a synthetic example); if a lifted
  point lies on the tangent at the chosen origin, the next seed is tried.