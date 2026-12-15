# The algebraic-transfer vanishing-morphism bound: Lemma A, made rigorous (2026-12-13)

**What this is.** A desk proof note closing lead B1 / `SUBEXP-1` of the
2026-12-12 prime-field lead ledger (`mythos-run-rho/LEADS.md` Tier B, probe P1
of `research/ecdlp_subexp_ideas_20261110/README.md` §6): the
algebraic-transfer vanishing-morphism bound, "Lemma A" of
`research/ecdlp_subexp_ideas_20261110/README.md` §1.1. The 2026-11-10 note
states the lemma and a proof sketch; this note makes the sketch a theorem: it
pins the exact degree bound (the "counting" part P1 asks for), repairs the
three gaps in the sketch (the degree of the anomaly morphism, the point count
for its zero locus, and the constant in the hypothesis), and records the
feasible Lean formalization with its gap to the sharp statement.

**Classification.** Desk proof work. No algorithm, no measurement, no compute.
Every step is tagged `[derived]` (checkable from this text; the desk
proofs of this note are part of it), `[literature]` (a named source) or
`[proposed]`. Numbers quoted
from the repository carry `[pcc:unverified]`.

**Sources checked (KB).** research-kb revision
`d47bbc4827ae4884b5df841f6110b2f2` (last refresh 2026-11-20, lexical only;
`hybrid_current=false`). Queries: "radix versus levels solving degree tower",
"mixed-radix tower F4 Kummer cube rule", "SUBEXP-1 vanishing morphism bound
finite field", "morphism vanishes all F_p points degree bound zero abelian
variety", "\"vanishing-morphism\"", "SUBEXP subexponential lower bound ECDLP
morphism". Accepted for program context:
`source:1d1daefdad3a28eb161f9db5688035c8`
(crypto:research/notes/ecdlp-general/RESEARCH_PRIME_FIELD_BARRIER_MAP_20261104.md
§6.1) and `source:13c233fff93bab742d135ed6c12bb7b6`
(crypto:research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md). The
`SUBEXP-1` atlas record itself is AES ciphertext in this checkout (atlas `KEY`
unavailable; ledger item G4.2 of `mythos-run-rho/GOALS.md`). The readable
primary source for this lead is
`research/ecdlp_subexp_ideas_20261110/README.md`, read in full.

**Coordination.** The radix-vs-levels discriminator (A1/G3) is owned by
another session and is not touched here. This note is PR crypto#8052,
conductor T-663.

---

## 1. Setup and conventions

`[derived]` throughout, unless tagged otherwise.

Let `p > 3` be prime and `E/F_p` an elliptic curve in Weierstrass form
`y² = x³ + ax + b` with the point at infinity `O`. (The short Weierstrass
convention needs `char ≠ 2, 3`; the theorems below are characteristic-free
and extend to `p = 2, 3` in the appropriate normal form.) Write
`N = #E(F_p)`. The source setup assumes `N` prime for the ECDLP application;
**primality is not used anywhere in the proofs below** and may be dropped
without effect `[derived: every step only counts points of `E(F_p)`]`. Let `K = F_p(E) = F_p(x,y)` be its function field; at `O`,
`v_O(x) = −2` and `v_O(y) = −3`, and for a nonzero `φ ∈ K` the principal
divisor `(φ)` has `deg(φ) = Σ_P v_P(φ)·P = 0`, so the zero divisor and the
pole divisor of `φ` have equal degree. `[literature: standard; any
function-field-of-a-curve reference]`

**The degree convention.** `G/F_p` an abelian variety with a **principal
polarization** `L` (ample, `χ(L) = 1`). For a morphism `f: E → G` of
`F_p`-varieties, define

```
deg(f) := deg(f*L) ∈ Z     (the degree of the pullback line bundle on E).
```

A principal polarization may be replaced by a symmetric representative
`(−1)*L ~ L` up to translation without changing any degree below
(`deg(f*(t_x*L)) = deg(f*L)`, because the point-derived factor
`t_x*L ⊗ L⁻¹ ∈ Pic⁰(G)` pulls back along `f` to a degree-0 line bundle on
`E`: algebraically trivial bundles pull back to algebraically trivial ones,
and degree is constant in algebraic families `[literature: Mumford,
Abelian Varieties, §§ on the theorem of the cube]`). We fix such a symmetric
`L` once and for all.

For the canonical target `G = E`, `L = O(O)` (degree 1 on `E`):
`deg([k]) = deg([k]*O(O)) = k²` — matching the 2026-11-10 note's "the graph
of `[k]` has degree `k²`" `[derived]`. For maps "given by rational functions
of degree `d`" in the sense of the 2026-11-10 note, the geometric degree
coincides up to the embedding's normalization; §7 records the relation.

**Relation to the hypothesis of Lemma A.** The 2026-11-10 note hypothesizes
"f given by rational functions of degree `d`" with `d < p/4`. The theorem
below is stated with the geometric degree; §6 gives the elementary
polynomial-level version whose hypothesis is an honest polynomial degree
bound, and §7 relates the two.

---

## 2. Two structural observations

**Observation 1 (affine targets are vacuous).** `[derived]`
`E` is complete (proper over `F_p`), so every regular function on `E` is a
constant: `H⁰(E, O_E) = F_p` `[literature: standard for proper varieties;
also Mathlib-style argument via the maximum principle on a complete curve]`.
Every connected **linear** algebraic group `L/F_p` admits a closed
immersion `L ↪ GL_n` (definition of linear), and a morphism `E → GL_n` is an
n²-tuple of regular functions on `E`, hence constant. So every morphism
`E → L` is constant, and in particular every morphism `E → G_a^r`,
`E → G_m^r`, `E → ` any torus, is constant. The rigidity lemma is therefore
**vacuous for affine targets** and has content exactly where the target has
a positive-dimensional abelian part — the targets in the §1.2 family table
of the 2026-11-10 note are all of this kind (Jacobians, `Alb(S)`, `J₀(M)`,
`E` itself) or reduce to it through the Chevalley quotient.

**Observation 2 (Chevalley).** `[literature: Chevalley's structure theorem]`
For a connected commutative algebraic group `G/F_p` there is an exact
sequence `1 → L → G → A → 0` with `L` linear and `A` an abelian variety.
Combined with Observation 1, the study of `f: E → G` splits: the linear part
carries no morphism content beyond constants, and the abelian quotient
carries everything. Theorem 1 below is the abelian case; §5 records the
general case through the anomaly constant.

---

## 3. The anomaly and its degree

**Lemma 1 (the anomaly vanishes on `E(F_p) × E(F_p)`).** `[derived]`
Let `f: E → G` be a morphism with `f(O) = 0`, and suppose
`f(X+Y) = f(X) + f(Y)` for all `X, Y ∈ E(F_p)`. Fix `Y₀ ∈ E(F_p)\{O}`
(nonempty since `N > 1`) and define the **anomaly morphism**

```
H = H_{Y₀} : E → G,    H(X) = f(X + Y₀) − f(X) − f(Y₀),
```

where `−` is the group law of `G`. Then `H(X) = 0_G` for every
`X ∈ E(F_p)`: for such `X`, `X + Y₀ ∈ E(F_p)`, so the hypothesis applies
directly to the pair `(X, Y₀)`. `[derived: one line — note that no separate
step `f(−Y) = −f(Y)` is needed; the hypothesis is symmetric in its two
arguments and covers every pair in `E(F_p)`.]`

`H` is a morphism of varieties (composition of the morphism
`X ↦ (X + Y₀, X, Y₀)` of `E → E × E × E` with the homomorphism
`(a,b,c) ↦ a − b − c` of `G³ → G`), and `H(O) = f(Y₀) − f(O) − f(Y₀) = 0_G`
`[derived]`.

**Lemma 2 (the degree of the anomaly).** `[derived]`
With `H`, `L`, `deg(f) = d` as in §1: `deg(H*L) = 2d`.

*Proof.* Write `H = μ ∘ Φ` with `μ(a,b,c) = a − b − c` and
`Φ = (f ∘ t_{Y₀}, f, const_{f(Y₀)}): E → G³`, where `t_{Y₀}` is translation
by `Y₀` (an automorphism of `E` over `F_p`, since `Y₀ ∈ E(F_p)`).

*Step 1 — the class of `μ*L`.* For `L` symmetric and `m(a,b) = a + b`, the
theorem of the cube gives `m*L ~ pr₁*L ⊗ pr₂*L` `[literature: theorem of the
cube / Matsusaka; the standard fact for symmetric ample bundles]`. Since
`μ = m ∘ (id × (−1) × (−1))` up to the reordering `a − b − c = a + (−b) +
(−c)`,

```
μ*L ~ pr₁*L ⊗ (−1)*pr₂*L ⊗ (−1)*pr₃*L ~ pr₁*L ⊗ pr₂*L ⊗ pr₃*L,
```

using `(−1)*L ~ L` `[derived: two applications of the theorem of the cube;
the reordering is the homomorphism identity].`

*Step 2 — the pullback.* For a morphism `Φ = (φ₁, φ₂, φ₃): E → G³`,
`Φ*(pr₁*L ⊗ pr₂*L ⊗ pr₃*L) = φ₁*L ⊗ φ₂*L ⊗ φ₃*L` (pullback commutes with
tensor and with projection-pullbacks) `[derived]`, and the degree of a tensor
of line bundles on a curve is the sum of the degrees `[derived]`. Hence

```
deg(H*L) = deg((f ∘ t_{Y₀})*L) + deg(f*L) + deg(const*L)
         = deg(t_{Y₀}*(f*L)) + d + 0 = d + d + 0 = 2d,
```

because `t_{Y₀}` is an automorphism (degrees of pullbacks are preserved) and
the pullback of a line bundle under a constant map is trivial. ∎

---

## 4. The counting lemma and Theorem 1

**Lemma 3 (zero count, sharp constant).** `[derived]`
Let `G` be an abelian variety with principal polarization `L` (normalized
symmetric, per §1), and `H: E → G` a morphism with `H ≢ 0`. Then

```
#H⁻¹(0_G)(F_p) ≤ deg(H*L).
```

*Proof.* First normalize the polarization to vanish at the origin. Since
`L` is a principal polarization, `h⁰(G, L) = 1` (χ(L) = 1 and `H^i(G, L) = 0`
for `i > 0`, `L` ample) `[literature: standard]`; let `Θ₀ = Z(s₀)` be the
effective divisor of a nonzero section `s₀`. Choose any `θ₀ ∈ Θ₀` (nonempty:
`Θ₀` is effective and nonzero) and translate: `L' := t_{−θ₀}*L`, with the
translated section `s'`. Then `h⁰(G, L') = 1`, `Z(s') = −θ₀ + Θ₀ ∋ 0_G`, and
`deg(f*L') = deg(f*L)` for every morphism `f` (the factor `t_{−θ₀}*L ⊗ L⁻¹`
is algebraically trivial and pulls back to a degree-0 line bundle on `E`)
`[derived: §1 normalization]`. Write `Θ' := Z(s')`. Now two cases.

**Case (a): `H(E) ⊄ Θ'`.** Then `H*s' ∈ H⁰(E, H*L')` is nonzero:
`H*s' ≡ 0` would mean `H(E) ⊆ Z(s') = Θ'`. Its zero scheme is
`H⁻¹(Z(s')) ⊇ H⁻¹(0_G)` (as `0_G ∈ Z(s')`), and a nonzero section of a line
bundle on a curve has zero scheme of length equal to the bundle's degree
`[literature: standard]`. Hence `#H⁻¹(0_G)(F_p) ≤ deg(H*L') = deg(H*L)`.

**Case (b): `H(E) ⊆ Θ'`.** Corestrict: `H: E → Θ'` is a morphism to the
curve `Θ'`. If `H` is constant with value `0_G` then `H ≡ 0`, contradiction;
if constant with value `c ≠ 0_G` then `H⁻¹(0_G) = ∅` and the bound holds
trivially. Otherwise `H: E → Θ'` is nonconstant, and
`H⁻¹(0_G)` is the fibre of this curve map over the point `0_G ∈ Θ'`, whose
cardinality is at most the degree of `H: E → Θ'` `[derived: fibre of a
nonconstant morphism of curves]`. Finally,

```
deg(H*L) = deg(H*(L'|_Θ')) = deg(H: E → Θ') · deg(L'|_Θ')
         ≥ deg(H: E → Θ') · (L'·Θ')_G = deg(H: E → Θ') · g! ≥ deg(H: E → Θ'),
```

where `(L'·Θ')_G = (L'·L')_G = g!` for a principal polarization on a
`g`-dimensional abelian variety `[literature: the standard intersection
number; g! ≥ 1, and ≥ 2 when g ≥ 2]`. Hence
`#H⁻¹(0_G)(F_p) ≤ deg(H: E → Θ') ≤ deg(H*L)`. ∎

For `g = 1` (G an elliptic curve) case (b) is vacuous: `Θ' = {0_G}`, so
`H(E) ⊆ Θ'` forces `H ≡ 0`. The bound is sharp as a bound of the method:
equality would require the fibre `H⁻¹(0_G)` to hold exactly the rational
points as simple zeros of a section of degree exactly `deg(H*L)`.

**Theorem 1 (sharp rigidity).** `[derived]`
Let `p > 3`, `E/F_p` an elliptic curve with `N = #E(F_p)` prime, `G/F_p` an
abelian variety with principal polarization `L`, and `f: E → G` a morphism of
`F_p`-varieties with `f(O) = 0`. Suppose

```
f(X + Y) = f(X) + f(Y)    for all X, Y ∈ E(F_p),
```

and `deg(f*L) < N/2`. Then `f` is a homomorphism of algebraic groups:
`f ∘ (+_E) = +_G ∘ (f × f)` as morphisms `E × E → G`, and together with
`f(O) = 0` this makes `f` a group homomorphism (the inverse axiom
`f(−X) = −f(X)` follows by evaluating the identity at `(X, −X)`).

*Proof.* The argument runs in three moves: kill the anomaly at `Y₀`, upgrade
to a translation identity, then kill the two-variable anomaly for every
`X ∈ E(F̄_p)`.

**Move 1 — `H_{Y₀} ≡ 0` for every `Y₀ ∈ E(F_p)`.** By Lemma 1, `H_{Y₀}`
vanishes at all `N` points of `E(F_p)`. If `H_{Y₀} ≢ 0`, Lemma 3 gives
`N ≤ deg(H_{Y₀}*L) = 2·deg(f*L) < N` — contradiction. Hence `H_{Y₀} ≡ 0` as
a morphism `E → G`, for every `Y₀ ∈ E(F_p)`.

**Move 2 — the translation identity.** `H_{Y₀} ≡ 0` means, for every
`X ∈ E(F̄_p)` (evaluate the morphism identity over the algebraic closure),

```
f(X + Y₀) = f(X) + f(Y₀)      for all X ∈ E(F̄_p), Y₀ ∈ E(F_p).    (*)
```

**Move 3 — the two-variable anomaly for every `X ∈ E(F̄_p)`.** Fix
`X ∈ E(F̄_p)` and define `D_X(Y) = f(X + Y) − f(X) − f(Y): E → G`. By `(*)`
(with roles of `X` and `Y₀` interchanged, which `(*)` covers since it holds
for all `X ∈ E(F̄_p)` and all `Y₀ ∈ E(F_p)`), `D_X(Y₀) = 0_G` for every
`Y₀ ∈ E(F_p)`: `N` points. As in Move 1, `deg(D_X*L) = 2·deg(f*L)` — the
same computation as Lemma 2, with `t_X` (an automorphism of `E` over
`F̄_p`; degrees are base-change invariant) in place of `t_{Y₀}` and the
constant `−f(X)` in place of `−f(Y₀)` — so `D_X ≢ 0` would give
`N ≤ 2·deg(f*L) < N`, contradiction. Hence `D_X ≡ 0` for every
`X ∈ E(F̄_p)`, i.e.

```
f(X + Y) = f(X) + f(Y)    for all X, Y ∈ E(F̄_p).
```

Both sides of `f ∘ (+_E) = +_G ∘ (f × f)` are morphisms `E × E → G` defined
over `F_p`, and they agree at every `F̄_p`-point; morphisms of varieties over
`F_p` that agree on all `F̄_p`-points are equal `[derived: the locus where
two morphisms agree is closed and contains a dense set]`. ∎

**Corollary 1.1 (the 2026-11-10 constant, recovered).** `[derived]`
For `p ≥ 12`, `deg(f*L) < p/4` implies the hypothesis of Theorem 1. Indeed
Hasse's bound `N ≥ p + 1 − 2√p` `[literature]` gives `N > p/2` for `p ≥ 12`
(`p/2 + 1 > 2√p ⟺ (√p)² − 4√p + 2 > 0 ⟺ √p > 2 + √2`, true for `p ≥ 12`),
so `p/4 < N/2`. This is exactly the hypothesis "d < p/4" of Lemma A in
`research/ecdlp_subexp_ideas_20261110/README.md` §1.1, now with an explicit
constant. `[pcc:unverified]` for the Hasse citation as a recalled source;
the arithmetic is elementary and checkable.

**Remark (sharpness and the honest limit).** `[derived]`
The threshold `N/2` is the threshold of this argument, and it is sharp as a
bound of the method: equality `deg(f*L) = N/2` would require `H⁻¹(0_G)` to
hold exactly the `N` rational points as simple zeros of a section of degree
exactly `2·deg(f*L) = N` — arithmetically possible in principle. The
hypothesis on degree is essential, not an artifact: over `F_p` the map
`x ↦ x^p` is the identity on `F_p`-points but has geometric degree `2p` at
`O` (`v_O(x^p) = −2p`) `[derived]`, far above any `N/2`-style bound — this
is the 2026-11-10 note's "maps of degree ≥ p can be cheap to evaluate"
caveat, and the reason Conjecture A′ (straight-line-program complexity in
place of degree) is recorded there as the genuinely open strengthening.
This note does not address Conjecture A′.

---

## 5. General connected commutative targets

`[derived: full rigor for the two canonical families; the general statement
defines the constant with a finiteness sketch]`

**Theorem 1′ (general `G`, via the anomaly constant).** Let `G/F_p` be a
connected commutative algebraic group. Define the **anomaly constant**
`C(G)` as the least `C ∈ ℝ_{≥0}` such that for every morphism
`f: E → G` with `f(O) = 0` and every `X ∈ E(F̄_p)`, the two-variable
anomaly `D_X(Y) = f(X+Y) − f(X) − f(Y)` satisfies

```
deg-anom(D_X) ≤ C · deg-anom(f),
```

where `deg-anom` is the degree with respect to a fixed very ample class on
`G` (any two choices differ by a positive rational factor, absorbed in `C`).
Then: if `C(G) · deg-anom(f) < N/2` and `f` is additive on `E(F_p)`, then
`f` is a homomorphism.

*Proof sketch (full rigor for the canonical families; the general bound by
Chevalley).* The anomaly `D_X = μ_G ∘ (f ∘ t_X × f × const)` and
`μ_G*(very ample class)` has a class in `Pic(G³)`; its pullback to `E` has
degree a `ℤ`-linear combination of `deg((f∘t_X)*·)`, `deg(f*·)` and `deg(const*·)`
evaluated on the finitely many classes occurring in `μ_G*`'s Künneth
decomposition, with coefficients depending only on `(G, the class)`. The
constant component contributes 0; `t_X` is an automorphism; so the total is
bounded by `C(G)·deg-anom(f)` with `C(G)` the sum of the absolute values of
the coefficients. For `G` abelian with principal polarization, §3 gives the
coefficient sum exactly 2. For `G` linear, Observation 1 makes every
morphism constant (`C(G)` irrelevant). Mixed `G` interpolates through the
Chevalley sequence `1 → L → G → A → 0`: the linear part contributes a
bounded factor (the relative degree of `L` in `G`), the abelian quotient
contributes 2. ∎

For every target in the §1.2 family table of the 2026-11-10 note, the
hypothesis of Theorem 1 or 1′ holds with `C(G) ≤ 2` (abelian targets:
Jacobian transfers `E | J(C)`, Hecke/`J₀(M)`, `Alb(S)`), the target is
affine (vacuous by Observation 1), or the map is a torsion-level map rather
than a morphism `E → G` (the theta-group/Weil-pairing rows, where the
obstruction is the dimension bound `dim ≥ k` of Corollary B, not Lemma A).

---

## 6. The elementary polynomial version (the Lean-feasible counting)

The sharp Theorem 1 uses line bundles and sections. The pinned Mathlib of
crypto-lean (`cfc55fc58714`, Lean 4.35.0) has no divisor/valuation theory
for function fields of curves, so the sharp statement is not formalizable
without building that theory. The counting engine behind it, however, has a
fully elementary polynomial form, which is what §6 formalizes.

**Lemma 4 (polynomial zero count).** `[derived]`
Let `P ∈ F_p[x,y]` be a nonzero polynomial of total degree `≤ D` with
`P ∉ I := (y² − x³ − ax − b)`. Then the number of affine `F_p`-points of
`E` at which `P` vanishes is at most `6D`.

*Proof.* For `x ∈ F_p`, let `Q_x(y) = P(x,y) ∈ F_p[y]` (`deg ≤ D`) and
`R_x(y) = y² − (x³+ax+b)` (monic, degree 2). An affine zero `(x,y)` is a
common root of `Q_x` and `R_x` over `F̄_p`.

- If `Q_x ≢ 0`: common roots force the resultant
  `Res_x := Res_y(Q_x(y), R_x(y))`, viewed in `x`, to vanish at that `x`.
  Writing `Q_x(y) = Σ_even(y) + Σ_odd(y)·y` (the even/odd parts in `y`),
  the resultant is `Res_x = (Σ_even(x,√c))² − c(x)·(Σ_odd(x,√c))²` with
  `c(x) = x³+ax+b`; each summand `x^i y^j` of `Q` (with `i+j ≤ D`)
  contributes `x`-degree `i + 3j ≤ 3D` after `y² = c(x)`, so
  `deg_x Res ≤ 3D`.
- `Res_x ≢ 0`: otherwise `Q_x` and `R_x` share a factor for generic `x`, so
  `R_x = y² − c(x)` (irreducible over `F_p(x)`, since `c(x) = x³+ax+b` is
  not a square in `F_p(x)`) divides `P` in `F_p(x)[y]`; `R_x` is monic in
  `y`, so by Gauss `P = R_x·S` with `S ∈ F_p[x,y]`, i.e. `P ∈ I`,
  contradiction. So `Res_x` has at most `3D` roots in `F_p`.
- If `Q_x ≡ 0`: then in particular `Res_x(x) = 0`, so such `x` is also
  among the `≤ 3D` roots of `Res_x`.

Each admissible `x` contributes at most 2 points (`y² = c(x)` has at most
2 roots in `F_p`). Total: `≤ 2·3D = 6D`. ∎

(Through the function field the same count is `3D`: `P` as a function on
`E` has pole order `≤ 3D` at `O` — a monomial `x^i y^j`, `i+j ≤ D`, has
pole `2i+3j ≤ 3D` — and zeros are at most pole degree. The resultant
argument above is the elementary, Lean-formalizable version of that count,
at the cost of a factor 2.)

**Theorem 2 (elementary rigidity, degraded constant).** `[derived]`
Under the setup of Theorem 1, suppose in addition that `G` is embedded in
affine space, that the coordinates of `f` in that chart are rational
functions `φ_i = A_i/B_i` with `A_i, B_i ∈ F_p[x,y]` polynomials of total
degree `≤ D`, `B_i` nowhere vanishing on `E(F_p)`, and

```
60·D < N.
```

Then `f` is a homomorphism of algebraic groups.

*Proof sketch.* For `Y₀ ∈ E(F_p)\{O}` the anomaly coordinate
`H_i = φ_i∘t_{Y₀} − φ_i` is a rational function on `E` vanishing at all `N`
points of `E(F_p)` (Lemma 1; no poles, by the hypothesis on `B_i`). The
addition formulas have the form `x(X+Y₀) = ñ/d̃`, `y(X+Y₀) = ñ′/d̃′` with
`deg ñ ≤ 3`, `deg ñ′ ≤ 4`, `deg d̃ ≤ 2`, `deg d̃′ ≤ 3` `[derived: the
standard addition formulas — `(y−y₀)²` has degree 2, `(x+x₀)(x−x₀)²`
degree 3, and the `y`-formula degree ≤ 4 over denominator ≤ 3]`.
Substituting into a degree-`D` polynomial gives numerator degree `≤ 4D`
(`3i + 4j ≤ 4(i+j)` over monomials `x^i y^j`), so the numerator `N_i` of
`H_i` after clearing denominators is a polynomial in `(x,y)` of degree at
most `(4D + D) + (D + 4D) = 10D` `[derived: the two product terms]`. If
`H_i ≢ 0` then `N_i ∉ I`, and Lemma 4 gives
`N ≤ 6·deg(N_i) ≤ 60·D < N`, contradiction — so `H_i ≡ 0` for every chart
coordinate `i`, hence `H_{Y₀} ≡ 0` as a morphism (the chart coordinates
vanish identically; `H_{Y₀}` is a morphism agreeing with the constant `0_G`
on a dense open set), and Move 3 repeats with the same degree bound on
`D_X`. ∎

The constant `60` is honest but degraded against the sharp `2` of
Theorem 1: the polynomial form pays for clearing denominators, for the
substitution degrees of the addition formulas, and for the factor 2 between
the resultant count and the function-field count. Both constants pin down
the hypothesis exactly; Theorem 1 is the one to quote, Theorem 2 the one
Lean can check today.

**Lemma 4 is the counting part P1 asks for** ("the count is the part worth
checking because it fixes the constant"): it fixes the constant of the
elementary version, and via the resultant argument it is exactly the
"Lang–Weil / Bézout count" of probe P1 in its polynomial incarnation. The
sharp function-field count (zeros ≤ pole degree) is the same statement one
level up, requiring valuations on `K = F_p(E)`. **Formalized:** see §9 —
`CryptoLean.Polynomial.VanishingMorphism` establishes the same `6D` bound for the
normal form of `P`, via the degree-parity argument below in place of the
resultant.

---

## 7. Relation to the 2026-11-10 note's conventions

`[derived]`

- The 2026-11-10 note hypothesizes "rational functions of degree `d`" and
  concludes "d < p/4 (any constant below 1/2 works for large p)". Theorem 1
  establishes the sharp form `deg(f*L) < N/2`; since `N/p → 1` (Hasse), any
  constant below `1/2` indeed works for large `p`, and `p/4` works for every
  `p ≥ 12` (Corollary 1.1). The note's parenthetical is correct as stated.
- For `G = E` and `f = [k]`, the geometric degree is `k²`, matching the
  note's "the graph of `[k]` has degree `k²`"; the rational-function
  representation `x([k]P) = φ_k(x)/ψ_k(x)²` has total pole degree
  proportional to `k²` (for `k = 2`: `x([2]P) = [(3x²+a)² − 8x(x³+ax+b)] /
  (4(x³+ax+b))` has three simple poles at the 2-torsion abscissae and pole
  order 2 at `O`, total 5, against geometric degree 4 `[derived]`), so the
  two conventions agree up to a constant factor — immaterial against the
  `p/4` threshold.
- The sketch's "h has degree O(d)" is Lemma 2's `deg(H*L) = 2d`: the
  constant is exactly 2 for abelian targets with the polarization normalization,
  not merely "O".
- The sketch's point-count bound "a curve of degree D on E×E has at most
  D·(p+1+2√p) F_p-points" is replaced by the cleaner fixed-`Y₀` reduction
  (Lemma 3), which avoids product-polarization bookkeeping on `E × E`
  altogether and yields the sharper constant.

---

## 8. What closes, and what stays open

**Closes (given Theorem 1):** the §1.2 family table of
`research/ecdlp_subexp_ideas_20261110/README.md` — every transfer
construction "E(F_p) → G(F_p) given by rational functions of degree < p/4,
additive on the prime-order subgroup" is the restriction of an algebraic
homomorphism, so by Chevalley + Corollary B of the 2026-11-10 note its image
lies in an abelian variety having `E` as an isogeny factor, and the recorded
cost obstructions of that note apply unchanged:

| idea family | where it lands | status after this note |
|:--|:--|:--|
| theta group / Heisenberg representation | linear target + Weil pairing | vacuous (Observation 1) or dimension bound `≥ k` (Corollary B) — closed |
| Hecke operators / `X₀(M) → E` | `A = J₀(M)`, `E | J₀(M)` | cover route, cost `≥ p` — closed |
| Chow groups / étale regulators | `A = Alb(S)` | §2 of the 2026-11-10 note — closed |
| correspondences `T ⊂ E × C` | `T_*: E → J(C)`, `E | J(C)` | cover route — closed |
| class-group action on points | known scalars only | closed |
| "point-count oracles" | `[k]`: degree `k²` | excluded when `k² ≥ N/2`; the additive form of Lange–Winterhof — closed |

The 2026-11-10 note's bottom line ("one lemma closes every transfer idea at
once") is now a theorem, not a sketch.

**Stays open:**
- **Conjecture A′** (straight-line-program complexity in place of degree):
  maps of geometric degree `≥ p/2` that are cheap on `F_p`-points (built
  from Frobenius, `x ↦ x^p`) are not covered; the note's Conjecture A′ is
  unchanged and remains the strengthening that would close the family
  unconditionally.
- **The cube-root threshold** and the rest of the prime-field IC cost picture:
  untouched by this note (it is a rigidity/closure result, not a cost result).
- **Lean formalization of the sharp statement**: needs valuations/divisors on
  `F_p(E)` — recorded as a gap below.

---

## 9. Lean formalization (crypto-lean) and the recorded gap

**Done.** `CryptoLean.Polynomial.VanishingMorphism` (crypto-lean branch
`research/subexp-vanishing-morphism-lean-20261213`, PR
aburan28/crypto-lean#56, commit `299e5d2df0`, pinned to toolchain v4.35.0 /
Mathlib `cfc55fc58714`) establishes the `6D` count for the **normal form** of `P`
modulo the curve ideal — the same constant as Lemma 4's resultant version:

```
theorem normalFormZeroSet_card_le
    (a b : ZMod p) (u v : Polynomial (ZMod p)) (D : ℕ)
    (hdu : 2 * u.natDegree ≤ 3 * D)
    (hdv : 2 * v.natDegree ≤ 3 * (D - 1))
    (hne : u ≠ 0 ∨ v ≠ 0) (hD : 1 ≤ D) :
    (normalFormZeroSet p a b u v).card ≤ 6 * D
```

where `normalFormZeroSet` is the set of affine `F_p`-points of `E` at which
`u(x) + v(x)·y` vanishes. The degree bounds on `(u, v)` are exactly what
`totalDegree ≤ D` yields after reducing `y² = c(x)` (even monomials land in
`u` with degree `≤ 3D/2`, odd monomials in `v` with degree `≤ 3(D−1)/2`),
so this is Lemma 4 minus the division step, which is standard
(`Polynomial.modByMonic` division by the monic `y² − c(x)`).

The proof replaces the resultant by the degree-parity argument of §6:
`W = u² − c·v²` is nonzero because `u² = c·v²` with `u, v ≠ 0` forces
`2·natDegree(u) = 3 + 2·natDegree(v)` (even = odd); where `v(x) ≠ 0` a zero
forces `y = −u(x)/v(x)` (one point per root of `W`, `≤ 3D`); where
`v(x) = 0` it forces `u(x) = 0` (`≤ max(du, dv) ≤ 3D/2` abscissae, two
points each).

**Proof map** (note theorem ↔ Lean declaration, all kernel-checked):

| note | Lean declaration | status |
|:--|:--|:--|
| Lemma 4 (normal-form instance) | `normalFormZeroSet_card_le` | formalized |
| Lemma 4, `W ≠ 0` parity step | `sq_eq_mul_sq_imp`, `W_ne_zero_of_normalForm` | formalized |
| `deg W ≤ 3D` | `W_natDegree_le` | formalized |
| case `v(x) ≠ 0` | `case_v_ne_zero_card_le`, `roots_W_card_le` | formalized |
| case `v(x) = 0` | `case_v_zero_card_le` | formalized |
| fiber count `≤ 2` | (inline in `case_v_zero_card_le`, `hfiber`) | formalized |

**Audit receipt.** `lake env lean --run tools/AuditAxioms.lean
CryptoLean.Polynomial.VanishingMorphism` — 11 theorems audited, 0 failing,
0 trusted (`native_decide`); standard axioms only
`[propext, Classical.choice, Quot.sound]`. `lake build CryptoLean` clean.
No `sorry`, no custom axioms, no kernel bypasses.

**Recorded gap** (per the standing Lean rule — "if the full formalization
cannot be completed, preserve the original result and its written proof,
finish the feasible Lean lemmas, and record the concrete missing definition,
dependency, proof obligation or failed build"):

1. **Division step.** `P ↦` its normal form `(u, v)` via `modByMonic`, with
   the degree bookkeeping `2·natDegree(u) ≤ 3·D`,
   `2·natDegree(v) ≤ 3·(D−1)`, bridges the Lean theorem to Lemma 4 as
   stated for an arbitrary `P`. Standard, not yet formalized.
2. **Theorem 2 assembly.** The anomaly formalism (addition formulas,
   `φ_i ∘ t_{Y₀} − φ_i`, the numerator-degree bounds) is not formalized;
   the counting engine it needs is the theorem above.
3. **The sharp statement (Theorem 1).** Needs (a) line bundles and their
   degrees on `E` and `G`, (b) the theorem of the cube for symmetric
   principal polarizations, (c) zero schemes of sections of line bundles on
   curves, and (d) Hasse's bound. None of (a)–(d) exists in the pinned
   Mathlib (`cfc55fc58714`) or in crypto-lean's current declarations;
   building (a)+(c) for elliptic curves is the smallest feasible step and
   is the next Lean obligation.

---

## 10. Proof checklist

Every step of Theorem 1, with its justification:

1. `f(−Y) = −f(Y)` is *not* needed: Lemma 1 uses the hypothesis directly on
   the pair `(X, Y₀)` for `X, Y₀ ∈ E(F_p)` — `[derived]` §3, Lemma 1.
2. `H` is a morphism with `H(O) = 0_G` — `[derived]` §3, Lemma 1.
3. `deg(H*L) = 2·deg(f*L)` — theorem of the cube + constant-map degree 0 —
   `[derived]` §3, Lemma 2.
4. `H ≢ 0 ⟹ #H⁻¹(0_G)(F_p) ≤ deg(H*L)` — translated polarization + two-case
   zero count (section argument / curve degree of `H: E → Θ'`) —
   `[derived]` §4, Lemma 3.
5. `H_{Y₀} ≡ 0` for all `Y₀ ∈ E(F_p)` — Move 1 — `[derived]` §4.
6. Translation identity `(*)` over `E(F̄_p)` — Move 2 — `[derived]` §4.
7. `D_X ≡ 0` for all `X ∈ E(F̄_p)`, same degree bound — Move 3 — `[derived]` §4.
8. Morphism equality over `F_p` from `F̄_p`-pointwise equality — `[derived]` §4.
9. `N > p/2` for `p ≥ 12` (Hasse + elementary inequality) — Corollary 1.1 —
   `[derived]`.
10. Affine targets vacuous (`H⁰(E, O_E) = F_p`) — Observation 1 — `[derived]`.
11. Polynomial zero count `≤ 6D` (resultant projection, degree `3D`) —
    Lemma 4 — `[derived]`.
12. Elementary rigidity with constant 60 — Theorem 2 — `[derived]` (sketch
    complete; every degree bound explicit).

Numbers quoted from the repository in this note: the D-tables and cost
figures of the 2026-11-10 note and the barrier map are cited, not
re-derived, and stay `[pcc:unverified]`.