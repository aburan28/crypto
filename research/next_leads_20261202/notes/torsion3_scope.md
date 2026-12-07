# 3-torsion symmetrized summation polynomials — scope note

Date 2026-12-02. Scratch: `/Volumes/SSD990/llm/tmp/opencode/torsion3/`
(`t3.sage`, `t3b.sage`, `t3c.sage`, `vitse_talk_dlp14.pdf`, `huot_thesis.pdf`).
No repository files were modified.

Legend: **[established]** = argument or exhaustive computation given here;
**[derived]** = follows from a cited statement plus a short argument, not independently checked;
**[proposed]** = expectation, not established.

---

## 1. Novelty check

### 1.1 The "extended version" does not exist

**[established — negative search]** I found no extended, journal, or arXiv version of FHJRV.

- The EUROCRYPT 2014 chapter is the only publication: LNCS 8441, pp. 40–57,
  DOI `10.1007/978-3-642-55220-5_3`, <https://link.springer.com/chapter/10.1007/978-3-642-55220-5_3>.
  DBLP lists no journal version (`conf/eurocrypt/FaugereHJRV14` is the only record).
- HAL holds exactly one deposit, `hal-00935050v1` (submitted 2014-12-30), which is the
  EUROCRYPT preprint itself — <https://inria.hal.science/hal-00935050>. The HAL API
  (`api.archives-ouvertes.fr/search/?q=title_t:"symmetrized summation polynomials"`)
  returns a single record: `halId_s=hal-00935050`, `version_i=1`, `docType_s=COMM`,
  `producedDate_s=2014-05-11`. No v2, no journal article, no "extended" HAL id.
- The promised text is at `hal-00935050.txt:884-885`: *"The framework we have developed
  also applies to higher order torsion points, which will be more detailed in an
  extended version of this article."* Nothing else in the paper treats m > 2.
- Louise Huot's thesis (`tel-00925271`, 2013, <https://theses.hal.science/tel-00925271>)
  is the natural home for the extension. Its table of contents has **no** higher-torsion
  chapter: §6.2 is "Impact of a 2-torsion subgroup", §6.3 is "Action of the 4-torsion",
  §7 is characteristic 2 (`huot.txt:221-232`). Grep of the full text shows only
  2- and 4-torsion.

**[established — positive find]** The m = 3 material *does* exist, in a 37-slide invited talk
that was never turned into a paper: Vanessa Vitse, *Summation polynomials and symmetries
for the ECDLP over extension fields*, DLP 2014,
<https://www-fourier.univ-grenoble-alpes.fr/~viva/research/talks/Vitse_talk_DLP14.pdf>.
It contains, for ℓ = 3 with 3 | q−1:

- the family `E : y² = x³ + (x+a)²`, `T = (0,a)` of order 3, and
  `φ(x,y) = (√3·y + i(x+3a)) / (−√3·y + i(x+3a))` (slide 31 = PDF p. 94 of 110);
- the explicit third summation polynomial in `(s₁,s₂,e₃)` (same slide);
- the general invariant-ring statement `G_ℓ = (Z/ℓZ)^{k−1} ⋊ S_k`, generators
  `s₁,…,s_{k−1}, e_k` with `Y_i = X_i^ℓ` (slide 30), i.e. exactly the ring in §3 below;
- the claim (stated as a Proposition) that "this construction essentially yields all
  morphisms E → P¹ equivariant wrt. translation by a ℓ-torsion point", and that the
  ℓ | q+1 case is "very similar, except that the action on P¹ is less nice than z ↦ ζz";
- the characteristic-3 case (φ = y/x, `P₃ = 2a·e₁⁶ + e₁²s₂² + e₁³s₃ + 2s₂³`, and a
  fourth polynomial with "120 other terms"), and the ℓ = p case tied to the anomalous attack;
- the verdict: *"currently no gain over classical decomposition method except possibly for
  3-torsion in char. 3"* and *"larger degree for summation polynomials → harder
  decompositions"* (slides 36).

So: **the construction is not new** (it is in the 2014 slides), but **there is no paper,
no proof write-up, and no n ≥ 4 computation for the ℓ | q−1 case anywhere**.

### 1.2 Later work on degree-3 / ℓ-torsion symmetrized summation polynomials

**[established — negative search]** No later paper computes symmetrized summation polynomials
for a rational 3-torsion point. Searches: arXiv full-text API for `all:"summation
polynomials"` (60 hits, none on torsion-equivariant degree-3 maps), web searches on
"3-torsion summation polynomial", "higher order torsion symmetrized", eprint. The
Semantic Scholar citation list of the FHJRV DOI (`api.semanticscholar.org/graph/v1/paper/
DOI:10.1007/978-3-642-55220-5_3?fields=citations`) contains no such paper;
the closest items are Galbraith–Gebregiyorgis (char 2), Amadori–Pintore–Sala (prime
field), Tsakou–Ionica (below), and theses (Wallet 2016) that do not treat ℓ = 3.

Adjacent but **different** construction — must be cited to avoid a false novelty claim:
Tsakou–Ionica, *Index Calculus Attacks on Hyperelliptic Jacobians with Effective
Endomorphisms*, eprint 2021/721, <https://eprint.iacr.org/2021/721.pdf>. They build a
degree-3 map `µ = φ·φ∘ψ·φ∘ψ²` from an order-3 **endomorphism** ψ (not a 3-torsion
translation), observe degree `3·2^{n−1}` per variable, and use the resulting Z/3
invariance to "reduce the degree by a factor 3 in each variable". That factor-3 reduction
is *not* the (Z/3)^{n−1} action of §3, and it needs a 3-isogeny plus a 4-torsion point.

### 1.3 Bottom line for novelty

| item | status |
|---|---|
| extended version of FHJRV | **does not exist** (checked HAL, Springer, DBLP, arXiv, Huot thesis) |
| m = 3 morphism + P_{φ,3} formula | exists in Vitse's DLP 2014 slides, unpublished as a paper |
| general invariant ring for ℓ | stated in the same slides as a Proposition, no proof |
| n ≥ 4 for ℓ = 3, ℓ \| q−1 | **absent everywhere** |
| any cryptanalytic evaluation of ℓ = 3 | **absent**; the slides' own verdict is negative |

A paper that (a) shows the character/divisor structure, (b) computes n = 3, 4, 5 with
counts, and (c) states the degree law would be new *as a paper*, but it would be a
completion of the authors' own unpublished programme, not a new idea. This must be said
plainly in any write-up.

---

## 2. Construction of φ

### 2.1 The proposed route is impossible (this is the main technical correction)

**[established]** There is **no** φ ∈ L(3O) = span{1, x, y} with φ(P+T) = ωφ(P) for T ≠ O.

*Proof.* L(3O) = {f : div(f) ≥ −3(O)}, i.e. functions with a single pole at O of order
≤ 3. If φ(P+T) = ωφ(P), then the pole divisor of φ is invariant under translation by T:
poles(φ) − T = poles(φ). But a divisor supported only at O is not T-invariant, because
T ≠ O. Equivalently, τ_T^* does not preserve L(3O): τ_T^*x = x(P+T) has a pole at
P = −T (indeed x(−T+T) = x(O) = ∞), and −T = 2T ∉ {O}. Hence no 3×3 matrix of τ_T^*
on L(3O) exists, and the ω-eigenvector cannot be taken there. The same obstruction is
exactly why FHJRV's degree-2 case works: there φ = h∘x is **even**, φ(−P) = φ(P), so the
fiber is the [−1]-orbit and τ_T acts *within* fibers; for m = 3 no automorphism of E acts
within a fiber (ker φ = {O}, see §3.1).

### 2.2 The correct space and the 3×3 matrix

**[established]** Let T ∈ E[3](K)\{O}, ω ∈ K a primitive cube root, char K ≠ 3.

1. The orbits of ⟨T⟩ on E are the cosets Q + ⟨T⟩, each of size 3.
2. If φ(P+T) = ωφ(P), then div(φ) is ⟨T⟩-invariant, hence div_∞(φ) is a sum of cosets;
   since deg φ = 3 (FHJRV Prop. 3, `hal-00935050.txt:274-285`), div_∞(φ) = Q + ⟨T⟩ for a
   single coset. Conversely, for any coset D = Q + ⟨T⟩, the space L(D) is 3-dimensional,
   τ_T^* preserves it (D is T-invariant), and τ_T^* has order 3, so L(D) splits as
   χ₀ ⊕ χ₁ ⊕ χ₂ with eigenvalues 1, ω, ω². The ω-eigenspace is 1-dimensional and any
   nonzero element is a valid φ with pole divisor exactly D.
3. Hence the set of such φ (up to scalar) is a 1-parameter family, parametrized by
   D ∈ E/⟨T⟩ ≅ P¹. The slide's φ is one member.
4. **φ³ is ⟨T⟩-invariant**, i.e. φ³ ∈ K(E)^{⟨T⟩} = K(E′) for the 3-isogeny π: E → E′ = E/⟨T⟩.
   Equivalently φ is a Kummer cube root: K(E) = K(E′)(φ) with φ³ ∈ K(E′). **[established]**

**Concrete basis.** Choose any line ℓ (affine linear form in x,y) whose zero divisor is D;
then div(ℓ) = D − 3(O), and `L(D) = ℓ^{-1}·L(3O) = span{1/ℓ, x/ℓ, y/ℓ}`. This is the
correct "twist" of the task's L(3O) guess, and it is exactly the shape of Vitse's φ
(a ratio of two linear forms). For the canonical coset through O, D = O + T + 2T (this is
a coset because 3T = O), and one may take ℓ = x − x_T:

    L(O+T+2T) = span{ 1, 1/(x−x_T), y/(x−x_T) }.

**Matrix entries.** For the canonical basis the reduction is elementary. From the addition
formula with λ = (y−y_T)/(x−x_T), x′ = x(P+T) = λ² − x − x_T, one gets the useful identity
(short Weierstrass y² = x³ + ax + b, A := 3x_T² + a)

    x(P+T) − x_T = [ (x−x_T)·A − 2y_T(y−y_T) ] / (x−x_T)² ,                    (∗)

which gives, after rationalising the denominator and using y_T² = x_T³ + a x_T + b,

    1/(x(P+T) − x_T) = (A·d + 2y_T² + 2y_T·y) / (A² − 12x_T y_T² − 4y_T²·d),
    d := x − x_T.                                                              (∗∗)

Equation (∗) is the general entry formula requested; (∗∗) is its u-coordinate form. The
remaining two entries follow from y′ = λ(x − x′) − y with x′ from (∗); they are rational
in d and y and reduce to the basis {1, 1/d, y/d} by the same rationalisation. The matrix
is *not* the matrix of τ_T^* on L(3O) — no such matrix exists.

### 2.3 Numeric verification (p = 1009)

Curve `E : y² = x³ + x² + 2x + 1` (i.e. a = 1 in the slide family), `T = (0,1)`,
`3T = O`, `2T = (0,−1)`, `j = 821`, disc = 641. `i = √−1`, `s = √3`, `ω = (−1+i s)/2 = 634`.

- **[established]** `φ(P+T) = ω·φ(P)` holds at 50/50 random points; the ω² convention fails
  (`t3b.sage` output: `equivariance ok/bad 50 0`, `w^2 variant: False`).
- **[established]** deg φ = 3: the pole divisor is the zero set of `−s·y + i(x+3a)`, whose
  x-cubic is `X³ + 674X² + 4X + 4`, **irreducible** over F₁₀₀₉ — so the three poles form
  one Galois orbit and φ is defined over F_p with no rational pole.
- **[established]** On V = span{1/ℓ, x/ℓ, y/ℓ} with ℓ = −s·y + i(x+3a):

      N = [[822,   0, 561],
           [822, 374, 187],
           [822,   0, 822]]      N³ = I,
      charpoly = (x−1)(x−ω)(x−ω²) = (x+1008)(x+375)(x+635)  [mod 1009],

  eigenvalues exactly {1, ω, ω²}, and the ω-eigenspace is 1-dimensional, spanned by
  (1, 673, 586). The eigenvector is `(1 + 673x + 586y)/ℓ`, a ratio of two lines — and it
  is proportional to the slide's φ (ratio the constant 398 at 6/6 random points; the
  slide's coefficient vector (3i, i, s) satisfies N·(3i,i,s) = ω·(3i,i,s) exactly).
- **[established]** The eigenvector has **three simple poles**, not a triple pole at O.

---

## 3. Invariant ring

**[established]** The group is

    G₃ = { (k₁,…,k_n; σ) : k_i ∈ Z/3, Σ k_i ≡ 0 mod 3, σ ∈ S_n },
    (k;σ)·(a₁,…,a_n) = (ω^{k₁}a_{σ(1)}, …, ω^{k_n}a_{σ(n)}),

of order 3^{n−1}·n!. It is the complex reflection group `G(3,3,n)` (Shephard–Todd No. 33),
and the action on (P¹)^n is the one induced by P_i ↦ P_i + k_iT with Σk_i = 0 (which
preserves ΣP_i = O). The analogue of FHJRV's G₂ (their `hal-00935050.txt:452-478`) is
therefore `(Z/3Z)^{n−1} ⋊ S_n`, not a dihedral group: for m > 2 the `[−1]`-equivariance is
lost (FHJRV say so at `hal-00935050.txt:322-330`: "for m > 2 … such a group morphism is
necessarily injective, in contrast for m = 2 it is possible to impose φ(−P) = φ(P)").

**[established]** (Chevalley–Shephard–Todd, G(3,3,n) is a reflection group)

    K[X₁,…,X_n]^{G₃} = K[s₁,…,s_{n−1}, e_n],
    s_i = e_i(X₁³,…,X_n³),   e_n = X₁X₂⋯X_n,

a polynomial ring with generator degrees `3, 6, …, 3(n−1), n`. Product of degrees
`= 3^{n−1} n! = |G₃|` (check n = 3: 3·6·3 = 54 = 9·6).

Weights: `wt(s_i) = 3i`, `wt(e_n) = n` — as expected in the task, and matching the
slides' `Y_i = X_i^ℓ`, `s₁ = ΣY_i, …, s_{k−1}, e_k = X₁⋯X_k` (Vitse slide 30).

**[established, n = 3]** `P_{φ,3} ∈ K[s₁,s₂,e₃]`: the unique (up to scalar) polynomial of
weight ≤ 18 vanishing on the variety lies in this ring (nullspace dimension 1 at p = 1009
and p = 10009), so P_{φ,3} itself is invariant, not merely semi-invariant.

### 3.1 Degree law — the task's `3^{n−2}` is wrong

**[established for n = 3; derived for n ≥ 4]** `deg_{X_i} P_{φ,n} = 3^{n−1}`, **not** `3^{n−2}`.

Count: fix generic (a₁,…,a_{n−1}). The fiber of φ^{n−1} is 3^{n−1} tuples (three points per
coordinate, `deg φ = 3`). The roots of `P_{φ,n}(a₁,…,a_{n−1},X)` are the values
`φ(−ΣP_i)` over those tuples. For m = 2 the corresponding count is 2^{n−1}/2 = 2^{n−2}
because `[−1]` acts *inside* each fiber (φ even), so each root appears twice. For m = 3 no
automorphism of E acts inside a fiber: an automorphism preserving every fiber satisfies
φ∘σ = φ; for a translation σ = τ_S this forces S ∈ ker φ, and ker φ = {O} because
φ(P+T) = ωφ(P) ≠ φ(P); for σ = −1 it would force φ even, i.e. φ = h(x), so deg φ would be
even — contradicting deg φ = 3. Hence the 3^{n−1} roots are generically **distinct** and
the degree is 3^{n−1}.

Confirmed numerically: interpolation in the invariant ring gives a polynomial of degree
**9 = 3²** in X₃ at p = 1009 (all ten coefficients nonzero: `620X⁹ + 896X⁸ + 356X⁷ +
378X⁶ + 747X⁵ + 31X⁴ + 110X³ + 837X² + 256X + 337`, `t3b.sage`). The slide's own P_{φ,3}
has weight 18 and contains `s₁³`, which contributes `a₃⁹` — consistent with degree 9.
So the correct comparison with the 2-torsion row is 2, 4, 8, … versus 9, 27, 81, …; the
ℓ = 3 route is *worse* at equal n. This is the quantitative form of Vitse's negative verdict.

---

## 4. Definition of P_{φ,n} and the product formula

**[established]** Definition (FHJRV Def. 1, `hal-00935050.txt:163-177`): `P_{φ,n}` is the
irreducible polynomial with `P_{φ,n}(a₁,…,a_n) = 0 ⇔ ∃P_i, φ(P_i) = a_i, ΣP_i = O`;
it is unique up to scalar, symmetric for n ≥ 3 (their Prop. 2, `:179-215`). Equivalently
it is the image of

    ψ : E^{n−1} → (P¹)^n,  (P₁,…,P_{n−1}) ↦ (φ(P₁),…,φ(P_{n−1}), φ(−ΣP_i)),

whose image is the hypersurface V(P_{φ,n}).

**[established]** Product over the fiber (the exact statement, exponent **1**):

    P_{φ,n}(a₁,…,a_{n−1}, X) = c · ∏_{(P₁,…,P_{n−1}) : φ(P_i)=a_i} ( X − φ(−ΣP_i) ),

3^{n−1} linear factors, generically distinct (see §3.1). Since the product is a polynomial
in (a₁,…,a_{n−1},X) of degree 3^{n−1} in X that vanishes exactly on V(P_{φ,n}), and P_{φ,n}
is irreducible of that degree, the product **is** P_{φ,n}, not a power.

**[established]** The exponent `3^{n−2}` appears only for the *different* product over the
⟨T⟩-orbit (the object that encodes the G₃-invariance):

    ∏_{k∈(Z/3)^{n−1}} ( X − φ(−Σ(P_i+k_iT)) ) = ( X³ − φ(−ΣP_i)³ )^{3^{n−2}},

because φ(−ΣP_i −(Σk_i)T) = ω^{−Σk_i}φ(−ΣP_i) and Σk_i hits each residue 3^{n−2} times.
This is the ℓ = 3 analogue of FHJRV's `Q_{φ,n} = P_{φ,n}/(X₁⋯X_n)^{2^{n−3}}`
(`hal-00935050.txt:600-614`), and it is *not* P_{φ,n}. The task's guess "product =
P_{φ,n}^{3^{n−2}}" mixes the two products; the fiber product has exponent 1.

**[derived]** ψ is birational onto its image for generic φ (the 3^{n−1} sums are distinct),
so `deg ψ = 1` and the "norm" has no residual power. For n = 3 this is checked (degree 9
with 9 distinct roots); for n = 4 it predicts degree 27.

**What must be computed.** For n = 3: the 22-term polynomial of §5 (done). For n = 4: the
same collocation in `(s₁,s₂,s₃,e₄)`, weights 3, 6, 9, 4, total-degree bound 4·27 = 108;
the truncated basis has **13,063** monomials (`t3c.sage`), versus 136,028 candidates for
the (successful) 2-torsion n = 6 cell — so the collocation is feasible but ~260× the n = 3
candidate space (50 monomials at W ≤ 18) and needs ~13k evaluation points, each requiring
a φ-preimage computation.

---

## 5. Smallest instance (all numbers from `t3.sage` / `t3b.sage` / `t3c.sage`)

    p = 1009  (≡ 1 mod 12, so i = √−1, s = √3, ω all exist in F_p)
    E : y² = x³ + x² + 2x + 1          (a = 1 in  y² = x³ + (x+a)² )
    T = (0, 1),   3T = O,   2T = (0, −1),   j(E) = 821,   Δ = 641
    i, s ∈ F_p the fixed roots i² = −1, s² = 3 chosen by Sage (i = 469, s = 149);
    ω = (−1 + i·s)/2 = 634, ω² = 374
    φ(x,y) = (s·y + i(x+3)) / (−s·y + i(x+3))

Verification chain, all reproducible:

1. `3*T == 0` ✓, `φ(P+T) == ω·φ(P)` at 50/50 random P ✓.
2. Pole cubic `X³ + 674X² + 4X + 4` irreducible ⇒ deg φ = 3 with a single Galois orbit of poles.
3. 3×3 matrix on `span{1/ℓ, x/ℓ, y/ℓ}`: `N = [[822,0,561],[822,374,187],[822,0,822]]`,
   `N³ = I`, `charpoly = (x−1)(x−ω)(x−ω²)`, ω-eigenspace dimension 1, right eigenvector
   `(1, 673, 586)`. Decisive cross-check: the slide's φ has coefficient vector
   `c = (3i, i, s)` in this basis and `N·c = ω·c` holds exactly; and
   `φ_slide/φ_eig ≡ 398` (constant at 6/6 random points). So the eigenvector construction
   and the unpublished slide formula agree.
4. **P_{φ,3} has exactly 22 terms**, support

       e₃³ e₃⁴ e₃⁵ e₃⁶ | s₂e₃² s₂e₃³ s₂e₃⁴ | s₂² s₂²e₃ s₂²e₃² | s₂³ |
       s₁e₃² s₁e₃³ s₁e₃⁴ | s₁s₂e₃ s₁s₂e₃² | s₁s₂² | s₁²e₃ s₁²e₃² s₁²e₃³ | s₁²s₂ | s₁³

   i.e. exponents `(0,0,3..6), (0,1,2..4), (0,2,0..2), (0,3,0), (1,0,2..4), (1,1,1..2),
   (1,2,0), (2,0,1..3), (2,1,0), (3,0,0)`. This is **22/22 identical** to the support of
   the slide's formula, and the support is **identical at (p,a) = (1009,1), (1009,2),
   (1009,3), (10009,1)** — four independent instantiations, two primes, three curve
   parameters. The slide's polynomial vanishes at 20/20 independently drawn points of the
   variety and has the identical 22-term support, so the interpolation and the slide
   formula are the same polynomial up to scalar.
5. Degree in X₃ = 9, total degree 18.

`p = 1009` is small enough that this is a toy; a native cell should use p ≈ 10⁴–10⁵ to
avoid the (unlikely) small-prime degeneration, exactly as the 2-torsion P row uses 10007.

---

## 6. Verdict

### What is established now

- **[established]** No extended version of FHJRV exists; the ℓ = 3 material lives only in
  Vitse's DLP 2014 slides (URL above), including a formula for φ and for P_{φ,3}.
- **[established]** The L(3O) eigenvector route is impossible; the correct object is the
  twisted space ℓ^{−1}L(3O) = L(coset), a 1-parameter family of maps, with φ³ ∈ K(E/⟨T⟩).
- **[established]** G₃ = G(3,3,n), invariant ring K[s₁..s_{n−1},e_n], degrees 3,6,…,3(n−1), n,
  order 3^{n−1}n!.
- **[established, n = 3]** deg_{X₃} P = 3^{n−1} = 9 (not 3^{n−2}); fiber product exponent 1
  (not 3^{n−2}); P_{φ,3} has 22 terms with a support stable across two primes and three
  parameters, matching the unpublished slide formula exactly.
- **[established]** The 2-torsion analogue's degree advantage comes solely from `[−1]` acting in
  fibers, which is unavailable for m = 3 — hence the ℓ = 3 construction is strictly worse
  per n, confirming Vitse's own "no gain" conclusion.

### Go/no-go

**GO (small, bounded) for a native n = 3 cell**, as a *completion/verification* cell, not a
decisive-advance claim. It is cheap (22 terms, seconds in Sage; the 13k-monomial n = 4 space is
not needed), it has an independent oracle (the slide formula and the eigenvector
construction agree), and it closes a documented gap: the P-row of FHJRV has no ℓ = 3 entry
anywhere in the literature. Suggested cell: port `phi_mode` in
`examples/semaev_full_counts.rs:355-463` to a `G3` collocation with weights (3,6,3) and
bound 18, curve `y² = x³ + (x+a)²`, `T=(0,a)`, φ from the eigenvector (not from the slide),
and assert 22 terms, support equality, and the slide-formula cross-check at two primes.

**CONDITIONAL GO for n = 4** (13,063-candidate collocation, predicted degree 27 in each
variable). Worth one attempt only if the n = 3 cell reproduces at a second prime and the
degree-27 prediction is confirmed by a slice computation; the expected payoff is a term
count, not a cryptanalytic gain.

**NO-GO for any cryptanalytic claim.** The per-variable degree 3^{n−1} versus 2^{n−2}
makes the ℓ = 3 symmetrized polynomial exponentially worse at equal n; the factor-base
division by 3 and the 3^{n−1} invariance do not compensate. This matches the primary
source's own assessment (Vitse slides 36: "currently no gain … except possibly for
3-torsion in char. 3"). Note that the char-3 branch is a *different* construction, not the
L(3O) picture: there ℓ = p and the homography is the translation z ↦ z + 1, the invariants
are additive (`Y_i = X_i^p − X_i`, generators `e₁, s₂,…,s_k`), and φ = y/x has a simple
pole at O — so even that branch does not realise the task's triple-pole-at-O guess.

### Gaps / what is still missing

- No proof in the literature of the "all equivariant morphisms" Proposition (slides only);
  §2.2 above is my reconstruction, not a cited theorem.
- n = 4 has not been computed; the 13,063-monomial bound is an upper bound, and the true
  total degree (possibly < 108) is unknown.
- The char-3 and ℓ = p (anomalous) branches of the slides are unexamined here; the char-3
  P_{φ,3} and P_{φ,4} are quoted without verification (the slide gives P_{φ,4} as two
  displayed terms plus "120 other terms").
- Only the family `y² = x³ + (x+a)²` was tested. A general curve with rational 3-torsion
  (any j, not just this 1-parameter family) should give the same support if the count is
  geometric; this is **[proposed]**, supported by three parameters at one prime but not
  established.
- The `--phi` instrument (`examples/semaev_full_counts.rs:355`) has no G₃ mode; adding it
  is the concrete engineering step.

### Citations (paths and lines)

- `hal-00935050.txt:163-177` Def. 1; `:179-215` Prop. 2 (existence, irreducibility,
  symmetry); `:216-250` degree heuristic `(deg φ)^{n−1}`; `:274-285` Prop. 3 (m | deg φ);
  `:299-320` Prop. 4 (possible G); `:421-450` Lemma 6; `:452-478` Prop. 7 (G₂ invariance);
  `:480-533` Prop. 8; `:571-599` Prop. 10; `:600-614` Prop. 12 and `deg = 2^{n−2}`;
  `:668-704` Prop. 13; `:705-712` Prop. 14; `:871-885` conclusion.
- `.../summation-polynomial-alternatives-20261130/examples/semaev_full_counts.rs:355-463`
  (`phi_mode`, G₂ collocation), `:465-594` (`q_mode`), `:757-765` CLI.
- `.../research/semaev_full_counts_20261130/README.md:78-105` (P row 5/13/182/4125 and
  Q row 3/6/32/396, both reproduced).
- Vitse DLP 2014 slides, slide 31 (ℓ = 3 example, PDF p. 94 of 110), slide 30 (invariant
  ring), slides 32–36 (ℓ = p, char 3, conclusion),
  <https://www-fourier.univ-grenoble-alpes.fr/~viva/research/talks/Vitse_talk_DLP14.pdf>.
- Huot thesis, <https://theses.hal.science/tel-00925271>, TOC `huot.txt:200-232`
  (no higher-torsion chapter).
- Tsakou–Ionica, <https://eprint.iacr.org/2021/721.pdf> (endomorphism-based degree-3 map,
  different construction).
