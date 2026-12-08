# HNC_ROADMAP — the no-concentration sub-lemma: statement, dispatch, attack

Date: 2026-12-05. The campaign's single remaining mathematical objective.
Everything downstream (rectangle → cover → treewidth → door 1 closed for
every m) is Lean (`Door4Chain.lean`, `Bridge0.lean`, PRs #6869/#6882).
This file is the labelled-informal proof plan; the Lean-ready statements
are marked.

## 1. The target, in the form the chain needs

**hNC (rectangle form, the theorem parameter of `door4_chain`).** For
every b-bit prime p, every ε with 4ε ≤ b, and every balanced split of the
3b terminal bits: every monochromatic rectangle of
`M_p = {(x,y,z) : z = x·y mod p}` outside the degenerate families has
`|S|·|T| ≤ 2^{b+2ε}`.

**hNC (fibre form; implies the rectangle form via `fibre_arith` +
`d1_injective` + the §2 geometry).** For every input subcube C (dimension
d), every z-bit set Z (|Z| = ℓ) with d − ℓ ≥ b/2, and every pattern c:

    C ∉ D1 ∪ D2 ∪ D2' ∪ D3 ∪ D4  ⟹  N(C, Z, c) ≤ 2^{d−ℓ+ε(b)},

with ε(b) = o(b) — in fact the empirical law suggests the sharp form:

> **(★) Anti-concentration form.** Outside the degenerate families, the
> fibre counts behave like `Binomial(2^d, 2^{−ℓ})` up to sub-Gaussian
> fluctuations: `N(C,Z,c) ≤ 2^{d−ℓ} · exp(O(√ℓ)) + o(2^{d−ℓ})`, i.e.
> `ε = O(√ℓ) = O(√b)`.

**Why (★) suffices.** O(√b) ≤ b/4 for b ≥ 16 — the hypothesis
`4ε ≤ b` of `door1_closed` holds; door 1 closes for every m ≥ that size,
and small b is dispatchable by computation (the exact-biclique data,
X4b, already covers b ≤ 9 with ρ = 1.00–1.05).

**Evidence for (★).** Lead C's measurements: max excess flat in b
(b = 40 ≡ b = 61 at fixed ℓ), sub-linear in ℓ, and tracking the
max-over-2^ℓ-patterns noise baseline `log2(μ + σ·E[max of 2^ℓ normals])`
— i.e. the observed ≈0.25·ℓ-per-bit excess is selection noise, not
structure. What must be proved is precisely the absence of STRUCTURAL
excess beyond it. [pcc:unverified]

## 2. The degenerate families (each needs its dispatch lemma)

| family | content | dispatch | status |
|---|---|---|---|
| D1 | x ≡ 0 or y ≡ 0 on C | injectivity — **Lean, proved** (`d1_injective`) | done |
| D2 | x·y < p on all of C (integer product) | integer-multiplication fibre bounds | open (see §4) |
| D2' | quotient q = ⌊xy/p⌋ constant on C | z = xy − q·p is an integer identity — reduces to D2 | open |
| D3 | x (or y) fixed at ±2^j, Mersenne p: multiplication is a bit permutation | the z-bits are permuted input bits: the pattern is constant iff Z hits permuted FROZEN bits; otherwise exactly uniform | **Lean, proved** (D3Dispatch.lean, D3Counting.lean; README section 13) |
| D4 | carry-free reduction (2^b ≡ small: z bits are integer-arithmetic functions of the free bits) | bilinear lift of the coarse regime: the family exists only for ℓ ≤ ⌊(b+1)/4⌋, d ≤ b − ℓ, where a full fibre is within the budget | regime 2026-12-06 (README section 21); the rectangle argument (integer product) is not formalised |

**D3 dispatch (Lean-ready statement).** For p = 2^b − 1 and x = 2^j:
`x·y mod p = rot_b(y, j)` (the b-bit rotation). Hence
`z_Z = c` defines a fibre that is either everything on the cube
(Z ⊆ permuted frozen positions), empty, or exactly `2^{d−ℓ}` (Z hits d
free positions). Corollary: outside the everything/empty cases the
excess is 0. Formalizable as a lemma about `Nat` bit rotation and
`Fin b` permutations — a bounded Lean exercise.

**D3 dispatch — formalised (2026-12-05; D3Dispatch.lean, D3Counting.lean,
README section 13).** Two precisions to the paragraph above. With `m` the
number of pattern positions that fall on free bits, the fibre off the
exceptional vectors is exactly `2^{d−m}`; it is `2^{d−ℓ}` only when no
pattern position lands on a frozen bit. The exceptional vectors are the
all-ones `y` (its product is 0, not the all-ones rotation) and, for
`x = −2^j`, also `y = 0`. A cube avoiding them has fibre `2^{d−m}`, 0, or
the whole cube, exactly; the count for every cube is stated and checked
at `b = 3`.

**D4 regime (2026-12-06; README section 21, `research/fibre_bilinear_20261206/`).**
D4 is the "small coefficient" case of the bilinear lift of the coarse
regime (`CoarseFibre.lean`: there the fibre is a lattice count for the
integer product modulo `2^ℓ p`). The coefficient `2^{m_x+m_y}` is reduced,
and can be small, only when `m_x + m_y ≥ b + ℓ`; with
`d ≤ 2b − m_x − m_y` this confines the family to `d ≤ b − ℓ`,
`ℓ ≤ ⌊(b+1)/4⌋`, where a full fibre is within the budget
`2^{⌊b/2⌋+⌊b/4⌋}` of the lossless chain (one bit over for Mersenne `p`
with `b ≡ 3 (mod 4)`). The size law there is
`excess = ℓ − log₂ c + log₂(1 + ln c) + 1 − δ`, `c = 2^b − p`, `δ ∈ [0.11, 0.36]`.

Two corrections to section 1 and to this table, from the same directory.
The measured excess is structure in identified families, not selection
noise: rows whose excess is given by a formula exist at every `b` tested.
And the uniform budget `2^{⌊b/2⌋+⌊b/4⌋}` is false as a bound on every row
outside D1: a family of at most four rows per configuration reaches
`1.193 ×` that at `(b, ℓ) = (32, 10)`. The fibre hypothesis should be the
one-sided form that the rectangle proof actually uses.

## 3. The analytic attack on (★)

The obstacle that makes this genuinely open: **bit patterns are not
field-algebraic**. The pattern event `(x·y mod p)_Z = c` is a union of
intervals of z-values (the bits at positions Z carve F_p into 2^ℓ
interval unions), so

    N(C, Z, c) = Σ_{intervals I of the pattern} #{(x,y) ∈ C : x·y mod p ∈ I}.

Three candidate routes, in decreasing ambition:

1. **Exponential-sum / mixing route (strongest).** Bound
   `#{(x,y) ∈ C : x·y ∈ I}` for interval-unions I over subcubes C via
   incomplete character/exponential sums with box/subcube structure.
   Needed: square-root cancellation for
   `Σ_{x∈C_x, y∈C_y} e(θ·xy/p)` uniformly in θ, with C_x, C_y
   subcubes (bit-frozen boxes, i.e. unions of arithmetic progressions
   with strides 2^i). Known tools that nearly apply: Weil-type bounds
   (need FULL boxes), Garaev–Kueh sum-product estimates (need intervals
   not bit-boxes), Bourgain's subspace mixing (subspaces over F_p, not
   bit-subcubes). **Gap: no published uniform bound for bit-subcubes.**
   This is the research core: bit-subcubes are F_p-progressions with
   dyadic strides, and dyadic structure over F_p is exactly what
   sum-product machinery struggles with.
2. **Decoupling / martingale route.** Build the fibre count by revealing
   the free bits of x and y in dyadic order; the z-bits at each scale
   are functions of the revealed prefix plus the next-scale products.
   Show each revelation step is an approximate bijection outside the
   carry-collision set, giving a martingale with bounded differences —
   then (★) is Azuma-concentration of a Lipschitz functional. This
   route matches the empirical picture (noise-level excesses) and the
   D4 family is exactly where the Lipschitz property fails
   (carry-free = degenerate Lipschitz constants). **This is the
   recommended first attack**: it isolates the analytic core as a
   per-scale approximate-injectivity statement about
   `(x, y) ↦ (xy mod p) mod 2^k` given prefixes — concrete, checkable
   at toy sizes, and D2/D2'/D4 are precisely its failure modes.
3. **Lazy evaporation / entropy route.** The conditional entropy of
   z_Z given the cube is ≥ ℓ − O(√ℓ) outside the degenerate families
   (an entropy–version of (★)); conversion to counting via Rényi.
   Weakest requirement on tools, but entropy lower bounds for modular
   multiplication under bit-conditioning are equally open.

## 4. The D2 (integer-product) dispatch

On C with x·y < p, z = xy as an integer; the z-bits are
integer-multiplication bits. Needed: fibre bounds for integer
multiplication over subcubes staying below p — i.e. classical
multiplication-circuit sensitivity. Tools: the middle-bit lower-bound
literature (Bryant's OBDD bounds for the middle bit of multiplication
generalise to: no subcube fixings can concentrate ℓ output bits by more
than the degenerate carries). A Lean-ready proxy: prove it for
ℓ = O(1) first (single output bits of the integer product over
subcubes — bounded case analysis on carry propagation), then induct.
[pcc:unverified]

## 5. Session plan (if attacking next)

1. D3 dispatch in Lean (elementary, closes a family outright) — done
   2026-12-05 (D3Dispatch.lean, D3Counting.lean, README section 13).
2. Route 2 at ℓ = 1, b ≤ 32, exhaustive over small d: verify the
   per-scale approximate-injectivity numerically where provable
   (the nocon harness already measures exactly this — extend it to
   per-scale counts).
3. Route 2's martingale statement written as a Lean-ready lemma chain
   (approximate-injectivity per scale ⟹ Lipschitz ⟹ Azuma ⟹ (★)).
4. D2 at ℓ = O(1) in Lean (carry case analysis).

Honest status: (★) is a real open problem; routes 1–3 are credible and
route 2 is the one whose failure modes match the measured degenerate
families — evidence the statement is true and the route is right.
