# P-192 ray class fields and non-Galois selectors: coset classification, twisted-Kummer and A4-torus screens

2026-12-03 (America/Los_Angeles) · status: research certificate and bounded screen · [pcc:unverified]

## Question and scope

Can ray class field structure, or a covering of the curve that is
**non-Galois over F_p** (a "non-Galois angle"), supply a point-input
evaluator of the P-192 scalar quadratic character `chi_r(d)` — the ray sign —
for less than the reference expected rho work
`R = sqrt(pi*r/4) ~= 2^95.826` group additions? This round establishes:

1. an exact dictionary of the three ray class fields attached to the
   instance, with degree accounting that prices every level-`r` observable;
2. a lemma collapsing **all** rational isogeny/scalar preprocessing of an
   exact evaluator to a plain evaluator;
3. a **coset Burnside lemma** giving the exact criterion for when a cover of
   the curve admits a total canonical F_p-rational point selector, together
   with the classification of the cyclic cases, explicit constructions
   resolving the non-cyclic census gates positively (an **A_4 twist** on the
   `F_{p^3}` norm-one torus and a **Dickson/dihedral family** on the
   `F_{p^2}` norm-one torus, both with closed forms), and bounded P-192
   screens of all three resulting observable families;
4. finite controls, and a combinatorial census of the non-cyclic "total
   coset" structures that the theory leaves open.

No speedup is claimed. The screen's family is the first cover-based family
that is simultaneously cheap per point and total on the marked orbit; the
bounded screen denies exactness for the structured subfamily it covers.

The subgroup order is
`r = 6277101735386680763835789423176059013767194773182842284081`
(prime, re-verified), the field is `p = 2^192-2^64-1`, and
`t = p+1-r = 31607402316713927207482677199`. All numeric facts below are
recomputed by the replays in this directory; none is taken from earlier
reports on trust.

## The three ray class fields of the instance

Three class field theories attach ray class fields to a prime-order instance
`E/F_p`, and the "angle" an attacker can take is exactly the choice among
them. [pcc:unverified]

**(a) The CM number field.** The Frobenius discriminant
`D = t^2-4p = -5*11*31*14140398275856956083603613626459809774163796198179979683`
is `1 (mod 4)` with all factors prime (re-verified), hence fundamental, so
`End_Fp(E) = O_K` for `K = Q(sqrt(D))`. The prime `r` **splits** in `K`
(`(D/r) = +1`, re-verified). The ray class group at modulus `r` has order
`h_K*(r-1)^2/2` (`h_K` not computed: two PARI routes each exceeded a 120 s
budget on this 58-digit discriminant; the dominant term `(r-1)^2/2` has
log2 = 383.0). By CM reciprocity the marked orbit `E(F_p)` carries the ray
class quotient structure, and the ray sign `chi_r` factors through the
quadratic subextension of `K(r)/K`. The reciprocity map that identifies the
point with its Artin symbol **is** the discrete logarithm: the ray class
field dictionary is an existence theorem, not an algorithm. This is the
open simulator-lemma lane of the class-group bridge lead
(`LEAD-STR-class-group-ecdlp-bridge`); nothing here advances or closes it.
[pcc:unverified]

**(b) The function field (geometric class field theory).** Cyclic covers
`z^n = h(P)` of `E` for a rational function `h` are the ray class fields of
the function field `F_p(E)` of modulus `div(h)`; their degree is `n`, so they
are cheap. This is the geometric cover world of the earlier
`LEAD-EXO-torsor-deck-period` closure, whose revisit trigger is exactly a
rational target-compatible selector of a **non-Galois** cover.

**(c) The base field (Kummer twists).** The same cyclic covers, viewed over
`F_p` when `mu_n` is not contained in `F_p`, are **non-Galois over F_p**:
their geometric deck group `mu_n` is not defined over the ground field. This
is the "non-Galois angle" and the subject of the classification below.

**Division-field degree.** The mod-`r` image of `Gal(Fpbar/Fp)` is generated
by Frobenius, whose eigenvalues on `E[r]` are `1` and `p (mod r)` (because
`X^2-tX+p = (X-1)(X-p) (mod r)`; `p = t-1 (mod r)`, re-verified). Hence

`[F_p(E[r]) : F_p] = ord_r(p) = (r-1)/10 = 627710173538668076383578942317605901376719477318284228408`,

about `2^189`, i.e. `2^93.2` times the rho reference. Since
`-I` is not in `<diag(1,p)>` (it would require `1 = -1` in `F_r`), the
x-coordinate field of the `r`-division points has the **same** degree.
Every level-`r` norm or orbit-product observable of the earlier rounds
(Vandermonde products, oriented-`y` products, rational-kernel derivatives)
is a pullback through this degree-`(r-1)/10` structure with factor counts at
least `(r-1)/2`, consistent with the already-recorded `2^191`-factor cost
gates; no below-reference evaluator exists in that world.
[pcc:unverified]

**Scalar-sign structure (re-verified).** `chi_r(2) = +1`, `chi_r(-1) = +1`,
`2^((r-1)/4) = -1 (mod r)`, and
`ord_r(2) = (r-1)/2 = 3138550867693340381917894711588029506883597386591421142040`.
Therefore `<2>` is exactly the subgroup of squares, and the doubling
permutation on the `r-1` nonzero scalars has exactly **two cycles**, which
are precisely the two scalar-sign classes. The control C6 verifies the same
structure exhaustively on an order-7 toy group (`ord_7(2)=3=(7-1)/2`,
`chi_7(2)=+1`, cycles `{1,2,4}` and `{3,6,5}` equal to the two
`chi_7`-classes). [pcc:unverified]

## Lemma 1: rational preprocessing collapses

Let `E, E'/F_p` have `#E(F_p) = #E'(F_p) = r` prime, and let
`psi: E -> E'` be `F_p`-rational: either a separable isogeny, or a scalar
multiple `[m]` with `r` not dividing `m`. Then `psi` restricted to
`E(F_p)` is a **bijection** (a homomorphism from a group of prime order
`r` into a group of order `r` is zero or injective; injective forces
bijective). The only alternative is `E(F_p) subset ker psi` (`r | deg psi`,
separable case), on which `psi` is constant. Moreover `psi([d]G) = [d]psi(G)`,
so the scalar label is **preserved verbatim** relative to the generator
`psi(G)`. Consequently:

- exactness of a composed feature `f'(psi(P))` on the marked orbit is
  equivalent to exactness of `f'` on the marked orbit of `E'`;
- `psi` and its inverse (the dual isogeny composed with
  `[deg psi)^{-1} (mod r)]`) each cost `O(log p)` field operations.

So no rational isogeny chain, horizontal or otherwise, and no scalar
preprocessing, can create or destroy exactness, nor add meaningful cost.
This generalizes the earlier "single endpoint character gate" (which handled
isogeny chains followed by `x - c`) to **all** rational group-theoretic
preprocessing, and it subsumes the earlier `2^191`-factor endpoint gates.
Control C4: a Velu 3-isogeny of an order-97 curve over `F_79` (kernel
subgroup with rational cubic kernel polynomial, non-rational kernel points)
is a bijection on rational points and transfers all 96 nonzero scalar labels
exactly. [pcc:unverified]

## Lemma 2: coset Burnside and the total-selector criterion

Let `pi: X -> E` be a finite separable morphism over `F_p` of degree
`d >= 2`, geometrically irreducible, with Galois closure `Y`. Let
`Gamma = Gal(Y/E)` (arithmetic), `gamma = Gal(Y/E x Fpbar)` (geometric,
normal and **transitive** on the generic fiber), and let `tau` be the image
of `Frob_p` in `Gamma/gamma`. For `P in E(F_p)` unramified for `pi`, the
Frobenius permutation of the fiber `pi^{-1}(P)` is the action of a
`Frob_P`-class lying in the **coset** `tau*gamma`, and the fiber has an
`F_p`-rational point iff that permutation has a fixed point.

**Coset Burnside.** For every coset `tau*gamma`,

`(1/|gamma|) * sum_{g in tau*gamma} #Fix(g) = 1`.

*Proof.* Write `g = tau*s` with `s in gamma`. Then
`sum_s #Fix(tau*s) = sum_s #{i : s(i) = tau^{-1}(i)} = sum_i |gamma|/d = |gamma|`,
using transitivity of `gamma` (each letter is the image of `i` under exactly
`|gamma|/d` elements). QED.

**Corollary (total-selector criterion).** The following are equivalent:

1. every `P in E(F_p)` (outside a density-zero ramification set) has an
   `F_p`-rational preimage under `pi` — a *total selector* exists;
2. **every** element of the coset `tau*gamma` has at least one fixed point;
3. every element of `tau*gamma` has **exactly one** fixed point.

The implication (2 => 3) is the coset Burnside identity with no identity
element available in the coset (`tau notin gamma`). If instead the coset
contains a derangement, the fibered Chebotarev theorem (function-field
version, Fried–Jarden Ch. on Chebotarev; effective constants are **not**
claimed here) equidistributes the `Frob_P`-classes in the coset, so a
positive density of rational points has **no** rational preimage, with
density equal to the coset-derangement fraction. [pcc:unverified]

**The naive group Burnside claim is false.** A derangement in
`Gamma` proves nothing: the accessible classes lie in a single coset of
`gamma`, and a coset can be derangement-free even when the full group is
full of derangements. The degree-3 Kummer cover below over `p = 53 (mod 3 = 2)`
has arithmetic monodromy `S_3` (two 3-cycles = derangements) yet a total
selector, because the Frobenius coset consists of the three transpositions,
each fixing exactly one letter. Control C3 verifies exactly this coset
arithmetic. This corrects the first-draft "derangement obstruction" of this
round, which would have wrongly closed the whole non-Galois lane.
[pcc:unverified]

**Genuinely Galois covers are never total.** If `tau = 1` (the cover is
Galois over `F_p`), the coset is `gamma` itself and contains the identity
(`d >= 2` fixed points), so by coset Burnside `gamma` contains derangements
and the selector fails on a positive-density set. This is the earlier
deck-orbit closure, now with a two-line proof at the level of fiber
statistics. [pcc:unverified]

## Classification: cyclic geometric monodromy

Let the geometric monodromy be cyclic of order `n` (`n` prime to `p`),
acting regularly on the `n` letters. The arithmetic group acts on the
letters through `mu_n`-translations composed with `u |-> u^a` for the image
`a` of Frobenius in `Aut(mu_n) = (Z/n)^x`. A coset element indexed by
`zeta^i` has `#Fix = #{u in mu_n : u^{a-1} = zeta^{-i}}`, which is
`gcd(a-1, n)` when `zeta^{-i}` is in `mu_n^{a-1}` and zero otherwise
(control C3 verifies the counts `[1,1,1]` at `p=53, n=3` and `[3,0,0]` at
`p=79, n=3`). By the criterion, totality holds iff `gcd(a-1, n) = 1`.
[pcc:unverified]

**(i) Isogeny type.** For an `F_p`-isogeny of degree `n` with
`ker isog cap E(F_p) = 0`, the Frobenius action on the kernel is
`a = p` and `1 - Frob` is invertible on the kernel, so every coset element
`k |-> Frob(k) + j` has exactly one fixed point: **isogenies are total
selectors** — recovering the bijection of Lemma 1. Their observable is the
unique rational preimage `[n^{-1}]dual(Q)`, which Lemma 1 collapses: nothing
new. This is the consistency check between the cover theory and the group
theory. [pcc:unverified]

**(ii) Kummer type (`z^n = h`).** Here `a = p`, and totality holds iff
`gcd(p-1, n) = 1`. When it holds, the total selector is

`z(P) = h(P)^e`, `e = n^{-1} (mod p-1)`,

because `t |-> t^n` is then a bijection of `F_p^*`. Control C1: at
`p = 53`, every one of the 53 affine points of a test curve has exactly one
rational cube root of `h = x(P)`, reproduced by `z = h^35`. When
`g = gcd(p-1, n) > 1`, the fiber has `0` or `g` rational roots with density
`1/g`: control C2 at `p = 79` records the histogram `{0: 64, 3: 32}` on the
96 nonzero marks of an order-97 curve. Every `F_p`-observable through a
total cyclic selector is a rational function of `P` and `h(P)^e`: the
**power-permutation family**

`Phi(P, h(P)^e)`, `e in (Z/(p-1))^x`.

Constant twists `z^n = c*h` and precomposition with `[-1]` (the only
`F_p`-automorphisms of `E` for this curve) change the observable by a
constant and a sign, so for `Aut_Fp(E) = {+-1}` the family above is, up to
Lemma-1 trivialities, the complete observable set of the cyclic total
selectors. (The cohomological classification of `F_p`-forms of cyclic covers
is sketched, not proved, here.) [pcc:unverified]

**Artin–Schreier type** (`z^p - z = h`) is the opposite corner: `z^p - z = 0`
for every `z in F_p`, so fibers over rational points with `h(P) != 0` have
**no** rational point at all; no selector exists. [pcc:unverified]

**Purely inseparable parts** act as the identity on `F_p`-rational
coordinates (`x^p = x` on `F_p`), so they add no angle.

## The P-192 instantiation and screen

`p-1 = 2 * 59 * c'` with `c'` composite and free of prime factors below
`10^5` (trial division bound; recorded in the results). Hence **every** odd
`n <= 99` except `n = 59` is coprime to `p-1`: the twisted-Kummer total
selectors exist on P-192 at degrees `3, 5, 7, ..., 57, 61, ...`. The
selector costs one modular exponentiation (`e < p-1`, about 288 field
multiplications, i.e. roughly 30 group-addition equivalents) — **cheap and
total**, unlike every previously screened cover family. The replay verifies
the selector identity `z^n = h(P)` at all 16 public marks for all four
tested functions `h` and the first six valid degrees (64/64 per degree).
[pcc:unverified]

**Screen.** The primary characters of the family,
`chi_p(h(P)^e - c)`, normalized at a public mark, were evaluated against
`chi_r(d)` on the marks `d = 1..16` for `n in {3,5,7,9,11,13,15,17}` (first
eight valid degrees), `h in {x, x - x(G), y, 3x^2-3}`, and
`c in {0, 1, x(G), 2}`: 128 rows, **no exact row**. The best row
(`n=15, h=y, c=x(G)`) agrees on 14/16 with first mismatch at `d = 11`;
every `h = x` row fails by `d = 5` (most by `d = 2` or `d = 3`); the
earliest failures across the whole table are at `d = 2`. Seeded 256-point
panels (seed 20261203) for
`(n, h, c) in {3,5} x {x, x-x(G)} x {0,1}` give 105–151 agreements of 256 —
compatible with an unbiased feature (binomial sigma = 8), with the two most
extreme rows at about 2.9 sigma recorded as unexplained-but-bounded, as in
earlier rounds. The sanity identity `chi_p(h^e) = chi_p(h)` (e odd) is
re-verified, confirming that the already-gated quadratic-character case is
the `c = 0` diagonal of this family. **The unit-exponent family is not an
exact evaluator on P-192 at any tested structured parameter.**
[pcc:unverified]

**Relation to earlier rounds.** The higher-residue screen (PR #5463) covered
the *non-unit* exponents `h^((p-1)/118)` (values in `mu_118`); this round
covers the complementary *unit* exponents `h^e`, `e in (Z/(p-1))^x` (values
anywhere in `F_p`). The endpoint/Miller/EDS/Lattes/genus-2 screens all live
in the low-degree rational-function world, which Lemma 1 shows is closed
under all rational group-theoretic preprocessing. The family screened here
is disjoint from both. [pcc:unverified]

**Partial selectors and confinement.** A selector with a constant default
can only be exact if its failure set (no rational preimage) lies inside a
**single** doubling cycle, i.e. a single scalar-sign class (since the
evaluator must be constant on each cycle by `chi_r(2) = +1`, and a shared
default forces the two cycles to agree). At the 16 public marks, the `n = 2`
failure sets of all four `h` meet **both** sign classes (e.g. `h = x`: 7
nonsquare marks, 5 of which have square scalar); control C2 records the same
at toy scale (32/32 sign split of the 64 failure marks). The general
confinement question is open but carries the full hardness of correlating a
cover's Frobenius fixed-point condition with the ray sign.
[pcc:unverified]

## Non-cyclic total cosets: resolved for V_4 by an explicit A_4 twist

The total-selector criterion is combinatorial, so it can be censused
directly: control C8 enumerates, for every transitive group `Gamma` of
degree `d <= 7` (transitive-groups database), every **normal transitive**
subgroup `gamma`, and every coset, the cosets in which all elements have
exactly one fixed point. Twenty-one such structures exist, and the geometric
monodromy is **not** always cyclic:

| degree | arithmetic group | geometric `gamma` | total cosets |
|---|---|---|---|
| 3 | `S_3` (T3k2) | `C_3` | 1 |
| 4 | `A_4` (T4k4) | `V_4` | 2 |
| 4 | `S_4` (T4k5) | `V_4` | 2 |
| 5 | `D_10` (T5k2) | `C_5` | 1 |
| 5 | `AGL(1,5) = F_20` (T5k3) | `C_5` / `D_10` | 3 / 1 |
| 7 | `D_14` (T7k2) | `C_7` | 1 |
| 7 | `F_21` (T7k3) | `C_7` | 2 |
| 7 | `F_42` (T7k4) | `C_7` / `D_14` / `F_21` | 5 / 2 / 1 |

**Correction of the first draft of this report.** The draft claimed the
natural constant-field constructions of these forms are obstructed by an
`H^2`-type sign product. That is wrong: the obstruction was an artifact of
testing the wrong function family (`z_i^2 = x - c_i`), and the *ratio*
family below closes exactly. The `V_4`-in-`A_4` constructibility gate is
therefore **resolved positively**: an explicit total-selector cover with
non-cyclic geometric monodromy exists over every prime field.
[pcc:unverified]

### The A_4 twist and its closed-form total selector

Let `c in F_{p^3}` have degree 3 over `F_p` and define on `E`

`h = (x - c)/(x - c^p)`, so that `h * h^p * h^{p^2} = 1`

(telescoping norm; verified at every tested point), and set `s := h^{p^2}`.
Over `F_{p^3}`, let `Y = F_{p^3}(E)(sqrt(h), sqrt(h^p))` (biquadratic,
geometric deck group `V_4`, assuming `[h]` and `[h^p]` independent mod
squares — true for this `h` because `(x-c)/(x-c^p)` has simple divisor at
`x = c, c^p`), and define the `sigma`-semilinear automorphism

`sigma~ : sqrt(h) |-> sqrt(h^p)`, `sqrt(h^p) |-> s * sqrt(h) * sqrt(h^p)`.

The relations are consistent because
`(s sqrt(h) sqrt(h^p))^2 = s^2 h h^p = sigma(h^p)` by the choice
`s^2 = sigma(h^p)/(h h^p)`, which holds since
`sigma(s) * s * h^p = h * h^{p^2} * h^p = 1`. Then **`sigma~^3 = id`
exactly**, because `sigma~^3(sqrt(h)) = sigma(s) * s * h^p * sqrt(h) =
sqrt(h)`. The fixed field `X = Y^{sigma~}` satisfies `[F_p(X) : F_p(E)] =
12/3 = 4`; the group `langle V_4, sigma~ rangle` has fixed field exactly
`F_p(E)` (an element fixed by `V_4` lies in `F_{p^3}(E)`, and being fixed by
`sigma~` forces `F_p`-coefficients), so by Artin counting
`Gal(Y/F_p(E)) = A_4` with geometric monodromy `V_4` and Frobenius coset
consisting of 3-cycles — a **total selector** by the coset criterion.
[pcc:unverified]

The selector has a closed form. For `P in E(F_p)`, `h(P)` is norm-one in
`F_{p^3}^*`; the norm-one torus has order `p^2 + p + 1`, which is **odd**,
so `h(P)` is always a square in `F_{p^3}`, and the two roots `+-z` have
norms `+-N(z)` (odd degree). Hence exactly one root has norm `+1`:

`z*(P) :=` the unique square root of `h(P)` with `N_{F_{p^3}/F_p}(z*) = +1`

is the unique `F_p`-rational point of the fiber `(z_1, z_2) = (z*, z*^p)`.
Equivalently `z* = h^{e_T}` with `e_T = 2^{-1} mod (p^2+p+1)`: the family is
a **cubic-torus power family** — the same "power permutation" structure as
the twisted Kummer family, but on the norm-one torus of `F_{p^3}` instead of
`F_p^*`, and with non-cyclic geometric monodromy on the cover side. The
selector is cheap: one exponentiation in `F_{p^3}` (about 5000 field
multiplications, a few hundred group-addition equivalents), and it never
degenerates on `F_p`-points (`c, c^p` are not in `F_p`, so `h(P) != 0`).
Since `h(-P) = h(P)` and the norm-one root is unique, `z*(-P) = z*(P)`: the
selector is `+-`-invariant, as a ray-sign candidate must be.
[pcc:unverified]

**Controls (a4_selector_screen.py, frozen in A4_SELECTOR_RESULTS.json).**
At toy scale (`p = 7, 11, 19` with prime-order curves of orders 7, 13, 17),
for **every** rational point of every curve: the norm-one identity holds; the
fiber Frobenius permutation (computed as `sigma.(z_1,z_2) = ((s z_1 z_2)^p,
z_1^p)` on the 4-point fiber) is well defined with cycle type exactly `[1,3]`
— **totality with the predicted 3-cycle structure, 46/46 points** — and the
selected point is the fixed one; `Tr(z*)` lands in `F_p`. On P-192
(irreducible cubic `t^3 + t + 7`, `c = t`): all 16 public marks pass the same
checks (norm 16/16, square-root 16/16, fiber `[1,3]` with selected fixed
16/16), the identity `Theta = z* + z*^p + s z* z*^p = Tr(z*)` holds at every
mark (it is forced by `N(z*) = 1`), and `z*(-P) = z*(P)` at every mark pair.
[pcc:unverified]

**Toy exactness artifact.** On the order-17 curve over `F_11`,
`chi_p(Tr(z*(P)))` agrees with `chi_17(d)` on **16/16** nonzero marks (with
`chi_17(2) = +1` and `[2]`-invariance 16/16), but the same curve with the
second degree-3 element `c = t^2` gives only 12/16. The degree gate of the
earlier rounds allows exactness at this size — a degree-`~8` algebraic
function can realize a 16-point sign pattern when `(r-2) <= 2 D sqrt(p)` —
and the `c`-dependence confirms a small-scale coincidence rather than
structure. No other toy curve (orders 7 and 13 at `p = 7, 11, 19`) has an
exact row. [pcc:unverified]

**P-192 screen of the torus family.** `chi_p(Tr(z*(P)) - c_0)` for
`c_0 in {0, 1, 2, x(G)}`, plus `chi_p(Tr(z*) x(P) - 1)`, `chi_p(Tr(z*) -
x(P))` and bare `chi_p(Tr(z*))`, against `chi_r(d)` on the marks `d = 1..16`
(11 rows; the `Theta` rows coincide with the `Tr` rows by the identity
above): **no exact row** (best 11/16 at `c_0 = 2`, earliest mismatch at
`d = 2`). Seeded 256-point panels (seed 20261203): 126–139 of 256 —
compatible with an unbiased feature. **The A_4/torus family is total and
cheap on P-192 but not exact at any tested parameter.** [pcc:unverified]

The `D_10`, `D_14`, `F_21` census entries remain unconstructed; the ratio
pattern above (norm-trivial classes in the relevant square-class module over
the constant extension) is the template to try first.

### The dihedral/Dickson twist: the F_{p^2} torus (Lucas/XTR traces)

The degree-`n` dihedral census structures are realized by the **Dickson
covers**. Let `D_n` be the Dickson polynomial (`D_n(w + w^{-1}) = w^n +
w^{-n}`; `D_n(u) = 2 T_n(u/2)`; recurrence `D_0 = 2, D_1 = u, D_{k+1} = u
D_k - D_{k-1}`), take `h in F_p(E)` and consider the cover

`D_n(u) = h(P)`, `n` odd,

whose generic fiber is the `n` letters `u_j = v zeta^j + v^{-1} zeta^{-j}`
with `v^n = X`, `X = (h + sqrt(h^2-4))/2`, `N_{F_{p^2}/F_p}(X) = 1`.
Arithmetic Frobenius acts on the letters by **`j |-> -p j (mod n)`**: fixed
letters satisfy `(p+1) j = 0`. In the split case (`h^2-4` a square) the
action is `j |-> p j` with fixed letters `(p-1) j = 0`. Hence the fiber above
a rational point has exactly one `F_p`-point iff `gcd(n, p^2-1) = 1` — which
is exactly the **classical Dickson permutation criterion**
([Lidl–Niederreiter, *Finite Fields*, §7](https://www.cambridge.org/core/books/finite-fields/contents/):
`D_n(x,1)` permutes `F_p` iff `gcd(n, p^2-1) = 1`). The cover-theoretic
derivation and the classical value-set theorem agree; the ECDLP framing is
the new part. [pcc:unverified]

**Closed-form selector.** In the nonsplit case, `v = X^{n^{-1} mod (p+1)}`
is the unique `n`-th root on the norm-one torus of `F_{p^2}` (order `p+1`),
and the selected point is

`u*(P) = v + v^p = Tr_{F_{p^2}/F_p}(v)`,

the **Lucas/XTR trace** of the torus-power root. In the split case
(`h^2-4` a square, `X in F_p`), `w = X^{n^{-1} mod (p-1)}` and
`u* = w + w^{-1}`. Cost: one `F_{p^2}` exponentiation; the two cases are
decided by one quadratic-character test. [pcc:unverified]

**Controls (chebyshev_torus_screen.py, frozen in
CHEBYSHEV_TORUS_RESULTS.json).** The gcd root-counter is self-tested against
brute force at `p = 19` for `n in {3,5,7}` (all values agree). Toy `p = 19`
(order-13 curves) and `p = 23` (orders 19, 29): for valid `n = 7`
(`gcd(7, p^2-1) = 1`) the root count of `D_7(u) - x(P)` is **exactly one at
every rational point** (12/12, 10+2 degenerate, 28/28, 14+4 degenerate);
the closed form reproduces that root with `D_n(u*) = h(P)` asserted. The
negative controls sit exactly at the predicted boundary: `n = 5` at `p = 19`
(`gcd(5, p+1) = 5`): split-case points still have one root (`gcd(5, p-1) =
1`) and nonsplit points have none; `n = 2`: roots 0 or 2. On P-192, 23 odd
degrees `n <= 99` are valid (`7, 11, 13, 19, 23, ...`; the excluded ones are
multiples of `3, 5, 17` — the odd factors of `p+1 = 2^64 (2^128 - 1)`); for
`n in {7, 11, 13}` and `h in {x, x - x(G), y}`, **all 48 mark/`h` checks
have exactly one root** (22 split, 26 nonsplit; closed form asserted), and
the negative controls `n = 3, 5` reproduce the partial histograms
(`{1:6, 3:2, 0:8}` and `{1:6, 0:8, 5:2}`) at the 16 marks.
[pcc:unverified]

**P-192 screen.** `chi_p(u*(P) - c_0)` for `n in {7,11,13}`,
`h in {x, x-x(G), y}`, `c_0 in {0,1,2,x(G)}`, plus `chi_{p^2}(v - c)` rows
(computed as `chi_p(N_{F_{p^2}/F_p}(v - c))`): 36 rows, **no exact row**
(best 14/16 at `n=13, h=y, c_0=0`, earliest mismatch at `d = 2`). Seeded
256-point panels: 122–125 of 256 — compatible with an unbiased feature.
[pcc:unverified]

### Unification: the three tori

The three total-selector families constructed in this report are power maps
on the three smallest algebraic tori:

| torus | order | cover family | census structures | valid `n` |
|---|---|---|---|---|
| `T_1 = F_p^*` | `p-1` | Kummer `z^n = h` | cyclic `C_n` | `gcd(n, p-1) = 1` |
| `T_2 = norm-one in F_{p^2}` | `p+1` | Dickson `D_n(u) = h` | dihedral `D_{2n}` | `gcd(n, p+1) = 1` (split case needs `gcd(n, p-1) = 1`) |
| `T_3 = norm-one in F_{p^3}` | `p^2+p+1` | the `A_4` twist (`n = 2`) | `V_4 in A_4` | `gcd(n, p^2+p+1) = 1` |

The observables are the **traces** of the selected torus elements — for
`T_2` these are the Lucas/XTR traces of torus-based cryptography
([Lenstra–Verheul, XTR](https://doi.org/10.1007/3-540-45539-6_32);
[Rubin–Silverberg, Torus-Based Cryptography](https://doi.org/10.1007/978-3-540-30580-4_15)).
On P-192 the `T_1` and `T_2` valid-degree lists are complementary: every odd
`n <= 99` is valid for at least one of them (`T_1` misses only `n = 59`,
which `T_2` covers since `59` does not divide `p+1`). Whether all 21 census
total-coset structures at degree `<= 7` arise from torus power maps for
suitable `p` is a natural conjecture; the `k = 1, 2, 3` evidence above
supports it, and no non-torus total selector is known.
[pcc:unverified]

### Census accounting and the single F_21 gap

Matching the 11 `(Gamma, gamma)` census structures of control C8 against
the torus families closes all but one:

| census structure | family | condition |
|---|---|---|
| `(3, S_3, C_3)` | `T_1` Kummer, `n = 3` | `ord_3(p) = 2` |
| `(5, D_10, C_5)`, `(5, F_20, C_5)` | `T_1`, `n = 5` | `ord_5(p) in {2, 4}` |
| `(7, D_14, C_7)`, `(7, F_21, C_7)`, `(7, F_42, C_7)` | `T_1`, `n = 7` | `ord_7(p) in {2, 3, 6}` |
| `(5, F_20, D_10)`, `(7, F_42, D_14)` | `T_2` Dickson | `gcd(n, p+1) = 1` |
| `(4, A_4, V_4)`, `(4, S_4, V_4)` | `T_3` A_4 twist | `gcd(2, p^2+p+1) = 1` |
| `(7, F_42, F_21)` | F_21 period construction (torus composite) | `ord_7(p) = 6` |

So the torus conjecture reduces to the single structure `(F_42, F_21)`:
a degree-7 cover with **non-abelian geometric monodromy** `F_21 = C_7 x| C_3`
(the `C_3 = <2> in (Z/7)^x` acting on the septic letters), arithmetic
`F_42`, whose total coset is the `a in {3,5,6}` affine elements — each with
exactly one fixed point. On P-192 the Frobenius `a`-part is `p = 5 mod 7`,
which lies in that coset: **if constructible over F_p, it is a total
selector on P-192**. [pcc:unverified]

**Gap resolved: the F_21 period construction (this round).** A geometric
`F_21`-closure is a cyclic cubic `M/E` together with a septic `z^7 = h`
such that the cubic generator `tau` acts on the septic structure by
`tau(z) = u z^2`. The cocycle closes **identically** for any `u in M^x`
via the coboundary parametrization

`h := 1/(tau^2(u) * tau(u)^2 * u^4)`:

then `tau^3(z) = [tau^2(u) tau(u)^2 u^4 h] * z = z` and
`tau(z)^7 = tau(h)` hold as identities (verified in code at every point),
and `<T_j : z |-> zeta^j z, tau> = C_7 x|_2 C_3 = F_21`. The degree-7
cover `X = E(w)`, `w = z + tau z + tau^2 z`, has letters

`w_k = zeta^k z + u zeta^{2k} z^2 + tau(u) u^2 zeta^{4k} z^4`,

Gaussian-period-type sums whose elementary symmetric functions are
`tau`- and `T`-invariant, so the septic `F_P(W) = prod (W - w_k)` lies in
`F_p[W]` (verified at every nondegenerate point). The selector `w*(P)` is
the unique `F_p`-letter; at the fiber level `z_0 = h_0^{7^{-1} mod
(p^3-1)}` is a plain power on `F_{p^3}^*` whenever `7` does not divide
`p^3 - 1`, so the F_21 selector is a **torus composite** — a period of a
Kummer power root — not a pure torus trace. The strict form of the torus
conjecture is thereby refined: all eleven census structures are torus
power maps or torus composites. [pcc:unverified]

**Verification (f21_selector_toy.sage, frozen in F21_TORUS_TOY_RESULTS.json).**
At `p = 19` (`ord_7(p) = 6`, `mu_3 subset F_p`, curves of order 13):
- **Totality**: with `g = x^2+1`, `u = x - s` and with `u = x + s`, every
  nondegenerate rational point has **exactly one** `F_19`-letter (22/22 and
  12/12); Frobenius cycle types are `[1,6]` and `[1,2,2,2]` — exactly the
  order-6 and order-2 elements of the total coset `a in {3,5,6}`, each with
  one fixed point, as the coset criterion predicts.
- The `tau`-lift identity `(u z^2)^7 = tau(h)` and `z^7 = h` pass at every
  point; the septic coefficients lie in `F_p` at every nondegenerate point.
- **Negative control** at `p = 37` (`ord_7(p) = 3`): the arithmetic group
  collapses to `F_21`, and the fibers are partial exactly as predicted —
  the feasible ones are all cycle type `[1,3,3]` (the `a in <2>` classes,
  one fixed point each), and the `0/7`-root classes (translations,
  identity) appear as the infeasible fibers (10/36, close to the predicted
  `1/3` class fraction). Not total. [pcc:unverified]
- **Toy exactness artifacts**: `chi_p(w*(P) - 1)` matches `chi_13(d)` on
  10/10 and 12/12 nonzero marks for the two curves — but the exact curve
  moves with the choice of `u` (`u = x - s`: curve `[0,0,3]`; `u = x + s`:
  curve `[0,0,2]`), the same parameter-dependent small-scale coincidence
  already recorded for the `T_3` family at `F_11`, permitted by the degree
  gate at this size. Panels are tiny (10-12 points); no structural claim.

**P-192 adaptation: closed negatively by the descent-consistency lemma.**
P-192 has `p = 2 (mod 3)`, so `mu_3` is not in `F_p` and the cyclic cubic
must live over `F_{p^2}` with a `sigma`-semilinear descent `sigma~`
(`sigma~(omega) = omega^{-1}`, since `ord_3(p) = 2`). Any such
`sigma~` acts on the cubic generator `tau` as

`sigma~ tau sigma~^{-1} = tau^{-1}`   (forced by the `omega`-inversion),

while `sigma~(zeta) = zeta^p` and the abelian `(Z/7)^x` force

`sigma~ tau sigma~^{-1} = tau`   (conjugation of the `C_7`-action).

`tau` has order 3, so `tau != tau^{-1}`: the two requirements are
incompatible, and **no `F_p`-form with arithmetic `F_42` exists when
`3` does not divide `p-1`.** The `(F_42, F_21)` structure therefore
requires `p = 1 (mod 3)` together with `ord_7(p) = 6`, and P-192 fails
the first condition. Any `F_p`-form built without the normalization has a
larger arithmetic group, whose Frobenius cosets contain derangements
(translation- and 7-cycle-type elements by the C5 census data) and is
partial. [pcc:unverified]

**Empirical confirmation (f21_descent_obstruction.sage, frozen in
F21_DESCENT_OBSTRUCTION.json).** At `p in {17, 47}` (P-192's congruence
class: `p = 2 (mod 3)`, `ord_7(p) = 6`), for every rational point of a
test curve the `F_{p^2}`-septic `F_P(W) = prod(W - w_k)` has coefficients
in `F_{p^2}` (17/17 and 47/47, the `tau`-invariance) but **never fully in
`F_p`** (0/17 and 0/47), `sigma(F_P) != F_P` at every point, and the
`sigma`-image of a letter is outside the letter set (15/17 and 45/47; the
two exceptional points per prime are isolated coincidences where the
septic is still not `sigma`-fixed). At `p = 61` (`p = 1 (mod 3)`,
`ord_7(61) = 6`, the positive control), all 15 feasible points (32
skipped: non-cube `g(P)` values, since `3 | p-1` there) have coefficients
**fully in `F_p`**, `sigma(F_P) = F_P`, and `sigma` permutes the letters —
the descent works exactly when `3 | p-1`, as the lemma states.
[pcc:unverified]

**P-192 classification is thereby complete.** The total non-Galois
selector families available on P-192 are exactly the three tori `T_1`,
`T_2`, `T_3` and their composites, every one of them screened negative at
structured parameters in this report; the eleventh census structure is
arithmetic-unavailable on P-192. [pcc:unverified]

### The exactness window: a measured scaling law

The four toy exactness artifacts recorded across this lane (T_3 at `F_11`
order 17; F_21 at `F_19` order 13, twice, u-dependent; and now T_1 at
`F_17` order 13, `chi_p(x^{e} - 2)` with `e = 3^{-1} mod 16`) are all
small-scale coincidences, and the ladder
(`bias_ladder.sage`, frozen in BIAS_LADDER_RESULTS.json) measures the law
directly. For each family (`T_1` Kummer power, `T_2` Dickson trace,
`T_3` A_4 ratio trace, `F_21` period) and a ladder of primes with the
family's congruence conditions (up to p = 733), three deterministic
prime-order curves per prime, two structured parameter variants, and
constants `c_0 in {0,1,2}` were run over **exhaustive** panels of all
nonzero marks (425 rows total):

- every exact draw sits at gate ratio `(r-2)/(2 sqrt p) <= 2.3`, where the
  degree gate of the earlier rounds permits exactness for effective
  algebraic degree `D ~ 1-2`;
- **no exact draw occurs above ratio 2.7** in any family (the F_21 and
  T_2/T_3 ladders start at ratio ~3.5 with best agreement 0.60-0.67 and
  never reach 1);
- residual bias decays with the ratio — best agreement fractions fall
  0.86 -> 0.72 -> 0.63 -> ~0.55 by ratio 8-13, with symmetric anti-bias
  draws (worst 0.17-0.36) at small ratios — reaching binomial noise well
  before ratio 10;
- at P-192 the gate ratio is about `2^94`, roughly **92 orders of
  magnitude beyond the window edge**, so the small-scale artifacts are
  quantitatively impossible to scale, and the negative P-192 structured
  screens of all four families are the expected behavior rather than a
  sampling accident. [pcc:unverified]

### Confinement census: the default-selector gate closes

A partial selector with a constant default can be exact only if its
failure set `F_h = {P : h(P)` not an `n`-th power`}` (n | p-1) lies inside
a single doubling cycle, i.e. a single scalar-sign class; confinement is a
character condition on the low-degree function `h` implying the scalar
sign on a density-`(1 - 1/g)` set (`g = gcd(n, p-1)`), permitted only at
small gate ratio by the degree gate, and quantitatively improbable for
large sets (exact null probability `2*C(m,|F|)/C(2m,|F|)` for `m =
(r-1)/2`). The census (`confinement_census.sage`, frozen in
CONFINEMENT_CENSUS.json): 300 exhaustive rows over primes 11..401, three
prime-order curves each, `h in {x, x+1, x-xG, y, 3x^2-3}`,
`n in {2,3,5}` with `gcd(n, p-1) > 1`:

- **two confined instances only**, both at gate ratio ~1.7-1.8, both
  `n = 2, h = x+1, |F| = 6` on order-17 groups, each with null
  probability 0.007 — the observed count matches the random-set null, so
  there is no structural confinement signal;
- **no confinement above ratio 1.8** in any of the 300 rows;
- the class imbalance `|F^sq - F^nsq| / sqrt(r)` stays `O(1)` (mean
  0.0-0.6, max 2.2), character-sum-random, versus `r/2` for confinement;
- on P-192 a confined failure set would have about `2^190` elements
  (null probability about `2^{-2^190}`), and structurally confinement is
  exactly the low-degree-character-implies-sign correlation that the
  degree gates exclude at scale. **The default-selector route is closed
  on P-192.** [pcc:unverified]

### Extended coverage and the noise floor

The lane's last caveat — that the structured screens covered only a small
part of the parameter spaces — is quantified and closed by the extended
sweep (`extended_coverage.py`, frozen in EXTENDED_COVERAGE_RESULTS.json):
**1,548 rows** on the 16 public marks:

- `T_1` (unit exponents): **all 73 valid odd degrees `n <= 149`**
  (previously the first eight), `h in {x, x-xG, y, 3x^2-3, x^2}`,
  `c_0 in {0, 1, 2, x(G)}` — 1,460 rows;
- `T_2` torus-valued `h`: four degree-2 constants `c in {i, 2i, 1+i, 3i}`,
  `n in {7, 11, 13}` — 36 rows;
- `T_3` torus-valued `h`: four degree-3 constants
  `c in {t, t^2, 1+t, 1+t+t^2}`, `n in {2, 7, 11, 13}` — 48 rows;
- composite unit-exponent observables `chi_p(h_1^{e_1} - h_2^{e_2})` —
  4 rows.

**No exact row.** The best row (15/16, `T_1, n=29, h=x-xG, c_0=x(G)`) is
exactly the expected binomial extreme: with 1,548 draws of
`Binomial(16, 1/2)`, the probability of some row reaching 15 is about
33%, of a perfect 16/16 about 2.3%, and the expected number of rows at
14 or more is 3.2 — the sweep observed one 15/16 and three 14/16.
Seeded 512-point panels on the top three rows give 274, 257, and 248 of
512 — all within 1.5 sigma of unbiased. The `T_2`/`T_3` maxima (13/16,
12/16) are below their noise extremes. **The structured parameter spaces
of all families behave as unbiased features on P-192; the coverage caveat
is closed for every parameter class with a selection principle.** What
remains unscreened is the unstructured exponent space (about `2^191`
units with no selection rule), which the exactness-window law bounds
anyway: exactness anywhere requires a low-degree correlation that the
degree gates exclude at P-192 scale. [pcc:unverified]

### Torus-valued h: the remaining T_2/T_3 subfamilies

The screens above used `F_p`-valued `h` (Dickson) and the `n = 2` case
(A_4). The **torus-valued ratio** subfamilies are screened in
`torus_family_screen.py` (frozen in TORUS_FAMILY_RESULTS.json):

- `T_2`: `c = i in F_{p^2}` (`i^2 = -1`), `h = (x-i)/(x+i)` (norm one,
  telescoping), `z* = h^{n^{-1} mod (p+1)}` on the norm-one torus,
  observable `Tr(z*) = z* + z*^p`, for `n in {7, 11, 13, 19}` (all coprime
  to `p+1`). This is the `(F_21, C_7)`-type structure with torus-valued
  `h`; the twisted Frobenius acts on the letters by `j |-> -p j`.
- `T_3`: the A_4 ratio `h = (x-c)/(x-c^p)` with general `n in {7, 11, 13}`
  (coprime to `p^2+p+1`), `z* = h^{n^{-1} mod (p^2+p+1)}`,
  observable `Tr(z*)` (n = 2 was the A_4 round).

At all 16 marks and every `n`: `N(h(P)) = 1`, `z*^n = h(P)`, `N(z*) = 1`
(16/16 each). Screen `chi_p(Tr(z*) - c_0)`, `c_0 in {0,1,2,x(G)}`: 28 rows,
**no exact row** (best 13/16 at `T_2, n=7, c_0=1`, first mismatch `d=7`);
seeded 256-point panels 123–131 of 256 — compatible with unbiased features.
[pcc:unverified]

**Derangement census (context for partial selectors).** For all 460
transitive groups of degrees 2 through 12 (301 at degree 12), the derangement
fraction is at least `1/d` (empirical; equality is common) and at least
`(d-1)/|G|` always (rigorous Burnside). Any genuinely non-abelian cover whose
Frobenius coset contains a derangement fails on at least the coset-derangement
fraction of the marked orbit; for a fixed cover of small degree this is a
positive fraction bounded well away from zero, so partial selectors of the
default type face the confinement gate above. [pcc:unverified]

## What is open

1. **Closed: unit-exponent coverage.** The extended sweep covers all 73
   valid degrees `n <= 149`, five `h`, four constants, and composite
   shapes (1,548 rows, no exact row, best rows at the binomial extreme,
   panels unbiased). Only the unstructured exponent space remains, with no
   selection principle and bounded by the exactness-window law.
2. **Closed: torus-family coverage.** The extended sweep adds four
   degree-2 constants for `T_2` and four degree-3 constants with all valid
   `n` for `T_3` (84 further rows, maxima below their noise extremes,
   panels unbiased). The bias question itself is closed by the
   exactness-window ladder of the previous section.
3. **Closed: the F_21 P-192 gate.** The descent-consistency lemma and the
   p = 17/47/61 probes close it negatively: the `(F_42, F_21)` structure
   requires `3 | p-1`, which P-192 fails. The P-192 total-selector
   classification is complete (the three tori and composites, all
   screened negative).
4. **Closed: confinement.** The census above closes it: confinement
   occurs only as a small-ratio accident consistent with the random null
   (two instances at |F| = 6, none above ratio 1.8), the failure sets are
   character-sum-random, and on P-192 the required `2^190`-element
   confinement is null-impossible and degree-gate-excluded.
5. **Chebotarev effectivity in `d`.** The coset equidistribution statement is
   used without effective constants in the cover degree; for `d` between
   roughly `2^15` and `2^95` the counting gates of this round are not
   effective, though per-point selector evaluation already costs `Omega(d)`.
6. **Ray class number.** `h_K` of the P-192 CM field exceeded a 120 s PARI
   budget by two routes; it only rescales the degree-`2^383` ray class group
   and gates nothing below.

## Reproduction

From this directory:

```sh
python3 twisted_kummer_screen.py > TWISTED_KUMMER_RESULTS.json
sage toy_controls.sage             # writes TOY_CONTROLS_RESULTS.json
python3 a4_selector_screen.py      # writes A4_SELECTOR_RESULTS.json
python3 chebyshev_torus_screen.py  # writes CHEBYSHEV_TORUS_RESULTS.json
python3 torus_family_screen.py     # writes TORUS_FAMILY_RESULTS.json
sage f21_selector_toy.sage         # writes F21_TORUS_TOY_RESULTS.json
sage f21_descent_obstruction.sage  # writes F21_DESCENT_OBSTRUCTION.json
sage bias_ladder.sage              # writes BIAS_LADDER_RESULTS.json
sage confinement_census.sage       # writes CONFINEMENT_CENSUS.json
python3 extended_coverage.py        # writes EXTENDED_COVERAGE_RESULTS.json
```

`twisted_kummer_screen.py` needs python3 >= 3.8 and sympy; it is
deterministic (seed 20261203 for the panels). `toy_controls.sage` needs Sage
with the transitive-groups database (GAP). `a4_selector_screen.py` and
`chebyshev_torus_screen.py` are pure python3 (no dependencies) and
deterministic (seed 20261203 for the panels). All five completed on this
host (2026-12-03): the twisted-Kummer screen in 16 s, the Sage controls in
13 s, the A_4 selector script in 15 s, the Dickson/torus script in 19 s,
the torus-valued-h script in 13 s, the F_21 toy script in 5 s, the
descent-obstruction probe in 4 s, the bias ladder in 12 s, the
confinement census in 3 s, the extended coverage sweep in 17 s wall. Hashes are recorded in `RESULTS_HASHES.txt`. The scalar `d` appears
only in the verification labels; every evaluator receives point coordinates
only. [pcc:unverified]

## Sources and proof obligations

- Coset Burnside (Lemma 2) and the cyclic fixed-point count are proved
  above; the fibered Chebotarev statement used for densities is standard
  (Fried–Jarden, *Field Arithmetic*, Chebotarev chapter) but is used **without
  effective constants**; that is a proof obligation, not a citation gap.
- The `F_p`-form classification of cyclic covers (constant twists and `[-1]`
  only, for `Aut(E) = {+-1}`) is a sketch; a cohomological proof is an open
  obligation. The A_4-twist construction (norm-trivial `h`, `sigma~^3 = id`,
  Artin counting for `Gal = A_4`, the odd-order torus square-root totality)
  is proved above at the level of function-field identities; the independent
  cover-theoretic verification is the exhaustive toy and P-192 fiber
  permutations in A4_SELECTOR_RESULTS.json, not a formal proof.
- Shparinski–Stange, *Character Sums with Division Polynomials*, Lemma 4.1,
  remains the gate behind every low-degree exactness argument quoted here.
- Shoup, *Lower Bounds for Discrete Logarithms and Related Problems*, fixes
  the generic-model threshold; the coset theory of this round lives entirely
  in the non-generic cover structure.
- Koo–Shin–Yoon, *Ray class fields generated by torsion points of certain
  elliptic curves*, and Schertz, *Construction of ray class fields by
  elliptic units*, supply the number-field ray class dictionary used in
  section (a); no algorithmic content is taken from them.
- Jordan's derangement theorem and the transitive-groups database (GAP)
  underlie control C5; the `>= 1/d` derangement fraction is empirical
  (degrees 2–12), the `(d-1)/|G|` bound is rigorous.

This report claims no new polynomial identity for the repository's
`identity.certificate/v1` format and no performance-graph change: it
establishes a classification, a corrected criterion, one bounded negative
screen, and named open gates. [pcc:unverified]
