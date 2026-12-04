# P-192 ray class fields and non-Galois selectors: coset classification and the twisted-Kummer screen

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
   with the classification of the cyclic cases and a bounded P-192 screen of
   the resulting observable family;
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

## Non-cyclic total cosets and the constructibility gate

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

So combinatorially, total selectors exist with abelian non-cyclic
(`V_4`) and genuinely non-abelian (`D_10`, `D_14`, Frobenius `21`) geometric
monodromy. Whether any of these is **realizable** as an `F_p`-cover of the
fixed curve `E` — for `Aut_Fp(E) = {+-1}`, the arithmetic normalizer must
permute the intermediate subcovers of the geometric cover, which forces
multiplicative relations (product-square conditions) among conjugate
rational functions; the natural constant-field constructions are obstructed
by an `H^2`-type sign product around the cycle (sketch, not proof, in this
round) — is the named open gate of this lane. The cyclic census entries are
exactly the isogeny and Kummer types classified above; the `V_4/D_10/D_14`
entries have no known cover realization on a fixed prime-order curve.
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

1. **Unit-exponent coverage.** The screen covers
   `n in` {first eight valid degrees}`, 4 functions h, 4 constants c,
   one shape `chi_p(h^e - c)`. The family has about `2^191` exponent choices;
   no coverage claim is made beyond the frozen panel. A positive-bias search
   over structured subfamilies (e.g. `e` from small `n^{-1}`, composite
   observables `Phi(x, y, h^e)`) is the cheapest next screen.
2. **Non-cyclic total cosets.** Construct, or rule out, an `F_p`-cover of the
   P-192 curve realizing a `V_4/D_10/D_14`-type total coset; the observable
   would then be a new cheap total family outside the power permutations.
   The cohomological obstruction sketch above is the starting point.
3. **Confinement.** A cover whose failure set is confined to one doubling
   cycle (one sign class) yields an exact default-selector evaluator; no
   candidate is known, and the canonical `n | (p-1)` families fail it at
   public marks.
4. **Chebotarev effectivity in `d`.** The coset equidistribution statement is
   used without effective constants in the cover degree; for `d` between
   roughly `2^15` and `2^95` the counting gates of this round are not
   effective, though per-point selector evaluation already costs `Omega(d)`.
5. **Ray class number.** `h_K` of the P-192 CM field exceeded a 120 s PARI
   budget by two routes; it only rescales the degree-`2^383` ray class group
   and gates nothing below.

## Reproduction

From this directory:

```sh
python3 twisted_kummer_screen.py > TWISTED_KUMMER_RESULTS.json
sage toy_controls.sage            # writes TOY_CONTROLS_RESULTS.json
```

`twisted_kummer_screen.py` needs python3 >= 3.8 and sympy; it is
deterministic (seed 20261203 for the panels). `toy_controls.sage` needs Sage
with the transitive-groups database (GAP). Both completed on this host
(2026-12-03): the P-192 screen in 16 s wall, the controls in 13 s wall.
Hashes are recorded in `RESULTS_HASHES.txt`. The scalar `d` appears only in
the verification labels; every evaluator receives point coordinates only.
[pcc:unverified]

## Sources and proof obligations

- Coset Burnside (Lemma 2) and the cyclic fixed-point count are proved
  above; the fibered Chebotarev statement used for densities is standard
  (Fried–Jarden, *Field Arithmetic*, Chebotarev chapter) but is used **without
  effective constants**; that is a proof obligation, not a citation gap.
- The `F_p`-form classification of cyclic covers (constant twists and `[-1]`
  only, for `Aut(E) = {+-1}`) is a sketch; a cohomological proof is an open
  obligation.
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
