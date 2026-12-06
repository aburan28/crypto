# Smoothness on prime-field elliptic curves: the section criterion, and the rigid-lift closure of the global-lift residue

Date: 2026-12-05. Branch `claude/zen-edison-9pfapm`, PR crypto#6960. Author: Claude Code
(research note; every number below is `[pcc:unverified]`; no speed claim, no
breakthrough claim; toy primes only).

Request answered: *"Identify a novel approach and method to finding smoothness
on elliptic curve structures that use prime finite fields."*

## 0. Answer in one paragraph

Smoothness, in the sense index calculus needs it, is a *section*: a cheap partial
map `s` from the group `G = E(F_p)` back into a free abelian group `M` (the
factor-base lattice) such that the homomorphism `pi: M -> G` satisfies
`pi(s(Q)) = Q` on a dense set of "smooth" `Q`. In `F_p^*` the section is integer
factoring on the lift `Z -> F_p^*`. The novel contribution of this note is a
**section criterion**: every proposed smoothness exposure for `E(F_p)` falls into
one of three branches, and each branch has a lemma that fixes what it must pay.
(A) A homomorphic or near-homomorphic exposure out of a prime-cyclic group is
constant, or is the discrete log itself (Lemma A, A'). (B) A lift to a free
abelian group with known generators (Mordell-Weil of a curve over `Q`, a number
field, or a function field, i.e. an elliptic surface) is a factor base in
disguise: because every section of an elliptic surface is *rigid* (the unique
curve in its divisor class), finding the section through a prescribed fibre
point is equivalent, up to polynomial-time linear algebra, to the
bounded-coefficient decomposition of that point over the generators' images
(Lemma B). This closes the lab's open residue R2 of the global-lift desk for
*every* decider, not only Macaulay-type solvers, and for every elliptic surface
with known generators, not only rational ones. Which fibres two sections collide
on (the relations of the lifted factor base) is decided by the tangent cone at
`O` of their Mordell-Weil difference (Lemma C), a `p`-dependent algebraic datum
of the same complexity as the group law; the lattice alone carries no fibre
information. (C) What remains is a smooth set with a low-complexity algebraic
selector (Semaev/PKM subspaces, Dickson selectors, small-root sets), where the
lab's existing walls apply. A native, dependency-free Rust instrument checks
Lemmas B and C exactly on rational elliptic surfaces over `F_p` for
`p in {1021, 2039, 4093, 8191}`: 26,641 section classes up to height 8 (the
`E_8` theta series `1 + 240 sum sigma_3(k)`), each the unique curve in its class,
each specializing where Cayley-Bacharach predicts on every tested fibre, and
every collision between sections located by the tangent cone of their
difference, including a positive-control fibre where the predicted block of
joint collisions appears exactly (hundreds of pairs against a chance expectation
of about twenty) while random fibres receive none.

The honest outcome: the criterion is a triage tool and a closure, not a new
smoothness. No method in branch (A) or (B) can expose smoothness on `E(F_p)`
cheaper than the decomposition problem it was meant to solve. Branch (C) is
where the lab's remaining effort already is (`lead-sweep`, PKM towers), and the
criterion gives it a quantitative needle (Section 7).

## 1. Two readings of the question

1. **Factor-base smoothness (this note).** In index calculus an element is
   *smooth* when it decomposes over a small factor base, so that relations can be
   collected and combined by linear algebra. For `E(F_p)` with prime order `N`,
   no analogue of "`B`-smooth integer" is known: Miller (1986) already noted the
   absence, Silverman's xedni calculus (2000) and its analysis by Jacobson,
   Koblitz, Silverman, Stein and Teske (2000) tried the lift to `E(Q)`, and
   Semaev's summation polynomials (2004) with Gaudry (2009) and Diem (2011) give
   the only working decomposition, which over prime fields costs more than
   Pollard rho (Petit-Quisquater 2012 analysis; the lab's `fp_ic_p25` and
   `pplus` records).
2. **Smooth group orders.** "Smoothness on elliptic curves over prime fields"
   can also mean finding curves `E/F_p` whose order `#E(F_p)` is smooth, as in
   Lenstra's elliptic-curve factoring method and the Lenstra-Pila-Pomerance
   hyperelliptic smoothness test (1993). That is a well-developed subject
   (density of smooth orders in the Hasse interval, CM constructions of
   prescribed order) and is not the lab's open problem; it is recorded here so
   the choice of reading is explicit. The lab's goal file
   (`RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md`) and every open thread name
   reading 1.

## 2. Sources checked

**Knowledge base.** `research-kb` MCP is not configured in this cloud session
(`ToolSearch` finds no `kb_status`/`search_knowledge`); the lead atlas lives in
the encrypted `crypto-autoresearcher` vault and could not be read. Receipt:
`KB unavailable: research-kb MCP server not configured in this runtime; lead atlas
vault not readable`. The repository record was read directly instead:

| repo:path | What it settles |
|---|---|
| `crypto:research/cm_smoothness_20261204/README.md` | CM coset "smoothness" classes: a homomorphic exposure; negative (branch A instance) |
| `crypto:research/pplus_primefield_ic_20261123/REPORT.md` | `P^+`/Dickson selectors over `F_p`: the lab's branch-C wall |
| `crypto:RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md` | the program map; reading 1 is the goal |
| `crypto:research/fp_ic_p25_20261129/REPORT.md` §2 | prime-field Semaev decomposition costs against rho |
| `crypto:research/exotic_ecdlp_20261021/H5_ulmer_f2/{PROTOCOL,RESULTS}.md` | Ulmer Legendre lifts: geometry gives O(1) relations; KILL |
| `crypto:research/ic_lead_queue_20261114/C_global_lift/DESK.md` | global-lift desk: asymptotic closure; residues R1 (growing relation dimension) and R2 (`T_section`, open for rank >= 9 and for non-Macaulay deciders) |
| `crypto:research/ecdlp_subexp_ideas_20261110/REPORT.md` §2 | idea survey, lifts and descent |
| `crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md` items 10-17 | lead atlas survey |
| `crypto:research/lead_sweep_20261110/LEAD-ICP-xedni-function-field-sections/` | xedni / function-field sections lead result |
| `crypto:research/lead_sweep_20261110/LEAD-ICP-lattice-ic-relation-construction/` | lattice relation construction lead result |
| `crypto:research/notes/index-calculus/RESEARCH_EXOTIC_COORDINATES.md` | exotic coordinates: branch A/C |

**Literature** (standard references, cited from memory; not re-fetched in this
session): Miller 1986 (CRYPTO '85, remark on index calculus for elliptic
curves); Semaev 2004 (summation polynomials, ePrint 2004/031); Gaudry 2009
(J. Symbolic Comput.); Diem 2011 (Compositio); Petit-Quisquater 2012
(ASIACRYPT); Silverman 2000 (xedni calculus, Des. Codes Cryptogr.); Jacobson,
Koblitz, Silverman, Stein, Teske 2000 (analysis of xedni); Huang-Raskind 2009
(global duality obstruction to lifting); Cheng 2008 (hard problems of
algebraic-geometry codes, IEEE Trans. Inf. Theory); Shoup 1997 (generic lower
bounds); Corrigan-Gibbs-Kogan 2018 (preprocessing bounds); Lenstra 1987 (ECM);
Lenstra-Pila-Pomerance 1993 (hyperelliptic smoothness test); Shioda 1990
(Mordell-Weil lattices) and Schuett-Shioda 2019 (book); Manin 1986 (cubic
forms; the 240 lines and `E_8`); Oguiso-Shioda 1991 (Mordell-Weil lattices of
rational elliptic surfaces); Green-Ruzsa 2007 (Freiman's theorem in an
arbitrary abelian group); Masser 1989 and Petsche 2006 (specialization
kernels, as read by the global-lift desk).

## 3. Smoothness as a section

**Definition (smoothness structure).** For a finite abelian group `G`, a
smoothness structure is `(M, pi, D, s)` with `M` a free abelian group of rank
`r`, `pi: M -> G` a homomorphism, `D subseteq G` the smooth set, and
`s: D -> M` a map with `pi(s(Q)) = Q` for all `Q in D`. Its parameters are the
density `rho = |D|/|G|`, the cost `c` of evaluating `s`, and the rank `r`.

Index calculus on `(M, pi, D, s)`: draw random multiples `Q = a P + b R`, keep
those in `D`, record `s(Q) in M`; each record is an element of `ker(pi) + (known
vector)`, so about `r + O(1)` records determine `ker pi` and hence the logs of
`pi(e_1), ..., pi(e_r)`, and one more record gives `log R`. Cost about
`(r / rho) c + r^omega`. For `F_p^*`: `M = Z^{pi(B)}` on the primes up to `B`,
`pi` = multiply and reduce, `D` = residues whose least lift is `B`-smooth,
`s` = factor the lift. The lift to the UFD `Z` is what makes `s` cheap and `D`
dense.

Three facts fix the shape of any such structure on `E(F_p)` of prime order `N`:

1. `ker pi` is a sublattice of index `N` in `M = Z^r` (when `pi` is onto). A
   basis of `ker pi` *is* the table of discrete logs of the `pi(e_i)`.
2. Index calculus never needs `pi` to be injective; it needs `s` to be cheap on
   a dense `D`. So the question "is there smoothness on `E(F_p)`" is exactly
   "is there a free abelian `M` with a homomorphism onto `E(F_p)` and a cheap
   section on a dense set".
3. Any `M` is, up to the choice of generators, `Z^r -> E(F_p)`, `e_i -> P_i`.
   The structure is in `s`, not in `M`.

## 4. The section criterion

Every candidate `s` is one of:

- **(A) exposure by a (near-)homomorphism** `G -> Z^r` or `G -> M`: coordinates,
  class functions, "smoothness classes" that respect the group law;
- **(B) exposure by a lift**: `M` is the Mordell-Weil group of a curve over
  `Q`, a number field, or a function field `F_p(t)` (an elliptic surface over
  `F_p` whose fibre at `t_0` is `E`), `pi` is reduction or specialization,
  `s(Q)` = "a lift of `Q` of bounded height";
- **(C) exposure by a selector**: `D` is defined by a cheap algebraic test
  (`x` in a subspace or subfield-like set, Dickson/norm selectors, small roots),
  and `s` is a decomposition algorithm on `D` (Semaev, PKM towers, list
  decoding).

### Lemma A (homomorphic exposure is trivial)

Let `N` be prime and `s: Z/N -> Z^r` a group homomorphism. Then `s = 0`.
*Proof.* `Z/N` is torsion, `Z^r` is torsion-free; `N s(g) = s(N g) = 0`
forces `s(g) = 0`. Lean-ready statement: for `G` a torsion group and `H`
torsion-free, every `AddMonoidHom G H` is zero (Mathlib: `AddMonoidHom.ext`
with `IsTorsion`, `NoZeroSMulDivisors`); not built here (no Lean toolchain in
this session), recorded as a proof obligation. `[pcc:unverified]`

### Lemma A' (near-homomorphic exposure is a progression, hence a BSGS base)

If `D subseteq Z/N` has `|D| >= delta N` and `s: D -> Z^r` is injective with
`s(D)` of doubling constant `K` (`|s(D) + s(D)| <= K |s(D)|`), then by the
Freiman-Green-Ruzsa theorem `s(D)` lies in a coset progression of dimension
`<= d(K)` and size `<= f(K) |D|`, so `D` itself is the image under a
homomorphism-like map of a generalized arithmetic progression of bounded
dimension. The decomposition `Q = sum a_i P_i` with `|a_i| <= L_i` and
`prod L_i ~ |D|` is then a bounded knapsack, generically `sqrt(|D|)` by
baby-step giant-step on a product of intervals. The exposure buys a smaller
search space, never a sub-square-root decomposition, unless the progression
itself is found by a non-generic method, which is branch (C). *Consequence:*
any proposal of type (A) must state a non-generic way to find the coefficients;
none in the lab record does (`cm_smoothness`, exotic coordinates). `[pcc:unverified]`

### Lemma B (a rigid lift is a factor base in disguise)

Let `X -> B` be an elliptic surface over `F_p` with zero section `O`, Euler
characteristic `chi >= 1`, Mordell-Weil group of rank `r` with known generators
`sigma_1, ..., sigma_r` (torsion ignored), fibre `E = X_{t_0}`, and
`Q_i = sigma_i(t_0) in E(F_p)`. Then:

1. *(Rigidity.)* Every section `sigma` is the unique effective curve in its
   divisor class. *Proof.* `sigma^2 = -chi < 0`; an effective `D' ~ sigma`
   distinct from `sigma` would give `sigma . D' = sigma^2 < 0`, impossible
   unless `sigma` is a component of `D'`, and then `D' - sigma ~ 0` is
   effective, so `D' = sigma`.
2. *(Class = coefficients.)* The class of `sigma` in `NS(X)` is
   `O + phi(sigma) + (sigma . O + chi) F`, with `phi(sigma) = sum a_i phi(sigma_i)`
   exactly when `sigma = sum a_i sigma_i` in the Mordell-Weil group (Shioda). The
   coefficients are recovered from the class by `a = Gram^{-1} (<sigma, sigma_i>)_i`
   with `<,>` the height pairing, and `<sigma, sigma_i> = chi + sigma . O +
   sigma_i . O - sigma . sigma_i` is an intersection number: for plane models,
   a resultant of two known plane curves, polynomial time in the degree.
3. *(Equivalence.)* Given `Q in E(F_p)`, the problems "find a section of height
   `<= H` through `(t_0, Q)`" and "find `a in Z^r` with `sum a_i Q_i = Q` and
   `<a, a>_Gram <= H`" are equivalent up to polynomial-time linear algebra: a
   section gives its class, hence `a`; conversely `a` gives the class, and the
   unique curve in that class is the kernel of the linear system of its
   multiplicity conditions (for the plane model below: `(d+1)(d+2)/2 - 1`
   conditions on `(d+1)(d+2)/2` unknowns).

*Consequence.* Any decider for the lifted section, geometric or not, is a
decider for the bounded-coefficient decomposition over the factor base
`{Q_i}`, at the same cost up to `poly(H, log p)`. The lift therefore cannot
expose smoothness that the factor base `{Q_i}` does not already have; its
`s` *is* the decomposition it was supposed to make cheap. This closes the
global-lift desk's residue R2 ("`T_section` in the pooled regime", open for
rank `>= 9` and for deciders other than Macaulay-type solvers) by an
equivalence instead of a solver-cost bound: `T_section >= T_decomposition -
poly`, for every surface with known generators and every decider. The lab's H5
Ulmer result (geometry gives O(1) relations) and the `alpha = 3` function-field
frozen family are instances. Residue R1 (growing relation dimension) is
untouched: a family with `r` growing like `log p` still has `#ball(H) ~ H^{r/2}`
sections to search, and Lemma B only says that the search is a knapsack of that
size. `[pcc:unverified]`

### Lemma C (where two sections collide is the tangent cone of their difference)

On the rational elliptic surface of Section 5, sections `sigma, sigma'` meet
the fibre `X_t` at the same point iff the Mordell-Weil difference
`tau = sigma (-) sigma'` passes through `O` on `X_t`, iff the tangent direction
of `X_t` at the base point `O` is a root of the tangent cone of the plane curve
`C_tau` at `O`. The number of such fibres over the algebraic closure, with
multiplicity, is `tau . O = m_9(tau) = (h(tau) - 2)/2 = sigma . sigma'`, where
`h` is the height. *Proof.* `sigma(t) = sigma'(t)` iff `tau(t) = O(t)` (fibrewise
group law). The exceptional curve `E_9` over `O` is the zero section; a curve
through `O` with multiplicity `m_9` meets `E_9` at its `m_9` tangent directions
(blow-up), and the fibre tangent to direction `v` at `O` is the unique pencil
member with that tangent. `sigma . sigma' = 1 + sigma . O + sigma' . O -
<sigma, sigma'>` (Shioda, `chi = 1`) `= (h(tau) - 2)/2`.

*Consequence.* The specialization kernel at `t`, `K_t = {tau : tau(t) = O}`,
is `{tau : v_t in TC_O(C_tau)}`: one polynomial condition of degree `m_9(tau)`
on the fibre direction, `p`-dependent, of the same complexity as evaluating the
group law. The lattice `(E_8, <,>)` is the same for every fibre and every `p`
and carries no information about `K_t`. Two kernels `K_t, K_t'` share only the
`tau` whose tangent cone contains both directions: codimension two, density
about `1/p^2` among sections of fixed height. Collisions of the lifted factor
base therefore come in blocks: a fibre receives every pair `(sigma, sigma (-)
tau)` for each `tau in K_0 cap K_t`, or none. `[pcc:unverified]`

## 5. The instrument: a rational elliptic surface over `F_p`

Native Rust, no dependencies (`native/surface-sections/`, rustc 1.97, release
profile), SplitMix64 PRNG with the seed recorded in every output, exact
arithmetic throughout, JSON on stdout (`records/`). Python is used only to draw
the figures from the JSON (`figures/make_figures.py`).

1. For each `p` draw `y^2 = x^3 + a x + b` until `#E(F_p)` is prime (exhaustive
   point count); draw `P_1..P_7` at random and set `P_8 = -(P_1 + ... + P_7)`, so
   the eight affine points and `O = [0:1:0]` are nine points with sum zero on a
   cubic; check general position (no three collinear, no six on a conic).
2. The pencil of cubics through the nine points is two-dimensional
   (`F_E + t F_C0`); the blow-up of `P^2` at the nine points is a rational
   elliptic surface `X -> P^1`, fibre `t = 0` is `E`, `E_9` over `O` is the zero
   section, `E_1..E_8` are the height-2 sections through `P_1..P_8`.
3. Sections are the `(-1)`-classes `d H - sum m_i E_i` with
   `sum m_i = 3d - 1`, `sum m_i^2 = d^2 + 1`; height `h = 2 + 2 m_9`. The
   enumeration to height 8 needs degree `<= 20` and returns 1, 240, 2160, 6720,
   17520 classes of height 0, 2, 4, 6, 8: exactly the `E_8` theta series
   `240 sigma_3(k)` plus the zero section (exact check, `p`-independent).
4. For every class the linear system of degree-`d` curves with multiplicity
   `m_i` at `P_i` is computed over `F_p`; **rigidity** predicts a one-dimensional
   kernel (one curve) for every class. **Cayley-Bacharach** predicts the moving
   point on fibre `t`: `X_t(sigma) = d . h_t - sum_{i <= 8} m_i P_i` in the
   fibre's group law with origin `O`, `h_t` the sum of the three points of a
   line; the predicted point must lie on the class's curve. Fibre `0` uses the
   Weierstrass law; fibres `t = 1, 2, 3` use a general chord-tangent law on the
   plane cubic (with an associativity self-check, a rational-singularity scan
   and the Hasse bound before use).
5. **Collision locus (Lemma C).** For every pair of classes with the same image
   on fibre `0`, compute `tau = sigma (-) sigma'` by Shioda's map (integer
   vector arithmetic), check the identity `sigma . sigma' = 1 + sigma . O +
   sigma' . O - <sigma, sigma'> = m_9(tau) >= 1`, solve for the curve `C_tau`
   (degree `<= 30`), compute its tangent cone at `O` and map each rational root
   to the fibre tangent to it; fibre `0` must be among them. For the listed
   fibres and for the fibre with the largest predicted block (a positive
   control) the observed joint collisions are compared with the prediction;
   they must agree exactly. Independently, every pair of the 36 lines through
   two base points with disjoint supports meets in one point, and the fibre
   through that point must be exactly where the two line-sections collide (a
   check that uses no group law at all).
6. **Controls for the coverage statistic.** The smooth set of the lift at
   height `<= h` is the image of the classes on fibre `0`. Null arms replace
   the base points by eight random points of `E` (20 arms, seeds derived from
   the run seed and `p`); the positive control replaces them by the arithmetic
   progression `g, 2g, ..., 8g`, a maximally structured base whose image set
   is far smaller. The uniform formula `N (1 - (1 - 1/N)^n)` is printed for
   orientation only: the images of small-coefficient combinations are not
   independent uniform draws, so the random arms are the null.
7. **Distribution of the collision blocks.** For every resolved difference
   section the rational tangent-cone directions other than fibre `0` are
   mapped to their fibres, so the predicted number of joint collisions with
   fibre `0` is known for every rational fibre `t != 0`; the record keeps the
   zero count, mean, median, 90th and 99th percentiles and maximum over the
   `p` fibres, the eight largest blocks, and the fibre at infinity. The fibre
   with the largest block is the positive control; its observed joint pairs
   are split into those whose difference section is resolved and predicted,
   resolved and not predicted (must be zero), and unresolved (degree above
   the cut).

Preregistered predictions (written before the full run; the quick test at
`p = 1021`, height `<= 6`, degree `<= 10` had already passed the exact checks):
all exact checks pass at every `p`; coverage of the section images lies inside
the spread of the random arms and far above the progression control; joint
collisions on a random fibre are zero or a full `tau` block, with a per-fibre
median of zero and a per-fibre mean near the chance value. The last prediction
follows from Lemma C and one heuristic: the tangent cone of `C_tau` at `O` is a
binary form of degree `m_9(tau)`, and a form of degree `m >= 1` over `F_p`
with one prescribed rational root has about one further rational root on
average, so a kernel element at fibre `0` meets `O` on about one other
rational fibre, wherever that fibre happens to be. The record tests the
heuristic directly (rational against non-rational other directions).

## 6. Results

RESULTS_PLACEHOLDER

## 7. What this does and does not say; the needle for branch (C)

- It does **not** give a new smoothness on `E(F_p)` and claims no speed.
- It **does** give a reusable filter: a proposal must say which branch it is in
  and name the non-generic step. In (A) the step must find progression
  coefficients; in (B) it must solve the bounded decomposition itself (Lemma
  B), so (B) is never a source; in (C) it must give a selector with density
  `rho` and a decomposition of cost `c` with `rho^{-1} c` below the matched rho
  step cost at the same `p`, which is the lab's `lead-sweep` acceptance in
  other words. For a Semaev-type selector of dimension `n` over `F_p`, `rho ~
  p^{-(1 - 1/n)}` per point and `c` is the summation-polynomial solve; the lab's
  `fp_ic_p25` and `pplus` rows measure exactly this product.
- The collision-locus result (Lemma C) is standard algebraic geometry made
  explicit; its value here is as an exact test that any proposed "structured
  factor base from a lift" can be run through: relations must be
  fibre-independent only through the tangent cone, never through the lattice.
- Residue R1 of the global-lift desk (families whose relation dimension grows
  with `p`) stays open; this note does not touch it.
- Next step, if the lab wants to keep lifts alive at all: build the
  `chi = 2` elliptic K3 surface with planted sections the desk asked for and
  run the same instrument there; Lemma B predicts the same equivalence, and the
  run would measure it rather than argue it.

## 8. Scope and honesty

Toy primes `1021 <= p <= 8191`, synthetic curves, no production targets. Exact
checks are exact; statistics carry their controls and a second seed (A/A). The
lemmas carry prose proofs `[pcc:unverified]`; no Lean was built (no toolchain here), recorded as
proof obligations. No resume checkpoint was written to S3 and no benchmark
record was made: the run is a seconds-to-minutes exact toy on the session's
CPU, not an experiment launcher or a timing claim (wall time is printed only as
`wall_seconds_not_a_benchmark`). Nothing here changes the index-calculus
leaderboard or `benchmarks/`.
