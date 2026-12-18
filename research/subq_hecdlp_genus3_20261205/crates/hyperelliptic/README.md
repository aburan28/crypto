# Hyperelliptic Jacobian DLP benchmark

A Rust solver and benchmark for smooth odd-degree hyperelliptic curves over odd
prime fields. It compares index calculus and Pollard rho on seeded synthetic
fixtures with known prime-order subgroups. Jacobian arithmetic, polynomial
factorization, relation collection, and modular elimination run in Rust.

## Build and run

The CLI uses Linux process and memory limits. Rust 1.85 or later is sufficient
to compile, test, solve, and benchmark the included fixtures. Fields, scalars,
and Jacobian orders in the manifest use unsigned 64-bit integers.

```sh
cargo build --release --locked
cargo test --locked
target/release/hyperelliptic bench results/smoke-fixtures.json results/smoke.jsonl
```

Run a particular method using a fixture ID and seed. The JSON result includes
the recovered scalar, completion status, timing by stage, peak resident memory,
relation counts, and matrix dimensions.

```sh
target/release/hyperelliptic solve results/smoke-fixtures.json \
  --case g3-q31-smoke-0 --variant two --base-scale 0.5 \
  --prefilter --linear sparse --seed 2 --verify-rows
```

The supplied manifest uses the version-one JSON format. A fixture stores the
expected scalar separately from the solver input. The benchmark verifies both
the multiplication identity and the fixture oracle before marking a solve
successful.

## Reproduce the experiments

PARI/GP is required only to generate new fixtures. Run with `gp` on PATH or set
`GP=/path/to/gp`. The generator computes the exact Jacobian order before
choosing a prime-order subgroup. The Rust seeds generate a fresh corpus in the
same manifest format.

```sh
target/release/hyperelliptic fixtures results/smoke-fixtures.json
target/release/hyperelliptic fixtures --suite grid results/grid-fixtures.json
target/release/hyperelliptic bench results/grid-fixtures.json results/tuning.jsonl \
  --profile tune --jobs 4 --seconds 8 --max-steps 20000
target/release/hyperelliptic bench results/grid-fixtures.json results/held-out.jsonl \
  --profile held-out --tuning results/tuning.jsonl --jobs 4
target/release/hyperelliptic bench results/grid-fixtures.json results/pivots.jsonl \
  --profile pivots --tuning results/tuning.jsonl --max-steps 50000
target/release/hyperelliptic bench results/grid-fixtures.json results/sampling.jsonl \
  --profile sampling --tuning results/tuning.jsonl --max-steps 50000
target/release/hyperelliptic report results/tuning.jsonl results/held-out.jsonl \
  results/report.md --pivots results/pivots.jsonl --sampling results/sampling.jsonl
```

[Benchmark report and crossover table](results/report.md)

## Sub-`q` HECDLP audit

The `subq-audit` command reproduces two classical exponent controls while
failing closed on the requested novelty claim:

- Gaudry--Nagao Weil restriction gives heuristic expected `Q^(5/6)` for
  genus three and `Q^(7/8)` for genus four over quadratic fields.
- An exact genus-three supersingular seed over `F_169` has prime Jacobian
  order `5,229,043` and embedding degree seven. Rust verifies the field,
  curve, theorem-derived Weil polynomial hypotheses, primality certificate,
  group order via prime torsion plus the Hasse bound, and a fixed
  source-Jacobian DLP recovered as `1,234,567`. A separate exact
  Cantor/Miller execution pairs the fixed generator and target independently
  into `F_(169^7)^*`; target BSGS recovers `1,234,567` again.
- A characteristic-two genus-four seed executes generalized Cantor/Miller
  arithmetic, a reduced Tate pairing from the order-241 source subgroup into
  `F_(2^24)^*`, and target BSGS. Both sides independently recover `73`.
- A fail-closed verifier recomputes the prior-art Gaudry--Nagao
  double-large-prime ledgers `Q^(5/6)` and `Q^(7/8)`, including Diem's exact
  staged-tree cutoff and storage exponents. A mechanics-only signed-endpoint
  tree-substitution transcript cancels every large-prime column and recovers
  `82` from a relation-matrix kernel selected without the answer. A second
  execution enumerates all 12,376 six-point multisets on the actual `F_169`
  genus-three factor curve, replays authentic Cantor relations, substitutes
  a tree into a `4 x 3` matrix, and recovers the fixed curve log
  `1,234,567` without a DLP oracle. A direct Riemann--Roch certificate also
  checks all 4,826,809 normalized coefficient tuples for a dense `F_169`
  target, reconstructs the unique completely split six-point solution, and
  replays its Cantor sum. Rust independently compiles the six actual
  coefficient-descent quadrics, constructs and certifies their
  64-dimensional grevlex quotient, converts it to lex shape position, and
  recovers exactly the same three chart solutions without scanning `F_13`.
  This is a fixed-field integration, not a varying-field scaling result.
  None of it establishes a new exponent or algorithm.
- A non-split `V_4` cover supplies the strongest surviving exponent-moving
  candidate.  For source genus `g` in `{3,4}` over `Q=p^2`, its
  genus-`3g` target has a degree-`g+4` projected Segre plane model and an
  odd-order injective transport through a 2-primary-kernel isogeny.  Diem's
  published full-DLP theorem then gives the conditional one-shot bounds
  `Q^(4/5+o(1))` and `Q^(5/6+o(1))`.  The cover, quotient, and isogeny
  geometry are prior art in substance; only the low-degree projection plus
  exponent synthesis remains a novelty candidate pending external review.
  Rust replays the exact exponent ledgers and bounded quotient identities. A
  fixed `F_(11^2)` control also recovers an independently committed source DLP
  with Cantor arithmetic and verifies the Frobenius-invariant positive support
  of the point-level quotient pullbacks. It does not implement arbitrary
  degree-zero transport, target-Jacobian arithmetic, or the staged target
  algorithm. No theorem supplies the required infinite family with a prime
  subgroup of order `Q^(g-o(1))`, so every acceptance gate stays false.
- A candidate proof-status improvement for Nagao's prior-art one-large-prime
  method recomputes exact `Q^(11/13)` and `Q^(15/17)` time ledgers, including
  the larger accepted-record storage terms `Q^(6/13)` and `Q^(8/17)`. Rust
  verifies explicit genus-three/four tangent-rank witnesses and a rank-free
  collision transcript that recovers `82`. The integrated varying-field
  inversion/decomposition solver, hard-prime infinite family, and external
  novelty review remain false.
- A checked prescribed-order parity-repair transcript selects a bounded
  `k <= 3`, preserves `G(q + 1)`, directly expands `T^3 G(T + q/T)`, forces
  `t` odd, and keeps the middle coefficient nonzero modulo `p`. The published
  root-stability argument is recorded but not independently executed; external
  review and hyperelliptic realization remain false.
- The successor audit proves a hard-subgroup dimension cap that rejects
  subpolynomial-kernel lower-dimensional decompositions, including the
  genus-four cyclic-triple Prym route. It implements a word-size genus-three/
  four RR compiler, symbolic Jacobian determinant, bounded separating-linear-
  form retries, and Rabinowitsch equations. A proof-carrying `BigUint` backend
  evaluates the normalized formulas at a certified 133-bit prime on
  deterministic synthetic genus-three/four inputs, reconstructs valid curves
  and Mumford targets by squarefreeness, coprimality, and exact-quotient
  checks, and agrees termwise with the valid `F_169` fixture. A resource-capped
  bridge at that 133-bit prime now constructs a 782-term degree-six Jacobian
  determinant and the seven Rabinowitsch equations, pins their canonical
  hash, and cross-checks the determinant by direct numeric elimination. A
  deterministic valid target has a specified nonsingular solution. The new
  bounded `BigUint` solver constructs and replays a grevlex basis, proves a
  64-dimensional quotient, converts it to shape position, completely
  enumerates the six-variable rational fiber without a field scan, filters by
  the independently evaluated determinant, and appends each unique inverse
  coordinate. Every retained point replays all seven original equations. A
  second exact certificate computes the determinant in shape coordinates,
  removes the complete gcd-at-infinity factor, records the saturation power
  and extended-Euclid inverse, transforms the appended-`z` basis, and proves
  both ideal containments with replayable bivariate cofactors. It therefore
  certifies the fixed 133-bit determinant saturation as an ideal and obtains
  exactly the same rational lifts. This is still not a direct seven-variable
  Groebner-basis execution. The `F_169` projection separately has three
  nonsingular solutions with the same replay checks. These remain fixed-width
  controls, not a varying hard-prime family.
  The word backend also
  verifies a valid `F_(19^2)` genus-four target with eight distinct split
  points, nonzero coefficient Jacobian, and a replayed saturation equation.
  It does not enumerate that target completely or run a direct
  seven-variable arbitrary-precision Groebner solve.
  A dense finite collector contract selects a kernel without answer
  coefficients, proves the induced raw relation nonzero, validates
  cofactor-projection parameters, and exhausts the uniform `5^5` beta fixture.
  It does not execute an ambient-Jacobian cofactor multiplication, scalable
  sparse nullspace, frozen staged collector, or varying-field inversion.
  A separate `F_169` displacement control forms answer-blind matrix inputs
  from only the named relation multiplicities after the upstream fixed
  transcript is replayed: the raw `7 x 6` matrix has rank six and
  Sylvester/Stein rank five in all 86,400 cyclic orderings, while the
  substituted `4 x 3` matrix has rank three in all 144 orderings. The
  accompanying entropy ledger rules out monomial shifts in the independent
  full-support model when the row-shift cycle breaks satisfy `k = o(n)` and
  the maximum column degree and rank satisfy `L rho = o(n)`. A second ledger
  proves that an answer-blind low-treewidth decomposition fixed before uniform
  relation sampling loses too many rows to improve the exponent. A conditional
  post-large-prime ledger also uses an exact balanced-separator union bound to
  prove linear primal-graph treewidth for independent uniform stage-one
  supports and for an *assumed* surviving independent-uniform terminal-support
  distribution. Under that model, treewidth-based symbolic LU costs
  `Q^(61/72)` and `Q^(113/128)`, worse than the classical controls. Endpoint
  collisions alone prove neither terminal-support survival nor independence,
  and these LU figures are not lower bounds for every exact solver. No actual
  curve collector is proved to satisfy the conditional model.
  An internal explicit-family candidate proof covers generic etaleness,
  bounded bad loci, exact group randomization, and cofactor-projected
  left-kernel extraction, pending independent external review and full staged
  implementation. A Howe--Zhu inert-prime repair makes the prescribed-order
  threefold absolutely simple on an infinite subsequence, but only at the PPAV
  level; hyperelliptic realization and every novelty gate remain open.
  The mixed Gaussian `Z[i]` branch also has an exact finite control at
  `p = 1993`: Rust and an exact PARI replay verify an ordinary absolutely
  simple class over `F_(1993^2)` of order
  `64 * 981517977278052769`, with a Pocklington certificate for the large
  prime. The maximal-order Deligne module has an explicit principal
  polarization, its Rosati involution sends `i` to `-i`, and the
  Oort--Ueno/strong-Torelli/descent chain proves that it is existentially the
  Jacobian of a hyperelliptic curve. No curve equation or other explicit
  model, infinite hard-prime family, exponent improvement, or novelty claim
  has been supplied.
  A separate bounded Rust control verifies the explicit curve
  `y^2 = x(x^2-1)(x^2-2)(x^2-5)` over `F_229`. Exhaustive square tables and
  one representative of every verified `{x,-x}` orbit over `F_229`,
  `F_(229^2)`, and `F_(229^3)` give complete point counts `218`, `52768`, and
  `12007442`, and Newton reconstruction gives
  `T^6-12T^5+235T^4-2760T^3+53815T^2-629292T+12008989`. Its rational
  Jacobian order is `11430976 = 64 * 178609`, with `178609` prime. The
  verifier proves absolute simplicity by irreducibility modulo 11 and a
  complete bounded root-ratio certificate: all 72 possible root-of-unity
  orders with `phi(n) <= 36` are excluded by squarefree transformed
  polynomials modulo 1009. Cofactor multiplication by 64 reaches the unique
  order-`178609` subgroup. This is one fixed finite control: it executes no
  DLP and proves no infinite hard family, exponent improvement, or novelty.
  Explicit simple supersingular genus-three/four templates reduce every other
  pairing stage to `Q^o(1)`, but the required near-full greatest-prime-factor
  theorem for their fixed-base cyclotomic orders is not known. New restriction
  families sharpen the remaining geometric-intersection and order
  subproblems. In genus three, order `2r` is incompatible with the
  Momose--Chao weak-cover families because their elliptic orders are divisible
  by four. An unconditional ambient `4r` replacement can be chosen ordinary,
  non-descending, and with full rational two-torsion, but no theorem places it
  in the thin hyperelliptic weak-cover locus; no unconditional hard curve
  family is established.

The fixed target BSGS executions demonstrate the pairing transports; they are
not the asymptotic quasi-polynomial finite-field solver. That solver flag
remains false, as do the geometry/rank hypotheses for the Weil-restriction attack,
independent fixture provenance, infinite-large-prime-family, novelty, and
goal-completion gates.

```sh
target/release/hyperelliptic subq-audit results/subq-hecdlp-audit.json
```

[Full theorem, prior-art, and blocker audit](results/subq-hecdlp-audit.md)

[Candidate double-large-prime verification boundary](results/subq-double-large-prime-candidate.md)

[Hard-prime-family theorem and obstruction audit](results/subq-hard-family-obstruction.md)

[Novel exponent leads and rejected routes](results/subq-novel-exponent-frontier.md)

[Non-split V4--Segre exponent candidate](results/subq-v4-segre-candidate.md)

[Successor dimension-cap and finite-etale frontier audit](results/subq-successor-frontier.md)

[Candidate one-large-prime proof](results/subq-one-large-prime-candidate.md)

## Bounded-decomposition optimization

The `degree-one` relation path now retains the distinct-degree groups produced
by its smoothness test, enforces the one-residual-prime quota before
equal-degree splitting, and reuses the groups to factor accepted relations.
For `q <= 7`, prime-field Frobenius uses exponent dilation followed by one
reduction. Other variants retain the original path.

On an untouched genus-8, `q = 7` held-out cell, this reduced median total solve
time by 10.4% over 15 seeded streams, with identical relation yield and no
censored runs. The full 45-stream curve-level cohort reduced median
decomposition time by 30.2%, while the very short `q = 3` walks did not
establish a reliable total wall-time gain.

[Algorithm, proof, literature boundary, negative results, and raw evidence](results/smoothness-optimization.md)

## Genus-four q-linear control family

For the four-parameter extra-involution family

```text
H: y^2=P(x^2),
C_+: v^2=P(u),
C_-: w^2=uP(u),
```

the two degree-two quotient maps give a degree-16 isogeny
`J(H) -> J(C_+) x J(C_-)` with 2-primary kernel.  Every supplied
odd-prime-order DLP therefore survives in a genus-two factor, where Pollard
rho costs randomized expected `soft-O(q)` time and constant group-element
storage on `Theta(q^4)` source classes.  Relative to the conventional
heuristic generic genus-four hyperelliptic index-calculus comparison this is
`3/2` versus `1`.  It is not a further speedup over direct source Pollard rho:
the same decomposition already proves that every relevant subgroup has order
at most `q^(2+o(1))`.

The Rust command verifies the quotient equations, differential split,
push--pull identity, degree, subgroup coverage, and exact exponent ledger.  It
also executes an independently specified order-five DLP on
`Y^2=t^10+1` over `F_11`: both quotient maps are evaluated, Mumford
arithmetic and Pollard rho recover scalar `2`, and `2S-U=div(t)` checks the
answer on the source.

```sh
target/release/hyperelliptic genus4-qlinear-control \
  results/genus4-qlinear-control.json
(cd results && sha256sum -c genus4-qlinear-control.json.sha256)
```

The committed report SHA-256 is
`94416466185c9d55e750d6a1c9c078eb73ed7d2fe8570942545123e92470b94d`.
The result is rigorous but classical: the family has density
`Theta(q^-3)`, its Jacobians are non-simple, and this is not a new
index-calculus exponent on simple genus-four Jacobians.  Generic arbitrary
source-divisor transport and varying-field runtime measurements are not
implemented.  The accompanying proof also shows that the current
plane/canonical/trigonal/tetragonal bounded-linear-series routes cannot lower
the simple Frey--Kani target below `soft-O(q^(4/3))`.

[Proof, executable-witness boundary, and simple-target barrier](results/genus4-qlinear-family-and-barrier.md)

### Cyclic-triple Prym candidate

A stronger, potentially exponent-moving route is now isolated but not closed.
For

```text
H: y^2=f(x^3) -> E: y^2=f(u),
```

the complementary threefold has polarization type `(1,1,3)`.  A rational
order-three line principalizes it, and the restricted Prym map has full rank
onto a two-dimensional Picard modular surface.  If the principal quotient,
its genus-three nonhyperelliptic Jacobian, and an evaluable correspondence are
supplied, the transport kernel is 3-primary and the resulting witnessed DLP
transfer has expected `soft-O(q)` target cost under the stated Diem--Thome
large-prime-graph and proper-subgroup heuristics.  Unlike the classical
`J_2 x J_2` control, the
three-dimensional factor can contain subgroups of size `q^(3+o(1))`.

The Rust seed command audits a concrete `F_7` lead.  It recomputes six
extension-field point-count triples, proves `L_H=L_E L_C`, certifies the
rational order-three Prym class and an absolutely simple Picard isogeny
class, and writes its own SHA-256 sidecar.

```sh
target/release/hyperelliptic genus4-triple-prym-seed \
  results/genus4-triple-prym-seed.json
(cd results && sha256sum -c genus4-triple-prym-seed.json.sha256)
```

The report digest is
`c05212e158b788bb028e6c2138a4f00c2847ee7e0cf33570f053e88ca341b2a4`.
Equal Weil polynomials prove only isogeny: the ppav identification, Serre
descent sign, explicit correspondence, generic construction, end-to-end
solver, novelty, and external review all remain `false` in the report.

[Witnessed theorem, candidate synthesis, and exact construction blockers](results/genus4-triple-prym-qlinear-candidate.md)

## Higher-genus asymptotic probe

The `split-primes` command reconstructs each seeded genus-three Weil polynomial
from point counts and the fixture's Jacobian order, then finds the least usable
odd prime where Frobenius has six distinct eigenvalues. It verifies their three
reciprocal pairs, counts the eight rational Lagrangian kernel candidates, and
reports the torsion splitting-field degree. It also factors the branch
polynomial, records the Frobenius cycle type on all eight Weierstrass points,
and counts Smith-tractable stable perfect matchings.

The `lagrangian-coverage` command independently enumerates all 1120
Lagrangians in `F_3^6` and all 1,254,400 ordered pairs. Its four intersection
strata, combined with the symplectic orbit theorem, give the first two
fixed-point moments used by the sharpened coverage theorem: a fixed odd level
covers at least `1/8 + o(1)` of source curves after the arithmetic Jacobian
obstruction, rather than the earlier worst-case fiber bound `1/2240`. The
corresponding Smith-separated guarantee improves from `1/15680` to `1/56`. A
fixed finite reservoir of odd levels can raise the two guarantees arbitrarily
close to `1/2` and `1/14`, respectively.

```sh
target/release/hyperelliptic split-primes results/grid-fixtures.json \
  results/genus3-split-primes.json --prime-limit 100000
target/release/hyperelliptic descent-probe \
  results/genus3-quadratic-descent.json --field 31 --seed 20261126
target/release/hyperelliptic tian-verify \
  results/tian-f257-fibers.json results/tian-f257-report.json
target/release/hyperelliptic lagrangian-coverage \
  results/genus3-lagrangian-coverage.json --field 3
target/release/hyperelliptic genus4-hecke-seed \
  results/genus4-hecke-seed.json --field 11
target/release/hyperelliptic genus4-hecke-e2e \
  results/genus4-hecke-e2e.json --field 11
target/release/hyperelliptic genus4-frey-kani-certificate \
  results/genus4-frey-kani-certificate.json --field 23
target/release/hyperelliptic genus4-target-normalization \
  results/genus4-target-normalization.json --field 23
target/release/hyperelliptic genus4-target-dlp \
  results/genus4-frey-kani-target-km-oracle.json \
  results/genus4-frey-kani-target-dlp.json
target/release/hyperelliptic genus4-target-relations \
  results/genus4-frey-kani-target-km-oracle.json \
  results/genus4-frey-kani-target-factor-base-oracle.json \
  results/genus4-frey-kani-target-relations.json
```

The associated theorem proves a positive-density genus-three family with good
odd-level quotients, explicitly outside Smith's tractable `2`-kernel class. A
derived pointwise Frobenius criterion shows that, once one odd-order image is
lifted, the quotient identification's Serre sign can be determined without
coefficient-level descent of Tian's whole Kummer map. Published algebraic
theta-isogeny and plane-quartic reconstruction theorems remove the earlier
positive-characteristic algebraization condition. A faithful level-four
marking, random input translation, and a local-Laurent fallback totalize
source theta evaluation across the eta evaluator's exceptional divisors.
Combined with the note's global bounded-degree graph construction, this gives
an unconditional derived soft-`O(q)` transfer on the stated positive-density
open. Diem's target
algorithm needs the class-group order, which fixed-genus point counting
supplies. The full pipeline is not implemented or externally reviewed. The
note proves the required restriction rank is 112 and repairs
Tian's tensor basis in characteristic three. The quadratic probe
round-trips the projective cocycle, matrix Hilbert 90, and quartic coordinate
descent when the Frobenius isomorphism is supplied; it does not yet discover
that isomorphism or implement Tian's point evaluation and certified graph lift.
The `tian-verify` command covers a narrower real-data milestone: it embeds all
six rational functions and their common denominator from Tian's `F_257`
example, evaluates them at both printed source points, and proves that they
produce the two oriented image divisors. It also verifies their
rational-univariate representations against the target quartic and printed
coordinate cubics, geometric smoothness of the target by exact
derivative-ideal computation, their `1+2` and `1+1+1` Frobenius orbit types,
noncollinearity, the source relation `[86241]P1=P2`, and `[6]Pi != 0`.
The arXiv TeX prints the start of the `C1` coefficient of `y` as
`103x+207x`; the minimal correction `103+207x` is supported by both examples.
It gives coordinate vectors `(18,77,167,156,61,125)` and
`(167,59,150,198,231,65)`, exactly the signed coefficients of the printed
cubics, whereas the literal duplicated-`x` reading gives wrong first
coordinates `14` and `146`. Because the effective divisors and the base point
in the published class `Ei-3O` are Frobenius-fixed, both printed associations
have `Plus` action. This label is explicitly relative to Tian's assertion that
the displayed rational functions give the isogeny: the report certifies only
these two published fibers and leaves the global source-map identity
uncertified. It also does not certify Tian's general projective graph: the
paper does not publish the eight graph
sections, their 120-basis coefficients, or the Kummer change-of-basis matrix
needed for that check.

The note records this boundary, the novelty audit, and negative results for
genera two and four.

The genus-four command certifies a separate exponent-moving lead. It checks an
`F_11` point on the Igusa quartic, the forward and reverse Bruin--Kulkarni
polars that distinguish hyperelliptic and non-hyperelliptic genus-four
quotients, all ten elliptic-locus exclusions, and a nonzero `3 x 3` tangent
minor. It also verifies the reconstructed genus-two point counts over `F_11`
and `F_121`, its Weil polynomial, and the Frobenius-root-ratio certificate
showing that the surface has no elliptic factor. Finally, it enumerates the
genus-two two-torsion model, proves the two gluing graphs intersect trivially,
and derives the noncentral geometric kernel type `(Z/4Z)^4`, conditional on
Bruin--Kulkarni's cited outer-`S_6` and gluing identifications. The smooth seed
lifts to
characteristic zero and anchors that degree-256 Hecke branch. Pulling the
genus-four Schottky divisor back to the seven-dimensional branch gives a
candidate six-dimensional family with a
`q^(3/2) -> q^(4/3)` transfer. The raw seed is deliberately not called a
breakthrough: it is already isogenous to a genus-two Jacobian square. The new
claim is the Hecke-deformed codimension-one family.

The `genus4-hecke-e2e` command now reconstructs the two explicit genus-four
seed curves, verifies both source quotient maps and their full-rank
differential, derives the non-hyperelliptic target through the exact `D4`
trace/norm identities, and executes a nontrivial order-five DLP consistency
check through both factors of the common genus-two square. The source target
is specified independently and the recovered scalar is verified by the
principal-divisor identity `2S-U=div(t)`. This is intentionally a
**split-seed audit**, not the requested exponent demonstration: the target
class is still an unevaluated push--pull recipe retaining its `J(C)^2`
preimage. The JSON therefore records `false` for arbitrary divisor transport,
target Jacobian arithmetic, target index calculus, and exponent movement. The
next genuine gate is prime-divisor push/pull through the degree-eight `D4`
common cover, followed by independent arithmetic on the target Jacobian.

The candidate constructive synthesis is a different Frey--Kani/Recillas
route. On
the good locus of the six-dimensional Hurwitz family `H_(4,5)`, a fixed
degree-16 correspondence sends a hyperelliptic genus-four Jacobian to the
Jacobian of a primitive tetragonal genus-four curve. Such a target cannot be
hyperelliptic by Castelnuovo--Severi. In characteristic greater than five,
Diem's 2012 reflexive plane-quintic theorem supplies a rigorous randomized
expected `q^(4/3+o(1))` target bound once the integral birational model and
normalization are certified; the direct `q^(3/2+o(1))` hyperelliptic bound is
heuristic. The uniform higher-genus extension still depends on the unaudited
hypotheses, proof status, and epsilon quantifier of Oyono--Theriault's full
non-planar theorem.
More generally, for each fixed `g>=4` the same construction
gives the conditioned-family reduction

```text
q^(2-2/g+o(1)) -> q^(2-2/(g-1)+epsilon).
```

The `F_23` Rust certificate verifies the paired cubic fibres, genuine `S_3`
branch data, rank-nine differential (rank six in source moduli), rational
twist, the Smith and resolvent coefficient presentations, symbolic
common-cover factorization,
extension-field point counts, and an order-307 source DLP with scalar `42`.
The target-normalization certificate constructs the retained square-root
model, enumerates its 20 rational points, separates the three
primitive-coordinate collisions, and transports the two fixture classes to
explicit normalized target places. A clean-room Rust Khuri--Makdisi engine
then checks the oracle-exported target function-field multiplication tensor,
performs target Jacobian arithmetic, and recovers the scalar `42` without a
source divisor or answer scalar in its runtime input. A second run verifies a
finite factor-base relation/elimination pipeline, but it uses complete
307-entry subgroup and target-coset tables and therefore does **not** implement
index calculus.

The new plane-quintic verifier closes a different set of gates without loading
those KM or subgroup tables. Rust checks the exact birational map and inverse,
proves geometric integrality from the complete singular scheme, factors all
553 rational line sections, and finds the unique line meeting the normalization
in five distinct rational points. That line certifies the split-line hypothesis
of Diem's rigorous randomized expected `soft-O(q^(4/3))` theorem for the fixed
degree-five model. Reproduce the report with:

```sh
cargo run --release --locked -- genus4-plane-quintic \
  results/genus4-plane-quintic-hint.json \
  results/genus4-plane-quintic-verification.json

cargo run --release --locked -- genus4-plane-bridge \
  results/genus4-plane-quintic-hint.json \
  results/genus4-plane-relation-certificate.json \
  results/genus4-plane-coordinate-bridge.json

cargo run --release --locked -- genus4-plane-bad-places \
  results/genus4-plane-place-witnesses.json \
  results/genus4-plane-bad-place-verification.json

cargo run --release --locked -- genus4-plane-index-calculus \
  results/genus4-plane-quintic-hint.json \
  results/genus4-plane-relation-certificate.json \
  results/genus4-plane-place-witnesses.json \
  results/genus4-plane-index-calculus-verification.json

cargo run --release --locked -- genus4-plane-full-collector-replay \
  results/genus4-plane-relation-collector-full.json \
  results/genus4-plane-full-collector-replay.json

cargo run --release --locked -- genus4-plane-full-regular-residues \
  results/genus4-plane-relation-collector-full.json \
  results/genus4-plane-place-witnesses.json \
  results/genus4-plane-full-regular-residues.json

cargo run --release --locked -- genus4-plane-full-exceptional-valuations \
  results/genus4-plane-relation-collector-full.json \
  results/genus4-plane-place-witnesses.json \
  results/genus4-plane-full-exceptional-valuations.json

cargo run --release --locked -- genus4-plane-full-divisor-audit \
  results/genus4-plane-quintic-hint.json \
  results/genus4-plane-relation-collector-full.json \
  results/genus4-plane-place-witnesses.json \
  results/genus4-plane-full-divisor-audit.json

cargo run --release --locked -- genus4-plane-rejection-witnesses \
  results/genus4-plane-relation-collector-full.json \
  results/genus4-plane-rejection-witnesses.json \
  results/genus4-plane-rejection-witness-verification.json

cargo run --release --locked -- genus4-plane-oracle-free-e2e \
  results/genus4-plane-quintic-hint.json \
  results/genus4-plane-relation-collector-full.json \
  results/genus4-plane-place-witnesses.json \
  results/genus4-plane-rejection-witnesses.json \
  results/genus4-plane-oracle-free-e2e.json

cargo run --release --locked -- genus4-plane-relation-replay \
  results/genus4-plane-relation-certificate.json \
  results/genus4-plane-relation-replay.json
```

Key Rust report SHA-256 values are
`ae1240da4658e64eca51c5eae43d711513473a1f0ac4c1ca198ecdaf81006c30`
(`plane quintic`),
`e94515594ac10ed6141627769e2171478af55616d61cedb2ebdcd0edf6fb9e1f`
(`coordinate bridge`),
`c04dc0f2a8372934d5da312ffcb3ce8c2cc7d9e385144a2390ca5ac98d099afa`
(`exceptional residue maps and local DVR proofs`),
`1ed4f4e0c8512606ab53e7096cda7b47a3e5fc787860a50a9ff8e6121eba87db`
(`selected principal divisors and transported certificate scalar`),
`98ba4db2a8d0709ccd5bbafe954751ad833a9bd472aac6c49dd9e8975a008c62`
(`answer-free full accepted-row matrix replay`),
`0fad2653d4a5106d7642e667595b14b48cb189cd5fe5a2bb301220953607b2a3`
(`full regular-place residue and order-two audit`),
`ca70a671e3d5ef50042e3545f35972a1877da0e32dd5c0bd1cf6389fde593056`
(`exact full p21/p22 valuation audit`),
`f4e69845e5a126b5b7bc07b3659d2a480d009c0d42e7392aeb8281f4f4588a1a`
(`full pole-support and residual-valuation saturation audit`),
`161a5addeb3e77275f16bda1e95d49800ecc00f1583879ec6894b0b9896b3577`
(`complete 3,955-row, 21,959-term divisor audit`),
`2af89fd6d86f69a78afb3528037c4a55bdbc462eddc8fa877bb8744d8beb2e15`
(`complete 11,001-rejection witness transcript`),
`0f6e831f4922986bc854cd259dbb497b9cb2a78ec38b4d8620e2110896f660e2`
(`native Rust rejection replay`),
`1996c098966a445c4ccb39af739bcd082e720db3b11e2153055b43afc3fefff9`
(`composed oracle-free fixed-target DLP certificate`), and
`21eac3a57fd5d1a86f0c7314572181dedf10bdea392be0295979c6e5520086b6`
(`relation replay and norm pushforwards`).
The bridge proves in the target function field that the relation coordinates
are the fixed-plane coordinates under an invertible matrix of determinant
`10`, and maps the collector reference line `[1,0,10]` to `[8,5,3]`.
Rust derives truncated local expansions at every rational normalization place,
including both branches of both plane nodes, and checks all `86*20=1,720`
rational valuations. Seven non-normal places have a compact maximal-order
residue-witness artifact (SHA-256
`b6e8553afb12cb721dc17b76133a756f119b1b7d896da9cfab47b1da8bbb4832`);
Rust recomputes its ten structure products, trace discriminant, and residue
maps, rejects all `5*12,720=63,600` possible index-one overorders, and proves
that all seven localizations are DVRs with the supplied parameters of
valuation one and ramification index two. It then checks the regular simple
residues, the unique order-two `p63` zero, the exceptional `p20` zero, all pole
fibres, and the unique degree-four infinity place.

For each of the 86 selected functions, Rust also recomputes the exact `4 x 4`
multiplication determinant in `F_23(t)`. The local bounds and the norm formula

```text
v_q(N(f)) = sum(P | q) [k(P):k(q)] v_P(f)
```

have no ramification-index factor. They therefore saturate fibre by fibre:
330 positive terms are checked directly, the final `p81` term is forced by
the complete mixed `t` fibre, and all 201 negative terms come from exact
rational series. This proves all 532 terms in all 86 selected principal
divisors. The transport bridge identifies `ZP,ZQ1,ZQ2,ZO` with
`p87,p70,p71,p20`, including the exceptional `p20` residue branch. An
answer-independent source check proves both transported classes have exact
order 307, and the selected matrix recovers `42` with no generator, coset, or
subgroup table.

The compact certificate remains a useful small regression fixture, but it
contains its claimed scalar and its 86 rows were selected after solving. The
fixed-target conclusion instead uses the separate answer-free full artifact
(SHA-256
`ba223da1c42d85a6959d27cc99425497ab09027dcda6138a133aa88b02c88b9a`)
now commits all 3,955 accepted rows and 3,154 columns. Rust reconstructs all
287 line, 869 conic, and 2,799 `L(7P0)` functions, recomputes ranks 2,589 and
2,590, and again recovers `42` without a claimed scalar or subgroup tables.
The full divisor audit composes 79,100 exact rational valuations, 9,322
regular simple zeros, 17 regular order-two zeros, 320 exact exceptional
occurrences, and 34 residual pole-fibre values. Rowwise degree-zero
saturation then proves all 21,959 serialized terms in all 3,955 rows, with no
hidden zero or pole. The standalone strengthened pole report has SHA-256
`f4e69845e5a126b5b7bc07b3659d2a480d009c0d42e7392aeb8281f4f4588a1a`;
the composed divisor report SHA-256 is
`161a5addeb3e77275f16bda1e95d49800ecc00f1583879ec6894b0b9896b3577`.

A separate rejection transcript covers the complete 14,956-candidate
universe: 3,955 accepted and 11,001 rejected. Native Rust reconstructs every
candidate and verifies a degree-greater-than-three positive normalization
valuation for every rejection. The edge cases include six inert quartic
fibres, whose residue moduli are derived from the target equation, and the
unique degree-four infinity witness. The transcript SHA-256 is
`2af89fd6d86f69a78afb3528037c4a55bdbc462eddc8fa877bb8744d8beb2e15`.
The native replay report SHA-256 is
`0f6e831f4922986bc854cd259dbb497b9cb2a78ec38b4d8620e2110896f660e2`.
Combining those rejections with the exact accepted divisors proves
answer-independent selection for the fixed
collector. The rejection proof needs only a positive lower bound; it does not
claim to recompute each rejected place's exact multiplicity or the exporter's
choice of the first available witness.

The transport theorem is also native for this fixture. Exact local
push--pull calculations, including the refined `t=9` branch, prove that the
displayed rational maximal-isotropic subgroup `K` lies in the kernel. The
generic common-cover correspondence has tetrahedral edge--vertex incidence
matrix `B` with `B B^T = I + J - O`; on `Pic^0`, `J=0` and `O=[-1]`, so its
Rosati composition is `[2]`. Therefore the correspondence has degree 16,
kernel exactly `K`, and induces the principally polarized isomorphism
`J(H)/K ~= J(D)`. Fresh source point counts give
`#J(F_23)=235776=307*768`; the target has the same order, and the transported
order-307 subgroup intersects `[307]J(D)` trivially. Thus the matrix
congruence lifts uniquely and the composed fixed-target report sets
`fixed_target_index_calculus=true` and `target_scalar_recovered=true` without a
claimed scalar or subgroup enumeration.

The composed report SHA-256 is
`1996c098966a445c4ccb39af739bcd082e720db3b11e2153055b43afc3fefff9`.

This is a fixed `F_23` end-to-end certificate, not an implementation of the
asymptotic algorithm. Generic target-Jacobian arithmetic, a scalable Diem
large-prime collector, and the executable `exponent_move_demonstrated` gate
remain false. The precision-12 local-expansion artifact (SHA-256
`a538118d1c89b6a62efb200249b51c0333d12f38161f6735b936521b3182e8cf`)
is offline corroboration only and is not consumed by the Rust verifier.

The theorem-level result is now separate and stronger than a scaling claim
about that fixture. For all sufficiently large `m`, on the good witnessed
`H_(4,5)` family over `F_(23^m)`, universal degree-16 transport reaches a
non-hyperelliptic genus-four curve; `|K-P|` gives a reflexive plane quintic,
and Diem's rigorous algorithm gives randomized expected `soft-O(q^(4/3))`
time. This lowers the standard rigorous genus-four upper-bound exponent from
`3/2` to `4/3` on
`Theta(q^6)` source isomorphism classes. The family is codimension one with
density scale `Theta(1/q)`, not generic or positive-density, and novelty
remains pending external review.

The fail-closed Rust ledger pins the three fixed evidence reports, recomputes
the universal tetrahedral incidence and exact exponent identities, and keeps
the unimplemented solver gates false:

```sh
cargo run --release --locked -- genus4-asymptotic-theorem \
  results/genus4-frey-kani-certificate.json \
  results/genus4-plane-quintic-verification.json \
  results/genus4-plane-oracle-free-e2e.json \
  results/genus4-asymptotic-theorem.json
```

Committed theorem-ledger SHA-256:
`10d8fc98120a4e6033f9ac0670c61b0d179a99160d6dbd43217f1354f2f3d906`.

The separate significance command measures the exponent claim with exact
reduced rationals rather than wall-clock timing:

```sh
cargo run --release --locked -- frey-kani-significance \
  results/frey-kani-exponent-significance.json
```

Committed artifact SHA-256:
`670ba01a139e97683dabbe389b03bbed046275f4883db8555987161c131cd8ae`.

For genus four it computes the limiting gap `1/6` from two rigorous randomized
expected upper bounds under their respective group-structure and model
hypotheses, and uses fixed slack `1/12` in Diem's `o(1)` term to display the
strict published-upper-bound gap `1/12`. At a 256-bit base field these
correspond to `42.67` limiting and `21.33` conservative leading work-factor
bits. The higher-genus rows remain conditional on the unaudited target
theorem. The JSON labels every value as an asymptotic upper-bound projection:
it records `runtime_measured=false` and
`asymptotic_target_solver_implemented=false`, and excludes hidden constants
and lower-order terms.

[Coverage theorem, proof, limitations, and raw evidence](results/asymptotic-genus3.md)

[Second-moment improvement, finite-level amplification, and certificate](results/adaptive-lagrangian-coverage.md)

[Genus-four Hecke family, proof, effectivity boundary, and seed certificate](results/genus4-hecke-family.md)

[Frey--Kani fixed-genus exponent transfer and explicit witness](results/genus4-frey-kani-transfer.md)

[Restricted-family genus-four asymptotic exponent theorem](results/genus4-asymptotic-exponent-theorem.md)

[Fail-closed Rust asymptotic theorem ledger](results/genus4-asymptotic-theorem.json)

[Independent review of the theorem, with a dependency-free rank recomputation](results/genus4-asymptotic-theorem-independent-review.md)

[Leads chased after the review: higher-genus corollary, source-only recognition, family size](results/genus4-leads-20261130.md)

[Second round: family density at 23^m, the seed's second target, literature and knowledge-base search](results/genus4-leads-20261130b.md)

[Native Rust recogniser over F_(23^m), replayed against every recorded Python sample](results/genus4-recognizer-rust.md)

[Preregistered family density at q = 23^4: about 0.85/q per branch polynomial, all predictions pass](results/genus4-density-q279841.md)

[Normalized F23 target and exact fixture divisor transport](results/genus4-target-normalization.md)

[Oracle-certified Rust target-Jacobian arithmetic and scalar recovery](results/genus4-frey-kani-target-dlp.md)

[Finite target relation/elimination execution report](results/genus4-frey-kani-target-relations.md)

[Plane-quintic map, Diem hypothesis, and selected-divisor audit](results/genus4-plane-quintic-index-calculus.md)

[Rust plane-quintic verification report](results/genus4-plane-quintic-verification.json)

[Exact Rust coordinate bridge into the relation plane](results/genus4-plane-coordinate-bridge.json)

[Maximal-order witnesses for the seven non-normal selected places](results/genus4-plane-place-witnesses.json)

[Rust verification of maximality and the seven exceptional local DVRs](results/genus4-plane-bad-place-verification.json)

[Rust verification of all 86 selected principal divisors](results/genus4-plane-index-calculus-verification.json)

[Answer-free full accepted-row collector transcript](results/genus4-plane-relation-collector-full.json)

[Rust replay of the full accepted-row relation matrix](results/genus4-plane-full-collector-replay.json)

[Rust audit of all regular full-collector positive occurrences](results/genus4-plane-full-regular-residues.json)

[Exact Rust p21/p22 full-collector valuation audit](results/genus4-plane-full-exceptional-valuations.json)

[Offline exceptional-place expansion transcript](results/genus4-plane-local-expansions.json)

[Scalar-blind Rust replay of the selected geometric dependency](results/genus4-plane-relation-replay.json)

[Answer-independent full collector audit](results/genus4-plane-relation-collector-summary.json)

[Exact exponent-significance measurements](results/frey-kani-exponent-significance.json)

[Public-source audit of the non-planar target theorem](results/nonplanar-target-theorem-audit.md)

[Rust certificate specification and strict implementation gates](results/genus4-frey-kani-certificate-spec.md)

[Direct index-calculus exponent barrier and exact missing lemma](results/direct-index-calculus-barrier.md)

[Growing-level and horizontal-walk tradeoffs](results/growing-level-tradeoff.md)

## Solver methods

- Fixed-genus modes use degree-one prime divisors and cover full-smooth,
  one-large-prime, two-large-prime, and a two-phase variant. The two-phase
  variant grows an anchored graph and freezes it at a size target. The published
  complexity applies under the paper's cyclic-Jacobian and curve-model
  hypotheses. The experiments use walks in known subgroups. [Gaudry et al.](https://eprint.iacr.org/2004/153)
- Growing-genus modes admit primes up to degree `d`. The partial variant also
  accepts one residual prime of degree `d+1`. A Frobenius prefilter checks
  smooth support before complete factorization. [Enge](https://doi.org/10.1090/S0025-5718-01-01363-1)
- Elimination supports dense, sparse, and fill-reducing sparse pivots. The
  windowed sampler precomputes four-bit multiples for the walk table. It
  consumes the same random draws as the reference sampler.
- Each benchmark worker has its own wall and virtual-address-space cap. The
  default caps are 120 seconds and 2 GiB. Worker time includes factor-base
  setup. Fixture validation and worker startup occur before the solve timer.
  Peak RSS covers the whole worker process.
  Tuning uses a shorter budget and selects by completion count, then predicted
  cost from usable relations per second, setup, and elimination.

### Native F271 signed Prym replay

Run the public instance with

    cargo run --release --manifest-path crates/hyperelliptic/Cargo.toml -- prym-f271

The Rust path starts at three saved theta-transfer images for a generator,
target and sum. It recovers residual conics using the fixture's interpolated
linear forms, factors their intersections with
v³ = 6u⁴ + 165u² + 38u + 2, and checks each candidate against all 29
algebraic eta functions. The target has support at infinity and uses the
degree-four intersection and leading-coefficient formulas. The generator and
sum use degree-six intersections. Quotient-algebra norms and determinants
handle irreducible support directly.

Canonical plane-quartic arithmetic checks opposite lifts and resolves the
relative sign using the transported sum. BSGS recovers the log in the subgroup
of order 108631. The existing genus-four Mumford implementation checks
the scalar on the original source coordinates. The replay recovers 8191.
The public prym_f271::lift_coordinates API accepts the fixed curve's 30
projective eta coordinates and rejects inconsistent inputs or unsupported charts.

The fixture preserves the Sage 10.10 / ThetAV derivation from the research
session. ThetAV commit was 14f81f8d5e3664826c1ceb3a356da1d6ea0aa046.
The canonical quartic arithmetic is reused from isogeny-labs/crypto,
examples/maintained/smith_protocol_20261018/plane_quartic_pic.rs,
commit 1cca0250c4b5a9555b20c02cb47d12a3c02355e3, with its test-only study
module and unused instance generators omitted. The source coordinates, theta images, conic linear forms,
function bases and reference normalizations are in fixtures/prym-f271.json.

This execution boundary begins after theta transport. General construction,
proof of the interpolated conic identities, complete chart coverage, scaling,
novelty and external review remain pending. The target solver here uses BSGS.
Historical scratch Diem timings are outside this replay. The crate makes no
performance comparison from this example.
