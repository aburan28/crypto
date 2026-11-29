# APS single-relation baseline and extensions

**2026-10-26. Status: bounded native correctness implementation; performance validation open.**

The request is to track the partitioned summation-polynomial idea and further
extensions, implement them in Crypto, and test whether they work. This study
implements the paper's single-relation route and five extension mechanisms.
The correctness checks use public tiny fixtures. They do not reproduce the
paper's 11–22-bit benchmark ladder or establish a practical improvement.

| Requirement | Delivery | Remaining acceptance criterion |
| --- | --- | --- |
| Track ideas and related work | [TRACKER.md](TRACKER.md), [SOURCES.md](SOURCES.md) | Carry the results into the next sibling lead-atlas review |
| Native paper baseline | `aps_single_relation`, random labels, partitioned S3 and joined-S3 S4 | Reproduce larger parameter ladder with every phase charged |
| Implement extensions | Fixed coefficient labels, unordered divisor and two-pair encodings, automorphism orbits, covering partitions, expanded/split/hybrid solving | Optimize and compare under a frozen protocol |
| Validate actual relation solving | Exact solution-set comparisons against point addition; checked DLP recovery with no fallback | Independent transcript replay and broader curve coverage |
| Formal and algebraic checks | [Lean coefficient lemmas](lean/Coefficients.lean); native S3 identity certificate | Elliptic-curve bridge and implementation correspondence are not formalized |
| Performance and scaling assessment | [Panel design](PROTOCOL_PLAN.md) | Complete accounting, freeze protocol, S3 checkpoint, controlled execution and external solver comparison |

## What is implemented

The native module is [aps_single_relation.rs](../../src/cryptanalysis/aps_single_relation.rs).
It reuses [f4_fp](../../src/cryptanalysis/f4_fp.rs) and
[prime_fast](../../src/cryptanalysis/prime_fast.rs). The
[example](../../examples/aps_single_relation_check.rs) exposes the public
fixtures and writes retained attempts, labels, coordinates, algebra reports,
full curve identities, and verified answers as JSON.

The pipeline is:

1. Construct points `R = uG + vQ` with known labels, without giving the
   relation solver the planted scalar.
2. Require distinct abscissae and build the exact membership constraints.
3. Solve the requested algebraic system with native F4 and finite-field
   substitution. A degree bound or timeout is recorded; an unresolved
   search is never reported as complete.
4. Decode coordinates, try point signs, and check the zero sum by curve
   addition. Accumulate `AG + BQ = O`, reject `B = 0`, compute `d = -A/B`
   modulo the prime subgroup order, and verify `dG = Q`.

There is no log table, decomposition oracle, generic-DLP fallback, or
planted-scalar argument in that path. The exhaustive point oracle belongs
to the tests, outside the solver. It is independent of polynomial construction
and uses the same native curve arithmetic; it is not a separately implemented
elliptic-curve backend.

The field is explicitly bounded by `MAX_FIELD = 65521`. Sampling and DLP
attempts also have caps. The substitution backend can enumerate field values;
its success on these fixtures provides no evidence that enumeration disappears
at large sizes.

## The five extensions

**APS-E1 — choose informative coefficient labels.** For odd arity, points
sampled as `uG + Q` have an odd signed coefficient sum. With `n > m`, it
cannot vanish modulo `n`. For even arity, one point from each partition can
use weights `1,2,4,...`; require `n > sum(weights)`. Canonical sign changes
are applied to both labels. Regrouping an even-arity base into unordered
blocks, or expanding automorphism orbits, does not inherit this guarantee;
the recovery check remains mandatory. These choices change construction
and relation informativeness; no faster polynomial solving is inferred.

**APS-E2 — encode unordered selections.** For the squarefree polynomial
`f(T) = product(T-v)`, require a monic cubic
`H(T) = T^3-e1*T^2+e2*T-e3` to divide `f`. The three remainder coefficients
vanish exactly when `H` selects three distinct coordinates from the base.
The established symmetric S3 rewrite is
`(e2-a)^2 - 4*e1*(e3+b) = 0`. The decoder requires three distinct rational
base roots. A second encoding selects two unordered pairs from two disjoint
blocks and joins them through an auxiliary abscissa. This removes permutation
copies without imposing one particular three-way partition. The remainder
equations can be much harder to solve; degree reduction is not claimed.

**APS-E3 — use automorphism orbit bases.** On the public `j=0` fixture,
`phi(x,y)=(beta*x,y)` and the verified subgroup eigenvalue `lambda` propagate
known labels through whole orbits. An orbit's vanishing polynomial is sparse.
The intrinsic relation `R+phi(R)+phi^2(R)=O` has `A=B=0` and reveals nothing;
the tests explicitly reject it and recover the fixture answer from an
informative relation across orbit blocks. Related GLV work already exists
here; see the source map. Sparse equations alone do not imply cheaper F4.

**APS-E3a — labeled isogeny fibers, exact toy cost control (2026-11-28).**
This is an explicit intersection of APS labels with a decomposable coordinate
polynomial, not a prime-order speedup. On `E: y²=x³+x+2` over `F_101`, let
`G=(6,27)` have order 100, `K=25G` have order four, and choose four
`R_i=u_iG+v_iQ` with labels `(30,38), (13,92), (50,61), (19,11)`. The base
`{R_i+jK : 0≤j<4}` retains the known label `(u_i+25j,v_i)`. Its quotient
coordinate map is the composition
`h1(x)=(x²+x+4)/(x+1)`, `h2(z)=(z²−3z+8)/(z−3)`; with
`c_i=h2(h1(x(R_i)))`, the root polynomial is
`L(x)=∏_i(A(x)−c_i B(x))`, where `A/B=h2∘h1`. For the control target
`Q=17G`, `c_i=(100,73,0,7)`, and the 16 rational roots are exactly the
base coordinates. The native test checks both rational maps against Vélu
on every rational curve point and checks the root set on every accepted
target. The selected `Q=17G` fixture contains an informative relation;
it was chosen to demonstrate existence, not sampled to estimate yield.

The [coordinate-input control](../../examples/aps_pkm_labeled_tower_control.rs)
passes only `(E,G,Q)` coordinates into the relation attempt, then independently
generates all 99 nonzero control targets. It accepts 48/99 targets with four
distinct quotient images and finds an informative three-term relation on
30/99; every recovered log is checked against its coordinate target. A
separate deterministic rho walk recovers all 99. The [exhaustive per-target record](aps_pkm_control.csv)
separates factor-base setup, relation search, verification and same-target
rho. Its walk seeds are the fixed integers 0–199 in source; no random
draws or target scalars enter either solver. On the 30 solved targets, the
APS–PKM attempt uses 11,162 group
additions against rho's 905 in total; it wins on none (per-target ratio
3.67–45.28). The original `Q=17G` fixture uses 812 versus 30. Falling
back to rho on the 69 failed targets would use 35,488 group additions
across the panel, versus 3,229 for rho alone. Field multiplications,
inversions, coefficient checks and candidate counts are recorded separately.
These operation counts are deterministic diagnostics on this toy curve,
not timings or a leaderboard result.

The [hashed two-sum join record](aps_pkm_join_control.csv) uses the same
factor base, root audit, recovery check and matched rho targets. It hashes
the four quotient images, evaluates the tower on each signed pair sum,
then checks both possible signs and the kernel offset at a matching image.
The join and exhaustive searches agree on acceptance and on whether a log
is found for every one of the 99 targets. On the 30 solved targets, the
joined attempt uses 3,289 group additions versus rho's 905; it wins on
none (per-target ratio 1.80–9.39). For `Q=17G`, it uses 166 versus 30.
Falling back to rho on the 69 failed targets would take 11,791 additions
across the panel, versus 3,229 for rho alone. The join record separately
charges pair candidates, tower field work, kernel and coordinate checks,
logical hash operations, coefficient checks and verification field work.
On the 30 solved targets, its charged field vector is 13,161
multiplications and 4,288 inversions, versus rho's 3,153 and 901;
inversions are separate primitives rather than expanded into multiplications.
The hash columns count logical inserts and lookups, not runtime probe work;
that omitted overhead would increase the joined arm's cost.
It is still a toy
component diagnostic, not an optimized cryptographic-size attack.

Both records are **lower bounds** on full attack cost: the two rational maps
are fixed public coefficients, so their derivation is uncharged; correctness
audits are excluded, while the actual setup of `K`, four labeled points,
four tower evaluations, relation search and final verification are charged.
For a fresh curve and one target, the complete cost ledger is
`C_map(d) + C_kernel(d) + t(2 C_scalar + C_add + C_phi) + C_search(t,m)
+ C_kernel_log(d) + C_verify` for an informative trial. If new bases are
sampled until one is informative, the base construction and search terms
are paid on failed trials too; curve-level map setup can be amortized.
`C_map` constructs the
isogeny chain; `C_kernel_log` solves the final offset in its smooth kernel.
A three-term two-sum join uses `Θ(t²)` pair additions, `Θ(t²)` tower
evaluations and expected `Θ(t²)` hash lookups, with `Θ(t)` stored
quotient images; the kernel-membership and label checks must also be charged.
Materializing all labeled fiber points instead costs `td` translations and
labels. The CSV records expose the charged terms for the fixed public map, while
the uncharged map derivation can only increase the attack cost.
The original arm enumerates signed triples; the joined arm implements
the hashed pair search priced above. Neither measurement rules out a
different algebraic oracle. In the
independent random quotient-image model with `gcd(M,6)=1`, nondegenerate
three-term relations have expected count `O(t³/M)` for quotient order
`M=N/4`; constant yield needs `t=Ω(M^(1/3))`. The explicit two-sum
table then costs `Θ(t²)=Θ(M^(2/3))`, above generic square-root scaling
before setup. This prices that search, not every possible algebraic oracle. Also,
the terminal polynomial has degree `t`; a tower of uniformly bounded
stage degrees needs additional structure in the `c_i` when `t` grows.
The prior isogeny-fiber result in `RESEARCH_ISOGENY_FIBERS_ECDLP.md` and
the negative PKM closeout in
`research/notes/pkm-structured-factor-base-closeout-20261119.md` cover
the broader mechanism and measured prime-field controls. No novelty or
cryptographic-size claim is made here.
No Lean proof is claimed for this diagnostic; the curve and root identities
are checked exhaustively in native Rust, and the random-image estimate is
an explicitly scoped cost model.

**Prime-order labeled-tower construction gate (2026-11-29).** The
[standalone Rust reproducer](../../examples/aps_pkm_prime_order_gate.rs) uses
the cofactor-one toy curve `y²=x³+x+32` over `F_101`, with 101 points and
`G=(4,10)`. Each `Recipe` receives the target only as coordinates of `Q`,
and returns known `(u,v)` labels for `uG+vQ`, rational coordinate-map stages,
and a terminal polynomial. The gate independently reconstructs every label
and compares the polynomial's rational root set with the proposed base over
all 50 subgroup abscissae. A separate signed three-point search accepts only
an invertible target coefficient and checks the recovered `dG=Q`.

The [300-row record](aps_pkm_prime_order_gate.csv) exhausts nonzero targets
for three controls. `direct_two` has an exact degree-two polynomial but only
two base points, so it finds no three-point relation (98 no-relation, two
duplicate targets). `direct_three` has the exact degree-three polynomial
`(X-x(G))(X-x(2G))(X-x(Q))`; it recovers only `d=3,98` (94 no-relation, four
duplicates). `doubling_orbit` has eight explicitly labeled points and three
degree-four doubling stages with a degree-two terminal polynomial; 86 targets
fail exact root equality and 14 have duplicate coordinates. Multiplication
by eight permutes the prime-order subgroup, so its tower does not expand the
two terminal roots into the eight proposed roots. This is a direct negative
control for inferring tower structure from known point labels.

The per-target CSV charges label construction, polynomial and map
coefficient construction, signed-pair search, final verification and a
same-target deterministic constant-memory rho walk separately. Root-set auditing is recorded
separately because it is an exhaustive experimental check, not an operation
of the candidate attack. For `direct_three`, the two recovered targets cost 17
group additions together versus 124 for rho on those targets. Across **all**
100 targets, construction plus search plus verification costs 2,371
additions; using rho after every failed attempt raises that to 7,463,
versus 5,216 for rho alone. Thus making one informative relation possible
does not make it cheap to find over arbitrary targets. The vector also gives
field multiplication, inversion, modular-reduction, logical hash, tower
evaluation, and pair-candidate counts. Inversions remain separate field
primitives; memory allocation and hash-table probe work are unmeasured.
These are tiny-curve operation diagnostics, not timings or a scaling claim.

To evaluate a proposed construction, add a `Recipe` returning both labels
and rational stages plus a terminal polynomial, include it in the recipe
array, and rerun the whole target sweep. Each stage must have degree at most
four, the terminal polynomial degree at most three, and depth at most three
in this control. For a larger candidate, change and record those bounds,
then report all targets, including duplicate bases, tower mismatches and
no-relation trials. The charged attack cost per trial is
`C_labels + C_map_and_terminal + C_search + C_verify`; a fallback policy
also adds `C_rho` for every unsolved target. If a map needs nontrivial
derivation or a new algebraic relation oracle, its work must be added before
making any complete-cost comparison. This reproducer does not supply a
prime-order base with a growing, exact tower and useful relation yield.

**APS-E4 — cover the excluded triples.** A deterministic bit-based
three-color separating family covers every distinct triple without looking
at its relation status. For a base of size `s`, it uses at most
`2*ceil(log2(s))*(ceil(log2(s))-1)` colorings before deduplication. This is
an `O(log^2 s)` construction, not an optimal or balanced perfect-hash family.
`solve_cover` shares a deadline across all systems and deduplicates their
decoded coordinate sets. Coverage does not imply a lower total cost.

**APS-E5 — change the solver presentation.** Expanded S4, the paper's
joined-S3 representation, and first-coordinate hybrid guessing use the same
base and checked relation path. Hybrid branches share one deadline. The
joined-S3 presentation is already in APS §3.4; the work here is an explicit
native comparison interface and correctness checks, not a novelty claim.

## Evidence and limits

The final locked release checks pass 15 module and four fixture-runner tests.
The separate isolated review build also passes those tests. They cover
complete solution sets, informative and uninformative relations, every
encoding's DLP route, label integrity, malformed inputs, covering-family
coverage (sizes 3–32 and 64), and deadlines. Integration checks and the
example's tests are recorded in [validation/README.md](validation/README.md).
The full library suite remains pending on an unchanged isogeny-walk test;
seven pre-existing strict root lint failures are recorded there separately.

Fixtures are `y^2=x^3+59x+6` over F101 (`n=107`, `G=(78,4)`, public `d=37`),
`y^2=x^3+166x+158` over F211 (`n=227`, `G=(155,121)`, public `d=73`), and
`y^2=x^3+5` over F103 (`n=97`, `G=(2,42)`, public `d=17`). Point-order checks
use scalar multiplication that does not reduce by the declared order.
The runner records their canonical ICV1 identities.

The [core-only Lean proof](lean/Coefficients.lean) passes the repository
proof gate: 16 audited theorems including generated equation lemmas, zero
failing and zero trusted declarations. Its eight named lemmas prove parity,
bounds for signed ones, and modular nonvanishing under stated bounds. For
signed powers, the magnitude bound is a hypothesis; the elliptic-curve
bridge and Rust correspondence remain tested rather than formalized.

The native certificate [identity.json](identity.json),
`IDC1h32f0b3e300bbf951`, checks the established symmetric S3 identity over
the certificate format's field, including a second independent test seed.
It is not a formal proof in every characteristic. The certificate and receipts
are linked in the validation record.

F4's `solving_degree` is the existing backend's top-level productive degree,
not a maximum over the substitution tree or the final basis degree. Its
field-multiplication counter covers F4 work only and can interleave under
concurrent solves. Setup, expression construction, point arithmetic,
root decoding, duplicate handling and verification are not fully priced.
No counter here is reported as a complete attack cost.

There is no measured speedup, fitted exponent, leaderboard promotion, or
conclusion about cryptographic-size curves. The new toy rho comparison above
does not price the baseline APS solver or reproduce APS's `m=5` experiments.
Arbitrary multiplicative-coset, trace and rational-map bases remain follow-ups;
the isogeny-map arm above is an exact toy diagnostic, not a performance
validation of the APS solver.

## Reproduce correctness and proofs

For the new deterministic APS–PKM toy control, run:

```sh
rustc --edition=2021 --test examples/aps_pkm_labeled_tower_control.rs -o /tmp/aps-pkm-tests
/tmp/aps-pkm-tests
rustc --edition=2021 -O examples/aps_pkm_labeled_tower_control.rs -o /tmp/aps-pkm-control
/tmp/aps-pkm-control > /tmp/aps-pkm-control.csv
cmp /tmp/aps-pkm-control.csv research/aps_extensions_20261026/aps_pkm_control.csv
/tmp/aps-pkm-control --join > /tmp/aps-pkm-join-control.csv
cmp /tmp/aps-pkm-join-control.csv research/aps_extensions_20261026/aps_pkm_join_control.csv
rustc --edition=2021 -D warnings --test examples/aps_pkm_prime_order_gate.rs -o /tmp/aps-pkm-prime-tests
/tmp/aps-pkm-prime-tests
rustc --edition=2021 -D warnings examples/aps_pkm_prime_order_gate.rs -o /tmp/aps-pkm-prime-gate
/tmp/aps-pkm-prime-gate > /tmp/aps-pkm-prime-gate.csv
cmp /tmp/aps-pkm-prime-gate.csv research/aps_extensions_20261026/aps_pkm_prime_order_gate.csv
```

The tests check all rational curve points against Vélu, the labeled
`Q=17G` fixture, and equality of exhaustive and joined search success
on every toy target. The executable sweeps check every nonzero target,
every accepted root set, every recovered log and every matched rho answer.

```sh
cargo test --release --locked --lib aps_single_relation -- --test-threads=2
cargo test --release --locked --example aps_single_relation_check
tools/lean/proof-gate.sh research/aps_extensions_20261026/lean/Coefficients.lean
```

With the pinned Lean toolchain installed, the proof needs only `Std`.
To regenerate only the algebraic certificate (no experiment):

```sh
CHECKPOINT_SKIP='identity certificate generation only; no experiment' \
  cargo run --release --locked --example aps_single_relation_check -- \
  certificate --output research/aps_extensions_20261026/identity.json
```

The `solve` subcommand is a bounded diagnostic runner, not an ecbench export.
Before using it in an experiment, complete the frozen protocol and S3
checkpoint gates. Its built-in target scalar is used only to construct and
check a public fixture; the relation solver receives `(E,G,Q,n)`.

## Next work and workflow

[TRACKER.md](TRACKER.md) and the blocked
[backlog card](../../backlog/XP-20261026-aps-complete-cost-panel/README.md)
preserve the larger validation request and explicit
acceptance criteria. The next rung is complete accounting and transcript
replay, followed by the controlled panel in [PROTOCOL_PLAN.md](PROTOCOL_PLAN.md).
That document is a design, not a frozen protocol or an executed experiment.

Conductor was installed and a scoped task was claimed using the repository's
documented container-local setup ([docs/CONDUCTOR.md](../../docs/CONDUCTOR.md)).
It coordinates this checkout only. No shared endpoint was supplied. The S3
upload credential is absent, and no benchmark experiment was launched.
Ordinary builds, fixed correctness tests and proof checking continued.

Diagram and PDF: [pipeline.svg](pipeline.svg), [report.pdf](report.pdf),
editable sources [pipeline.dot](pipeline.dot) and [report.tex](report.tex).
Existing scoreboards, performance graphs and leaderboard rows are unchanged
because this study makes no performance result eligible for promotion.
