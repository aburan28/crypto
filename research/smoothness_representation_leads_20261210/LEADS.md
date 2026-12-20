# Thirteen leads that survive the no-go theorems

> **Revision 2 (2026-12-10).** Theorem 5 and Corollary 5.1 are withdrawn
> (`ERRATA.md`); the leads below are unaffected as *experiments*, but L1 and L7
> are re-pointed at the Macaulay-rank model of
> `RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md`, which is the correct cost model. L2
> and L4 carry low-power first readings, not closures. Revision 2.1 adds
> replication and a power analysis in `REPLICATION.md`.


Fourth batch in the lane opened by `research/prime_field_smoothness_leads_20261209/`
(PR #7585, 12 leads). The mechanisms below do not appear in that batch; where an
entry is adjacent to a third-batch lead, it says so and states what is
different.

Each lead states: what it asks, which atlas lead it advances (or that it is
new), the experiment (instances, tool, seeds), and the **close condition** —
the number that retires it. A lead stays open only while its experiment is
under the close threshold; the *advance condition* is the reading that keeps
it. Numbers in this file are `[pcc:unverified]` until reproduced.

Shared instance set, unless a lead says otherwise: prime-order
`E/F_p` at `p ∈ {100003, 131071, 199999}` for instrument work, and a `40-63`
bit subgroup for any cost claim. Seeds are `SHA256("<lead-id>/20261210/v1")`.
The common benchmark is `T_D <= N^((m-2)/(2m))/m!` from the note, section 1.3.

---

## L1. Decoder benchmark ladder

**Ask.** What is the cheapest *exact* decoder that exists, charged end to end,
at `m = 3, 4, 5`, and how far is it from the benchmark?
**Advances.** `LEAD-ICE-charged-toy-ic-exponent-vs-rho`,
`LEAD-ICE-decomposition-probability-audit`.
**Experiment.** For `m = 3` at `B = p^(1/3)` and `m = 4` at `B = p^(1/4)`,
run five decoders on the same targets: (a) enumerate `B^(m-1)`, (b) pair table
plus hash lookup (meet-in-the-middle), (c) Groebner/F4 on the Semaev system,
(d) CDCL+XOR, (e) the algebraic shortcut that could void Theorem 5 — FFT
convolution over `Z/N` and the known structured-3SUM algorithms (small
universe, few distinct differences). Charge every group addition and every
memory cell; two seeds per size. Record `T_D / T_benchmark` and the fitted
exponent per decoder.
**Close condition.** Every decoder is `>= 10x` the benchmark at every size, and
the charged per-attempt cost exponent `c` satisfies `c >= (m-1)/2` (the bar
from `RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md` section 5). Then no known decoder
reaches the target and the lead retires in favour of L7/L8. The MITM exponent
is the *generic-oracle* floor (`LEAD-ICE-generic-oracle-arity-cost-floor`),
already closed; it is not the object of this lead.
**Advance condition.** Some decoder has `c < (m-1)/2` at two sizes; that
decoder becomes the incumbent for all later leads.

## L2. Conditional information of a double exposure

**Ask.** Theorem 1 forbids a homomorphic label *alone*. Does a homomorphic
label add information *conditional* on a cheap non-homomorphic one?
**Advances.** `LEAD-EXO-augmented-oracle-ggm` (distinguish: that lead is about
generic-group simulability of solvers; this measures smoothness information).
**Experiment.** `I(1_{S_3} ; lambda_hom | lambda_nonhom)` for
`lambda_hom ∈ {k mod q, floor(k k/N)}` and `lambda_nonhom` from the section-6
battery, on all three instances; permutation null 120 shuffles, conditional
estimator with the same Miller-Madow correction.
**Close condition.** Conditional MI `<=` the null `p99` for every pair on every
instance.
**Advance condition.** Conditional MI `>= 0.01` bits on all three instances;
then design a joint decoder and price it.
**First reading (2026-12-10, `p = 100003`).** `1/20` pairs above the
stratum-preserving null `p99`, and that one pair is 11% above the band at 20
tests, i.e. the false-positive rate. Raw plug-in values up to `0.058` bits are
estimator bias (they scale with the hom label's alphabet, not with signal).
Negative, `[pcc:unverified]`; `screen/conditional_results.json`. Replicated at
three instances (`REPLICATION.md` section 2): 3 exceedances in 60 correlated
tests, one pair repeating on two instances with excess `<= 1e-4` bits. No signal
above each pair's resolution; the close condition is not formally met, and the
marginal pair needs a higher-permutation re-test.
**Re-test at 1000 permutations (revision 2.2).** `k mod 7` given the character
sum exceeds the null on 2 of 3 curves (`0.00135` vs `0.00134`; `0.00156` vs
`0.00154`), inside it on the third. So a small conditional dependence is
probably real — and negligible at `0.2%` of the ceiling (a decoder gain of about
`1.001`). Recorded as real-but-useless; no further permutations needed.

## L3. Measured compression budget

**Ask.** Corollary 1.2 says a sound label may compress by at most `m!`.
Is the true budget `m!`, smaller, or larger (because `S_m` has internal
symmetry)?
**Advances.** New (sharpens `LEAD-ICP-representation-subset-sum`, which is
closed in the subset-sum frame).
**Experiment.** For random hash labels `h : G -> [L]` with
`L ∈ {N/2, N/4, ..., N/256}`, measure the collision rate on `S_m` and on
`G \ S_m`; report the largest `L` at which `P(two distinct smooth points
collide) <= 1%`.
**Close condition.** The empirical budget is within `[1, m!]` of Corollary 1.2
at `m = 3, 4`. Then the budget is tight and the label route is quantitatively
dead, not just qualitatively.
**Advance condition.** The budget exceeds `m!` by `>= 2x`; a symmetry is
compressing `S_m` and should be named.

## L4. Doubling profile across factor-base families

**Ask.** Is the near-Sidon property of the x-interval base specific to it, or
universal?
**Advances.** `LEAD-ICP-algebraic-membership-factor-base`,
`LEAD-ICB-factor-base-subspace-choice`.
**Experiment.** Compute `kappa(V) = |V+V| / C(B+1,2)` for: x-interval,
x-coset `x ≡ a mod q`, Dickson-image base, multiplicative-subgroup base
(`x in mu_d`), subgroup base, and a hashed base, at `B = p^(1/3)` and
`B = p^(1/4)`, three curves each.
**Close condition.** `kappa >= 1 - 1/B` for every family at both arities.
Then no factor base in the catalogue has Freiman structure and Theorem 2
applies universally.
**Advance condition.** Some family has `kappa <= 0.5`; that family gets the
full lattice treatment of `LEAD-ICP-coppersmith-smallroot-semaev`.
**First reading (2026-12-10, `p = 100003`, `B = 46`; low power, one
instance).** `x_interval` 0.970,
`x_ap` 0.970, `x_mu` 0.966, `x_dickson` 0.975, `x_random` 0.970; the
exponent-defined control `{[i]G}` gives 0.084 with `|V+V| = 91 = 2B - 1`.
Every constructible family is Sidon-like; only the log-defined one is
structured. Negative for the constructible families, `[pcc:unverified]`;
`screen/doubling_results.json`. Replicated at seven configurations
(`REPLICATION.md` section 1): constructible families `kappa` in
`[0.943, 0.984]`, exponent control `kappa` in `[0.067, 0.205]` with
`|V+V| = 2|V|-1` exact every time. Not a hardness statement (ERRATA E1, E2).
**Instrument test (revision 2.2).** Over `F_{2^12}`, a *subspace* factor base —
the one Gaudry–Diem uses — has `kappa = 0.867/0.948/0.878` against random
`0.936/0.957/0.945`. So `kappa` does not detect the structure that makes the
descended system solvable, and this statistic must not be used as a diagnostic
for index-calculus applicability. See `REPLICATION.md` section 6.

## L5. Box transport by translation

**Ask.** The factor base is "small x" — a box. Is there a `S` such that
`x(V + S)` is again interval-like, which would let the box ride the group law?
**Advances.** New (closest: `LEAD-EXO-curve-model-representation`).
**Experiment.** For 200 random `S` per instance, compute the minimum number of
`F_p`-intervals covering `x(V + S)` (greedy plus exact on the small sets), and
the normalized statistic `c(S) = cover(V+S) / B`.
**Close condition.** `min_S c(S) >= 1/2` on all instances. Then translation
does not preserve the box (as Theorem 2 predicts) and the linearization route
retires.
**Advance condition.** `c(S) <= 1/10` for some `S`; iterate the transport and
price a `k`-step linearization.

## L6. Formal-group interval test

**Ask.** The formal group at `p` is the one place the group law is additive and
the logarithm is an isometry. Is the factor base an interval there?
**Advances.** `LEAD-TRF-padic-canonical-section`,
`LEAD-EXO-padic-jet-canonical-lift`.
**Experiment.** Lift each `P in V` by the canonical section to `E(Q_p)` at
precision `p^2`, compute the formal log, reduce to `p Z_p / p^2 Z_p`, and test
the collection against uniform by a Kolmogorov-Smirnov statistic on the low
`p`-adic digit.
**Close condition.** `KS < 2 / sqrt(#V)` at every instance (uniform at the
sampling floor). Then the factor base is equidistributed in the formal group,
nothing is an interval, and the local-linearization family retires.
**Advance condition.** The digit distribution is concentrated on `<= p/10`
values; that concentration is a genuine local smoothness statistic and gets a
decoder.

## L7. Semaev solving degree at the operational arity

**Ask.** At `m = 3, 4` with the *distinctness and sign constraints* the
envelope protocol fixes, what is the measured degree of regularity, and does it
grow with `m`?
**Advances.** `LEAD-ICE-chained-semaev-dreg-vs-semiregular`,
`LEAD-ICE-descent-closure-degree-at-scale`. Adjacent to
`LEAD-SMOOTH-groebner-walk` (third batch): that lead engineers a fan
conversion, this one measures whether the degree can be small enough for any
conversion to matter.
**Experiment.** `m = 3, 4, 5` at `p ∈ {10^5, 10^6}`, one system per target,
`d_reg` from the F4 degree sequence, plus the first-fall degree. Two seeds.
**Close condition.** `d_reg` is non-decreasing in `m` and the charged solve is
`>= 10x` L1's enumerate decoder at `m = 4`. Then the algebraic decoder cannot
reach the benchmark at any arity in range. This is the direct measurement of
the slope in the Macaulay-rank model, and it is the lead that decides the real
open question.
**Advance condition.** `d_reg` is bounded (e.g. `<= 4`) at `m = 4`; that is a
genuine algebraic decoder and jumps the queue.
**Instrument check (2026-12-10).** `screen/probe_semaev.sage` recovers planted
decompositions and refutes random targets at `p <= 10007`, `m = 2, 3`, max GB
degree `<= 3`; the direct presentation is already slower than enumeration there.
Explicitly *not* a slope measurement (`REPLICATION.md` section 3).

## L8. Repetition-free smooth set

**Ask.** Does dropping the `P_i` distinct constraint change `delta_m`, and does
it change `T_D`?
**Advances.** New (the envelope protocol treats distinctness explicitly; this
prices it).
**Experiment.** Compare `S_m` and `S_m^rep` (repetitions allowed) at
`m = 3, 4`: density ratio, doubling quotient, and the cost of the cheapest
decoder on each.
**Close condition.** Density ratio in `[0.99, 1.01]` and decoder-cost ratio in
`[0.9, 1.1]` at both arities. Then the constraint is free and the two
formulations are interchangeable.
**Advance condition.** Repetition-free is `>= 2x` cheaper to decode; the
constraint is doing work and should be studied as a representation.

## L9. Large-prime residual as a representation

**Ask.** A failed test leaves a residual `Q - P_1 - ... - P_{m-1}`. Treating
that residual as one large prime converts a refusal into a partial relation.
Does the residual structure give a cheap *test*?
**Advances.** `LEAD-ICP-residual-partial-relations`,
`LEAD-ICB-large-prime-variants`. Adjacent to
`LEAD-SMOOTH-maxsat-partial-relations` (third batch): that lead repairs a
residual into an exact relation, this one prices the residual *graph* yield
without repair.
**Experiment.** At `m = 3, B = p^(1/3)`, collect `10^4` targets; measure the
single- and double-large-prime yield against the matched full-relation yield,
charging the cycle-finding graph.
**Close condition.** Total relation yield per charged unit is `< 1.2x` the
full-relation baseline at both large-prime counts.
**Advance condition.** `>= 1.5x`; the residual is a real representation and
gets a full pipeline price.

## L10. Model and isogeny transport of the decoder

**Ask.** If a decoder exists on one model or one curve, does it transport
across the isogeny class or across Edwards/Montgomery/Hessian models at fixed
factor-base image?
**Advances.** `LEAD-ICE-curve-presentation-invariance`,
`LEAD-EXO-curve-model-representation`, `LEAD-STR-class-representative-ic-selection`.
**Experiment.** Fix `S_m` as a set of points; implement the L1 incumbent in
short Weierstrass, Edwards, and Montgomery coordinates, and on three curves in
one isogeny class; measure charged `T_D` ratios.
**Close condition.** Every ratio in `[0.9, 1.1]`. Then presentation is
irrelevant and the transport route retires.
**Advance condition.** Some model is `>= 2x` cheaper end to end; that model
becomes the default and the isogeny-class search is staffed.

## L11. Split-Jacobian pair representation

**Ask.** Represent the pair `(P, Q)` as a divisor on a genus-2 curve whose
Jacobian splits as `E x E`. Is decomposability of `P + Q` visible as an
`ell`-divisibility or a theta-null condition on the divisor?
**Advances.** `LEAD-EXO-split-jacobian-projection`,
`LEAD-TRF-same-field-genus-g-embedding`.
**Experiment.** Three genus-2 curves with `(2,2)`-split Jacobian at `p ≈ 10^5`;
compute `I(1_{S_3} ; theta-null pattern)` and `I(1_{S_3} ; ell-divisibility
vector)` with the section-6 estimator and null.
**Close condition.** Both conditional MIs `<=` null `p99`.
**Advance condition.** Either `>= 0.05` bits; then a divisor-level decoder is
worth building.

## L12. Level-structure congruence test

**Ask.** Does decomposability correlate with `(E, R)` lying in a congruence
class of `X_1(N)` (i.e. with the `N`-division polynomial pattern)?
**Advances.** `LEAD-STR-level-structure-torsor`.
**Experiment.** For `N_div ∈ {3, 5, 7}` dividing the group order structure of
the *lift* (not the prime subgroup), classify `R` by its mod-`N_div` torsion
pattern; chi-square test of independence from `1_{S_3}` with a Bonferroni
correction over classes.
**Close condition.** No class deviates at corrected `p < 0.01`.
**Advance condition.** A deviation survives replication on a second curve;
then the class is a feature for L2.

## L13. Powered ML null on curve coordinates

**Ask.** The ecdb baseline (PR #7608) found curve-level features were
indistinguishable from a median dummy. Retire the *point-level* ML route with a
powered null rather than an underpowered one.
**Advances.** `LEAD-EXO-ml-learned-models` (and closes the loop on the ecdb
panel work).
**Experiment.** On `>= 10^5` labelled points per curve (`1_{S_3}` from
enumeration), train a gradient-boosted classifier on coordinate features
(`x`, `y`, cells, residues, character samples) with a group split by isogeny
class, and a matched dummy. Report held-out AUC and log-loss with bootstrap
CIs.
**Close condition.** AUC `<= 0.52` with the 95% CI containing `0.5` on every
curve and every feature set.
**Advance condition.** AUC `>= 0.60` with a CI excluding `0.55`; then the
learned statistic becomes a candidate label for L2 and must clear F5.

---

## Order of work

| rank | lead | why first |
|--:|:--|:--|
| 1 | L1 | establishes the incumbent and the gap; every cost claim needs it |
| 2 | L3 | converts Corollary 1.2 from a bound into a measurement |
| 3 | L6 | cheapest route to a *positive* local statistic, or a clean kill |
| 4 | L2 | the only structural escape from Theorem 1 |
| 5 | L10 | cheap, and a model gain would be large |
| 6 | L7 | prices the algebraic decoder at the operational arity |
| 7 | L4 | makes Theorem 2 universal or finds the exception |
| 8 | L13 | retires the ML route with power |
| 9 | L5 | tests the box-transport idea behind most xedni variants |
| 10 | L8 | cheap, sharpens the envelope protocol |
| 11 | L9 | residual structure; yield question |
| 12 | L11 | speculative transport |
| 13 | L12 | speculative transport |

Leads 1-4 are instrument work and can run on one machine in a day. Leads 5-13
each need a decision from L1's incumbent before they are worth staffing.
