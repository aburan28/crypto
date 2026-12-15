# H120 holonomy-cocycle spectral-shift OOS protocol

Protocol ID: `H120-HOLONOMY-COCYCLE-SPECTRAL-SHIFT-OOS-001`

Status: frozen before the structural panel scan, H120 selector/candidate
implementation and any projected holonomy sequence or scalar-label outcome.
This is a bounded multi-target experiment on small prime-field curves.  It is
not an ECDLP algorithm or a complexity result. [pcc:unverified]

## Distinct question and conditional bridge

H119 recovered a complete index of relative Frobenius holonomy in a smooth
anti-fixed group, but two frozen pointwise bits were null and its exact affine
transfer recovered only 2/2,508 held-out scalars.  H120 does not fit another
pointwise character.  It asks whether a scalar-ordered **sequence** of small
prime projections of that holonomy has a short cyclic recurrence.

For a frozen curve, let `r=#E(F_p)` be prime, `G` the canonical base
generator, `m=p+1+trace(E)` the anti-fixed order and `q` a prime divisor of
`m`.  Let `V_q` be the lexicographically least anti-fixed point of exact order
`q`.  For the H117 selector `s(Q)` and holonomy `h(Q)=F(s(Q))-s(Q)`, define

```text
[(m/q)]h([d]G) = [z_q(d)]V_q,   0 <= z_q(d) < q,
z_q(0) = 0.
```

The evaluator can compute `z_q(d)` from point coordinates and the public
curve without the witness `d`.  Require `z_q(r-d)=-z_q(d) mod q`.

Put `e_q=ord_r(q)`.  A nonconstant `F_q` sequence of exact period `r` has
cyclic spectral factors of degree `e_q`; hence its cyclic linear complexity is
a positive multiple of `e_q`.  A globally valid recurrence of order `L`
turns the window

```text
(z_q(d), z_q(d+1), ..., z_q(d+L-1))
```

into a shifted recurrence state computable from
`Q,Q+G,...,Q+[L-1]G`.  For an active irreducible factor, a left eigenfunctional
over `F_(q^e_q)` maps that state to `c*zeta^d`, where `zeta` has order `r`.
Calibration at `d=0` removes `c`.

This bridge leaves an order-`r` finite-field DLP.  H120 will use exhaustive
toy recovery only as a correctness control and report it in a separate cost
bucket.  It will not call that recovery subexponential, non-generic or an
advantage.  A usable successor must supply both a succinct recurrence and a
non-index-calculus exponent extractor below the matched baseline.

## Literature and overlap boundary

The frozen boundary is recorded in
[`H120_HOLONOMY_COCYCLE_COMPLEXITY_LITERATURE_GATE.md`](H120_HOLONOMY_COCYCLE_COMPLEXITY_LITERATURE_GATE.md).
Mérai--Winterhof and Hess--Shparlinski study linear complexity of fixed
rational-function sequences `f(nG)`.  The H117 whole-fiber selector is not a
fixed rational function, so their lower bounds do not directly settle this
experiment; its exhaustive cost remains charged.  Berlekamp--Massey,
Pohlig--Hellman, cyclic Hankel rank and finite-field DLP are standard and are
not novelty claims.

The closest private-ledger overlap is the K-163 finite-difference telescoping
obstruction.  It is retained as a formal control.  No recorded repository or
private-ledger experiment applied the conditional spectral-shift bridge to a
projected quadratic trace-fiber holonomy index as of the literature gate.  A
bounded search is not an absence or priority proof. [pcc:unverified]

## Frozen structural selector

Scan this total order:

1. primes `449 <= p <= 997` with `p=3 mod 4`, ascending;
2. `A=1,...,8`, ascending; and
3. `B=1,...,p-1`, ascending.

Exclude primes used by H117--H119:

```text
211, 223, 241, 263, 347, 431, 443, 587, 599, 643, 683, 691.
```

For every nonsingular curve require:

- `r=#E(F_p)` is an odd prime and `trace(E)=p+1-r>0`;
- the explicitly enumerated anti-fixed group has `m=p+1+trace(E)` points;
- the lexicographically least nonzero base point has exact order `r`;
- every distinct prime divisor `q` of `m` has an explicitly checked canonical
  point `V_q` of exact order `q`; and
- its `j` invariant differs from every curve already selected in either arm.

For every `q|m`, compute `e_q=ord_r(q)` and
`B_r=floor(sqrt(r-1))`.  Call `q` **spectrally eligible** when

```text
e_q <= B_r  and  q^e_q <= r^4.
```

The power comparison uses checked integers and stops once it exceeds `r^4`.
It reads no selector, holonomy, recurrence or scalar-label outcome.

Select two disjoint arms during the same scan:

- **stress arm:** the first four eligible curves, one curve per prime; and
- **structural control arm:** the first four curves with no eligible factor,
  one curve per prime.

Within each curve the primary factor minimizes `(e_q,q)`; all other prime
factors are frozen secondary projections.  Stop only after both arms contain
four curves.  Run the selector twice and an independently structured direct
affine checker.  Append exact rows and a complete TSV SHA-256 to this protocol
in a pushed panel-lock commit before candidate implementation.

The pushed selector at commit `b4247412b1` emitted the following rows twice,
byte for byte:

```text
arm     slug                         p    A  B    r    trace  m    factors  j    nu  G         primary q/e
control h120-control-463-1-5        463  1  5    457  7      471  3*157    32   3   (2,101)   157/114
control h120-control-467-1-1        467  1  1    443  25     493  17*29    464  2   (0,1)     17/221
control h120-control-479-1-88       479  1  88   467  13     493  17*29    306  13  (0,137)   17/233
control h120-control-487-1-28       487  1  28   467  21     509  509      460  3   (1,70)    509/466
stress  h120-stress-491-2-217       491  2  217  449  43     535  5*107    459  2   (1,165)   5/14
stress  h120-stress-547-1-8         547  1  8    521  27     575  5^2*23   100  2   (1,253)   5/10
stress  h120-stress-571-1-43        571  1  43   547  25     597  3*199    320  2   (0,155)   3/14
stress  h120-stress-607-1-43        607  1  43   601  7      615  3*5*41   188  3   (0,154)   5/12
```

The exact machine TSV additionally records every factor exponent,
`ord_r(q)`, eligibility and canonical order-`q` anti-fixed point. Its SHA-256
is `ca71fe2ec0869d7f19ff5b9fb43b8415ee144acf691f9fb4058c7551a6692c95`.
The independently structured direct-affine checker
`h120_holonomy_cocycle_panel_verify.rs` re-enumerates both groups, verifies
all displayed invariants, factor powers, exact point orders, spectral
eligibility and canonical generators, then binds that digest. [pcc:unverified]

## Frozen recurrence candidate

For every curve/factor pair construct one complete cycle
`z_q(0),...,z_q(r-1)` in scalar order.  The producer knows the scalar order
only to construct the bounded ledger; the coordinate evaluator receives
points and does not receive `d`.

For a sequence with `B=B_r`:

1. Train Berlekamp--Massey only on the public setup prefix
   `z_q(0),...,z_q(2B-1)`.
2. Freeze the resulting monic recurrence and its order `L_pre<=B`.
3. Starting only from earlier predicted/observed recurrence state, predict
   every held-out position `2B,...,r-1`; count exact matches.
4. Independently compute complete cyclic linear complexity `L_cyc` by
   Berlekamp--Massey on two concatenated cycles and require an independent
   polynomial-gcd/circulant-rank implementation to agree.
5. Record `L_cyc/e_q`, divisibility by `e_q`, recurrence coefficients,
   prediction failures and the additive first-difference sequence
   `Delta z(d)=z(d+1)-z(d)` including the wrap.

The candidate is an **exact short recurrence** on a curve/factor only when

```text
0 < L_pre = L_cyc <= B
and every held-out prediction is correct.
```

For an exact short recurrence, run the conditional spectral bridge:

- factor the recurrence over `F_q`;
- choose the first active nonconstant irreducible factor in canonical
  coefficient order;
- construct the quotient field and left eigenfunctional independently;
- map calibration and query windows to `zeta^d` ratios;
- exhaustively recover every toy `d` and check `[d]G=Q`; and
- report exhaustive exponent search separately from setup, coordinate query
  and spectral projection.

Do not replace a failed recurrence, factor, eigenfunctional or query with a
fitted nonlinear predictor.

## Frozen primary statistic and null

The primary family contains exactly the four stress-arm primary factors.  Its
statistic is the sum of held-out prediction matches.  Report each curve's
count and the pooled sum.

For each of 4,096 replicates and each curve independently:

1. keep `z(0)=0`;
2. permute the unordered scalar pairs `{d,r-d}` by frozen Fisher--Yates;
3. independently flip the orientation of each pair; and
4. reconstruct the negative member so `z(r-d)=-z(d)`.

This preserves the exact negation law and complete value multiset.  Refit the
prefix recurrence inside each null and recompute held-out matches.  Use the
plus-one upper-tail p-value for the pooled statistic.  The structural control
arm is reported identically but is not a second primary test.  All secondary
factors are descriptive and cannot replace a primary factor.

The association gate is `p<=0.05`.  The algorithmic gate is stricter: every
stress primary must be an exact short recurrence and every conditional
spectral toy recovery must pass.  Neither gate alone establishes an efficient
ECDLP algorithm.

## Frozen controls and invalidation

1. **Negation:** every nonzero scalar pair must satisfy the projected point
   and index negation laws.
2. **Spectrum:** the complete selected-holonomy spectrum remains
   target-independent as in H117--H119.
3. **Rational/zero:** the rational section projects to the all-zero sequence,
   with complexity zero and exact constant prediction.
4. **Planted recurrence:** a frozen order-two Fibonacci-type sequence over
   each `F_q` must be recovered from the prefix and predict its noncyclic
   held-out fixture exactly.  It validates training code, not the spectral
   bridge.
5. **Cyclic rank:** independent gcd/circulant computation must equal
   `L_cyc` for candidate, zero and direct small fixtures.
6. **Basis covariance:** an alternate least quadratic nonresidue must
   reconstruct the same geometric projected point and index.
7. **Closed H119:** on shared self-test fixtures, the projection from the
   complete H119 index must agree with direct projected-point indexing.
8. **A/A:** two producer runs and materialized null streams must be byte
   identical.
9. **Mutations:** an independently structured verifier must reject changes to
   a selected tuple, projected index, canonical `V_q`, recurrence coefficient
   with retained match count, and seed-stream pair permutation.

Any panel, point, pair, spectrum, projection, cyclic-rank, planted, replay or
mutation failure invalidates the run.  Retain failures; do not repair a
scientific definition after reading outcomes.

## Seeds, costs and replay

Use
[`H120_HOLONOMY_COCYCLE_SPECTRAL_SHIFT_SEEDS.json`](H120_HOLONOMY_COCYCLE_SPECTRAL_SHIFT_SEEDS.json).
The panel scan and all algebraic construction are deterministic.  Materialize
every null child stream and retain its digest.

Record disjoint setup, input, coordinate-query, recurrence, spectral,
exponent-recovery, statistics and verifier buckets.  Include base/quadratic
and quotient-field operations, point additions/doublings, scalar bits,
enumerated points, selector comparisons, projection/index tables, polynomial
operations, rank/gcd work, pair swaps and seed derivations.  Report cold total,
per-target coordinate-query cost and amortized setup without omitting the
whole-fiber selector or toy exponent search.

The independently structured Rust verifier rebuilds curves in reverse order,
reconstructs targets by repeated addition, recomputes fibers/projections,
uses polynomial gcd rather than producer cyclic BM, regenerates nulls and
checks every cost-independent metric.  Two qualified verifier executions are
required.

## Formal obligations

Add an imported Lean module, without a standalone gate, that states explicit
hypotheses and establishes:

- on a finite cyclic domain, if the domain order acts injectively on the
  codomain, a constant forward difference must vanish (the exact terminal
  descent step needed by any separately justified finite-difference tower);
- if `omega` has exact order `r`, then `omega^d=omega^d'` implies equality of
  exponents modulo `r`; and
- a nonzero calibrated spectral value `c*omega^d` reduces recovery of `d` to
  the corresponding exponent problem, without claiming that problem is easy.

Concrete selector, projected-index, recurrence, factorization and cost
premises remain experimental validity conditions.  Use no `sorry`,
`native_decide` or new axiom and pass the exact auditor.

## Decision and claim boundary

- If the primary statistic is null, retain exact complexities and failures;
  do not fit another predictor to these sequences.
- If association passes but the exact gate fails, preregister any different
  recurrence family before testing it.
- If the exact gate passes, the next experiment must replace exhaustive
  selector/recurrence/exponent stages with specified algorithms and compare
  their complete cost to matched rho on a fresh growing-size panel.
- If the spectral bridge only relocates the order-`r` DLP, record that closure
  and pursue a distinct mechanism.

Nothing here establishes generic-prime applicability, subexponential runtime,
a speed improvement or a new `PCC-*` claim. [pcc:unverified]
