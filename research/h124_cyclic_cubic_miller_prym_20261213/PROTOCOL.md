# H124 cyclic cubic Miller-cover Prym protocol

Protocol ID: `H124-CYCLIC-CUBIC-MILLER-PRYM-001`

Status: preregistered before panel selection, scalar-labelled cover evaluation,
rule scoring or shuffle calibration. Every claim is `[pcc:unverified]`.

## Requested scope and evidence contract

| Requirement | Frozen evidence |
| --- | --- |
| New non-generic prime-field mechanism | target-tethered degree-three Kummer cover, not H116's quadratic Miller characters or double covers |
| Coordinate-only target path | evaluator accepts `(E,G,x(Q),y(Q),r)`; scalar labels are written to a separate scorer stream |
| Small-curve experiment | every nonidentity target on five structurally selected prime-order curves |
| Control | three cubic twists, coordinate isomorphisms, target negation, planted labels and within-curve shuffles |
| Exact arithmetic | native finite-field/group arithmetic and normalized local values at every cancellation point |
| Transfer audit | typed cover, pullback, norm, Prym and recovery obligations in `ASSESSMENT.json` |
| Formal layer | Lean proofs for trace-factor extraction, twist-symmetric invariance and recursive recovery arithmetic |
| Full accounting | setup, target construction, three point counts, scoring, recursion, verification, memory and failed attempts |
| Research record | source-linked SVG, PNG and PDF plus raw manifests after a qualified run |

The experiment may report association, exactness, calibration and costs only at
the frozen finite scope. It may not report a generic decoder, complexity
improvement or ECDLP solution without the generic identity and inversion gates
below.

## Literature and prior-result boundary

Repository prior work checked:

- `research/h116_truncated_fiber_traces_20261118/MILLER_KUMMER_PARITY_PROTOCOL.md`
  evaluates products of quadratic characters of *doubling* Miller functions.
- `research/h116_truncated_fiber_traces_20261118/CHIRAL_GENUS3_PRYM_DIGIT_PROTOCOL.md`
  removes the elliptic factor from ramified *double* covers.
- `research/h116_truncated_fiber_traces_20261118/DIVISION_TORSOR_FROBENIUS_PROTOCOL.md`
  selects geometric halves and an `E[2]` Frobenius cocycle.
- `research/h116_truncated_fiber_traces_20261118/CHIRAL_BRANCH_PAIR_TRACE_DIGIT_PROTOCOL.md`
  counts auxiliary genus-one quartics.

The shared KB MCP was not exposed in this runtime and
`scripts/research-kb --help` reported that no executable was installed. The
fallback exact-term search over H116--H123 found no cyclic cubic cover
`z^3=f_{3,Q}`. This is a bounded prior-art screen, not a publication-novelty or
absence proof.

Primary sources checked:

1. Victor Miller, *Short Programs for Functions on Curves* (1986), Algorithm
   1 and the genus-one line-function discussion:
   <https://crypto.stanford.edu/miller/miller.pdf>.
2. Ryunosuke Nakano, *Cyclic Triple Covers of Elliptic Curves and a Hermitian
   Modular Fourfold I: The Prym Map*, arXiv:2612.10122v2, Definitions 2.1--2.2
   and Lemma 2.3: <https://arxiv.org/abs/2612.10122>. It treats four-branched
   complex covers and supplies the adjacent normalization/norm/Prym framework,
   not this two-branch finite-field target family.
3. J. Pila, *Frobenius maps of abelian varieties and finding roots of unity in
   finite fields*, Math. Comp. 55 (1990), DOI
   <https://doi.org/10.1090/S0025-5718-1990-1035941-X>. The publisher metadata
   states the fixed-presentation polynomial-in-`log q` Frobenius boundary used
   only for the conditional scaling analysis.

## Algebraic object

Let

```text
E/F_p : y^2=x^3+A*x+B,
p>3, p=1 (mod 3),
#E(F_p)=r prime, r>7,
G in E(F_p) of order r,
Q=[k]G != O.
```

All selected curves have prime *ambient* order, so every affine point is in the
declared subgroup. Put `Q2=[2]Q` and `Q3=[3]Q`. For a variable point `R`, use
the fixed line conventions

```text
l_(U,V)(R)=y(R)-y(U)-m_(U,V)*(x(R)-x(U)),
v_U(R)=x(R)-x(U),
f_(3,Q)(R)=l_(Q,Q)(R)*l_(Q2,Q)(R)/(v_(Q2)(R)*v_(Q3)(R)).
```

The group-law line divisors give

```text
div(f_(3,Q))=3[Q]-[Q3]-2[O].
```

Define the smooth projective normalization `C_(Q,c)` of

```text
z^3=c*f_(3,Q),
```

where `c` runs through the three classes of `F_p^*/(F_p^*)^3`, in the order
`1, nu, nu^2` for the least positive cubic nonresidue `nu`. The valuation at
`Q3` is `-1` and at `O` is `-2`; both points are totally ramified. The valuation
at `Q` is `3`, so it is unramified after normalization. Since a valuation is
not divisible by three, the extension is connected. Tame Riemann--Hurwitz is

```text
2*g(C)-2 = 3*(2*g(E)-2) + (3-1)+(3-1) = 4,
g(C)=3.
```

Thus the connected norm kernel, when the standard pullback/norm hypotheses are
discharged, is a two-dimensional Prym rather than an elliptic curve.

## Exact normalization oracle

The affine equation is singular-looking at the triple zero `Q`, and the raw
rational expression is `0/0` at cancellation points. Those values may never be
counted by substituting zero.

Take `t=x-x(Q)`, a uniformizer because `y(Q)!=0`. Write

```text
m1=(3*x(Q)^2+A)/(2*y(Q)),
m2=(y(Q2)-y(Q))/(x(Q2)-x(Q)),
c2=(3*x(Q)-m1^2)/(2*y(Q)).
```

The normalized leading unit at `Q` is frozen as

```text
a_Q = c2*(m1-m2)/((x(Q)-x(Q2))*(x(Q)-x(Q3))).
```

For `R` equal to `Q2`, `-Q2` or `-Q3`, let

```text
N=l_(Q,Q)*l_(Q2,Q),  D=v_(Q2)*v_(Q3),
f_reg(R)=(dN/dx)(R)/(dD/dx)(R),
dy/dx=(3*x(R)^2+A)/(2*y(R)).
```

For every other affine `R` except the pole `Q3`, use `N(R)/D(R)`. For each
twist `c`, the exact number of rational points is

```text
#C_(Q,c)(F_p)
 = 1 at O + 1 at Q3
 + #{z in F_p : z^3=c*a_Q}
 + sum over affine R not in {Q,Q3} #{z in F_p : z^3=c*f_reg(R)}.
```

The producer must also evaluate the same local units through separately coded
finite-difference/Laurent checks. A disagreement invalidates the row before
scoring.

## Prym trace and twist-symmetric candidate

Let

```text
t_E=p+1-#E(F_p),
s_c=p+1-#C_(Q,c)(F_p),
tau_c=s_c-t_E=#E(F_p)-#C_(Q,c)(F_p).
```

Conditional on the standard cohomological factorization
`P_C(T)=P_E(T)*P_Pr(T)`, `tau_c` is the first Frobenius trace of the
abelian-surface Prym factor. The native experiment validates only the count
identity; it does not treat a matching coefficient as proof of the geometric
factorization.

At each unramified rational base point exactly one cubic twist has three
rational points above it, while each of the two rational branch points has one
point on every twist. Therefore the frozen control is

```text
sum_c #C_(Q,c)(F_p)=3*#E(F_p),
sum_c tau_c=0.
```

Coordinate scaling `(x,y)->(u^2*x,u^3*y)` multiplies the chosen Miller
function by `u^2`, so it cyclically permutes the three twists. The candidate is
the permutation-invariant pair

```text
e2=tau_0*tau_1+tau_1*tau_2+tau_2*tau_0,
e3=tau_0*tau_1*tau_2,
feature(Q)=(e2 mod 3,e3 mod 3).
```

Freeze all 27 affine ternary rules

```text
digit(Q)=alpha*(e2 mod 3)+beta*(e3 mod 3)+gamma mod 3,
alpha,beta,gamma in F_3.
```

Rank by `(3*M-C)^2/C` only when `3*M>C`, where `M` is correct predictions and
`C` is coverage. No abstention is permitted after structural panel admission.
Ties use lexicographic `(alpha,beta,gamma)` order.

## Panel, controls and calibration

The panel selector is run before the cover evaluator exists. It takes the
smallest five primes `p>=101`, `p=1 mod 3`, then the lexicographically first
`(A,B)` for which the discriminant is nonzero and `#E(F_p)=r` is prime with
`r>p/2`, excluding exact `(p,A,B)` identities used by H116--H123. The generator
is the lexicographically first affine point. Selection reads no scalar-labelled
cover observable.

For every `k=1,...,r-1`, the evaluator receives only the coordinates of
`Q=[k]G`. Labels are emitted separately as `k mod 3`. Require:

1. all group-law, on-curve, order and distinct-support checks;
2. exact Miller divisor valuation checks at `Q`, `Q3`, `O`, `+-Q2`, `-Q3`;
3. local-unit agreement and three independent twist counts;
4. `sum #C=3r` and `sum tau=0` for every target;
5. exact cyclic permutation under coordinate scalings `u=2,3` when nonzero;
6. target-negation pair statistics without changing the rule family;
7. a rational-zero arm whose feature is replaced by `(0,0)`;
8. an ordered-first-twist arm using all nine affine maps of `tau_0 mod 3`,
   expected to rotate under model scaling;
9. a planted label arm scoring every target exactly;
10. byte-identical producer replay and independent result reconstruction.

Use 4,096 deterministic within-curve label shuffles. Reselect across all 27
rules in every shuffle. Report the plus-one family-wise p-value. Frozen
mutations alter one local unit, one twist class, one count, one feature, one
label and one charged cost; each mutation must be rejected after internal
hashes are rebound.

## Conditional recursive algorithm and inversion gates

Only if one unchanged total rule is exact on discovery and a separately frozen
out-of-sample panel may it be nominated for proof. A generic proof of that
rule would give the public recursion

```text
d = digit(Q) in {0,1,2},
Q'=[3^(-1) mod r]*(Q-[d]G)=[floor(k/3)]G.
```

Stop at `O` and reconstruct the base-three digits in reverse. Formal arithmetic
must prove strict descent for `k>0`, reconstruction, and final `[k]G=Q`.

The following remain separate gates:

- the frozen rule is generically correct, not merely fitted on toy curves;
- the cover and local normalization are executable from coordinates alone;
- fixed-presentation point counting applies uniformly to this moving family;
- three complete Prym/cover point counts plus construction and verification are
  polynomial in `log p` with a stated exponent and constants;
- recursive evaluation, memory and final verification are fully charged;
- the full cost is compared with matched same-target rho before any advantage
  claim.

Without all gates, the result is a bounded observable experiment only.

## Cost ledger

Record measured native counts and time separately for structural setup, target
group operations, line construction, local normalization, each of the three
point counts, invariant construction, scoring, shuffle calibration,
independent verification, mutations and reporting. Record peak RSS and output
bytes. The toy exhaustive point count is `Theta(p)` per twist and is not a
polylog timing measurement. The conditional Pila boundary is modeled, not
measured. Failed builds, retries, rejected rows and duplicate work remain
charged and retained.

## Stopping and invalidation rules

- Do not replace a curve, target, twist, residue, rule, seed or control after a
  scalar-labelled outcome is visible.
- Any failed normalization, twist-sum, isomorphism, replay or independent
  verification check invalidates scoring but is retained as evidence.
- A nonexact or calibrated-null rule closes only this exact two-feature affine
  family on the cyclic cubic Miller covers.
- An exact finite fit nominates unchanged out-of-sample testing; it is not a
  decoder until the generic proof and complete cost gates pass.
