# H125 integral cubic-twist Prym protocol

Protocol ID: `H125-INTEGRAL-PRYM-FROBENIUS-001`

Status: preregistered before the fresh-panel feature scan, before creation of
any scalar-label stream, and before rule scoring. Every research claim is
`[pcc:unverified]`.

## Question

For the target-tethered cyclic cubic Miller covers retained by H124, do the
*integral* elementary symmetric functions of the three Prym traces vary with
the target, survive coordinate isomorphism, and support a frozen base-five
digit rule on fresh prime-order toy curves?

This is a bounded observable experiment. It does not nominate a generic ECDLP
algorithm, complexity result, or solver; the exact identity, uniform
point-count and complete recursive-cost gates below remain prerequisites.

## Requirements and evidence states

| Requirement | Frozen H125 evidence |
| --- | --- |
| Fresh data | deterministic five-curve panel disjoint from H116--H124 identities |
| Coordinate-only path | feature producer receives only curve data and `(x(Q),y(Q))` |
| Pre-label admission | all five curves must pass the structural variation gate before a label file exists |
| New observable relative to H124 | exact integral symmetric functions, not their forced residues modulo three |
| Prior-work separation | H116 double-cover middle/discriminant/splitting tests are negative controls, not novelty evidence |
| Controls | cubic twists, two coordinate scalings, negation, zero, ordered-twist, planted and within-curve shuffles |
| Independent check | separately coded full-orbit verifier and rebound mutations |
| Formal layer | Lean arithmetic for integrality, permutation invariance, non-collapse criterion and base-five descent |
| Costs | setup, construction, three counts, feature, scoring, calibration, verification, reporting and failures |

## Literature and repository closure review

The shared knowledge-base MCP is unavailable in this runtime and
`scripts/research-kb status` reports no executable. The fallback review read:

- H124's complete protocol/result and its exact modulo-three obstruction;
- H116's chiral genus-three second-zeta, Prym middle coefficient,
  real-Weil-discriminant, splitting-bit and full-Weil-eigenline sequence;
- Miller, *Short Programs for Functions on Curves* (1986);
- Nakano, *Cyclic Triple Covers of Elliptic Curves and a Hermitian Modular
  Fourfold I/II* (arXiv:2612.10122 and 2612.10128), which concern
  four-branched complex covers rather than this two-branch finite-field
  moving family;
- Pila, *Frobenius maps of abelian varieties and finding roots of unity in
  finite fields*, Math. Comp. 55 (1990), for the conditional
  fixed-presentation point-count boundary.

Exact arXiv/OpenAlex queries for cyclic triple/cubic covers, Prym Frobenius and
Kummer-cover zeta functions found adjacent geometry and arithmetic but no
source for this exact moving two-branch family or a scalar-digit identity.
That bounded search gap is not a publication-novelty or absence proof.

H116 already demonstrates that target-varying Prym coefficients need not
decode scalar digits: its selected double-cover discriminant rule failed
unchanged out of sample. H125 therefore tests a different family and requires
fresh calibration; it does not transfer H116's association.

## Algebraic object and exact count

Use the H124 conventions on a short Weierstrass curve

```text
E/F_p : y^2=x^3+A*x+B,
p>3, p=1 (mod 3), #E(F_p)=r prime, Q=[k]G != O.
```

For

```text
f_(3,Q)=l_(Q,Q)*l_(2Q,Q)/(v_(2Q)*v_(3Q)),
div(f_(3,Q))=3[Q]-[3Q]-2[O],
C_(Q,c): z^3=c*f_(3,Q),
```

let `c` run through `1,nu,nu^2` for the least cubic nonresidue `nu`. Use the
same normalized leading unit at `Q`, derivative limits at cancelled finite
points, and one-point fibers at `3Q` and `O` as H124. Re-derive them in the
independent verifier; importing H124 result rows is forbidden.

Put

```text
tau_i = #E(F_p)-#C_(Q,c_i)(F_p).
```

Require on every row:

```text
tau_0+tau_1+tau_2=0,
tau_0=tau_1=tau_2 (mod 3),
#C_(Q,c_i)=2 (mod 3).
```

The native equality is a count identity. Calling `tau_i` a Prym trace remains
conditional on `P_C(T)=P_E(T)P_Pr(T)`.

## Frozen integral feature

Define exact signed integers

```text
e2=tau_0*tau_1+tau_1*tau_2+tau_2*tau_0,
e3=tau_0*tau_1*tau_2.
```

Since the traces have a common residue modulo three, `e2` is divisible by
three. Since their sum is zero,

```text
-e2=(tau_0^2+tau_1^2+tau_2^2)/2 >= 0.
```

The frozen feature is

```text
A_Q=(-e2/3) mod 5,
B_Q=e3 mod 5.
```

Both coordinates are symmetric in the three twists. Coordinate scaling may
permute the twist order but must preserve `(A_Q,B_Q)` exactly. The integer
division occurs before reduction modulo five; modular division is forbidden.

The non-collapse theorem is deliberately narrow: if one curve contains two
targets with unequal exact `e2` or exact `e3`, then the integral trace triple
is not forced solely by the base-curve order on that curve. This does not say
that the reduced feature differs or contains scalar information.

## Deterministic fresh panel

Before the feature evaluator exists, select the first five primes `p>151`
with `p=1 mod 3` for which the lexicographically first nonsingular `(A,B)`,
`A,B>=1`, has prime order `r>p/2`. Exclude every exact `(p,A,B)` named by
H116--H124. Within a prime, admit at most one `j`-invariant. The generator is
the lexicographically first affine point.

The selector reads no target feature or scalar. Its JSON and source hash are
frozen before the feature scan.

## Pre-label structural admission

The unlabeled scanner evaluates every nonidentity target in coordinate order,
not scalar-orbit order, and writes no scalar, orbit index or digit. For every
curve require:

1. at least two exact `(e2,e3)` pairs;
2. at least two reduced `(A_Q,B_Q)` pairs;
3. at least one negation pair with unequal reduced features;
4. exact invariance under coordinate scalings `u=2,3` when nonzero;
5. all normalization, count-sum, residue and Weil first-trace bounds;
6. byte-identical replay and an independently coded scan summary.

If any curve fails, H125 stops before labels and reports the exact failed gate.
No curve replacement, observable replacement or threshold relaxation is
allowed. Passing admits only the already frozen scorer below.

## Frozen base-five scorer

Only after the structural receipt is committed may a separate native program
construct the scalar orbit and labels `k mod 5`. Join features to labels by
canonical point coordinates. Freeze all 125 affine rules

```text
d_Q = alpha*A_Q + beta*B_Q + gamma (mod 5),
alpha,beta,gamma in F_5.
```

Every rule is total. Rank by correct count; ties use lexicographic
`(alpha,beta,gamma)`. Report per-curve counts and exactness.

Controls:

- ordered `tau_0 mod 5`, with its failure to survive a twist permutation kept
  visible;
- rational-zero feature `(0,0)`;
- target negation statistics;
- coordinate scales `u=2,3`;
- a planted label arm;
- 4,096 deterministic within-curve label shuffles, reselecting all 125 rules
  each time and reporting a plus-one family-wise p-value;
- two producer/scorer replays and a separately coded verifier;
- rebound mutations of local unit, twist class, count, exact invariant,
  reduced feature, label and semantic cost, all of which must be refused.

No replacement rule may be fitted to the result rows.

## Conditional recursion and proof obligations

Only an unchanged total rule exact on this panel and a separately frozen
out-of-sample panel may be nominated for a generic theorem. If established,
use

```text
d = digit(Q) in {0,1,2,3,4},
Q'=[5^(-1) mod r]*(Q-[d]G)=[floor(k/5)]G.
```

The formal layer must check strict descent, radix-five reconstruction and final
point verification. Still open are:

- a generic scalar-digit identity;
- executable cover/Prym construction and subgroup-preserving recovery;
- a uniform polylogarithmic point-count algorithm for the moving family;
- complete recursive setup/query/verification/memory costs;
- comparison with a matched same-target generic baseline.

## Cost and invalidation contract

Record field additions, multiplications, inversions and exponentiation
multiplications; group additions/doublings; base points; cube-table probes;
feature reductions; setup, scan, scoring, shuffle, verifier and report wall/CPU
time; peak RSS; and output bytes. The toy count is `Theta(p)` per twist and is
not evidence of cryptographic-size feasibility.

Retain failed builds, rejected rows, partial outputs and retries. Any failed
normalization, count identity, isomorphism, replay, independent verification
or semantic-cost check invalidates scoring. A calibrated-null scorer closes
only this exact H125 feature and 125-rule family.
