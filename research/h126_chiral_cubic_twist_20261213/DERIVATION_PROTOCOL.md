# H126 normalized marked-fiber cubic-phase derivation

Protocol ID: `H126-NORMALIZED-MARKED-CUBIC-PHASE-DERIVATION-001`

Status: frozen before the H125 derivation curve is evaluated by the H126
producer. Every research statement is `[pcc:unverified]`. This bounded screen
does not create a scalar-label stream, fit a digit rule, nominate a solver or
make a runtime claim.

## Question and fixed derivation corpus

Does an oriented, marked value of the H124 Miller function retain target
chirality that is erased by symmetric functions of the three cubic-twist
counts?

Use all 150 nonidentity points of the already committed H125 first curve

```text
E/F_157: y^2=x^3+x+4,  #E(F_157)=151,  G=(0,2).
```

The H125 stream is a derivation corpus, not fresh validation. Its scalar order
is unavailable to the feature evaluator. The producer enumerates coordinates
and writes no scalar, digit or label.

## Prior-work boundary

The shared research KB and Conductor are unavailable in this runtime. The
fallback review checked:

- H124's target-tethered cyclic cubic Miller covers and exact coordinate-scale
  law;
- H125's complete first-curve integral trace stream and negation refusal;
- H116's Miller-doubling quadratic Kummer characters, which use fixed anchors
  and a moving evaluation target rather than a moving cubic Miller function,
  leading-unit normalization and fixed public evaluation markers;
- Miller, *Short Programs for Functions on Curves* (1986),
  <https://crypto.stanford.edu/miller/miller.pdf>;
- Stange, *Elliptic nets and elliptic curves*, Algebra & Number Theory 5
  (2011), <https://doi.org/10.2140/ant.2011.5.197>;
- Eisenträger, Lauter and Montgomery, *The Weil Pairing, and Its Efficient
  Calculation*, Journal of Cryptology 21 (2008),
  <https://doi.org/10.1007/s00145-004-0315-8>.

Exact arXiv searches for `"Miller function" AND cubic` and `"Miller
function" AND normalization` returned no records; an OpenAlex search for
normalized Miller functions returned adjacent pairing work. That bounded
search gap is not an absence or publication-novelty claim. Pairing and elliptic
net evaluations are therefore treated as adjacent prior art, and this screen
asks only about the exact frozen observable below.

## Orientation wall retained from H125

For the ordered H125 trace triple define

```text
Delta_Q=(tau_0-tau_1)(tau_1-tau_2)(tau_2-tau_0).
```

Multiplication by any cubic residue class translates the cyclic group
`F_p^*/(F_p^*)^3`, inducing an even three-cycle of the twists. Thus coordinate
scaling cannot reverse `Delta_Q`. The H125 evidence contains identical ordered
triples for every one of its 75 `Q,-Q` pairs, so this candidate is even on the
complete derivation curve. The H126 producer must audit those statements; the
marked observable does not replace or refit `Delta_Q`.

## Frozen marked-fiber observable

Use the H124 function

```text
f_(3,Q)=l_(Q,Q) l_(2Q,Q)/(v_(2Q) v_(3Q)),
div(f_(3,Q))=3[Q]-[3Q]-2[O].
```

Let `t=x-x(Q)` and let `a_Q` be the nonzero coefficient of `t^3` in the
expansion of `f_(3,Q)` at `Q`, with exactly the H124 tangent/chord convention.
Freeze the eight public markers

```text
R_j=[j]G,  j=1,...,8.
```

For a regular marker define

```text
phi_j(Q)=ind_3(f_(3,Q)(R_j)/a_Q) in {0,1,2},
```

where `ind_3` names the cubic residue class relative to the least cubic
nonresidue. If `R_j=Q`, emit the explicit branch symbol `B`; if `R_j=3Q`, emit
the explicit pole symbol `P`. Cancelled finite `0/0` values use an exact
derivative limit. No marker is dropped and no replacement marker is chosen.

For the isomorphism

```text
(x,y)->(u^2*x,u^3*y),
```

the H124 convention gives `f' = u^2 f`. Since `t'=u^2 t`, the leading unit is
`a'_Q=u^(-4)a_Q`, so the normalized regular value changes by `u^6`, a cube.
The complete phase vector, including `B/P`, must therefore be identical on the
scaled models `u=2,3`.

## Frozen controls and admission rule

The producer must retain:

1. all 150 coordinate-only phase vectors;
2. the H125 ordered-trace and Vandermonde negation audit;
3. exact scale-2 and scale-3 vector equality for every target;
4. the unnormalized cubic classes as a normalization ablation;
5. branch/pole positions and a collision-stripped negation comparison using
   only marker positions regular for both members of a pair;
6. field and group operation counts for setup, primary evaluation and both
   scale controls;
7. byte-identical replay, a separately coded verifier, and mutations of a
   phase, special symbol, trace value, coordinate and semantic cost.

The mechanism is retained for a separately frozen fresh panel only if all
scale checks pass, at least two complete phase vectors occur, and at least one
`Q,-Q` pair differs at a marker regular for both members. Complete evenness,
constant vectors, a scale failure or an independent-verifier failure closes
this exact eight-marker candidate without changing the markers or threshold.

This is a structural admission rule only. No scalar labels, digit rules,
recursion, matched-rho comparison or PCC claim are permitted in this protocol.

## Execution and custody

The experiment is deterministic and uses no random stream; the accompanying
seed manifest records that fact. Local compilation and self-tests are
development only. The scientific audit runs once on EKS Spot after the exact
source, verifier, protocol, request, source commit and image digest are pushed.
The request uses two vCPUs, 4 GiB, a 900-second deadline, zero automatic
retries and a USD 0.25 attempt ceiling. An ambiguous launch is reconciled by
the same job identity and is never resubmitted under a new name without a
recorded protocol amendment.
