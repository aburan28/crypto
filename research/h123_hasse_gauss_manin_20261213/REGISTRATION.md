# H123 target-tethered Hasse-deformation jets

Study ID: `H123-TARGET-TETHERED-HASSE-JETS-001`

Status: registered before selecting the structural panel, implementing the
candidate evaluator, or comparing any candidate value with a scalar label.
This is a bounded public-toy experiment. [pcc:unverified]

## Proposed mechanism

For a short Weierstrass curve

```text
E: Y^2 = X^3 + A X + B
```

over an odd prime field and a public affine target `Q=(x,y)`, consider the
point-preserving one-parameter deformation

```text
A_Q(u) = A + u*y,
B_Q(u) = B - u*x*y.
```

Substitution gives

```text
x^3 + A_Q(u)*x + B_Q(u) = x^3 + A*x + B = y^2,
```

so the same coordinate pair is a section of every nonsingular fiber in this
formal direction. Let `H(A,B)` be the Hasse invariant represented by the
coefficient of `X^(p-1)` in
`(X^3+A*X+B)^((p-1)/2)`. Expand

```text
H(A_Q(u),B_Q(u)) = sum_j h_j(Q) u^j.
```

Negating the target replaces `u` by `-u`, hence
`h_j(-Q)=(-1)^j h_j(Q)`. On primes `p=3 mod 4`, the quadratic character of a
nonzero odd jet therefore flips under negation. H123 freezes the first and
third jets as two separate candidate arms and tests whether either chiral bit,
up to one global polarity, is exact or calibrated against scalar parity.

This construction differs from H122's coordinate-minimum point in a cubic
trace torsor. It uses no extension field, point selection or Frobenius-orbit
determinant. The second jet is an even negative control, not a candidate.

## Sources checked and overlap boundary

The shared research-KB wrapper was invoked first, but `scripts/research-kb`
reported `no executable found` for status and four searches on 2026-12-13.
The required fallback used current repository sources, the owner-private
research ledger and primary-source metadata.

- Katz, [*p-adic properties of modular schemes and modular
  forms*](https://web.math.princeton.edu/~nmk/old/padicprop.pdf), supplies the
  modular/geometric Hasse-invariant setting.
- Buium and Miller,
  [*Purely arithmetic PDEs over a p-adic field: delta-characters and
  delta-modular forms*](https://doi.org/10.4171/MEMS/6), is nearby arithmetic
  jet/character theory. H123 does not implement a delta-character or claim
  priority over arithmetic differential geometry.
- The repository's
  [`FORMAL_SCALAR_JET_EXPERIMENT.md`](../h116_truncated_fiber_traces_20261118/FORMAL_SCALAR_JET_EXPERIMENT.md)
  constructs a fixed local parameter jet of an isogeny map, while H110/F2 and
  H121 study `p^2` lift defects and their spectra. They do not use the
  target-preserving deformation above.
- H122 uses a degree-three trace-torsor coordinate section and an oriented
  Frobenius determinant. Its retained result is not reused or refit.

Hasse invariants, their coefficient formula and deformation derivatives are
established mathematics. The scoped research object is the frozen
target-tethered direction, the two odd-jet tests, complete controls, costs and
verification contract. The search is not an absence or novelty proof.
[pcc:unverified]

## Pre-outcome requirements

1. A native structural selector selects a fresh panel of nonsingular
   `p=3 mod 4` prime-order toy curves without computing a Hasse invariant,
   candidate jet or scalar-labelled statistic.
2. The panel, seeds, exact coefficient convention, zero handling, labels,
   nulls, controls, costs and decision rule are committed before a labelled
   run.
3. A coordinate-only native Rust evaluator processes every nonzero target in
   each frozen subgroup. Scalars exist only in a scorer sidecar.
4. A separately structured native Rust verifier recomputes every retained
   row, score, null calibration and phase-cost total and rejects at least five
   semantic mutations.
5. Lean formalizes the abstract substitution/negation law that makes odd
   coefficients anti-invariant and even coefficients invariant. It asserts no
   decoder theorem.
6. The scientific execution uses EKS Spot after source qualification. No
   local timing substitutes for that run.

Exact toy parity would permit only a separately frozen growing-size and digit
recovery study. Association alone establishes neither recovery nor a runtime
bound. [pcc:unverified]
