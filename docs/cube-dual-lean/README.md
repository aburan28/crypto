# Lean proofs for the punctured-cube dual

[CubeDual.lean](CubeDual.lean) proves the certificate implications for
the finite-scale comparison after [#8459](https://github.com/isogeny-labs/crypto/pull/8459).
It uses Lean 4.35.0 and Std over an arbitrary linearly ordered
commutative ring. Finite sums are over explicit lists, allowing
repeated entries. All divisions in the statements are cleared.

## What the checker may conclude

* `outward_row`, `grid_test` and `cost_dual` prove the strict
  objective test for any number of constraints and slots.
  If B is the grid scale, A,b are the padded row data, C,K the
  padded objective and w nonnegative grid prices, pay twice the
  sum of the positive parts of B C − wᵀA. The reason is that
  each slot lies in [0,2]. The test uses −B K on the left.
* `geometric` covers the geometric mean inequalities and square
  root tangents. `reciprocal_chord` proves the interpolation for
  1/w when the mean of the squared endpoints is w².
  `perspective_corners` bounds S²/n using the corner means of
  S and n. Its support line is 2tS−t²n at t = mean S / mean n.
* `face_charge` and `light_charge` turn individual loss bounds
  and the aggregate face bound into row charges. In `centered`,
  W dominates the face prices λᵢ/hᵢ, P and Q are the sums of λᵢ
  and xⱼλⱼ on the respective layers, and S normalizes the face.
  `centered_exclusion` combines the resulting bound with a common
  corner penalty and interpolation. The corner prices for the cost
  inequalities need not agree.
* `layer_balance`, `signed_residual`, `endpoints` and
  `signed_exclusion` give a second route. Write r = (1−U)F + UG
  and a(1−U) = U. The signed correction to the scaled equations
  is affine in a for fixed weighted outputs. Two strict endpoint
  bounds suffice even with opposite signs of the slope.
  `odds_window` and `cost_ratio` verify the constants for
  3.2·10⁻⁸ ≤ U ≤ 10⁻⁷ and c = 1.998056 / 1.998055962.
* `strict_order` proves that exclusion of charts 0 through 6
  forces m₂ < m₃, m₁ < m₀ and m₁m₃ < m₂m₀. It handles every
  tie by using weak inequalities in chart membership.

The module does not assert that any particular box passed.
Construction of the row data from a law, the analytic loss bounds,
the complete interpolation of the chart equations, machine rounding
bounds and exhaustive coverage remain external. In particular, the
seven negated chart predicates in `strict_order` are hypotheses.

## Replay

From this directory with the pinned toolchain installed, run

```sh
out=$(mktemp -d)
lean -o "$out/CubeDual.olean" CubeDual.lean &&
  LEAN_PATH="$out" lean --run ../../tools/lean/AuditAxioms.lean CubeDual
```

The module has 26 named theorems. The repository audit also counts
generated declarations. The local run audited 30 declarations with
zero failures and zero trusted native proofs.
