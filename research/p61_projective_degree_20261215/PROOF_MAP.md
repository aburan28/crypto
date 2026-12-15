# Proof map for the projective collision count

[PR #8408](https://github.com/isogeny-labs/crypto/pull/8408) · [Plan](PLAN.md) · [pcc:unverified]

## Instance review before the first Lean edit

| Field | Use |
|---|---|
| Structure above | Lean 4.35.0 Std, Lean.Grind.CommRing and Field for the binary quadratic, natural numbers and lists for the bidegrees and orders. The [prior proof](../p61_excluded_fibers_20261215/Fibers.lean) provides FiberBound. The [upstream inventory](../p61_interval_expectation_20261215/PROOF_MAP.md) pins CryptoLean at 74f8e91395ec7dddc457f858b7aca9b34fe1a7a4. No dependency on Mathlib or a curve implementation. |
| Theorem used as stated | FiberBound.exterior, productBound, sheets, totalDegree and p61. Use Field.of_mul_eq_zero and Field.of_pow_eq_zero over an arbitrary field. |
| Object | The three coefficients at normalized finite or infinite inputs in a short Weierstrass model. The degree of the binary output and the parameter. A list of local orders for the remaining orientation pairs at each parameter. |
| Assembly probe | Apply exterior after accounting for constants. Apply p61 at its five exact integer totals. Probe the field laws, then build the homogeneous form identity over the ring. |
| Missing components and order | Verify the chord identity, then rule out an identically zero triple on the diagonal and at infinity. Derive multidegrees by iteration. Translate the local orders of the surviving factors into exterior, then combine on the ordered grid and specialize the mean. |
| Limits | Construction of the projective resultant, its factorization in local series, the differential test and passage from geometric signs to rational occurrences are written arguments. The formal result must display these interfaces. The two polynomial examples use a separate finite computation. |

## Inheritance

| Component | Existing law | First consumer |
|---|---|---|
| Signs of the ordinate | Ring normalization and the two curve equations | The product of the two chord numerators |
| Repeated affine input | Field.of_mul_eq_zero and Field.of_pow_eq_zero | Nonvanishing at a branch |
| Degree of next prefix | Natural distributivity and List.sum_cons | Sum of squared weights |
| Endpoint costs | List.length_cons, List.sum_cons and FiberBound.exterior | Per-pair inequality |
| Ordered input grid | FiberBound.productBound, sheets and totalDegree | Joint allowance |
| P-61 inputs | FiberBound.p61 with the pinned [counts](../p61_excluded_fibers_20261215/fibers.csv) | Mean cap in #8407 |

These steps reuse the arithmetic aggregation directly. The new geometric proof does not require the earlier hypothesis about degrees on normalized covers. It uses a different factorization argument. [pcc:unverified]
