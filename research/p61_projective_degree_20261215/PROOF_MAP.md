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

## Checked statements and external steps

| Report statement | Formal component and remaining scope |
|---|---|
| The two outputs on the affine chart | [chord, norm, pair](Quadratic.lean#L12) use the two cubic equations in a commutative ring. The chord interpretation uses the group law outside Lean. |
| No zero fiber of the quadratic | [diagonal, regular, axis, axisRegular](Quadratic.lean#L31) check the normalized coefficient triple over a field with four nonzero and simple roots. Passage to projective representatives uses homogeneity. |
| Coprime scaled cubics | [distinct](Quadratic.lean#L64) recovers the reciprocal label from the two equalities of monic coefficients with both curve coefficients nonzero. Odd order, irreducibility and the local sign flip are written arguments. |
| Degree formulas | [multiples, step, degrees](Orders.lean#L7) solve the two natural recurrences. The factorization of the multiplication and resultant forms, their primitivity and the determinant row counts are proved on paper. |
| Local order estimate | [Data](Orders.lean#L37) stores the surviving pairs at infinity, two disjoint classes of ties at zero and selected sampled pairs. Its roots field bounds the sum of the listed orders by the final parameter degree. This uses the geometric factorization from the report. It does not assume the final corrected inequality. |
| Accounting and sum | [orderBudget, degreeTotal, estimate, gridBound](Orders.lean#L59) charge the lists and combine the doubled inequalities via the imported grid identities. The half-list and its sign counts are inputs. |
| Family mean | [fourteen, plain, family](Ceiling.lean#L52) cover the unrestricted tuple list of length h to the fourteenth. They require the order records, the parameter multiplicity bound on total occurrences and h to the seventh at most p minus one. |
| Tighter mean for P-61 | [p61Mean, rounding](Ceiling.lean#L90) specialize to the exact five imported totals, both parameter preimages and the integer comparison needed by #8407. The rounding test concerns the allowance alone. No population of size p minus one was enumerated. |
| Controls | [mixed, distinct, controls](Ceiling.lean#L9) are capacity examples. The [Rust checks](controls.rs#L137) independently compute the first surviving coefficient and multiplicities. These geometric controls include roots outside the rational sample. |

The [assembly probe](Probe.lean), [named axiom reports](axioms.log) and [module audit](audit.log) use Lean 4.35.0, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc. The audit includes generated equations. No native decisions or user axioms enter the checked declarations. The [offline script](replay.sh) also asks the checker to accept the mixed bound after deleting the corrective term. The test requires a type mismatch. [pcc:unverified]

The result concerns the collision hypothesis. The earlier coverage and query estimates are unchanged. The visual in #8402 already uses the same final allowance. No curve timing, benchmark or performance chart changes. [pcc:unverified]
