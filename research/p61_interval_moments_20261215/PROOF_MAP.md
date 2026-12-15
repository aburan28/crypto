# First moment proof map

15 December 2026 · [PR #8400](https://github.com/isogeny-labs/crypto/pull/8400) · [Predecessor](../p61_interval_expectation_20261215/PROOF_MAP.md) · [pcc:unverified]

## Instance review and order of work

| Field | Intended instance |
|---|---|
| Structure above | Rational order and arithmetic and finite lists in Std, with the exact `IntervalClip.J`, `n`, `W`, `IntervalEnergy.Model`, `Cold.Match`, `Cold.Book` and `Cold.Inputs` from #8397. |
| Theorems applied | `Cold.uniform` consumes the resulting inputs. `Cold.energyScale` needs an order, residual and weight bound. `IntervalEnergy.addBounds` adds rational inequalities. The external library search in #8397 found no theorem for this clipped product. |
| Instance | Same finite histories, energy list and matching. In the large-lift branch use the actual clipped polynomial. At low lifts only nonnegativity matters for this lower bound. One common zero indicator lies in [0,1]. |
| Assembly probe | Apply `Cold.uniform` to a variable supplying its inputs, then instantiate the size inequalities at 420 and 61. Check the order lemmas and existing energy theorem. Repeat specialization on the new endpoint. |
| Missing pieces | Compare seven translated factors at a common scale. Bound the weight pointwise, then sum and divide by the positive population. Bound setup and row prices from the matching and apply the existing theorem. |
| Inheritance | Inventory below. Use Lean 4.35.0 with the pinned standalone module as the only study import. No Mathlib or CryptoLean imports. |

| Component | Law or projection | Consumer |
|---|---|---|
| Aligned nonnegative sums | `IntervalEnergy.addBounds`, `List.map_cons`, `List.sum_cons`, `Rat.natCast_add` | Sum the affine estimate and row bound |
| Positive products | `Rat.mul_nonneg`, `Rat.mul_le_mul_of_nonneg_right`, `Rat.mul_le_mul_of_nonneg_left`, `Rat.pow_nonneg` | Seven factors, then the square |
| Positive denominators | `Rat.div_mul_cancel`, `Rat.le_of_mul_le_mul_right`, `Rat.le_of_mul_le_mul_left` | Weight comparison, mass and setup |
| Match rows and mass | `Cold.Match.cons`, `Cold.Book.massOK`, `Cold.Model.nn` | Weighted count |
| Uniform estimate | `Cold.energyScale`, `Cold.uniform`, `IntervalLength.p61` | General and numerical conditional endpoints |

### Proof chain and planned fidelity

1. On $h\ge32$ bound each factor at $h$ below by $3h/4$. Square the product and use $n(h)\le h$ to obtain $h^{13}\le64 W(h)$. If $9h/10\le f\le h$, each factor ratio is at least $13/15$ and $n(f)\le n(h)$. In this range $W(h)\le11 W(f)$. These are rational instance obligations. [pcc:unverified]
2. Bound $(10f-9h)W(h)$ by $11h w$ on the low, middle and clipped branches separately. Sum over all models. Use $120\sum f\ge119hN$ to obtain $N W(h)\le12\sum w$. This yields the mass premise and bounds the exact setup multiplier. The first moment itself is an external input. [pcc:unverified]
3. For the paired lists, replace rows by $n(f)$, bounded by $h+2$. Sum against mass at most one. Combine with the price, order and residual hypotheses, then use the existing scale lemma and apply the uniform bound. The endpoint still requires a valid book. No machine, point-count or probabilistic limit theorem enters. [pcc:unverified]

Only the factor comparison opens the existing polynomial, since its monotonicity goes in the opposite direction to the lower ratio needed here. The denominator uses its explicit affine form. The sum proofs expose only the listed projections, for which the old aggregate cost inequality contains no lift data. The general scaled product comparison and weighted sum bound are candidates for library reuse. No independent copy of the previous proof is planned. The finite quadratic optimization is a separate arithmetic check. [pcc:unverified]

### Quadratic certificate

Apply `IntervalEnergy.addBounds` and the same weighted list operations to the finite dual certificate. Use `Cold.total` for sums of weighted observables on any list, with rational nonnegative weights summing to one. For each atom require $T-\lambda B\le a+b x+c x^2$. Multiply by mass and sum. Use $b E x\le b\mu$ with $c\ge0$, $E x^2\le V$ and $a+b\mu+cV\le0$. Divide by $E B>0$ to obtain the upper ratio. Use the same implication for a negated lower objective. This is a general law over finite rational distributions and a candidate for library reuse. It has no imported curve assumptions. The missing operation is distributing the pointwise inequalities across the five totals. The earlier bound on energy uses different observables and no polynomial majorant. The assembly probe tests the last division and the negated objective at a constant law before building this lemma. The six actual arrays and contact laws remain native arithmetic checks. [pcc:unverified]

## Checked statements and fidelity

The artifact uses Lean 4.35.0, commit `eb6cafb7290e8bd5f2937522d8d804f58f02bafc`. The Lake project resolves `Interval` from the sibling source and has no external packages. Both probes passed. The [pinned input list](sources.sha256), [printed dependencies](axioms.log) and [transitive audit](audit.log) are shared by the rows below. There are no resource overrides. [pcc:unverified]

| Claim and declarations in [Moments.lean](Moments.lean) | Kind, hypotheses and exact scope |
|---|---|
| Scale of the weight at the cap and nearby, `FirstMoment.topBound`, `nearBound`, `weightFloor` | Rational instance obligations at $h\ge32$. These use `IntervalClip.W` above the active threshold. The comparison near the cap takes a nonnegative cap weight, derived in assembly. |
| Lower bound on total weight, `affine`, `affineSum`, `acceptance` | Rational instance obligations on `IntervalEnergy.Model` and lists satisfying `Fits`. The mean condition is explicit. For low values this uses only nonnegativity. The separate upper bound on the actual acceptance probability uses clipping. |
| Weighted row count, `rows`, `rowScale` | Use `Cold.Match` and a total mass of at most one. No sampling result inferred. |
| Setup, `setupFactor`, `setupPrice` | Algebraic bounds for a factor satisfying the cleared reciprocal condition and a per-trial price. No claim about the cost of generating a sample. |
| Conditional cost, `assemble`, `uniform`, `p61` | Construct a witness of `Cold.Inputs`, then apply #8397. The specialization to P-61 fixes the sizes, order and zero indicator. It retains `Conditions`, including the residual average and local prices. |
| Ratios, `MomentDual.integrate`, `MomentDual.ratio` | General law for finite rational lists with nonnegative masses. The quadratic majorant, signed first-moment inequality and positive denominator are inputs. The atom tests and numerical attainment use the two separate C++ programs. |

The seven-factor helper evaluates the same offsets as `J`, once with a constant reference and once with translated factors. The multiplication steps use rational order and the power successor law. Neither the upper comparison `IntervalClip.words` nor the clipping inequalities yield this lower ratio. The two endpoint proofs clear their respective denominators using the positive denominator lemma. The ratio proof uses `Cold.total` on each observable. Its list induction and the aligned row sum require access to individual entries because the previous aggregated estimate has already eliminated them. [pcc:unverified]
