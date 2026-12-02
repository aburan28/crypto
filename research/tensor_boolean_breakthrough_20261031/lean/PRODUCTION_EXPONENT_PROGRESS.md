# Production exponent evaluator: family arithmetic

This step implements the original eFam arithmetic used by zT. It does not complete ProductionExplicitExponent = 16*(zT+zC+zP)+127.

## Instance gate and assembly

1. Structure: existing Factoring.Aux.Ex expressions, eval and Bdd; original ECDLP.L65.eOf and edgeFamily.
2. Laws reused: SB.B_add/B_mul/B_div/B_lit/B_var, UCost.Bdd_mono, eval_le_of_Bdd, Nat.div_le_self, and L72.eval_edgeU/eval_edgeW/eval_XpE.
3. Object: eFamFromWidthE composes existing arithmetic nodes. edgeEFamFromWidth instantiates edgeU, edgeW, Scn*XpE3 and scalar registers 5, 6, 12.
4. Assembly: EFamArithmeticProbe and EFamEdgeProbe both passed Lean with standard axioms only; integrated ECDLPFamilyArithmeticCost build passed 9731 jobs.
5. Missing components: concrete numeric envelopes for these inputs, remaining zT/zP assembly, full production exponent, bounded schedule execution and charged program construction.
6. Inheritance: generic evaluation follows Ex.eval; generic bound follows arithmetic constructors; source refinement rewrites the generic evaluator and uses definitional equality with eOf; family evaluation uses the existing edge expression laws and source definitions.

The generic arithmetic laws are upstream candidates for the shared Ex owner. The source refinement and concrete family evaluation are instance obligations. The one evaluator law opens eFamFromWidthE; later proofs use that law.

The arithmetic proof sets P=u/g+w and D=2g/k. If all six components satisfy Bdd R, then P and D are at most 2R, P*D at most 4R^2, and width*k at most R^2. Their sum is at most 3R+5R^2, hence 8*(R+1)^2. Nat division includes zero divisors; no positivity premise is silently assumed.

## Fidelity and validation

| Claim | Declaration | Scope | Receipt |
| --- | --- | --- | --- |
| Expression evaluates to source arithmetic | eval_eFamFromWidthE | Arbitrary six expressions | Standalone Lean EXIT0 |
| Intermediate values have quadratic envelope | eFamFromWidthE_bdd | Requires six Bdd R component contracts | Standalone Lean EXIT0 |
| Arithmetic agrees with original eOf | eval_eFamFromWidthE_eOf | Requires exact loaded top width | Standalone Lean EXIT0 |
| Expression computes original family eFam | eval_edgeEFamFromWidth | Registers 5/6/11/12 must hold K/g/scale/top width | Standalone Lean EXIT0 and focused build |

Lean v4.35.0; Mathlib cfc55fc58714a59dc06e6e79edc6d1d95140d3c2.
Axioms printed: propext, Classical.choice, Quot.sound only; no proof-limit changes.
The four original family-arithmetic laws passed the full audit: 2292 theorems versus 2287, with four named additions, one generated equation, and no removals. Nine logs passed SHA256 archive round-trip verification. The expanded batch below still needs its final full-project audit.

Construction time, complete collector semantics, seed-independent round costs and end-to-end subexponential complexity remain open. No benchmark or breakthrough claim follows from these arithmetic laws.

## Concrete family bounds and zP arithmetic

The shared `ECDLPScaledPowerCost` module proves `Ex.scaled_pow2_bdd` from an output bound, coefficient at least the positive exponent, and R at least 2. It uses existing `B_pow2` and arithmetic constructors. `ECDLPWidthCost` now consumes that law instead of repeating its power argument; its statements are unchanged.

`edgeEFamFromWidth_bdd_numeric` applies that law to the actual Uc, Wcn and Scn components. The uniform theorem discharges their numeric bounds using `edge_chain_uniform_parameters`, `Xs_X4_le` and `Xs_pos`, under r <= n, L <= 10n and the exact loaded K/G/scale/top-width register values. With J=3(48+10n)^8, X=40n+4, W=10000000(n+1)X(1+J)+20nJ^4 and R=2000000(n+1)X+J+W+2, it proves Bdd 8(R+1)^2. The checked depth bound <=100 and existing `cost_le_of_Bdd` give source cost <= (64(8(R+1)^2+1)^3)^100. This costs expression evaluation after setup.

`ECDLPZPArithmeticCost` composes the original five zP terms from seven expression components. Gs replaces 3K^8 by its defining equality; Gm4 and the original family Wn still require explicit construction. The generic bound is Bdd 8192(R+1)^3 when all seven components satisfy Bdd R. It charges log2E internals through `log2E_lett_bdd`; logarithms are not free operations. Concrete component contracts and the complete zP cost endpoint remain unfinished.

| New claim | Declaration | Scope and evidence |
| --- | --- | --- |
| Scaled power has bounded intermediates | scaled_pow2_bdd | Generic coefficients/registers; standalone EXIT0 |
| Original family inputs instantiate the bound | edgeEFamFromWidth_bdd_numeric | Numeric component bounds required; standalone EXIT0 |
| Expression has bounded syntactic depth | edgeEFamFromWidth_dp | Depth <=100; standalone EXIT0 |
| Scheduled family expression has polynomial intermediates | edgeEFamFromWidth_bdd_uniform | Exact registers, r<=n and L<=10n; standalone EXIT0 |
| Scheduled family expression has polynomial source cost | edgeEFamFromWidth_cost_uniform | Same hypotheses; not bit simulation or construction; standalone EXIT0 |
| zP expression evaluates to its five terms | eval_zPFromComponentsE | Generic seven expressions; standalone EXIT0 |
| zP expression agrees with original family formula | eval_zPFromComponentsE_family | Seven exact component equalities required; standalone EXIT0 |
| Numeric budget bounds the five terms | zP_component_budget | Natural R only; standalone EXIT0 |
| zP arithmetic bounds all intermediates | zPFromComponentsE_bdd | Seven Bdd R inputs required; standalone EXIT0 |

All nine laws printed only propext, Classical.choice and Quot.sound as applicable. Focused integrated build passed 9730 jobs. The numeric budget proof uses power monotonicity, linear arithmetic and multiplication; an earlier timeout was repaired without raising limits or weakening the statement. A separate positivity-tactic failure and an initially missing low-level constructor import were repaired. Failed logs are retained and are not accepted evidence.

Generic expression laws remain upstream candidates. Source identities are instance obligations; uniform source cost is an endpoint of existing evaluator-cost laws. The only composite openings are the evaluator and depth lemmas. This batch does not supply the full production exponent, schedule constructor or collector theorem.


## Complete exponent and original setup

The complete expression now computes the original `ProductionExplicitExponent r n = 16 * (edgeFamily r).Zu n + 127`, including `eFam`, `ePoly`, `zC` and `zP`. Its outer lexical binding computes `mbn` once. The original setup command remains intact, including the five-output top loader. The strengthened setup interface exposes the K, G and scale registers while preserving the old theorem by projection.

The full command theorem applies to every r <= n and every source state with scalar 0 equal to n. It returns the exact exponent in scalar 0, preserves arrays, and for each fixed k >= 1 has execution cost at most C * 2^(n/k), with C independent of r and the remaining initial state. This is an indexed program family: its syntax still depends on n and r.

| Claim | Checked declaration | Scope |
| --- | --- | --- |
| Shared expression computes original exponent | `eval_edgeExponentSharedE` | Exact loaded setup values; mbn is computed |
| Actual setup and compiler produce that value | `setup_exponent_caller_spec` | Scalar result, unchanged arrays, explicit composition cost |
| All arithmetic evaluation costs are charged | `edgeExponentSharedE_cost_uniform` | Fixed polynomial in the outer length budget |
| Original loader envelope is subexponential | `topSet_scheduled_envelope` | Reuses `uni_exp` and `pow_absorb`; no loader optimization |
| Whole setup/exponent command has subexponential execution cost | `setup_exponent_caller_subexponential` | Uniform r <= n; indexed source command execution only |

The arithmetic remainder is composed directly using existing subexponential sum/product laws and fixed-power closure. Failed polynomial-evaluation proof attempts were rejected; no proof limits or theorem hypotheses were weakened. The focused integrated build passed 9,745 jobs, and the new laws reported only standard axioms in standalone checks. The full-project audit passed at frozen commit `833c1f9126ec70620947aedd4338dbca74831c51`: 2,347 declarations, zero trusted exceptions, 36 named additions plus eight generated equations, and no removals from the previous 2,303. All 17 archived logs passed SHA-256 round-trip verification.

This does not count runtime construction of the indexed syntax, serialize the scalar as an output bit string, or complete bit-level simulation of this new caller. The real relation collector, seed-independent round costs, recovery and final ECDLP verification remain separate obligations. No measured speedup or end-to-end breakthrough follows from this parameter-computation result.

## Compiler and syntax resources

The original complete exponent caller now has polynomial syntax bounds. Existing compiler laws transfer its execution bound to a scalar wrapper that returns the exact ProductionExplicitExponent in raw memory register zero. Existing fullP simulation laws give a subexponential bit-stack cost bound for that literal wrapper. Its output convention is outOf(final memory), not binary serialization of the exponent. Program construction, schedule evaluation, and complete collector/recovery execution remain separate obligations.

The frozen full-project audit at 78503e2f3039f4e475567138ac5074eb7d0fb487 passed 2,378 declarations with zero trusted exceptions: 28 named laws and 3 generated equations added to the previous 2,347, with no removals. All 17 archived logs passed SHA-256 round-trip verification.

## Concrete canonical interval coverage

The positive interval ending at nthRoot(r+1)(p-1)+1 supplies every numerical premise of the existing canonical-dilation coverage theorem for positive admissible arity. The endpoint retains the A=0 curve family and original characteristic, ellipticity, discriminant and nonzero-coefficient assumptions. The root equals the collector's least covering root. The coverage and draw-allowance conclusion is inherited from the existing theorem.

Separate helpers bound the exponent value and relate fixed-width bit output to its decoded number. The initialized bit command requires a preloaded width and does not set the output-array length. Root/program construction, schedule evaluation, complete collector/recovery execution and expected runtime remain outside this batch.

The frozen full-project audit at 03b9b74cdc540c11e273d6c1b2a5b5bdabf7847b passed 2,394 declarations with zero trusted exceptions: 13 named laws and 3 generated equations added to the previous 2,378, with no removals. All 13 archived logs passed SHA-256 round-trip verification.
