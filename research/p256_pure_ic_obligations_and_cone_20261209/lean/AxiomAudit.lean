import P256PureICObligations
import Lean.Util.CollectAxioms
import Lean.Elab.Command

/-!
Kernel axiom audit for the `P256PureICObligations` package (25 exported theorems across
`PolynomialRootAndPlantedWiedemann`, `SecondMomentCoverageAndLasVegas`, and
`EliminantAndLfdThresholds`). Fails compilation if any audited theorem transitively
depends on any constant outside Lean's three standard foundational axioms
(`propext`, `Classical.choice`, and `Quot.sound`), rejecting incomplete-proof,
compiler-trust boolean-reduction, and user-declared axioms.
-/

open Lean Elab Command

run_cmd do
  let allowed : Array Name := #[`propext, `Classical.choice, `Quot.sound]
  for name in #[
      `P256PureICObligations.PolynomialRootAndPlantedWiedemann.eval_addPoly,
      `P256PureICObligations.PolynomialRootAndPlantedWiedemann.eval_mulLinear,
      `P256PureICObligations.PolynomialRootAndPlantedWiedemann.divByLinear_spec,
      `P256PureICObligations.PolynomialRootAndPlantedWiedemann.eval_eq_zero_imp_factor,
      `P256PureICObligations.PolynomialRootAndPlantedWiedemann.lagrange_root_bound_integral_domain,
      `P256PureICObligations.PolynomialRootAndPlantedWiedemann.monic_lagrange_root_bound_integral_domain,
      `P256PureICObligations.PolynomialRootAndPlantedWiedemann.planted_charpoly_nonsingular_shift_count,
      `P256PureICObligations.PolynomialRootAndPlantedWiedemann.p256_prime_order_ordinary_non_special_guard,
      `P256PureICObligations.PolynomialRootAndPlantedWiedemann.planted_diagonal_nonsingularity_margin_p256,
      `P256PureICObligations.PolynomialRootAndPlantedWiedemann.scalar_wiedemann_prime_order_op_bound,
      `P256PureICObligations.SecondMomentCoverageAndLasVegas.discrete_paley_zygmund_support_bound,
      `P256PureICObligations.SecondMomentCoverageAndLasVegas.paley_zygmund_coverage_fraction_lower_bound,
      `P256PureICObligations.SecondMomentCoverageAndLasVegas.kaarelson_m6_paley_zygmund_c6_4_instantiation,
      `P256PureICObligations.SecondMomentCoverageAndLasVegas.markov_good_dilation_fraction,
      `P256PureICObligations.SecondMomentCoverageAndLasVegas.p256_good_dilation_margin,
      `P256PureICObligations.SecondMomentCoverageAndLasVegas.prime_order_pure_ic_las_vegas_gate,
      `P256PureICObligations.SecondMomentCoverageAndLasVegas.las_vegas_detected_retry_work_bound,
      `P256PureICObligations.SecondMomentCoverageAndLasVegas.prime_order_las_vegas_concrete_retry_factor,
      `P256PureICObligations.EliminantAndLfdThresholds.abscissa_two_to_one_pigeonhole,
      `P256PureICObligations.EliminantAndLfdThresholds.symbolic_target_eliminant_degree_floor,
      `P256PureICObligations.EliminantAndLfdThresholds.p256_symbolic_eliminant_degree_exceeds_2_198,
      `P256PureICObligations.EliminantAndLfdThresholds.pkm_floored_attempt_threshold_iff,
      `P256PureICObligations.EliminantAndLfdThresholds.choose_term_le_add_pow,
      `P256PureICObligations.EliminantAndLfdThresholds.macaulay_binomial_pow_sub_budget,
      `P256PureICObligations.EliminantAndLfdThresholds.pkm_lfd_slope_vs_sub_sqrt_threshold] do
    let axioms ← Lean.collectAxioms name
    let forbidden := axioms.filter fun ax => !allowed.contains ax
    unless forbidden.isEmpty do
      throwError "Forbidden proof dependency in {name}: {forbidden}"
    logInfo m!"AXIOM_AUDIT|{name}|{axioms}"
