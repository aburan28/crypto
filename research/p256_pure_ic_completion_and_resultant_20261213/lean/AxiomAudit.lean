import P256PureICCompletion
import Lean.Util.CollectAxioms
import Lean.Elab.Command

/-!
Kernel axiom audit for the `P256PureICCompletion` package (24 primary exported theorems across
`KrylovHyperplaneAndJointWiedemann`, `WeilVarianceAndTheorem3Bridge`, and
`DicksonStaircaseAndBranch1Bounds`). Fails compilation if any audited theorem transitively
depends on any constant outside Lean's three standard foundational axioms
(`propext`, `Classical.choice`, and `Quot.sound`), rejecting incomplete-proof,
compiler-trust boolean-reduction, and user-declared axioms.
-/

open Lean Elab Command

run_cmd do
  let allowed : Array Name := #[`propext, `Classical.choice, `Quot.sound]
  for name in #[
      `P256PureICCompletion.KrylovHyperplaneAndJointWiedemann.allVecs_length_and_mem_spec,
      `P256PureICCompletion.KrylovHyperplaneAndJointWiedemann.linear_eq_at_most_one_root_in_domain,
      `P256PureICCompletion.KrylovHyperplaneAndJointWiedemann.dot_hyperplane_bad_count_le,
      `P256PureICCompletion.KrylovHyperplaneAndJointWiedemann.krylov_hyperplane_union_bad_count_le,
      `P256PureICCompletion.KrylovHyperplaneAndJointWiedemann.krylov_left_projection_probability_bound,
      `P256PureICCompletion.KrylovHyperplaneAndJointWiedemann.joint_shift_and_krylov_wiedemann_success_count,
      `P256PureICCompletion.KrylovHyperplaneAndJointWiedemann.p256_and_m31_ordinary_curve_guards,
      `P256PureICCompletion.KrylovHyperplaneAndJointWiedemann.p256_joint_shift_and_krylov_margin,
      `P256PureICCompletion.WeilVarianceAndTheorem3Bridge.centered_indicator_second_moment_identity,
      `P256PureICCompletion.WeilVarianceAndTheorem3Bridge.excluded_zero_and_root_character_bound,
      `P256PureICCompletion.WeilVarianceAndTheorem3Bridge.factor_base_variance_from_pairwise_character_bounds,
      `P256PureICCompletion.WeilVarianceAndTheorem3Bridge.weil_sixth_root_scale_budget,
      `P256PureICCompletion.WeilVarianceAndTheorem3Bridge.kaarelson_13XU_constant_derivation,
      `P256PureICCompletion.WeilVarianceAndTheorem3Bridge.markov_and_paley_zygmund_second_moment_bridge,
      `P256PureICCompletion.WeilVarianceAndTheorem3Bridge.kaarelson_a_ne_zero_conditional_theorem3_end_to_end,
      `P256PureICCompletion.WeilVarianceAndTheorem3Bridge.p256_conditional_theorem3_concrete_parameters,
      `P256PureICCompletion.DicksonStaircaseAndBranch1Bounds.dickson_t2_kummer_homogenized_top_part_eq,
      `P256PureICCompletion.DicksonStaircaseAndBranch1Bounds.dickson_t2_tower_monic_degree_pow2,
      `P256PureICCompletion.DicksonStaircaseAndBranch1Bounds.mersenne31_and_p256_dickson_t2_tower_guard,
      `P256PureICCompletion.DicksonStaircaseAndBranch1Bounds.finite_fiber_exterior_pigeonhole_vanishing,
      `P256PureICCompletion.DicksonStaircaseAndBranch1Bounds.p256_artinian_quotient_dim_exceeds_2_248,
      `P256PureICCompletion.DicksonStaircaseAndBranch1Bounds.montgomery_batch_inversion_cost_saving,
      `P256PureICCompletion.DicksonStaircaseAndBranch1Bounds.branch1_m8_t3_d10_exceeds_sqrt_gate,
      `P256PureICCompletion.DicksonStaircaseAndBranch1Bounds.branch1_m8_entropy_and_exponent_dichotomy] do
    let axioms ← Lean.collectAxioms name
    let forbidden := axioms.filter fun ax => !allowed.contains ax
    unless forbidden.isEmpty do
      throwError "Forbidden proof dependency in {name}: {forbidden}"
    logInfo m!"AXIOM_AUDIT|{name}|{axioms}"
