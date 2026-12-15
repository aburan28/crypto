import P256ANeZeroDilationAndMultiRadix
import Lean.Util.CollectAxioms
import Lean.Elab.Command

/-!
Kernel foundation audit for the `P256ANeZeroDilationAndMultiRadix` package (24 primary exported
theorems across `RadicalProjectorAndANeZeroIndependence`, `GeneralArityDilationNondegMasterChain`,
and `MultiRadixDicksonAndNewtonReciprocal`). Fails compilation if any audited theorem transitively
depends on any constant outside Lean's three standard foundational principles
(`propext`, `Classical.choice`, and `Quot.sound`), rejecting incomplete-proof placeholders,
compiler-trust boolean-reduction shortcuts, and user-postulated constants.
-/

open Lean Elab Command

run_cmd do
  let allowed : Array Name := #[`propext, `Classical.choice, `Quot.sound]
  for name in #[
      `P256ANeZeroDilationAndMultiRadix.RadicalProjectorAndANeZeroIndependence.signHypercube_card_and_mem,
      `P256ANeZeroDilationAndMultiRadix.RadicalProjectorAndANeZeroIndependence.sign_hypercube_character_orthogonality,
      `P256ANeZeroDilationAndMultiRadix.RadicalProjectorAndANeZeroIndependence.radical_projector_isolates_multilinear_coeff,
      `P256ANeZeroDilationAndMultiRadix.RadicalProjectorAndANeZeroIndependence.linear_radical_sum_zero_forces_all_coeffs_zero,
      `P256ANeZeroDilationAndMultiRadix.RadicalProjectorAndANeZeroIndependence.cubic_weierstrass_single_radicand_never_scalar_square,
      `P256ANeZeroDilationAndMultiRadix.RadicalProjectorAndANeZeroIndependence.a_ne_zero_multi_abscissa_square_class_separation,
      `P256ANeZeroDilationAndMultiRadix.RadicalProjectorAndANeZeroIndependence.transcendental_scaling_excludes_constant_abscissa,
      `P256ANeZeroDilationAndMultiRadix.RadicalProjectorAndANeZeroIndependence.odd_multiplicity_core_nonempty_of_generic_tuple,
      `P256ANeZeroDilationAndMultiRadix.GeneralArityDilationNondegMasterChain.semaev_coordinate_and_dilation_degree_law,
      `P256ANeZeroDilationAndMultiRadix.GeneralArityDilationNondegMasterChain.nonzero_dilation_witness_bad_root_count,
      `P256ANeZeroDilationAndMultiRadix.GeneralArityDilationNondegMasterChain.dilation_nondeg_second_moment_collision_bound,
      `P256ANeZeroDilationAndMultiRadix.GeneralArityDilationNondegMasterChain.kummer_projector_to_nonzero_witness_reduction,
      `P256ANeZeroDilationAndMultiRadix.GeneralArityDilationNondegMasterChain.kaarelson_a_ne_zero_master_prime_order_chain,
      `P256ANeZeroDilationAndMultiRadix.GeneralArityDilationNondegMasterChain.p256_dilation_witness_192_margin,
      `P256ANeZeroDilationAndMultiRadix.GeneralArityDilationNondegMasterChain.m24_p256_congruence_ordinary_guard,
      `P256ANeZeroDilationAndMultiRadix.GeneralArityDilationNondegMasterChain.audit_ledger_exact_two_premise_isolation,
      `P256ANeZeroDilationAndMultiRadix.MultiRadixDicksonAndNewtonReciprocal.dickson_first_kind_explicit_and_monic,
      `P256ANeZeroDilationAndMultiRadix.MultiRadixDicksonAndNewtonReciprocal.dickson_multiradix_composition_commutes,
      `P256ANeZeroDilationAndMultiRadix.MultiRadixDicksonAndNewtonReciprocal.pole_weight_multiradix_terminal_invariance,
      `P256ANeZeroDilationAndMultiRadix.MultiRadixDicksonAndNewtonReciprocal.unweighted_grevlex_multiradix_macaulay_inflation,
      `P256ANeZeroDilationAndMultiRadix.MultiRadixDicksonAndNewtonReciprocal.intermediate_p256_fiber_14_quotient_bridge,
      `P256ANeZeroDilationAndMultiRadix.MultiRadixDicksonAndNewtonReciprocal.even_paired_fiber_parity_vanishing,
      `P256ANeZeroDilationAndMultiRadix.MultiRadixDicksonAndNewtonReciprocal.newton_reciprocal_step_quadratic_convergence,
      `P256ANeZeroDilationAndMultiRadix.MultiRadixDicksonAndNewtonReciprocal.newton_reciprocal_poly_div_rem_spec] do
    let axioms ← Lean.collectAxioms name
    let forbidden := axioms.filter fun ax => !allowed.contains ax
    unless forbidden.isEmpty do
      throwError "Forbidden proof dependency in {name}: {forbidden}"
    logInfo m!"AXIOM_AUDIT|{name}|{axioms}"
