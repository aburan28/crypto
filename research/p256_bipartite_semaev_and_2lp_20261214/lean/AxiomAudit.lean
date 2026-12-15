import P256BipartiteSemaevAnd2LP
import Lean.Util.CollectAxioms
import Lean.Elab.Command

/-!
Kernel foundation audit for the `P256BipartiteSemaevAnd2LP` package (24 primary exported
theorems across `ExplicitSemaevAndHomomorphicResultant`,
`BipartiteMultiRadixAnd2LPCycleSoundness`, and
`DenseResultantExponentBarrierAnd28BitGuards`). Fails compilation if any audited theorem
transitively depends on any constant outside Lean's three standard foundational principles
(`propext`, `Classical.choice`, and `Quot.sound`), rejecting 0 incomplete proofs,
0 compiler-trust reductions, and 0 custom postulates.
-/

open Lean Elab Command

run_cmd do
  let allowed : Array Name := #[`propext, `Classical.choice, `Quot.sound]
  for name in #[
      `P256BipartiteSemaevAnd2LP.ExplicitSemaevAndHomomorphicResultant.semaev_s3_full_symmetry_and_biquadratic_degree,
      `P256BipartiteSemaevAnd2LP.ExplicitSemaevAndHomomorphicResultant.semaev_s3_chord_product_universal_identity,
      `P256BipartiteSemaevAnd2LP.ExplicitSemaevAndHomomorphicResultant.semaev_s3_iff_signed_chord_addition_integral_domain,
      `P256BipartiteSemaevAnd2LP.ExplicitSemaevAndHomomorphicResultant.semaev_s3_unconditional_dilation_nondeg_a_ne_zero,
      `P256BipartiteSemaevAnd2LP.ExplicitSemaevAndHomomorphicResultant.semaev_s4_sylvester_resultant_soundness_and_symmetry,
      `P256BipartiteSemaevAnd2LP.ExplicitSemaevAndHomomorphicResultant.homomorphic_leaf_zero_scan_iff_common_factor,
      `P256BipartiteSemaevAnd2LP.ExplicitSemaevAndHomomorphicResultant.chunked_product_remainder_multiplicativity,
      `P256BipartiteSemaevAnd2LP.ExplicitSemaevAndHomomorphicResultant.modulus_capped_top_fold_preserves_leaf_remainders,
      `P256BipartiteSemaevAnd2LP.BipartiteMultiRadixAnd2LPCycleSoundness.bipartite_disjoint_fiber_dedup_strict_gain,
      `P256BipartiteSemaevAnd2LP.BipartiteMultiRadixAnd2LPCycleSoundness.bipartite_equal_budget_subtree_degree_collapse,
      `P256BipartiteSemaevAnd2LP.BipartiteMultiRadixAnd2LPCycleSoundness.asymmetric_odd_arity_3_2_p256_balance_and_gain,
      `P256BipartiteSemaevAnd2LP.BipartiteMultiRadixAnd2LPCycleSoundness.bipartite_signed_rows_no_parity_hyperplane_mod_odd_prime,
      `P256BipartiteSemaevAnd2LP.BipartiteMultiRadixAnd2LPCycleSoundness.two_lp_left_kernel_eliminates_large_primes_soundness,
      `P256BipartiteSemaevAnd2LP.BipartiteMultiRadixAnd2LPCycleSoundness.signed_two_edge_and_even_cycle_elimination_constructive,
      `P256BipartiteSemaevAnd2LP.BipartiteMultiRadixAnd2LPCycleSoundness.signed_odd_cycle_two_invertible_anchor_elimination,
      `P256BipartiteSemaevAnd2LP.BipartiteMultiRadixAnd2LPCycleSoundness.two_core_peeling_preserves_l_kernel_and_backsub,
      `P256BipartiteSemaevAnd2LP.DenseResultantExponentBarrierAnd28BitGuards.dense_even_arity_resultant_pure_ic_exponent_law,
      `P256BipartiteSemaevAnd2LP.DenseResultantExponentBarrierAnd28BitGuards.dense_even_arity_strictly_decreasing_yet_above_half,
      `P256BipartiteSemaevAnd2LP.DenseResultantExponentBarrierAnd28BitGuards.sublinear_eliminant_necessary_for_subhalf_and_cuberoot,
      `P256BipartiteSemaevAnd2LP.DenseResultantExponentBarrierAnd28BitGuards.asymmetric_odd_arity_2lp_wiedemann_dimension_reduction,
      `P256BipartiteSemaevAnd2LP.DenseResultantExponentBarrierAnd28BitGuards.p256_v32_v56_v112_bipartite_and_streamed_guards,
      `P256BipartiteSemaevAnd2LP.DenseResultantExponentBarrierAnd28BitGuards.m31_depth6_v64_ordinary_and_fb_gate_guard,
      `P256BipartiteSemaevAnd2LP.DenseResultantExponentBarrierAnd28BitGuards.p256_congruence_28bit_pure_ic_gate_margin,
      `P256BipartiteSemaevAnd2LP.DenseResultantExponentBarrierAnd28BitGuards.round5_unified_pure_ic_formal_synthesis] do
    let axioms ← Lean.collectAxioms name
    let forbidden := axioms.filter fun ax => !allowed.contains ax
    unless forbidden.isEmpty do
      throwError "Forbidden proof dependency in {name}: {forbidden}"
    logInfo m!"AXIOM_AUDIT|{name}|{axioms}"
