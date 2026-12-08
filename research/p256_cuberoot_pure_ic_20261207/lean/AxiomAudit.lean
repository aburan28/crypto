import P256CubeRootGate
import Lean.Util.CollectAxioms
import Lean.Elab.Command

/-!
Axiom audit for the `P256CubeRootGate` modules (26 theorems across
`KaarelsonANeZeroDilationNondeg`, `PureICCubeRootGate`, and
`SpecializationAndLiftBarriers`). Fails compilation if any listed theorem
depends on an axiom outside `propext`, `Classical.choice`, and `Quot.sound`
(rejecting `sorryAx`, `Lean.ofReduceBool`, and user axioms).
-/

open Lean Elab Command

run_cmd do
  let allowed : Array Name := #[`propext, `Classical.choice, `Quot.sound]
  for name in #[
      `KaarelsonANeZeroDilationNondeg.proportional_sq_implies_eq_ANeZero_BNeZero,
      `KaarelsonANeZeroDilationNondeg.pairProduct_eq_const_mul_sq_implies_eq_ANeZero_BNeZero,
      `KaarelsonANeZeroDilationNondeg.pairProduct_eq_const_mul_sq_implies_eq_or_neg_ANeZero,
      `KaarelsonANeZeroDilationNondeg.short_interval_sum_not_zero_mod,
      `KaarelsonANeZeroDilationNondeg.disc_dilatedRadicand,
      `KaarelsonANeZeroDilationNondeg.bezout_dilatedRadicand_deriv,
      `KaarelsonANeZeroDilationNondeg.dilatedRadicand_no_double_root,
      `KaarelsonANeZeroDilationNondeg.linear_elim_dilatedRadicands,
      `KaarelsonANeZeroDilationNondeg.disjoint_roots_of_sum_eq_zero,
      `KaarelsonANeZeroDilationNondeg.at_most_one_shared_root_ANeZero_BNeZero,
      `KaarelsonANeZeroDilationNondeg.sylvester_resultant_ideal_certificate,
      `KaarelsonANeZeroDilationNondeg.disjoint_roots_of_resultant_ne_zero,
      `KaarelsonANeZeroDilationNondeg.p256_solinas_and_mod12,
      `KaarelsonANeZeroDilationNondeg.p256_sixth_root_exact,
      `KaarelsonANeZeroDilationNondeg.p256_nonsingular_and_j_not_0_1728,
      `KaarelsonANeZeroDilationNondeg.p256_trace_and_five_exact_valuation,
      `KaarelsonANeZeroDilationNondeg.p256_not_cm_3_or_4_square,
      `KaarelsonANeZeroDilationNondeg.kaarelson_c6_4_exact_constants,
      `KaarelsonANeZeroDilationNondeg.kaarelson_cntLong_p256_concrete_bounds,
      `PureICCubeRootGate.pure_ic_symmetric_cuberoot_iff,
      `PureICCubeRootGate.pure_ic_asym_2lp_cuberoot_iff,
      `PureICCubeRootGate.la_bypass_cannot_break_barrier,
      `PureICCubeRootGate.wraparound_free_chord_wraps_mod_p,
      `SpecializationAndLiftBarriers.per_summand_degree_additivity_barrier,
      `SpecializationAndLiftBarriers.cold_plane_cubic_siegel_exponent_blowup,
      `SpecializationAndLiftBarriers.p256_solinas_universal_mod12_eq_7] do
    let axioms ← Lean.collectAxioms name
    let forbidden := axioms.filter fun ax => !allowed.contains ax
    unless forbidden.isEmpty do
      throwError "Forbidden proof dependency in {name}: {forbidden}"
    logInfo m!"AXIOM_AUDIT|{name}|{axioms}"
