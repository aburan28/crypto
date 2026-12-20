#![cfg(target_os = "linux")]

use hyperelliptic::bench::{RunRecord, Status};
use serde_json::Value;
use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn solve(limits: &[&str]) -> (bool, RunRecord) {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR")).join("results/smoke-fixtures.json");
    let output = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("solve")
        .arg(manifest)
        .args(["--case", "g3-q31-smoke-0", "--seed", "2", "--verify-rows"])
        .args(limits)
        .output()
        .unwrap();
    let record = serde_json::from_slice(&output.stdout)
        .unwrap_or_else(|error| panic!("{error}: {}", String::from_utf8_lossy(&output.stderr)));
    (output.status.success(), record)
}

#[test]
fn isolated_worker_reports_verified_solution_and_matrix_metrics() {
    let (success, record) = solve(&[]);
    assert!(success, "{record:?}");
    assert_eq!(record.status, Status::Solved);
    assert_eq!(record.scalar, Some(2511));
    assert_eq!(record.metrics["matrix_rows"], record.metrics["usable_rows"]);
    assert!(record.peak_rss_kib.is_some());
}

#[test]
fn isolated_worker_reports_each_resource_limit() {
    for (limits, status) in [
        (["--max-steps", "1"], Status::StepLimit),
        (["--seconds", "0.000001"], Status::Timeout),
        (["--memory-mib", "1"], Status::MemoryLimit),
    ] {
        let (success, record) = solve(&limits);
        assert!(!success, "{record:?}");
        assert_eq!(record.status, status);
        assert_eq!(record.scalar, None);
    }
}

#[test]
fn subq_audit_reproduces_controls_and_fails_closed() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let expected_path = crate_root.join("results/subq-hecdlp-audit.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-subq-audit-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("subq-audit")
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    let expected: Value = serde_json::from_slice(&fs::read(expected_path).unwrap()).unwrap();
    assert_eq!(actual, expected);
    assert_eq!(
        actual["weil_restriction_controls"][0]["total_exponent_over_source_field"],
        serde_json::json!(5.0 / 6.0)
    );
    assert_eq!(
        actual["weil_restriction_controls"][1]["total_exponent_over_source_field"],
        serde_json::json!(7.0 / 8.0)
    );
    assert_eq!(
        actual["genus_three_pairing_control"]["source_recovered_log"],
        1_234_567
    );
    assert_eq!(
        actual["genus_three_pairing_e2e"]["target_recovered_log"],
        1_234_567
    );
    assert_eq!(
        actual["genus_three_pairing_e2e"]["end_to_end_transport_verified"],
        true
    );
    assert_eq!(actual["genus_four_pairing_e2e"]["target_recovered_log"], 73);
    assert_eq!(
        actual["double_large_prime_candidate"]["genus_three_time_exponent"],
        serde_json::json!({"numerator": 5, "denominator": 6})
    );
    assert_eq!(
        actual["double_large_prime_candidate"]["genus_four_time_exponent"],
        serde_json::json!({"numerator": 7, "denominator": 8})
    );
    assert_eq!(
        actual["double_large_prime_candidate"]["tree_cycle_transcript"]["recovered_logarithm"],
        82
    );
    assert_eq!(
        actual["double_large_prime_candidate"]["f169_tree_transcript"]["recovered_logarithm"],
        1_234_567
    );
    assert_eq!(
        actual["double_large_prime_candidate"]["f169_tree_transcript"]
            ["fixed_beta_scan_candidates_tested"],
        176_475
    );
    assert_eq!(
        actual["double_large_prime_candidate"]["f169_tree_transcript"]
            ["fixed_beta_scan_generator_additions"],
        176_468
    );
    assert_eq!(
        actual["double_large_prime_candidate"]["f169_rr_inversion_transcript"]
            ["normalized_candidates_exhaustively_tested"],
        4_826_809
    );
    assert_eq!(
        actual["double_large_prime_candidate"]["f169_rr_inversion_transcript"]
            ["recovered_factor_point_indices"],
        serde_json::json!([0, 2, 4, 6, 8, 10])
    );
    assert_eq!(
        actual["double_large_prime_candidate"]["fixed_prime_field_groebner_component_executed"],
        true
    );
    assert_eq!(
        actual["double_large_prime_candidate"]["fixed_prime_field_groebner_connected_to_rr_system"],
        true
    );
    assert_eq!(
        actual["double_large_prime_candidate"]["f169_rr_inversion_transcript"]
            ["groebner_grevlex_shape_conversion_used"],
        true
    );
    assert_eq!(
        actual["double_large_prime_candidate"]["f169_rr_inversion_transcript"]
            ["groebner_quotient_basis_dimension"],
        64
    );
    assert_eq!(
        actual["double_large_prime_candidate"]["f169_rr_inversion_transcript"]
            ["groebner_solution_count"],
        3
    );
    assert_eq!(
        actual["double_large_prime_candidate"]["f169_rr_inversion_transcript"]
            ["normalized_nonzero_leading_b_dehomogenized_chart_executed"],
        true
    );
    assert_eq!(
        actual["double_large_prime_candidate"]["asymptotic_groebner_inversion_executed"],
        false
    );
    assert_eq!(
        actual["one_large_prime_candidate"]["genus_three_time_exponent"],
        serde_json::json!({"numerator": 11, "denominator": 13})
    );
    assert_eq!(
        actual["one_large_prime_candidate"]["genus_four_time_exponent"],
        serde_json::json!({"numerator": 15, "denominator": 17})
    );
    assert_eq!(
        actual["one_large_prime_candidate"]["rank_free_transcript"]["recovered_logarithm"],
        82
    );
    assert_eq!(
        actual["prescribed_order_parity_repair"]["prescribed_order_t_parity_algebra_audited"],
        true
    );
    assert_eq!(
        actual["prescribed_order_parity_repair"]["fixed_transcript"]["selected_k"],
        2
    );
    assert_eq!(
        actual["prescribed_order_parity_repair"]["fixed_transcript"]["exact_order_value_preserved"],
        true
    );
    assert_eq!(
        actual["prescribed_order_parity_repair"]["root_stability_independently_verified"],
        false
    );
    assert_eq!(
        actual["prescribed_order_parity_repair"]["external_review_complete"],
        false
    );
    assert_eq!(
        actual["prescribed_order_parity_repair"]["hyperelliptic_realization_proved"],
        false
    );
    assert_eq!(
        actual["prescribed_order_parity_repair"]["hard_prime_infinite_family_proved"],
        false
    );
    assert_eq!(
        actual["acceptance"]["double_lp_fixed_f169_transcript_executed"],
        true
    );
    assert_eq!(actual["acceptance"]["fixed_f169_rr_chart_executed"], true);
    assert_eq!(
        actual["acceptance"]["fixed_prime_field_groebner_component_executed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["fixed_prime_field_groebner_connected_to_rr_system"],
        true
    );
    assert_eq!(
        actual["successor_frontier"]["dimension_cap"]["hard_subgroup_requirement_rejected"],
        true
    );
    assert_eq!(
        actual["successor_frontier"]["separating_shape_control"]["linear_form_attempts"],
        2
    );
    assert_eq!(
        actual["successor_frontier"]["rabinowitsch_control"]["singular_root_excluded"],
        true
    );
    assert_eq!(
        actual["acceptance"]["hard_subgroup_dimension_cap_ledger_verified"],
        true
    );
    assert_eq!(
        actual["acceptance"]["structured_linear_algebra_thresholds_verified"],
        true
    );
    assert_eq!(
        actual["acceptance"]["separating_shape_retry_component_executed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["rabinowitsch_nonvanishing_component_executed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["varying_field_rr_inversion_pipeline_executed"],
        false
    );
    assert_eq!(
        actual["acceptance"]["word_size_rr_compiler_control_executed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["arbitrary_precision_rr_equation_compiler_executed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["arbitrary_precision_rr_valid_curve_and_target_replayed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["word_size_rr_jacobian_determinant_constructed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["word_size_rr_saturation_equations_compiled"],
        true
    );
    assert_eq!(
        actual["acceptance"]["fixed_f169_determinant_filter_replayed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["genus_four_fixed_target_rr_witness_executed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["answer_blind_collector_contract_executed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["finite_answer_blind_shift_displacement_probe_executed"],
        true
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]["finite_probe"]
            ["raw_cyclic_ordering_ranks"]["orderings_tested"],
        86_400
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]["finite_probe"]
            ["raw_cyclic_ordering_ranks"]["sylvester_minimum_rank"],
        5
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]["finite_probe"]
            ["substituted_all_ordering_ranks"]["orderings_tested"],
        144
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]["schema_version"],
        2
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]
            ["post_large_prime_graph_model_ledger_recomputed"],
        true
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]
            ["conditional_uniform_terminal_support_model_only"],
        true
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]
            ["actual_curve_conditional_terminal_min_entropy_proved"],
        false
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]
            ["post_large_prime_graph_ledgers"][0]["stage_one_factor_base_support_arity"],
        5
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]
            ["post_large_prime_graph_ledgers"][0]["later_terminal_support_arity"],
        4
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]
            ["post_large_prime_graph_ledgers"][0]
            ["raw_treewidth_lu_q_exponent_at_omega_two_numerator"],
        61
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]
            ["post_large_prime_graph_ledgers"][0]
            ["raw_treewidth_lu_q_exponent_at_omega_two_denominator"],
        72
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]
            ["post_large_prime_graph_ledgers"][1]["stage_one_factor_base_support_arity"],
        7
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]
            ["post_large_prime_graph_ledgers"][1]["later_terminal_support_arity"],
        6
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]
            ["post_large_prime_graph_ledgers"][1]
            ["raw_treewidth_lu_q_exponent_at_omega_two_numerator"],
        113
    );
    assert_eq!(
        actual["successor_frontier"]["shift_displacement_control"]
            ["post_large_prime_graph_ledgers"][1]
            ["raw_treewidth_lu_q_exponent_at_omega_two_denominator"],
        128
    );
    for ledger in actual["successor_frontier"]["shift_displacement_control"]
        ["post_large_prime_graph_ledgers"]
        .as_array()
        .unwrap()
    {
        assert_eq!(ledger["balanced_separator_union_bound_recomputed"], true);
        assert_eq!(ledger["complete_bipartite_minor_claimed"], false);
        assert_eq!(
            ledger["terminal_support_survival_after_substitution_assumed"],
            true
        );
        assert_eq!(ledger["actual_terminal_support_survival_proved"], false);
        assert_eq!(
            ledger["actual_curve_conditional_terminal_min_entropy_proved"],
            false
        );
        assert_eq!(ledger["exponent_breakthrough_established"], false);
    }
    assert_eq!(
        actual["acceptance"]["square_root_displacement_certificate_constructed"],
        false
    );
    assert_eq!(
        actual["acceptance"]["mixed_cm_constant_cofactor_prime_class_verified"],
        true
    );
    assert_eq!(
        actual["successor_frontier"]["mixed_cm_candidate"]["rational_group_order_decimal"],
        "62817150545795377216"
    );
    assert_eq!(
        actual["successor_frontier"]["mixed_cm_candidate"]["prime_subgroup_order"],
        981_517_977_278_052_769_u64
    );
    assert_eq!(
        actual["successor_frontier"]["mixed_cm_candidate"]["polarization_certificate"]
            ["real_field_discriminant"],
        121_093_254_713_u64
    );
    assert_eq!(
        actual["successor_frontier"]["mixed_cm_candidate"]["polarization_certificate"]
            ["gaussian_maximal_order_discriminant_decimal"],
        "-938468885567199789591616"
    );
    assert_eq!(
        actual["successor_frontier"]["mixed_cm_candidate"]["polarization_certificate"]
            ["different_generator_basis_coordinates_decimal"][0],
        "84185794853204723815158658846717422731178287113241815034304502425102161936370203843144866240227117037621407127134783433816938122558504795828"
    );
    assert_eq!(
        actual["successor_frontier"]["mixed_cm_candidate"]["polarization_certificate"]
            ["codifferent_trace_block_determinant_decimal"],
        "1"
    );
    assert_eq!(
        actual["successor_frontier"]["mixed_cm_candidate"]["polarization_certificate"]
            ["different_generator_embedding_signs"],
        serde_json::json!([-1, 1, -1])
    );
    assert_eq!(
        actual["successor_frontier"]["mixed_cm_candidate"]["polarization_certificate"]
            ["polarization_cm_type_signs"],
        serde_json::json!([-1, 1, -1])
    );
    assert_eq!(
        actual["successor_frontier"]["mixed_cm_candidate"]["polarization_certificate"]
            ["root_ratio_gcd_degrees"],
        serde_json::json!([0, 0, 0])
    );
    assert_eq!(
        actual["successor_frontier"]["mixed_cm_candidate"]["hyperelliptic_realization_ledger"]
            ["existential_hyperelliptic_realization_proved"],
        true
    );
    assert_eq!(
        actual["successor_frontier"]["mixed_cm_candidate"]["hyperelliptic_realization_ledger"]
            ["explicit_curve_equation_constructed"],
        false
    );
    assert_eq!(
        actual["acceptance"]["mixed_cm_hyperelliptic_model_constructed"],
        false
    );
    assert_eq!(
        actual["acceptance"]["mixed_cm_principal_polarization_ideal_certificate_executed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["mixed_cm_rosati_compatible_integral_zi_action_proved"],
        true
    );
    assert_eq!(
        actual["acceptance"]["mixed_cm_absolute_simplicity_proved"],
        true
    );
    assert_eq!(
        actual["acceptance"]["mixed_cm_hyperelliptic_realization_proved"],
        true
    );
    assert_eq!(
        actual["acceptance"]["mixed_cm_infinite_hard_prime_family_proved"],
        false
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["curve_equation"],
        "y^2=x(x^2-1)(x^2-2)(x^2-5)"
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["point_count_controls"]
            .as_array()
            .unwrap()
            .iter()
            .map(|control| control["projective_point_count"].as_u64().unwrap())
            .collect::<Vec<_>>(),
        vec![218, 52_768, 12_007_442]
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]
            ["complete_extension_point_counts_executed"],
        true
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]
            ["every_affine_input_directly_enumerated"],
        false
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]
            ["complete_affine_input_coverage_via_sign_orbits_verified"],
        true
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["point_count_controls"]
            .as_array()
            .unwrap()
            .iter()
            .map(|control| {
                (
                    control["affine_inputs_enumerated"].as_u64().unwrap(),
                    control["affine_inputs_covered_by_sign_orbits"]
                        .as_u64()
                        .unwrap(),
                )
            })
            .collect::<Vec<_>>(),
        vec![(115, 229), (26_221, 52_441), (6_004_495, 12_008_989)]
    );
    assert!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["point_count_controls"]
            .as_array()
            .unwrap()
            .iter()
            .all(|control| {
                control["minus_one_square_via_base_embedding_verified"].as_bool() == Some(true)
                    && control["sign_orbit_reduction_verified"].as_bool() == Some(true)
            })
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["enumeration_remaining_budget"],
        6_907_510
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["point_count_worker_threads"],
        4
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["weil_polynomial_descending"],
        serde_json::json!([1, -12, 235, -2760, 53815, -629292, 12008989])
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["rational_group_order"],
        11_430_976
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["fixed_cofactor"],
        64
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["prime_subgroup_order"],
        178_609
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["root_ratio_candidate_orders"]
            .as_array()
            .unwrap()
            .len(),
        72
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["root_ratio_order_search_bound"],
        2_592
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["root_ratio_candidate_orders"]
            .as_array()
            .unwrap()
            .last()
            .unwrap(),
        126
    );
    assert!(actual["successor_frontier"]["explicit_mixed_cm_curve"]
        ["root_ratio_squarefree_witness_primes"]
        .as_array()
        .unwrap()
        .iter()
        .all(|prime| prime.as_u64() == Some(1_009)));
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]
            ["absolute_simplicity_root_ratio_certificate_verified"],
        true
    );
    assert_eq!(
        actual["acceptance"]["explicit_f229_curve_model_enumerated"],
        true
    );
    assert_eq!(
        actual["acceptance"]["explicit_f229_weil_polynomial_reconstructed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["explicit_f229_absolute_simplicity_proved"],
        true
    );
    assert_eq!(
        actual["acceptance"]["explicit_f229_constant_cofactor_prime_subgroup_verified"],
        true
    );
    assert_eq!(
        actual["acceptance"]["explicit_f229_fixed_dlp_executed"],
        false
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["fixed_dlp_executed"],
        false
    );
    assert_eq!(
        actual["acceptance"]["explicit_f229_infinite_hard_prime_family_proved"],
        false
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["exponent_improvement_established"],
        false
    );
    assert_eq!(
        actual["successor_frontier"]["explicit_mixed_cm_curve"]["novel_algorithm_established"],
        false
    );
    assert_eq!(
        actual["acceptance"]["scalable_sparse_nullspace_executed"],
        false
    );
    assert_eq!(
        actual["acceptance"]["frozen_stage_distinct_endpoint_state_machine_executed"],
        false
    );
    assert_eq!(
        actual["acceptance"]["full_staged_collector_executed"],
        false
    );
    assert_eq!(
        actual["acceptance"]["arbitrary_precision_rr_jacobian_determinant_constructed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["arbitrary_precision_rr_saturation_equations_compiled"],
        true
    );
    assert_eq!(
        actual["successor_frontier"]["big_rr_saturation_control"]["wide_modulus_bits"],
        133
    );
    assert_eq!(
        actual["successor_frontier"]["big_rr_saturation_control"]
            ["wide_jacobian_determinant_term_count"],
        782
    );
    assert_eq!(
        actual["successor_frontier"]["big_rr_saturation_control"]["wide_saturated_equation_count"],
        7
    );
    assert_eq!(
        actual["successor_frontier"]["big_rr_saturation_control"]["wide_system_sha256"],
        "71843828f0984886e1a19c35cfb46ce74348e0c0254ca7bfb41567782f8e7da4"
    );
    assert_eq!(
        actual["successor_frontier"]["big_rr_saturation_control"]
            ["fixed_word_projection_rational_solution_count"],
        3
    );
    assert_eq!(
        actual["successor_frontier"]["big_rr_saturation_control"]
            ["fixed_word_projection_nonsingular_solution_count"],
        3
    );
    assert_eq!(
        actual["successor_frontier"]["big_rr_saturation_control"]
            ["fixed_word_projection_saturated_groebner_solve_executed"],
        false
    );
    assert_eq!(
        actual["successor_frontier"]["big_rr_saturation_control"]
            ["arbitrary_precision_groebner_solve_executed"],
        true
    );
    assert_eq!(
        actual["successor_frontier"]["big_rr_saturation_control"]
            ["wide_saturated_rational_enumeration_complete"],
        true
    );
    assert_eq!(
        actual["successor_frontier"]["big_rr_saturation_control"]
            ["wide_direct_saturated_groebner_solve_executed"],
        false
    );
    assert_eq!(
        actual["acceptance"]["arbitrary_precision_rr_groebner_solve_executed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["rr_jacobian_determinant_saturation_executed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["rr_parameterization_etale_equivalence_proved"],
        false
    );
    assert_eq!(
        actual["acceptance"]["rr_bad_loci_negligible_or_ramified_fibers_handled"],
        false
    );
    assert_eq!(
        actual["acceptance"]["fixed_cofactor_ppav_external_review_complete"],
        false
    );
    assert_eq!(
        actual["acceptance"]["fixed_cofactor_hyperelliptic_realization_proved"],
        false
    );
    assert_eq!(
        actual["acceptance"]["prescribed_order_t_parity_algebra_audited"],
        true
    );
    assert_eq!(
        actual["acceptance"]["prescribed_order_root_stability_independently_verified"],
        false
    );
    assert_eq!(
        actual["acceptance"]["prescribed_order_external_review_complete"],
        false
    );
    assert_eq!(
        actual["acceptance"]["prescribed_order_hyperelliptic_realization_proved"],
        false
    );
    assert_eq!(
        actual["acceptance"]["double_lp_asymptotic_inversion_executed"],
        false
    );
    assert_eq!(
        actual["acceptance"]["double_lp_rigorization_externally_reviewed"],
        false
    );
    assert_eq!(
        actual["acceptance"]["one_lp_asymptotic_inversion_executed"],
        false
    );
    assert_eq!(
        actual["acceptance"]["one_lp_rigorization_externally_reviewed"],
        false
    );
    assert_eq!(actual["acceptance"]["pairing_transport_executed"], true);
    assert_eq!(
        actual["acceptance"]["fixed_target_field_bsgs_executed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["asymptotic_target_solver_executed"],
        false
    );
    assert_eq!(
        actual["acceptance"]["v4_segre_exponent_ledgers_recomputed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["v4_segre_finite_quotient_algebra_executed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["v4_segre_fixed_source_dlp_executed"],
        true
    );
    assert_eq!(
        actual["acceptance"]["v4_segre_point_quotient_fibres_enumerated"],
        true
    );
    let v4 = &actual["successor_frontier"]["v4_segre_candidate"];
    assert_eq!(v4["schema_version"], 1);
    assert_eq!(
        v4["exponent_ledgers"][0]["complete_target_dlp_q_exponent"],
        serde_json::json!({"numerator": 4, "denominator": 5})
    );
    assert_eq!(
        v4["exponent_ledgers"][0]["q_exponent_gain"],
        serde_json::json!({"numerator": 1, "denominator": 30})
    );
    assert_eq!(
        v4["exponent_ledgers"][1]["complete_target_dlp_q_exponent"],
        serde_json::json!({"numerator": 5, "denominator": 6})
    );
    assert_eq!(
        v4["exponent_ledgers"][1]["q_exponent_gain"],
        serde_json::json!({"numerator": 1, "denominator": 24})
    );
    assert_eq!(
        v4["finite_algebra_fixtures"][0]["branch_and_infinity_normalization_checked"],
        false
    );
    let fixed_v4 = &v4["fixed_source_dlp_and_point_fibre_fixture"];
    assert_eq!(fixed_v4["source_field_size"], 121);
    assert_eq!(fixed_v4["recovered_log"], 2_025);
    assert_eq!(fixed_v4["source_cantor_arithmetic_executed"], true);
    assert_eq!(fixed_v4["source_bsgs_executed"], true);
    assert_eq!(fixed_v4["quotient_point_fibres_enumerated"], true);
    assert_eq!(fixed_v4["transport_support_frobenius_invariant"], true);
    assert_eq!(
        fixed_v4["arbitrary_degree_zero_divisor_transport_implemented"],
        false
    );
    assert_eq!(fixed_v4["target_normalization_executed"], false);
    assert_eq!(fixed_v4["target_jacobian_arithmetic_implemented"], false);
    assert_eq!(fixed_v4["diem_relation_generation_executed"], false);
    assert_eq!(fixed_v4["diem_sparse_linear_algebra_executed"], false);
    assert_eq!(fixed_v4["diem_individual_logarithm_executed"], false);
    for gate in [
        "v4_segre_quotient_transport_implementation_executed",
        "v4_segre_projected_plane_normalization_executed",
        "v4_segre_target_divisor_arithmetic_implemented",
        "v4_segre_exact_target_group_order_computed",
        "v4_segre_diem_relation_generation_executed",
        "v4_segre_diem_sparse_linear_algebra_executed",
        "v4_segre_diem_individual_logarithm_executed",
        "v4_segre_varying_field_target_solver_executed",
        "v4_segre_infinite_near_prime_source_family_proved",
        "v4_segre_fixed_independent_dlp_benchmark_complete",
        "v4_segre_external_novelty_review_complete",
        "v4_segre_acceptance_complete",
    ] {
        assert_eq!(actual["acceptance"][gate], false, "{gate}");
    }
    assert_eq!(actual["acceptance"]["novel_algorithm_established"], false);
    assert_eq!(actual["acceptance"]["goal_complete"], false);
}

#[test]
fn split_prime_probe_reproduces_seeded_genus_three_result() {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR")).join("results/grid-fixtures.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-split-primes-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);
    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("split-primes")
        .arg(manifest)
        .arg(&output)
        .args(["--prime-limit", "2000"])
        .status()
        .unwrap();
    assert!(status.success());

    let probe: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    let records = probe["records"].as_array().unwrap();
    assert_eq!(records.len(), 24);
    let mut maximum_prime = 0;
    let mut seven_one_cases = 0;
    let mut smith_free_cases = 0;
    for record in records {
        let q = record["q"].as_u64().unwrap();
        let subgroup_order = record["subgroup_order"].as_u64().unwrap();
        let branch_cycle_type = record["branch_cycle_type"].as_array().unwrap();
        assert_eq!(
            branch_cycle_type
                .iter()
                .map(|length| length.as_u64().unwrap())
                .sum::<u64>(),
            8
        );
        if branch_cycle_type == &[Value::from(7), Value::from(1)] {
            assert_eq!(record["smith_tractable_matchings"], 0);
            seven_one_cases += 1;
        }
        if record["smith_tractable_matchings"] == 0 {
            smith_free_cases += 1;
        }
        let split = &record["least_simple_split"];
        let prime = split["prime"].as_u64().unwrap();
        maximum_prime = maximum_prime.max(prime);
        assert_ne!(prime, q);
        assert_ne!(subgroup_order % prime, 0);

        let roots = split["roots"].as_array().unwrap();
        assert_eq!(roots.len(), 6);
        assert_eq!(
            roots
                .iter()
                .map(|root| root.as_u64().unwrap())
                .collect::<BTreeSet<_>>()
                .len(),
            6
        );
        let pairs = split["reciprocal_pairs"].as_array().unwrap();
        assert_eq!(pairs.len(), 3);
        for pair in pairs {
            let pair = pair.as_array().unwrap();
            let left = pair[0].as_u64().unwrap();
            let right = pair[1].as_u64().unwrap();
            assert_eq!(
                (u128::from(left) * u128::from(right) % u128::from(prime)) as u64,
                q % prime
            );
        }
        assert_eq!(split["rational_lagrangians"], 8);
        let extension_degree = split["torsion_extension_degree"].as_u64().unwrap();
        assert_eq!((prime - 1) % extension_degree, 0);
    }
    assert_eq!(maximum_prime, 1_697);
    assert_eq!(seven_one_cases, 7);
    assert_eq!(smith_free_cases, 15);
    let first = &records[0];
    assert_eq!(first["case_id"], "g3-q31-tuning-0");
    assert_eq!(first["least_simple_split"]["prime"], 127);
    assert_eq!(first["least_simple_split"]["rational_lagrangians"], 8);
}

#[test]
fn lagrangian_coverage_reproduces_finite_combinatorics_report() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let expected_path = crate_root.join("results/genus3-lagrangian-coverage.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-lagrangian-coverage-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("lagrangian-coverage")
        .arg(&output)
        .args(["--field", "3"])
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    let expected: Value = serde_json::from_slice(&fs::read(expected_path).unwrap()).unwrap();
    assert_eq!(actual, expected);
    assert_eq!(actual["lagrangian_count"], 1_120);
    assert_eq!(actual["ordered_pair_count"], 1_254_400);
    assert_eq!(actual["nonempty_intersection_strata"], 4);
    assert_eq!(
        actual["certificate_scope"],
        "finite_lagrangian_combinatorics_over_f3"
    );
    assert_eq!(
        actual["theorem_inputs_not_computationally_verified"]
            .as_array()
            .unwrap()
            .len(),
        4
    );
    assert_eq!(
        actual["asymptotic_arithmetic_good_source_lower_bound"],
        serde_json::json!({"numerator": 1, "denominator": 8})
    );
    assert_eq!(
        actual["previous_asymptotic_arithmetic_good_fiber_bound"],
        serde_json::json!({"numerator": 1, "denominator": 2_240})
    );
    assert_eq!(actual["arithmetic_good_improvement_factor"], 280);
    assert_eq!(
        actual["previous_asymptotic_smith_separated_fiber_bound"],
        serde_json::json!({"numerator": 1, "denominator": 15_680})
    );
    assert_eq!(actual["smith_separated_improvement_factor"], 280);

    let invalid_output = std::env::temp_dir().join(format!(
        "hyperelliptic-lagrangian-invalid-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&invalid_output);
    let invalid = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("lagrangian-coverage")
        .arg(&invalid_output)
        .args(["--field", "9"])
        .output()
        .unwrap();
    assert!(!invalid.status.success());
    assert!(!invalid_output.exists());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("field must be prime"));
}

#[test]
fn genus_four_hecke_seed_reproduces_exact_igusa_certificate() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let expected_path = crate_root.join("results/genus4-hecke-seed.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-hecke-seed-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-hecke-seed")
        .arg(&output)
        .args(["--field", "11"])
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    let expected: Value = serde_json::from_slice(&fs::read(expected_path).unwrap()).unwrap();
    assert_eq!(actual, expected);
    assert_eq!(
        actual["certificate_scope"],
        "bruin-kulkarni-f11-seed-noncentral-kernel-and-no-elliptic-factor"
    );
    assert_eq!(actual["point"], serde_json::json!([1, 0, 3, 9, 4, 5]));
    assert_eq!(actual["hyperelliptic_forward_polar"], 0);
    assert_eq!(actual["hyperelliptic_reverse_polar"], 0);
    assert_eq!(actual["nonhyperelliptic_forward_polar"], 0);
    assert_eq!(actual["nonhyperelliptic_reverse_polar"], 10);
    assert_eq!(actual["outside_elliptic_locus"], true);
    assert_eq!(
        actual["relative_coordinate_cycle_type"],
        serde_json::json!([3, 1, 1, 1])
    );
    assert_eq!(
        actual["outer_weierstrass_cycle_type"],
        serde_json::json!([3, 3])
    );
    assert_eq!(actual["relative_fixed_two_torsion_class_count"], 1);
    assert_eq!(actual["relative_fixed_nonzero_two_torsion_class_count"], 0);
    assert_eq!(actual["gluing_graph_intersection_order"], 1);
    assert_eq!(actual["gluing_graph_intersection_dimension"], 0);
    assert_eq!(
        actual["geometric_composite_kernel_invariant_factors"],
        serde_json::json!([4, 4, 4, 4])
    );
    assert_eq!(actual["noncentral_kernel_type_verified"], true);
    assert_eq!(actual["affine_jacobian_rank"], 3);
    assert_eq!(actual["hensel_rank_condition_verified"], true);
    assert_eq!(actual["genus_two_points_f11"], 8);
    assert_eq!(actual["genus_two_points_f121"], 118);
    assert_eq!(
        actual["genus_two_weil_polynomial_descending"],
        serde_json::json!([1, -4, 6, -44, 121])
    );
    assert_eq!(
        actual["reconstruction_input_genus_two_jacobian_absolutely_simple"],
        true
    );
    assert_eq!(
        actual["theorem_inputs_not_computationally_verified"]
            .as_array()
            .unwrap()
            .len(),
        6
    );

    let invalid_output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-hecke-invalid-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&invalid_output);
    let invalid = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-hecke-seed")
        .arg(&invalid_output)
        .args(["--field", "13"])
        .output()
        .unwrap();
    assert!(!invalid.status.success());
    assert!(!invalid_output.exists());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("pinned to F_11"));
}

#[test]
fn genus_four_hecke_e2e_reproduces_split_seed_boundary() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let expected_path = crate_root.join("results/genus4-hecke-e2e.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-hecke-e2e-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-hecke-e2e")
        .arg(&output)
        .args(["--field", "11"])
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    let expected: Value = serde_json::from_slice(&fs::read(expected_path).unwrap()).unwrap();
    assert_eq!(actual, expected);
    assert_eq!(actual["recovered_scalars"], serde_json::json!([2, 2]));
    assert_eq!(actual["source_target_constructed_from_scalar"], false);
    assert_eq!(
        actual["exact_split_seed_correspondence_dlp_consistency_verified"],
        true
    );
    for gate in [
        "arbitrary_divisor_transport",
        "target_jacobian_arithmetic",
        "target_index_calculus",
        "exponent_move_demonstrated",
    ] {
        assert_eq!(actual[gate], false);
    }

    let invalid_output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-hecke-e2e-invalid-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&invalid_output);
    let invalid = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-hecke-e2e")
        .arg(&invalid_output)
        .args(["--field", "13"])
        .output()
        .unwrap();
    assert!(!invalid.status.success());
    assert!(!invalid_output.exists());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("pinned to F_11"));
}

#[test]
fn genus_four_frey_kani_certificate_reproduces_exponent_witness() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let expected_path = crate_root.join("results/genus4-frey-kani-certificate.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-frey-kani-certificate-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-frey-kani-certificate")
        .arg(&output)
        .args(["--field", "23"])
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    let expected: Value = serde_json::from_slice(&fs::read(expected_path).unwrap()).unwrap();
    assert_eq!(actual, expected);
    assert_eq!(actual["computed_checks"]["forgetful_differential_rank"], 9);
    assert_eq!(
        actual["derived_claims"]["source_moduli_rank_after_pgl2_quotient"],
        6
    );
    assert_eq!(
        actual["computed_checks"]["source_point_counts_extension_degrees_one_to_four"],
        serde_json::json!([20, 538, 11996, 279770])
    );
    assert_eq!(
        actual["computed_checks"]["common_cover_factorization_verified"],
        true
    );
    assert_eq!(
        actual["computed_checks"]["resolvent_discriminant_identity_verified"],
        true
    );
    assert_eq!(
        actual["computed_checks"]["source_dlp_fixture_verified"],
        true
    );
    assert_eq!(
        actual["derived_claims"]["exponent_reduction"],
        "rigorous randomized expected upper-bound comparison q^(3/2+o(1), direct under known group-structure/model hypotheses) -> q^(4/3+o(1), Diem reflexive plane-quintic target)"
    );
    assert_eq!(
        actual["computed_checks"]["target_monodromy_s4_certified"],
        true
    );
    for gate in [
        "arbitrary_divisor_transport",
        "target_normalization",
        "target_jacobian_arithmetic",
        "target_index_calculus",
        "target_scalar_recovered",
        "exponent_move_demonstrated",
    ] {
        assert_eq!(actual["unimplemented_gates"][gate], false);
    }

    let invalid_output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-frey-kani-invalid-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&invalid_output);
    let invalid = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-frey-kani-certificate")
        .arg(&invalid_output)
        .args(["--field", "29"])
        .output()
        .unwrap();
    assert!(!invalid.status.success());
    assert!(!invalid_output.exists());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("pinned to F_23"));
}

#[test]
fn genus_four_target_normalization_reproduces_transport_certificate() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let expected_path = crate_root.join("results/genus4-target-normalization.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-target-normalization-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-target-normalization")
        .arg(&output)
        .args(["--field", "23"])
        .status()
        .unwrap();
    assert!(status.success());

    let actual_bytes = fs::read(&output).unwrap();
    fs::remove_file(output).unwrap();
    let expected_bytes = fs::read(expected_path).unwrap();
    assert_eq!(actual_bytes, expected_bytes);
    let actual: Value = serde_json::from_slice(&actual_bytes).unwrap();
    assert_eq!(actual["computed_checks"]["affine_z_one_point_count"], 20);
    assert_eq!(actual["computed_checks"]["primitive_image_count"], 17);
    assert_eq!(
        actual["computed_checks"]["primitive_collision_pairs_separated_by_q"],
        3
    );
    assert_eq!(actual["branch_ledger"]["target_genus"], 4);
    assert_eq!(
        actual["normality_proof_ledger"]["target_normalization_proved"],
        true
    );
    assert_eq!(
        actual["normality_proof_ledger"]
            ["primitive_collision_eliminant_factorization_recomputed_in_rust"],
        false
    );
    assert_eq!(
        actual["transport"]["target_places"]
            .as_array()
            .unwrap()
            .len(),
        4
    );
    assert_eq!(actual["transport"]["transported_classes"][0]["degree"], 0);
    assert_eq!(actual["transport"]["transported_classes"][1]["degree"], 0);
    assert_eq!(actual["implementation_gates"]["target_normalization"], true);
    assert_eq!(
        actual["implementation_gates"]["fixture_divisor_transport"],
        true
    );
    for gate in [
        "arbitrary_divisor_transport",
        "target_canonical_model",
        "target_jacobian_arithmetic",
        "target_index_calculus",
        "target_scalar_recovered",
        "exponent_move_demonstrated",
    ] {
        assert_eq!(actual["implementation_gates"][gate], false);
    }

    let invalid_output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-target-normalization-invalid-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&invalid_output);
    let invalid = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-target-normalization")
        .arg(&invalid_output)
        .args(["--field", "29"])
        .output()
        .unwrap();
    assert!(!invalid.status.success());
    assert!(!invalid_output.exists());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("pinned to F_23"));
}

#[test]
fn genus_four_plane_quintic_recomputes_map_integrality_and_lines() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let hint = crate_root.join("results/genus4-plane-quintic-hint.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-plane-quintic-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-plane-quintic")
        .arg(hint)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual["schema_version"], 1);
    assert_eq!(actual["field_prime"], 23);
    assert_eq!(actual["genus"], 4);
    assert_eq!(actual["plane_degree"], 5);
    assert_eq!(
        actual["map"]["quintic_substitution_recomputed_in_rust"],
        true
    );
    assert_eq!(actual["map"]["inverse_t_identity_recomputed_in_rust"], true);
    assert_eq!(actual["map"]["inverse_w_identity_recomputed_in_rust"], true);
    assert_eq!(actual["geometry"]["projective_points_enumerated"], 553);
    assert_eq!(actual["geometry"]["plane_rational_points"], 18);
    assert_eq!(actual["geometry"]["smooth_plane_rational_points"], 16);
    assert_eq!(
        actual["geometry"]["geometric_integrality"]["geometrically_integral"],
        true
    );
    assert_eq!(actual["geometry"]["projective_lines_enumerated"], 553);
    assert_eq!(
        actual["geometry"]["distinct_smooth_fully_split_lines"][0]["line"],
        serde_json::json!([1, 16, 10])
    );
    assert_eq!(actual["geometry"]["unique_diem_split_line_verified"], true);
    assert_eq!(
        actual["geometry"]["line_factor_patterns"]
            .as_array()
            .unwrap()
            .iter()
            .map(|entry| entry["lines"].as_u64().unwrap())
            .sum::<u64>(),
        553
    );
    for gate in [
        "transported_special_places_derived_in_rust",
        "relation_divisors_recomputed_in_rust",
        "target_index_calculus",
        "target_scalar_recovered",
        "exponent_move_demonstrated",
    ] {
        assert_eq!(actual["implementation_gates"][gate], false);
    }
}

#[test]
fn genus_four_plane_bridge_recomputes_both_coordinate_systems() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let hint = crate_root.join("results/genus4-plane-quintic-hint.json");
    let certificate = crate_root.join("results/genus4-plane-relation-certificate.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-plane-bridge-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-plane-bridge")
        .arg(hint)
        .arg(certificate)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual["schema_version"], 1);
    assert_eq!(actual["field_prime"], 23);
    assert_eq!(actual["bridge_determinant"], 10);
    assert_eq!(actual["bridge_inverse_identity_verified"], true);
    assert_eq!(
        actual["common_projective_factor_verified_by_function_field_minors"],
        true
    );
    assert_eq!(
        actual["quintic_coordinate_transform_verified_coefficientwise"],
        true
    );
    assert_eq!(
        actual["relation_reference_line"],
        serde_json::json!([1, 0, 10])
    );
    assert_eq!(actual["fixed_reference_line"], serde_json::json!([8, 5, 3]));
}

#[test]
fn genus_four_plane_bad_places_recompute_residue_maps() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let witness = crate_root.join("results/genus4-plane-place-witnesses.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-plane-bad-places-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-plane-bad-places")
        .arg(witness)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual["schema_version"], 3);
    assert_eq!(actual["field_prime"], 23);
    assert_eq!(actual["exceptional_place_count"], 7);
    assert_eq!(actual["payload_sha256_verified"], true);
    assert_eq!(actual["all_target_equations_recomputed"], true);
    assert_eq!(actual["integral_basis_products_recomputed"], 10);
    assert_eq!(
        actual["supplied_multiplication_table_matches_function_field"],
        true
    );
    assert_eq!(
        actual["all_residue_maps_preserve_recomputed_multiplication"],
        true
    );
    assert_eq!(
        actual["directly_evaluable_integral_basis_images_checked"],
        14
    );
    assert_eq!(actual["p20_rho_minimal_polynomial_recomputed"], true);
    assert_eq!(
        actual["target_function_field_irreducibility_recomputed"],
        true
    );
    assert_eq!(actual["supplied_order_global_maximality_recomputed"], true);
    assert_eq!(
        actual["index_one_overorder_candidates_rejected"]["t+9"],
        12_720
    );
    assert_eq!(
        actual["index_one_overorder_candidates_rejected"]["t+21"],
        12_720
    );
    assert_eq!(actual["exceptional_local_dvr_count"], 7);
    assert_eq!(actual["all_exceptional_localizations_are_dvrs"], true);
    assert_eq!(actual["cotangent_dimensions_over_f23"]["p6"], 1);
    assert_eq!(actual["cotangent_dimensions_over_f23"]["p20"], 2);
    assert_eq!(actual["ramification_indices"]["p6"], 2);
    assert_eq!(actual["ramification_indices"]["p20"], 2);
    assert_eq!(actual["exceptional_fibres_exhausted"], true);
    assert_eq!(actual["maximal_order_basis_derived_in_rust"], false);
    assert_eq!(actual["uniformizer_valuations_recomputed"], true);
    assert_eq!(actual["local_valuations_recomputed"], false);
}

#[test]
fn genus_four_plane_index_calculus_certifies_selected_divisors() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let hint = crate_root.join("results/genus4-plane-quintic-hint.json");
    let certificate = crate_root.join("results/genus4-plane-relation-certificate.json");
    let witness = crate_root.join("results/genus4-plane-place-witnesses.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-plane-index-calculus-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-plane-index-calculus")
        .arg(hint)
        .arg(certificate)
        .arg(witness)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual["schema_version"], 1);
    assert_eq!(actual["field_prime"], 23);
    assert_eq!(actual["subgroup_prime"], 307);
    assert_eq!(actual["source_jacobian_order_recomputed"], 235_776);
    assert_eq!(actual["target_jacobian_order_under_cited_isogeny"], 235_776);
    assert_eq!(actual["subgroup_prime_valuation"], 1);
    assert_eq!(actual["source_generator_exact_order"], 307);
    assert_eq!(actual["source_target_exact_order"], 307);
    assert_eq!(
        actual["source_subgroup_membership_answer_independent"],
        true
    );
    assert_eq!(actual["transport_theorem_hypotheses_fully_audited"], false);
    assert_eq!(actual["selected_relation_count"], 86);
    assert_eq!(actual["selected_prime_count"], 88);
    assert_eq!(actual["claimed_divisor_term_count"], 532);
    assert_eq!(actual["positive_term_count"], 331);
    assert_eq!(actual["negative_term_count"], 201);
    assert_eq!(actual["finite_relation_base_fibre_count"], 483);
    assert_eq!(actual["simple_positive_fibre_count"], 305);
    assert_eq!(actual["multiple_positive_fibre_count"], 16);
    assert_eq!(actual["pole_only_fibre_count"], 156);
    assert_eq!(actual["mixed_fibre_count"], 6);
    assert_eq!(actual["rational_valuations_checked"], 1_720);
    assert_eq!(actual["rational_positive_terms_covered"], 185);
    assert_eq!(actual["rational_negative_terms_covered"], 201);
    assert_eq!(actual["regular_simple_positive_terms_covered"], 144);
    assert_eq!(actual["direct_positive_local_bounds_recomputed"], 330);
    assert_eq!(actual["positive_terms_norm_forced"], 1);
    assert_eq!(actual["p81_mixed_pole_fibre_term_forced"], true);
    assert_eq!(
        actual["index_one_overorder_candidates_rejected_total"],
        63_600
    );
    assert_eq!(actual["exceptional_local_dvr_count"], 7);
    assert_eq!(actual["regular_pole_fibres_exhausted"], true);
    assert_eq!(actual["exceptional_fibres_exhausted"], true);
    assert_eq!(
        actual["unique_unramified_degree_four_infinity_place_verified"],
        true
    );
    assert_eq!(actual["norm_saturation_hypotheses_recomputed"], true);
    assert_eq!(actual["normalization_fibre_allocations_recomputed"], true);
    assert_eq!(actual["local_valuations_recomputed"], true);
    assert_eq!(
        actual["principal_divisors_recomputed_from_curve_equations"],
        true
    );
    assert_eq!(actual["relation_divisors_recomputed_in_rust"], true);
    assert_eq!(actual["transported_place_equations_linked"], true);
    assert_eq!(actual["p20_exceptional_branch_linked"], true);
    assert_eq!(actual["transported_divisor_rows_linked"], true);
    assert_eq!(actual["recovered_scalar"], 42);
    assert_eq!(actual["selected_transcript_scalar_solved"], true);
    assert_eq!(
        actual["transported_certificate_scalar_verified_under_cited_isogeny"],
        true
    );
    assert_eq!(actual["generator_multiple_table_size"], 0);
    assert_eq!(actual["target_coset_table_size"], 0);
    assert_eq!(actual["subgroup_elements_enumerated"], 0);
    assert_eq!(actual["runtime_input_contains_claimed_scalar"], true);
    assert_eq!(actual["claimed_scalar_used_for_solving"], false);
    for gate in [
        "full_target_independent_collector_replayed",
        "selected_subset_proved_target_independent",
        "answer_independent_relation_selection",
        "target_jacobian_arithmetic",
        "target_index_calculus",
        "target_scalar_recovered",
        "exponent_move_demonstrated",
    ] {
        assert_eq!(actual[gate], false);
    }
}

#[test]
fn genus_four_plane_full_collector_replays_answer_free_matrix() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let collector = crate_root.join("results/genus4-plane-relation-collector-full.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-plane-full-collector-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-plane-full-collector-replay")
        .arg(collector)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual["schema_version"], 1);
    assert_eq!(actual["field_prime"], 23);
    assert_eq!(actual["subgroup_prime"], 307);
    assert_eq!(actual["payload_sha256_verified"], true);
    assert_eq!(actual["forbidden_answer_fields_rejected"], true);
    assert_eq!(actual["runtime_input_contains_claimed_scalar"], false);
    assert_eq!(actual["runtime_uses_passagemath"], false);
    assert_eq!(actual["selected_prime_count"], 3_154);
    assert_eq!(actual["selected_relation_count"], 3_955);
    assert_eq!(actual["claimed_divisor_term_count"], 21_959);
    assert_eq!(actual["positive_divisor_term_count"], 14_593);
    assert_eq!(actual["negative_divisor_term_count"], 7_366);
    assert_eq!(actual["reconstructed_line_functions"], 287);
    assert_eq!(actual["reconstructed_conic_functions"], 869);
    assert_eq!(actual["reconstructed_l7p0_functions"], 2_799);
    assert_eq!(actual["full_relation_matrix_rank_recomputed"], 2_589);
    assert_eq!(actual["full_relation_plus_p_rank_recomputed"], 2_590);
    assert_eq!(actual["recovered_scalar"], 42);
    assert_eq!(actual["claimed_scalar_used_for_solving"], false);
    assert_eq!(actual["generator_multiple_table_size"], 0);
    assert_eq!(actual["target_coset_table_size"], 0);
    assert_eq!(actual["subgroup_elements_enumerated"], 0);
    assert_eq!(actual["all_accepted_relation_rows_replayed"], true);
    assert_eq!(actual["answer_free_full_relation_matrix_replayed"], true);
    for gate in [
        "l7p0_rejection_witnesses_replayed",
        "all_candidate_selection_predicates_recomputed",
        "answer_independent_relation_selection_proved",
        "principal_divisors_recomputed_from_curve_equations",
        "full_target_independent_collector_replayed",
        "target_index_calculus",
        "target_scalar_recovered",
        "exponent_move_demonstrated",
    ] {
        assert_eq!(actual[gate], false);
    }
}

#[test]
fn genus_four_plane_full_collector_recomputes_all_rational_valuations() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let hint = crate_root.join("results/genus4-plane-quintic-hint.json");
    let collector = crate_root.join("results/genus4-plane-relation-collector-full.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-plane-full-rational-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-plane-full-rational-valuations")
        .arg(hint)
        .arg(collector)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual["schema_version"], 1);
    assert_eq!(actual["field_prime"], 23);
    assert_eq!(actual["relation_count"], 3_955);
    assert_eq!(actual["rational_place_count"], 20);
    assert_eq!(actual["total_rational_valuations_checked"], 79_100);
    assert_eq!(actual["nonzero_rational_valuations_checked"], 12_266);
    assert_eq!(actual["zero_rational_valuations_checked"], 66_834);
    assert_eq!(actual["positive_rational_terms_checked"], 4_900);
    assert_eq!(actual["negative_rational_terms_checked"], 7_366);
    assert_eq!(
        actual["positive_multiplicity_histogram"],
        serde_json::json!({"1": 4584, "2": 288, "3": 26, "4": 2})
    );
    assert_eq!(
        actual["constant_relation_row_indices"],
        serde_json::json!([2, 1156])
    );
    assert_eq!(actual["plane_model_recomputed"], true);
    assert_eq!(actual["relation_coordinate_bridge_recomputed"], true);
    assert_eq!(actual["reference_line_pullback_exhausted_by_bezout"], true);
    assert_eq!(actual["node_branch_places_distinguished"], true);
    assert_eq!(
        actual["all_rational_valuations_match_claimed_divisors"],
        true
    );
    assert_eq!(
        actual["principal_divisors_recomputed_from_curve_equations"],
        false
    );
    assert_eq!(actual["full_target_independent_collector_replayed"], false);
    assert_eq!(actual["target_index_calculus"], false);
}

#[test]
fn genus_four_plane_full_collector_rechecks_regular_residues_fail_closed() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let collector = crate_root.join("results/genus4-plane-relation-collector-full.json");
    let witness = crate_root.join("results/genus4-plane-place-witnesses.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-plane-full-regular-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-plane-full-regular-residues")
        .arg(collector)
        .arg(witness)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual["schema_version"], 1);
    assert_eq!(actual["field_prime"], 23);
    assert_eq!(actual["subgroup_prime"], 307);
    assert_eq!(actual["selected_relation_count"], 3_955);
    assert_eq!(actual["selected_prime_count"], 3_154);
    assert_eq!(actual["total_base_place_count"], 2_223);
    assert_eq!(actual["regular_prime_count"], 3_146);
    assert_eq!(actual["regular_base_place_count"], 2_218);
    assert_eq!(actual["bad_place_witness_precheck_replayed"], true);
    assert_eq!(actual["supplied_order_global_maximality_recomputed"], true);
    assert_eq!(
        actual["supplied_multiplication_table_matches_function_field"],
        true
    );
    assert_eq!(actual["regular_simple_positive_occurrences_checked"], 9_322);
    assert_eq!(actual["regular_primes_with_simple_check"], 3_129);
    assert_eq!(actual["regular_order_two_occurrences_checked"], 17);
    assert_eq!(actual["exceptional_positive_occurrences_excluded"], 320);
    assert_eq!(actual["residual_pole_positive_occurrences_excluded"], 34);
    assert_eq!(actual["all_regular_simple_lower_bounds_verified"], true);
    assert_eq!(actual["all_regular_order_two_valuations_recomputed"], true);
    for gate in [
        "exceptional_fibre_valuations_recomputed",
        "residual_pole_fibre_valuations_recomputed",
        "all_full_local_valuations_recomputed",
        "principal_divisors_recomputed_from_curve_equations",
        "full_target_independent_collector_replayed",
        "target_index_calculus",
        "target_scalar_recovered",
        "exponent_move_demonstrated",
    ] {
        assert_eq!(actual[gate], false);
    }
}

#[test]
fn genus_four_plane_full_collector_rechecks_exceptional_valuations_exactly() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let collector = crate_root.join("results/genus4-plane-relation-collector-full.json");
    let witness = crate_root.join("results/genus4-plane-place-witnesses.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-plane-full-exceptional-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-plane-full-exceptional-valuations")
        .arg(collector)
        .arg(witness)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual["schema_version"], 1);
    assert_eq!(actual["field_prime"], 23);
    assert_eq!(actual["subgroup_prime"], 307);
    assert_eq!(actual["answer_free_full_collector_precheck_replayed"], true);
    assert_eq!(actual["supplied_order_global_maximality_recomputed"], true);
    assert_eq!(
        actual["p21_residue_field_modulus_coefficients_ascending"],
        serde_json::json!([1, 18, 1])
    );
    assert_eq!(
        actual["p22_witness_residue_field_modulus_coefficients_ascending"],
        serde_json::json!([5, 21, 1])
    );
    assert_eq!(
        actual["p22_rho_minimal_polynomial_coefficients_ascending"],
        serde_json::json!([4, 7, 1])
    );
    assert_eq!(actual["p22_rho_coordinate_change_recomputed"], true);
    assert_eq!(actual["exceptional_distinct_relation_count"], 319);
    assert_eq!(actual["exceptional_occurrence_count"], 320);
    assert_eq!(
        actual["maximal_order_coordinate_conversions_recomputed"],
        3_955
    );
    assert_eq!(actual["exceptional_local_classifications_recomputed"], 320);
    assert_eq!(actual["exceptional_simple_occurrence_count"], 317);
    assert_eq!(actual["exceptional_order_two_occurrence_count"], 3);
    assert_eq!(actual["exact_valuation_one_count"], 317);
    assert_eq!(actual["exact_valuation_two_count"], 3);
    assert_eq!(
        actual["p21_order_two_row_indices"],
        serde_json::json!([2529])
    );
    assert_eq!(
        actual["p22_order_two_row_indices"],
        serde_json::json!([1068, 2063])
    );
    assert_eq!(actual["all_coordinate_denominators_are_local_units"], true);
    assert_eq!(actual["all_exceptional_localizations_are_dvrs"], true);
    assert_eq!(
        actual["all_full_exceptional_positive_occurrences_exhausted"],
        true
    );
    assert_eq!(actual["all_simple_occurrences_in_m_not_m2"], true);
    assert_eq!(actual["all_order_two_occurrences_in_m2_not_m3"], true);
    assert_eq!(
        actual["all_exceptional_claimed_valuations_recomputed"],
        true
    );
    for gate in [
        "norm_saturation_uses_exact_valuations",
        "all_full_local_valuations_recomputed",
        "principal_divisors_recomputed_from_curve_equations",
        "full_target_independent_collector_replayed",
        "target_index_calculus",
        "target_scalar_recovered",
        "exponent_move_demonstrated",
    ] {
        assert_eq!(actual[gate], false);
    }
}

#[test]
fn genus_four_plane_full_collector_audits_pole_support_fail_closed() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let hint = crate_root.join("results/genus4-plane-quintic-hint.json");
    let collector = crate_root.join("results/genus4-plane-relation-collector-full.json");
    let witness = crate_root.join("results/genus4-plane-place-witnesses.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-plane-full-poles-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-plane-full-pole-saturation")
        .arg(hint)
        .arg(collector)
        .arg(witness)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual["schema_version"], 1);
    assert_eq!(actual["field_prime"], 23);
    assert_eq!(actual["selected_relation_count"], 3_955);
    assert_eq!(actual["claimed_negative_term_count"], 7_366);
    assert_eq!(actual["family_basis_function_count"], 13);
    assert_eq!(actual["family_spanning_relation_count"], 3_955);
    assert_eq!(actual["family_bases_span_all_relation_functions"], true);
    assert_eq!(actual["family_basis_norms_recomputed"], 13);
    assert_eq!(actual["family_basis_residual_valuation_count"], 39);
    assert_eq!(actual["residual_positive_term_count"], 34);
    assert_eq!(actual["residual_positive_row_count"], 34);
    assert_eq!(actual["targeted_residual_row_norms_recomputed"], 34);
    assert_eq!(actual["targeted_residual_fibre_equations_recomputed"], 102);
    assert_eq!(
        actual["targeted_residual_norm_pushforwards_match_claimed_rows"],
        true
    );
    assert_eq!(
        actual["residual_pole_place_ids"],
        serde_json::json!({"t": "p288", "t+11": "p20", "t+12": "p281"})
    );
    assert_eq!(actual["reference_line_pullback_recomputed"], true);
    assert_eq!(
        actual["family_pole_caps_recomputed_from_local_geometry"],
        true
    );
    assert_eq!(actual["full_rational_negative_valuations_recomputed"], true);
    assert_eq!(
        actual["family_basis_residual_integrality_composed_with_rational_report"],
        true
    );
    assert_eq!(actual["regular_fibre_factorization_report_composed"], true);
    assert_eq!(actual["residual_positive_valuations_recomputed"], true);
    assert_eq!(actual["pole_valuations_recomputed"], true);
    assert_eq!(
        actual["principal_divisors_recomputed_from_curve_equations"],
        false
    );
}

#[test]
#[ignore = "full accepted-divisor replay takes about ten minutes; covered by the library audit"]
fn genus_four_plane_full_divisor_audit_recovers_accepted_transcript_dlp() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let hint = crate_root.join("results/genus4-plane-quintic-hint.json");
    let collector = crate_root.join("results/genus4-plane-relation-collector-full.json");
    let witness = crate_root.join("results/genus4-plane-place-witnesses.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-plane-full-divisors-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-plane-full-divisor-audit")
        .arg(hint)
        .arg(collector)
        .arg(witness)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual["schema_version"], 1);
    assert_eq!(actual["field_prime"], 23);
    assert_eq!(actual["subgroup_prime"], 307);
    assert_eq!(actual["selected_relation_count"], 3_955);
    assert_eq!(actual["selected_prime_count"], 3_154);
    assert_eq!(actual["serialized_divisor_term_count"], 21_959);
    assert_eq!(
        actual["term_partition_category_counts"],
        serde_json::json!({
            "exceptional": 320,
            "rational": 12_266,
            "regular": 9_339,
            "residual": 34
        })
    );
    assert_eq!(
        actual["all_serialized_terms_partitioned_exactly_once"],
        true
    );
    assert_eq!(
        actual["all_negative_valuations_exact_and_no_hidden_poles"],
        true
    );
    assert_eq!(actual["all_full_local_valuations_recomputed"], true);
    assert_eq!(
        actual["principal_divisors_recomputed_from_curve_equations"],
        true
    );
    assert_eq!(actual["recovered_scalar"], 42);
    assert_eq!(actual["claimed_scalar_used_for_solving"], false);
    assert_eq!(actual["subgroup_elements_enumerated"], 0);
    assert_eq!(
        actual["accepted_transcript_dlp_recovered_without_answer_or_enumeration"],
        true
    );
    for gate in [
        "l7p0_rejection_witnesses_replayed",
        "all_candidate_selection_predicates_recomputed",
        "answer_independent_relation_selection_proved",
        "full_target_independent_collector_replayed",
        "target_index_calculus",
        "target_scalar_recovered",
        "exponent_move_demonstrated",
    ] {
        assert_eq!(actual[gate], false);
    }
}

#[test]
#[ignore = "full 11,001-record replay takes several minutes; covered by the library audit"]
fn genus_four_plane_rejection_witnesses_replay_every_discarded_candidate() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let collector = crate_root.join("results/genus4-plane-relation-collector-full.json");
    let witness = crate_root.join("results/genus4-plane-rejection-witnesses.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-plane-rejections-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-plane-rejection-witnesses")
        .arg(collector)
        .arg(witness)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual["schema_version"], 1);
    assert_eq!(actual["field_prime"], 23);
    assert_eq!(actual["factor_base_max_degree"], 3);
    assert_eq!(actual["accepted_candidate_count"], 3_955);
    assert_eq!(actual["rejected_candidate_count"], 11_001);
    assert_eq!(actual["complete_candidate_count"], 14_956);
    assert_eq!(actual["serialized_witness_place_id_count"], 10_193);
    assert_eq!(actual["finite_witness_place_count"], 10_192);
    assert_eq!(actual["infinity_witness_place_count"], 1);
    assert_eq!(actual["inert_quartic_witness_place_count"], 6);
    assert_eq!(actual["rejection_residue_vanishing_checks"], 11_000);
    assert_eq!(actual["infinity_rejection_valuation_checks"], 1);
    assert_eq!(actual["mandatory_conic_containment_checks"], 1_683);
    assert_eq!(
        actual["conic_evaluation_kernel_dimensions"],
        serde_json::json!({
            "conic_through_ZO_line_cubic_over_split_reference_squared": 3,
            "conic_through_ZP_over_split_reference_squared": 2,
            "conic_through_ZQ1_line_cubic_over_split_reference_squared": 3,
            "conic_through_ZQ2_line_cubic_over_split_reference_squared": 3
        })
    );
    for gate in [
        "payload_sha256_verified",
        "linked_collector_file_sha256_verified",
        "linked_collector_payload_sha256_verified",
        "forbidden_answer_fields_rejected",
        "accepted_rejected_partition_disjoint",
        "candidate_universe_complete",
        "complete_conic_candidate_spaces_recomputed",
        "witness_place_ids_follow_first_record_order",
        "unique_degree_four_infinity_recomputed",
        "all_rejected_candidate_predicates_recomputed",
        "answer_independent_rejection_selection_proved",
    ] {
        assert_eq!(actual[gate], true);
    }
    for gate in [
        "runtime_uses_passagemath",
        "linked_collector_matrix_solve_invoked",
        "literal_scalar_assertions_consulted",
        "serialized_multiplicities_recomputed_exactly",
        "accepted_candidate_predicates_recomputed",
        "complete_answer_independent_relation_selection_proved",
        "principal_divisors_recomputed_from_curve_equations",
        "target_index_calculus",
        "target_scalar_recovered",
        "exponent_move_demonstrated",
    ] {
        assert_eq!(actual[gate], false);
    }
}

#[test]
#[ignore = "full accepted-divisor and rejection composition takes several minutes"]
fn genus_four_plane_oracle_free_e2e_recovers_transported_dlp() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let hint = crate_root.join("results/genus4-plane-quintic-hint.json");
    let collector = crate_root.join("results/genus4-plane-relation-collector-full.json");
    let bad = crate_root.join("results/genus4-plane-place-witnesses.json");
    let rejections = crate_root.join("results/genus4-plane-rejection-witnesses.json");
    let expected = crate_root.join("results/genus4-plane-oracle-free-e2e.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-plane-oracle-free-e2e-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-plane-oracle-free-e2e")
        .arg(hint)
        .arg(collector)
        .arg(bad)
        .arg(rejections)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual_bytes = fs::read(&output).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual_bytes, fs::read(expected).unwrap());
    let actual: Value = serde_json::from_slice(&actual_bytes).unwrap();
    assert_eq!(actual["complete_candidate_count"], 14_956);
    assert_eq!(actual["all_accepted_principal_divisors_recomputed"], true);
    assert_eq!(actual["answer_independent_relation_selection_proved"], true);
    assert_eq!(actual["correspondence_degree"], 16);
    assert_eq!(actual["target_jacobian_order"], 235_776);
    assert_eq!(actual["recovered_scalar"], 42);
    assert_eq!(
        actual["literal_expected_scalar_compared_in_e2e_path"],
        false
    );
    assert_eq!(actual["subgroup_or_coset_elements_enumerated"], 0);
    assert_eq!(actual["fixed_target_index_calculus"], true);
    assert_eq!(actual["target_scalar_recovered"], true);
    assert_eq!(actual["exponent_move_demonstrated"], false);
}

#[test]
fn genus_four_plane_relation_replay_recovers_scalar_without_subgroup_tables() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let certificate = crate_root.join("results/genus4-plane-relation-certificate.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-plane-relation-replay-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-plane-relation-replay")
        .arg(certificate)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual["schema_version"], 3);
    assert_eq!(actual["field_prime"], 23);
    assert_eq!(actual["subgroup_prime"], 307);
    assert_eq!(actual["recovered_scalar"], 42);
    assert_eq!(actual["selected_relation_count"], 86);
    assert_eq!(actual["selected_prime_count"], 88);
    assert_eq!(actual["payload_sha256_verified"], true);
    assert_eq!(actual["forbidden_oracle_payload_keys_rejected"], true);
    assert_eq!(
        actual["selected_functions_reconstructed_from_declared_geometry"],
        true
    );
    assert_eq!(
        actual["selected_dependency_rechecked_coefficientwise"],
        true
    );
    assert_eq!(actual["runtime_uses_passagemath"], false);
    assert_eq!(actual["runtime_input_contains_claimed_scalar"], true);
    assert_eq!(actual["claimed_scalar_used_for_solving"], false);
    assert_eq!(actual["selected_relation_matrix_rank_recomputed"], 86);
    assert_eq!(actual["selected_relation_plus_p_rank_recomputed"], 87);
    assert_eq!(actual["relation_norm_pushforwards_recomputed"], true);
    assert_eq!(actual["relation_norm_infinity_valuations_recomputed"], true);
    assert_eq!(actual["normalization_fiber_allocations_recomputed"], false);
    assert_eq!(actual["generator_multiple_table_size"], 0);
    assert_eq!(actual["target_coset_table_size"], 0);
    assert_eq!(actual["subgroup_elements_enumerated"], 0);
    for gate in [
        "principal_divisors_recomputed_from_curve_equations",
        "full_target_independent_collector_replayed",
        "selected_subset_proved_target_independent",
        "relation_divisors_recomputed_in_rust",
        "target_index_calculus",
        "target_scalar_recovered",
        "exponent_move_demonstrated",
    ] {
        assert_eq!(actual[gate], false);
    }
}

#[test]
fn target_side_artifacts_retain_their_claim_boundaries() {
    fn contains_object_key(value: &Value, key: &str) -> bool {
        match value {
            Value::Object(map) => {
                map.contains_key(key) || map.values().any(|value| contains_object_key(value, key))
            }
            Value::Array(values) => values.iter().any(|value| contains_object_key(value, key)),
            _ => false,
        }
    }

    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let core_fixture: Value = serde_json::from_slice(
        &fs::read(crate_root.join("results/genus4-frey-kani-target-km-oracle.json")).unwrap(),
    )
    .unwrap();
    let factor_base_fixture: Value = serde_json::from_slice(
        &fs::read(crate_root.join("results/genus4-frey-kani-target-factor-base-oracle.json"))
            .unwrap(),
    )
    .unwrap();
    for fixture in [&core_fixture, &factor_base_fixture] {
        assert!(!contains_object_key(fixture, "expected_scalar"));
        assert!(!contains_object_key(fixture, "source_divisors"));
        assert!(!contains_object_key(fixture, "discrete_log"));
    }
    assert_eq!(
        factor_base_fixture["factor_base"]["contains_discrete_logs"],
        false
    );

    let dlp: Value = serde_json::from_slice(
        &fs::read(crate_root.join("results/genus4-frey-kani-target-dlp.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(dlp["recovered_scalar"], 42);
    assert_eq!(dlp["recovered_relation_verified"], true);
    assert_eq!(dlp["target_jacobian_arithmetic"], true);
    assert_eq!(dlp["target_scalar_recovered"], true);
    assert_eq!(
        dlp["class_constraints_geometrically_rederived_in_rust"],
        false
    );
    assert_eq!(dlp["oracle_place_class_matrices_accepted_as_input"], true);
    assert_eq!(dlp["target_index_calculus"], false);
    assert_eq!(dlp["exponent_move_demonstrated"], false);

    let relations: Value = serde_json::from_slice(
        &fs::read(crate_root.join("results/genus4-frey-kani-target-relations.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(relations["recovered_scalar"], 42);
    assert_eq!(relations["recovered_relation_verified"], true);
    assert_eq!(relations["certificate_sha256_integrity_verified"], true);
    assert_eq!(
        relations["factor_base_constraints_geometrically_rederived_in_rust"],
        false
    );
    assert_eq!(
        relations["finite_target_relation_pipeline_demonstrated"],
        true
    );
    assert_eq!(relations["target_index_calculus"], false);
    assert_eq!(
        relations["asymptotic_nonplanar_relation_model_implemented"],
        false
    );
    assert_eq!(relations["exponent_move_demonstrated"], false);
    assert_eq!(relations["generator_multiple_table_size"], 307);
    assert_eq!(relations["target_coset_table_size"], 307);
    assert_eq!(relations["generator_table_searched_for_target"], false);
    assert_eq!(
        relations["relation_generation_uses_exhaustive_subgroup_tables"],
        true
    );
    assert_eq!(relations["relation_transcript_serialized"], true);
    let projected_indices = relations["projected_factor_base_input_indices"]
        .as_array()
        .unwrap();
    assert_eq!(
        projected_indices.len() as u64,
        relations["projected_factor_base_size"].as_u64().unwrap()
    );
    assert!(projected_indices.iter().all(
        |index| index.as_u64().unwrap() < relations["input_factor_base_size"].as_u64().unwrap()
    ));
    let rows = relations["verified_relation_rows"].as_array().unwrap();
    assert_eq!(
        rows.len() as u64,
        relations["verified_relations"].as_u64().unwrap()
    );
    assert_eq!(
        rows.iter()
            .filter(|row| row["target_coefficient"] != 0)
            .count() as u64,
        relations["verified_relations_involving_target"]
            .as_u64()
            .unwrap()
    );
    assert!(rows.iter().all(|row| row["factors"]
        .as_object()
        .unwrap()
        .keys()
        .all(|column| column.parse::<u64>().unwrap()
            < relations["projected_factor_base_size"].as_u64().unwrap())));
}

#[test]
fn target_cli_rejects_byte_tampering_before_arithmetic() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let core = crate_root.join("results/genus4-frey-kani-target-km-oracle.json");
    let factor_base = crate_root.join("results/genus4-frey-kani-target-factor-base-oracle.json");
    let tampered_core = std::env::temp_dir().join(format!(
        "hyperelliptic-target-core-tampered-{}.json",
        std::process::id()
    ));
    let tampered_factor = std::env::temp_dir().join(format!(
        "hyperelliptic-target-factor-tampered-{}.json",
        std::process::id()
    ));
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-target-tampered-output-{}.json",
        std::process::id()
    ));
    let mut core_bytes = fs::read(&core).unwrap();
    core_bytes.push(b'\n');
    fs::write(&tampered_core, core_bytes).unwrap();
    let mut factor_bytes = fs::read(&factor_base).unwrap();
    factor_bytes.push(b'\n');
    fs::write(&tampered_factor, factor_bytes).unwrap();
    let _ = fs::remove_file(&output);

    let core_result = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-target-dlp")
        .arg(&tampered_core)
        .arg(&output)
        .output()
        .unwrap();
    assert!(!core_result.status.success());
    assert!(String::from_utf8_lossy(&core_result.stderr).contains("SHA-256"));
    assert!(!output.exists());

    let factor_result = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-target-relations")
        .arg(&core)
        .arg(&tampered_factor)
        .arg(&output)
        .output()
        .unwrap();
    assert!(!factor_result.status.success());
    assert!(String::from_utf8_lossy(&factor_result.stderr).contains("SHA-256"));
    assert!(!output.exists());

    fs::remove_file(tampered_core).unwrap();
    fs::remove_file(tampered_factor).unwrap();
}

#[test]
#[ignore = "full target KM verification takes about 80 seconds in release mode"]
fn genus_four_target_dlp_reproduces_km_certificate() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fixture = crate_root.join("results/genus4-frey-kani-target-km-oracle.json");
    let expected = crate_root.join("results/genus4-frey-kani-target-dlp.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-target-dlp-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-target-dlp")
        .arg(fixture)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual_bytes = fs::read(&output).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual_bytes, fs::read(expected).unwrap());
}

#[test]
#[ignore = "full sparse target relation reproduction takes several minutes in release mode"]
fn genus_four_target_relations_reproduce_certificate() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fixture = crate_root.join("results/genus4-frey-kani-target-km-oracle.json");
    let factor_base = crate_root.join("results/genus4-frey-kani-target-factor-base-oracle.json");
    let expected = crate_root.join("results/genus4-frey-kani-target-relations.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-target-relations-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-target-relations")
        .arg(fixture)
        .arg(factor_base)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual_bytes = fs::read(&output).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual_bytes, fs::read(expected).unwrap());
}

#[test]
fn frey_kani_significance_reproduces_exact_exponent_measurements() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let expected_path = crate_root.join("results/frey-kani-exponent-significance.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-frey-kani-significance-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("frey-kani-significance")
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual_bytes = fs::read(&output).unwrap();
    fs::remove_file(output).unwrap();
    let expected_bytes = fs::read(expected_path).unwrap();
    assert_eq!(actual_bytes, expected_bytes);
    let actual: Value = serde_json::from_slice(&actual_bytes).unwrap();
    let expected: Value = serde_json::from_slice(&expected_bytes).unwrap();
    assert_eq!(actual, expected);
    assert_eq!(actual["version"], 4);
    assert_eq!(actual["runtime_measured"], false);
    assert_eq!(actual["asymptotic_target_solver_implemented"], false);
    assert_eq!(actual["calculation_identities_verified"], true);
    assert_eq!(actual["direct_bound_rigorous_randomized_expected"], true);
    assert_eq!(
        actual["direct_bound_requires_cyclic_or_known_group_structure"],
        true
    );
    assert_eq!(
        actual["genus_four_diem_bound_rigorous_randomized_expected"],
        true
    );
    assert_eq!(
        actual["genus_four_diem_reflexivity_characteristic_threshold"],
        5
    );
    assert_eq!(actual["oyono_theriault_bound_status_audited"], false);
    assert_eq!(actual["oyono_theriault_epsilon_quantifier_audited"], false);
    assert_eq!(
        actual["higher_genus_strict_gap_conditional_on_oyono_epsilon_quantifier"],
        true
    );
    assert_eq!(actual["genera"].as_array().unwrap().len(), 3);

    let genus_four = &actual["genera"][0];
    assert_eq!(genus_four["genus"], 4);
    assert_eq!(genus_four["fixed_kernel_degree"], 16);
    assert_eq!(
        genus_four["limiting_exponent_gap"],
        serde_json::json!({"numerator": 1, "denominator": 6})
    );
    assert_eq!(
        genus_four["strict_exponent_gap"],
        serde_json::json!({"numerator": 1, "denominator": 12})
    );
    assert_eq!(
        genus_four["field_size_projections"][3]["limiting_saved_work_bits"],
        serde_json::json!({"numerator": 128, "denominator": 3})
    );
    assert_eq!(
        genus_four["field_size_projections"][3]["strict_saved_work_bits"],
        serde_json::json!({"numerator": 64, "denominator": 3})
    );

    let invalid_output = std::env::temp_dir().join(format!(
        "hyperelliptic-frey-kani-significance-invalid-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&invalid_output);
    let invalid = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("frey-kani-significance")
        .arg(&invalid_output)
        .args(["--field-bits", "128,64"])
        .output()
        .unwrap();
    assert!(!invalid.status.success());
    assert!(!invalid_output.exists());
    assert!(String::from_utf8_lossy(&invalid.stderr)
        .contains("field-bit samples must be strictly increasing"));
}

#[test]
fn genus4_asymptotic_theorem_reproduces_restricted_family_ledger() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let frey = crate_root.join("results/genus4-frey-kani-certificate.json");
    let plane = crate_root.join("results/genus4-plane-quintic-verification.json");
    let e2e = crate_root.join("results/genus4-plane-oracle-free-e2e.json");
    let expected = crate_root.join("results/genus4-asymptotic-theorem.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-asymptotic-theorem-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-asymptotic-theorem")
        .arg(frey)
        .arg(plane)
        .arg(e2e)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual_bytes = fs::read(&output).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual_bytes, fs::read(expected).unwrap());
    let actual: Value = serde_json::from_slice(&actual_bytes).unwrap();
    assert_eq!(actual["asymptotic_reduction_theorem_established"], true);
    assert_eq!(actual["theorem_is_restricted_to_witnessed_family"], true);
    assert_eq!(actual["family"]["source_family_dimension"], 6);
    assert_eq!(actual["family"]["codimension"], 1);
    assert_eq!(actual["family"]["positive_density"], false);
    assert_eq!(actual["family"]["generic_hyperelliptic_attack"], false);
    assert_eq!(actual["transport"]["incidence_identity_verified"], true);
    assert_eq!(actual["transport"]["rosati_composition_derived"], true);
    assert_eq!(
        actual["complexity"]["target_total_expected_time_exponent"],
        serde_json::json!({"numerator": 4, "denominator": 3})
    );
    assert_eq!(
        actual["complexity"]["exponent_reduction"],
        serde_json::json!({"numerator": 1, "denominator": 6})
    );
    assert_eq!(
        actual["implementation"]["asymptotic_target_solver_implemented"],
        false
    );
    assert_eq!(
        actual["implementation"]["exponent_move_demonstrated"],
        false
    );
    assert_eq!(
        actual["implementation"]["exponent_move_implemented_end_to_end"],
        false
    );
    assert_eq!(actual["novelty_externally_reviewed"], false);
}

#[test]
fn genus4_qlinear_control_reproduces_classical_decomposition_ledger() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let expected = crate_root.join("results/genus4-qlinear-control.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-qlinear-control-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-qlinear-control")
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual_bytes = fs::read(&output).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(actual_bytes, fs::read(expected).unwrap());
    let actual: Value = serde_json::from_slice(&actual_bytes).unwrap();
    assert_eq!(actual["qlinear_upper_bound_theorem_established"], true);
    assert_eq!(
        actual["theorem_is_restricted_to_extra_involution_family"],
        true
    );
    assert_eq!(actual["mechanism_is_classical_decomposition"], true);
    assert_eq!(actual["novel_algorithmic_breakthrough"], false);
    assert_eq!(actual["family"]["source_family_dimension"], 4);
    assert_eq!(actual["family"]["codimension"], 3);
    assert_eq!(actual["family"]["positive_density"], false);
    assert_eq!(actual["transport"]["transport_degree"], 16);
    assert_eq!(actual["transport"]["odd_prime_subgroups_inject"], true);
    assert_eq!(
        actual["complexity"]["total_expected_time_exponent"],
        serde_json::json!({"numerator": 1, "denominator": 1})
    );
    assert_eq!(
        actual["complexity"]["standard_genus_four_direct_exponent_is_heuristic"],
        true
    );
    assert_eq!(
        actual["complexity"]["direct_source_pollard_rho_exponent_on_this_family"],
        serde_json::json!({"numerator": 1, "denominator": 1})
    );
    assert_eq!(
        actual["complexity"]["projection_improves_exponent_over_direct_source_pollard_rho"],
        false
    );
    assert_eq!(
        actual["complexity"]["full_dimension_order_q4_prime_subgroup_possible"],
        false
    );
    assert_eq!(
        actual["implementation"]["generic_genus_two_jacobian_arithmetic_available_in_crate"],
        true
    );
    assert_eq!(
        actual["implementation"]["pollard_rho_available_in_crate"],
        true
    );
    assert_eq!(actual["implementation"]["fixed_member_field_prime"], 11);
    assert_eq!(actual["implementation"]["fixed_member_subgroup_order"], 5);
    assert_eq!(actual["implementation"]["fixed_member_recovered_scalar"], 2);
    assert_eq!(
        actual["implementation"]["fixed_member_source_classes_independently_specified"],
        true
    );
    assert_eq!(
        actual["implementation"]["fixed_member_quotient_maps_verified"],
        true
    );
    assert_eq!(
        actual["implementation"]["fixed_member_projection_and_rho_e2e_verified"],
        true
    );
    assert_eq!(
        actual["implementation"]["arbitrary_source_divisor_transport_implemented"],
        false
    );
    assert_eq!(
        actual["implementation"]["generic_family_qlinear_e2e_implemented"],
        false
    );
    assert_eq!(
        actual["implementation"]["qlinear_algorithm_implemented_end_to_end"],
        false
    );
}

#[test]
fn genus4_triple_prym_seed_reproduces_fail_closed_candidate_evidence() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let expected = crate_root.join("results/genus4-triple-prym-seed.json");
    let expected_sidecar =
        fs::read_to_string(crate_root.join("results/genus4-triple-prym-seed.json.sha256")).unwrap();
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-triple-prym-seed-{}.json",
        std::process::id()
    ));
    let sidecar = PathBuf::from(format!("{}.sha256", output.display()));
    let _ = fs::remove_file(&output);
    let _ = fs::remove_file(&sidecar);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-triple-prym-seed")
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual_bytes = fs::read(&output).unwrap();
    let actual_sidecar = fs::read_to_string(&sidecar).unwrap();
    fs::remove_file(output).unwrap();
    fs::remove_file(sidecar).unwrap();
    assert_eq!(actual_bytes, fs::read(expected).unwrap());
    assert_eq!(
        actual_sidecar.split_whitespace().next(),
        expected_sidecar.split_whitespace().next()
    );

    let actual: Value = serde_json::from_slice(&actual_bytes).unwrap();
    assert_eq!(actual["models"]["base_field"], 7);
    assert_eq!(
        actual["order_three_seed"]["divisor_class_exact_order_three"],
        true
    );
    assert_eq!(
        actual["polarization"]["principal_quotient_exists_over_f7"],
        true
    );
    assert_eq!(
        actual["frobenius"]["genus_four_factorization_verified"],
        true
    );
    assert_eq!(
        actual["frobenius"]["absolute_simplicity_certificate_verified"],
        true
    );
    assert_eq!(
        actual["claims"]["principalized_prym_identified_with_displayed_picard_jacobian"],
        false
    );
    assert_eq!(
        actual["claims"]["explicit_prym_to_picard_correspondence_constructed"],
        false
    );
    assert_eq!(
        actual["claims"]["asymptotic_qlinear_theorem_established"],
        false
    );
    assert_eq!(
        actual["claims"]["exponent_level_breakthrough_established"],
        false
    );
    assert_eq!(actual["claims"]["novelty_established"], false);
}

#[test]
fn quadratic_descent_probe_reproduces_exact_round_trip() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let expected_path = crate_root.join("results/genus3-quadratic-descent.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-descent-probe-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);
    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("descent-probe")
        .arg(&output)
        .args(["--field", "31", "--seed", "20261126"])
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    let expected: Value = serde_json::from_slice(&fs::read(expected_path).unwrap()).unwrap();
    assert_eq!(actual, expected);
    assert!(actual["extension_coefficients_before"].as_u64().unwrap() > 0);
    assert_eq!(
        actual["descended_coefficients"].as_array().unwrap().len(),
        15
    );
    for check in [
        "normalized_cocycle_verified",
        "matrix_hilbert_90_verified",
        "quartic_equivariance_verified",
        "descended_over_base_field",
        "projective_round_trip_verified",
    ] {
        assert_eq!(actual[check], true);
    }
}

#[test]
fn tian_verifier_reproduces_the_published_f257_certificate() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fixture = crate_root.join("results/tian-f257-fibers.json");
    let expected_path = crate_root.join("results/tian-f257-report.json");
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-tian-f257-report-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&output);

    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("tian-verify")
        .arg(fixture)
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());

    let actual: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    let expected: Value = serde_json::from_slice(&fs::read(expected_path).unwrap()).unwrap();
    assert_eq!(actual, expected);
    assert_eq!(
        actual["certification_scope"],
        "published-rational-source-map-on-two-fibers-not-projective-graph"
    );
    assert_eq!(actual["published_source_map_fibers_certified"], true);
    assert_eq!(actual["global_source_map_identity_certified"], false);
    assert_eq!(actual["projective_graph_certified"], false);
    assert_eq!(
        actual["fibers"][0]["source_map_coordinates"],
        serde_json::json!([18, 77, 167, 156, 61, 125])
    );
    assert_eq!(
        actual["fibers"][1]["source_map_coordinates"],
        serde_json::json!([167, 59, 150, 198, 231, 65])
    );
    assert!(actual["fibers"]
        .as_array()
        .unwrap()
        .iter()
        .all(|fiber| fiber["published_association_frobenius_action"] == "plus"));
}

#[test]
fn tian_verifier_rejects_a_corrupted_published_fiber() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fixture_path = crate_root.join("results/tian-f257-fibers.json");
    let mut fixture: Value = serde_json::from_slice(&fs::read(fixture_path).unwrap()).unwrap();
    fixture["fibers"][0]["rur"]["y"][0] = Value::from(164);

    let input = std::env::temp_dir().join(format!(
        "hyperelliptic-tian-f257-corrupt-{}.json",
        std::process::id()
    ));
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-tian-f257-corrupt-report-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&input);
    let _ = fs::remove_file(&output);
    fs::write(&input, serde_json::to_vec_pretty(&fixture).unwrap()).unwrap();

    let result = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("tian-verify")
        .arg(&input)
        .arg(&output)
        .output()
        .unwrap();
    fs::remove_file(input).unwrap();
    assert!(!result.status.success());
    assert!(!output.exists());
    assert!(String::from_utf8_lossy(&result.stderr)
        .contains("does not match the embedded published Tian fixture"));
}

#[test]
fn tian_verifier_rejects_source_map_coefficient_tampering() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fixture_path = crate_root.join("results/tian-f257-fibers.json");
    let mut fixture: Value = serde_json::from_slice(&fs::read(fixture_path).unwrap()).unwrap();
    fixture["source_map"]["coordinates"][0]["constant_in_y"][0] = Value::from(64);

    let input = std::env::temp_dir().join(format!(
        "hyperelliptic-tian-f257-map-corrupt-{}.json",
        std::process::id()
    ));
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-tian-f257-map-corrupt-report-{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&input);
    let _ = fs::remove_file(&output);
    fs::write(&input, serde_json::to_vec_pretty(&fixture).unwrap()).unwrap();

    let result = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("tian-verify")
        .arg(&input)
        .arg(&output)
        .output()
        .unwrap();
    fs::remove_file(input).unwrap();
    assert!(!result.status.success());
    assert!(!output.exists());
    assert!(String::from_utf8_lossy(&result.stderr)
        .contains("does not match the embedded published Tian fixture"));
}

#[test]
fn genus4_recognizer_seed_command_recognises_the_certificate() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let output = std::env::temp_dir().join(format!(
        "hyperelliptic-genus4-recognizer-seed-{}.json",
        std::process::id()
    ));
    let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("genus4-recognizer-seed")
        .arg(crate_root.join("results/genus4-frey-kani-certificate.json"))
        .arg(&output)
        .status()
        .unwrap();
    assert!(status.success());
    let report: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
    fs::remove_file(output).unwrap();
    assert_eq!(report["verified"], true);
    assert_eq!(report["n_good_pencils"], 2);
    assert_eq!(report["certificate_passes_s4_and_twist_c5"], true);
    assert_eq!(report["second_witness_passes_s4_on_twist_c1_only"], true);
}

#[test]
fn genus4_recognizer_replay_fails_closed_on_a_tampered_reference() {
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let reference = crate_root.join("results/leads-20261130b/recognizer-q23.json");
    let run = |report: &Path| {
        let output = std::env::temp_dir().join(format!(
            "hyperelliptic-genus4-recognizer-replay-{}-{}.json",
            std::process::id(),
            report.file_name().unwrap().to_string_lossy()
        ));
        let status = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
            .args(["genus4-recognizer-replay"])
            .arg(report)
            .arg(&output)
            .args(["--mode", "random-b", "--lo", "0", "--hi", "40"])
            .status()
            .unwrap();
        let parsed: Value = serde_json::from_slice(&fs::read(&output).unwrap()).unwrap();
        fs::remove_file(output).unwrap();
        (status.success(), parsed)
    };

    let (ok, report) = run(&reference);
    assert!(ok, "{report:#}");
    assert_eq!(report["identical"], true);
    assert!(report["hit_rows_compared"].as_u64().unwrap() > 0);

    // Flip the twist verdict of the first recorded witness.
    let mut tampered: Value = serde_json::from_slice(&fs::read(&reference).unwrap()).unwrap();
    let witness = &mut tampered["sections"]["randomB"]["hit_rows"][0]["witnesses"][0];
    let flipped = if witness["twist_class"] == "square" {
        "nonsquare"
    } else {
        "square"
    };
    witness["twist_class"] = Value::from(flipped);
    let tampered_path = std::env::temp_dir().join(format!(
        "hyperelliptic-recognizer-tampered-{}.json",
        std::process::id()
    ));
    fs::write(&tampered_path, serde_json::to_vec(&tampered).unwrap()).unwrap();
    let (ok, report) = run(&tampered_path);
    fs::remove_file(tampered_path).unwrap();
    assert!(!ok, "a tampered reference must fail the replay");
    assert_eq!(report["identical"], false);
}

#[test]
fn prym_f271_cli_recovers_and_verifies_signed_scalar() {
    let output = Command::new(env!("CARGO_BIN_EXE_hyperelliptic"))
        .arg("prym-f271")
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(report["field"], 271);
    assert_eq!(report["scalar"], 8191);
    assert_eq!(report["source_verified"], true);
    assert_eq!(report["coordinates_checked_per_lift"], 29);
    assert_eq!(report["general_constructor_verified"], false);
    assert_eq!(report["scaling_verified"], false);
}
