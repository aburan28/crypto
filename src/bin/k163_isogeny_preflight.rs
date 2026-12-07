//! Deterministic public preflight for the retained K-163 degree-45,641 line.

use std::time::Instant;

use crypto_lib::binary_ecc::operation_tally::OperationTally;
use crypto_lib::cryptanalysis::k163_isogeny_admission::{
    retained_forward_dual, retained_forward_endpoint, retained_witness_preflight,
};
use serde_json::json;

fn main() {
    let forward_dual = std::env::args().any(|argument| argument == "--forward-dual");
    let forward_endpoint = std::env::args().any(|argument| argument == "--forward-endpoint");
    let started = Instant::now();
    let tally = OperationTally::begin();
    if forward_dual {
        let result = retained_forward_dual().expect("constructive forward and dual preflight");
        let operations = tally.finish();
        println!(
            "{}",
            serde_json::to_string_pretty(&json!({
                "schema": "k163-degree45641-forward-dual-v2",
                "curve": "sect163k1",
                "degree": 45641,
                "tau_image_independent": result.tau_image_independent,
                "forward_endpoint_a6_hex": result.forward_endpoint_a6_hex,
                "forward_image_exact_order_45641": result.forward_image_exact_order_45641,
                "forward_image_coefficients_hex": result.forward_image_coefficients_hex,
                "dual_kernel_abscissae": result.dual_kernel_abscissae,
                "dual_kernel_sum_hex": result.dual_kernel_sum_hex,
                "dual_endpoint_a6_hex": result.dual_endpoint_a6_hex,
                "dual_kernel_sum_is_base_field": result.dual_kernel_sum_is_base_field,
                "dual_endpoint_is_base_field": result.dual_endpoint_is_base_field,
                "dual_returns_to_source_model": result.dual_returns_to_source_model,
                "source_generator_forward_image_is_base_field": result.source_generator_forward_image_is_base_field,
                "forward_generator_x_hex": result.forward_generator_x_hex,
                "dual_forward_composition_x_matches_degree": result.dual_forward_composition_x_matches_degree,
                "forward_dual_composition_x_matches_degree": result.forward_dual_composition_x_matches_degree,
                "forward_generator_y_hex": result.forward_generator_y_hex,
                "forward_generator_is_on_endpoint": result.forward_generator_is_on_endpoint,
                "forward_generator_rejects_wrong_source_endpoint": result.forward_generator_rejects_wrong_source_endpoint,
                "dual_forward_composition_signed_matches_degree": result.dual_forward_composition_signed_matches_degree,
                "forward_dual_composition_signed_matches_degree": result.forward_dual_composition_signed_matches_degree,
                "subgroup_generator_order_preserved": result.subgroup_generator_order_preserved,
                "known_scalar": result.known_scalar,
                "known_scalar_transport_matches": result.known_scalar_transport_matches,
                "dual_target_matches_degree_multiple": result.dual_target_matches_degree_multiple,
                "recovery_scalar_hex": result.recovery_scalar_hex,
                "recovered_target_matches": result.recovered_target_matches,
                "point_evaluations": {
                    "forward_generator": {
                        "kernel_abscissae": result.forward_generator_evaluation.kernel_abscissae,
                        "input_x_hex": result.forward_generator_evaluation.input_x_hex,
                        "input_y_hex": result.forward_generator_evaluation.input_y_hex,
                        "inverse_elementary_1_hex": result.forward_generator_evaluation.inverse_elementary_1_hex,
                        "inverse_elementary_2_hex": result.forward_generator_evaluation.inverse_elementary_2_hex,
                        "inverse_elementary_3_hex": result.forward_generator_evaluation.inverse_elementary_3_hex,
                        "output_x_hex": result.forward_generator_evaluation.output_x_hex,
                        "output_y_hex": result.forward_generator_evaluation.output_y_hex
                    },
                    "dual_forward": {
                        "kernel_abscissae": result.dual_forward_evaluation.kernel_abscissae,
                        "input_x_hex": result.dual_forward_evaluation.input_x_hex,
                        "input_y_hex": result.dual_forward_evaluation.input_y_hex,
                        "inverse_elementary_1_hex": result.dual_forward_evaluation.inverse_elementary_1_hex,
                        "inverse_elementary_2_hex": result.dual_forward_evaluation.inverse_elementary_2_hex,
                        "inverse_elementary_3_hex": result.dual_forward_evaluation.inverse_elementary_3_hex,
                        "output_x_hex": result.dual_forward_evaluation.output_x_hex,
                        "output_y_hex": result.dual_forward_evaluation.output_y_hex
                    },
                    "forward_dual": {
                        "kernel_abscissae": result.forward_dual_evaluation.kernel_abscissae,
                        "input_x_hex": result.forward_dual_evaluation.input_x_hex,
                        "input_y_hex": result.forward_dual_evaluation.input_y_hex,
                        "inverse_elementary_1_hex": result.forward_dual_evaluation.inverse_elementary_1_hex,
                        "inverse_elementary_2_hex": result.forward_dual_evaluation.inverse_elementary_2_hex,
                        "inverse_elementary_3_hex": result.forward_dual_evaluation.inverse_elementary_3_hex,
                        "output_x_hex": result.forward_dual_evaluation.output_x_hex,
                        "output_y_hex": result.forward_dual_evaluation.output_y_hex
                    }
                },
                "base_field_operations": operations,
                "elapsed_ns": started.elapsed().as_nanos(),
                "scope": "public forward and dual construction, signed compositions and subgroup recovery; ECDLP advantage and weakness remain open"
            }))
            .expect("forward and dual JSON is serializable")
        );
        if !result.tau_image_independent
            || !result.forward_image_exact_order_45641
            || !result.dual_kernel_sum_is_base_field
            || !result.dual_endpoint_is_base_field
            || !result.dual_returns_to_source_model
            || !result.source_generator_forward_image_is_base_field
            || !result.dual_forward_composition_x_matches_degree
            || !result.forward_dual_composition_x_matches_degree
            || !result.forward_generator_is_on_endpoint
            || !result.forward_generator_rejects_wrong_source_endpoint
            || !result.dual_forward_composition_signed_matches_degree
            || !result.forward_dual_composition_signed_matches_degree
            || !result.subgroup_generator_order_preserved
            || !result.known_scalar_transport_matches
            || !result.dual_target_matches_degree_multiple
            || !result.recovered_target_matches
        {
            std::process::exit(1);
        }
        return;
    }
    if forward_endpoint {
        let result = retained_forward_endpoint().expect("constructive forward endpoint preflight");
        let operations = tally.finish();
        println!(
            "{}",
            serde_json::to_string_pretty(&json!({
                "schema": "k163-degree45641-forward-endpoint-v1",
                "curve": "sect163k1",
                "degree": 45641,
                "kernel_abscissae": result.kernel_abscissae,
                "kernel_sum_hex": result.kernel_sum_hex,
                "endpoint_a6_hex": result.endpoint_a6_hex,
                "kernel_sum_is_base_field": result.kernel_sum_is_base_field,
                "endpoint_is_base_field": result.endpoint_is_base_field,
                "base_field_operations": operations,
                "elapsed_ns": started.elapsed().as_nanos(),
                "scope": "public retained-x forward endpoint construction; signed map, dual, compositions, DLP and weakness remain open"
            }))
            .expect("forward endpoint JSON is serializable")
        );
        if !result.kernel_sum_is_base_field || !result.endpoint_is_base_field {
            std::process::exit(1);
        }
        return;
    }
    let result = retained_witness_preflight();
    let operations = tally.finish();
    let elapsed = started.elapsed();
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "schema": "k163-degree45641-retained-preflight-v1",
            "curve": "sect163k1",
            "degree": 45641,
            "tower": {
                "base_degree": 163,
                "relative_degree": 20,
                "absolute_degree": 3260
            },
            "nonzero": result.nonzero,
            "exact_order_45641": result.exact_order_45641,
            "q_frobenius_scalar": 7196,
            "q_frobenius_scalar_matches": result.q_frobenius_scalar_matches,
            "q_frobenius_period_divides_20": result.q_frobenius_period_divides_20,
            "q_frobenius_period_is_exactly_20": result.q_frobenius_period_is_exactly_20,
            "passes": result.passes(),
            "base_field_operations": operations,
            "elapsed_ns": elapsed.as_nanos(),
            "scope": "public retained-x kernel-line preflight only; no map, dual, DLP, or weakness claim"
        }))
        .expect("preflight JSON is serializable")
    );
    if !result.passes() {
        std::process::exit(1);
    }
}
