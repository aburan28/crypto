use std::time::Instant;

use serde_json::json;

// Source-exact isolation harness: compile only the field implementation and
// K-163 preflight instead of linking the repository's monolithic library.
#[path = "../../../../src/binary_ecc/f2m.rs"]
mod f2m;
#[path = "../../../../src/binary_ecc/operation_tally.rs"]
mod operation_tally;

mod binary_ecc {
    pub use crate::f2m::{F2mElement, IrreduciblePoly};

    #[cfg(test)]
    pub mod operation_tally {
        pub use crate::operation_tally::*;
    }
}

#[path = "../../../../src/cryptanalysis/k163_isogeny_admission.rs"]
mod k163_isogeny_admission;

fn main() {
    let forward_dual = std::env::args().any(|argument| argument == "--forward-dual");
    let forward_endpoint = std::env::args().any(|argument| argument == "--forward-endpoint");
    let started = Instant::now();
    let tally = operation_tally::OperationTally::begin();
    if forward_dual {
        let result = k163_isogeny_admission::retained_forward_dual()
            .expect("constructive forward and dual preflight");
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
                "base_field_adds": operations.get("f2m163_add").copied().unwrap_or(0),
                "base_field_muls": operations.get("f2m163_mul").copied().unwrap_or(0),
                "base_field_squares": operations.get("f2m163_square").copied().unwrap_or(0),
                "elapsed_ns": started.elapsed().as_nanos(),
                "scope": "public forward and dual construction with concrete signed point-evaluation aggregates; kernel binding, ECDLP advantage and weakness remain open"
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
        let result = k163_isogeny_admission::retained_forward_endpoint()
            .expect("constructive forward endpoint preflight");
        let operations = tally.finish();
        println!(
            concat!(
                "{{\n",
                "  \"schema\": \"k163-degree45641-forward-endpoint-v1\",\n",
                "  \"curve\": \"sect163k1\",\n",
                "  \"degree\": 45641,\n",
                "  \"kernel_abscissae\": {},\n",
                "  \"kernel_sum_hex\": \"{}\",\n",
                "  \"endpoint_a6_hex\": \"{}\",\n",
                "  \"kernel_sum_is_base_field\": {},\n",
                "  \"endpoint_is_base_field\": {},\n",
                "  \"base_field_adds\": {},\n",
                "  \"base_field_muls\": {},\n",
                "  \"base_field_squares\": {},\n",
                "  \"elapsed_ns\": {},\n",
                "  \"scope\": \"public retained-x forward endpoint construction; signed map, dual, compositions, DLP and weakness remain open\"\n",
                "}}"
            ),
            result.kernel_abscissae,
            result.kernel_sum_hex,
            result.endpoint_a6_hex,
            result.kernel_sum_is_base_field,
            result.endpoint_is_base_field,
            operations.get("f2m163_add").copied().unwrap_or(0),
            operations.get("f2m163_mul").copied().unwrap_or(0),
            operations.get("f2m163_square").copied().unwrap_or(0),
            started.elapsed().as_nanos()
        );
        if !result.kernel_sum_is_base_field || !result.endpoint_is_base_field {
            std::process::exit(1);
        }
        return;
    }
    let result = k163_isogeny_admission::retained_witness_preflight();
    let operations = tally.finish();
    println!(
        concat!(
            "{{\n",
            "  \"schema\": \"k163-degree45641-retained-preflight-v1\",\n",
            "  \"curve\": \"sect163k1\",\n",
            "  \"degree\": 45641,\n",
            "  \"nonzero\": {},\n",
            "  \"exact_order_45641\": {},\n",
            "  \"q_frobenius_scalar\": 7196,\n",
            "  \"q_frobenius_scalar_matches\": {},\n",
            "  \"q_frobenius_period_divides_20\": {},\n",
            "  \"q_frobenius_period_is_exactly_20\": {},\n",
            "  \"passes\": {},\n",
            "  \"base_field_adds\": {},\n",
            "  \"base_field_muls\": {},\n",
            "  \"base_field_squares\": {},\n",
            "  \"elapsed_ns\": {},\n",
            "  \"scope\": \"public retained-x kernel-line preflight only; no map, dual, DLP, or weakness claim\"\n",
            "}}"
        ),
        result.nonzero,
        result.exact_order_45641,
        result.q_frobenius_scalar_matches,
        result.q_frobenius_period_divides_20,
        result.q_frobenius_period_is_exactly_20,
        result.passes(),
        operations.get("f2m163_add").copied().unwrap_or(0),
        operations.get("f2m163_mul").copied().unwrap_or(0),
        operations.get("f2m163_square").copied().unwrap_or(0),
        started.elapsed().as_nanos()
    );
    if !result.passes() {
        std::process::exit(1);
    }
}
