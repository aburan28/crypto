use std::time::Instant;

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
        let image_coefficients = result
            .forward_image_coefficients_hex
            .iter()
            .map(|value| format!("\"{value}\""))
            .collect::<Vec<_>>()
            .join(",");
        println!(
            concat!(
                "{{\n",
                "  \"schema\": \"k163-degree45641-forward-dual-v1\",\n",
                "  \"curve\": \"sect163k1\",\n",
                "  \"degree\": 45641,\n",
                "  \"tau_image_independent\": {},\n",
                "  \"forward_endpoint_a6_hex\": \"{}\",\n",
                "  \"forward_image_exact_order_45641\": {},\n",
                "  \"forward_image_coefficients_hex\": [{}],\n",
                "  \"dual_kernel_abscissae\": {},\n",
                "  \"dual_kernel_sum_hex\": \"{}\",\n",
                "  \"dual_endpoint_a6_hex\": \"{}\",\n",
                "  \"dual_kernel_sum_is_base_field\": {},\n",
                "  \"dual_endpoint_is_base_field\": {},\n",
                "  \"dual_returns_to_source_model\": {},\n",
                "  \"source_generator_forward_image_is_base_field\": {},\n",
                "  \"dual_forward_composition_x_matches_degree\": {},\n",
                "  \"forward_dual_composition_x_matches_degree\": {},\n",
                "  \"forward_generator_y_hex\": \"{}\",\n",
                "  \"forward_generator_is_on_endpoint\": {},\n",
                "  \"forward_generator_rejects_wrong_source_endpoint\": {},\n",
                "  \"dual_forward_composition_signed_matches_degree\": {},\n",
                "  \"forward_dual_composition_signed_matches_degree\": {},\n",
                "  \"subgroup_generator_order_preserved\": {},\n",
                "  \"known_scalar\": {},\n",
                "  \"known_scalar_transport_matches\": {},\n",
                "  \"dual_target_matches_degree_multiple\": {},\n",
                "  \"recovery_scalar_hex\": \"{}\",\n",
                "  \"recovered_target_matches\": {},\n",
                "  \"base_field_adds\": {},\n",
                "  \"base_field_muls\": {},\n",
                "  \"base_field_squares\": {},\n",
                "  \"elapsed_ns\": {},\n",
                "  \"scope\": \"public x-only forward and dual construction; signed compositions, subgroup transfer, DLP and weakness remain open\"\n",
                "}}"
            ),
            result.tau_image_independent,
            result.forward_endpoint_a6_hex,
            result.forward_image_exact_order_45641,
            image_coefficients,
            result.dual_kernel_abscissae,
            result.dual_kernel_sum_hex,
            result.dual_endpoint_a6_hex,
            result.dual_kernel_sum_is_base_field,
            result.dual_endpoint_is_base_field,
            result.dual_returns_to_source_model,
            result.source_generator_forward_image_is_base_field,
            result.dual_forward_composition_x_matches_degree,
            result.forward_dual_composition_x_matches_degree,
            result.forward_generator_y_hex,
            result.forward_generator_is_on_endpoint,
            result.forward_generator_rejects_wrong_source_endpoint,
            result.dual_forward_composition_signed_matches_degree,
            result.forward_dual_composition_signed_matches_degree,
            result.subgroup_generator_order_preserved,
            result.known_scalar,
            result.known_scalar_transport_matches,
            result.dual_target_matches_degree_multiple,
            result.recovery_scalar_hex,
            result.recovered_target_matches,
            operations.get("f2m163_add").copied().unwrap_or(0),
            operations.get("f2m163_mul").copied().unwrap_or(0),
            operations.get("f2m163_square").copied().unwrap_or(0),
            started.elapsed().as_nanos()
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
