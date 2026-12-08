//! Compare mathematical output with the published, PARI-checked full control.
use serde_json::{json, Value};
use std::{env, fs};
fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(
        args.len(),
        4,
        "new result.json, reference.json, batch|individual"
    );
    assert!(args[3] == "batch" || args[3] == "individual");
    let actual: Value = serde_json::from_slice(&fs::read(&args[1]).unwrap()).unwrap();
    let expected: Value = serde_json::from_slice(&fs::read(&args[2]).unwrap()).unwrap();
    for key in [
        "status",
        "implementation",
        "p",
        "source",
        "ell",
        "auxiliary_kernel",
        "twist_scale",
        "auxiliary_source",
        "codomain",
        "baby_count",
        "giant_count",
        "kernel_pairs_covered",
        "images",
    ] {
        assert_eq!(actual[key], expected[key], "mathematical mismatch: {key}");
    }
    assert_eq!(actual["ell"], "33555419");
    assert_eq!(actual["p"], "5629830687772387");
    assert_eq!(actual["images"].as_array().unwrap().len(), 33);
    assert_eq!(actual["norm_backend"]["separate_gcd_checks"], "0");
    let batched = args[3] == "batch";
    assert_eq!(
        actual["norm_backend"]["name"],
        "rust_prepared_flint_batch_inverse_v3"
    );
    assert_eq!(actual["norm_backend"]["strategy"], args[3]);
    assert_eq!(actual["work_counts"]["lognorm_calls"], "34");
    assert_eq!(
        actual["norm_backend"]["inverse_attempts"],
        if batched { "1" } else { "34" }
    );
    assert_eq!(
        actual["norm_backend"]["batch_calls"],
        if batched { "1" } else { "0" }
    );
    assert_eq!(actual["norm_backend"]["batch_fallbacks"], "0");
    assert_eq!(
        actual["norm_backend"]["batch_modular_products"],
        if batched { "99" } else { "0" }
    );
    assert_eq!(
        actual["norm_backend"]["denominator_reductions"],
        if batched { "34" } else { "0" }
    );
    assert_eq!(
        actual["norm_backend"]["peak_denominators"],
        if batched { 34 } else { 0 }
    );
    println!(
        "{}",
        json!({
            "scope":"full retained 26-bit control; mathematical output regression, no timing claim",
            "matched_point_images":33,
            "prime_degree":"33555419",
            "inverse_attempts":actual["norm_backend"]["inverse_attempts"],
            "strategy":args[3],
            "batch_modular_products":actual["norm_backend"]["batch_modular_products"],
            "denominator_reductions":actual["norm_backend"]["denominator_reductions"],
            "separate_gcd_checks":actual["norm_backend"]["separate_gcd_checks"],
            "reference_independently_checked_in_prior_run":true,
            "fresh_independent_PARI_run":false
        })
    );
}
