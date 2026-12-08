//! Focused regression for the generic IC planner's restricted-GHS boundary.
//!
//! This checks only that the ECBench research family remains unsupported by
//! the generic planner. It supplies no IC recipe or advantage claim.

// The planner module is shared with the `ic` binary; this test uses part of it.
#[allow(dead_code)]
#[path = "../src/bin/ic/plan.rs"]
mod plan;

use crypto_lib::cryptanalysis::ecbench::workload::CurveSpec;
use crypto_lib::cryptanalysis::ic_framework::planner::CurveClass;

#[test]
fn restricted_ghs_quartic_has_no_generic_ic_recipe() {
    let instance = CurveSpec::GhsPlaneQuarticSearch { q: 223, seed: 1 }
        .build()
        .expect("fixed restricted-GHS fixture should build");
    let profile = plan::profile_of(&instance);
    assert_eq!(profile.class, CurveClass::Other);
    assert_eq!(profile.p, None);
    assert_eq!(profile.n, None);
    assert_eq!(profile.group_order, 0.0);
    assert_eq!(profile.r, 0.0);
    assert_eq!(profile.cofactor, 0);
}
