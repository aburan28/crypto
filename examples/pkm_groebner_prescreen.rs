//! Compare the landed degree-32 PKM F4 path with its exact `m=2` scan
//! prescreen on the same complete relation pipeline.
//!
//! The candidate scans the quadratic `S_3` system only to reject targets
//! with no factor-base pair. Positive targets still run the unchanged F4
//! system, so this demonstrates fewer F4 refutations rather than a lower
//! positive-system solving degree.
//!
//! ```text
//! RAYON_NUM_THREADS=4 cargo run --release --example pkm_groebner_prescreen
//! ```

use crypto_lib::cryptanalysis::ic_boundary::{
    calibrate_group, calibrate_row_ops, prime_instance_for, Calibration, CountedGroup, GroupOps,
};
use crypto_lib::cryptanalysis::ic_framework::pkm_semaev::PkmSemaevOracle;
use crypto_lib::cryptanalysis::ic_framework::prime_tower::PrimeIsogenyBase;
use crypto_lib::cryptanalysis::ic_framework::stages::{InstanceCtx, Params, Targets};
use crypto_lib::cryptanalysis::ic_framework::{run_pipeline, PipelineSpec, RunReport};
use serde::Serialize;

const DEFAULT_INSTANCE_SEED: u64 = 20_261_185;
const PLANTED_LOG: u64 = 2_261;
const EXPECTED_ABSCISSAE: usize = 18;
const DEFAULT_PAIRS: usize = 1;
const DEFAULT_MAX_F4_RATIO: f64 = 0.5;
const DEFAULT_MAX_E2E_GAE_RATIO: f64 = 0.5;

#[derive(Serialize)]
struct PhaseSummary {
    factor_base_gae: f64,
    oracle_setup_gae: f64,
    relations_and_solver_gae: f64,
    linear_algebra_gae: f64,
    verification_gae: f64,
}

#[derive(Serialize)]
struct ArmSummary {
    label: &'static str,
    instance: String,
    base_abscissae: usize,
    targets_tried: u64,
    relations_found: u64,
    matrix_rows: u64,
    matrix_rank: u64,
    system_variables: usize,
    system_equations: usize,
    system_degrees: Vec<u32>,
    f4_calls: u64,
    solving_degree_max: u32,
    f4_multiply_adds: u64,
    solver_wall_ns: u64,
    solver_gae: f64,
    solver_priced_by: String,
    prescreen_calls: u64,
    prescreen_rejected: u64,
    prescreen_positive: u64,
    prescreen_fp_mults: u64,
    prescreen_lookups: u64,
    prescreen_wall_ns: u64,
    repeated_targets_skipped: u64,
    total_gae: f64,
    pipeline_wall_seconds: f64,
    phases: PhaseSummary,
    cost_qualification: Option<String>,
    recovered: u64,
    verified: bool,
}

fn spec(prescreen: bool, instance_seed: u64) -> PipelineSpec {
    let (factor_base, factor_base_params) =
        Params::parse_spec("prime-isogeny:t=5,seed=5,aux=ordinary")
            .expect("valid degree-32 factor-base fixture");
    let oracle_spec = if prescreen {
        "pkm-semaev:m=2,engine=f4,degree=8,mode=chain,trace=0,prescreen=scan"
    } else {
        "pkm-semaev:m=2,engine=f4,degree=8,mode=chain,trace=0"
    };
    let (oracle, oracle_params) = Params::parse_spec(oracle_spec).expect("valid PKM fixture");
    PipelineSpec {
        factor_base,
        factor_base_params,
        oracle,
        oracle_params,
        targets: Targets::Walk,
        linalg: "incremental-gauss".into(),
        max_trials: 1_000,
        seed: instance_seed,
        solver_budget_seconds: 5,
        ..Default::default()
    }
}

fn native(report: &RunReport, name: &str) -> u64 {
    report
        .decomposition
        .cost
        .native
        .get(name)
        .copied()
        .unwrap_or(0)
}

fn summarize(label: &'static str, report: RunReport) -> ArmSummary {
    let shape = report
        .decomposition
        .system
        .as_ref()
        .unwrap_or_else(|| panic!("{label}: missing PKM system shape"));
    let solver = report
        .decomposition
        .solver
        .as_ref()
        .unwrap_or_else(|| panic!("{label}: missing F4 totals"));
    let summary = ArmSummary {
        label,
        instance: report.instance.clone(),
        base_abscissae: report.factor_base.abscissae,
        targets_tried: report.decomposition.targets_tried,
        relations_found: report.decomposition.relations_found,
        matrix_rows: report.linear_algebra.rows,
        matrix_rank: report.linear_algebra.rank,
        system_variables: shape.n_vars,
        system_equations: shape.n_equations,
        system_degrees: shape.degrees.clone(),
        f4_calls: solver.calls,
        solving_degree_max: solver.solving_degree_max,
        f4_multiply_adds: solver.ops,
        solver_wall_ns: solver.wall_ns,
        solver_gae: solver.gae,
        solver_priced_by: solver.priced_by.clone(),
        prescreen_calls: native(&report, "pkm_scan_prescreen_calls"),
        prescreen_rejected: native(&report, "pkm_scan_prescreen_rejected"),
        prescreen_positive: native(&report, "pkm_scan_prescreen_positive"),
        prescreen_fp_mults: native(&report, "pkm_scan_prescreen_fp_mults"),
        prescreen_lookups: native(&report, "pkm_scan_prescreen_lookups"),
        prescreen_wall_ns: native(&report, "pkm_scan_prescreen_wall_ns"),
        repeated_targets_skipped: native(&report, "repeated_targets_skipped"),
        total_gae: report.total_gae,
        pipeline_wall_seconds: report.wall_seconds,
        phases: PhaseSummary {
            factor_base_gae: report.factor_base.cost.gae,
            oracle_setup_gae: report.decomposition.setup.gae,
            relations_and_solver_gae: report.decomposition.cost.gae,
            linear_algebra_gae: report.linear_algebra.cost.gae,
            verification_gae: report.verify.gae,
        },
        cost_qualification: report.cost_qualification,
        recovered: report
            .recovered
            .unwrap_or_else(|| panic!("{label}: pipeline did not recover a scalar")),
        verified: report.verified,
    };
    let phase_total = summary.phases.factor_base_gae
        + summary.phases.oracle_setup_gae
        + summary.phases.relations_and_solver_gae
        + summary.phases.linear_algebra_gae
        + summary.phases.verification_gae;
    assert!(
        (phase_total - summary.total_gae).abs()
            <= f64::EPSILON * summary.total_gae.abs().max(1.0) * 8.0,
        "{label}: phase charges do not sum to total_gae: {phase_total} != {}",
        summary.total_gae
    );
    summary
}

fn run_arm(
    ctx: &InstanceCtx<'_, crypto_lib::cryptanalysis::ic_boundary::PrimeCurve>,
    instance: &crypto_lib::cryptanalysis::ic_boundary::PrimeInstance,
    calibration: &Calibration,
    instance_seed: u64,
    prescreen: bool,
) -> ArmSummary {
    let pipeline = spec(prescreen, instance_seed);
    let mut oracle =
        PkmSemaevOracle::from_spec(2, &pipeline, instance).expect("build the degree-32 PKM oracle");
    let builder = PrimeIsogenyBase { instance };
    let report = run_pipeline(
        ctx,
        &pipeline,
        &builder,
        &mut oracle,
        PLANTED_LOG,
        calibration,
        None,
    )
    .expect("run the degree-32 PKM pipeline");
    summarize(if prescreen { "candidate" } else { "reference" }, report)
}

fn assert_pair(reference: &ArmSummary, candidate: &ArmSummary, max_f4_ratio: f64) {
    for run in [reference, candidate] {
        assert!(run.verified, "{}: planted scalar did not verify", run.label);
        assert_eq!(run.recovered, PLANTED_LOG, "{}: wrong scalar", run.label);
        assert_eq!(run.base_abscissae, EXPECTED_ABSCISSAE, "{}", run.label);
        assert_eq!(run.system_variables, 10, "{}", run.label);
        assert_eq!(run.system_equations, 11, "{}", run.label);
        assert_eq!(
            run.system_degrees,
            vec![4, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2],
            "{}",
            run.label
        );
        assert_eq!(run.solving_degree_max, 5, "{}", run.label);
        assert!(run.cost_qualification.is_none(), "{}", run.label);
        assert_eq!(run.solver_priced_by, "measured", "{}", run.label);
    }
    assert_eq!(reference.targets_tried, candidate.targets_tried);
    assert_eq!(reference.relations_found, candidate.relations_found);
    assert_eq!(reference.matrix_rows, candidate.matrix_rows);
    assert_eq!(reference.matrix_rank, candidate.matrix_rank);
    assert_eq!(
        reference.repeated_targets_skipped,
        candidate.repeated_targets_skipped
    );
    assert_eq!(
        candidate.prescreen_calls + candidate.repeated_targets_skipped,
        candidate.targets_tried
    );
    assert_eq!(
        candidate.prescreen_rejected + candidate.prescreen_positive,
        candidate.prescreen_calls
    );
    assert_eq!(candidate.prescreen_positive, candidate.f4_calls);
    assert!(candidate.prescreen_rejected > 0);
    assert!(candidate.prescreen_fp_mults > 0);
    assert!(candidate.prescreen_lookups > 0);
    assert!(candidate.prescreen_wall_ns > 0);
    assert!(candidate.solver_wall_ns >= candidate.prescreen_wall_ns);
    assert!(candidate.f4_calls < reference.f4_calls);
    assert!(candidate.f4_multiply_adds < reference.f4_multiply_adds);
    assert!(
        candidate.f4_multiply_adds as f64 <= max_f4_ratio * reference.f4_multiply_adds as f64,
        "candidate/reference F4 work exceeds {max_f4_ratio}: {} / {}",
        candidate.f4_multiply_adds,
        reference.f4_multiply_adds
    );
}

fn env_u64(name: &str, default: u64) -> u64 {
    std::env::var(name)
        .ok()
        .map(|value| {
            value
                .parse()
                .unwrap_or_else(|_| panic!("{name} must be an integer"))
        })
        .unwrap_or(default)
}

fn env_usize(name: &str, default: usize) -> usize {
    std::env::var(name)
        .ok()
        .map(|value| {
            value
                .parse()
                .unwrap_or_else(|_| panic!("{name} must be an integer"))
        })
        .unwrap_or(default)
}

fn env_ratio(name: &str, default: f64) -> f64 {
    let ratio = std::env::var(name)
        .ok()
        .map(|value| {
            value
                .parse()
                .unwrap_or_else(|_| panic!("{name} must be a number"))
        })
        .unwrap_or(default);
    assert!(ratio > 0.0 && ratio <= 1.0, "{name} must be in (0, 1]");
    ratio
}

fn main() {
    let instance_seed = env_u64("PKM_INSTANCE_SEED", DEFAULT_INSTANCE_SEED);
    let pairs = env_usize("PKM_E2E_PAIRS", DEFAULT_PAIRS);
    let max_f4_ratio = env_ratio("PKM_MAX_F4_RATIO", DEFAULT_MAX_F4_RATIO);
    let max_e2e_gae_ratio = env_ratio("PKM_MAX_E2E_GAE_RATIO", DEFAULT_MAX_E2E_GAE_RATIO);
    assert!((1..=8).contains(&pairs), "PKM_E2E_PAIRS must be in 1..=8");

    let instance = prime_instance_for(13, instance_seed);
    let curve = &instance.curve;
    let target = curve.mul(
        &mut GroupOps::default(),
        instance.generator_point(),
        PLANTED_LOG % instance.r,
    );
    let ctx = InstanceCtx {
        group: curve,
        generator: instance.generator_point(),
        target,
        r: instance.r,
        cofactor: instance.cofactor,
        group_order: instance.group_order,
        name: instance.name.clone(),
        field_degree: None,
    };
    let sample_points = (1..=8)
        .map(|k| curve.mul(&mut GroupOps::default(), instance.generator_point(), k))
        .collect::<Vec<_>>();
    let mut calibration = Calibration::default();
    calibrate_group(curve, &sample_points, &mut calibration);
    calibrate_row_ops(instance.r, &mut calibration);
    let pin = calibration.pin("prime", &instance.name);

    let mut references = Vec::with_capacity(2 * pairs);
    let mut candidates = Vec::with_capacity(2 * pairs);
    for _ in 0..pairs {
        references.push(run_arm(&ctx, &instance, &calibration, instance_seed, false));
        candidates.push(run_arm(&ctx, &instance, &calibration, instance_seed, true));
        candidates.push(run_arm(&ctx, &instance, &calibration, instance_seed, true));
        references.push(run_arm(&ctx, &instance, &calibration, instance_seed, false));
    }
    for (reference, candidate) in references.iter().zip(&candidates) {
        assert_pair(reference, candidate, max_f4_ratio);
    }

    let reference_total_gae: f64 = references.iter().map(|run| run.total_gae).sum();
    let candidate_total_gae: f64 = candidates.iter().map(|run| run.total_gae).sum();
    assert!(
        candidate_total_gae <= max_e2e_gae_ratio * reference_total_gae,
        "candidate/reference complete GAE exceeds {max_e2e_gae_ratio}: {candidate_total_gae} / {reference_total_gae}"
    );
    let reference_f4_ops: u64 = references.iter().map(|run| run.f4_multiply_adds).sum();
    let candidate_f4_ops: u64 = candidates.iter().map(|run| run.f4_multiply_adds).sum();

    let result = serde_json::json!({
        "schema": "pkm-groebner-prescreen/v1",
        "claim_scope": "selected 13-bit degree-32 exact m=2 negative-target filter; local wall is diagnostic only; not a lower positive-system degree, larger-field, asymptotic, fastest-external, or rho claim",
        "balanced_order": "reference, candidate, candidate, reference",
        "instance_seed": instance_seed,
        "planted_log": PLANTED_LOG,
        "pairs": pairs,
        "gates": {
            "maximum_f4_ops_candidate_over_reference": max_f4_ratio,
            "maximum_e2e_gae_candidate_over_reference": max_e2e_gae_ratio,
        },
        "calibration": {
            "ns_per_add": calibration.ns_per_add,
            "ns_per_row_op": calibration.ns_per_row_op,
            "pinned_units": pin.pinned,
            "measured_units": pin.measured,
        },
        "reference": references,
        "candidate": candidates,
        "aggregate": {
            "reference_f4_multiply_adds": reference_f4_ops,
            "candidate_f4_multiply_adds": candidate_f4_ops,
            "f4_ops_candidate_over_reference": candidate_f4_ops as f64 / reference_f4_ops as f64,
            "f4_ops_reduction_x": reference_f4_ops as f64 / candidate_f4_ops as f64,
            "reference_total_gae": reference_total_gae,
            "candidate_total_gae": candidate_total_gae,
            "e2e_gae_candidate_over_reference": candidate_total_gae / reference_total_gae,
            "e2e_gae_speedup_x": reference_total_gae / candidate_total_gae,
        },
        "positive_system_solving_degree": 5,
    });
    println!("{}", serde_json::to_string_pretty(&result).unwrap());
}
