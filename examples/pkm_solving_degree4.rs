//! Frozen exact hybrid-slice ladder for the degree-32 PKM `m=2` system.
//!
//! Every arm uses the same exact scan to reject empty targets. Positive
//! targets run F4 either on the unsliced tower (`guess=0`) or on every needed
//! independently processed isogeny fiber (`guess=1..=4,inherit=0`).
//!
//! ```text
//! RAYON_NUM_THREADS=4 cargo run --release --example pkm_solving_degree4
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
const FROZEN_ORDER: [u32; 10] = [0, 1, 2, 3, 4, 4, 3, 2, 1, 0];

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
    guess: u32,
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
    budget_exceeded: u64,
    solving_degree_max: u32,
    f4_multiply_adds: u64,
    max_rows: u64,
    max_cols: u64,
    max_nnz: u64,
    refutations: u64,
    prescreen_calls: u64,
    prescreen_rejected: u64,
    prescreen_positive: u64,
    guess_branches_solved: u64,
    undecided_systems: u64,
    solver_budget_exceeded: u64,
    repeated_targets_skipped: u64,
    total_gae: f64,
    pipeline_wall_seconds: f64,
    phases: PhaseSummary,
    cost_qualification: Option<String>,
    recovered: u64,
    scalar_checked: bool,
}

fn spec(guess: u32, instance_seed: u64) -> PipelineSpec {
    let (factor_base, factor_base_params) =
        Params::parse_spec("prime-isogeny:t=5,seed=5,aux=ordinary")
            .expect("valid degree-32 factor-base fixture");
    let oracle_spec = if guess == 0 {
        "pkm-semaev:m=2,engine=f4,degree=8,mode=chain,trace=0,prescreen=scan,guess=0".to_owned()
    } else {
        format!(
            "pkm-semaev:m=2,engine=f4,degree=8,mode=chain,trace=0,prescreen=scan,guess={guess},inherit=0"
        )
    };
    let (oracle, oracle_params) =
        Params::parse_spec(&oracle_spec).expect("valid PKM hybrid-slice fixture");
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

fn solver_extra(report: &RunReport, name: &str) -> u64 {
    report
        .decomposition
        .solver
        .as_ref()
        .and_then(|solver| solver.extra.get(name))
        .copied()
        .unwrap_or(0)
}

fn summarize(guess: u32, report: RunReport) -> ArmSummary {
    let shape = report
        .decomposition
        .system
        .as_ref()
        .expect("PKM system shape");
    let solver = report.decomposition.solver.as_ref().expect("F4 totals");
    let out = ArmSummary {
        guess,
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
        budget_exceeded: solver.budget_exceeded,
        solving_degree_max: solver.solving_degree_max,
        f4_multiply_adds: solver.ops,
        max_rows: solver_extra(&report, "max_rows_max"),
        max_cols: solver_extra(&report, "max_cols_max"),
        max_nnz: solver_extra(&report, "max_nnz_max"),
        refutations: solver_extra(&report, "refutations"),
        prescreen_calls: native(&report, "pkm_scan_prescreen_calls"),
        prescreen_rejected: native(&report, "pkm_scan_prescreen_rejected"),
        prescreen_positive: native(&report, "pkm_scan_prescreen_positive"),
        guess_branches_solved: native(&report, "pkm_guess_branches_solved"),
        undecided_systems: native(&report, "pkm_undecided_systems"),
        solver_budget_exceeded: native(&report, "solver_budget_exceeded"),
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
        recovered: report.recovered.expect("pipeline recovered scalar"),
        scalar_checked: report.verified,
    };
    let phase_total = out.phases.factor_base_gae
        + out.phases.oracle_setup_gae
        + out.phases.relations_and_solver_gae
        + out.phases.linear_algebra_gae
        + out.phases.verification_gae;
    assert!(
        (phase_total - out.total_gae).abs() <= f64::EPSILON * out.total_gae.abs().max(1.0) * 8.0,
        "guess={guess}: phase total {phase_total} != {}",
        out.total_gae
    );
    out
}

fn run_arm(
    ctx: &InstanceCtx<'_, crypto_lib::cryptanalysis::ic_boundary::PrimeCurve>,
    instance: &crypto_lib::cryptanalysis::ic_boundary::PrimeInstance,
    calibration: &Calibration,
    instance_seed: u64,
    guess: u32,
) -> ArmSummary {
    let pipeline = spec(guess, instance_seed);
    let mut oracle = PkmSemaevOracle::from_spec(2, &pipeline, instance).expect("build PKM oracle");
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
    .expect("run PKM degree ladder arm");
    summarize(guess, report)
}

fn check_arm(run: &ArmSummary) {
    assert!(
        run.scalar_checked,
        "guess={}: scalar check failed",
        run.guess
    );
    assert_eq!(run.recovered, PLANTED_LOG, "guess={}", run.guess);
    assert_eq!(
        run.base_abscissae, EXPECTED_ABSCISSAE,
        "guess={}",
        run.guess
    );
    assert_eq!(run.system_variables, 10, "guess={}", run.guess);
    assert_eq!(run.system_equations, 11, "guess={}", run.guess);
    assert_eq!(
        run.system_degrees,
        vec![4, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2],
        "guess={}",
        run.guess
    );
    assert!(run.cost_qualification.is_none(), "guess={}", run.guess);
    assert_eq!(run.budget_exceeded, 0, "guess={}", run.guess);
    assert_eq!(run.undecided_systems, 0, "guess={}", run.guess);
    assert_eq!(run.solver_budget_exceeded, 0, "guess={}", run.guess);
    assert_eq!(
        run.prescreen_calls + run.repeated_targets_skipped,
        run.targets_tried,
        "guess={}",
        run.guess
    );
    assert_eq!(
        run.prescreen_rejected + run.prescreen_positive,
        run.prescreen_calls,
        "guess={}",
        run.guess
    );
    assert!(run.prescreen_positive > 0, "guess={}", run.guess);
    assert!(run.solving_degree_max > 0, "guess={}", run.guess);
    if run.guess == 0 {
        assert_eq!(run.guess_branches_solved, 0);
        assert_eq!(run.f4_calls, run.prescreen_positive);
    } else {
        assert_eq!(run.guess_branches_solved, run.f4_calls);
        assert!(run.f4_calls >= run.prescreen_positive);
        assert!(run.f4_calls <= run.prescreen_positive * (1u64 << run.guess));
    }
}

fn main() {
    let instance_seed = std::env::var("PKM_INSTANCE_SEED")
        .ok()
        .map(|v| v.parse::<u64>().expect("PKM_INSTANCE_SEED must be u64"))
        .unwrap_or(DEFAULT_INSTANCE_SEED);
    let order = if let Ok(raw) = std::env::var("PKM_GUESS_ORDER") {
        raw.split(',')
            .map(|v| {
                v.parse::<u32>()
                    .expect("PKM_GUESS_ORDER entries must be u32")
            })
            .collect::<Vec<_>>()
    } else {
        FROZEN_ORDER.to_vec()
    };
    assert!(!order.is_empty());
    assert!(order.iter().all(|g| *g <= 4));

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

    let mut runs = Vec::with_capacity(order.len());
    for &guess in &order {
        let run = run_arm(&ctx, &instance, &calibration, instance_seed, guess);
        check_arm(&run);
        if let Some(reference) = runs.iter().find(|r: &&ArmSummary| r.guess == 0) {
            assert_eq!(run.instance, reference.instance, "guess={guess}");
            assert_eq!(run.targets_tried, reference.targets_tried, "guess={guess}");
            assert_eq!(
                run.relations_found, reference.relations_found,
                "guess={guess}"
            );
            assert_eq!(run.matrix_rows, reference.matrix_rows, "guess={guess}");
            assert_eq!(run.matrix_rank, reference.matrix_rank, "guess={guess}");
        }
        runs.push(run);
    }

    for guess in 0..=4 {
        let same = runs.iter().filter(|r| r.guess == guess).collect::<Vec<_>>();
        if same.len() == 2 {
            assert_eq!(same[0].targets_tried, same[1].targets_tried);
            assert_eq!(same[0].relations_found, same[1].relations_found);
            assert_eq!(same[0].matrix_rank, same[1].matrix_rank);
            assert_eq!(same[0].solving_degree_max, same[1].solving_degree_max);
            assert_eq!(same[0].f4_multiply_adds, same[1].f4_multiply_adds);
        }
    }

    let degree_four_levels = (1..=4)
        .filter(|guess| {
            let mut matching = runs.iter().filter(|run| run.guess == *guess).peekable();
            matching.peek().is_some() && matching.all(|run| run.solving_degree_max == 4)
        })
        .collect::<Vec<_>>();
    let selected_guess = degree_four_levels.first().copied();
    let result = serde_json::json!({
        "schema": "pkm-solving-degree-four/v1",
        "study_id": "pkm-solving-degree-four-20261204-v1",
        "claim_scope": "selected public 13-bit degree-32 PKM fixture; productive positive F4 branches only; wall diagnostic; no speed, asymptotic, larger-field, fastest-external, or rho claim",
        "seed_manifest_sha256": "d35f3fd1a9fb811486b755a8aa1e1ce4562bb3dd2cd958678c43404673d55ac6",
        "instance_seed": instance_seed,
        "planted_log": PLANTED_LOG,
        "order": order,
        "runs": runs,
        "degree_four_levels": degree_four_levels,
        "selected_guess": selected_guess,
        "development_passed": selected_guess.is_some(),
    });
    println!("{}", serde_json::to_string_pretty(&result).unwrap());
}
