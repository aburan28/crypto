//! Pure-Rust Genus-7 (`g = 7`) HECDLP benchmark campaign runner and JSON receipt emitter.

use std::env;
use std::fs;
use std::path::PathBuf;

use hecdlp_point_splitting_g7_20261204::curve::{
    generate_subgroup_basis, sample_random_divisor, select_canonical_rung, Curve7, Divisor7,
    RungFixture7,
};
use hecdlp_point_splitting_g7_20261204::field::{OpCounter, Rng64};
use hecdlp_point_splitting_g7_20261204::solvers::{solve, SolveOutcome, SolverMethod};
use hecdlp_point_splitting_g7_20261204::splitting::DenseB2Base;

const RUNG_PRIMES: [u64; 5] = [31, 61, 151, 181, 211];
const SEEDS_PER_RUNG: usize = 5;

const ALL_METHODS: [SolverMethod; 10] = [
    SolverMethod::BaselineRhoNeg,
    SolverMethod::BaselineRhoAuto30,
    SolverMethod::BaselineIcDeg1,
    SolverMethod::BaselineIcDenseB2,
    SolverMethod::LeadG7L1Quad1Lp,
    SolverMethod::LeadG7L1Quad2Lp,
    SolverMethod::LeadG7L2PencilSieve,
    SolverMethod::LeadG7L3Tuple8SingleRed,
    SolverMethod::LeadG7L3Tuple8Zeta15,
    SolverMethod::LeadG7L4DiffDescentImplicit2Core,
];

const GENERAL_METHODS: [SolverMethod; 6] = [
    SolverMethod::BaselineRhoNeg,
    SolverMethod::BaselineIcDeg1,
    SolverMethod::LeadG7L1Quad1Lp,
    SolverMethod::LeadG7L1Quad2Lp,
    SolverMethod::LeadG7L2PencilSieve,
    SolverMethod::LeadG7L3Tuple8SingleRed,
];

fn median_u64(vals: &[u64]) -> u64 {
    if vals.is_empty() {
        return 0;
    }
    let mut s = vals.to_vec();
    s.sort_unstable();
    let n = s.len();
    if n % 2 == 1 {
        s[n / 2]
    } else {
        (s[n / 2 - 1] + s[n / 2]) / 2
    }
}

fn mean_f64(vals: &[u64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.iter().sum::<u64>() as f64 / vals.len() as f64
}

fn measure_cantor_add_fpm(curve: &Curve7, d1: &Divisor7, r: u128) -> f64 {
    let mut dummy = OpCounter::new();
    let step = d1.scalar_mul_u128(7 % r, curve, &mut dummy);
    let mut cur = d1.scalar_mul_u128(13 % r, curve, &mut dummy);
    let mut ops = OpCounter::new();
    let n = 64u64;
    for _ in 0..n {
        cur = cur.add(&step, curve, &mut ops);
    }
    ops.fpm() as f64 / n as f64
}

struct MethodAggregate {
    method: SolverMethod,
    solved_count: usize,
    total_runs: usize,
    status: String,
    median_total_fpm: u64,
    mean_total_fpm: f64,
    median_setup_fpm: u64,
    median_relation_fpm: u64,
    median_linalg_fpm: u64,
    median_descent_fpm: u64,
    median_verify_fpm: u64,
    median_fadd: u64,
    median_finv: u64,
    median_cantor_ops: u64,
    median_candidates: u64,
    median_relations: u64,
    mean_rel_0lp: f64,
    mean_rel_1lp: f64,
    mean_rel_2lp: f64,
    mean_rel_3lp: f64,
    median_fb_cols: u64,
    median_lp_2core_cols: u64,
    median_raw_2core_nnz: u64,
    median_operator_nnz: u64,
    median_descent_walk_steps: u64,
    median_descent_deg6_cands: u64,
    median_descent_root_cancels: u64,
    wiedemann_wins: usize,
}

fn aggregate(method: SolverMethod, outcomes: &[SolveOutcome]) -> MethodAggregate {
    let solved: Vec<&SolveOutcome> = outcomes.iter().filter(|o| o.solved).collect();
    let slice: Vec<&SolveOutcome> = if !solved.is_empty() {
        solved.clone()
    } else {
        outcomes.iter().collect()
    };
    let totals: Vec<u64> = slice.iter().map(|o| o.phase_ops.total().fpm()).collect();
    let setups: Vec<u64> = slice.iter().map(|o| o.phase_ops.setup.fpm()).collect();
    let rels: Vec<u64> = slice.iter().map(|o| o.phase_ops.relation.fpm()).collect();
    let las: Vec<u64> = slice.iter().map(|o| o.phase_ops.linalg.fpm()).collect();
    let descs: Vec<u64> = slice.iter().map(|o| o.phase_ops.descent.fpm()).collect();
    let vers: Vec<u64> = slice.iter().map(|o| o.phase_ops.verify.fpm()).collect();
    let fadds: Vec<u64> = slice.iter().map(|o| o.phase_ops.total().fadd).collect();
    let finvs: Vec<u64> = slice.iter().map(|o| o.phase_ops.total().finv).collect();
    let cantors: Vec<u64> = slice
        .iter()
        .map(|o| {
            let t = o.phase_ops.total();
            t.cantor_adds + t.cantor_dbls
        })
        .collect();
    let cands: Vec<u64> = slice.iter().map(|o| o.candidates_tested).collect();
    let nrels: Vec<u64> = slice.iter().map(|o| o.relations_collected as u64).collect();
    let r0: Vec<u64> = slice.iter().map(|o| o.rel_0lp as u64).collect();
    let r1: Vec<u64> = slice.iter().map(|o| o.rel_1lp as u64).collect();
    let r2: Vec<u64> = slice.iter().map(|o| o.rel_2lp as u64).collect();
    let r3: Vec<u64> = slice.iter().map(|o| o.rel_3lp as u64).collect();
    let fb_c: Vec<u64> = slice.iter().map(|o| o.fb_cols as u64).collect();
    let lp_c: Vec<u64> = slice.iter().map(|o| o.lp_2core_cols as u64).collect();
    let raw_n: Vec<u64> = slice.iter().map(|o| o.raw_2core_nnz as u64).collect();
    let op_n: Vec<u64> = slice.iter().map(|o| o.operator_nnz as u64).collect();
    let dw: Vec<u64> = slice.iter().map(|o| o.descent_walk_steps).collect();
    let d6: Vec<u64> = slice.iter().map(|o| o.descent_deg6_candidates).collect();
    let drc: Vec<u64> = slice.iter().map(|o| o.descent_root_cancel_hits).collect();
    let wied = slice.iter().filter(|o| o.wiedemann_succeeded).count();

    let status = if solved.len() == outcomes.len() {
        "verified".to_string()
    } else {
        outcomes
            .first()
            .map(|o| o.status.to_string())
            .unwrap_or_else(|| "empty".to_string())
    };

    MethodAggregate {
        method,
        solved_count: solved.len(),
        total_runs: outcomes.len(),
        status,
        median_total_fpm: median_u64(&totals),
        mean_total_fpm: mean_f64(&totals),
        median_setup_fpm: median_u64(&setups),
        median_relation_fpm: median_u64(&rels),
        median_linalg_fpm: median_u64(&las),
        median_descent_fpm: median_u64(&descs),
        median_verify_fpm: median_u64(&vers),
        median_fadd: median_u64(&fadds),
        median_finv: median_u64(&finvs),
        median_cantor_ops: median_u64(&cantors),
        median_candidates: median_u64(&cands),
        median_relations: median_u64(&nrels),
        mean_rel_0lp: mean_f64(&r0),
        mean_rel_1lp: mean_f64(&r1),
        mean_rel_2lp: mean_f64(&r2),
        mean_rel_3lp: mean_f64(&r3),
        median_fb_cols: median_u64(&fb_c),
        median_lp_2core_cols: median_u64(&lp_c),
        median_raw_2core_nnz: median_u64(&raw_n),
        median_operator_nnz: median_u64(&op_n),
        median_descent_walk_steps: median_u64(&dw),
        median_descent_deg6_cands: median_u64(&d6),
        median_descent_root_cancels: median_u64(&drc),
        wiedemann_wins: wied,
    }
}

fn format_agg_json(a: &MethodAggregate, indent: &str) -> String {
    format!(
        concat!(
            "{i}{{\n",
            "{i}  \"method\": \"{}\",\n",
            "{i}  \"status\": \"{}\",\n",
            "{i}  \"solved\": {},\n",
            "{i}  \"total_runs\": {},\n",
            "{i}  \"median_total_fpm\": {},\n",
            "{i}  \"mean_total_fpm\": {:.2},\n",
            "{i}  \"median_setup_fpm\": {},\n",
            "{i}  \"median_relation_fpm\": {},\n",
            "{i}  \"median_linalg_fpm\": {},\n",
            "{i}  \"median_descent_fpm\": {},\n",
            "{i}  \"median_verify_fpm\": {},\n",
            "{i}  \"median_fadd\": {},\n",
            "{i}  \"median_finv\": {},\n",
            "{i}  \"median_cantor_ops\": {},\n",
            "{i}  \"median_candidates\": {},\n",
            "{i}  \"median_relations\": {},\n",
            "{i}  \"mean_rel_0lp\": {:.2},\n",
            "{i}  \"mean_rel_1lp\": {:.2},\n",
            "{i}  \"mean_rel_2lp\": {:.2},\n",
            "{i}  \"mean_rel_3lp\": {:.2},\n",
            "{i}  \"median_fb_cols\": {},\n",
            "{i}  \"median_lp_2core_cols\": {},\n",
            "{i}  \"median_raw_2core_nnz\": {},\n",
            "{i}  \"median_operator_nnz\": {},\n",
            "{i}  \"median_descent_walk_steps\": {},\n",
            "{i}  \"median_descent_deg6_cands\": {},\n",
            "{i}  \"median_descent_root_cancels\": {},\n",
            "{i}  \"wiedemann_wins\": {}\n",
            "{i}}}"
        ),
        a.method.name(),
        a.status,
        a.solved_count,
        a.total_runs,
        a.median_total_fpm,
        a.mean_total_fpm,
        a.median_setup_fpm,
        a.median_relation_fpm,
        a.median_linalg_fpm,
        a.median_descent_fpm,
        a.median_verify_fpm,
        a.median_fadd,
        a.median_finv,
        a.median_cantor_ops,
        a.median_candidates,
        a.median_relations,
        a.mean_rel_0lp,
        a.mean_rel_1lp,
        a.mean_rel_2lp,
        a.mean_rel_3lp,
        a.median_fb_cols,
        a.median_lp_2core_cols,
        a.median_raw_2core_nnz,
        a.median_operator_nnz,
        a.median_descent_walk_steps,
        a.median_descent_deg6_cands,
        a.median_descent_root_cancels,
        a.wiedemann_wins,
        i = indent
    )
}

fn run_rung(rung: &RungFixture7) -> (String, usize, usize) {
    let p = rung.p;
    let d1 = generate_subgroup_basis(&rung.curve, rung.order.jac_order_u128, rung.r, 0x7000 ^ p);
    let cantor_fpm = measure_cantor_add_fpm(&rung.curve, &d1, rung.r);
    let rho_full_jac_steps =
        ((std::f64::consts::PI * (rung.order.jac_order_u128 as f64)) / 4.0).sqrt();
    let rho_full_jac_expected_fpm = (rho_full_jac_steps * cantor_fpm) as u128;
    let b2_est_cols = DenseB2Base::expected_b2_columns(p, rung.fb1_size) as u128;
    let b2_dense_la_lower_bound_fpm = (b2_est_cols * b2_est_cols * b2_est_cols) / 3;

    let mut per_method: Vec<Vec<SolveOutcome>> = vec![Vec::new(); ALL_METHODS.len()];
    let mut verified_solves = 0usize;
    let mut attempted_live = 0usize;

    let mut target_rng = Rng64::new(0x2026_1204_0007 ^ p);
    for seed_idx in 0..SEEDS_PER_RUNG {
        let secret_d = 2 + target_rng.gen_range_u128(rung.r - 3);
        let mut dummy = OpCounter::new();
        let d2 = d1.scalar_mul_u128(secret_d, &rung.curve, &mut dummy);
        let run_seed = 0x5EED_0000_0000_0000u64 ^ (p << 16) ^ (seed_idx as u64);

        for (m_idx, &method) in ALL_METHODS.iter().enumerate() {
            let out = solve(method, &rung.curve, &d1, &d2, rung.r, run_seed);
            if out.status != "dense_b2_column_explosion_capped" {
                attempted_live += 1;
                assert!(
                    out.solved && out.witness == Some(secret_d),
                    "p={p} seed={seed_idx} method={} failed ({})",
                    method.name(),
                    out.status
                );
                verified_solves += 1;
            }
            per_method[m_idx].push(out);
        }
    }

    let aggs: Vec<MethodAggregate> = ALL_METHODS
        .iter()
        .enumerate()
        .map(|(i, &m)| aggregate(m, &per_method[i]))
        .collect();

    let methods_json: Vec<String> = aggs
        .iter()
        .map(|a| format_agg_json(a, "        "))
        .collect();

    let json = format!(
        concat!(
            "    {{\n",
            "      \"p\": {},\n",
            "      \"a\": {},\n",
            "      \"curve_equation\": \"y^2 = x^15 + {} mod {}\",\n",
            "      \"curve_points_fp\": {},\n",
            "      \"fb1_size\": {},\n",
            "      \"l3\": \"{}\",\n",
            "      \"l5\": \"{}\",\n",
            "      \"l15\": \"{}\",\n",
            "      \"jac_order_u128\": \"{}\",\n",
            "      \"jac_order_u256\": \"{}\",\n",
            "      \"subgroup_r\": \"{}\",\n",
            "      \"log2_r\": {:.2},\n",
            "      \"log2_jac_order\": {:.2},\n",
            "      \"cantor_add_fpm\": {:.2},\n",
            "      \"rho_full_jac_expected_fpm\": \"{}\",\n",
            "      \"dense_b2_expected_cols\": {},\n",
            "      \"dense_b2_la_lower_bound_fpm\": \"{}\",\n",
            "      \"seeds\": {},\n",
            "      \"methods\": [\n",
            "{}\n",
            "      ]\n",
            "    }}"
        ),
        p,
        rung.a,
        rung.a,
        p,
        rung.order.curve_points_fp,
        rung.fb1_size,
        rung.order.l3,
        rung.order.l5,
        rung.order.l15,
        rung.order.jac_order_u128,
        rung.order.jac_order_u256,
        rung.r,
        (rung.r as f64).log2(),
        (rung.order.jac_order_u128 as f64).log2(),
        cantor_fpm,
        rho_full_jac_expected_fpm,
        b2_est_cols,
        b2_dense_la_lower_bound_fpm,
        SEEDS_PER_RUNG,
        methods_json.join(",\n")
    );

    eprintln!(
        "p={:>3} a={:>3} r={:>10} (log2={:.1}) #J={} | RhoNeg={:>9} Deg1={:>10} Q1LP={:>9} Q2LP={:>9} Sieve={:>9} Tup8={:>9} Z15={:>8} L4={:>9}",
        p,
        rung.a,
        rung.r,
        (rung.r as f64).log2(),
        rung.order.jac_order_u128,
        aggs[0].median_total_fpm,
        aggs[2].median_total_fpm,
        aggs[4].median_total_fpm,
        aggs[5].median_total_fpm,
        aggs[6].median_total_fpm,
        aggs[7].median_total_fpm,
        aggs[8].median_total_fpm,
        aggs[9].median_total_fpm,
    );

    (json, verified_solves, attempted_live)
}

fn run_general_dense_control() -> (String, usize) {
    let mut blocks = Vec::new();
    let mut verified = 0usize;
    for &p in &[31u64, 61u64] {
        let rung = select_canonical_rung(p);
        let dense_curve = Curve7::dense_shifted_kummer(p, rung.a, 5);
        assert!(dense_curve.kummer_a.is_none());
        let d1 =
            generate_subgroup_basis(&dense_curve, rung.order.jac_order_u128, rung.r, 0xD005 ^ p);
        let mut target_rng = Rng64::new(0xD006 ^ p);
        let mut per_method: Vec<Vec<SolveOutcome>> = vec![Vec::new(); GENERAL_METHODS.len()];

        for seed_idx in 0..SEEDS_PER_RUNG {
            let secret_d = 2 + target_rng.gen_range_u128(rung.r - 3);
            let mut dummy = OpCounter::new();
            let d2 = d1.scalar_mul_u128(secret_d, &dense_curve, &mut dummy);
            let run_seed = 0xDE11_0000_0000_0000u64 ^ (p << 16) ^ (seed_idx as u64);
            for (m_idx, &method) in GENERAL_METHODS.iter().enumerate() {
                let out = solve(method, &dense_curve, &d1, &d2, rung.r, run_seed);
                assert!(
                    out.solved && out.witness == Some(secret_d),
                    "general dense p={p} {} failed: {}",
                    method.name(),
                    out.status
                );
                verified += 1;
                per_method[m_idx].push(out);
            }
        }

        let aggs: Vec<MethodAggregate> = GENERAL_METHODS
            .iter()
            .enumerate()
            .map(|(i, &m)| aggregate(m, &per_method[i]))
            .collect();
        let methods_json: Vec<String> = aggs
            .iter()
            .map(|a| format_agg_json(a, "        "))
            .collect();
        blocks.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"curve_equation\": \"y^2 = (x + 5)^15 + {} mod {} (all 16 coeffs dense)\",\n",
                "      \"subgroup_r\": \"{}\",\n",
                "      \"seeds\": {},\n",
                "      \"methods\": [\n",
                "{}\n",
                "      ]\n",
                "    }}"
            ),
            p,
            rung.a,
            p,
            rung.r,
            SEEDS_PER_RUNG,
            methods_json.join(",\n")
        ));
    }
    (blocks.join(",\n"), verified)
}

fn run_controls() -> String {
    // 1. A/A control: identical solver arm (`G7-L2-PencilSieve`) across two disjoint 5-seed streams at `p = 61`.
    let rung61 = select_canonical_rung(61);
    let d1_61 =
        generate_subgroup_basis(&rung61.curve, rung61.order.jac_order_u128, rung61.r, 0xAA61);
    let mut rng_aa = Rng64::new(0xAA00_0061);
    let mut arm_a = Vec::new();
    let mut arm_b = Vec::new();
    for idx in 0..5u64 {
        let sec = 2 + rng_aa.gen_range_u128(rung61.r - 3);
        let mut dummy = OpCounter::new();
        let d2 = d1_61.scalar_mul_u128(sec, &rung61.curve, &mut dummy);
        let oa = solve(
            SolverMethod::LeadG7L2PencilSieve,
            &rung61.curve,
            &d1_61,
            &d2,
            rung61.r,
            0xAA01_0000 + idx,
        );
        let ob = solve(
            SolverMethod::LeadG7L2PencilSieve,
            &rung61.curve,
            &d1_61,
            &d2,
            rung61.r,
            0xAA02_0000 + idx,
        );
        assert!(oa.solved && ob.solved && oa.witness == Some(sec) && ob.witness == Some(sec));
        arm_a.push(oa.phase_ops.total().fpm());
        arm_b.push(ob.phase_ops.total().fpm());
    }
    let med_a = median_u64(&arm_a);
    let med_b = median_u64(&arm_b);
    let aa_ratio = med_a as f64 / med_b as f64;

    // 2. Negative controls: mutated off-curve, non-subgroup, identity base, wrong modulus across primes.
    let mut neg_total = 0usize;
    let mut neg_rejected = 0usize;
    let mut rng_neg = Rng64::new(0xBAD0_0007);
    for &p in &[31u64, 61, 151] {
        let rung = select_canonical_rung(p);
        let d1 =
            generate_subgroup_basis(&rung.curve, rung.order.jac_order_u128, rung.r, 0xBEEF ^ p);
        let mut dummy = OpCounter::new();
        let d2 = d1.scalar_mul_u128(12345 % rung.r, &rung.curve, &mut dummy);

        // Off-curve mutation
        let mut mutated = d2;
        mutated.v.c[0] = (mutated.v.c[0] + 1) % p;
        mutated.v.normalize();
        let o1 = solve(
            SolverMethod::LeadG7L4DiffDescentImplicit2Core,
            &rung.curve,
            &d1,
            &mutated,
            rung.r,
            0xBAD1,
        );
        neg_total += 1;
        if !o1.solved && o1.witness.is_none() {
            neg_rejected += 1;
        }

        // Non-subgroup divisor (valid on curve, order does not divide r)
        let non_sub = loop {
            let cand = sample_random_divisor(&rung.curve, &mut rng_neg, &mut dummy);
            if !cand
                .scalar_mul_u128(rung.r, &rung.curve, &mut dummy)
                .is_identity()
            {
                break cand;
            }
        };
        let o2 = solve(
            SolverMethod::LeadG7L2PencilSieve,
            &rung.curve,
            &d1,
            &non_sub,
            rung.r,
            0xBAD2,
        );
        neg_total += 1;
        if !o2.solved && o2.witness.is_none() {
            neg_rejected += 1;
        }

        // Identity base d1
        let o3 = solve(
            SolverMethod::LeadG7L1Quad2Lp,
            &rung.curve,
            &Divisor7::identity(p),
            &d2,
            rung.r,
            0xBAD3,
        );
        neg_total += 1;
        if !o3.solved && o3.witness.is_none() {
            neg_rejected += 1;
        }

        // Wrong modulus r + 2
        let o4 = solve(
            SolverMethod::LeadG7L3Tuple8Zeta15,
            &rung.curve,
            &d1,
            &d2,
            rung.r + 2,
            0xBAD4,
        );
        neg_total += 1;
        if !o4.solved && o4.witness.is_none() {
            neg_rejected += 1;
        }
    }
    assert_eq!(neg_total, neg_rejected);

    // 3. Deterministic replay control across all 10 methods at `p = 31`.
    let rung31 = select_canonical_rung(31);
    let d1_31 =
        generate_subgroup_basis(&rung31.curve, rung31.order.jac_order_u128, rung31.r, 0xFE31);
    let mut dummy = OpCounter::new();
    let sec31 = 65_431u128 % rung31.r;
    let d2_31 = d1_31.scalar_mul_u128(sec31, &rung31.curve, &mut dummy);
    let mut replay_exact = 0usize;
    for &method in &ALL_METHODS {
        let a = solve(method, &rung31.curve, &d1_31, &d2_31, rung31.r, 0xFACE_0031);
        let b = solve(method, &rung31.curve, &d1_31, &d2_31, rung31.r, 0xFACE_0031);
        assert!(a.solved && a.witness == Some(sec31));
        if a.witness == b.witness
            && a.phase_ops == b.phase_ops
            && a.candidates_tested == b.candidates_tested
            && a.relations_collected == b.relations_collected
        {
            replay_exact += 1;
        }
    }
    assert_eq!(replay_exact, ALL_METHODS.len());

    format!(
        concat!(
            "  \"controls\": {{\n",
            "    \"aa_control\": {{\n",
            "      \"p\": 61,\n",
            "      \"method\": \"G7-L2-PencilSieve\",\n",
            "      \"paired_seeds\": 5,\n",
            "      \"arm_a_median_fpm\": {},\n",
            "      \"arm_b_median_fpm\": {},\n",
            "      \"ratio_a_over_b\": {:.4}\n",
            "    }},\n",
            "    \"negative_controls\": {{\n",
            "      \"total\": {},\n",
            "      \"cleanly_rejected\": {}\n",
            "    }},\n",
            "    \"deterministic_replay\": {{\n",
            "      \"methods_tested\": {},\n",
            "      \"bitwise_exact\": {}\n",
            "    }}\n",
            "  }}"
        ),
        med_a,
        med_b,
        aa_ratio,
        neg_total,
        neg_rejected,
        ALL_METHODS.len(),
        replay_exact
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let out_path = if args.len() >= 3 && args[1] == "--out" {
        PathBuf::from(&args[2])
    } else {
        PathBuf::from("receipts/genus7_campaign.json")
    };

    let mut rung_blocks = Vec::new();
    let mut total_verified = 0usize;
    let mut total_attempted = 0usize;

    for &p in &RUNG_PRIMES {
        let rung = select_canonical_rung(p);
        let (block, ver, att) = run_rung(&rung);
        rung_blocks.push(block);
        total_verified += ver;
        total_attempted += att;
    }

    let (general_json, general_verified) = run_general_dense_control();
    let controls_json = run_controls();

    let full_json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_point_splitting_g7_20261204\",\n",
            "  \"genus\": 7,\n",
            "  \"fpm_formula\": \"fmul + fsqr + 10 * finv\",\n",
            "  \"coordinate_only\": true,\n",
            "  \"kb_receipts\": [\n",
            "    \"source:4b5890d7ce9410cf4c1f9a5b264e617d\",\n",
            "    \"source:7941c3f458dce0001ddcd14423fa8e84\",\n",
            "    \"source:4daa0de1a067796c4272d7d48ddb30f4\",\n",
            "    \"source:0550a958dcd2a68327a2ef3fb26ad575\"\n",
            "  ],\n",
            "  \"summary\": {{\n",
            "    \"kummer_rungs\": {},\n",
            "    \"seeds_per_rung\": {},\n",
            "    \"live_kummer_verified\": {},\n",
            "    \"live_kummer_attempted\": {},\n",
            "    \"live_general_dense_verified\": {},\n",
            "    \"total_verified_recoveries\": {}\n",
            "  }},\n",
            "  \"kummer_ladder\": [\n",
            "{}\n",
            "  ],\n",
            "  \"general_dense_curves\": [\n",
            "{}\n",
            "  ],\n",
            "{}\n",
            "}}\n"
        ),
        RUNG_PRIMES.len(),
        SEEDS_PER_RUNG,
        total_verified,
        total_attempted,
        general_verified,
        total_verified + general_verified,
        rung_blocks.join(",\n"),
        general_json,
        controls_json
    );

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create receipts directory");
        }
    }
    fs::write(&out_path, full_json).expect("write campaign JSON receipt");
    eprintln!(
        "Wrote {} ({} total verified coordinate-only recoveries).",
        out_path.display(),
        total_verified + general_verified
    );
}
