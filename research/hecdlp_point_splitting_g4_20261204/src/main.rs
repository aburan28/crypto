//! Pure-Rust Genus-4 (`g = 4`) campaign driver and deterministic JSON receipt generator.
//! Writes `/Volumes/SSD990/hecdlp-g4/research/hecdlp_point_splitting_g4_20261204/receipts/genus4_campaign.json`.

use hecdlp_point_splitting_g4::field::{FieldTables, OpCounter, Rng64};
use hecdlp_point_splitting_g4::order::{
    select_cyclic_rung, select_general_nonic_rung, CertifiedOrder,
};
use hecdlp_point_splitting_g4::sample_challenge;
use hecdlp_point_splitting_g4::solvers::{solve, SolveReceipt, SolverMethod};
use hecdlp_point_splitting_g4::split::{
    split_baseline_pellet_cz, split_ferrari_and_quad1lp, split_ferrari_zero_cz, SplitOutcome,
};
use std::fs;
use std::path::Path;
use std::time::Instant;

const SEEDS_PER_RUNG: usize = 5;

#[derive(Clone, Debug)]
struct SplitBenchRow {
    p: u64,
    divisors_tested: u64,
    pellet_survivors: u64,
    true_0lp_splits: u64,
    pellet_false_positive_pct: f64,
    quad_1lp_splits: u64,
    quad_over_0lp_ratio: f64,
    baseline_fpm_per_cand: f64,
    ferrari_fpm_per_cand: f64,
    ferrari_speedup_x: f64,
    quad1lp_fpm_per_cand: f64,
    baseline_fpm_per_rel: f64,
    ferrari_fpm_per_rel: f64,
    quad1lp_fpm_per_raw_rel: f64,
}

#[derive(Clone, Debug)]
struct RungMethodSummary {
    method: &'static str,
    solved: usize,
    total: usize,
    median_fpm: u64,
    mean_fpm: u64,
    median_setup_fpm: u64,
    median_rel_fpm: u64,
    median_ind_fpm: u64,
    median_la_fpm: u64,
    median_verify_fpm: u64,
    median_finv: u64,
    median_group_ops: u64,
    median_fb_cols: usize,
    median_relations: usize,
    median_core_cols: usize,
    median_core_nnz: usize,
    median_row_weight_x100: u64,
}

#[derive(Clone, Debug)]
struct RungSummary {
    family: &'static str,
    p: u64,
    curve_desc: String,
    jacobian_order: u128,
    subgroup_r: u128,
    cofactor: u128,
    analytic_rho_neg_fpm: u64,
    analytic_rho_auto18_fpm: Option<u64>,
    methods: Vec<RungMethodSummary>,
}

fn median_u64(mut v: Vec<u64>) -> u64 {
    if v.is_empty() {
        return 0;
    }
    v.sort_unstable();
    v[v.len() / 2]
}

fn median_usize(mut v: Vec<usize>) -> usize {
    if v.is_empty() {
        return 0;
    }
    v.sort_unstable();
    v[v.len() / 2]
}

fn summarize_receipts(method: &'static str, recs: &[SolveReceipt]) -> RungMethodSummary {
    let total = recs.len();
    let solved = recs.iter().filter(|r| r.certified).count();
    let fpms: Vec<u64> = recs.iter().map(SolveReceipt::total_fpm).collect();
    let sum_fpm: u128 = fpms.iter().map(|&x| u128::from(x)).sum();
    let mean_fpm = if total > 0 {
        (sum_fpm / (total as u128)) as u64
    } else {
        0
    };
    RungMethodSummary {
        method,
        solved,
        total,
        median_fpm: median_u64(fpms),
        mean_fpm,
        median_setup_fpm: median_u64(recs.iter().map(|r| r.setup_ops.fpm()).collect()),
        median_rel_fpm: median_u64(recs.iter().map(|r| r.rel_ops.fpm()).collect()),
        median_ind_fpm: median_u64(recs.iter().map(|r| r.ind_ops.fpm()).collect()),
        median_la_fpm: median_u64(recs.iter().map(|r| r.la_ops.fpm()).collect()),
        median_verify_fpm: median_u64(recs.iter().map(|r| r.verify_ops.fpm()).collect()),
        median_finv: median_u64(recs.iter().map(|r| r.total_ops.finv).collect()),
        median_group_ops: median_u64(
            recs.iter()
                .map(|r| r.group_adds + r.group_doubles)
                .collect(),
        ),
        median_fb_cols: median_usize(recs.iter().map(|r| r.fb_cols).collect()),
        median_relations: median_usize(recs.iter().map(|r| r.relations_collected).collect()),
        median_core_cols: median_usize(recs.iter().map(|r| r.la_stats.core_cols).collect()),
        median_core_nnz: median_usize(recs.iter().map(|r| r.la_stats.core_nnz).collect()),
        median_row_weight_x100: median_u64(
            recs.iter()
                .map(|r| r.la_stats.mean_row_weight_x100)
                .collect(),
        ),
    }
}

fn measure_cantor_step_fpm(
    curve: &hecdlp_point_splitting_g4::curve::Curve4,
    tables: &FieldTables,
) -> f64 {
    let mut rng = Rng64::new(0x57E9_C057 ^ curve.p());
    let mut init_ops = OpCounter::default();
    let mut acc = curve.random_divisor(&tables.sqrt, &mut rng, &mut init_ops);
    let step = curve.random_divisor(&tables.sqrt, &mut rng, &mut init_ops);
    let mut ops = OpCounter::default();
    let n = 256u64;
    for _ in 0..n {
        acc = curve.add(&acc, &step, &mut ops);
    }
    let _ = acc;
    (ops.fpm() as f64) / (n as f64)
}

fn run_splitting_microbench(primes: &[u64]) -> Vec<SplitBenchRow> {
    let mut rows = Vec::new();
    let n_cands = 4_000u64;

    for &p in primes {
        let (curve, tables, _) = select_cyclic_rung(p, 100, u128::MAX).expect("cyclic rung");
        let mut rng = Rng64::new(0x5911_7B34 ^ p);
        let mut init_ops = OpCounter::default();
        let mut cur = curve.random_divisor(&tables.sqrt, &mut rng, &mut init_ops);
        let step = curve.random_divisor(&tables.sqrt, &mut rng, &mut init_ops);

        let mut divs = Vec::with_capacity(n_cands as usize);
        while (divs.len() as u64) < n_cands {
            cur = curve.add(&cur, &step, &mut init_ops);
            if cur.deg == 4 {
                divs.push(cur);
            }
        }

        let mut ops_base = OpCounter::default();
        let mut ops_ferr = OpCounter::default();
        let mut ops_quad = OpCounter::default();
        let mut cz_rng = Rng64::new(0xC200_5EED ^ p);

        let mut pellet_survivors = 0u64;
        let mut true_0lp = 0u64;
        let mut quad_1lp = 0u64;

        for d in &divs {
            let (u, v) = curve.unpack(d);
            match split_baseline_pellet_cz(&tables, &u, &mut cz_rng, &mut ops_base) {
                SplitOutcome::Rejected { prefilter_rejected } => {
                    if !prefilter_rejected {
                        pellet_survivors += 1;
                    }
                }
                SplitOutcome::LinearRoots(ref rs) => {
                    pellet_survivors += 1;
                    if rs.len() == 4 {
                        true_0lp += 1;
                    }
                }
                SplitOutcome::Quad1Lp { .. } => {}
            }

            let f_out = split_ferrari_zero_cz(&tables, &u, &mut ops_ferr);
            if let SplitOutcome::LinearRoots(ref rs) = f_out {
                assert_eq!(rs.len(), 4);
            }

            let q_out = split_ferrari_and_quad1lp(&tables, &u, &v, &mut ops_quad);
            if let SplitOutcome::Quad1Lp { .. } = q_out {
                quad_1lp += 1;
            }
        }

        let pellet_fp_pct = if pellet_survivors > 0 {
            100.0 * ((pellet_survivors - true_0lp) as f64) / (pellet_survivors as f64)
        } else {
            0.0
        };
        let base_per_cand = (ops_base.fpm() as f64) / (n_cands as f64);
        let ferr_per_cand = (ops_ferr.fpm() as f64) / (n_cands as f64);
        let quad_per_cand = (ops_quad.fpm() as f64) / (n_cands as f64);
        let raw_quad_total = (true_0lp + quad_1lp).max(1) as f64;

        rows.push(SplitBenchRow {
            p,
            divisors_tested: n_cands,
            pellet_survivors,
            true_0lp_splits: true_0lp,
            pellet_false_positive_pct: pellet_fp_pct,
            quad_1lp_splits: quad_1lp,
            quad_over_0lp_ratio: (quad_1lp as f64) / (true_0lp.max(1) as f64),
            baseline_fpm_per_cand: base_per_cand,
            ferrari_fpm_per_cand: ferr_per_cand,
            ferrari_speedup_x: base_per_cand / ferr_per_cand.max(1e-9),
            quad1lp_fpm_per_cand: quad_per_cand,
            baseline_fpm_per_rel: (ops_base.fpm() as f64) / (true_0lp.max(1) as f64),
            ferrari_fpm_per_rel: (ops_ferr.fpm() as f64) / (true_0lp.max(1) as f64),
            quad1lp_fpm_per_raw_rel: (ops_quad.fpm() as f64) / raw_quad_total,
        });
    }
    rows
}

fn format_curve_desc(curve: &hecdlp_point_splitting_g4::curve::Curve4) -> String {
    if let Some(a) = curve.cyclic_a {
        format!("y^2 = x^9 + {a}")
    } else {
        format!(
            "y^2 = x^9 + {}x^8 + {}x^7 + ... + {}",
            curve.f.c[8], curve.f.c[7], curve.f.c[0]
        )
    }
}

fn evaluate_rung(
    family: &'static str,
    curve: &hecdlp_point_splitting_g4::curve::Curve4,
    tables: &FieldTables,
    cert: &CertifiedOrder,
    methods: &[SolverMethod],
    seed_tag: u64,
) -> RungSummary {
    let p = curve.p();
    let challenges: Vec<_> = (0..SEEDS_PER_RUNG)
        .map(|s| {
            let iseed = seed_tag
                .wrapping_add((p << 16) ^ ((s as u64 + 1).wrapping_mul(0x517C_C1B7_2722_0A95)));
            sample_challenge(curve, tables, cert, iseed).expect("challenge")
        })
        .collect();

    let step_fpm = measure_cantor_step_fpm(curve, tables);
    let pi = std::f64::consts::PI;
    let rf = cert.r as f64;
    let analytic_rho_neg = (((pi * rf / 4.0).sqrt()) * (step_fpm + 12.0)).round() as u64;
    let analytic_rho_auto18 = curve
        .cyclic_a
        .map(|_| (((pi * rf / 36.0).sqrt()) * (step_fpm + 95.0)).round() as u64);

    let mut method_rows = Vec::with_capacity(methods.len());
    for &method in methods {
        let mut recs = Vec::with_capacity(SEEDS_PER_RUNG);
        for (idx, chal) in challenges.iter().enumerate() {
            let solver_seed =
                0x2026_1204_0000_u64.wrapping_add((p << 8) ^ (idx as u64 * 0x9E37_79B9));
            let rec = solve(&chal.curve, &chal.d1, &chal.d2, cert.r, solver_seed, method);
            assert!(
                rec.certified && rec.recovered == Some(chal.scalar_witness),
                "solver {} failed at family={family}, p={p}, seed_idx={idx}: got {:?}",
                method.name(),
                rec.recovered
            );
            recs.push(rec);
        }
        method_rows.push(summarize_receipts(method.name(), &recs));
    }

    RungSummary {
        family,
        p,
        curve_desc: format_curve_desc(curve),
        jacobian_order: cert.order,
        subgroup_r: cert.r,
        cofactor: cert.cofactor,
        analytic_rho_neg_fpm: analytic_rho_neg,
        analytic_rho_auto18_fpm: analytic_rho_auto18,
        methods: method_rows,
    }
}

fn slope_log_log(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|x| x.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|y| y.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in lx.iter().zip(ly.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    num / den.max(1e-12)
}

fn main() {
    let t0 = Instant::now();

    let cyclic_primes = [109u64, 199, 397, 739, 1459];
    let general_primes = [83u64, 127, 251, 509, 1021];

    // 1. Point-splitting micro-benchmark across all 5 cyclic primes:
    let split_rows = run_splitting_microbench(&cyclic_primes);

    // 2. Primary 5-prime Cyclic Jacobi-sum Ladder (5 seeds/rung = 25 challenges):
    let cyclic_methods = [
        SolverMethod::BaselineIcFull,
        SolverMethod::BaselineIc2LpTree,
        SolverMethod::LeadG4L1aFerrariFull,
        SolverMethod::LeadG4L1aFerrari2Lp,
        SolverMethod::LeadG4L1bQuad1Lp,
        SolverMethod::LeadG4L2Sieve2Lp,
        SolverMethod::LeadG4L3BatchWied2Core,
        SolverMethod::LeadG4L4ZetaFold,
        SolverMethod::LeadG4L4ZetaSieve,
        SolverMethod::BaselineRhoNeg,
        SolverMethod::BaselineRhoAuto,
    ];
    let mut cyclic_rungs = Vec::with_capacity(cyclic_primes.len());
    for &p in &cyclic_primes {
        let min_r = ((p as u128) * (p as u128)) / 2;
        let (curve, tables, cert) =
            select_cyclic_rung(p, min_r, u128::MAX).expect("select cyclic rung");
        cyclic_rungs.push(evaluate_rung(
            "cyclic_x9_plus_a",
            &curve,
            &tables,
            &cert,
            &cyclic_methods,
            0xC4C1_0001,
        ));
    }

    // 3. 5-prime General Monic Nonic Ladder (5 seeds/rung = 25 challenges):
    let general_ic_methods = [
        SolverMethod::BaselineIcFull,
        SolverMethod::BaselineIc2LpTree,
        SolverMethod::LeadG4L1aFerrariFull,
        SolverMethod::LeadG4L1bQuad1Lp,
        SolverMethod::LeadG4L2Sieve2Lp,
        SolverMethod::LeadG4L3BatchWied2Core,
    ];
    let general_with_rho = [
        SolverMethod::BaselineIcFull,
        SolverMethod::BaselineIc2LpTree,
        SolverMethod::LeadG4L1aFerrariFull,
        SolverMethod::LeadG4L1bQuad1Lp,
        SolverMethod::LeadG4L2Sieve2Lp,
        SolverMethod::LeadG4L3BatchWied2Core,
        SolverMethod::BaselineRhoNeg,
    ];
    let mut general_rungs = Vec::with_capacity(general_primes.len());
    for &p in &general_primes {
        let min_r = (p as u128).pow(3) / 4;
        let (curve, tables, cert) =
            select_general_nonic_rung(p, 0x777, min_r, u128::MAX).expect("select general nonic");
        // Run empirical Pollard rho on p <= 251 (where sqrt(r) <= 65k steps); on p in {509, 1021}
        // (#J ~ 6.7e10 .. 1.09e12), analytical rho FPM is recorded while all 6 IC arms solve 100%!
        let methods_slice: &[SolverMethod] = if p <= 251 {
            &general_with_rho
        } else {
            &general_ic_methods
        };
        general_rungs.push(evaluate_rung(
            "general_monic_nonic",
            &curve,
            &tables,
            &cert,
            methods_slice,
            0x6E4E_0002,
        ));
    }

    // 4. Scientific Controls:
    // 4a. Paired A/A Control (independent solver seeds on Baseline-IC-Full across all 5 cyclic rungs = 25 pairs):
    let mut aa_ratios = Vec::with_capacity(cyclic_primes.len() * SEEDS_PER_RUNG);
    let mut replay_checks_passed = 0usize;
    let mut negative_off_curve_rejected = 0usize;
    let mut negative_nonsub_rejected = 0usize;

    for &p in &cyclic_primes {
        let min_r = ((p as u128) * (p as u128)) / 2;
        let (curve, tables, cert) = select_cyclic_rung(p, min_r, u128::MAX).unwrap();
        for s in 0..SEEDS_PER_RUNG {
            let chal =
                sample_challenge(&curve, &tables, &cert, 0xAA00_0000 ^ (p << 8) ^ (s as u64))
                    .unwrap();
            let a1 = solve(
                &chal.curve,
                &chal.d1,
                &chal.d2,
                cert.r,
                0x1111_2222 + s as u64,
                SolverMethod::BaselineIcFull,
            );
            let a2 = solve(
                &chal.curve,
                &chal.d1,
                &chal.d2,
                cert.r,
                0x8888_9999 + s as u64,
                SolverMethod::BaselineIcFull,
            );
            assert!(a1.certified && a2.certified);
            aa_ratios.push((a1.total_fpm() as f64) / (a2.total_fpm() as f64));
        }

        // Bitwise deterministic replay across all 4 leads on s = 0:
        let chal0 = sample_challenge(&curve, &tables, &cert, 0xCE91_A700 ^ p).unwrap();
        for m in [
            SolverMethod::LeadG4L1aFerrariFull,
            SolverMethod::LeadG4L2Sieve2Lp,
            SolverMethod::LeadG4L3BatchWied2Core,
            SolverMethod::LeadG4L4ZetaFold,
        ] {
            let r1 = solve(&chal0.curve, &chal0.d1, &chal0.d2, cert.r, 0x5EED_CAFE, m);
            let r2 = solve(&chal0.curve, &chal0.d1, &chal0.d2, cert.r, 0x5EED_CAFE, m);
            assert_eq!(r1.recovered, Some(chal0.scalar_witness));
            assert_eq!(r1.recovered, r2.recovered);
            assert_eq!(r1.total_ops, r2.total_ops);
            assert_eq!(r1.relations_collected, r2.relations_collected);
            replay_checks_passed += 1;
        }

        // Negative controls (off-curve mutated target + non-subgroup Jacobian target):
        let mut bad_off = chal0.d2;
        bad_off.v[0] = (bad_off.v[0] + 1) % p;
        for m in [
            SolverMethod::BaselineIcFull,
            SolverMethod::LeadG4L2Sieve2Lp,
            SolverMethod::LeadG4L4ZetaFold,
        ] {
            let res = solve(&curve, &chal0.d1, &bad_off, cert.r, 77, m);
            assert!(!res.certified && res.recovered.is_none());
            negative_off_curve_rejected += 1;
        }

        if cert.cofactor > 1 {
            let mut rng = Rng64::new(0xBAD5_0B64 ^ p);
            let mut ops = OpCounter::default();
            for _ in 0..64 {
                let cand = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
                if !curve.scalar_mul(&cand, cert.r, &mut ops).is_identity() {
                    for m in [
                        SolverMethod::BaselineIcFull,
                        SolverMethod::LeadG4L2Sieve2Lp,
                        SolverMethod::LeadG4L4ZetaFold,
                    ] {
                        let res = solve(&curve, &chal0.d1, &cand, cert.r, 77, m);
                        assert!(!res.certified && res.recovered.is_none());
                        negative_nonsub_rejected += 1;
                    }
                    break;
                }
            }
        }
    }

    aa_ratios.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let aa_median_ratio = aa_ratios[aa_ratios.len() / 2];

    // Empirical log-log scaling slopes across the 5 general primes {83, 127, 251, 509, 1021}:
    let gen_ps: Vec<f64> = general_rungs.iter().map(|r| r.p as f64).collect();
    let extract_series = |rungs: &[RungSummary], mname: &str| -> Vec<f64> {
        rungs
            .iter()
            .map(|rg| {
                rg.methods
                    .iter()
                    .find(|m| m.method == mname)
                    .map(|m| m.median_fpm as f64)
                    .unwrap_or(1.0)
            })
            .collect()
    };
    let slope_gen_base_full =
        slope_log_log(&gen_ps, &extract_series(&general_rungs, "Baseline-IC-Full"));
    let slope_gen_l2_sieve =
        slope_log_log(&gen_ps, &extract_series(&general_rungs, "G4-L2-Sieve-2LP"));
    let slope_gen_l3_2core = slope_log_log(
        &gen_ps,
        &extract_series(&general_rungs, "G4-L3-BatchWied-2Core"),
    );
    let slope_gen_rho_analytic = slope_log_log(
        &gen_ps,
        &general_rungs
            .iter()
            .map(|r| r.analytic_rho_neg_fpm as f64)
            .collect::<Vec<_>>(),
    );

    let cyc_ps: Vec<f64> = cyclic_rungs.iter().map(|r| r.p as f64).collect();
    let slope_cyc_l4_fold =
        slope_log_log(&cyc_ps, &extract_series(&cyclic_rungs, "G4-L4-Zeta9-Fold"));
    let slope_cyc_l4_sieve =
        slope_log_log(&cyc_ps, &extract_series(&cyclic_rungs, "G4-L4-Zeta9-Sieve"));

    let wall_secs = t0.elapsed().as_secs_f64();

    // Emit clean deterministic JSON receipt:
    let json = render_campaign_json(
        wall_secs,
        &split_rows,
        &cyclic_rungs,
        &general_rungs,
        aa_median_ratio,
        replay_checks_passed,
        negative_off_curve_rejected,
        negative_nonsub_rejected,
        slope_gen_base_full,
        slope_gen_l2_sieve,
        slope_gen_l3_2core,
        slope_gen_rho_analytic,
        slope_cyc_l4_fold,
        slope_cyc_l4_sieve,
    );

    let args: Vec<String> = std::env::args().collect();
    let out_path = if args.len() >= 3 && args[1] == "--out" {
        Path::new(&args[2]).to_path_buf()
    } else if args.len() >= 2 {
        Path::new(&args[1]).to_path_buf()
    } else {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("receipts/genus4_campaign.json")
    };
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create receipts dir");
        }
    }
    fs::write(&out_path, &json).expect("write genus4_campaign.json");

    println!(
        "Genus-4 campaign completed in {:.2}s -> {}",
        wall_secs,
        out_path.display()
    );
    println!(
        "Slopes (general p=83..1021): Baseline-IC-Full={:.3}, G4-L2-Sieve-2LP={:.3}, G4-L3-BatchWied-2Core={:.3}, Analytic-Rho={:.3}",
        slope_gen_base_full, slope_gen_l2_sieve, slope_gen_l3_2core, slope_gen_rho_analytic
    );
    println!(
        "Slopes (cyclic p=109..1459): G4-L4-Zeta9-Fold={:.3}, G4-L4-Zeta9-Sieve={:.3}; A/A median={:.4}, replays={}, neg_off={}, neg_sub={}",
        slope_cyc_l4_fold,
        slope_cyc_l4_sieve,
        aa_median_ratio,
        replay_checks_passed,
        negative_off_curve_rejected,
        negative_nonsub_rejected
    );
}

#[allow(clippy::too_many_arguments)]
fn render_campaign_json(
    wall_secs: f64,
    split_rows: &[SplitBenchRow],
    cyclic_rungs: &[RungSummary],
    general_rungs: &[RungSummary],
    aa_median_ratio: f64,
    replay_checks_passed: usize,
    negative_off_curve_rejected: usize,
    negative_nonsub_rejected: usize,
    slope_gen_base_full: f64,
    slope_gen_l2_sieve: f64,
    slope_gen_l3_2core: f64,
    slope_gen_rho_analytic: f64,
    slope_cyc_l4_fold: f64,
    slope_cyc_l4_sieve: f64,
) -> String {
    let mut s = String::with_capacity(32_768);
    s.push_str("{\n");
    s.push_str("  \"schema\": \"hecdlp.genus4.campaign/v1\",\n");
    s.push_str("  \"genus\": 4,\n");
    s.push_str("  \"cost_metric\": \"FPM = fmul + fsqr + 10*finv\",\n");
    s.push_str(&format!("  \"seeds_per_rung\": {SEEDS_PER_RUNG},\n"));
    s.push_str(&format!("  \"wall_seconds\": {wall_secs:.4},\n"));

    s.push_str("  \"controls\": {\n");
    s.push_str(&format!(
        "    \"aa_paired_median_fpm_ratio\": {aa_median_ratio:.6},\n"
    ));
    s.push_str(&format!(
        "    \"bitwise_deterministic_replays_passed\": {replay_checks_passed},\n"
    ));
    s.push_str(&format!(
        "    \"negative_off_curve_rejected\": {negative_off_curve_rejected},\n"
    ));
    s.push_str(&format!(
        "    \"negative_non_subgroup_rejected\": {negative_nonsub_rejected}\n"
    ));
    s.push_str("  },\n");

    s.push_str("  \"empirical_log_p_slopes\": {\n");
    s.push_str(&format!(
        "    \"general_baseline_ic_full\": {slope_gen_base_full:.4},\n"
    ));
    s.push_str(&format!(
        "    \"general_g4_l2_sieve_2lp\": {slope_gen_l2_sieve:.4},\n"
    ));
    s.push_str(&format!(
        "    \"general_g4_l3_batch_wied_2core\": {slope_gen_l3_2core:.4},\n"
    ));
    s.push_str(&format!(
        "    \"general_rho_neg_analytic\": {slope_gen_rho_analytic:.4},\n"
    ));
    s.push_str(&format!(
        "    \"cyclic_g4_l4_zeta9_fold\": {slope_cyc_l4_fold:.4},\n"
    ));
    s.push_str(&format!(
        "    \"cyclic_g4_l4_zeta9_sieve\": {slope_cyc_l4_sieve:.4}\n"
    ));
    s.push_str("  },\n");

    s.push_str("  \"splitting_microbench\": [\n");
    for (idx, r) in split_rows.iter().enumerate() {
        let comma = if idx + 1 < split_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"p\": {}, \"divisors_tested\": {}, \"pellet_survivors\": {}, \"true_0lp_splits\": {}, \"pellet_false_positive_pct\": {:.2}, \"quad_1lp_splits\": {}, \"quad_over_0lp_ratio\": {:.3}, \"baseline_fpm_per_cand\": {:.2}, \"ferrari_fpm_per_cand\": {:.2}, \"ferrari_speedup_x\": {:.3}, \"quad1lp_fpm_per_cand\": {:.2}, \"baseline_fpm_per_rel\": {:.1}, \"ferrari_fpm_per_rel\": {:.1}, \"quad1lp_fpm_per_raw_rel\": {:.1}}}{}\n",
            r.p,
            r.divisors_tested,
            r.pellet_survivors,
            r.true_0lp_splits,
            r.pellet_false_positive_pct,
            r.quad_1lp_splits,
            r.quad_over_0lp_ratio,
            r.baseline_fpm_per_cand,
            r.ferrari_fpm_per_cand,
            r.ferrari_speedup_x,
            r.quad1lp_fpm_per_cand,
            r.baseline_fpm_per_rel,
            r.ferrari_fpm_per_rel,
            r.quad1lp_fpm_per_raw_rel,
            comma
        ));
    }
    s.push_str("  ],\n");

    let write_rungs = |s: &mut String, key: &str, rungs: &[RungSummary], trailing_comma: bool| {
        s.push_str(&format!("  \"{key}\": [\n"));
        for (ri, rg) in rungs.iter().enumerate() {
            s.push_str("    {\n");
            s.push_str(&format!("      \"family\": \"{}\",\n", rg.family));
            s.push_str(&format!("      \"p\": {},\n", rg.p));
            s.push_str(&format!("      \"curve\": \"{}\",\n", rg.curve_desc));
            s.push_str(&format!(
                "      \"jacobian_order\": \"{}\",\n",
                rg.jacobian_order
            ));
            s.push_str(&format!("      \"subgroup_r\": \"{}\",\n", rg.subgroup_r));
            s.push_str(&format!("      \"cofactor\": \"{}\",\n", rg.cofactor));
            s.push_str(&format!(
                "      \"analytic_rho_neg_fpm\": {},\n",
                rg.analytic_rho_neg_fpm
            ));
            match rg.analytic_rho_auto18_fpm {
                Some(v) => s.push_str(&format!("      \"analytic_rho_auto18_fpm\": {v},\n")),
                None => s.push_str("      \"analytic_rho_auto18_fpm\": null,\n"),
            }
            s.push_str("      \"methods\": [\n");
            for (mi, m) in rg.methods.iter().enumerate() {
                let mcomma = if mi + 1 < rg.methods.len() { "," } else { "" };
                s.push_str(&format!(
                    "        {{\"method\": \"{}\", \"solved\": {}, \"total\": {}, \"median_fpm\": {}, \"mean_fpm\": {}, \"median_setup_fpm\": {}, \"median_rel_fpm\": {}, \"median_ind_fpm\": {}, \"median_la_fpm\": {}, \"median_verify_fpm\": {}, \"median_finv\": {}, \"median_group_ops\": {}, \"median_fb_cols\": {}, \"median_relations\": {}, \"median_core_cols\": {}, \"median_core_nnz\": {}, \"median_row_weight_x100\": {}}}{}\n",
                    m.method,
                    m.solved,
                    m.total,
                    m.median_fpm,
                    m.mean_fpm,
                    m.median_setup_fpm,
                    m.median_rel_fpm,
                    m.median_ind_fpm,
                    m.median_la_fpm,
                    m.median_verify_fpm,
                    m.median_finv,
                    m.median_group_ops,
                    m.median_fb_cols,
                    m.median_relations,
                    m.median_core_cols,
                    m.median_core_nnz,
                    m.median_row_weight_x100,
                    mcomma
                ));
            }
            s.push_str("      ]\n");
            let rcomma = if ri + 1 < rungs.len() { "," } else { "" };
            s.push_str(&format!("    }}{rcomma}\n"));
        }
        if trailing_comma {
            s.push_str("  ],\n");
        } else {
            s.push_str("  ]\n");
        }
    };

    write_rungs(&mut s, "cyclic_ladder", cyclic_rungs, true);
    write_rungs(&mut s, "general_nonic_ladder", general_rungs, false);
    s.push_str("}\n");
    s
}
