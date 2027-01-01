//! Degree-of-regularity / first-fall-degree PAIR for prime-field block-split
//! point-decomposition systems (study `research/split_dreg_pair_20261231`).
//!
//! For every (plan, seed) cell this reports, from the repository's own
//! instruments and nothing else:
//!
//! - `d_ff`  = `ffd_fp::first_fall_profile(...).first_fall`
//!             (smallest `D` with `hf(D) < hf_pred(D)`),
//! - `d_reg` = `ffd_fp::first_fall_profile(...).extinction`
//!             (smallest `D >= 1` with `hf(D) = 0`),
//! - the same pair on `NULLS` polytope-matched null systems
//!   (`ffd_fp::null_control`),
//! - the operation count and solving degree from
//!   `pdp_split_fp::measure_arm` (`F4Report` fields).
//!
//! Usage: split_dreg_pair_20261231 <master_seed_hex> <nulls> <json_out>

use std::time::Instant;

use crypto_lib::cryptanalysis::ffd_fp::{first_fall_profile, null_control, FallProfile};
use crypto_lib::cryptanalysis::pdp_split_fp::{
    build_split_system, measure_arm, random_slices, Curve,
};

/// SplitMix64: the documented stable stream used for every random choice.
fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Instance seed `i` of the panel, derived from the master seed alone.
fn instance_seed(master: u64, i: u64) -> u64 {
    let mut s = master ^ i.wrapping_mul(0x1234_5678_9ABC_DEF1);
    splitmix64(&mut s)
}

/// Null seed `k` of instance seed `s`, derived from it alone.
fn null_seed(seed: u64, k: u64) -> u64 {
    let mut s = seed ^ 0xA5A5_5A5A_DEAD_BEEF ^ k.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    splitmix64(&mut s)
}

/// Frozen dense-Macaulay cap per variable count (protocol section 5).
fn macaulay_cap(n_vars: usize) -> u32 {
    match n_vars {
        0..=3 => 14,
        4 => 12,
        5 => 8,
        _ => 7,
    }
}

fn opt(v: Option<u32>) -> String {
    match v {
        Some(d) => d.to_string(),
        None => "null".into(),
    }
}

fn profile_json(pr: &FallProfile) -> String {
    let rows: Vec<String> = pr
        .rows
        .iter()
        .map(|r| {
            format!(
                "{{\"degree\":{},\"monomials\":{},\"rank\":{},\"hilbert\":{},\"predicted\":{},\"below\":{}}}",
                r.degree, r.monomials, r.rank, r.hilbert, r.predicted, r.below_prediction
            )
        })
        .collect();
    format!(
        "{{\"d_ff\":{},\"d_reg\":{},\"censored\":{},\"rows\":[{}]}}",
        opt(pr.first_fall),
        opt(pr.extinction),
        pr.censored,
        rows.join(",")
    )
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let master = u64::from_str_radix(args.get(1).map(|s| s.as_str()).unwrap_or("5"), 16)
        .expect("master seed is hex");
    let nulls: u64 = args.get(2).map(|s| s.as_str()).unwrap_or("3").parse().unwrap();
    let out_path = args.get(3).cloned().unwrap_or_else(|| "-".into());

    // Frozen panel (protocol section 5).
    let p = 1009u64;
    let curve = Curve { a: 3, b: 5, p };
    let plans: Vec<(Vec<usize>, usize)> = vec![
        (vec![3], 3),
        (vec![2, 1], 3),
        (vec![4], 2),
        (vec![3, 1], 2),
        (vec![2, 2], 2),
        (vec![2, 1, 1], 2),
    ];
    let max_degree_f4 = 20u32;

    let mut records: Vec<String> = Vec::new();
    let t_all = Instant::now();

    for (plan, n_seeds) in &plans {
        let m: usize = plan.iter().sum();
        for i in 0..*n_seeds as u64 {
            let seed = instance_seed(master, i + 100 * m as u64);
            // Target abscissa: first lifting candidate of the instance stream.
            let mut st = seed;
            let mut x_r = 0u64;
            for _ in 0..(4 * p) {
                let c = splitmix64(&mut st) % p;
                if !curve.lifts(c).is_empty() {
                    x_r = c;
                    break;
                }
            }
            let slices = random_slices(m, p, seed ^ 0x5EED);
            let sys = match build_split_system(plan, curve.a, curve.b, p, x_r, &slices) {
                Ok(s) => s,
                Err(e) => {
                    eprintln!("plan {plan:?} seed {seed:x}: {e}");
                    continue;
                }
            };
            let eqs = sys.equations();
            let cap = macaulay_cap(sys.n_vars);

            let t0 = Instant::now();
            let structured = first_fall_profile(&eqs, sys.n_vars, p, cap);
            let t_struct = t0.elapsed().as_secs_f64();

            let mut null_profiles: Vec<String> = Vec::new();
            for k in 0..nulls {
                let ns = null_seed(seed, k);
                let nullsys = null_control(&eqs, p, ns);
                let pr = first_fall_profile(&nullsys, sys.n_vars, p, cap);
                null_profiles.push(format!(
                    "{{\"seed\":\"{ns:016x}\",\"profile\":{}}}",
                    profile_json(&pr)
                ));
            }

            let t1 = Instant::now();
            let arm = measure_arm(&sys, &curve, x_r, max_degree_f4);
            let t_f4 = t1.elapsed().as_secs_f64();

            records.push(format!(
                "{{\"plan\":\"{}\",\"m\":{},\"seed\":\"{seed:016x}\",\"x_r\":{x_r},\
\"n_vars\":{},\"n_equations\":{},\"input_degree\":{},\"macaulay_cap\":{cap},\
\"equation_degrees\":{:?},\"structured\":{},\"nulls\":[{}],\
\"f4\":{{\"solving_degree\":{},\"solving_degree_max\":{},\"degree_reached\":{},\
\"field_ops\":{},\"max_cols\":{},\"timed_out\":{},\"pairs_above_bound\":{},\
\"inconsistent\":{},\"solutions\":{},\"verified\":{},\"extraction_capped\":{}}},\
\"secs\":{{\"structured\":{:.3},\"f4\":{:.3}}}}}",
                plan.iter().map(|s| s.to_string()).collect::<Vec<_>>().join("+"),
                m,
                sys.n_vars,
                sys.n_equations(),
                sys.input_degree(),
                eqs.iter()
                    .map(|f| f.iter().map(|(e, _)| e.iter().sum::<u32>()).max().unwrap_or(0))
                    .collect::<Vec<u32>>(),
                profile_json(&structured),
                null_profiles.join(","),
                arm.solving_degree,
                arm.solving_degree_max,
                arm.degree_reached,
                arm.field_ops,
                arm.max_cols_to_solution,
                arm.timed_out,
                arm.pairs_above_bound,
                arm.inconsistent,
                arm.solutions,
                arm.verified_decompositions,
                arm.extraction_capped,
                t_struct,
                t_f4
            ));
            eprintln!(
                "[{:6.1}s] plan {:?} seed {seed:016x} n={} cap={cap} d_ff={} d_reg={} sd_max={} ops={} (prof {:.1}s, f4 {:.1}s)",
                t_all.elapsed().as_secs_f64(),
                plan,
                sys.n_vars,
                opt(structured.first_fall),
                opt(structured.extinction),
                arm.solving_degree_max,
                arm.field_ops,
                t_struct,
                t_f4
            );
        }
    }

    let json = format!(
        "{{\"schema\":\"split-dreg-pair/v1\",\"master_seed\":\"{master:016x}\",\"nulls\":{nulls},\
\"p\":{p},\"a\":{},\"b\":{},\"max_degree_f4\":{max_degree_f4},\"records\":[{}]}}\n",
        curve.a,
        curve.b,
        records.join(",")
    );
    if out_path == "-" {
        print!("{json}");
    } else {
        std::fs::write(&out_path, json).expect("write json");
        eprintln!("wrote {out_path}");
    }
}
