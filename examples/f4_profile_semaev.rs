//! Profile the in-house F4 (`cryptanalysis::f4_fp`) on one Semaev decomposition system.
//!
//! Input: the JSON system format of `split_semaev_f4` (`p`, `n_vars`, `polys`,
//! `max_degree`, `deadline_s`). Modes:
//! - `solve`: `f4_fp::solve`, printing the phase breakdown of `SolveReport` (F4, root
//!   selection, specialisation, traversal, final filter).
//! - `gb`: `f4_fp::f4` alone (degree-bounded grevlex basis, interreduced), with the
//!   per-step run log, so it can be compared like for like with `msolve -g 2`.
//!
//! ```text
//! cargo run --release --example f4_profile_semaev -- solve|gb system.json
//! ```

use crypto_lib::cryptanalysis::f4_fp::{self, F4Options, Ordering, Poly};
use serde_json::{json, Value};
use std::time::{Duration, Instant};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(
        args.len() == 3,
        "usage: f4_profile_semaev solve|gb system.json"
    );
    let v: Value =
        serde_json::from_str(&std::fs::read_to_string(&args[2]).expect("read")).expect("json");
    let p = v["p"].as_u64().expect("p");
    let n = v["n_vars"].as_u64().expect("n_vars") as usize;
    let input: Vec<Poly> = v["polys"]
        .as_array()
        .expect("polys")
        .iter()
        .map(|poly| {
            let terms: Vec<(Vec<u32>, u64)> = poly
                .as_array()
                .expect("poly")
                .iter()
                .map(|t| {
                    let e: Vec<u32> = t[0]
                        .as_array()
                        .expect("exps")
                        .iter()
                        .map(|x| x.as_u64().expect("e") as u32)
                        .collect();
                    (e, t[1].as_u64().expect("coef") % p)
                })
                .collect();
            f4_fp::normalise(&terms, p, Ordering::Grevlex)
        })
        .collect();
    let mut opts = F4Options::new(
        Ordering::Grevlex,
        v["max_degree"].as_u64().expect("D") as u32,
    );
    opts.deadline =
        Some(Instant::now() + Duration::from_secs_f64(v["deadline_s"].as_f64().expect("deadline")));
    let out = match args[1].as_str() {
        "solve" => {
            let t = Instant::now();
            let r = f4_fp::solve(&input, n, p, &opts);
            let wall = t.elapsed().as_secs_f64();
            json!({"mode": "solve", "wall_s": wall, "f4_runs": r.f4_runs, "solving_degree": r.solving_degree,
                   "max_rows": r.max_rows, "max_cols": r.max_cols, "timed_out": r.timed_out,
                   "recursion_total_s": r.recursion_total_ns as f64 * 1e-9, "f4_s": r.f4_ns as f64 * 1e-9,
                   "root_selection_s": r.root_selection_ns as f64 * 1e-9,
                   "specialization_s": r.specialization_ns as f64 * 1e-9,
                   "traversal_s": r.recursion_traversal_ns as f64 * 1e-9,
                   "final_filter_s": r.final_filter_ns as f64 * 1e-9})
        }
        "gb" => {
            opts.capture_run_log = true;
            let t = Instant::now();
            let r = f4_fp::f4(&input, n, p, &opts);
            let wall = t.elapsed().as_secs_f64();
            let log = f4_fp::take_run_log();
            let lms: Vec<Vec<u32>> = r.basis.iter().map(|f| f[0].0.clone()).collect();
            json!({"mode": "gb", "wall_s": wall, "basis_len": r.basis.len(), "inconsistent": r.inconsistent,
                   "degree_reached": r.degree_reached, "solving_degree": r.solving_degree, "steps": r.steps,
                   "max_rows": r.max_rows, "max_cols": r.max_cols, "timed_out": r.timed_out,
                   "leading_monomials": lms,
                   "run_log": log.steps.iter().map(|s| json!({"degree": s.degree, "pairs": s.pairs, "rows": s.rows,
                        "all_rows": s.all_rows, "ops": s.ops, "new_polys": s.new_polys})).collect::<Vec<_>>()})
        }
        "dump" => {
            let r = f4_fp::f4(&input, n, p, &opts);
            json!({"mode": "dump", "inconsistent": r.inconsistent, "basis": r.basis})
        }
        m => panic!("unknown mode {m}"),
    };
    println!("{out}");
}
