//! Solve one zero-dimensional system over `F_p` with the in-house F4
//! (`cryptanalysis::f4_fp::solve`) and print one JSON line.
//!
//! Input (JSON file): `{"p": u64, "n_vars": usize, "polys": [[[e_0..e_{n-1}], c], ...]...],
//! "max_degree": u32, "deadline_s": f64}`. Used by
//! `research/unconditional_ic_fp_20261129/split/split_ab_f4.py` to compare the full
//! Semaev polynomial S_{m+1} against the auxiliary-variable S_3 chain on identical
//! instances. Prints wall time, verdict, F_p solutions, solving degree and the
//! largest F4 matrix.
//!
//! ```text
//! cargo run --release --example split_semaev_f4 -- system.json
//! ```

use crypto_lib::cryptanalysis::f4_fp::{self, F4Options, Ordering, Poly, Verdict};
use serde_json::{json, Value};
use std::time::{Duration, Instant};

fn main() {
    let path = std::env::args()
        .nth(1)
        .expect("usage: split_semaev_f4 system.json");
    let v: Value =
        serde_json::from_str(&std::fs::read_to_string(&path).expect("read")).expect("json");
    let p = v["p"].as_u64().expect("p");
    let n = v["n_vars"].as_u64().expect("n_vars") as usize;
    let max_degree = v["max_degree"].as_u64().expect("max_degree") as u32;
    let deadline_s = v["deadline_s"].as_f64().expect("deadline_s");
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
                    assert_eq!(e.len(), n, "exponent vector length");
                    (e, t[1].as_u64().expect("coef") % p)
                })
                .collect();
            f4_fp::normalise(&terms, p, Ordering::Grevlex)
        })
        .collect();
    let mut opts = F4Options::new(Ordering::Grevlex, max_degree);
    opts.deadline = Some(Instant::now() + Duration::from_secs_f64(deadline_s));
    let t = Instant::now();
    let r = f4_fp::solve(&input, n, p, &opts);
    let wall = t.elapsed().as_secs_f64();
    let (verdict, sols) = match &r.verdict {
        Verdict::Inconsistent => ("inconsistent", vec![]),
        Verdict::Solutions(s) => ("solutions", s.clone()),
        Verdict::Undetermined => ("undetermined", vec![]),
    };
    println!(
        "{}",
        json!({
            "wall_s": wall, "verdict": verdict, "solutions": sols, "n_solutions": sols.len(),
            "solving_degree": r.solving_degree, "degree_reached": r.degree_reached,
            "max_rows": r.max_rows, "max_cols": r.max_cols, "f4_runs": r.f4_runs,
            "f4_ns": r.f4_ns, "timed_out": r.timed_out, "threads": rayon::current_num_threads()
        })
    );
}
