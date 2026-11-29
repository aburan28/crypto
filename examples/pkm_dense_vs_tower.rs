//! Dense membership vs the PKM tower at the same arity and the same base.
//!
//! Both systems ask for `P₁ + … + P_m = R` with every `x(P_i) ∈ V`. The dense
//! form writes membership as `∏(x − v)` per summand (`m + (m−2)` variables,
//! degree `|V|`); the tower writes it as a mixed-degree Vélu chain
//! (`m·n0 + (m−2)` variables, degree `max q_j`). Same F4, same target.
//!
//! Usage: `pkm_dense_vs_tower P degrees M DMAX`

use crypto_lib::cryptanalysis::f4_fp::{self, F4Options, Ordering, Poly};
use crypto_lib::cryptanalysis::pkm_smooth_tower as st;
use std::time::{Duration, Instant};

fn run(label: &str, terms: &[Vec<(Vec<u32>, u64)>], nv: usize, p: u64, dmax: u32) -> String {
    let input: Vec<Poly> = terms
        .iter()
        .map(|t| f4_fp::normalise(t, p, Ordering::Grevlex))
        .filter(|f| !f.is_empty())
        .collect();
    let t = Instant::now();
    let rep = f4_fp::f4(
        &input,
        nv,
        p,
        &F4Options::new(Ordering::Grevlex, dmax).with_budget(Duration::from_secs(60)),
    );
    format!(
        "{label}:vars={nv} d={} cols={} rows={} field_ops={} inc={} s={:.2}",
        rep.solving_degree_max,
        rep.max_cols,
        rep.max_rows,
        rep.field_ops,
        rep.inconsistent,
        t.elapsed().as_secs_f64()
    )
}

fn main() {
    let av: Vec<String> = std::env::args().collect();
    let p: u64 = av.get(1).map(|s| s.parse().unwrap()).unwrap_or(1009);
    let degrees: Vec<u64> = av
        .get(2)
        .map(|s| s.split(',').map(|x| x.parse().unwrap()).collect())
        .unwrap_or_else(|| vec![3, 5, 7]);
    let m: usize = av.get(3).map(|s| s.parse().unwrap()).unwrap_or(3);
    let dmax: u32 = av.get(4).map(|s| s.parse().unwrap()).unwrap_or(60);
    let s: u64 = degrees.iter().product();

    let found = st::search_aux_exact(p, s, 11, 8000).expect("aux");
    let tower = st::isogeny_tower_on(
        found.aux,
        found.order,
        found.q,
        &degrees,
        11,
        found.curves_tried,
    )
    .expect("tower");
    tower.verify().expect("verify");
    let e = st::Curve { p, a: 1, b: 3 };
    let r = e.random_point(&mut st::Rng(7)).expect("target");

    // The factor base on `E`: abscissae of V that lift.
    let v: Vec<u64> = {
        let mut w: Vec<u64> = tower
            .v
            .iter()
            .copied()
            .filter(|&x| st::sqrtm(e.rhs(x), p).is_some())
            .collect();
        w.sort_unstable();
        w.dedup();
        w
    };

    let (dense, nv_d, _) = st::dense_relation_system_polys(&e, &v, m, r.0);
    let (tower_terms, nv_t) = st::relation_system_polys(&e, &tower, m, r.0);

    println!(
        "p={p} degrees={degrees:?} S={s} |V_E|={} m={m} dmax={dmax}",
        v.len()
    );
    println!("  {}", run("dense", &dense, nv_d, p, dmax));
    println!("  {}", run("tower", &tower_terms, nv_t, p, dmax));
}
