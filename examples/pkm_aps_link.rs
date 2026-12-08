//! Link PKM's factor base to the APS 2018 §3 instrument.
//!
//! Both systems describe the same relation set — `x_1, x_2 ∈ V`,
//! `S₃(x_1, x_2, x_R) = 0` — but with different membership encodings:
//!
//! * **PKM tower**: `V` is the zero set of a mixed-degree Vélu chain, so each
//!   summand carries `n0` low-degree equations (`degree = max q_j`), giving
//!   `2·n0` variables.
//! * **APS `Partitioned3`**: `x_1, x_2` range over `V` by the vanishing
//!   polynomial `∏(x − v)`, of degree `|V|`, in 3 variables.
//!
//! Same base, same target, same F4. The comparison is the point: it prices the
//! APS encoding on a PKM base rather than on APS's small fixtures.

use crypto_lib::cryptanalysis::aps_single_relation as aps;
use crypto_lib::cryptanalysis::f4_fp::{self, F4Options, Ordering};
use crypto_lib::cryptanalysis::pkm_smooth_tower as st;
use crypto_lib::cryptanalysis::prime_fast::FastCurve;
use std::time::{Duration, Instant};

fn main() {
    let av: Vec<String> = std::env::args().collect();
    let p: u64 = av.get(1).map(|s| s.parse().unwrap()).unwrap_or(1009);
    let degrees: Vec<u64> = av
        .get(2)
        .map(|s| s.split(',').map(|x| x.parse().unwrap()).collect())
        .unwrap_or_else(|| vec![3, 5]);
    let s: u64 = degrees.iter().product();
    let dmax: u32 = av.get(3).map(|s| s.parse().unwrap()).unwrap_or(30);

    let found = st::search_aux_exact(p, s, 11, 4000).expect("aux");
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

    // ---- APS: three domains, one of them the target's abscissa ----
    let fc = FastCurve::new("link", p, 1, 3, 0);
    let mut v = tower.v.clone();
    // APS needs curve coordinates: keep the abscissae that lift on `E`.
    v.retain(|&x| st::sqrtm(e.rhs(x), p).is_some());
    v.sort_unstable();
    v.dedup();
    // every arm of the match below sets the row
    let aps_row: String;
    // APS needs disjoint domains per summand; split V into two halves.
    let v1: Vec<u64> = v.iter().step_by(2).copied().collect();
    let v2: Vec<u64> = v.iter().skip(1).step_by(2).copied().collect();
    match aps::build_system(
        &fc,
        &[v1.clone(), v2.clone(), vec![r.0]],
        aps::Encoding::Partitioned3,
    ) {
        Ok(sys) => {
            let t = Instant::now();
            // Reference path: F4 on the APS system, so both arms are algebraic.
            let adeg = dmax.max(v.len() as u32 + 5);
            match aps::solve_system_reference(&sys, p, adeg, Duration::from_secs(60)) {
                Ok(rep) => aps_row = format!(
                    "aps:vars={} deg={} bound={} d={} cols={} field_ops={} complete={} sets={} s={:.2}",
                    sys.variables(),
                    v.len(),
                    adeg,
                    rep.solving_degree,
                    rep.max_columns,
                    rep.f4_field_multiplications,
                    rep.complete,
                    rep.coordinate_sets.len(),
                    t.elapsed().as_secs_f64()
                ),
                Err(msg) => aps_row = format!("aps:error {msg}"),
            }
        }
        Err(msg) => aps_row = format!("aps:build error {msg}"),
    }

    // ---- PKM tower: the same base as a chain of low-degree steps ----
    let (polys, n_vars) = st::relation_system_polys(&e, &tower, 2, r.0);
    let input: Vec<f4_fp::Poly> = polys
        .iter()
        .map(|t| f4_fp::normalise(t, p, Ordering::Grevlex))
        .collect();
    let t = Instant::now();
    let rep = f4_fp::f4(
        &input,
        n_vars,
        p,
        &F4Options::new(Ordering::Grevlex, dmax).with_budget(Duration::from_secs(60)),
    );
    let pkm_row = format!(
        "pkm:vars={} n0={} maxdeg={} d={} cols={} field_ops={} inconsistent={} s={:.2}",
        n_vars,
        degrees.len(),
        degrees.iter().copied().max().unwrap(),
        rep.solving_degree_max,
        rep.max_cols,
        rep.field_ops,
        rep.inconsistent,
        t.elapsed().as_secs_f64()
    );

    println!(
        "p={p} degrees={degrees:?} S={s} |V|={} dmax={dmax}",
        v.len()
    );
    println!("  {aps_row}");
    println!("  {pkm_row}");
}
